//! Streaming parser and assembly-graph circular-RNA hunter for Logan `.contigs.fa.zst` files.

use std::cmp::Reverse;
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader, Read};

use anyhow::{Result, bail};
use serde::Serialize;

use crate::refs::RefIndex;
use crate::seq::{
    complexity_6mer_ratio, for_each_canonical_21mer, for_each_circular_canonical_21mer, revcomp,
    rod_pairing_score, scan_circular_orfs, scan_linear_orfs,
};

/// Logan's Minia/BCALM2 assembly k-mer size (`k = 31` -> `30` nt overlap between linked contigs).
const LOGAN_OVERLAP: usize = 30;
const MIN_OBELISK_LEN: usize = 550;
const MAX_OBELISK_LEN: usize = 2400;
/// Safety ceiling on decompressed bytes per `.contigs.fa.zst` stream (1 GiB) to block zip-bombs.
const MAX_DECOMPRESSED_BYTES: usize = 1024 * 1024 * 1024;
/// Safety ceiling on retained graph nodes per run.
const MAX_KEPT_NODES: usize = 500_000;

/// Orientation of a contig in the bidirected assembly graph.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
enum Strand {
    Plus,
    Minus,
}

#[derive(Debug, Clone, Copy)]
struct Link {
    from_strand: Strand,
    to_id: u32,
    to_strand: Strand,
}

#[derive(Debug)]
struct Contig {
    id: u32,
    cov: f32,
    seq: Vec<u8>,
    links: Vec<Link>,
}

/// A candidate circular or Oblin-bearing Obelisk sequence found in a Logan run.
#[derive(Debug, Clone, Serialize)]
pub struct CandidateHit {
    pub kind: String,
    pub length: usize,
    pub mean_cov: f32,
    pub nodes_used: usize,
    pub rod_score: f32,
    pub complexity_6mer: f32,
    pub longest_orf_aa: usize,
    pub oblin_aa8_hits: usize,
    pub known_dna_kmer_hits: usize,
    pub best_known_ref: Option<String>,
    pub seq_head: String,
    pub full_seq: String,
    pub best_orf_aa: String,
}

/// Summary report for one scanned Logan SRA run.
#[derive(Debug, Clone, Serialize)]
pub struct RunReport {
    pub run: String,
    pub organism: String,
    pub bioproject: String,
    pub biosample: String,
    pub status: String,
    pub compressed_bytes: usize,
    pub total_contigs: usize,
    pub total_bp: usize,
    pub known_kmer_hits_total: usize,
    pub known_kmer_contigs: usize,
    pub known_kmer_max_cov: f32,
    pub best_known_ref: Option<String>,
    pub candidates: Vec<CandidateHit>,
}

fn parse_header(line: &str) -> Option<(u32, f32, Vec<Link>)> {
    let mut parts = line.split_whitespace();
    let first = parts.next()?.strip_prefix('>')?;
    let id_str = first.rsplit('_').next()?;
    let id: u32 = id_str.parse().ok()?;

    let mut cov = 0.0f32;
    let mut links = Vec::new();
    for tok in parts {
        if let Some(val) = tok.strip_prefix("ka:f:") {
            cov = val.parse().unwrap_or(0.0);
        } else if let Some(rest) = tok.strip_prefix("L:") {
            let mut lparts = rest.split(':');
            let s1 = match lparts.next() {
                Some("+") => Strand::Plus,
                Some("-") => Strand::Minus,
                _ => continue,
            };
            let Some(to_id) = lparts.next().and_then(|x| x.parse::<u32>().ok()) else {
                continue;
            };
            let s2 = match lparts.next() {
                Some("+") => Strand::Plus,
                Some("-") => Strand::Minus,
                _ => continue,
            };
            links.push(Link {
                from_strand: s1,
                to_id,
                to_strand: s2,
            });
        }
    }
    Some((id, cov, links))
}

fn pick_best_ref(votes: &HashMap<u32, usize>, names: &[String]) -> Option<String> {
    votes
        .iter()
        .max_by_key(|&(&ridx, &count)| (count, Reverse(ridx)))
        .map(|(&ridx, _)| names[ridx as usize].clone())
}

/// Analyzes a decompressed Logan `.contigs.fa` stream and returns all Obelisk signals.
pub fn analyze_logan_stream<R: Read>(
    reader: R,
    run: &str,
    organism: &str,
    bioproject: &str,
    biosample: &str,
    compressed_bytes: usize,
    refs: &RefIndex,
) -> Result<RunReport> {
    let mut buf = BufReader::with_capacity(256 * 1024, reader);

    let mut total_contigs = 0usize;
    let mut total_bp = 0usize;
    let mut decompressed_bytes = 0usize;
    let mut known_kmer_hits_total = 0usize;
    let mut known_kmer_contigs = 0usize;
    let mut known_kmer_max_cov = 0.0f32;
    let mut ref_vote_counts: HashMap<u32, usize> = HashMap::new();

    // Retain graph nodes <= 3000 nt with cov >= 3.0, len >= 300, or >= 2 known k-mer hits.
    let mut nodes: HashMap<u32, Contig> = HashMap::new();
    let mut cur_meta: Option<(u32, f32, Vec<Link>)> = None;
    let mut cur_seq: Vec<u8> = Vec::with_capacity(2048);

    let mut local_votes: Vec<u32> = Vec::new();
    let mut flush_contig = |meta: (u32, f32, Vec<Link>), seq: Vec<u8>| {
        let (id, cov, links) = meta;
        total_contigs += 1;
        total_bp += seq.len();

        // 1. Direct known-Obelisk k-mer sweep across ALL contigs (even 40-100 nt).
        local_votes.clear();
        if seq.len() >= 25 {
            for_each_canonical_21mer(&seq, 1, |kmer| {
                if let Some(&ridx) = refs.dna_kmers.get(&kmer) {
                    local_votes.push(ridx);
                }
            });
        }
        let local_hits = local_votes.len();
        if local_hits >= 2 {
            known_kmer_hits_total += local_hits;
            known_kmer_contigs += 1;
            if cov > known_kmer_max_cov {
                known_kmer_max_cov = cov;
            }
            for &ridx in &local_votes {
                *ref_vote_counts.entry(ridx).or_insert(0) += 1;
            }
        }

        // Retain nodes useful for graph cycle reconstruction or long-contig scanning (capped).
        let eligible = seq.len() <= 3000 && (cov >= 3.0 || seq.len() >= 300 || local_hits >= 2);
        if eligible && (nodes.len() < MAX_KEPT_NODES || local_hits >= 2) {
            nodes.insert(
                id,
                Contig {
                    id,
                    cov,
                    seq,
                    links,
                },
            );
        }
    };

    let mut line = String::new();
    loop {
        line.clear();
        let n_read = buf.read_line(&mut line)?;
        if n_read == 0 {
            break;
        }
        decompressed_bytes = decompressed_bytes.saturating_add(n_read);
        if decompressed_bytes > MAX_DECOMPRESSED_BYTES {
            bail!("decompressed stream exceeds {MAX_DECOMPRESSED_BYTES} byte safety limit");
        }
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.starts_with('>') {
            if let Some(meta) = cur_meta.take() {
                let seq = std::mem::take(&mut cur_seq);
                flush_contig(meta, seq);
            }
            cur_meta = parse_header(trimmed);
            cur_seq.clear();
        } else {
            cur_seq.extend_from_slice(trimmed.trim().as_bytes());
        }
    }
    if let Some(meta) = cur_meta.take() {
        flush_contig(meta, cur_seq);
    }

    let best_known_ref = pick_best_ref(&ref_vote_counts, &refs.names);

    let mut candidates = Vec::new();
    let mut seen_signatures: HashSet<(usize, u64)> = HashSet::new();

    // Iterate node IDs in deterministic ascending order so signature deduplication is reproducible.
    let mut node_ids: Vec<u32> = nodes.keys().copied().collect();
    node_ids.sort_unstable();

    // 2. Direct self-loops & linear Oblin-bearing contigs.
    for nid in node_ids {
        let node = &nodes[&nid];
        let len = node.seq.len();
        let is_self_loop = node
            .links
            .iter()
            .any(|l| l.to_id == node.id && l.from_strand == l.to_strand);

        if is_self_loop && (MIN_OBELISK_LEN..=MAX_OBELISK_LEN).contains(&len) {
            let circle_seq = trim_self_overlap(&node.seq);
            if let Some(hit) = evaluate_circular_sequence(
                "self_loop",
                &circle_seq,
                node.cov,
                1,
                refs,
                &mut seen_signatures,
            ) {
                candidates.push(hit);
            }
        } else if (450..=MAX_OBELISK_LEN).contains(&len) && node.cov >= 2.0 {
            // Check linear contigs without circular wrap-around to avoid synthetic junction ORFs.
            let (dna_hits, best_ref) = score_known_dna_linear(&node.seq, refs);
            let (orf_len, best_orf, aa_hits) = scan_linear_orfs(&node.seq, &refs.oblin_aa8);
            if dna_hits >= 5 || (aa_hits >= 4 && orf_len >= 80) {
                let comp = complexity_6mer_ratio(&node.seq);
                let rod = rod_pairing_score(&node.seq);
                let sig = seq_sig_linear(&node.seq);
                if seen_signatures.insert(sig) {
                    candidates.push(CandidateHit {
                        kind: "linear_homolog".to_owned(),
                        length: node.seq.len(),
                        mean_cov: node.cov,
                        nodes_used: 1,
                        rod_score: rod,
                        complexity_6mer: comp,
                        longest_orf_aa: orf_len,
                        oblin_aa8_hits: aa_hits,
                        known_dna_kmer_hits: dna_hits,
                        best_known_ref: best_ref,
                        seq_head: String::from_utf8_lossy(&node.seq[..node.seq.len().min(60)])
                            .into_owned(),
                        full_seq: String::from_utf8_lossy(&node.seq).into_owned(),
                        best_orf_aa: best_orf,
                    });
                }
            }
        }
    }

    // 3. Dominant-coverage cycle walker (reconstructs Obelisks fragmented by SNP/error bubbles).
    // Sort candidate seed nodes deterministically by descending coverage, then ascending node id.
    let mut seeds: Vec<&Contig> = nodes
        .values()
        .filter(|n| {
            n.cov >= 10.0 && n.seq.len() >= 35 && n.seq.len() <= 1800 && !n.links.is_empty()
        })
        .collect();
    seeds.sort_by(|a, b| b.cov.total_cmp(&a.cov).then_with(|| a.id.cmp(&b.id)));
    seeds.truncate(600);

    let mut visited_in_cycle: HashSet<u32> = HashSet::new();
    for seed in seeds {
        if visited_in_cycle.contains(&seed.id) {
            continue;
        }
        let walked = walk_dominant_cycle(seed, Strand::Plus, &nodes)
            .or_else(|| walk_dominant_cycle(seed, Strand::Minus, &nodes));
        if let Some((cycle_seq, mean_cov, used_nodes)) = walked
            && (MIN_OBELISK_LEN..=MAX_OBELISK_LEN).contains(&cycle_seq.len())
        {
            for &nid in &used_nodes {
                visited_in_cycle.insert(nid);
            }
            if let Some(hit) = evaluate_circular_sequence(
                "graph_cycle",
                &cycle_seq,
                mean_cov,
                used_nodes.len(),
                refs,
                &mut seen_signatures,
            ) {
                candidates.push(hit);
            }
        }
    }

    // Rank best candidates deterministically.
    candidates.sort_by(|a, b| {
        (b.oblin_aa8_hits + b.known_dna_kmer_hits)
            .cmp(&(a.oblin_aa8_hits + a.known_dna_kmer_hits))
            .then_with(|| b.rod_score.total_cmp(&a.rod_score))
            .then_with(|| b.mean_cov.total_cmp(&a.mean_cov))
            .then_with(|| a.length.cmp(&b.length))
            .then_with(|| a.seq_head.cmp(&b.seq_head))
    });

    Ok(RunReport {
        run: run.to_owned(),
        organism: organism.to_owned(),
        bioproject: bioproject.to_owned(),
        biosample: biosample.to_owned(),
        status: "ok".to_owned(),
        compressed_bytes,
        total_contigs,
        total_bp,
        known_kmer_hits_total,
        known_kmer_contigs,
        known_kmer_max_cov,
        best_known_ref,
        candidates,
    })
}

fn trim_self_overlap(seq: &[u8]) -> Vec<u8> {
    // Logan self-loop contigs carry a k-1 (30 nt) terminal repeat.
    if seq.len() > LOGAN_OVERLAP * 2 && seq[..LOGAN_OVERLAP] == seq[seq.len() - LOGAN_OVERLAP..] {
        return seq[..seq.len() - LOGAN_OVERLAP].to_vec();
    }
    seq.to_vec()
}

fn walk_dominant_cycle(
    seed: &Contig,
    initial_strand: Strand,
    nodes: &HashMap<u32, Contig>,
) -> Option<(Vec<u8>, f32, Vec<u32>)> {
    let mut cur_id = seed.id;
    let mut cur_strand = initial_strand;
    let mut path_ids: Vec<(u32, Strand)> = Vec::with_capacity(48);
    let mut visited_pos: HashMap<(u32, Strand), usize> = HashMap::new();
    let mut assembled_len = 0usize;

    for _step in 0..80 {
        if let Some(&start_idx) = visited_pos.get(&(cur_id, cur_strand)) {
            let cycle = &path_ids[start_idx..];
            if cycle.len() < 2 {
                return None;
            }
            // Reject strand-palindromic hairpin cycles traversing the same contig on both strands.
            let mut cycle_node_ids = HashSet::with_capacity(cycle.len());
            for &(nid, _) in cycle {
                if !cycle_node_ids.insert(nid) {
                    return None;
                }
            }
            let mut oriented_seqs: Vec<(u32, f32, Vec<u8>)> = Vec::with_capacity(cycle.len());
            for &(nid, strand) in cycle {
                let n = nodes.get(&nid)?;
                let oriented = match strand {
                    Strand::Plus => n.seq.clone(),
                    Strand::Minus => revcomp(&n.seq),
                };
                if oriented.len() <= LOGAN_OVERLAP {
                    return None;
                }
                oriented_seqs.push((nid, n.cov, oriented));
            }
            // Verify exact LOGAN_OVERLAP (30 nt) suffix==prefix match around the closed cycle.
            for idx in 0..oriented_seqs.len() {
                let cur = &oriented_seqs[idx].2;
                let nxt = &oriented_seqs[(idx + 1) % oriented_seqs.len()].2;
                if cur[cur.len() - LOGAN_OVERLAP..] != nxt[..LOGAN_OVERLAP] {
                    return None;
                }
            }

            let mut seq = Vec::with_capacity(1600);
            let mut cov_sum = 0.0f32;
            let mut bp_sum = 0usize;
            let mut used = Vec::with_capacity(oriented_seqs.len());
            for (nid, cov, oriented) in &oriented_seqs {
                used.push(*nid);
                let piece = &oriented[..oriented.len() - LOGAN_OVERLAP];
                seq.extend_from_slice(piece);
                cov_sum += *cov * (piece.len() as f32);
                bp_sum += piece.len();
            }
            if bp_sum == 0 {
                return None;
            }
            return Some((seq, cov_sum / (bp_sum as f32), used));
        }

        let node = nodes.get(&cur_id)?;
        visited_pos.insert((cur_id, cur_strand), path_ids.len());
        path_ids.push((cur_id, cur_strand));
        assembled_len += node.seq.len().saturating_sub(LOGAN_OVERLAP);
        if assembled_len > MAX_OBELISK_LEN + 600 {
            return None;
        }

        // Choose highest-coverage outgoing neighbor matching cur_strand (pruning <5% error branches).
        let min_branch_cov = (node.cov * 0.05).max(2.0);
        let mut best_next: Option<(u32, Strand, f32)> = None;

        for l in &node.links {
            if l.from_strand == cur_strand
                && let Some(nb) = nodes.get(&l.to_id)
                && nb.cov >= min_branch_cov
                && best_next.is_none_or(|(bid, _, bc)| {
                    nb.cov > bc || (nb.cov.to_bits() == bc.to_bits() && l.to_id < bid)
                })
            {
                best_next = Some((l.to_id, l.to_strand, nb.cov));
            }
        }
        let (next_id, next_strand, _) = best_next?;
        cur_id = next_id;
        cur_strand = next_strand;
    }
    None
}

fn score_known_dna_linear(seq: &[u8], refs: &RefIndex) -> (usize, Option<String>) {
    let mut hits = 0usize;
    let mut votes: HashMap<u32, usize> = HashMap::new();
    for_each_canonical_21mer(seq, 1, |kmer| {
        if let Some(&ridx) = refs.dna_kmers.get(&kmer) {
            hits += 1;
            *votes.entry(ridx).or_insert(0) += 1;
        }
    });
    (hits, pick_best_ref(&votes, &refs.names))
}

fn score_known_dna_circular(seq: &[u8], refs: &RefIndex) -> (usize, Option<String>) {
    let mut hits = 0usize;
    let mut votes: HashMap<u32, usize> = HashMap::new();
    for_each_circular_canonical_21mer(seq, 1, |kmer| {
        if let Some(&ridx) = refs.dna_kmers.get(&kmer) {
            hits += 1;
            *votes.entry(ridx).or_insert(0) += 1;
        }
    });
    (hits, pick_best_ref(&votes, &refs.names))
}

fn seq_sig_linear(seq: &[u8]) -> (usize, u64) {
    let mut min_k = u64::MAX;
    for_each_canonical_21mer(seq, 1, |k| {
        if k < min_k {
            min_k = k;
        }
    });
    (seq.len(), min_k)
}

fn seq_sig_circular(seq: &[u8]) -> (usize, u64) {
    // True rotation- and strand-invariant coarse signature: (len, min canonical circular 21-mer).
    let mut min_k = u64::MAX;
    for_each_circular_canonical_21mer(seq, 1, |k| {
        if k < min_k {
            min_k = k;
        }
    });
    (seq.len(), min_k)
}

fn evaluate_circular_sequence(
    kind: &str,
    seq: &[u8],
    mean_cov: f32,
    nodes_used: usize,
    refs: &RefIndex,
    seen: &mut HashSet<(usize, u64)>,
) -> Option<CandidateHit> {
    let comp = complexity_6mer_ratio(seq);
    if comp < 0.40 {
        return None;
    }
    let (dna_hits, best_ref) = score_known_dna_circular(seq, refs);
    let (orf_len, best_orf, aa_hits) = scan_circular_orfs(seq, &refs.oblin_aa8);
    let rod = rod_pairing_score(seq);

    // Keep if: known DNA match, OR Oblin AA8 protein match, OR de novo Obelisk hallmarks
    // (circular 650-1800 nt + strong banded rod-like folding >= 0.48 + substantial ORF >= 120 aa).
    let is_known_or_oblin = dna_hits >= 5 || (aa_hits >= 3 && orf_len >= 80);
    let is_denovo_obelisk =
        (650..=1800).contains(&seq.len()) && rod >= 0.48 && orf_len >= 120 && mean_cov >= 10.0;

    if !is_known_or_oblin && !is_denovo_obelisk {
        return None;
    }
    if !seen.insert(seq_sig_circular(seq)) {
        return None;
    }

    Some(CandidateHit {
        kind: kind.to_owned(),
        length: seq.len(),
        mean_cov,
        nodes_used,
        rod_score: rod,
        complexity_6mer: comp,
        longest_orf_aa: orf_len,
        oblin_aa8_hits: aa_hits,
        known_dna_kmer_hits: dna_hits,
        best_known_ref: best_ref,
        seq_head: String::from_utf8_lossy(&seq[..seq.len().min(60)]).into_owned(),
        full_seq: String::from_utf8_lossy(seq).into_owned(),
        best_orf_aa: best_orf,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    #[test]
    fn analyze_logan_stream_reconstructs_self_loop_circle() {
        let bases = *b"ACGT";
        let mut x = 987_654_321_u64;
        let mut circle = Vec::with_capacity(700);
        for _ in 0..700 {
            x = x.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            circle.push(bases[((x >> 32) & 3) as usize]);
        }
        let mut raw_contig = circle.clone();
        raw_contig.extend_from_slice(&circle[..LOGAN_OVERLAP]);

        let mut dna_kmers = HashMap::new();
        for_each_circular_canonical_21mer(&circle, 1, |k| {
            dna_kmers.entry(k).or_insert(0);
        });
        let refs = RefIndex {
            dna_kmers,
            oblin_aa8: HashSet::new(),
            names: vec!["Synthetic_Obelisk".to_owned()],
        };

        let fasta = format!(
            ">TEST_1 ka:f:123.4 L:+:1:+\n{}\n",
            String::from_utf8_lossy(&raw_contig)
        );
        let report = analyze_logan_stream(
            Cursor::new(fasta.as_bytes()),
            "SRR_TEST",
            "Test org",
            "PRJ_TEST",
            "SAMN_TEST",
            fasta.len(),
            &refs,
        )
        .expect("stream parse succeeds");

        assert_eq!(report.status, "ok");
        assert_eq!(report.total_contigs, 1);
        assert_eq!(report.candidates.len(), 1, "expected 1 self_loop candidate");
        let cand = &report.candidates[0];
        assert_eq!(cand.kind, "self_loop");
        assert_eq!(cand.length, 700, "30-nt overlap must be trimmed to 700 nt");
        assert_eq!(cand.known_dna_kmer_hits, 700, "all circular 21-mers match");
        assert_eq!(cand.best_known_ref.as_deref(), Some("Synthetic_Obelisk"));
    }

    #[test]
    fn circular_signature_is_rotation_invariant_across_junction() {
        // Place the unique minimum canonical 21-mer (21x 'A') split across the circular wrap.
        let mut circle = vec![b'A'; 10];
        circle.extend_from_slice(b"CGTGCATGCATGCATGCATGCATGCATGCG");
        circle.extend_from_slice(&[b'A'; 11]);
        let sig0 = seq_sig_circular(&circle);
        assert_eq!(sig0.1, 0, "junction 21x 'A' encodes to 0");
        for rot in [1, 5, 10, 20, circle.len() - 1] {
            let mut rotated = Vec::with_capacity(circle.len());
            rotated.extend_from_slice(&circle[rot..]);
            rotated.extend_from_slice(&circle[..rot]);
            assert_eq!(seq_sig_circular(&rotated), sig0);
            assert_eq!(seq_sig_circular(&revcomp(&rotated)), sig0);
        }
    }

    #[test]
    fn analyze_logan_stream_ignores_single_stray_kmer_vote() {
        let stray_kmer = b"ACGTACGTACGTACGTTTGCA";
        let mut dna_kmers = HashMap::new();
        for_each_canonical_21mer(stray_kmer, 1, |k| {
            dna_kmers.insert(k, 0);
        });
        assert_eq!(dna_kmers.len(), 1);
        let refs = RefIndex {
            dna_kmers,
            oblin_aa8: HashSet::new(),
            names: vec!["Noise_Ref".to_owned()],
        };

        // Two separate contigs with only one matching 21-mer each must stay below threshold
        // and must not populate `best_known_ref`.
        let contig_a = format!("CCCC{}GGGG", String::from_utf8_lossy(stray_kmer));
        let contig_b = format!("TTTT{}AAAA", String::from_utf8_lossy(stray_kmer));
        let fasta_noise =
            format!(">NOISE_1 ka:f:15.0\n{contig_a}\n>NOISE_2 ka:f:20.0\n{contig_b}\n");
        let rep_noise = analyze_logan_stream(
            Cursor::new(fasta_noise.as_bytes()),
            "SRR_NOISE",
            "Test org",
            "PRJ_TEST",
            "SAMN_TEST",
            fasta_noise.len(),
            &refs,
        )
        .expect("stream parse succeeds");
        assert_eq!(rep_noise.known_kmer_hits_total, 0);
        assert_eq!(rep_noise.known_kmer_contigs, 0);
        assert_eq!(rep_noise.known_kmer_max_cov.to_bits(), 0.0f32.to_bits());
        assert_eq!(
            rep_noise.best_known_ref, None,
            "single stray 21-mer per contig must not vote for best_known_ref"
        );

        // A single contig with >=2 matching 21-mers must count and vote.
        let contig_hit = format!(
            "CCCC{}GGGG{}TTTT",
            String::from_utf8_lossy(stray_kmer),
            String::from_utf8_lossy(stray_kmer)
        );
        let fasta_hit = format!(">HIT_1 ka:f:12.5\n{contig_hit}\n");
        let rep_hit = analyze_logan_stream(
            Cursor::new(fasta_hit.as_bytes()),
            "SRR_HIT",
            "Test org",
            "PRJ_TEST",
            "SAMN_TEST",
            fasta_hit.len(),
            &refs,
        )
        .expect("stream parse succeeds");
        assert_eq!(rep_hit.known_kmer_hits_total, 2);
        assert_eq!(rep_hit.known_kmer_contigs, 1);
        assert_eq!(rep_hit.best_known_ref.as_deref(), Some("Noise_Ref"));
    }
}

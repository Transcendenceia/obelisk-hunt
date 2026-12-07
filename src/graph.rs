//! Streaming parser and assembly-graph circular-RNA hunter for Logan `.contigs.fa.zst` files.

use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader, Read};

use anyhow::Result;
use serde::Serialize;

use crate::refs::RefIndex;
use crate::seq::{
    complexity_6mer_ratio, for_each_canonical_21mer, revcomp, rod_pairing_score, scan_circular_orfs,
};

/// Logan's Minia/BCALM2 assembly k-mer size (`k = 31` -> `30` nt overlap between linked contigs).
const LOGAN_OVERLAP: usize = 30;
const MIN_OBELISK_LEN: usize = 550;
const MAX_OBELISK_LEN: usize = 2400;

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
            let to_id: u32 = match lparts.next().and_then(|x| x.parse().ok()) {
                Some(v) => v,
                None => continue,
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
    let buf = BufReader::with_capacity(256 * 1024, reader);

    let mut total_contigs = 0usize;
    let mut total_bp = 0usize;
    let mut known_kmer_hits_total = 0usize;
    let mut known_kmer_contigs = 0usize;
    let mut known_kmer_max_cov = 0.0f32;
    let mut ref_vote_counts: HashMap<u32, usize> = HashMap::new();

    // Keep graph nodes with cov >= 3.0 or len >= 300 for cycle walking & ORF scans.
    let mut nodes: HashMap<u32, Contig> = HashMap::new();
    let mut cur_meta: Option<(u32, f32, Vec<Link>)> = None;
    let mut cur_seq: Vec<u8> = Vec::with_capacity(2048);

    let mut flush_contig = |meta: (u32, f32, Vec<Link>), seq: Vec<u8>| {
        let (id, cov, links) = meta;
        total_contigs += 1;
        total_bp += seq.len();

        // 1. Direct known-Obelisk k-mer sweep across ALL contigs (even 40-100 nt).
        let mut local_hits = 0usize;
        if seq.len() >= 25 {
            for_each_canonical_21mer(&seq, 1, |kmer| {
                if let Some(&ridx) = refs.dna_kmers.get(&kmer) {
                    local_hits += 1;
                    *ref_vote_counts.entry(ridx).or_insert(0) += 1;
                }
            });
        }
        if local_hits >= 2 {
            known_kmer_hits_total += local_hits;
            known_kmer_contigs += 1;
            if cov > known_kmer_max_cov {
                known_kmer_max_cov = cov;
            }
        }

        // Retain nodes useful for graph cycle reconstruction or long-contig scanning.
        let keep = (cov >= 3.0 && seq.len() <= 3000)
            || (seq.len() >= 300 && seq.len() <= 3000)
            || local_hits >= 2;
        if keep {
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

    for line_res in buf.lines() {
        let line = line_res?;
        if line.starts_with('>') {
            if let Some(meta) = cur_meta.take() {
                let seq = std::mem::take(&mut cur_seq);
                flush_contig(meta, seq);
            }
            cur_meta = parse_header(&line);
            cur_seq.clear();
        } else {
            cur_seq.extend_from_slice(line.trim().as_bytes());
        }
    }
    if let Some(meta) = cur_meta.take() {
        flush_contig(meta, cur_seq);
    }

    let best_known_ref = ref_vote_counts
        .into_iter()
        .max_by_key(|&(_, count)| count)
        .map(|(ridx, _)| refs.names[ridx as usize].clone());

    let mut candidates = Vec::new();
    let mut seen_signatures: HashSet<(usize, u64)> = HashSet::new();

    // 2. Direct self-loops & linear Oblin-bearing contigs.
    for node in nodes.values() {
        let len = node.seq.len();
        let is_self_loop = node
            .links
            .iter()
            .any(|l| l.to_id == node.id && l.from_strand == l.to_strand);

        if is_self_loop && (MIN_OBELISK_LEN..=MAX_OBELISK_LEN).contains(&len) {
            let circle_seq = trim_self_overlap(&node.seq);
            if let Some(hit) = evaluate_sequence(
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
            // Check linear contigs for Oblin protein homology or strong known-Obelisk DNA match.
            let (dna_hits, best_ref) = score_known_dna(&node.seq, refs);
            let (orf_len, best_orf, aa_hits) = scan_circular_orfs(&node.seq, &refs.oblin_aa8);
            if dna_hits >= 5 || (aa_hits >= 4 && orf_len >= 80) {
                let comp = complexity_6mer_ratio(&node.seq);
                let rod = rod_pairing_score(&node.seq);
                let sig = seq_sig(&node.seq);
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

    // 3. Dominant-coverage cycle walker (reconstructs Obelisks fragmented by SNP/error bubbles!).
    // Sort candidate seed nodes by descending coverage, cap seeds so huge runs stay fast.
    let mut seeds: Vec<&Contig> = nodes
        .values()
        .filter(|n| {
            n.cov >= 10.0 && n.seq.len() >= 35 && n.seq.len() <= 1800 && !n.links.is_empty()
        })
        .collect();
    seeds.sort_by(|a, b| b.cov.total_cmp(&a.cov));
    seeds.truncate(600);

    let mut visited_in_cycle: HashSet<u32> = HashSet::new();
    for seed in seeds {
        if visited_in_cycle.contains(&seed.id) {
            continue;
        }
        if let Some((cycle_seq, mean_cov, used_nodes)) = walk_dominant_cycle(seed, &nodes) {
            if (MIN_OBELISK_LEN..=MAX_OBELISK_LEN).contains(&cycle_seq.len()) {
                for &nid in &used_nodes {
                    visited_in_cycle.insert(nid);
                }
                if let Some(hit) = evaluate_sequence(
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
    }

    // Rank best candidates first.
    candidates.sort_by(|a, b| {
        (b.oblin_aa8_hits + b.known_dna_kmer_hits)
            .cmp(&(a.oblin_aa8_hits + a.known_dna_kmer_hits))
            .then_with(|| b.rod_score.total_cmp(&a.rod_score))
            .then_with(|| b.mean_cov.total_cmp(&a.mean_cov))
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
    // Logan self-loop contigs usually carry a k-1 (30 nt) terminal repeat.
    if seq.len() > LOGAN_OVERLAP * 2 && seq[..LOGAN_OVERLAP] == seq[seq.len() - LOGAN_OVERLAP..] {
        return seq[..seq.len() - LOGAN_OVERLAP].to_vec();
    }
    seq.to_vec()
}

fn walk_dominant_cycle(
    seed: &Contig,
    nodes: &HashMap<u32, Contig>,
) -> Option<(Vec<u8>, f32, Vec<u32>)> {
    let mut cur_id = seed.id;
    let mut cur_strand = Strand::Plus;
    let mut path_ids: Vec<(u32, Strand)> = Vec::with_capacity(48);
    let mut visited_pos: HashMap<(u32, Strand), usize> = HashMap::new();
    let mut assembled_len = 0usize;

    for _step in 0..80 {
        if let Some(&start_idx) = visited_pos.get(&(cur_id, cur_strand)) {
            // Closed a directed cycle from start_idx..path_ids.len()!
            let cycle = &path_ids[start_idx..];
            if cycle.len() < 2 {
                return None;
            }
            // Reject strand-palindromic hairpin cycles that traverse the same contig on both + and - strands.
            let mut cycle_node_ids = HashSet::with_capacity(cycle.len());
            for &(nid, _) in cycle {
                if !cycle_node_ids.insert(nid) {
                    return None;
                }
            }
            let mut seq = Vec::with_capacity(1600);
            let mut cov_sum = 0.0f32;
            let mut bp_sum = 0usize;
            let mut used = Vec::with_capacity(cycle.len());
            for &(nid, strand) in cycle {
                let n = nodes.get(&nid)?;
                used.push(nid);
                let oriented = match strand {
                    Strand::Plus => n.seq.clone(),
                    Strand::Minus => revcomp(&n.seq),
                };
                if oriented.len() <= LOGAN_OVERLAP {
                    return None;
                }
                let piece = &oriented[..oriented.len() - LOGAN_OVERLAP];
                seq.extend_from_slice(piece);
                cov_sum += n.cov * (piece.len() as f32);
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
            // Standard outgoing edge from (cur_id, cur_strand).
            if l.from_strand == cur_strand {
                if let Some(nb) = nodes.get(&l.to_id) {
                    if nb.cov >= min_branch_cov && best_next.is_none_or(|(_, _, c)| nb.cov > c) {
                        best_next = Some((l.to_id, l.to_strand, nb.cov));
                    }
                }
            }
        }
        let (next_id, next_strand, _) = best_next?;
        cur_id = next_id;
        cur_strand = next_strand;
    }
    None
}

fn score_known_dna(seq: &[u8], refs: &RefIndex) -> (usize, Option<String>) {
    let mut hits = 0usize;
    let mut votes: HashMap<u32, usize> = HashMap::new();
    for_each_canonical_21mer(seq, 1, |kmer| {
        if let Some(&ridx) = refs.dna_kmers.get(&kmer) {
            hits += 1;
            *votes.entry(ridx).or_insert(0) += 1;
        }
    });
    let best = votes
        .into_iter()
        .max_by_key(|&(_, c)| c)
        .map(|(ridx, _)| refs.names[ridx as usize].clone());
    (hits, best)
}

fn seq_sig(seq: &[u8]) -> (usize, u64) {
    // Rotation/strand-invariant coarse signature: (len, min canonical 21-mer).
    let mut min_k = u64::MAX;
    for_each_canonical_21mer(seq, 1, |k| {
        if k < min_k {
            min_k = k;
        }
    });
    (seq.len(), min_k)
}

fn evaluate_sequence(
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
    let (dna_hits, best_ref) = score_known_dna(seq, refs);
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
    if !seen.insert(seq_sig(seq)) {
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
        // Build a synthetic 700-nt sequence with a 30-nt Logan terminal self-overlap (730 nt raw).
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
        for_each_canonical_21mer(&circle, 1, |k| {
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
        assert_eq!(cand.best_known_ref.as_deref(), Some("Synthetic_Obelisk"));
    }
}

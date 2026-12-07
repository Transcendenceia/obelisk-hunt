//! Sequence utilities: DNA encoding, reverse complement, 6-frame translation,
//! circular rod-like secondary structure scoring, and Shannon complexity.

use std::collections::HashSet;

/// Length of canonical DNA k-mers indexed by `obelisk-hunt`.
pub const DNA_KMER_LEN: usize = 21;

/// Encodes a DNA base into 2 bits (`A=0, C=1, G=2, T=3`).
#[inline]
#[must_use]
pub fn encode_base(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' | b'U' | b'u' => Some(3),
        _ => None,
    }
}

/// Returns the DNA complement of an ASCII nucleotide byte.
#[inline]
#[must_use]
pub fn complement(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' | b'U' | b'u' => b'A',
        _ => b'N',
    }
}

/// Returns the reverse complement of a DNA byte slice.
#[must_use]
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement(b)).collect()
}

/// Iterates canonical 21-mers (`min(fwd, rc)`) in a linear DNA sequence with the given stride.
///
/// Does nothing when `seq.len() < 21` or `stride == 0`.
pub fn for_each_canonical_21mer(seq: &[u8], stride: usize, mut f: impl FnMut(u64)) {
    const MASK: u64 = (1u64 << (2 * DNA_KMER_LEN)) - 1;
    if seq.len() < DNA_KMER_LEN || stride == 0 {
        return;
    }
    let mut fwd = 0u64;
    let mut rc = 0u64;
    let mut valid = 0usize;
    let mut emit_idx = 0usize;
    for &b in seq {
        if let Some(code) = encode_base(b) {
            fwd = ((fwd << 2) | code) & MASK;
            let comp_code = 3 - code;
            rc = (rc >> 2) | (comp_code << (2 * (DNA_KMER_LEN - 1)));
            valid += 1;
            if valid >= DNA_KMER_LEN {
                if emit_idx % stride == 0 {
                    f(fwd.min(rc));
                }
                emit_idx += 1;
            }
        } else {
            valid = 0;
            fwd = 0;
            rc = 0;
        }
    }
}

/// Iterates canonical 21-mers across a circular DNA sequence, including the wrap-around junction.
pub fn for_each_circular_canonical_21mer(seq: &[u8], stride: usize, f: impl FnMut(u64)) {
    if seq.len() < DNA_KMER_LEN || stride == 0 {
        return;
    }
    let mut wrapped = Vec::with_capacity(seq.len() + DNA_KMER_LEN - 1);
    wrapped.extend_from_slice(seq);
    wrapped.extend_from_slice(&seq[..DNA_KMER_LEN - 1]);
    for_each_canonical_21mer(&wrapped, stride, f);
}

/// Encodes an amino-acid 8-mer into a packed `u64` (5 bits per residue, 40 bits total).
#[must_use]
pub fn encode_aa_8mer(aa: &[u8]) -> Option<u64> {
    if aa.len() != 8 {
        return None;
    }
    let mut val = 0u64;
    for &b in aa {
        let code: u64 = match b.to_ascii_uppercase() {
            b'A' => 0,
            b'C' => 1,
            b'D' => 2,
            b'E' => 3,
            b'F' => 4,
            b'G' => 5,
            b'H' => 6,
            b'I' => 7,
            b'K' => 8,
            b'L' => 9,
            b'M' => 10,
            b'N' => 11,
            b'P' => 12,
            b'Q' => 13,
            b'R' => 14,
            b'S' => 15,
            b'T' => 16,
            b'V' => 17,
            b'W' => 18,
            b'Y' => 19,
            _ => return None,
        };
        val = (val << 5) | code;
    }
    Some(val)
}

/// Translates a codon (3 ASCII bytes) under standard/bacterial table 11.
#[inline]
#[must_use]
pub fn translate_codon(c: [u8; 3]) -> u8 {
    const TABLE: &[u8; 64] = b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
    let idx = match (encode_base(c[0]), encode_base(c[1]), encode_base(c[2])) {
        (Some(a), Some(b), Some(d)) => ((a << 4) | (b << 2) | d) as usize,
        _ => return b'X',
    };
    TABLE[idx]
}

/// Evaluates all bacterial-start (`ATG`/`GTG`/`TTG`) ORFs on both strands of a circular sequence.
///
/// Fully invariant to arbitrary circular rotations and strand orientation by evaluating every
/// in-frame start codon (with forced initiator `M`) in O(n) via prefix sums of `oblin_aa8` hits.
/// Returns `(best_orf_aa_len, best_orf_seq, oblin_aa8_hits)`.
#[must_use]
pub fn scan_circular_orfs(seq: &[u8], oblin_aa8: &HashSet<u64>) -> (usize, String, usize) {
    let n = seq.len();
    if n < 90 {
        return (0, String::new(), 0);
    }
    let mut doubled_fwd = Vec::with_capacity(2 * n);
    doubled_fwd.extend_from_slice(seq);
    doubled_fwd.extend_from_slice(seq);
    let rc = revcomp(seq);
    let mut doubled_rc = Vec::with_capacity(2 * n);
    doubled_rc.extend_from_slice(&rc);
    doubled_rc.extend_from_slice(&rc);

    let max_codons = n / 3;
    let mut best = (0usize, 0usize, String::new()); // (hits, len, seq)
    for strand in [&doubled_fwd, &doubled_rc] {
        eval_strand_orfs(strand, n, max_codons, oblin_aa8, &mut best);
    }
    (best.1, best.2, best.0)
}

/// Evaluates all bacterial-start (`ATG`/`GTG`/`TTG`) ORFs on both strands of a linear contig
/// without wrapping across contig endpoints.
///
/// Returns `(best_orf_aa_len, best_orf_seq, oblin_aa8_hits)`.
#[must_use]
pub fn scan_linear_orfs(seq: &[u8], oblin_aa8: &HashSet<u64>) -> (usize, String, usize) {
    let n = seq.len();
    if n < 90 {
        return (0, String::new(), 0);
    }
    let rc = revcomp(seq);
    let max_codons = n / 3;
    let mut best = (0usize, 0usize, String::new());
    for strand in [seq, rc.as_slice()] {
        eval_strand_orfs(strand, n, max_codons, oblin_aa8, &mut best);
    }
    (best.1, best.2, best.0)
}

fn eval_strand_orfs(
    strand: &[u8],
    start_limit_nt: usize,
    max_codons: usize,
    oblin_aa8: &HashSet<u64>,
    best: &mut (usize, usize, String),
) {
    for frame in 0..3 {
        if strand.len() < frame + 3 {
            continue;
        }
        let m = (strand.len() - frame) / 3;
        let mut codons = Vec::with_capacity(m);
        let mut starts = Vec::with_capacity(m);
        for i in 0..m {
            let pos = frame + 3 * i;
            let c = [strand[pos], strand[pos + 1], strand[pos + 2]];
            codons.push(translate_codon(c));
            starts.push(pos < start_limit_nt && is_bacterial_start(c));
        }

        let mut next_stop = vec![m; m + 1];
        for i in (0..m).rev() {
            next_stop[i] = if codons[i] == b'*' {
                i
            } else {
                next_stop[i + 1]
            };
        }

        // Prefix sum of internal 8-mer hits using raw (non-initiator) residues.
        let mut pref = vec![0usize; m + 1];
        if !oblin_aa8.is_empty() && m >= 8 {
            for i in 0..=m - 8 {
                let hit = usize::from(
                    encode_aa_8mer(&codons[i..i + 8]).is_some_and(|k| oblin_aa8.contains(&k)),
                );
                pref[i + 1] = pref[i] + hit;
            }
            for i in (m - 7)..m {
                pref[i + 1] = pref[i];
            }
        }

        for i in 0..m {
            if !starts[i] {
                continue;
            }
            let end = next_stop[i].min(i + max_codons);
            let len = end - i;
            if len == 0 {
                continue;
            }
            let hits = if oblin_aa8.is_empty() || len < 8 {
                0
            } else {
                let mut first = [0u8; 8];
                first[0] = b'M';
                first[1..8].copy_from_slice(&codons[i + 1..i + 8]);
                let first_hit =
                    usize::from(encode_aa_8mer(&first).is_some_and(|k| oblin_aa8.contains(&k)));
                let internal_hits = if len >= 9 {
                    pref[end - 7] - pref[i + 1]
                } else {
                    0
                };
                first_hit + internal_hits
            };

            if hits > best.0 || (hits == best.0 && len >= best.1) {
                let mut aa = Vec::with_capacity(len);
                aa.push(b'M');
                aa.extend_from_slice(&codons[i + 1..end]);
                let cand = String::from_utf8_lossy(&aa).into_owned();
                if hits > best.0 || len > best.1 || best.2.is_empty() || cand < best.2 {
                    *best = (hits, len, cand);
                }
            }
        }
    }
}

#[inline]
fn is_bacterial_start(codon: [u8; 3]) -> bool {
    matches!(
        (
            codon[0].to_ascii_uppercase(),
            codon[1].to_ascii_uppercase(),
            codon[2].to_ascii_uppercase()
        ),
        (b'A' | b'G' | b'T', b'T' | b'U', b'G')
    )
}

/// Checks if two RNA/DNA bases can form a Watson-Crick or G-U wobble pair.
#[inline]
fn can_pair(a: u8, b: u8) -> bool {
    matches!(
        (a.to_ascii_uppercase(), b.to_ascii_uppercase()),
        (b'A', b'T' | b'U')
            | (b'T' | b'U', b'A' | b'G')
            | (b'C', b'G')
            | (b'G', b'C' | b'T' | b'U')
    )
}

/// Computes the best circular rod-like self-complementarity score (`0.0..=1.0`)
/// using banded alignment along opposing arms of the circle (tolerating real internal bulges).
///
/// Score is normalized as `best_dp_score / (2 * arm_len)`, where perfect base pairing = `1.0`.
/// Random RNAs typically score ~0.25–0.36; true rod-like Obelisks score ~0.50–0.70+.
#[must_use]
pub fn rod_pairing_score(seq: &[u8]) -> f32 {
    const BAND: isize = 28;
    const WIDTH: usize = (2 * BAND + 1) as usize;
    let n = seq.len();
    if n < 100 {
        return 0.0;
    }
    let half = n / 2;
    let mut best_score = 0i32;

    // Coarse sweep every 16 nt, then refine ±12 nt around the best axis every 4 nt.
    let mut best_axis = 0usize;
    let mut prev = vec![0i32; WIDTH];
    let mut curr = vec![0i32; WIDTH];

    let eval_axis = |axis: usize, prev: &mut [i32], curr: &mut [i32]| -> i32 {
        prev.fill(i32::MIN / 4);
        prev[BAND as usize] = 0;
        let mut best_local = 0i32;
        for i in 1..half {
            let left = seq[(axis + i) % n];
            curr.fill(i32::MIN / 4);
            for d in -BAND..=BAND {
                let Some(j) = i.checked_add_signed(d) else {
                    continue;
                };
                if j == 0 || j >= half {
                    continue;
                }
                let right = seq[(axis + n - j) % n];
                let idx = (d + BAND) as usize;
                let pair_bonus = if can_pair(left, right) { 2 } else { -1 };
                let mut val = prev[idx] + pair_bonus;
                if idx + 1 < WIDTH {
                    // Gap in right arm (advance i, same j => d decreases by 1, came from d+1).
                    val = val.max(prev[idx + 1] - 2);
                }
                if idx > 0 {
                    // Gap in left arm (same i, advance j => d increases by 1, came from d-1).
                    val = val.max(curr[idx - 1] - 2);
                }
                curr[idx] = val;
                if i + 1 == half && val > best_local {
                    best_local = val;
                }
            }
            prev.swap_with_slice(curr);
        }
        best_local
    };

    let mut axis = 0usize;
    while axis < half {
        let s = eval_axis(axis, &mut prev, &mut curr);
        if s > best_score {
            best_score = s;
            best_axis = axis;
        }
        axis += 16;
    }

    // Refine around best_axis every 4 nt.
    for delta in [-12isize, -8, -4, 4, 8, 12] {
        let ax = if delta >= 0 {
            (best_axis + delta.unsigned_abs()) % half
        } else {
            (best_axis + half - (delta.unsigned_abs() % half)) % half
        };
        let s = eval_axis(ax, &mut prev, &mut curr);
        if s > best_score {
            best_score = s;
        }
    }

    (best_score.max(0) as f32) / ((2 * half) as f32)
}

/// Computes distinct 6-mer ratio (`0.0..=1.0`) to reject low-complexity / tandem repeats.
#[must_use]
pub fn complexity_6mer_ratio(seq: &[u8]) -> f32 {
    if seq.len() < 30 {
        return 0.0;
    }
    let mut seen = HashSet::with_capacity(seq.len().min(4096));
    let mut total = 0usize;
    for w in seq.windows(6) {
        let mut code = 0u16;
        let mut ok = true;
        for &b in w {
            if let Some(c) = encode_base(b) {
                code = (code << 2) | (c as u16);
            } else {
                ok = false;
                break;
            }
        }
        if ok {
            seen.insert(code);
            total += 1;
        }
    }
    if total == 0 {
        return 0.0;
    }
    seen.len() as f32 / (total.min(4096) as f32)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn revcomp_roundtrip() {
        let s = b"ACGTACGTNN";
        assert_eq!(revcomp(&revcomp(s)), s);
    }

    #[test]
    fn zero_stride_kmer_is_noop() {
        let mut count = 0usize;
        for_each_canonical_21mer(b"ACGTACGTACGTACGTACGTACGT", 0, |_| count += 1);
        assert_eq!(count, 0);
    }

    #[test]
    fn scan_circular_orfs_is_rotation_and_strand_invariant() {
        // Circle of length not divisible by 3 (100 % 3 == 1): upstream TTG before GTG canonical start.
        // GTG encodes 'M' only when initiated directly at GTG, matching the indexed 8-mer `MIKFTKLP`.
        let mut circle = String::new();
        circle.push_str("TGA"); // upstream stop
        circle.push_str("TTG"); // upstream alternate start (codon -4)
        circle.push_str("GCTGCTGCT"); // 3 spacer codons (AAA)
        circle.push_str("GTGATCAAATTCACTAAACTGCCA"); // GTG -> M I K F T K L P
        for _ in 0..20 {
            circle.push_str("GAA");
        }
        circle.push_str("TAA"); // stop
        circle.push_str("CCCCAC"); // +1 mod 3 padding (total = 3+3+9+24+60+3+6 = 108 -> add 1 = 109)
        circle.push('A');
        assert_eq!(circle.len() % 3, 1);

        let mut aa8 = HashSet::new();
        aa8.insert(encode_aa_8mer(b"MIKFTKLP").expect("valid 8-mer"));
        aa8.insert(encode_aa_8mer(b"IKFTKLPE").expect("valid 8-mer"));

        let b = circle.as_bytes();
        let baseline = scan_circular_orfs(b, &aa8);
        assert_eq!(baseline.0, 28, "canonical GTG start gives 28 aa");
        assert_eq!(
            baseline.2, 2,
            "must match initiator M 8-mer + internal 8-mer"
        );
        assert!(baseline.1.starts_with("MIKFTKLP"));

        for rot in [1, 2, 3, 5, 10, 14, 15, 20, 55, 107, 108] {
            let mut r = Vec::with_capacity(b.len());
            r.extend_from_slice(&b[rot..]);
            r.extend_from_slice(&b[..rot]);
            assert_eq!(
                scan_circular_orfs(&r, &aa8),
                baseline,
                "rotation {rot} diverged"
            );
            assert_eq!(
                scan_circular_orfs(&revcomp(&r), &aa8),
                baseline,
                "revcomp rotation {rot} diverged"
            );
        }
    }

    #[test]
    fn scan_linear_orfs_does_not_wrap_across_ends() {
        // Put ATG near the 3' end (11 codons) and TAA near the 5' end (20 codons) separated by
        // all-6-frame stop barriers (`TAATAGTGA` + revcomp `TCACTATTA`) so only a circular scan
        // joins the 3' and 5' fragments across the wrap boundary.
        let mut seq = String::new();
        for _ in 0..20 {
            seq.push_str("GCC"); // revcomp GGC (no stops/starts on frame 0)
        }
        seq.push_str("TAACTAACTAATTATTATTA"); // stops across all 3 fwd & 3 rev frames
        seq.push('C'); // pad length to multiple of 3 (60 + 20 + 1 = 81)
        seq.push_str("ATG");
        for _ in 0..10 {
            seq.push_str("GCC");
        }
        let empty = HashSet::new();
        let (circ_len, _, _) = scan_circular_orfs(seq.as_bytes(), &empty);
        let (lin_len, _, _) = scan_linear_orfs(seq.as_bytes(), &empty);
        assert_eq!(circ_len, 31, "circular scan wraps 11 + 20 codons");
        assert!(lin_len <= 11, "linear scan must not wrap: got {lin_len}");
    }

    #[test]
    fn rod_score_distinguishes_perfect_hairpin_from_random() {
        let mut half = Vec::new();
        let bases = *b"ACGT";
        let mut x = 1_234_567_u64;
        for _ in 0..500 {
            x = x.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            half.push(bases[((x >> 32) & 3) as usize]);
        }
        let mut hairpin = half.clone();
        hairpin.extend(revcomp(&half));
        let mut rand_seq = half;
        for _ in 0..500 {
            x = x.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            rand_seq.push(bases[((x >> 32) & 3) as usize]);
        }
        let s_rod = rod_pairing_score(&hairpin);
        let s_rand = rod_pairing_score(&rand_seq);
        assert!(s_rod > 0.90, "hairpin rod score too low: {s_rod}");
        assert!(s_rand < 0.45, "random rod score too high: {s_rand}");
    }
}

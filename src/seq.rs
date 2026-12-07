//! Sequence utilities: DNA encoding, reverse complement, 6-frame translation,
//! circular rod-like secondary structure scoring, and Shannon complexity.

use std::collections::HashSet;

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

/// Iterates canonical 21-mers (`min(fwd, rc)`) in a DNA sequence with the given stride.
pub fn for_each_canonical_21mer(seq: &[u8], stride: usize, mut f: impl FnMut(u64)) {
    const K: usize = 21;
    const MASK: u64 = (1u64 << (2 * K)) - 1;
    if seq.len() < K {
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
            rc = (rc >> 2) | (comp_code << (2 * (K - 1)));
            valid += 1;
            if valid >= K {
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
pub fn translate_codon(c: &[u8]) -> u8 {
    const TABLE: &[u8; 64] = b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
    let idx = match (encode_base(c[0]), encode_base(c[1]), encode_base(c[2])) {
        (Some(a), Some(b), Some(d)) => ((a << 4) | (b << 2) | d) as usize,
        _ => return b'X',
    };
    TABLE[idx]
}

/// Finds the longest open reading frame (aa) across all 6 frames on a circular DNA sequence,
/// returning `(longest_orf_aa_len, best_orf_seq, total_aa8_hits)` against known Oblin 8-mers.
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

    let mut best_len = 0usize;
    let mut best_orf = String::new();
    let mut best_hits = 0usize;

    for strand in [&doubled_fwd, &doubled_rc] {
        for frame in 0..3 {
            let mut pos = frame;
            let mut in_orf = false;
            let mut start_nt = 0usize;
            let mut aa = Vec::with_capacity(n / 3 + 1);
            while pos + 3 <= strand.len() {
                let codon = &strand[pos..pos + 3];
                let res = translate_codon(codon);
                if !in_orf {
                    if pos < n && is_bacterial_start(codon) {
                        in_orf = true;
                        start_nt = pos;
                        aa.clear();
                        aa.push(b'M');
                    }
                } else if res == b'*' || (pos - start_nt) >= n {
                    let hits = count_aa8_hits(&aa, oblin_aa8);
                    if hits > best_hits || (hits == best_hits && aa.len() > best_len) {
                        best_hits = hits;
                        best_len = aa.len();
                        best_orf = String::from_utf8_lossy(&aa).into_owned();
                    } else if aa.len() > best_len && best_hits == 0 {
                        best_len = aa.len();
                        best_orf = String::from_utf8_lossy(&aa).into_owned();
                    }
                    in_orf = false;
                    aa.clear();
                } else {
                    aa.push(res);
                }
                pos += 3;
            }
        }
    }
    (best_len, best_orf, best_hits)
}

#[inline]
fn is_bacterial_start(codon: &[u8]) -> bool {
    matches!(
        (
            codon[0].to_ascii_uppercase(),
            codon[1].to_ascii_uppercase(),
            codon[2].to_ascii_uppercase()
        ),
        (b'A' | b'G' | b'T', b'T' | b'U', b'G')
    )
}

fn count_aa8_hits(aa: &[u8], oblin_aa8: &HashSet<u64>) -> usize {
    if aa.len() < 8 || oblin_aa8.is_empty() {
        return 0;
    }
    aa.windows(8)
        .filter_map(encode_aa_8mer)
        .filter(|k| oblin_aa8.contains(k))
        .count()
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

    // Coarse sweep every 16 nt, then refine ±16 nt around the best axis every 4 nt.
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

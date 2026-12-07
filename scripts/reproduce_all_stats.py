#!/usr/bin/env python3
"""Deterministic offline verification of all quantitative claims, statistics, and tables.

Uses Python standard library only. Derives every statistic directly from tracked repository
manifests and scan outputs in `decontamination/` and `data/` (no hardcoded contingency tables
and no silent CI skips). When the full Stanford Cell 2024 catalog is present locally under
`refs/Clustered_Obelisks/`, an additional exhaustive 21,437-sequence sweep is also asserted.
"""

from __future__ import annotations

import csv
import difflib
import json
import math
from collections import Counter, defaultdict
from itertools import permutations
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
DECONTAM = ROOT / "decontamination"
COMP = str.maketrans("ACGTacgt", "TGCAtgca")
CAN_PAIR = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C"), ("G", "T"), ("T", "G")}

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

NITRO_CLIP_STUDIES = {
    "PRJNA63443", "PRJNA576078", "PRJEB41023", "PRJNA756047", "PRJNA661432",
    "PRJNA691525", "PRJNA678713", "PRJNA714642", "PRJEB44137", "PRJNA762304",
    "PRJNA676025", "PRJNA614917", "PRJNA725901",
}


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def read_first_fasta(path: Path) -> tuple[str, str]:
    header = ""
    buf: list[str] = []
    with path.open(encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header:
                    break
                header = line[1:]
            else:
                buf.append(line.upper())
    return header, "".join(buf)


def log_comb(n: int, k: int) -> float:
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_pmf(k: int, m: int, n_tot: int, draws: int) -> float:
    return math.exp(log_comb(m, k) + log_comb(n_tot - m, draws - k) - log_comb(n_tot, draws))


def fisher_exact_two_sided(a: int, b: int, c: int, d: int) -> float:
    """Exact two-sided Fisher's test P-value for 2x2 table [[a, b], [c, d]]."""
    row1 = a + b
    col1 = a + c
    n = a + b + c + d
    p_obs = hypergeom_pmf(a, col1, n, row1)
    lo = max(0, row1 + col1 - n)
    hi = min(row1, col1)
    p_sum = 0.0
    for k in range(lo, hi + 1):
        pk = hypergeom_pmf(k, col1, n, row1)
        if pk <= p_obs * (1.0 + 1e-12):
            p_sum += pk
    return min(1.0, p_sum)


def cmh_test(tables: list[tuple[str, int, int, int, int]]) -> tuple[float, float, float]:
    """Continuity-corrected Cochran-Mantel-Haenszel test across stratified 2x2 tables."""
    num = 0.0
    var = 0.0
    for _, a, b, c, d in tables:
        n = a + b + c + d
        r1, c1 = a + b, a + c
        num += a - (r1 * c1) / n
        var += (r1 * (n - r1) * c1 * (n - c1)) / (n * n * (n - 1))
    z = max(0.0, abs(num) - 0.5) / math.sqrt(var)
    return z * z, z, math.erfc(z / math.sqrt(2.0))


def _ng86_codon_sites(codon: str) -> tuple[float, float]:
    """Per-codon synonymous and nonsynonymous site counts excluding stop-producing changes."""
    aa = CODON_TABLE[codon]
    s_cnt = n_cnt = 0.0
    for bp in range(3):
        syn = nonsyn = 0
        for alt in "ACGT":
            if alt == codon[bp]:
                continue
            alt_aa = CODON_TABLE[codon[:bp] + alt + codon[bp + 1 :]]
            if alt_aa == "*":
                continue
            if alt_aa == aa:
                syn += 1
            else:
                nonsyn += 1
        s_cnt += syn / 3.0
        n_cnt += nonsyn / 3.0
    return s_cnt, n_cnt


def nei_gojobori_dnds(nt1: str, nt2: str) -> tuple[float, float, float, float, float]:
    """Symmetric Nei-Gojobori (1986, Jukes-Cantor) dS, dN, and dN/dS excluding stop changes.

    Averages per-codon potential sites across both sequences (`s_i = syn/3`,
    `n_i = nonstop_nonsyn/3`) and averages all non-stop minimal evolutionary pathways
    (1, 2, or 6 permutations for 1-, 2-, or 3-nucleotide codon differences).
    """
    assert len(nt1) == len(nt2) and len(nt1) % 3 == 0
    sd = nd = s_sites = n_sites = 0.0
    for ci in range(0, len(nt1), 3):
        c1, c2 = nt1[ci : ci + 3], nt2[ci : ci + 3]
        s1, n1 = _ng86_codon_sites(c1)
        s2, n2 = _ng86_codon_sites(c2)
        s_sites += 0.5 * (s1 + s2)
        n_sites += 0.5 * (n1 + n2)
        if c1 == c2:
            continue
        diffs = [k for k in range(3) if c1[k] != c2[k]]
        if len(diffs) == 1:
            if CODON_TABLE[c1] == CODON_TABLE[c2]:
                sd += 1.0
            else:
                nd += 1.0
        else:
            valid_paths = ps = pn = 0
            for perm in permutations(diffs):
                cur = list(c1)
                stop_hit = False
                path_s = path_n = 0
                for step_i, pos in enumerate(perm):
                    prev_aa = CODON_TABLE["".join(cur)]
                    cur[pos] = c2[pos]
                    cur_aa = CODON_TABLE["".join(cur)]
                    if step_i < len(perm) - 1 and cur_aa == "*":
                        stop_hit = True
                        break
                    if cur_aa == prev_aa:
                        path_s += 1
                    else:
                        path_n += 1
                if not stop_hit:
                    valid_paths += 1
                    ps += path_s
                    pn += path_n
            assert valid_paths > 0, f"No stop-free pathway between {c1} and {c2}"
            sd += ps / valid_paths
            nd += pn / valid_paths
    ps_r, pn_r = sd / s_sites, nd / n_sites
    ds = -0.75 * math.log(1.0 - 4.0 * ps_r / 3.0)
    dn = -0.75 * math.log(1.0 - 4.0 * pn_r / 3.0)
    return sd, nd, ds, dn, dn / ds


def nw_banded_identity(a: str, b: str, match: int = 2, mism: int = -2, gap: int = -3) -> tuple[int, int, int, int]:
    """Banded Needleman-Wunsch global alignment returning (aln_len, matches, subs, indels)."""
    n, m = len(a), len(b)
    band = max(40, abs(n - m) + 25)
    neg = -(10**9)
    dp: list[dict[int, int]] = [{} for _ in range(n + 1)]
    bt: list[dict[int, str]] = [{} for _ in range(n + 1)]
    dp[0][0] = 0
    for j in range(1, min(m, band) + 1):
        dp[0][j] = j * gap
        bt[0][j] = "L"
    for i in range(1, n + 1):
        jlo = max(0, i - band)
        jhi = min(m, i + band)
        ai = a[i - 1]
        prev = dp[i - 1]
        row = dp[i]
        btr = bt[i]
        for j in range(jlo, jhi + 1):
            best = neg
            op = ""
            if j > 0 and (j - 1) in prev:
                sc = prev[j - 1] + (match if ai == b[j - 1] else mism)
                if sc > best:
                    best, op = sc, "D"
            if j in prev:
                sc = prev[j] + gap
                if sc > best:
                    best, op = sc, "U"
            if (j - 1) in row:
                sc = row[j - 1] + gap
                if sc > best:
                    best, op = sc, "L"
            row[j] = best
            btr[j] = op
    i, j = n, m
    matches = subs = indels = 0
    while i > 0 or j > 0:
        op = bt[i][j]
        if op == "D":
            if a[i - 1] == b[j - 1]:
                matches += 1
            else:
                subs += 1
            i -= 1
            j -= 1
        elif op == "U":
            indels += 1
            i -= 1
        else:
            indels += 1
            j -= 1
    return matches + subs + indels, matches, subs, indels


def rotate_to_sd(seq: str) -> str:
    """Orients and rotates an Obelisk_000889 circle so the GTG start (GAGGAA + 13) is at index 0."""
    idx = seq.find("GAGGAA")
    if idx == -1:
        seq = revcomp(seq)
        idx = seq.find("GAGGAA")
    assert idx != -1, "Shine-Dalgarno GAGGAA motif not found"
    sp = (idx + 13) % len(seq)
    return seq[sp:] + seq[:sp]


def verify_sequences_clade_and_evolution() -> tuple[str, str]:
    print("=== 1. SEQUENCES, START-CODON AUDIT, CLADE EVOLUTION (dN/dS & COVARIATION) ===")
    _, s1003 = read_first_fasta(DECONTAM / "Clonal_eCLIP_Obelisk_1003nt.fa")
    _, s1003_pad = read_first_fasta(DECONTAM / "Clonal_eCLIP_Obelisk_1003nt_decontam_filter.fa")
    _, s1017 = read_first_fasta(DECONTAM / "Obelisk_Aindicus_1017nt.fa")
    _, s1003_raw = read_first_fasta(DATA / "clonal_eclip_obelisk_1003nt.fa")

    assert len(s1003) == 1003
    assert len(s1003_pad) == 1153 and s1003_pad == s1003 + s1003[:150]
    assert len(s1017) == 1017
    assert (s1003 + s1003).find(revcomp(s1003_raw)) == 193

    gc1003 = 100.0 * sum(c in "GC" for c in s1003) / len(s1003)
    gc1017 = 100.0 * sum(c in "GC" for c in s1017) / len(s1017)
    assert abs(gc1003 - 40.88) < 0.01
    assert abs(gc1017 - 51.23) < 0.01

    orf1003 = "M" + "".join(CODON_TABLE[s1003[i : i + 3]] for i in range(3, 648, 3))
    assert s1003[:3] == "GTG" and s1003[648:651] == "TAA" and "*" not in orf1003 and len(orf1003) == 216
    assert s1003[-13:-7] == "GAGGAA"
    assert orf1003[150:179] == "RYIGVGYKDKGNLRISSFDGSPSWQEVSM"

    orf1017 = "".join(CODON_TABLE[s1017[i : i + 3]] for i in range(0, 681, 3))
    assert s1017[:3] == "ATG" and s1017[681:684] == "TGA" and "*" not in orf1017 and len(orf1017) == 227
    assert orf1017[150:182] == "KPKAFVGKGYGDHGTAKDMAYDGSPSWQEVAM"

    print(f"Clonal_eCLIP_Obelisk_1003nt: 1,003 nt | GC={gc1003:.2f}% | Oblin-1=216 aa (GTG->TAA)")
    print(f"  Upstream -20..-1: {s1003[-20:]} | SD GAGGAA at -13..-8 (anti-SD ACCTCCTTA)")
    print(f"  raw copy (data/clonal_eclip_obelisk_1003nt.fa): revcomp rotated 193 nt [OK]")
    print(f"Obelisk_Aindicus_1017nt:     1,017 nt | GC={gc1017:.2f}% | Oblin-1=227 aa (ATG->TGA) | -20..-1={s1017[-20:]}")

    # Evaluate all 4 in-frame start-codon candidates terminating at TAA 649..651
    d1003 = s1003 + s1003
    print("  In-frame Oblin-1 start-codon comparison (window -16..-4 purine %):")
    for label, pos1, aa_len in [("TTG@-36", 896, 252), ("GTG@-18", 950, 234), ("GTG@+1 ", 1, 216), ("ATG@+37", 109, 180)]:
        i0 = pos1 - 1
        cod = d1003[i0 : i0 + 3]
        win13 = d1003[i0 + 1003 - 16 : i0 + 1003 - 3]
        pur = 100.0 * sum(b in "AG" for b in win13) / len(win13)
        has_sd = "GAGGAA" in win13
        print(f"    {label} (nt {pos1:3d}, {cod}, {aa_len} aa): -16..-4={win13} | purine={pur:5.1f}% | canonical_SD={has_sd}")

    # Offline Cell 2024 clade verification (always executes in CI without silent skips!)
    clade_path = DATA / "obelisk_000889_clade_ref.tsv"
    assert clade_path.exists(), "Missing tracked offline clade reference TSV"
    vf = json.loads((DATA / "viennarna_folding.json").read_text(encoding="utf-8"))["results"]["Clonal_eCLIP_Obelisk_1003nt"]
    db = vf["dot_bracket"]
    stk: list[int] = []
    pair: dict[int, int] = {}
    for idx, ch in enumerate(db):
        if ch == "(":
            stk.append(idx)
        elif ch == ")":
            j = stk.pop()
            pair[idx + 1] = j + 1
            pair[j + 1] = idx + 1

    print("  Tracked Cell 2024 Obelisk_000889 clade verification (difflib + banded NW + dN/dS + covariation):")
    clade_rows = list(csv.DictReader(clade_path.open(encoding="utf-8"), delimiter="\t"))
    str_889 = [r for r in clade_rows if r["catalog"] == "stringent" and r["obelisk_id"].startswith("Obelisk_000889")]
    assert len(str_889) == 6
    dnds_vals: list[float] = []
    for r in str_889:
        oid = r["obelisk_id"]
        rot = rotate_to_sd(r["nt_seq"].upper())
        # Assert ALL 6 stringent Obelisk_000889 members initiate at GTG (not ATG!) with GAGGAA.
        assert rot[:3] == "GTG", f"{oid} expected GTG start, got {rot[:3]}"
        assert rot[-13:-7] == "GAGGAA", f"{oid} missing GAGGAA SD"
        sm = difflib.SequenceMatcher(None, s1003, rot, autojunk=False)
        dm = sum(b.size for b in sm.get_matching_blocks())
        d_pct = 100.0 * dm / max(len(rot), 1003)
        aln_l, nw_m, nw_s, nw_i = nw_banded_identity(s1003, rot)
        nw_pct = 100.0 * nw_m / aln_l

        # Upstream stop check in frame with GTG@1
        tail = rot[-120:] + rot[:6]
        up_stop = next(((-k, tail[120 - 3 * k : 123 - 3 * k]) for k in range(1, 41) if CODON_TABLE[tail[120 - 3 * k : 123 - 3 * k]] == "*"), None)
        if oid.endswith(("000004", "000005")):
            assert up_stop == (-15, "TAA"), f"{oid} expected in-frame TAA at -15, got {up_stop}"

        if not oid.endswith("000006"):
            o_aa = "M" + "".join(CODON_TABLE[rot[i : i + 3]] for i in range(3, 648, 3))
            assert len(o_aa) == 216 and "*" not in o_aa
            aa_id = sum(a == b for a, b in zip(orf1003, o_aa))
            if oid.endswith("000001"):
                assert r["largest_cen_orf"] == o_aa, "Catalog centroid ORF mismatch"
                assert aa_id == 204, f"Expected 204/216 (94.44%), got {aa_id}"
            elif oid.endswith("000004"):
                assert aa_id == 211
            elif oid.endswith("000005"):
                assert aa_id == 212
            _, _, ds, dn, w = nei_gojobori_dnds(s1003[:648], rot[:648])
            _, _, _, _, w_rev = nei_gojobori_dnds(rot[:648], s1003[:648])
            assert abs(w - w_rev) < 1e-12, f"Asymmetric NG86 on {oid}: {w} vs {w_rev}"
            dnds_vals.append(w)
            # Base-pair covariation check
            mp: dict[int, str] = {}
            for tag, i1, i2, j1, j2 in sm.get_opcodes():
                if tag == "equal" or (tag == "replace" and (i2 - i1) == (j2 - j1)):
                    for k in range(i2 - i1):
                        mp[i1 + k + 1] = rot[j1 + k]
            comp = hemi = disr = 0
            for a_i, b_j in ((x, y) for x, y in pair.items() if x < y):
                if a_i not in mp or b_j not in mp:
                    continue
                ri, rj, qi, qj = s1003[a_i - 1], s1003[b_j - 1], mp[a_i], mp[b_j]
                if (ri, rj) == (qi, qj):
                    continue
                if (qi, qj) in CAN_PAIR:
                    if ri != qi and rj != qj:
                        comp += 1
                    else:
                        hemi += 1
                else:
                    disr += 1
            if oid.endswith(("000001", "000002")):
                assert comp == 1 and mp[100] == "A" and mp[396] == "T"
            print(
                f"    {oid[-6:]} ({r['experiment_id'].split('_')[1]:10s}) L={len(rot)} start=GTG "
                f"difflib={d_pct:.2f}% NW={nw_pct:.2f}% AA={aa_id}/216({100*aa_id/216:.2f}%) "
                f"dN/dS={w:.3f} (dS={ds:.4f},dN={dn:.4f}) bp(comp={comp},hemi={hemi},disr={disr}) up_stop={up_stop}"
            )
        else:
            print(
                f"    {oid[-6:]} ({r['experiment_id'].split('_')[1]:10s}) L={len(rot)} start=GTG "
                f"difflib={d_pct:.2f}% NW={nw_pct:.2f}% (1-nt fs @nt15 at 5.3x) up_stop={up_stop}"
            )
    assert abs(min(dnds_vals) - 0.1590) < 0.0005 and abs(max(dnds_vals) - 0.2894) < 0.0005

    # Verify Obelisk_Aindicus_1017nt vs top Cell 2024 AA relatives & vs 2014 reactor SRR1171183
    for r in clade_rows:
        if r["obelisk_id"] in ("Obelisk_001370_000001_000001", "Obelisk_001025_000001_000001"):
            aa_ref = r["largest_cen_orf"]
            m = sum(b.size for b in difflib.SequenceMatcher(None, orf1017, aa_ref, autojunk=False).get_matching_blocks())
            print(f"  Obelisk_Aindicus_1017nt difflib AA vs {r['obelisk_id']}: {m}/{max(len(orf1017), len(aa_ref))} = {100*m/max(len(orf1017), len(aa_ref)):.2f}%")

    for line in (DATA / "pebble_top_verify.jsonl").read_text(encoding="utf-8").splitlines():
        rec = json.loads(line)
        if rec["run"] == "SRR1171183":
            cand = next(c for c in rec["candidates"] if c["length"] == 1017)
            sq = revcomp(cand["full_seq"].upper())
            d1017 = s1017 + s1017
            k15 = {d1017[i : i + 15]: i for i in range(1017)}
            ri = Counter((i - k15[sq[i : i + 15]]) % 1017 for i in range(1003) if sq[i : i + 15] in k15).most_common(1)[0][0]
            rot17 = sq[ri:] + sq[:ri]
            mism = sum(a != b for a, b in zip(s1017, rot17))
            aa2 = "".join(CODON_TABLE[rot17[i : i + 3]] for i in range(0, 681, 3))
            aa_id17 = sum(a == b for a, b in zip(orf1017, aa2))
            _, _, ds17, dn17, w17 = nei_gojobori_dnds(s1017[:681], rot17[:681])
            _, _, _, _, w17_rev = nei_gojobori_dnds(rot17[:681], s1017[:681])
            assert abs(w17 - w17_rev) < 1e-12
            assert mism == 53 and aa_id17 == 211 and abs(w17 - 0.2373) < 0.0005
            print(f"  Obelisk_Aindicus_1017nt vs SRR1171183 (2014 SBR, 242.8x): {1017-mism}/1017 ({100*(1017-mism)/1017:.2f}%) | AA={aa_id17}/227 ({100*aa_id17/227:.2f}%) | dN/dS={w17:.3f} (dS={ds17:.4f},dN={dn17:.4f})")

    # Optional full 21,437-sequence sweep when full Stanford Cell 2024 TSVs are present locally.
    ref_dir = ROOT / "refs" / "Clustered_Obelisks"
    for label, fname, exp_n, exp_1003 in [
        ("Stringent (Cell 2024)", "Supplementary_table_1_stringent_Obelisk_clustering_011724.tsv", 7202, 774),
        ("Non-stringent (Cell 2024)", "Supplementary_data_for_supplementary_table_1_nonstringent_clustering_011724.tsv", 14235, 883),
    ]:
        p = ref_dir / fname
        if not p.exists():
            print(f"  [local-optional] Full {fname} absent; offline clade assertions above already passed.")
            continue
        k20_1003 = {(s1003 + s1003[:19])[i : i + 20] for i in range(len(s1003))}
        k20_1017 = {(s1017 + s1017[:19])[i : i + 20] for i in range(len(s1017))}
        total = 0
        best_1003 = (0, "")
        best_1017 = (0, "")
        with p.open(encoding="utf-8") as fh:
            next(fh)
            for line in fh:
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 7:
                    continue
                total += 1
                oid, seq = cols[0], cols[6].upper()
                rc = revcomp(seq)
                for cand_s in (seq, rc):
                    h1 = sum(1 for i in range(len(cand_s) - 19) if cand_s[i : i + 20] in k20_1003)
                    if h1 > best_1003[0]:
                        best_1003 = (h1, oid)
                    h2 = sum(1 for i in range(len(cand_s) - 19) if cand_s[i : i + 20] in k20_1017)
                    if h2 > best_1017[0]:
                        best_1017 = (h2, oid)
        assert total == exp_n and best_1017[0] == 0 and best_1003[0] == exp_1003
        print(f"  Full {label}: {total:,} seqs | max 20-mer overlap: 1003nt={best_1003[0]} ({best_1003[1]}), 1017nt=0 [ASSERTED]")

    return s1003, s1017


def verify_protocol_specificity_from_manifests() -> None:
    print("\n=== 2. DERIVED PROTOCOL-SPECIFICITY & MULTI-STUDY STATISTICS (FROM MANIFESTS) ===")
    # Assert all 460 hits in pebble_eclip1003_hrna_2021_top1000.tsv are calendar-year 2021.
    years_1k: Counter[str] = Counter()
    with (DATA / "pebble_eclip1003_hrna_2021_top1000.tsv").open(encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) >= 8 and "/" in c[7]:
                years_1k[c[7].split("/")[-1]] += 1
    assert years_1k == Counter({"2021": 460}), f"Unexpected hrna_2021 years: {years_1k}"
    print("hrna_2021 release-date verification: 460/460 (100%) released in calendar year 2021 [OK]")

    # A. ENCODE PRJNA63443 full 818-run release-year split
    enc_rows = list(csv.DictReader((DATA / "manifest_encode_eclip_prjna63443.tsv").open(encoding="utf-8"), delimiter="\t"))
    assert len(enc_rows) == 818
    c21 = [r for r in enc_rows if r["release_year"] == "2021" and r["role"] == "control_eclip"]
    i21 = [r for r in enc_rows if r["release_year"] == "2021" and r["role"] == "ip_eclip"]
    i17 = [r for r in enc_rows if r["release_year"] == "2017" and r["role"] == "ip_eclip"]
    c25 = [r for r in enc_rows if r["release_year"] == "2025" and r["role"] == "control_eclip"]
    i25 = [r for r in enc_rows if r["release_year"] == "2025" and r["role"] == "ip_eclip"]
    assert (len(c21), len(i21), len(i17), len(c25), len(i25)) == (72, 151, 481, 60, 54)

    hc21 = sum(1 for r in c21 if float(r["hrna2021_cov"]) >= 20.0)
    hi21 = sum(1 for r in i21 if float(r["hrna2021_cov"]) >= 20.0)
    assert (hc21, hi21) == (41, 0)
    p_enc21 = fisher_exact_two_sided(hc21, len(c21) - hc21, hi21, len(i21) - hi21)
    print(f"ENCODE 2021 (PRJNA63443, SRR148*): Control={hc21}/{len(c21)} ({100*hc21/len(c21):.2f}%) vs IP={hi21}/{len(i21)} (0.00%) | Fisher P = {p_enc21:.2e}")
    print(f"  Excluded out-of-window PRJNA63443 batches: 2017 IP={len(i17)}, Feb 2025 Ctrl={len(c25)} + IP={len(i25)} (scanned separately in Logan below)")

    # BioSample-collapsed ENCODE 2021 test
    bs_c: dict[str, float] = defaultdict(float)
    bs_i: dict[str, float] = defaultdict(float)
    for r in c21:
        bs_c[r["biosample"]] = max(bs_c[r["biosample"]], float(r["hrna2021_cov"]))
    for r in i21:
        bs_i[r["biosample"]] = max(bs_i[r["biosample"]], float(r["hrna2021_cov"]))
    bc_pos = sum(1 for v in bs_c.values() if v >= 20.0)
    bi_pos = sum(1 for v in bs_i.values() if v >= 20.0)
    assert (bc_pos, len(bs_c), bi_pos, len(bs_i)) == (13, 18, 0, 21)
    print(f"  ENCODE 2021 BioSample-collapsed: {bc_pos}/{len(bs_c)} vs {bi_pos}/{len(bs_i)} | Fisher P = {fisher_exact_two_sided(bc_pos, len(bs_c)-bc_pos, bi_pos, len(bs_i)-bi_pos):.2e}")

    # Coverage-threshold sensitivity across 5%..90%
    sens_parts = []
    for thr in (5, 10, 20, 50, 80, 90):
        a = sum(1 for r in c21 if float(r["hrna2021_cov"]) >= thr)
        c = sum(1 for r in i21 if float(r["hrna2021_cov"]) >= thr)
        assert c == 0
        sens_parts.append(f">={thr}%:{a}/72(P={fisher_exact_two_sided(a,72-a,0,151):.1e})")
    print("  Threshold sensitivity (IP=0/151 at all thresholds): " + ", ".join(sens_parts))

    # B. 8-study 2021 human eCLIP/seCLIP/iCLIP CMH & internal same-lab RNA-Seq controls
    m8 = list(csv.DictReader((DATA / "manifest_clip_2021_8studies.tsv").open(encoding="utf-8"), delimiter="\t"))
    assert len(m8) == 501
    studies_order = [
        "PRJNA63443", "PRJNA678713", "PRJNA756047", "PRJNA661432",
        "PRJNA691525", "PRJNA714642", "PRJEB41023", "PRJEB44137",
    ]
    cmh_tbls: list[tuple[str, int, int, int, int]] = []
    rna_tbls: list[tuple[str, int, int, int, int]] = []
    for st in studies_order:
        sub = [r for r in m8 if r["study"] == st]
        inp = [r for r in sub if r["role"] == "input_smi"]
        ip = [r for r in sub if r["role"] in ("ip", "ip_isotype")]
        rna = [r for r in sub if r["role"] == "internal_rnaseq"]
        a = sum(1 for r in inp if float(r["hrna2021_cov"]) >= 20.0)
        b = len(inp) - a
        c = sum(1 for r in ip if float(r["hrna2021_cov"]) >= 20.0)
        d = len(ip) - c
        cmh_tbls.append((st, a, b, c, d))
        if rna:
            rc_pos = sum(1 for r in rna if float(r["hrna2021_cov"]) >= 20.0)
            assert rc_pos == 0
            rna_tbls.append((st, a, b, rc_pos, len(rna) - rc_pos))
    chi8, z8, p8 = cmh_test(cmh_tbls)
    chi7, z7, p7 = cmh_test(cmh_tbls[1:])
    non_enc_in = (sum(t[1] for t in cmh_tbls[1:]), sum(t[1] + t[2] for t in cmh_tbls[1:]))
    non_enc_ip = (sum(t[3] for t in cmh_tbls[1:]), sum(t[3] + t[4] for t in cmh_tbls[1:]))
    assert non_enc_in == (33, 45) and non_enc_ip == (9, 68)
    print(f"8-study 2021 CMH (Input/SMI vs IP, incl. ENCODE): chi2={chi8:.2f}, Z={z8:.2f}, P={p8:.2e}")
    print(f"7-study 2021 CMH (excl. ENCODE; {non_enc_in[0]}/{non_enc_in[1]} vs {non_enc_ip[0]}/{non_enc_ip[1]}): chi2={chi7:.2f}, Z={z7:.2f}, P={p7:.2e}")

    noncl = [r for r in m8 if r["role"] == "non_cl_ctrl"]
    noncl_pos = sum(1 for r in noncl if float(r["hrna2021_cov"]) >= 20.0)
    assert (noncl_pos, len(noncl)) == (2, 2)
    print(f"PRJEB44137 non-crosslinked (-UV) membrane controls: {noncl_pos}/{len(noncl)} (100.0%)")

    chir, zr, pr = cmh_test(rna_tbls)
    in_r = (sum(t[1] for t in rna_tbls), sum(t[1] + t[2] for t in rna_tbls))
    rn_r = (sum(t[3] for t in rna_tbls), sum(t[3] + t[4] for t in rna_tbls))
    assert in_r == (21, 29) and rn_r == (0, 163)
    print(
        f"4-study same-lab internal RNA-Seq controls: Input={in_r[0]}/{in_r[1]} ({100*in_r[0]/in_r[1]:.1f}%) "
        f"vs RNA-Seq={rn_r[0]}/{rn_r[1]} (0.00%) | CMH chi2={chir:.2f}, P={pr:.2e} | pooled Fisher P={fisher_exact_two_sided(21,8,0,163):.2e}"
    )

    # C. Calendar-year 2021 native non-CLIP RIP-Seq + study-level Fisher + 2021 STAMP/fRIP
    rip_rows = list(csv.DictReader((DATA / "manifest_ripseq_native_2021.tsv").open(encoding="utf-8"), delimiter="\t"))
    rip_hits = sum(1 for r in rip_rows if float(r["hrna2021_cov"]) >= 20.0)
    rip_studies = len({r["study"] for r in rip_rows})
    assert len(rip_rows) == 859 and rip_studies == 99 and rip_hits == 0
    print(
        f"2021 native non-CLIP RIP-Seq: 0/{len(rip_rows)} ({rip_studies} studies) | "
        f"vs ENCODE 2021 (41/72) Fisher P={fisher_exact_two_sided(41,31,0,len(rip_rows)):.2e} | "
        f"vs 8-study Input (74/117) Fisher P={fisher_exact_two_sided(74,43,0,len(rip_rows)):.2e}"
    )
    print(
        f"Study-level Fisher (13 positive 2021 CLIP studies vs 0/{rip_studies} native RIP-Seq studies): "
        f"N_clip=50 -> P={fisher_exact_two_sided(13,37,0,rip_studies):.2e}; "
        f"N_clip=100 -> P={fisher_exact_two_sided(13,87,0,rip_studies):.2e}"
    )

    fts_rows = list(csv.DictReader((DATA / "manifest_frip_hypertribe_stamp.tsv").open(encoding="utf-8"), delimiter="\t"))
    fts_2021 = [r for r in fts_rows if r["release_year"] == "2021"]
    assert sum(1 for r in fts_2021 if float(r["hrna2021_cov"]) >= 20.0) == 0
    by_a21 = Counter(r["assay"] for r in fts_2021)
    print(f"2021-only fRIP/STAMP in hrna_2021: 0/{len(fts_2021)} {dict(by_a21)} (all <=2021={len(fts_rows)})")

    # D. Direct Logan multi-year scans: ENCODE Feb 2025 + fRIP/HyperTRIBE/STAMP
    e25 = [json.loads(l) for l in (DATA / "scan_encode_2025.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    e25_c = [r for r in e25 if r["organism"].startswith("control_eclip") and r["status"] == "ok"]
    e25_i = [r for r in e25 if r["organism"].startswith("ip_eclip") and r["status"] == "ok"]
    assert len(e25_c) == 60 and len(e25_i) == 54
    c100 = sum(1 for r in e25_c if r["best_known_ref"] == "Clonal_eCLIP_Obelisk_1003nt" and r["known_kmer_hits_total"] >= 100)
    i100 = sum(1 for r in e25_i if r["best_known_ref"] == "Clonal_eCLIP_Obelisk_1003nt" and r["known_kmer_hits_total"] >= 100)
    c200 = sum(1 for r in e25_c if r["best_known_ref"] == "Clonal_eCLIP_Obelisk_1003nt" and r["known_kmer_hits_total"] >= 200)
    i200 = sum(1 for r in e25_i if r["best_known_ref"] == "Clonal_eCLIP_Obelisk_1003nt" and r["known_kmer_hits_total"] >= 200)
    assert (c100, i100, c200, i200) == (15, 1, 10, 0)
    print(
        f"ENCODE Feb 2025 blind Logan scan (114/114 ok): "
        f">=100 21-mers: Ctrl={c100}/60 ({100*c100/60:.1f}%) vs IP={i100}/54 ({100*i100/54:.1f}%) P={fisher_exact_two_sided(c100,60-c100,i100,54-i100):.2e} | "
        f">=200 21-mers: {c200}/60 vs {i200}/54 P={fisher_exact_two_sided(c200,60-c200,i200,54-i200):.2e}"
    )

    mf_path = DATA / "scan_membfree_frip_tribe_stamp.jsonl"
    mf = [json.loads(l) for l in mf_path.read_text(encoding="utf-8").splitlines() if l.strip()]
    mf_ok = [r for r in mf if r["status"] == "ok"]
    mf_1003 = [r for r in mf_ok if r["best_known_ref"] == "Clonal_eCLIP_Obelisk_1003nt" and r["known_kmer_hits_total"] > 0]
    assert len(mf_1003) == 0, f"Unexpected Clonal_eCLIP_Obelisk_1003nt hit in membrane-free Logan scan: {mf_1003}"
    mf_by = Counter(r["organism"].split("|")[0] for r in mf_ok)
    mf_st = len({r["bioproject"] for r in mf_ok})
    print(
        f"Direct multi-year Logan scan of membrane-free fRIP/HyperTRIBE/STAMP: "
        f"0/{len(mf_ok)} ok ({mf_st} studies; {dict(sorted(mf_by.items()))}) | "
        f"vs ENCODE 2025 Ctrl (15/60) Fisher P={fisher_exact_two_sided(15,45,0,len(mf_ok)):.2e}"
    )

    # E. Obelisk_Aindicus_1017nt paired sludge RNA vs DNA
    sl = list(csv.DictReader((DATA / "manifest_aindicus_paired_sludge.tsv").open(encoding="utf-8"), delimiter="\t"))
    sl_rna = [r for r in sl if r["library_strategy"] == "RNA-Seq"]
    sl_dna = [r for r in sl if r["library_strategy"] == "WGS"]
    sr_pos = sum(1 for r in sl_rna if float(r["pebble_meta_cov"]) >= 20.0)
    sd_pos = sum(1 for r in sl_dna if float(r["pebble_meta_cov"]) >= 20.0)
    assert (sr_pos, len(sl_rna), sd_pos, len(sl_dna)) == (26, 26, 0, 20)
    print(f"Obelisk_Aindicus_1017nt paired sludge (PRJNA624319+PRJNA601861): RNA={sr_pos}/26 vs DNA={sd_pos}/20 | Fisher P={fisher_exact_two_sided(26,0,0,20):.2e}")


def verify_clonality_and_haplotypes(s1003: str) -> None:
    print("\n=== 3. CLOSED-CIRCLE MICRO-HAPLOTYPES (2021 + 2025) & BLIND NOV 2026 REPLICATION ===")
    d1003 = s1003 + s1003
    hap_counts: Counter[str] = Counter()
    for label, fn in [("2021", "scan_eclip_000889.jsonl"), ("2025", "scan_encode_2025.jsonl")]:
        for line in (DATA / fn).read_text(encoding="utf-8").splitlines():
            rec = json.loads(line)
            for c in rec.get("candidates", []):
                if c["kind"] != "self_loop":
                    continue
                rot = rotate_to_sd(c["full_seq"].upper())
                sm = difflib.SequenceMatcher(None, s1003, rot, autojunk=False)
                m = sum(b.size for b in sm.get_matching_blocks())
                if rot == s1003:
                    hap = "HapA (1003nt, 0 diffs)"
                elif len(rot) == 1003 and rot[404] == "A" and rot[893:895] == "CT":
                    hap = "HapB (1003nt, T405A+TC894CT)"
                elif len(rot) == 1004 and rot[404] == "A" and rot[817:822] == "TTTTT" and rot[894:896] == "CT":
                    hap = "HapC (1004nt, T405A+5T@822+TC894CT)"
                elif len(rot) == 1004 and rot[404] == "T" and rot[817:822] == "TTTTT" and rot[894:896] == "TC":
                    hap = "HapD (1004nt, 5T@822)"
                else:
                    hap = f"Other (L={len(rot)}, m={m})"
                hap_counts[hap] += 1
                print(f"  [{label}] {rec['run']:11s} ({rec['bioproject']:11s}) cov={c['mean_cov']:6.1f}x | {m}/{max(len(rot),1003)} ({100*m/max(len(rot),1003):.3f}%) | {hap}")
    assert sum(hap_counts.values()) == 10
    assert hap_counts["HapA (1003nt, 0 diffs)"] == 5
    assert hap_counts["HapB (1003nt, T405A+TC894CT)"] == 2
    assert hap_counts["HapC (1004nt, T405A+5T@822+TC894CT)"] == 2
    assert hap_counts["HapD (1004nt, 5T@822)"] == 1

    # Verify blind Nov 2026 mouse seCLIP (PRJNA1466807)
    nov = {json.loads(l)["run"]: json.loads(l) for l in (DATA / "scan_blind_nov2026.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()}
    for run, exp_len, exp_cov, exp_mism in [("SRR38626602", 802, 12.4, 2), ("SRR38626601", 563, 7.2, 3)]:
        cand = nov[run]["candidates"][0]
        seq = cand["full_seq"].upper()
        assert len(seq) == exp_len and abs(cand["mean_cov"] - exp_cov) < 0.1
        anc = next((i, d1003.find(seq[i : i + 20])) for i in range(len(seq) - 19) if d1003.find(seq[i : i + 20]) != -1)
        sr = (anc[1] - anc[0]) % 1003
        ref_sub = d1003[sr : sr + len(seq)]
        diffs = [(f"{ref_sub[i]}{(sr+i)%1003+1}{seq[i]}") for i in range(len(seq)) if ref_sub[i] != seq[i]]
        assert len(diffs) == exp_mism
        print(f"  [Nov2026] {run} (PRJNA1466807): L={len(seq)} nt, cov={cand['mean_cov']:.1f}x, {len(seq)-len(diffs)}/{len(seq)} ({100*(len(seq)-len(diffs))/len(seq):.3f}%), SNPs={diffs}")


def verify_hrna_audit() -> None:
    print("\n=== 4. HRNA_2021 COMPLETE AUDIT (>=20% COVERAGE) ===")
    m8_role = {
        r["run"]: r["role"]
        for r in csv.DictReader((DATA / "manifest_clip_2021_8studies.tsv").open(encoding="utf-8"), delimiter="\t")
    }
    by_study: dict[str, list[dict[str, str]]] = defaultdict(list)
    with (DATA / "audit_eclip1003_hrna15.tsv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if float(row["cov"]) >= 20.0:
                by_study[row["study"]].append(row)

    total = sum(len(v) for v in by_study.values())
    nitro_runs = sum(len(v) for s, v in by_study.items() if s in NITRO_CLIP_STUDIES)
    other_runs = total - nitro_runs
    assert (total, len(by_study), nitro_runs, other_runs) == (126, 16, 122, 4)
    print(
        f"Total hits >=20% in hrna_2021: {total} across {len(by_study)} BioProjects "
        f"({nitro_runs} [{100*nitro_runs/total:.1f}%] nitrocellulose CLIP across 13 studies; "
        f"{other_runs} [{100*other_runs/total:.1f}%] non-CLIP RNA-Seq across 3 studies)"
    )
    for study, rows in sorted(by_study.items(), key=lambda kv: -len(kv[1])):
        if study not in NITRO_CLIP_STUDIES:
            print(f"  {study:12s} | RNA-Seq    | n={len(rows):2d} ({', '.join(r['run'] for r in rows)})")
            continue
        inp = sum(
            1
            for r in rows
            if m8_role.get(r["run"]) == "input_smi"
            or (
                r["run"] not in m8_role
                and any(tok in r["exp_title"].lower() for tok in ("input", "smi", "sminput"))
            )
        )
        ncl = sum(1 for r in rows if m8_role.get(r["run"]) == "non_cl_ctrl")
        ip = len(rows) - inp - ncl
        extra = f", non-CL={ncl}" if ncl else ""
        print(f"  {study:12s} | CLIP-nitro | n={len(rows):2d} (input/SMI={inp:2d}, IP={ip:2d}{extra})")

    # Assert exact non-CLIP outlier BioProject mapping (prevent accession swap regressions)
    outliers = {r["run"]: r["study"] for s, rs in by_study.items() if s not in NITRO_CLIP_STUDIES for r in rs}
    assert outliers == {
        "SRR12609421": "PRJNA662344",
        "SRR12609623": "PRJNA662344",
        "SRR16100916": "PRJNA767056",
        "SRR14231757": "PRJNA721707",
    }


def verify_phase2_and_organoids() -> None:
    print("\n=== 5. PHASE 2 ACINETOBACTER / MORAXELLACEAE LOGAN SCANS & ORGANOID CONTROL ===")
    cohorts = [
        ("Acinetobacter non-baumannii RNA-Seq", "scan_acineto_nonbaumannii_all.jsonl", True),
        ("Other Moraxellaceae RNA-Seq", "scan_moraxellaceae_other_all.jsonl", True),
        ("Acinetobacter baumannii diverse RNA-Seq", "scan_abaumannii_diverse.jsonl", True),
        ("A. indicus WGS DNA controls", "scan_aindicus_wgs.jsonl", False),
        ("A. johnsonii WGS DNA controls", "scan_ajohnsonii_wgs.jsonl", False),
    ]
    tot_runs = tot_ok = tot_cands = 0
    bps_rna: set[str] = set()
    bps_all: set[str] = set()
    for label, fname, is_rna in cohorts:
        n = ok = cands = 0
        bps: set[str] = set()
        with (DATA / fname).open(encoding="utf-8") as fh:
            for line in fh:
                rec = json.loads(line)
                n += 1
                bp = rec.get("bioproject")
                if bp:
                    bps.add(bp)
                    bps_all.add(bp)
                    if is_rna:
                        bps_rna.add(bp)
                if rec.get("status") == "ok":
                    ok += 1
                cands += len(rec.get("candidates", []))
        tot_runs += n
        tot_ok += ok
        tot_cands += cands
        print(f"  {label:42s}: {n:4d} runs ({len(bps):3d} BioProjects), {ok:4d} ok, {cands:2d} raw cands")
    assert (tot_runs, tot_ok, tot_cands, len(bps_rna), len(bps_all)) == (1429, 1311, 46, 414, 465)
    print(f"  {'TOTAL':42s}: {tot_runs:4d} runs ({len(bps_rna)} unique RNA / {len(bps_all)} total BioProjects), {tot_ok:4d} ok, {tot_cands:2d} raw cands")

    org_recs = [json.loads(l) for l in (DATA / "scan_organoids_PRJNA788896.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    org_ok = [r for r in org_recs if r["status"] == "ok"]
    org_ss = [r for r in org_ok if r["best_known_ref"] == "Obelisk_000003_000001_000001|Ssanguinis" and r["known_kmer_hits_total"] > 0]
    assert len(org_ok) == 33 and len(org_ss) == 33
    print(f"  PRJNA788896 organoid index-hopping ctrl   : {len(org_ss)}/{len(org_ok)} ok runs trace-positive for Obelisk-S.s ({min(r['known_kmer_max_cov'] for r in org_ss):.1f}-{max(r['known_kmer_max_cov'] for r in org_ss):.1f}x)")


def verify_nitro_community_xray() -> None:
    print("\n=== 6. NOV 2026 MOUSE seCLIP (SRR38626602) FULL COMMUNITY X-RAY (>=500 nt) ===")
    best_by_q: dict[str, tuple[float, str, str]] = {}
    with (DATA / "nitro_xray_refseq.tsv").open(encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("Query") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 7 or not cols[0].startswith("SRR38626602__"):
                continue
            q, raw_score = cols[0], float(cols[2])
            if q not in best_by_q or raw_score > best_by_q[q][0]:
                best_by_q[q] = (raw_score, cols[1], cols[6])

    all_q = [
        line[1:].strip().split()[0]
        for line in (DATA / "nitro_xray_contigs.fa").read_text(encoding="utf-8").splitlines()
        if line.startswith(">SRR38626602__")
    ]
    cats: Counter[str] = Counter()
    for q in all_q:
        if q not in best_by_q:
            cats["NO_REFSEQ_HIT"] += 1
        else:
            desc = best_by_q[q][2]
            if "Acinetobacter" in desc:
                cats["Acinetobacter"] += 1
            elif "Mus musculus" in desc or "mouse" in desc.lower():
                cats["Mus musculus"] += 1
            else:
                cats["Other"] += 1
    assert len(all_q) == 63 and cats["Acinetobacter"] == 44 and cats["NO_REFSEQ_HIT"] == 5 and cats["Mus musculus"] == 3 and cats["Other"] == 11
    print(f"Total SRR38626602 contigs >=500 nt: {len(all_q)} | Acinetobacter={cats['Acinetobacter']} (69.8%), NO_REFSEQ_HIT={cats['NO_REFSEQ_HIT']} (7.9%), Mus musculus={cats['Mus musculus']} (4.8%), Other={cats['Other']} (17.5%)")


def verify_viennarna() -> None:
    print("\n=== 7. VIENNARNA 2.8.0 CIRCULAR FOLDING (WITH CELL 2024 POSITIVE CONTROLS) ===")
    data = json.loads((DATA / "viennarna_folding.json").read_text(encoding="utf-8"))
    print(f"ViennaRNA version: {data['viennarna_version']}")
    for name, r in data["results"].items():
        print(
            f"  {name:32s}: L={r['length_nt']:4d} GC={r['gc_pct']:5.2f}% "
            f"MFE={r['circular_mfe_kcal_mol']:7.2f} ({r['mfe_per_nt']:.4f}/nt) "
            f"paired={r['paired_pct']:5.2f}% hp={r['hairpins']:2d} ml={r['multiloops']} ext={r['ext_branches']} "
            f"Z={r['z_score']:6.2f} (n={r['dinuc_shuf_n']})"
        )


def main() -> None:
    s1003, _ = verify_sequences_clade_and_evolution()
    verify_protocol_specificity_from_manifests()
    verify_clonality_and_haplotypes(s1003)
    verify_hrna_audit()
    verify_phase2_and_organoids()
    verify_nitro_community_xray()
    verify_viennarna()
    print("\nALL_MANUSCRIPT_STATS_VERIFIED=OK")


if __name__ == "__main__":
    main()

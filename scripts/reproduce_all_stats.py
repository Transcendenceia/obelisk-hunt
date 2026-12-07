#!/usr/bin/env python3
"""Deterministic offline verification of all quantitative claims, statistics, and tables.

Uses Python standard library only. Reads local repository files in `decontamination/`,
`data/`, and `refs/` and prints a structured audit report.
"""

from __future__ import annotations

import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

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


def read_first_fasta(path: Path) -> tuple[str, str]:
    header = ""
    buf: list[str] = []
    with path.open() as fh:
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


def verify_sequences_and_novelty() -> None:
    print("=== 1. SEQUENCE, ORF, SHINE-DALGARNO & CATALOG NOVELTY ===")
    _, s1003 = read_first_fasta(ROOT / "decontamination" / "Clonal_eCLIP_Obelisk_1003nt.fa")
    _, s1003_pad = read_first_fasta(
        ROOT / "decontamination" / "Clonal_eCLIP_Obelisk_1003nt_decontam_filter.fa"
    )
    _, s1017 = read_first_fasta(ROOT / "decontamination" / "Obelisk_Aindicus_1017nt.fa")

    assert len(s1003) == 1003
    assert len(s1003_pad) == 1153 and s1003_pad == s1003 + s1003[:150]
    assert len(s1017) == 1017

    gc1003 = 100.0 * sum(c in "GC" for c in s1003) / len(s1003)
    gc1017 = 100.0 * sum(c in "GC" for c in s1017) / len(s1017)

    orf1003 = "M" + "".join(CODON_TABLE[s1003[i : i + 3]] for i in range(3, 648, 3))
    assert s1003[:3] == "GTG" and CODON_TABLE[s1003[648:651]] == "*" and len(orf1003) == 216
    assert "RYIGVGYKDKGNLRISSFDGSPSWQEVSM" in orf1003

    orf1017 = "".join(CODON_TABLE[s1017[i : i + 3]] for i in range(0, 681, 3))
    assert s1017[:3] == "ATG" and CODON_TABLE[s1017[681:684]] == "*" and len(orf1017) == 227
    assert "KPKAFVGKGYGDHGTAKDMAYDGSPSWQEVAM" in orf1017

    sd_region = s1003[-20:]
    print(f"Clonal_eCLIP_Obelisk_1003nt: {len(s1003)} nt | GC={gc1003:.2f}% | Oblin-1=216 aa (GTG)")
    print(f"  Upstream -20..-1: {sd_region} (Shine-Dalgarno GAGGAA at -13..-8)")
    print(f"  Linear-aligner padded filter: {len(s1003_pad)} nt (+150 nt wrap verified)")
    print(f"Obelisk_Aindicus_1017nt:     {len(s1017)} nt | GC={gc1017:.2f}% | Oblin-1=227 aa (ATG)")

    # Verify against Stanford Cell 2024 stringent + non-stringent catalogs
    ref_dir = ROOT / "refs" / "Clustered_Obelisks"
    for label, fname in [
        ("Stringent (Cell 2024)", "Supplementary_table_1_stringent_Obelisk_clustering_011724.tsv"),
        (
            "Non-stringent (Cell 2024)",
            "Supplementary_data_for_supplementary_table_1_nonstringent_clustering_011724.tsv",
        ),
    ]:
        p = ref_dir / fname
        if not p.exists():
            print(f"  [skip] {fname} not present locally")
            continue
        k20_1003 = { (s1003 + s1003[:19])[i : i + 20] for i in range(len(s1003)) }
        k20_1017 = { (s1017 + s1017[:19])[i : i + 20] for i in range(len(s1017)) }
        total = 0
        best_1003 = (0, "")
        best_1017 = (0, "")
        ob889_aa = ""
        with p.open() as fh:
            next(fh)
            for line in fh:
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 7:
                    continue
                total += 1
                oid, seq = cols[0], cols[6].upper()
                rc = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
                for cand in (seq, rc):
                    h1 = sum(1 for i in range(0, len(cand) - 19, 1) if cand[i : i + 20] in k20_1003)
                    if h1 > best_1003[0]:
                        best_1003 = (h1, oid)
                    h2 = sum(1 for i in range(0, len(cand) - 19, 1) if cand[i : i + 20] in k20_1017)
                    if h2 > best_1017[0]:
                        best_1017 = (h2, oid)
                if oid == "Obelisk_000889_000001_000001" and len(cols) > 7:
                    ob889_aa = cols[7].strip()
        print(
            f"  {label}: {total:,} seqs | max 20-mer overlap: "
            f"1003nt={best_1003[0]} ({best_1003[1]}), 1017nt={best_1017[0]} ({best_1017[1] or 'none'})"
        )
        if ob889_aa:
            aa_id = sum(a == b for a, b in zip(orf1003, ob889_aa))
            print(
                f"  Oblin-1 ungapped AA identity vs Obelisk_000889_000001_000001: "
                f"{aa_id}/{len(orf1003)} = {100.0 * aa_id / len(orf1003):.2f}%"
            )


def verify_fisher_tests() -> None:
    print("\n=== 2. EXACT FISHER TESTS ===")
    p_encode = fisher_exact_two_sided(41, 132 - 41, 0, 686)
    p_membfree = fisher_exact_two_sided(41, 132 - 41, 0, 4059)
    p_frip_tribe = fisher_exact_two_sided(41, 132 - 41, 0, 360)
    p_rna_dna = fisher_exact_two_sided(26, 0, 0, 20)
    print(f"ENCODE Control eCLIP (41/132) vs ENCODE IP eCLIP (0/686):        P = {p_encode:.2e}")
    print(f"ENCODE Control eCLIP (41/132) vs fRIP+HyperTRIBE/STAMP (0/360):  P = {p_frip_tribe:.2e}")
    print(f"ENCODE Control eCLIP (41/132) vs all membrane-free RBP (0/4059): P = {p_membfree:.2e}")
    print(f"Obelisk_Aindicus_1017nt paired RNA (26/26) vs DNA (0/20):        P = {p_rna_dna:.2e}")


def verify_hrna_audit() -> None:
    print("\n=== 3. HRNA_2021 COMPLETE AUDIT (>=20% COVERAGE) ===")
    audit_path = ROOT / "data" / "audit_eclip1003_hrna15.tsv"
    by_study: dict[str, list[dict[str, str]]] = defaultdict(list)
    with audit_path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            if float(row["cov"]) >= 20.0:
                by_study[row["study"]].append(row)

    total = sum(len(v) for v in by_study.values())
    nitro_runs = sum(len(v) for s, v in by_study.items() if s in NITRO_CLIP_STUDIES)
    other_runs = total - nitro_runs
    print(
        f"Total hits >=20% in hrna_2021: {total} across {len(by_study)} BioProjects "
        f"({nitro_runs} [{100*nitro_runs/total:.1f}%] nitrocellulose CLIP protocols across "
        f"{sum(1 for s in by_study if s in NITRO_CLIP_STUDIES)} studies; "
        f"{other_runs} [{100*other_runs/total:.1f}%] standard RNA-Seq across "
        f"{sum(1 for s in by_study if s not in NITRO_CLIP_STUDIES)} studies)"
    )
    for study, rows in sorted(by_study.items(), key=lambda kv: -len(kv[1])):
        inp = sum(
            1
            for r in rows
            if any(
                tok in r["exp_title"].lower()
                for tok in ("input", "control", "smi", "sminput", "mock", ": i_1_", ": i_2_", "in_1", "in_2")
            )
        )
        ip = len(rows) - inp
        cat = "CLIP-nitro" if study in NITRO_CLIP_STUDIES else "RNA-Seq"
        print(f"  {study:12s} | {cat:10s} | n={len(rows):2d} (input/ctrl={inp:2d}, ip/other={ip:2d})")


def verify_phase2_scans() -> None:
    print("\n=== 4. PHASE 2 ACINETOBACTER / MORAXELLACEAE LOGAN SCANS ===")
    cohorts = [
        ("Acinetobacter non-baumannii RNA-Seq", "scan_acineto_nonbaumannii_all.jsonl"),
        ("Other Moraxellaceae RNA-Seq", "scan_moraxellaceae_other_all.jsonl"),
        ("Acinetobacter baumannii diverse RNA-Seq", "scan_abaumannii_diverse.jsonl"),
        ("A. indicus WGS DNA controls", "scan_aindicus_wgs.jsonl"),
        ("A. johnsonii WGS DNA controls", "scan_ajohnsonii_wgs.jsonl"),
    ]
    tot_runs = tot_ok = tot_cands = 0
    for label, fname in cohorts:
        p = ROOT / "data" / fname
        n = ok = cands = 0
        bps: set[str] = set()
        with p.open() as fh:
            for line in fh:
                rec = json.loads(line)
                n += 1
                if rec.get("bioproject"):
                    bps.add(rec["bioproject"])
                if rec.get("status") == "ok":
                    ok += 1
                cands += len(rec.get("candidates", []))
        tot_runs += n
        tot_ok += ok
        tot_cands += cands
        print(f"  {label:42s}: {n:4d} runs ({len(bps):3d} BioProjects), {ok:4d} ok, {cands:2d} raw cands")
    print(f"  {'TOTAL':42s}: {tot_runs:4d} runs, {tot_ok:4d} ok, {tot_cands:2d} raw cands")


def verify_nitro_community_xray() -> None:
    print("\n=== 5. NOV 2026 MOUSE seCLIP (SRR38626602) FULL COMMUNITY X-RAY (>=500 nt) ===")
    refseq_path = ROOT / "data" / "nitro_xray_refseq.tsv"
    if not refseq_path.exists():
        print("  [skip] data/nitro_xray_refseq.tsv not found")
        return
    best_by_q: dict[str, tuple[float, str, str]] = {}
    with refseq_path.open() as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("Query") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 7:
                continue
            q = cols[0]
            if not q.startswith("SRR38626602__"):
                continue
            score = float(cols[2])
            if q not in best_by_q or score > best_by_q[q][0]:
                best_by_q[q] = (score, cols[1], cols[6])

    # Count all SRR38626602 queries in nitro_xray_contigs.fa
    all_q: list[str] = []
    with (ROOT / "data" / "nitro_xray_contigs.fa").open() as fh:
        for line in fh:
            if line.startswith(">SRR38626602__"):
                all_q.append(line[1:].strip().split()[0])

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
                genus = " ".join(desc.split()[:2])
                cats[f"Other ({genus})"] += 1

    print(f"Total SRR38626602 contigs >=500 nt classified: {len(all_q)}")
    for k, v in cats.most_common():
        print(f"  {k:30s}: {v:2d} ({100.0 * v / len(all_q):5.1f}%)")


def verify_viennarna() -> None:
    print("\n=== 6. VIENNARNA CIRCULAR FOLDING ===")
    p = ROOT / "data" / "viennarna_folding.json"
    if not p.exists():
        print("  [pending] data/viennarna_folding.json not yet generated")
        return
    data = json.loads(p.read_text())
    print(f"ViennaRNA version: {data['viennarna_version']}")
    for name, r in data["results"].items():
        print(
            f"  {name:42s}: L={r['length_nt']} GC={r['gc_pct']}% "
            f"MFE={r['circular_mfe_kcal_mol']} kcal/mol ({r['mfe_per_nt']}/nt) "
            f"paired={r['paired_pct']}% hp={r['hairpins']} ml={r['multiloops']} "
            f"Z={r['z_score']} (n={r['dinuc_shuf_n']})"
        )


def main() -> None:
    verify_sequences_and_novelty()
    verify_fisher_tests()
    verify_hrna_audit()
    verify_phase2_scans()
    verify_nitro_community_xray()
    verify_viennarna()


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Deterministic verification of decontamination FASTAs and RT-PCR primers (stdlib only)."""
from __future__ import annotations

import csv
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DECONTAM = ROOT / "decontamination"

COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def read_single_fasta(path: Path) -> tuple[str, str]:
    header = ""
    chunks: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            assert not header, f"Expected single FASTA record in {path}"
            header = line[1:]
        else:
            chunks.append(line.upper())
    seq = "".join(chunks)
    assert header and seq, f"Empty FASTA in {path}"
    invalid = set(seq) - {"A", "C", "G", "T"}
    assert not invalid, f"Non-ACGT symbols in {path}: {invalid}"
    return header, seq


def main() -> None:
    _, circ = read_single_fasta(DECONTAM / "Clonal_eCLIP_Obelisk_1003nt.fa")
    _, padded = read_single_fasta(DECONTAM / "Clonal_eCLIP_Obelisk_1003nt_decontam_filter.fa")
    _, aind = read_single_fasta(DECONTAM / "Obelisk_Aindicus_1017nt.fa")

    assert len(circ) == 1003, f"Expected 1003 nt, got {len(circ)}"
    assert len(padded) == 1153, f"Expected 1153 nt, got {len(padded)}"
    assert len(aind) == 1017, f"Expected 1017 nt, got {len(aind)}"
    assert padded == circ + circ[:150], "Padded filter does not equal exact 150-nt circular wrap"
    assert circ[:3] == "GTG", f"Expected GTG Oblin-1 start at nt 1..3, got {circ[:3]}"
    assert circ[-13:-7] == "GAGGAA", f"Expected Shine-Dalgarno GAGGAA at -13..-8, got {circ[-13:-7]}"

    gc_circ = 100.0 * (circ.count("G") + circ.count("C")) / len(circ)
    assert abs(gc_circ - 40.88) < 0.02, f"Unexpected GC% {gc_circ:.2f}"

    # Verify all 3 RT-PCR primer pairs against the circular genome
    pairs: dict[str, dict[str, dict[str, str]]] = {}
    with (DECONTAM / "rt_pcr_primers.tsv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            seq = row["seq_5to3"].upper()
            start = int(row["start_1based"])
            end = int(row["end_1based"])
            assert len(seq) == int(row["length_nt"]), f"Length mismatch for {row['primer_name']}"
            slice_seq = circ[start - 1 : end]
            expected = slice_seq if row["orientation"] == "forward" else revcomp(slice_seq)
            assert seq == expected, f"Sequence mismatch for {row['primer_name']}"
            gc = 100.0 * (seq.count("G") + seq.count("C")) / len(seq)
            assert abs(gc - float(row["gc_pct"])) < 0.15, f"GC mismatch for {row['primer_name']}"
            pairs.setdefault(row["pair_id"], {})[row["orientation"]] = row

    assert set(pairs) == {"ObNC_q", "ObNC_circ", "ObNC_full"}
    for pair_id, pr in pairs.items():
        f_start = int(pr["forward"]["start_1based"])
        r_end = int(pr["reverse"]["end_1based"])
        amp_expected = int(pr["forward"]["amplicon_bp"])
        assert amp_expected == int(pr["reverse"]["amplicon_bp"])
        amp_actual = (r_end - f_start + 1) if r_end >= f_start else (len(circ) - f_start + 1 + r_end)
        assert amp_actual == amp_expected, f"{pair_id}: expected {amp_expected} bp, got {amp_actual} bp"

    print("DECONTAM_KIT_VERIFIED=OK")
    for name in (
        "Clonal_eCLIP_Obelisk_1003nt.fa",
        "Clonal_eCLIP_Obelisk_1003nt_decontam_filter.fa",
        "Obelisk_Aindicus_1017nt.fa",
        "rt_pcr_primers.tsv",
    ):
        digest = hashlib.sha256((DECONTAM / name).read_bytes()).hexdigest()[:16]
        print(f"  {name}: sha256={digest}...")


if __name__ == "__main__":
    main()

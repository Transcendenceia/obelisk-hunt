#!/usr/bin/env python3
"""Deterministic verification of decontamination FASTAs, circular equivalence, and RT-PCR primers (stdlib only)."""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DECONTAM = ROOT / "decontamination"
DATA = ROOT / "data"

COMP = str.maketrans("ACGTacgt", "TGCAtgca")

# Unified SantaLucia (1998) DNA nearest-neighbor parameters: (dH kcal/mol, dS cal/mol/K)
SL98_NN: dict[str, tuple[float, float]] = {
    "AA": (-7.9, -22.2), "TT": (-7.9, -22.2),
    "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2), "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def tm_santalucia_1998(seq: str, na_mm: float = 50.0, oligo_nm: float = 50.0) -> float:
    """SantaLucia (1998) nearest-neighbor Tm (°C) with salt correction and non-self-complementary ct/4."""
    dh = sum(0.1 if end in "GC" else 2.3 for end in (seq[0], seq[-1]))
    ds = sum(-2.8 if end in "GC" else 4.1 for end in (seq[0], seq[-1]))
    for i in range(len(seq) - 1):
        h, s = SL98_NN[seq[i : i + 2]]
        dh += h
        ds += s
    ds += 0.368 * (len(seq) - 1) * math.log(na_mm / 1000.0)
    return (dh * 1000.0) / (ds + 1.987 * math.log((oligo_nm * 1e-9) / 4.0)) - 273.15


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
    _, raw_copy = read_single_fasta(DATA / "clonal_eclip_obelisk_1003nt.fa")

    assert len(circ) == 1003, f"Expected 1003 nt, got {len(circ)}"
    assert len(padded) == 1153, f"Expected 1153 nt, got {len(padded)}"
    assert len(aind) == 1017, f"Expected 1017 nt, got {len(aind)}"
    assert padded == circ + circ[:150], "Padded filter does not equal exact 150-nt circular wrap"
    assert circ[:3] == "GTG", f"Expected GTG Oblin-1 start at nt 1..3, got {circ[:3]}"
    assert circ[-13:-7] == "GAGGAA", f"Expected Shine-Dalgarno GAGGAA at -13..-8, got {circ[-13:-7]}"

    # Confirm raw Logan-oriented copy in data/ represents the exact same circular molecule.
    doubled = circ + circ
    rot_rc = doubled.find(revcomp(raw_copy))
    assert len(raw_copy) == len(circ) and rot_rc == 193, (
        f"Expected data/clonal_eclip_obelisk_1003nt.fa to equal revcomp rotated 193 nt, got {rot_rc}"
    )

    gc_circ = 100.0 * (circ.count("G") + circ.count("C")) / len(circ)
    assert abs(gc_circ - 40.88) < 0.02, f"Unexpected GC% {gc_circ:.2f}"

    # Verify all 3 RT-PCR primer pairs against the circular genome, Tm, uniqueness, and 3' dimers.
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
            # Unique binding site on the closed circle (both strands).
            occ = sum(
                1
                for i in range(len(circ))
                if doubled[i : i + len(seq)] in (seq, revcomp(seq))
            )
            assert occ == 1, f"Primer {row['primer_name']} hits {occ} sites on circle"
            gc = 100.0 * (seq.count("G") + seq.count("C")) / len(seq)
            assert abs(gc - float(row["gc_pct"])) < 0.15, f"GC mismatch for {row['primer_name']}"
            tm_calc = tm_santalucia_1998(seq, na_mm=50.0, oligo_nm=50.0)
            assert abs(tm_calc - float(row["tm_c"])) < 0.08, (
                f"Tm mismatch for {row['primer_name']}: expected {row['tm_c']}, got {tm_calc:.2f}"
            )
            assert row["tm_conditions"] == "SantaLucia1998_50mMNa_50nM"
            pairs.setdefault(row["pair_id"], {})[row["orientation"]] = row

    assert set(pairs) == {"ObNC_q", "ObNC_circ", "ObNC_full"}
    expected_amps = {"ObNC_q": 165, "ObNC_circ": 300, "ObNC_full": 981}
    for pair_id, pr in pairs.items():
        f_seq = pr["forward"]["seq_5to3"].upper()
        r_seq = pr["reverse"]["seq_5to3"].upper()
        f_start = int(pr["forward"]["start_1based"])
        r_end = int(pr["reverse"]["end_1based"])
        amp_expected = int(pr["forward"]["amplicon_bp"])
        assert amp_expected == int(pr["reverse"]["amplicon_bp"]) == expected_amps[pair_id]
        amp_actual = (r_end - f_start + 1) if r_end >= f_start else (len(circ) - f_start + 1 + r_end)
        assert amp_actual == amp_expected, f"{pair_id}: expected {amp_expected} bp, got {amp_actual} bp"
        # Check ΔTm <= 0.8 °C and 3' exact complementarity <= 3 nt (self & cross).
        dtm = abs(float(pr["forward"]["tm_c"]) - float(pr["reverse"]["tm_c"]))
        assert dtm <= 0.8, f"{pair_id}: dTm={dtm:.2f} > 0.8 C"
        for a, b in ((f_seq, f_seq), (r_seq, r_seq), (f_seq, r_seq), (r_seq, f_seq)):
            rb = revcomp(b)
            max_3 = max((k for k in range(1, 10) if a[-k:] in rb), default=0)
            assert max_3 <= 3, f"{pair_id}: 3' complementarity {max_3} nt > 3"

    # Confirm pan-clonal ObNC_circF/R match 100% of closed self_loop circles (2021 + 2025).
    cf = pairs["ObNC_circ"]["forward"]["seq_5to3"].upper()
    cr = revcomp(pairs["ObNC_circ"]["reverse"]["seq_5to3"].upper())
    n_circles = 0
    for fn in ("scan_eclip_000889.jsonl", "scan_encode_2025.jsonl"):
        p = DATA / fn
        if not p.exists():
            continue
        for line in p.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            rec = json.loads(line)
            for cand in rec.get("candidates", []):
                if cand.get("kind") == "self_loop":
                    n_circles += 1
                    sq = cand["full_seq"].upper()
                    ds = sq + sq
                    drc = revcomp(sq) + revcomp(sq)
                    assert (cf in ds and cr in ds) or (cf in drc and cr in drc), (
                        f"ObNC_circ misses self_loop in {rec['run']}"
                    )
    assert n_circles >= 9, f"Expected >=9 closed circles verified, got {n_circles}"

    print(f"DECONTAM_KIT_VERIFIED=OK (raw_copy_revcomp_rot={rot_rc}, closed_circles_matched={n_circles}/{n_circles})")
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

#!/usr/bin/env python3
"""Reproducible circular RNA secondary structure and dinucleotide-shuffle Z-score analysis.

Run via:
    uv run --with viennarna==2.8.0 python3 scripts/fold_viennarna.py
"""

from __future__ import annotations

import json
import math
import os
import random
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import RNA  # type: ignore[import-not-found]

ROOT = Path(__file__).resolve().parent.parent


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    name: str | None = None
    buf: list[str] = []
    with path.open() as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf).upper().replace("T", "U")
                # Preserve full whitespace-collapsed header tokens when tab-delimited (e.g. alpha_sanguinis.fa)
                parts = line[1:].split()
                name = "_".join(parts[:3]) if len(parts) >= 3 and parts[2] == "full_nt" else parts[0]
                buf = []
            else:
                buf.append(line)
        if name is not None:
            seqs[name] = "".join(buf).upper().replace("T", "U")
    return seqs


def dinuc_shuffle(seq: str, rng: random.Random) -> str:
    """Altschul-Erickson Eulerian dinucleotide-preserving shuffle."""
    n = len(seq)
    for _ in range(500):
        edges: dict[str, list[str]] = {}
        for i in range(n - 1):
            edges.setdefault(seq[i], []).append(seq[i + 1])
        last: dict[str, str] = {}
        for b, lst in edges.items():
            rng.shuffle(lst)
            if b != seq[-1]:
                last[b] = lst[-1]
        ok = True
        for b in last:
            cur = b
            seen: set[str] = set()
            while cur != seq[-1]:
                if cur in seen or cur not in last:
                    ok = False
                    break
                seen.add(cur)
                cur = last[cur]
            if not ok:
                break
        if not ok:
            continue
        for b, lst in edges.items():
            if b != seq[-1] and len(lst) > 1:
                head = lst[:-1]
                rng.shuffle(head)
                edges[b] = head + [lst[-1]]
        idx = {b: 0 for b in edges}
        out = [seq[0]]
        cur = seq[0]
        while idx.get(cur, 0) < len(edges.get(cur, [])):
            nxt = edges[cur][idx[cur]]
            idx[cur] += 1
            out.append(nxt)
            cur = nxt
        if len(out) == n:
            return "".join(out)
    lst = list(seq)
    rng.shuffle(lst)
    return "".join(lst)


def fold_circ_full(seq: str) -> tuple[str, float, float, float, int]:
    md = RNA.md()
    md.circ = 1
    fc = RNA.fold_compound(seq, md)
    ss, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, pf_e = fc.pf()
    ens_div = fc.mean_bp_distance()
    paired = sum(1 for c in ss if c in "()")
    return ss, mfe, pf_e, ens_div, paired


def fold_circ_mfe(seq: str) -> float:
    md = RNA.md()
    md.circ = 1
    fc = RNA.fold_compound(seq, md)
    _, mfe = fc.mfe()
    return float(mfe)


def topology(ss: str) -> tuple[int, int, int]:
    """Counts circular hairpins and multiloops, accounting for the exterior loop on a closed circle.

    On a circular RNA, the dot-bracket exterior loop closes around `n -> 1`:
    - `ext_branches == 1`: exterior loop is a terminal hairpin.
    - `ext_branches == 2`: exterior loop is an internal/bulge loop (unbranched stem junction).
    - `ext_branches >= 3`: exterior loop is a multiloop.
    """
    n_hairpins = 0
    n_multiloops = 0
    child_count = [0]
    for c in ss:
        if c == "(":
            child_count[-1] += 1
            child_count.append(0)
        elif c == ")":
            ch = child_count.pop()
            if ch == 0:
                n_hairpins += 1
            elif ch >= 2:
                n_multiloops += 1
    ext_ch = child_count[0]
    if ext_ch == 1:
        n_hairpins += 1
    elif ext_ch >= 3:
        n_multiloops += 1
    return n_hairpins, n_multiloops, ext_ch


def main() -> None:
    seqs: dict[str, str] = {}
    seqs.update(read_fasta(ROOT / "decontamination" / "Clonal_eCLIP_Obelisk_1003nt.fa"))
    seqs.update(read_fasta(ROOT / "decontamination" / "Obelisk_Aindicus_1017nt.fa"))
    ob889 = ROOT / "data" / "obelisk_000889.fa"
    if ob889.exists():
        seqs.update(read_fasta(ob889))
    alpha_fa = ROOT / "refs" / "alpha_sanguinis.fa"
    if alpha_fa.exists():
        for k, v in read_fasta(alpha_fa).items():
            if "full_nt" in k:
                clean = "Obelisk_alpha_1167nt" if "alpha" in k else ("Obelisk_Ssanguinis_1137nt" if "Ssanguinis" in k else k)
                seqs[clean] = v

    rng = random.Random(42)
    n_shuf = 100
    workers = max(1, min(os.cpu_count() or 4, 8))
    results: dict[str, dict[str, object]] = {}

    with ProcessPoolExecutor(max_workers=workers) as ex:
        for name, rna in seqs.items():
            ss, mfe, pf_e, div, paired = fold_circ_full(rna)
            n_hp, n_ml, ext_ch = topology(ss)
            shuffled_seqs = [dinuc_shuffle(rna, rng) for _ in range(n_shuf)]
            shuf_mfes = list(ex.map(fold_circ_mfe, shuffled_seqs))
            mean_s = sum(shuf_mfes) / len(shuf_mfes)
            std_s = math.sqrt(sum((x - mean_s) ** 2 for x in shuf_mfes) / (len(shuf_mfes) - 1))
            z = (mfe - mean_s) / std_s if std_s > 0 else 0.0
            gc = 100.0 * sum(c in "GC" for c in rna) / len(rna)
            results[name] = {
                "length_nt": len(rna),
                "gc_pct": round(gc, 2),
                "circular_mfe_kcal_mol": round(mfe, 2),
                "mfe_per_nt": round(mfe / len(rna), 4),
                "ensemble_fe_kcal_mol": round(pf_e, 2),
                "mean_bp_distance": round(div, 2),
                "paired_bases": paired,
                "paired_pct": round(100.0 * paired / len(rna), 2),
                "hairpins": n_hp,
                "multiloops": n_ml,
                "ext_branches": ext_ch,
                "dinuc_shuf_n": n_shuf,
                "dinuc_shuf_mean_mfe": round(mean_s, 2),
                "dinuc_shuf_sd_mfe": round(std_s, 2),
                "z_score": round(z, 2),
                "dot_bracket": ss,
            }
            print(
                f"{name}: L={len(rna)} GC={gc:.2f}% MFE={mfe:.2f} kcal/mol "
                f"({mfe/len(rna):.3f}/nt) paired={100*paired/len(rna):.1f}% "
                f"hairpins={n_hp} multiloops={n_ml} Z={z:.2f} (n={n_shuf})",
                flush=True,
            )

    out_path = ROOT / "data" / "viennarna_folding.json"
    out_path.write_text(
        json.dumps({"viennarna_version": RNA.__version__, "results": results}, indent=2) + "\n"
    )
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()

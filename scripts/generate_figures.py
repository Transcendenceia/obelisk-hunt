#!/usr/bin/env python3
"""Generate publication-grade vector (SVG/PDF) and raster (300-DPI PNG) figures
for the Obelisk nitrocellulose-contaminant Brief Communication.

Derives protocol specificity, clonal micro-haplotype divergences, RNA-only counts,
ViennaRNA folding benchmarks, primer tracks, and the Nov 2026 community X-ray directly
from tracked files in `data/` and `decontamination/`.

Run with:
    uv run --with matplotlib==3.11.2 --with viennarna==2.8.0 python3 scripts/generate_figures.py
"""

from __future__ import annotations

import csv
import difflib
import json
import math
import re
from collections import Counter
from pathlib import Path

import matplotlib as mpl
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import RNA

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
DECONTAM = ROOT / "decontamination"
FIG_DIR = ROOT / "manuscript" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

COMP = str.maketrans("ACGTacgt", "TGCAtgca")

# Academic, colorblind-safe Nature/Okabe-Ito-inspired palette
C_NAVY = "#1B365D"
C_TEAL = "#0E7C7B"
C_VERMILION = "#D95F02"
C_AMBER = "#E69F00"
C_BLUE = "#2B6CB0"
C_SLATE = "#5B6B7C"
C_LIGHT = "#CBD5E1"
C_DARK = "#1E293B"
C_CRIMSON = "#B91C1C"

mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.2,
        "axes.titlesize": 9.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.2,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.75,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "xtick.color": "#334155",
        "ytick.color": "#334155",
        "legend.fontsize": 7.3,
        "legend.frameon": False,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "savefig.dpi": 300,
    }
)


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def rotate_to_sd(seq: str) -> str:
    idx = seq.find("GAGGAA")
    if idx == -1:
        seq = revcomp(seq)
        idx = seq.find("GAGGAA")
    sp = (idx + 13) % len(seq)
    return seq[sp:] + seq[:sp]


def clean_axes(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(direction="out", length=3.5, width=0.7)


def save_fig(fig: plt.Figure, stem: str) -> None:
    for ext in ("svg", "png", "pdf"):
        out = FIG_DIR / f"{stem}.{ext}"
        fig.savefig(out, bbox_inches="tight", dpi=300, facecolor="white")
    plt.close(fig)


def parse_base_pairs(dot_bracket: str) -> list[tuple[int, int]]:
    stack: list[int] = []
    pairs: list[tuple[int, int]] = []
    for idx, ch in enumerate(dot_bracket):
        if ch == "(":
            stack.append(idx)
        elif ch == ")":
            pairs.append((stack.pop(), idx))
    return pairs


def make_figure_1() -> None:
    fold_data = json.loads((DATA / "viennarna_folding.json").read_text(encoding="utf-8"))["results"]
    ob = fold_data["Clonal_eCLIP_Obelisk_1003nt"]
    db = ob["dot_bracket"]
    n = len(db)

    coords_obj = RNA.naview_xy_coordinates(db)
    xy = np.array([(c.X, c.Y) for c in coords_obj[:n]], dtype=float)
    xy -= xy.mean(axis=0)
    _, _, vt = np.linalg.svd(xy, full_matrices=False)
    xy = xy @ vt.T
    if xy[0, 0] > 0:
        xy[:, 0] *= -1.0
        xy[:, 1] *= -1.0

    pairs = parse_base_pairs(db)

    fig = plt.figure(figsize=(11.4, 7.9))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.35, 1.0], width_ratios=[1.25, 1.05], hspace=0.38, wspace=0.48)

    # ---- Panel A: Exact ViennaRNA circular structure ----
    ax_a = fig.add_subplot(gs[0, 0])
    for i, j in pairs:
        ax_a.plot([xy[i, 0], xy[j, 0]], [xy[i, 1], xy[j, 1]], color="#94A3B8", lw=0.45, alpha=0.55, zorder=1)

    for i in range(n):
        j = (i + 1) % n
        pos1 = i + 1
        if 451 <= pos1 <= 537:
            col, lw = C_VERMILION, 1.9
        elif 991 <= pos1 <= 996:
            col, lw = C_AMBER, 2.3
        elif 1 <= pos1 <= 651:
            col, lw = C_TEAL, 1.35
        else:
            col, lw = C_NAVY, 1.15
        ax_a.plot([xy[i, 0], xy[j, 0]], [xy[i, 1], xy[j, 1]], color=col, lw=lw, solid_capstyle="round", zorder=2)

    p_start, p_sd, p_dom, p_stop = xy[0], xy[993], xy[495], xy[650]
    ax_a.scatter([p_start[0]], [p_start[1]], s=34, color=C_CRIMSON, edgecolor="white", lw=0.7, zorder=5)
    ax_a.scatter([p_sd[0]], [p_sd[1]], s=28, color=C_AMBER, edgecolor=C_DARK, lw=0.6, zorder=5)
    ax_a.scatter([p_stop[0]], [p_stop[1]], s=24, color=C_NAVY, edgecolor="white", lw=0.6, zorder=5)

    xmin, xmax = xy[:, 0].min(), xy[:, 0].max()
    ymin, ymax = xy[:, 1].min(), xy[:, 1].max()
    xpad = (xmax - xmin) * 0.10
    ypad = (ymax - ymin) * 0.45
    ax_a.set_xlim(xmin - xpad, xmax + xpad)
    ax_a.set_ylim(ymin - ypad, ymax + ypad)

    ax_a.annotate(
        "Circular junction (1003→1)\n& bacterial GTG start",
        xy=(p_start[0], p_start[1]),
        xytext=(xmin + (xmax - xmin) * 0.01, ymax + ypad * 0.36),
        fontsize=7.2, color=C_CRIMSON, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_CRIMSON, lw=0.85, connectionstyle="arc3,rad=-0.12"),
    )
    ax_a.annotate(
        "Shine-Dalgarno\nGAGGAA (−13..−8)",
        xy=(p_sd[0], p_sd[1]),
        xytext=(xmin + (xmax - xmin) * 0.01, ymin - ypad * 0.56),
        fontsize=7.1, color="#9A5B00", fontweight="bold",
        arrowprops=dict(arrowstyle="->", color="#9A5B00", lw=0.85, connectionstyle="arc3,rad=0.14"),
    )
    ax_a.annotate(
        "Conserved Oblin-1 motifs\n(GVGY + Domain A, nt 451–537)",
        xy=(p_dom[0], p_dom[1]),
        xytext=(xmax - (xmax - xmin) * 0.48, ymax + ypad * 0.36),
        fontsize=7.2, color=C_VERMILION, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_VERMILION, lw=0.85, connectionstyle="arc3,rad=0.12"),
    )
    ax_a.annotate(
        "Oblin-1 TAA stop\n(nt 649–651)",
        xy=(p_stop[0], p_stop[1]),
        xytext=(xmax - (xmax - xmin) * 0.36, ymin - ypad * 0.56),
        fontsize=7.1, color=C_NAVY,
        arrowprops=dict(arrowstyle="->", color=C_NAVY, lw=0.8, connectionstyle="arc3,rad=-0.12"),
    )

    legend_handles = [
        mpl.lines.Line2D([0], [0], color=C_TEAL, lw=2.0, label="Oblin-1 ORF (1–651)"),
        mpl.lines.Line2D([0], [0], color=C_VERMILION, lw=2.2, label="GVGY & Domain A"),
        mpl.lines.Line2D([0], [0], color=C_NAVY, lw=1.8, label="Non-coding (652–1,003)"),
    ]
    ax_a.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.06), ncol=3, columnspacing=1.0, handlelength=1.4)
    ax_a.set_aspect("equal", adjustable="box")
    ax_a.set_anchor("N")
    ax_a.axis("off")
    ax_a.set_title(
        f"A   ViennaRNA 2.8.0 circular MFE fold (Clonal_eCLIP_Obelisk_1003nt)\n"
        f"     1,003 nt | MFE {ob['circular_mfe_kcal_mol']:.2f} kcal/mol | {ob['paired_pct']:.1f}% paired | Z = {ob['z_score']:.2f}",
        loc="left", pad=8, fontsize=8.4,
    )

    # ---- Panel B: Thermodynamic circular folding Z-scores (incl. Cell 2024 positive controls) ----
    ax_b = fig.add_subplot(gs[0, 1])
    keys = [
        ("Clonal_eCLIP_Obelisk_1003nt", "Clonal_eCLIP\n1003nt (40.9% GC)", C_VERMILION),
        ("Obelisk_000889", "Obelisk_000889\nwild (40.9% GC)", C_AMBER),
        ("Obelisk_Aindicus_1017nt", "Obelisk_Aindicus\n1017nt (51.2% GC)", C_TEAL),
        ("Obelisk_alpha_1167nt", "Obelisk-alpha ctrl\n1167nt (39.7% GC)", C_BLUE),
        ("Obelisk_Ssanguinis_1137nt", "Obelisk-S.s SK36 ctrl\n1137nt (41.9% GC)", C_NAVY),
    ]
    y_pos = np.arange(len(keys))
    for idx, (k, _label, col_pt) in enumerate(keys):
        r = fold_data[k]
        mfe, mu, sd, z = r["circular_mfe_kcal_mol"], r["dinuc_shuf_mean_mfe"], r["dinuc_shuf_sd_mfe"], r["z_score"]
        ax_b.plot([mu - 2 * sd, mu + 2 * sd], [idx, idx], color=C_LIGHT, lw=4.8, solid_capstyle="round", zorder=2)
        ax_b.plot([mu - sd, mu + sd], [idx, idx], color=C_SLATE, lw=4.8, solid_capstyle="round", zorder=3)
        ax_b.scatter([mu], [idx], color="white", edgecolor=C_DARK, s=22, lw=0.9, zorder=4)
        ax_b.annotate(
            "", xy=(mfe + 4.0, idx), xytext=(mu - 2 * sd - 2.0, idx),
            arrowprops=dict(arrowstyle="->", color=col_pt, lw=1.0, ls="--"), zorder=2,
        )
        ax_b.scatter([mfe], [idx], color=col_pt, edgecolor="white", s=58, lw=0.8, zorder=5)
        ax_b.text(mfe, idx - 0.27, f"{mfe:.1f} (Z={z:.2f})", ha="center", va="bottom", fontsize=6.7, fontweight="bold", color=col_pt)
        ax_b.text(mu, idx + 0.25, f"{mu:.1f}±{sd:.1f}", ha="center", va="top", fontsize=6.3, color=C_SLATE)

    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels([lbl for _, lbl, _ in keys], fontsize=7.0)
    ax_b.invert_yaxis()
    ax_b.set_xlim(-445, -210)
    ax_b.set_ylim(5.1, -0.75)
    ax_b.set_xlabel("Circular Minimum Free Energy (kcal/mol)")
    ax_b.grid(axis="x", linestyle=":", alpha=0.45, color=C_SLATE)
    clean_axes(ax_b)
    b_handles = [
        mpl.lines.Line2D([0], [0], marker="o", color="none", markerfacecolor=C_VERMILION, markeredgecolor="white", markersize=6.2, label="Native circular MFE"),
        mpl.lines.Line2D([0], [0], color=C_SLATE, lw=4.0, label="100 dinuc shuffles (±1 / ±2 SD)"),
    ]
    ax_b.legend(handles=b_handles, loc="lower left", bbox_to_anchor=(0.01, 0.01), frameon=True, facecolor="white", edgecolor=C_LIGHT, fontsize=6.7)
    ax_b.set_title("B   Circular MFE vs. 100 dinuc shuffles", loc="left", pad=8)

    # ---- Panel C: Linearized circular map + filter + pan-clonal RT-PCR primers ----
    ax_c = fig.add_subplot(gs[1, :])
    ax_c.add_patch(mpatches.FancyBboxPatch((1, 0.42), 1002, 0.19, boxstyle="round,pad=0.0,rounding_size=0.02", facecolor="#E2E8F0", edgecolor=C_NAVY, lw=0.9))
    ax_c.add_patch(mpatches.FancyBboxPatch((1003, 0.42), 150, 0.19, boxstyle="round,pad=0.0,rounding_size=0.02", facecolor="#FEF3C7", edgecolor=C_AMBER, lw=0.9, ls="--"))
    ax_c.add_patch(mpatches.FancyBboxPatch((1, 0.39), 650, 0.25, boxstyle="round,pad=0.0,rounding_size=0.03", facecolor=C_TEAL, edgecolor=C_DARK, lw=0.85, alpha=0.92))
    ax_c.add_patch(mpatches.Rectangle((451, 0.39), 86, 0.25, facecolor=C_VERMILION, edgecolor=C_DARK, lw=0.6, alpha=0.95))
    ax_c.add_patch(mpatches.Rectangle((988, 0.38), 11, 0.27, facecolor=C_AMBER, edgecolor=C_DARK, lw=0.6))
    ax_c.axvline(1003, ymin=0.10, ymax=0.92, color=C_CRIMSON, ls=":", lw=1.25)
    # Mark polymorphic nt 822 poly-T indel (avoided by v1.1.0 ObNC_circF)
    ax_c.scatter([822], [0.625], marker="v", s=26, color=C_SLATE, zorder=5)
    ax_c.text(822, 0.67, "nt 822\n4T/5T indel", ha="center", va="bottom", fontsize=6.2, color=C_SLATE)

    ax_c.text(
        226, 0.515,
        "Oblin-1 ORF (216 aa; GTG → TAA)\n94.4% AA vs centroid · 98.1% vs ERR2815270",
        ha="center", va="center", color="white", fontsize=7.2, fontweight="bold",
    )
    ax_c.text(494, 0.71, "GVGY + Domain A\n(nt 451–537)", ha="center", va="bottom", color=C_VERMILION, fontsize=7.1, fontweight="bold")
    ax_c.annotate(
        "SD: GAGGAA\n(nt 991–996)",
        xy=(993, 0.65), xytext=(918, 0.76),
        ha="center", va="bottom", color="#9A5B00", fontsize=6.9, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color="#9A5B00", lw=0.85, connectionstyle="arc3,rad=-0.12"),
    )
    ax_c.text(1012, 0.75, "Circular junction\n(1003 → 1)", ha="left", va="bottom", color=C_CRIMSON, fontsize=7.1, fontweight="bold")
    ax_c.text(1078, 0.515, "+150 nt wrap\n(1,153 nt filter)", ha="center", va="center", color="#92400E", fontsize=6.6, fontweight="bold")

    primers: dict[str, dict[str, dict[str, str]]] = {}
    with (DECONTAM / "rt_pcr_primers.tsv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            primers.setdefault(row["pair_id"], {})[row["orientation"]] = row

    q_f, q_r = int(primers["ObNC_q"]["forward"]["start_1based"]), int(primers["ObNC_q"]["reverse"]["end_1based"])
    q_amp = primers["ObNC_q"]["forward"]["amplicon_bp"]
    ax_c.plot([q_f, q_r], [0.24, 0.24], color=C_BLUE, lw=3.0, solid_capstyle="butt")
    ax_c.plot([q_f, int(primers["ObNC_q"]["forward"]["end_1based"])], [0.24, 0.24], color=C_DARK, lw=4.5)
    ax_c.plot([int(primers["ObNC_q"]["reverse"]["start_1based"]), q_r], [0.24, 0.24], color=C_DARK, lw=4.5)
    ax_c.text(q_r + 14, 0.24, f"ObNC_q: {q_amp} bp diagnostic qRT-PCR (Domain A, Tm 59.2–59.7 °C*)", va="center", ha="left", fontsize=7.2, color=C_BLUE, fontweight="bold")

    c_f, c_r = int(primers["ObNC_circ"]["forward"]["start_1based"]), int(primers["ObNC_circ"]["reverse"]["end_1based"])
    c_amp = primers["ObNC_circ"]["forward"]["amplicon_bp"]
    ax_c.plot([c_f, 1003 + min(c_r, 150)], [0.09, 0.09], color=C_CRIMSON, lw=3.0, solid_capstyle="butt")
    ax_c.plot([1, c_r], [0.09, 0.09], color=C_CRIMSON, lw=2.2, ls="--", alpha=0.75)
    ax_c.text(
        505, 0.09,
        f"ObNC_circ: {c_amp} bp pan-clonal circular-junction RT-PCR (nt {c_f} → 1003|1 → {c_r}, Tm 57.3–57.6 °C*)",
        va="center", ha="center", fontsize=7.0, color=C_CRIMSON, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.20", facecolor="white", edgecolor="#FCA5A5", lw=0.65),
    )

    f_f, f_r = int(primers["ObNC_full"]["forward"]["start_1based"]), int(primers["ObNC_full"]["reverse"]["end_1based"])
    f_amp = primers["ObNC_full"]["forward"]["amplicon_bp"]
    ax_c.plot([f_f, 1003], [-0.06, -0.06], color=C_SLATE, lw=2.5)
    ax_c.plot([1, f_r], [-0.06, -0.06], color=C_SLATE, lw=2.5)
    ax_c.text(
        522, -0.06,
        f"ObNC_full: {f_amp} bp back-to-back near-full-circle Sanger assay (nt {f_f} → 1003|1 → {f_r}, Tm 59.0–59.4 °C*)",
        va="center", ha="center", fontsize=7.0, color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.20", facecolor="white", edgecolor=C_LIGHT, lw=0.65),
    )

    ax_c.set_xlim(-15, 1175)
    ax_c.set_ylim(-0.18, 0.99)
    ax_c.set_yticks([])
    ax_c.set_xticks([1, 200, 400, 600, 800, 1003, 1153])
    ax_c.set_xticklabels(["1\n(GTG)", "200", "400", "600", "800", "1,003\n(circle)", "1,153\n(filter end)"])
    ax_c.set_xlabel("Nucleotide coordinate on canonical +Oblin-1 sequence & 1,153-nt filter (*SantaLucia 1998 Tm at 50 mM Na⁺, 50 nM oligo)")
    ax_c.spines["left"].set_visible(False)
    clean_axes(ax_c)
    ax_c.set_title("C   Genomic map, junction-padded decontamination FASTA (1,153 nt), and pan-clonal RT-PCR assays", loc="left", pad=6)

    save_fig(fig, "fig1_structure_and_architecture")


def make_figure_2() -> None:
    # Derive Panel A strictly from tracked manifests and Logan JSONL outputs
    enc = list(csv.DictReader((DATA / "manifest_encode_eclip_prjna63443.tsv").open(encoding="utf-8"), delimiter="\t"))
    e21_c = [r for r in enc if r["release_year"] == "2021" and r["role"] == "control_eclip"]
    e21_i = [r for r in enc if r["release_year"] == "2021" and r["role"] == "ip_eclip"]
    k_e21_c = sum(1 for r in e21_c if float(r["hrna2021_cov"]) >= 20.0)
    k_e21_i = sum(1 for r in e21_i if float(r["hrna2021_cov"]) >= 20.0)

    m8 = list(csv.DictReader((DATA / "manifest_clip_2021_8studies.tsv").open(encoding="utf-8"), delimiter="\t"))
    non_enc_in = [r for r in m8 if r["study"] != "PRJNA63443" and r["role"] == "input_smi"]
    non_enc_ip = [r for r in m8 if r["study"] != "PRJNA63443" and r["role"] in ("ip", "ip_isotype")]
    int_rna = [r for r in m8 if r["role"] == "internal_rnaseq"]
    k_nei = sum(1 for r in non_enc_in if float(r["hrna2021_cov"]) >= 20.0)
    k_nep = sum(1 for r in non_enc_ip if float(r["hrna2021_cov"]) >= 20.0)
    k_ir = sum(1 for r in int_rna if float(r["hrna2021_cov"]) >= 20.0)

    rip = list(csv.DictReader((DATA / "manifest_ripseq_native_2021.tsv").open(encoding="utf-8"), delimiter="\t"))
    k_rip = sum(1 for r in rip if float(r["hrna2021_cov"]) >= 20.0)

    fts = list(csv.DictReader((DATA / "manifest_frip_hypertribe_stamp.tsv").open(encoding="utf-8"), delimiter="\t"))
    fts21 = [r for r in fts if r["release_year"] == "2021"]
    k_fts21 = sum(1 for r in fts21 if float(r["hrna2021_cov"]) >= 20.0)

    e25 = [json.loads(l) for l in (DATA / "scan_encode_2025.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    e25_c = [r for r in e25 if r["organism"].startswith("control_eclip") and r["status"] == "ok"]
    e25_i = [r for r in e25 if r["organism"].startswith("ip_eclip") and r["status"] == "ok"]
    k_e25_c = sum(1 for r in e25_c if r["best_known_ref"] == "Clonal_eCLIP_Obelisk_1003nt" and r["known_kmer_hits_total"] >= 100)
    k_e25_i = sum(1 for r in e25_i if r["best_known_ref"] == "Clonal_eCLIP_Obelisk_1003nt" and r["known_kmer_hits_total"] >= 100)

    mf = [json.loads(l) for l in (DATA / "scan_membfree_frip_tribe_stamp.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    mf_ok = [r for r in mf if r["status"] == "ok"]
    k_mf = sum(1 for r in mf_ok if r["best_known_ref"] == "Clonal_eCLIP_Obelisk_1003nt" and r["known_kmer_hits_total"] > 0)

    # Panel B from audit_eclip1003_hrna15.tsv
    clip_studies = {
        "PRJNA63443": "ENCODE 2021 eCLIP\n(SMInput only)",
        "PRJNA576078": "capCLIP\n(PRJNA576078)",
        "PRJEB41023": "Other eCLIP / seCLIP / iCLIP\n(8 BioProjects)",
        "PRJNA756047": "Other eCLIP / seCLIP / iCLIP\n(8 BioProjects)",
        "PRJNA661432": "Other eCLIP / seCLIP / iCLIP\n(8 BioProjects)",
        "PRJNA691525": "Other eCLIP / seCLIP / iCLIP\n(8 BioProjects)",
        "PRJNA678713": "Other eCLIP / seCLIP / iCLIP\n(8 BioProjects)",
        "PRJNA714642": "Other eCLIP / seCLIP / iCLIP\n(8 BioProjects)",
        "PRJEB44137": "Other eCLIP / seCLIP / iCLIP\n(8 BioProjects)",
        "PRJNA762304": "Other eCLIP / seCLIP / iCLIP\n(8 BioProjects)",
        "PRJNA676025": "HITS-CLIP / meCLIP\n(3 BioProjects)",
        "PRJNA614917": "HITS-CLIP / meCLIP\n(3 BioProjects)",
        "PRJNA725901": "HITS-CLIP / meCLIP\n(3 BioProjects)",
    }
    group_counts: Counter[str] = Counter()
    with (DATA / "audit_eclip1003_hrna15.tsv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if float(row["cov"]) < 20.0:
                continue
            grp = clip_studies.get(row["study"], "Non-CLIP RNA-Seq outliers\n(2 wild + 2 trace; 3 studies)")
            group_counts[grp] += 1
    assert sum(group_counts.values()) == 126

    # Panel C: unified ranking by cols[2] (RawScore), matching reproduce_all_stats.py
    contigs: dict[str, dict[str, float | list[str]]] = {}
    cur = None
    for line in (DATA / "nitro_xray_contigs.fa").read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            cur = line[1:].split()[0]
            if not cur.startswith("SRR38626602__"):
                cur = None
                continue
            m_cov = re.search(r"cov([0-9.]+)", cur)
            contigs[cur] = {"cov": float(m_cov.group(1)) if m_cov else 1.0, "seq": []}
        elif cur is not None:
            contigs[cur]["seq"].append(line.strip().upper())

    top_hit: dict[str, tuple[float, str]] = {}
    with (DATA / "nitro_xray_refseq.tsv").open(encoding="utf-8") as f:
        f.readline()
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 7 or not cols[0].startswith("SRR38626602__"):
                continue
            q, raw_score, org = cols[0], float(cols[2]), cols[6]
            if q not in top_hit or raw_score > top_hit[q][0]:
                top_hit[q] = (raw_score, org)

    pts_c = []
    cat_counts: Counter[str] = Counter()
    for cid, info in contigs.items():
        seq = "".join(info["seq"])
        L = len(seq)
        if L < 500:
            continue
        gc = 100.0 * (seq.count("G") + seq.count("C")) / L
        org = top_hit.get(cid, (0.0, "NO_REFSEQ_HIT"))[1]
        if "Acinetobacter" in org:
            cat = "Acinetobacter"
        elif org == "NO_REFSEQ_HIT":
            cat = "NO_REFSEQ_HIT"
        elif "Mus musculus" in org:
            cat = "Mus musculus"
        else:
            cat = "Minor waterborne / other"
        cat_counts[cat] += 1
        pts_c.append((cid, L, gc, float(info["cov"]), cat, org))
    assert len(pts_c) == 63 and cat_counts["Acinetobacter"] == 44

    fig = plt.figure(figsize=(11.6, 7.5))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.12, 1.05], width_ratios=[1.22, 1.0], hspace=0.40, wspace=0.58)

    # ---- Panel A: Exact calendar-year 2021 + multi-year Logan direct scans ----
    ax_a = fig.add_subplot(gs[0, 0])
    cohorts = [
        ("7 non-ENCODE CLIP Inputs\n(2021 hrna_2021)", k_nei, len(non_enc_in), C_NAVY, "CMH vs IP: 1.65×10⁻⁹"),
        ("ENCODE 2021 SMInput\n(SRR148*, hrna_2021)", k_e21_c, len(e21_c), C_VERMILION, "Ref (BioSample P=1.1×10⁻⁶)"),
        ("7 non-ENCODE CLIP IPs\n(2021 hrna_2021)", k_nep, len(non_enc_ip), C_BLUE, ""),
        ("ENCODE 2021 IP eCLIP\n(on-bead 3' lig.)", k_e21_i, len(e21_i), C_SLATE, "P = 1.97×10⁻²⁵"),
        ("Same-lab RNA-Seq ctrls\n(4 CLIP studies, 2021)", k_ir, len(int_rna), C_SLATE, "CMH P = 5.35×10⁻²⁰"),
        ("Native RIP-Seq (2021)\n(99 studies, no memb.)", k_rip, len(rip), C_SLATE, "P = 3.41×10⁻⁵²"),
        ("STAMP + fRIP (2021)\n(38 STAMP + 3 fRIP)", k_fts21, len(fts21), C_SLATE, "hrna_2021"),
        ("ENCODE Feb 2025 SMInput\n(Logan direct scan)", k_e25_c, len(e25_c), C_TEAL, "vs IP 1/54: P=2.76×10⁻⁴"),
        ("fRIP/TRIBE/STAMP (Logan)\n(8 studies, 2018–2021)", k_mf, len(mf_ok), C_SLATE, "vs 2025: P=1.54×10⁻⁶"),
    ]
    y = np.arange(len(cohorts))
    rates = [100.0 * k / n for _, k, n, _, _ in cohorts]
    ax_a.barh(y, rates, height=0.62, color=[c[3] for c in cohorts], edgecolor=C_DARK, lw=0.65)
    ax_a.axhline(6.5, color=C_SLATE, ls="--", lw=0.75)
    for idx, (_lbl, k, n, col, ptxt) in enumerate(cohorts):
        rate = 100.0 * k / n
        if k > 0:
            s = f"{k}/{n} ({rate:.1f}%)" + (f"  {ptxt}" if ptxt else "")
            ax_a.text(rate + 1.2, idx, s, va="center", ha="left", fontsize=6.5, fontweight="bold" if col != C_BLUE else "normal", color=C_DARK if col == C_BLUE else col)
        else:
            ax_a.plot([0, 0.7], [idx, idx], color=C_SLATE, lw=2.0)
            s = f"0/{n} (0.0%)" + (f"  {ptxt}" if ptxt else "")
            ax_a.text(1.4, idx, s, va="center", ha="left", fontsize=6.5, color=C_DARK if idx in (3, 4, 5, 8) else C_SLATE, fontweight="bold" if idx in (3, 4, 5) else "normal")

    ax_a.set_yticks(y)
    ax_a.set_yticklabels([c[0] for c in cohorts], fontsize=6.8)
    ax_a.invert_yaxis()
    ax_a.set_xlim(0, 140)
    ax_a.set_xticks([0, 20, 40, 60, 80, 100])
    ax_a.set_xlabel("Runs positive for Clonal_eCLIP_Obelisk_1003nt (%)")
    ax_a.grid(axis="x", linestyle=":", alpha=0.45, color=C_SLATE)
    clean_axes(ax_a)
    ax_a.set_title("A   Calendar-year 2021 & direct Logan specificity", loc="left", pad=8)

    # ---- Panel B: Complete 126-hit hrna_2021 breakdown ----
    ax_b = fig.add_subplot(gs[0, 1])
    order_b = [
        ("Other eCLIP / seCLIP / iCLIP\n(8 BioProjects)", C_NAVY),
        ("ENCODE 2021 eCLIP\n(SMInput only)", C_VERMILION),
        ("capCLIP\n(PRJNA576078)", C_TEAL),
        ("HITS-CLIP / meCLIP\n(3 BioProjects)", C_BLUE),
        ("Non-CLIP RNA-Seq outliers\n(2 wild + 2 trace; 3 studies)", C_LIGHT),
    ]
    yb = np.arange(len(order_b))
    vals_b = [group_counts[k] for k, _ in order_b]
    ax_b.barh(yb, vals_b, height=0.58, color=[c for _, c in order_b], edgecolor=C_DARK, lw=0.7)
    for idx, val in enumerate(vals_b):
        pct = 100.0 * val / 126.0
        ax_b.text(val + 1.0, idx, f"{val} ({pct:.1f}%)", va="center", ha="left", fontsize=7.4, fontweight="bold" if idx < 4 else "normal", color=C_DARK)

    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([k for k, _ in order_b], fontsize=7.2)
    ax_b.invert_yaxis()
    ax_b.set_xlim(0, 64)
    ax_b.set_xlabel("Positive runs in hrna_2021 (n = 126; 122/126 = 96.8% CLIP)")
    ax_b.grid(axis="x", linestyle=":", alpha=0.45, color=C_SLATE)
    clean_axes(ax_b)
    ax_b.set_title("B   Audit of all 126 hrna_2021 hits (≥20% cov)", loc="left", pad=8)

    # ---- Panel C: Unbiased RefSeq community X-ray (Nov 2026 mouse seCLIP SRR38626602) ----
    ax_c = fig.add_subplot(gs[1, :])
    cat_styles = {
        "Acinetobacter": (C_TEAL, "o", f"Acinetobacter (predom. A. johnsonii): {cat_counts['Acinetobacter']}/63 ({100*cat_counts['Acinetobacter']/63:.1f}%)"),
        "NO_REFSEQ_HIT": (C_VERMILION, "D", f"NO_REFSEQ_HIT (led by Obelisk 1003 nt): {cat_counts['NO_REFSEQ_HIT']}/63 ({100*cat_counts['NO_REFSEQ_HIT']/63:.1f}%)"),
        "Mus musculus": (C_AMBER, "s", f"Mus musculus host: {cat_counts['Mus musculus']}/63 ({100*cat_counts['Mus musculus']/63:.1f}%)"),
        "Minor waterborne / other": (C_SLATE, "^", f"Minor waterborne/other (0.0% in ENCODE/UTSW): {cat_counts['Minor waterborne / other']}/63 ({100*cat_counts['Minor waterborne / other']/63:.1f}%)"),
    }
    ax_c.axhspan(39.0, 43.0, color=C_TEAL, alpha=0.08, zorder=0)
    ax_c.axhline(41.4, color=C_TEAL, ls="--", lw=0.9, alpha=0.7, zorder=1)
    ax_c.text(2860, 41.8, "A. johnsonii XBB1 genomic GC (41.4%)", ha="right", va="bottom", fontsize=7.1, color=C_TEAL, style="italic")

    ob_pt = None
    for cat, (col, mk, lbl) in cat_styles.items():
        sub = [p for p in pts_c if p[4] == cat]
        ax_c.scatter(
            [p[1] for p in sub], [p[2] for p in sub],
            s=[24 + 5.5 * math.sqrt(p[3]) for p in sub],
            c=col, marker=mk, edgecolor="white", lw=0.65, alpha=0.90, label=lbl,
            zorder=4 if cat == "NO_REFSEQ_HIT" else 3,
        )
        for p in sub:
            if "168089" in p[0]:
                ob_pt = p

    if ob_pt is not None:
        ax_c.scatter([ob_pt[1]], [ob_pt[2]], s=140, facecolors="none", edgecolors=C_CRIMSON, lw=1.6, zorder=6)
        ax_c.annotate(
            f"Clonal_eCLIP_Obelisk_1003nt\n(SRR38626602_168089: {ob_pt[1]} nt, GC {ob_pt[2]:.1f}%, {ob_pt[3]:.1f}×,\n99.75% id to 2021 ENCODE/UTSW/Glasgow)",
            xy=(ob_pt[1], ob_pt[2]), xytext=(1240, 26.5),
            fontsize=7.3, fontweight="bold", color=C_CRIMSON,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#FFF7ED", edgecolor=C_VERMILION, lw=0.8),
            arrowprops=dict(arrowstyle="->", color=C_CRIMSON, lw=1.1, connectionstyle="arc3,rad=-0.16"),
            zorder=7,
        )

    ax_c.set_xlim(450, 2900)
    ax_c.set_ylim(20, 82)
    ax_c.set_xlabel("Assembled contig length (nt; all 63 contigs ≥500 nt in SRR38626602)")
    ax_c.set_ylabel("Contig GC content (%)")
    ax_c.grid(True, linestyle=":", alpha=0.4, color=C_SLATE)
    clean_axes(ax_c)
    ax_c.legend(loc="upper right", ncol=2, frameon=True, facecolor="white", edgecolor=C_LIGHT, framealpha=0.95, fontsize=7.1)
    ax_c.set_title(
        "C   Unbiased RefSeq community X-ray of blind Nov 2026 mouse seCLIP SMInput1 (PRJNA1466807 / SRR38626602, NovaSeq X Plus)",
        loc="left", pad=8,
    )

    save_fig(fig, "fig2_protocol_specificity_and_xray")


def make_figure_3() -> None:
    s1003 = "".join(
        l.strip().upper()
        for l in (DECONTAM / "Clonal_eCLIP_Obelisk_1003nt.fa").read_text(encoding="utf-8").splitlines()
        if not l.startswith(">")
    )
    d1003 = s1003 + s1003

    # Dynamically compute divergences from tracked JSONLs & clade reference TSV
    def circle_div(seq: str) -> tuple[float, int, int]:
        rot = rotate_to_sd(seq.upper())
        sm = difflib.SequenceMatcher(None, s1003, rot, autojunk=False)
        m = sum(b.size for b in sm.get_matching_blocks())
        denom = max(len(rot), len(s1003))
        return 100.0 * (denom - m) / denom, denom - m, denom

    def linear_div(seq: str) -> tuple[float, int, int]:
        s = seq.upper()
        anc = next((i, d1003.find(s[i : i + 20])) for i in range(len(s) - 19) if d1003.find(s[i : i + 20]) != -1)
        sr = (anc[1] - anc[0]) % len(s1003)
        sub = d1003[sr : sr + len(s)]
        mism = sum(a != b for a, b in zip(sub, s))
        return 100.0 * mism / len(s), mism, len(s)

    e21 = {json.loads(l)["run"]: json.loads(l) for l in (DATA / "scan_eclip_000889.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()}
    e25 = {json.loads(l)["run"]: json.loads(l) for l in (DATA / "scan_encode_2025.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()}
    nov = {json.loads(l)["run"]: json.loads(l) for l in (DATA / "scan_blind_nov2026.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()}
    clade = {r["obelisk_id"]: r["nt_seq"] for r in csv.DictReader((DATA / "obelisk_000889_clade_ref.tsv").open(encoding="utf-8"), delimiter="\t")}

    raw_iso = [
        ("HapA: ENCODE/UTSW/Glasgow (n=5)", *circle_div(e21["SRR14842688"]["candidates"][0]["full_seq"]), C_NAVY),
        ("HapD: ENCODE Feb 2025 (SRR32026190)", *circle_div(e25["SRR32026190"]["candidates"][0]["full_seq"]), C_TEAL),
        ("HapB: ENCODE HepG2 (n=2, 2021)", *circle_div(e21["SRR14850137"]["candidates"][0]["full_seq"]), C_BLUE),
        ("HapC: ENCODE K562 (n=2, 2021)", *circle_div(e21["SRR14850352"]["candidates"][0]["full_seq"]), C_BLUE),
        ("Nov 2026 mouse SMIn1 (SRR38626602)", *linear_div(nov["SRR38626602"]["candidates"][0]["full_seq"]), C_VERMILION),
        ("Nov 2026 mouse SMIn2 (SRR38626601)", *linear_div(nov["SRR38626601"]["candidates"][0]["full_seq"]), C_VERMILION),
        ("Wild Japan sludge (SRR6960802)", *circle_div(clade["Obelisk_000889_000001_000006"]), C_AMBER),
        ("Wild Europe sludge (ERR2809085)", *circle_div(clade["Obelisk_000889_000001_000004"]), C_AMBER),
        ("Wild wastewater (SRR8840714)", *circle_div(clade["Obelisk_000889_000001_000003"]), C_AMBER),
        ("Wild Columbia R. (Obelisk_000889)", *circle_div(clade["Obelisk_000889_000001_000001"]), C_AMBER),
    ]

    # Dynamically compute Panel C counts
    sl = list(csv.DictReader((DATA / "manifest_aindicus_paired_sludge.tsv").open(encoding="utf-8"), delimiter="\t"))
    sl_rna = [r for r in sl if r["library_strategy"] == "RNA-Seq"]
    sl_dna = [r for r in sl if r["library_strategy"] == "WGS"]
    ai_wgs_ok = sum(1 for l in (DATA / "scan_aindicus_wgs.jsonl").read_text(encoding="utf-8").splitlines() if l.strip() and json.loads(l)["status"] == "ok")
    aj_wgs_ok = sum(1 for l in (DATA / "scan_ajohnsonii_wgs.jsonl").read_text(encoding="utf-8").splitlines() if l.strip() and json.loads(l)["status"] == "ok")

    fig = plt.figure(figsize=(11.6, 7.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.12, 1.0], width_ratios=[1.12, 1.12], hspace=0.44, wspace=0.58)

    # ---- Panel A: Clonal micro-haplotype complex vs wild relatives ----
    ax_a = fig.add_subplot(gs[0, 0])
    ya = np.arange(len(raw_iso))
    ax_a.barh(ya, [d[1] for d in raw_iso], height=0.62, color=[d[4] for d in raw_iso], edgecolor=C_DARK, lw=0.65)
    ax_a.axhline(5.5, color=C_SLATE, ls="--", lw=0.85)
    ax_a.text(6.15, 0.35, "Nitrocellulose CLIP\nclonal complex\n(0.00–0.53%)", ha="right", va="top", fontsize=6.7, fontweight="bold", color=C_NAVY)
    ax_a.text(6.15, 6.10, "Cell 2024 wild\nrelatives (1.5–4.2%)", ha="right", va="top", fontsize=6.7, fontweight="bold", color="#9A5B00")
    for idx, (_lbl, val, diff, denom, col) in enumerate(raw_iso):
        if val == 0.0:
            ax_a.plot([0, 0.08], [idx, idx], color=col, lw=2.3)
        ax_a.text(val + 0.11, idx, f"{val:.2f}% ({diff}/{denom:,})", va="center", ha="left", fontsize=6.5, color=C_DARK, fontweight="bold" if idx < 6 else "normal")

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([d[0] for d in raw_iso], fontsize=6.8)
    ax_a.invert_yaxis()
    ax_a.set_xlim(0, 6.35)
    ax_a.set_xlabel("Nucleotide divergence from HapA consensus (%, difflib)")
    ax_a.grid(axis="x", linestyle=":", alpha=0.45, color=C_SLATE)
    clean_axes(ax_a)
    ax_a.set_title("A   Clonal micro-haplotypes (2021–2026) vs. wild clade", loc="left", pad=8)

    # ---- Panel B: Chromosomal 10-kb bin coverage across 5 labs & 3 eukaryotic clades ----
    ax_b = fig.add_subplot(gs[0, 1])
    runs_b = [
        ("ENCODE Adrenal SMI (+)", 27.1, 0.8, 1.3),
        ("UTSW HCT116 Input (+)", 22.9, 0.8, 1.3),
        ("ENCODE K562 SMI (+)", 21.1, 0.8, 1.3),
        ("Mouse seCLIP SMIn1 (+)", 12.3, 1.3, 1.6),
        ("Mouse seCLIP SMIn2 (+)", 10.6, 1.0, 1.1),
        ("Glasgow SMI2+ (+)", 5.7, 0.8, 1.0),
        ("UCI T. brucei CLIP (+)", 5.1, 0.8, 0.8),
        ("Glasgow SMI2- (+)", 4.6, 1.0, 1.1),
        ("UTSW HCT116 IP (−)", 0.0, 0.0, 0.5),
        ("Glasgow OAS1 IP (−)", 0.0, 0.0, 0.2),
    ]
    yb = np.arange(len(runs_b))
    h = 0.26
    ax_b.barh(yb - h, [r[1] for r in runs_b], height=h, color=C_TEAL, edgecolor=C_DARK, lw=0.45, label="A. johnsonii XBB1 (ρ vs Obelisk cov = 0.720; fine 0.897)")
    ax_b.barh(yb, [r[2] for r in runs_b], height=h, color=C_AMBER, edgecolor=C_DARK, lw=0.45, label="R. pickettii 12J (rRNA only; ρ = 0.150)")
    ax_b.barh(yb + h, [r[3] for r in runs_b], height=h, color=C_SLATE, edgecolor=C_DARK, lw=0.45, label="F. johnsoniae UW101 (rRNA only; ρ = 0.512)")
    ax_b.axhline(7.5, color=C_SLATE, ls=":", lw=0.8)

    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([r[0] for r in runs_b], fontsize=7.0)
    ax_b.invert_yaxis()
    ax_b.set_xlim(0, 31)
    ax_b.set_xlabel("Chromosomal 10-kb bins covered (%, stride 40×15)")
    ax_b.grid(axis="x", linestyle=":", alpha=0.45, color=C_SLATE)
    clean_axes(ax_b)
    ax_b.legend(loc="lower right", frameon=True, facecolor="white", edgecolor=C_LIGHT, fontsize=6.4)
    ax_b.set_title("B   A. johnsonii dominance vs. kitome genomes (5 labs)", loc="left", pad=8)

    # ---- Panel C: Obelisk_Aindicus_1017nt RNA-only proof (manifest-derived) ----
    ax_c1 = fig.add_subplot(gs[1, 0])
    rna_pos = sum(1 for r in sl_rna if float(r["pebble_meta_cov"]) >= 20.0)
    dna_pos = sum(1 for r in sl_dna if float(r["pebble_meta_cov"]) >= 20.0)
    rna_dna = [
        ("Paired RNA\nmetatranscr.\n(2 studies)", rna_pos, len(sl_rna), C_TEAL),
        ("Paired DNA\nmetagenomes\n(2 studies)", dna_pos, len(sl_dna), C_SLATE),
        ("A. indicus\nWGS DNA\n(Logan ok)", 0, ai_wgs_ok, C_SLATE),
        ("A. johnsonii\nWGS DNA\n(Logan ok)", 0, aj_wgs_ok, C_SLATE),
    ]
    xc = np.arange(len(rna_dna))
    rates_c = [100.0 * k / n for _, k, n, _ in rna_dna]
    ax_c1.bar(xc, rates_c, width=0.52, color=[r[3] for r in rna_dna], edgecolor=C_DARK, lw=0.75)
    for idx, (_lbl, k, n, _col) in enumerate(rna_dna):
        pct = 100.0 * k / n
        ax_c1.text(idx, pct + 3.0, f"{k}/{n}\n({pct:.0f}%)", ha="center", va="bottom", fontsize=7.4, fontweight="bold" if idx == 0 else "normal", color=C_TEAL if idx == 0 else C_DARK)

    ax_c1.plot([0, 0, 1, 1], [116, 121, 121, 116], color=C_DARK, lw=0.9)
    ax_c1.text(0.5, 123, "Fisher P = 1.78 × 10⁻¹³", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=C_CRIMSON)

    ax_c1.set_xticks(xc)
    ax_c1.set_xticklabels([r[0] for r in rna_dna], fontsize=7.1)
    ax_c1.set_ylim(0, 138)
    ax_c1.set_yticks([0, 25, 50, 75, 100])
    ax_c1.set_ylabel("Runs positive for Obelisk_Aindicus_1017nt (%)")
    ax_c1.grid(axis="y", linestyle=":", alpha=0.45, color=C_SLATE)
    clean_axes(ax_c1)
    ax_c1.set_title("C   RNA-only verification of Obelisk_Aindicus_1017nt", loc="left", pad=8)

    # ---- Panel D: GC-stratified purity X-ray in PRJNA1095642 ----
    ax_c2 = fig.add_subplot(gs[1, 1])
    prjna = [
        ("CIP1\n..321*", 36, 341),
        ("SMX3\n..322", 8, 0),
        ("SMX2\n..323", 7, 0),
        ("CIP2\n..320", 4, 0),
        ("SMX1\n..324", 3, 0),
        ("TEC1\n..327*", 3, 58),
        ("CIP3\n..319", 2, 0),
        ("TEC2\n..326", 2, 0),
        ("TEC3\n..325", 0, 0),
    ]
    xd = np.arange(len(prjna))
    hgc = [p[1] for p in prjna]
    ax_c2.bar(xd, hgc, width=0.60, color=[C_VERMILION if p[2] > 0 else C_LIGHT for p in prjna], edgecolor=C_DARK, lw=0.7)
    for idx, (_lbl, gc_n, k25) in enumerate(prjna):
        ax_c2.text(idx, gc_n + 0.9, str(gc_n), ha="center", va="bottom", fontsize=7.3, fontweight="bold" if k25 > 0 else "normal", color=C_VERMILION if k25 > 0 else C_SLATE)

    ax_c2.annotate(
        "Obelisk_Aindicus_1017nt peak (341 k-mers)\nco-occurs with 36 activated-sludge contigs\n(GC ≥60%, Planctomycetaceae WYBS01) →\naxenic host attribution refuted",
        xy=(0.25, 36.0), xytext=(2.15, 25.5),
        fontsize=7.0, color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#FFF7ED", edgecolor=C_VERMILION, lw=0.8),
        arrowprops=dict(arrowstyle="->", color=C_VERMILION, lw=1.0, connectionstyle="arc3,rad=0.14"),
    )
    ax_c2.annotate(
        "TEC1 replicate\n(58 k-mers; +sludge\nmarkers 809 & 814)",
        xy=(5, 6.2), xytext=(5.4, 14.5),
        fontsize=6.9, color=C_VERMILION,
        arrowprops=dict(arrowstyle="->", color=C_VERMILION, lw=0.85),
    )

    ax_c2.set_xticks(xd)
    ax_c2.set_xticklabels([p[0] for p in prjna], fontsize=7.0)
    ax_c2.set_ylim(0, 43)
    ax_c2.set_ylabel("Contigs with GC ≥60% (≥350 nt)")
    ax_c2.grid(axis="y", linestyle=":", alpha=0.45, color=C_SLATE)
    clean_axes(ax_c2)
    ax_c2.set_title("D   GC-stratified purity X-ray of A. indicus PRJNA1095642", loc="left", pad=8)

    save_fig(fig, "fig3_clonality_and_gc_forensics")


def main() -> None:
    make_figure_1()
    make_figure_2()
    make_figure_3()
    print("Generated all 3 publication figures (SVG + PDF + 300-DPI PNG) in:", FIG_DIR)


if __name__ == "__main__":
    main()

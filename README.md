# obelisk-hunt

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24951225.svg)](https://doi.org/10.5281/zenodo.24951225)
[![CI](https://github.com/Transcendenceia/obelisk-hunt/actions/workflows/ci.yml/badge.svg)](https://github.com/Transcendenceia/obelisk-hunt/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/Transcendenceia/obelisk-hunt)](https://github.com/Transcendenceia/obelisk-hunt/releases/latest)
[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-blue.svg)](LICENSE)

**Discovery, forensic audit, and decontamination reference for `Clonal_eCLIP_Obelisk_1003nt` — a clonal, circular viroid-like RNA (Obelisk) embedded in commercial nitrocellulose membranes alongside *Acinetobacter johnsonii*.**

**Author:** Jhon Marlon Basayo Del Castillo (Independent Researcher, Trascendent, Vila-real, Spain · `marlon@trascendent.es`) · analysis assisted by an AI agent (Angie / OpenClaw)  
**Preprint PDF:** [`manuscript/obelisk_nitrocellulose_preprint.pdf`](manuscript/obelisk_nitrocellulose_preprint.pdf) (8 pages, vector figures; also attached to Release `v1.0.1`)  
**Zenodo DOI:** [`10.5281/zenodo.24951225`](https://doi.org/10.5281/zenodo.24951225) (all versions; `v1.0.1`: [`10.5281/zenodo.24951226`](https://doi.org/10.5281/zenodo.24951226))  
**Date:** 2026-12-07

## Overview

Commercial nitrocellulose membranes used in CLIP/eCLIP/seCLIP protocols were previously shown to harbor cell-free bacterial RNA derived from ***Acinetobacter johnsonii* XBB1 (`CP010350.1`)** (Van Nostrand et al., *Methods Mol. Biol.* 2017, `PMC5991800`; Sahadevan, Sekaran, Hentze et al., *Nucleic Acids Res.* 2026, `PMC13171450`). Standard eCLIP decontamination workflows therefore recommend filtering sequencing reads against `CP010350.1`.

Mining petabase-scale sequencing archives (NCBI PebbleScout, Logan `s3://logan-pub`, and ENA) with our Rust assembly-graph scanner (`obelisk-hunt`), we found that this nitrocellulose-borne *A. johnsonii* RNA fraction carries an **unannotated, circular 1,003-nt Obelisk (`Clonal_eCLIP_Obelisk_1003nt`)** that:

- Forms a closed circular de Bruijn loop (`1,033 nt` with exact `30-nt` overlap → `1,003 nt` circle; GC `40.88%`) across independent laboratories in North America and Europe (ENCODE/UCSD, UT Southwestern, MRC-University of Glasgow) with **0 SNPs (100.00% identity)** and persists through a blind **November 2026** mouse macrophage seCLIP dataset (`PRJNA1466807`, `99.75%`, 2 SNPs across `802 nt`).
- Encodes a canonical **216-aa Oblin-1 protein** (`94.44%` amino-acid identity to environmental `Obelisk_000889_000001_000001`) initiated at a bacterial **`GTG`** start codon preceded by a textbook Shine-Dalgarno motif (`GAGGAA` at `-13..-8`), conserving both `GVGY` and Domain A (`DGSPSWQEVSM`), and folds into a rod-like circular RNA secondary structure.
- Is **completely absent from `CP010350.1`, NCBI RefSeq, and 100 *A. johnsonii* WGS DNA runs**, thereby escaping existing `CP010350.1`-based eCLIP decontamination filters.
- Appears in **41 / 132 (31.06%)** ENCODE `Control eCLIP` (Size-Matched Input) runs versus **0 / 686** canonical ENCODE `IP eCLIP` runs ($P = 8.66 \times 10^{-36}$) and **0 / 4,059** membrane-free human RBP mapping runs (`fRIP`, `HyperTRIBE/STAMP`, native `RIP-Seq`; $P = 3.07 \times 10^{-65}$).

This repository also documents a second novel RNA-only circular Obelisk (**`Obelisk_Aindicus_1017nt`**, `1,017 nt`, `227-aa` Oblin-1, `0` shared 20-mers against all 21,437 *Cell* 2024 sequences, paired metatranscriptome vs. metagenome $P = 1.78 \times 10^{-13}$) together with a **GC-stratified purity audit** that prevented false cellular host attribution in *Acinetobacter* isolates (`PRJNA1095642`, `PRJNA400082`, `PRJNA768278`).

## Drop-in eCLIP / seCLIP Decontamination Filter

Append [`decontamination/Clonal_eCLIP_Obelisk_1003nt_decontam_filter.fa`](decontamination/Clonal_eCLIP_Obelisk_1003nt_decontam_filter.fa) to your existing *A. johnsonii* XBB1 (`CP010350.1`) / repeat-element pre-filtering index (STAR, Bowtie2, or BWA-MEM):

```bash
cat CP010350.1.fa decontamination/Clonal_eCLIP_Obelisk_1003nt_decontam_filter.fa > eclip_nitrocellulose_decontam.fa
```

Why `1,153 nt` instead of `1,003 nt`? The filter sequence appends the first `150 nt` of the circular genome to the 3' end so standard linear short-read aligners capture reads spanning the circular wrap-around junction without loss. The exact `1,003-nt` unit-length circular genome is provided in [`decontamination/Clonal_eCLIP_Obelisk_1003nt.fa`](decontamination/Clonal_eCLIP_Obelisk_1003nt.fa). See [`decontamination/USAGE.md`](decontamination/USAGE.md) for copy-paste **STAR (`YeoLab/eCLIP`)**, **Bowtie2**, **minimap2**, and **`nf-core/clipseq`** integration commands.

## Wet-Lab Validation Primers (1-Day Blank-Membrane Assay)

Three off-target-filtered primer pairs (verified against *A. johnsonii* XBB1, *R. pickettii*, and *F. johnsoniae*) are provided in [`decontamination/rt_pcr_primers.tsv`](decontamination/rt_pcr_primers.tsv):

1. **`ObNC_q` (`165 bp`):** Short diagnostic qRT-PCR across Oblin-1 Domain A (suitable for RNase-fragmented or blank-membrane Trizol RNA).
2. **`ObNC_circ` (`348 bp`):** Divergent circular-junction RT-PCR spanning `nt 1003 → 1` (`GTG` start) to prove circular topology directly.
3. **`ObNC_full` (`981 bp`):** Back-to-back divergent primers recovering 97.8% of the circle for single-pair Sanger verification.

## Repository Layout

- `src/` — Rust `obelisk-hunt` scanner (`cargo test`, zero `unsafe`, Clippy pedantic clean).
- `decontamination/` — Canonical circular FASTAs, linear-aligner junction-padded filter, and RT-PCR primer table.
- `scripts/reproduce_all_stats.py` — Deterministic offline verification of all statistics, Fisher tests, `hrna_2021` audit, Phase-2 1,429-run census, and microbial community X-ray (Python 3 stdlib only).
- `scripts/fold_viennarna.py` — Circular MFE and 100× dinucleotide-shuffle Z-score analysis via ViennaRNA (`uv run --with viennarna python3 scripts/fold_viennarna.py`).
- `scripts/generate_figures.py` — Reproducible generation of Figures 1–3 in vector SVG, vector PDF, and 300-DPI PNG (`uv run --with matplotlib --with viennarna python3 scripts/generate_figures.py`).
- `data/` — Raw JSONL scan outputs, PebbleScout audit tables, microbial community X-ray tables, and ViennaRNA folding results.
- `manuscript/` — Draft *Brief Communication* in Markdown (`brief_communication_draft.md`), Typst (`obelisk_nitrocellulose_preprint.typ`), LaTeX (`obelisk_nitrocellulose_preprint.tex`), compiled bioRxiv-ready PDF (`obelisk_nitrocellulose_preprint.pdf`), and publication figures (`figures/`).

## Building and Reproducing

```bash
# 1. Build and test the Rust scanner
cargo fmt --check
cargo clippy --all-targets --all-features -- -D warnings
cargo test
cargo build --release

# 2. Deterministically verify decontamination FASTAs/primers and reproduce all statistics offline
python3 scripts/verify_decontam_kit.py
python3 scripts/reproduce_all_stats.py

# 3. Reproduce exact circular RNA folding and publication figures (requires uv)
uv run --with viennarna python3 scripts/fold_viennarna.py
uv run --with matplotlib --with viennarna python3 scripts/generate_figures.py
uv run --with typst python3 -c "import typst; typst.compile('manuscript/obelisk_nitrocellulose_preprint.typ', output='manuscript/obelisk_nitrocellulose_preprint.pdf')"
```

### Scanning Additional Logan Runs

Download the Stanford *Cell* 2024 stringent catalog (`Supplementary_table_1_stringent_Obelisk_clustering_011724.tsv`) into `refs/Clustered_Obelisks/`, then run:

```bash
./target/release/obelisk-hunt scan \
  refs/Clustered_Obelisks \
  runs.tsv \
  out.jsonl \
  8 \
  25 \
  decontamination/Clonal_eCLIP_Obelisk_1003nt.fa
```

## License & Citation

- **Code (`src/`, `scripts/`):** MIT License (see [`LICENSE`](LICENSE)).
- **Manuscript, figures, and decontamination FASTA/primers (`manuscript/`, `decontamination/`, `data/`):** CC-BY-4.0.
- **Citation metadata:** See [`CITATION.cff`](CITATION.cff) or cite via Zenodo DOI [`10.5281/zenodo.24951225`](https://doi.org/10.5281/zenodo.24951225).

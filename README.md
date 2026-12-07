# obelisk-hunt

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24951225.svg)](https://doi.org/10.5281/zenodo.24951225)
[![CI](https://github.com/Transcendenceia/obelisk-hunt/actions/workflows/ci.yml/badge.svg)](https://github.com/Transcendenceia/obelisk-hunt/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/Transcendenceia/obelisk-hunt)](https://github.com/Transcendenceia/obelisk-hunt/releases/latest)
[![License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)
[![License: CC-BY-4.0](https://img.shields.io/badge/Text%20%26%20Data-CC--BY--4.0-lightgrey.svg)](LICENSE-CC-BY-4.0)

**Discovery, forensic audit, and decontamination reference for `Clonal_eCLIP_Obelisk_1003nt` — a clonal circular viroid-like RNA (Obelisk) micro-complex co-contaminating commercial nitrocellulose membranes alongside *Acinetobacter johnsonii*.**

**Author:** Jhon Marlon Basayo Del Castillo (Independent Researcher, Trascendent, Vila-real, Spain · `marlon@trascendent.es`) · analysis assisted by an AI agent (Angie / OpenClaw)  
**Preprint PDF:** [`manuscript/obelisk_nitrocellulose_preprint.pdf`](manuscript/obelisk_nitrocellulose_preprint.pdf) (compiled from canonical Typst source `manuscript/obelisk_nitrocellulose_preprint.typ`)  
**Zenodo DOI:** [`10.5281/zenodo.24951225`](https://doi.org/10.5281/zenodo.24951225) (concept DOI; `v1.0.1`: [`10.5281/zenodo.24951226`](https://doi.org/10.5281/zenodo.24951226))  
**Version / Date:** `v1.1.0` · `2026-12-07`

## Overview

Commercial nitrocellulose membranes used in CLIP/eCLIP/seCLIP protocols were previously shown to harbor cell-free bacterial RNA derived from ***Acinetobacter johnsonii* XBB1 (`CP010350.1`)** (Van Nostrand et al., *Methods Mol. Biol.* 2017, `PMC5991800`; independent review and pilot analysis by Sahadevan, Sekaran, Hentze et al., *Nucleic Acids Res.* 2026, `PMC13171450`). Standard eCLIP decontamination workflows therefore recommend filtering sequencing reads against `CP010350.1`.

Mining petabase-scale sequencing archives (NCBI PebbleScout, Logan `s3://logan-pub`, and ENA) with our Rust assembly-graph scanner (`obelisk-hunt`), we found that this nitrocellulose-borne *A. johnsonii* RNA fraction carries an **unannotated, circular 1,003-nt Obelisk (`Clonal_eCLIP_Obelisk_1003nt`)** that:

- Forms **10 closed circular de Bruijn self-loops** (`1,003–1,004 nt`, GC `40.88%`) across 4 tightly linked clonal micro-haplotypes (`99.70%–100.00%` identity; `HapA` shows **0 SNPs** across 5 circles in UCSD/ENCODE, UT Southwestern, and MRC-Glasgow), replicates blindly in **ENCODE February 2025** (`15/60` SMInput vs. `1/54` IP, $P = 2.76 \times 10^{-4}$, peak `1,115.4×`), and persists in a blind **November 2026** mouse macrophage seCLIP dataset (`PRJNA1466807`: `99.75%`, 2 SNPs / `802 nt` and `99.47%`, 3 SNPs / `563 nt`).
- Encodes a canonical **216-aa Oblin-1 protein** (`94.44%` AA identity to centroid `Obelisk_000889_000001_000001`; **`98.15%`** to European sludge relative `ERR2815270`) under strong purifying selection (**`dN/dS = 0.159–0.289`**). Initiates at a conserved bacterial **`GTG`** start codon (`6/6` clade members) with a canonical Shine–Dalgarno motif (`GAGGAA` at `−13..−8`, `76.9%` purine window); upstream in-frame candidates (`252 aa`, `234 aa`) are abolished by an in-frame `TAA` stop at codon `−15` in `ERR2809085`/`ERR2815270`.
- Folds into a thermodynamically stabilized circular rod-like structure (`ViennaRNA 2.8.0`: MFE `−322.40 kcal/mol`, `69.0%` paired, **`Z = −8.11`**, comparable to *Cell* 2024 positive controls `Obelisk-alpha` `Z = −8.68` and `Obelisk-S.s` `Z = −10.48`) supported by a **double compensatory base pair (`100:396 U–A ↔ A–U`)** and 6–9 hemi-compensatory pairs.
- Is **absent from `CP010350.1`, NCBI RefSeq, and 100 *A. johnsonii* WGS DNA runs** (`83 ok` in Logan), escaping existing `CP010350.1`-based eCLIP filters.
- Shows extreme, multi-study nitrocellulose specificity in **exact calendar-year 2021 `hrna_2021` denominators** (`122/126 = 96.8%` CLIP across 13 BioProjects):
  - **ENCODE 2021 (`PRJNA63443`, `SRR148*`):** **`41/72` (`56.94%`)** Control eCLIP vs. **`0/151`** IP eCLIP ($P = 1.97 \times 10^{-25}$; BioSample-collapsed `13/18` vs. `0/21`, $P = 1.05 \times 10^{-6}$).
  - **Stratified CMH across 8 studies (2021):** $P = 7.05 \times 10^{-32}$ — and **excluding ENCODE (7 independent studies):** `33/45` (`73.3%`) Input/SMI vs. `9/68` (`13.2%`) IP, CMH **$P = 1.65 \times 10^{-9}$** (`PRJEB44137` non-crosslinked `−UV` controls: `2/2 = 100%`).
  - **Same-lab internal `RNA-Seq` negative controls (4 CLIP BioProjects):** `21/29` (`72.4%`) Input/SMI vs. **`0/163` (`0.00%`)** `RNA-Seq` (CMH **$P = 5.35 \times 10^{-20}$**).
  - **Calendar-year 2021 native non-CLIP `RIP-Seq`:** **`0/859`** (`99` studies; $P = 3.41 \times 10^{-52}$ vs. ENCODE 2021; study-level Fisher $P \le 1.61 \times 10^{-4}$ for $N_{\text{CLIP}} \le 100$).
  - **Direct multi-year Logan scan of `fRIP-seq` / `HyperTRIBE` / `STAMP`:** **`0/76 ok`** (`8` studies; vs. ENCODE Feb 2025 `15/60`, $P = 1.54 \times 10^{-6}$).

This repository also documents a second novel RNA-only circular Obelisk (**`Obelisk_Aindicus_1017nt`**, `1,017 nt`, `227-aa` Oblin-1, `0` shared 20-mers against the 21,437 *Cell* 2024 stringent [`7,202`] + non-stringent [`14,235`] sequences, `dN/dS = 0.237` vs. 2014 reactor `SRR1171183`, paired metatranscriptome `26/26` vs. metagenome `0/20`, $P = 1.78 \times 10^{-13}$) together with a **GC-stratified purity audit** across 1,429 *Acinetobacter*/Moraxellaceae runs (`414` unique RNA / `465` total BioProjects).

## Drop-in eCLIP / seCLIP Decontamination Filter

Append [`decontamination/Clonal_eCLIP_Obelisk_1003nt_decontam_filter.fa`](decontamination/Clonal_eCLIP_Obelisk_1003nt_decontam_filter.fa) to your existing *A. johnsonii* XBB1 (`CP010350.1`) / repeat-element pre-filtering index:

```bash
cat CP010350.1.fa decontamination/Clonal_eCLIP_Obelisk_1003nt_decontam_filter.fa > eclip_nitrocellulose_decontam.fa
```

The `1,153-nt` filter appends the first `150 nt` of the circle to the 3' end so standard linear short-read aligners (`≤150-nt` reads) capture circular wrap-around junction reads seamlessly. The unit-length `1,003-nt` circle is in [`decontamination/Clonal_eCLIP_Obelisk_1003nt.fa`](decontamination/Clonal_eCLIP_Obelisk_1003nt.fa). See [`decontamination/USAGE.md`](decontamination/USAGE.md) for **STAR (`YeoLab/eCLIP`)**, **Bowtie2** (single-end & paired-end), **minimap2** (`samtools view -F 2308`), and **`nf-core/clipseq`** examples.

## Wet-Lab Validation Primers (1-Day Blank-Membrane Assay)

Three off-target-filtered primer pairs (`SantaLucia 1998` $T_m$ at `50 mM Na⁺`, `50 nM` oligo, `ct/4`; zero exact 14/15-mer 3' off-targets in *A. johnsonii* XBB1, *R. pickettii*, and *F. johnsoniae*) are provided in [`decontamination/rt_pcr_primers.tsv`](decontamination/rt_pcr_primers.tsv):

1. **`ObNC_q` (`165 bp`):** Diagnostic qRT-PCR across Oblin-1 Domain A (`nt 476–640`, $T_m$ `59.2–59.7 °C`).
2. **`ObNC_circ` (`300 bp`, pan-clonal `v1.1.0`):** Divergent circular-junction RT-PCR (`nt 862 → 1003|1 → 158`, $T_m$ `57.3–57.6 °C`). Shifted downstream from the `v1.0.1` forward primer (`nt 814–839`, `348 bp`) to avoid the polymorphic `nt 822` `4T/5T` homopolymer; matches `10/10` closed circles across `HapA/B/C/D`.
3. **`ObNC_full` (`981 bp`):** Back-to-back divergent primers recovering 97.8% of the circle for single-pair Sanger verification (`nt 534 → 1003|1 → 511`, $T_m$ `59.0–59.4 °C`).

## Repository Layout

- `src/` — Rust `obelisk-hunt` scanner (`edition = 2024`, MSRV `1.85`, `unsafe_code = "forbid"`, Clippy pedantic clean, 10 unit tests, rotation-invariant O(n) circular ORF scoring, bounded zstd decompression, streaming JSONL).
- `decontamination/` — Canonical circular FASTAs, 1,153-nt junction-padded filter, RT-PCR primer TSV, and `USAGE.md`.
- `scripts/verify_decontam_kit.py` — Deterministic checks on FASTAs, revcomp rotation equivalence with `data/clonal_eclip_obelisk_1003nt.fa`, SantaLucia (1998) $T_m$, uniqueness, 3' dimers, and 10/10 closed-circle primer match.
- `scripts/reproduce_all_stats.py` — Manifest-driven, assertion-backed offline verification of **every** manuscript statistic (Python 3 stdlib only; no hardcoded counts and no silent CI skips).
- `scripts/fold_viennarna.py` — Circular MFE, topology, and 100× Altschul–Erickson dinucleotide-shuffle Z-scores (`viennarna==2.8.0`).
- `scripts/generate_figures.py` — Manifest-driven generation of Figures 1–3 in SVG, PDF, and 300-DPI PNG (`matplotlib==3.11.2`, `viennarna==2.8.0`).
- `data/` — Tracked ENA run manifests, compact *Cell* 2024 clade reference, raw JSONL Logan scan outputs, PebbleScout audit tables, community X-ray tables, and ViennaRNA results. See [`data/README.md`](data/README.md) for the full provenance inventory.
- `manuscript/` — Canonical Typst source (`obelisk_nitrocellulose_preprint.typ`), compiled bioRxiv-ready PDF (`obelisk_nitrocellulose_preprint.pdf`), synchronized Markdown (`brief_communication_draft.md`), concise LaTeX mirror (`obelisk_nitrocellulose_preprint.tex`), and vector/raster figures (`figures/`).

## Building and Reproducing

```bash
# 1. Build and test the Rust scanner
cargo fmt --check
cargo clippy --all-targets --all-features -- -D warnings
cargo test
cargo build --release

# 2. Verify decontamination kit and reproduce all manuscript statistics offline (stdlib only)
python3 scripts/verify_decontam_kit.py
python3 scripts/reproduce_all_stats.py

# 3. Reproduce exact circular RNA folding, publication figures, and PDF (pinned via uv)
uv run --with viennarna==2.8.0 python3 scripts/fold_viennarna.py
uv run --with matplotlib==3.11.2 --with viennarna==2.8.0 python3 scripts/generate_figures.py
uv run --with typst==0.15.2 python3 -c "import typst; typst.compile('manuscript/obelisk_nitrocellulose_preprint.typ', output='manuscript/obelisk_nitrocellulose_preprint.pdf')"
```

### Scanning Additional Logan Runs

Download the Stanford *Cell* 2024 stringent catalog (`Supplementary_table_1_stringent_Obelisk_clustering_011724.tsv`) into `refs/Clustered_Obelisks/`, then run:

```bash
./target/release/obelisk-hunt scan \
  refs/Clustered_Obelisks \
  runs.tsv \
  out.jsonl \
  8 \
  50 \
  decontamination/Clonal_eCLIP_Obelisk_1003nt.fa
```

## License & Citation

- **Software (`src/`, `scripts/`):** MIT License ([`LICENSE`](LICENSE)).
- **Manuscript, figures, decontamination FASTAs/primers, and data (`manuscript/`, `decontamination/`, `data/`):** CC-BY-4.0 ([`LICENSE-CC-BY-4.0`](LICENSE-CC-BY-4.0)).
- **Citation metadata:** See [`CITATION.cff`](CITATION.cff) or cite via Zenodo DOI [`10.5281/zenodo.24951225`](https://doi.org/10.5281/zenodo.24951225).

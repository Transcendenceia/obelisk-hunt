# A clonal circular viroid-like RNA (Obelisk) co-contaminates commercial nitrocellulose membranes alongside *Acinetobacter johnsonii* and evades standard CLIP/eCLIP decontamination filters

> **Canonical PDF source:** [`obelisk_nitrocellulose_preprint.typ`](obelisk_nitrocellulose_preprint.typ) → [`obelisk_nitrocellulose_preprint.pdf`](obelisk_nitrocellulose_preprint.pdf). This Markdown file is synchronized with `v1.1.0`.

**Author:** Jhon Marlon Basayo Del Castillo (Independent Researcher, Trascendent, Vila-real, Spain; `marlon@trascendent.es`) · analysis assisted by an AI agent (Angie / OpenClaw)  
**Version / Date:** `v1.1.0` · `2026-12-07`  
**Archival DOI:** [`10.5281/zenodo.24951225`](https://doi.org/10.5281/zenodo.24951225) (`v1.0.1`: `10.5281/zenodo.24951226`)  
**Repository:** [`github.com/Transcendenceia/obelisk-hunt`](https://github.com/Transcendenceia/obelisk-hunt) · Code: MIT (`LICENSE`) · Text/Data: CC-BY-4.0 (`LICENSE-CC-BY-4.0`)

---

## Abstract

Commercial nitrocellulose membranes used in CLIP/eCLIP/seCLIP workflows harbor cell-free bacterial RNA derived from *Acinetobacter johnsonii* XBB1 (`CP010350.1`), which enters post-membrane-ligated Size-Matched Input (SMInput) libraries and is routinely mitigated by aligning reads against `CP010350.1` (Van Nostrand et al., *Methods Mol. Biol.* 2017; Sahadevan et al., *Nucleic Acids Res.* 2026). Mining NCBI PebbleScout, Logan (`s3://logan-pub`), and ENA with our Rust assembly-graph scanner (`obelisk-hunt`), we discovered an unannotated, circular 1,003-nt viroid-like RNA (Obelisk), **`Clonal_eCLIP_Obelisk_1003nt`**, co-contaminating this nitrocellulose-associated RNA fraction. It forms closed circular de Bruijn loops (`40.88%` GC), folds into a thermodynamically stabilized circular rod-like structure (`ViennaRNA 2.8.0` circular MFE `-322.40 kcal/mol`, `68.99%` paired, `Z = -8.11`, backed by double compensatory pair `100:396 U–A ↔ A–U` and 6–9 hemi-compensatory pairs), and encodes a canonical `216-aa` Oblin-1 protein under strong purifying selection (`dN/dS = 0.159–0.289`; `94.44%` AA identity to centroid `Obelisk_000889`, `98.15%` to European relative `ERR2815270`) initiated at a conserved bacterial `GTG` start codon preceded by `GAGGAA` (`-13..-8`). In calendar-year 2021 `hrna_2021`, `122/126` (`96.8%`) hits `≥20%` coverage come from nitrocellulose CLIP protocols across 13 BioProjects, including **`41/72` (`56.94%`)** 2021 ENCODE `Control eCLIP` SMInput runs vs. **`0/151`** 2021 ENCODE `IP eCLIP` runs ($P = 1.97 \times 10^{-25}$; BioSample-level `13/18` vs. `0/21`, $P = 1.05 \times 10^{-6}$). Across 8 independent 2021 CLIP studies, stratified CMH confirms Input enrichment ($P = 7.05 \times 10^{-32}$; excluding ENCODE: `33/45` vs. `9/68`, $P = 1.65 \times 10^{-9}$), while matched same-lab internal `RNA-Seq` controls are **`0/163`** (CMH $P = 5.35 \times 10^{-20}$) and 2021 native non-CLIP `RIP-Seq` runs are **`0/859`** across 99 studies ($P = 3.41 \times 10^{-52}$; study-level $P \le 1.61 \times 10^{-4}$). Direct multi-year Logan scanning yields **`0/76`** across indexed `fRIP-seq`, `HyperTRIBE`, and `STAMP` controls (`8` studies) while blindly replicating `Clonal_eCLIP_Obelisk_1003nt` in ENCODE February 2025 (`15/60` SMInput vs. `1/54` IP, $P = 2.76 \times 10^{-4}$) and November 2026 mouse seCLIP (`PRJNA1466807`, `99.75%` over `802 nt`). We provide a 1,153-nt junction-padded decontamination FASTA, pan-clonal RT-PCR primers (`ObNC_q` 165 bp, `ObNC_circ` 300 bp, `ObNC_full` 981 bp), and a GC-stratified purity audit across 1,429 *Acinetobacter*/Moraxellaceae runs (`414` unique RNA / `465` total BioProjects) including novel RNA-only `Obelisk_Aindicus_1017nt` (`dN/dS = 0.237`, paired RNA `26/26` vs. DNA `0/20`, $P = 1.78 \times 10^{-13}$).

---

## Summary Tables (`v1.1.0`, verified by `scripts/reproduce_all_stats.py`)

### Table 1A — In-frame start-codon candidates (stop `TAA` nt 649–651)

| Candidate | nt | ORF (aa) | Upstream `−16..−4` | Purine % | SD `GAGGAA` | Evolutionary status in `Obelisk_000889` |
|---|---:|---:|---|---:|:---:|---|
| `TTG` (`−36`) | 896 | 252 | `TACAACGTGAAAC` | 61.5% | No | Absent in `SRR7687097/106`; blocked by `TAA@−15` in Europe |
| `GTG` (`−18`) | 950 | 234 | `GTTTGACCATGAT` | 46.2% | No | Blocked by in-frame `TAA@−15` in `ERR2809085`/`ERR2815270` |
| **`GTG` (`+1`)** | **1** | **216** | **`AGCGAGGAACAGT`** | **76.9%** | **Yes (`−13..−8`)** | **100% conserved (`6/6`); `dN/dS = 0.159–0.289`** |
| `ATG` (`+37`) | 109 | 180 | `AAAACCTTTTACT` | 38.5% | No | Internal truncation |

### Table 1B — Circular thermodynamic folding (`ViennaRNA 2.8.0`, `n = 100` dinuc shuffles, `seed = 42`)

| Sequence | Len | GC (%) | Circ MFE | MFE/nt | Ens. FE | Paired (%) | hp / ml | Shuf MFE (mean ± SD) | Z |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`Clonal_eCLIP_Obelisk_1003nt`** | 1,003 | 40.88 | −322.40 | −0.3214 | −338.63 | 68.99 | 12 / 3 | −250.67 ± 8.85 | **−8.11** |
| **`Obelisk_Aindicus_1017nt`** | 1,017 | 51.23 | −385.50 | −0.3791 | −404.74 | 70.80 | 6 / 2 | −332.55 ± 8.80 | **−6.02** |
| `Obelisk_000889` (wild centroid) | 1,005 | 40.90 | −317.40 | −0.3158 | −333.80 | 69.85 | 13 / 3 | −249.53 ± 8.15 | **−8.33** |
| `Obelisk-alpha` (*Cell* 2024 ctrl) | 1,167 | 39.67 | −377.60 | −0.3236 | −402.50 | 73.52 | 2 / 0 | −290.21 ± 10.07 | **−8.68** |
| `Obelisk-S.s` (SK36 host ctrl) | 1,137 | 41.86 | −381.40 | −0.3354 | −404.83 | 72.30 | 4 / 1 | −288.59 ± 8.85 | **−10.48** |

### Table 2 — Exact calendar-year 2021 `hrna_2021` & direct Logan protocol specificity

| Human Assay Cohort | Source | Nitrocell. | Runs | Studies | Hits | Rate | Exact Test $P$ |
|---|---|---|---:|---:|---:|---:|---:|
| **ENCODE 2021 `Control eCLIP` (`SRR148*`)** | `hrna_2021` | Yes | 72 | 1 | **41** | **56.94%** | Ref (BioSample `1.05e-06`) |
| ENCODE 2021 `IP eCLIP` (`SRR148*`) | `hrna_2021` | Yes (on-bead) | 151 | 1 | 0 | 0.00% | `1.97e-25` |
| **7 non-ENCODE CLIP Inputs (2021)** | `hrna_2021` | Yes | 45 | 7 | **33** | **73.33%** | CMH vs IP: `1.65e-09` |
| 7 non-ENCODE CLIP IPs (2021) | `hrna_2021` | Yes | 68 | 7 | 9 | 13.24% | 8-study CMH: `7.05e-32` |
| Same-lab internal `RNA-Seq` (4 CLIP studies) | `hrna_2021` | No | 163 | 4 | 0 | 0.00% | CMH vs `21/29`: `5.35e-20` |
| Native `RIP-Seq` (2021, excl. CLIP) | `hrna_2021` | No | 859 | 99 | 0 | 0.00% | `3.41e-52` |
| `STAMP` (38) + `fRIP` (3) (2021) | `hrna_2021` | No | 41 | 3 | 0 | 0.00% | — |
| **ENCODE Feb 2025 SMInput (`SRR320*`)** | Logan direct | Yes | 60 | 1 | **15** | **25.00%** | vs IP `1/54`: `2.76e-04` |
| ENCODE Feb 2025 IP (`SRR319/320*`) | Logan direct | Yes (on-bead) | 54 | 1 | 1 | 1.85% | `≥200` k-mer: `10/60` vs `0/54` |
| `fRIP` (21) + `TRIBE` (18) + `STAMP` (37) | Logan direct | No | 76 | 8 | 0 | 0.00% | vs 2025: `1.54e-06` |

## Clonal Micro-Haplotypes (10 Closed Circles, 2021–2025) & Outliers

- **`HapA` (`1,003 nt`, 0 diffs, `100.00%`):** 5 closed circles (`SRR14842688` ENCODE K562, `SRR13067822/23/27` UTSW, `SRR15520607` Glasgow) + 4 linear contigs in ENCODE Feb 2025.
- **`HapB` (`1,003 nt`, `T405A` + `TC894CT`, `99.80%`):** 2 closed ENCODE HepG2 circles (`SRR14850137`, `SRR14844326`).
- **`HapC` (`1,004 nt`, `T405A` + `5T@822` + `TC894CT`, `99.70%`):** 2 closed ENCODE K562 circles (`SRR14850352`, `SRR14842838` — same BioSample `SAMN06121657` as `HapA` `SRR14842688`) + Feb 2025 `SRR32006832` (`997 nt`).
- **`HapD` (`1,004 nt`, `5T@822`, `99.90%`):** 1 closed Feb 2025 ENCODE K562 circle (`SRR32026190`, `27.9×`), matching Glasgow `SRR15520606` (`968 nt`).
- **Nov 2026 mouse seCLIP (`PRJNA1466807`):** `SRR38626602` (`802 nt`, `12.4×`, `99.751%`, `T367A` + `A459T`); `SRR38626601` (`563 nt`, `7.2×` contig / `8.0×` run max, `99.467%`, `T228A` + `T405A` + `A459T`).
- **4 non-CLIP `hrna_2021` outliers:** `SRR12609421` & `SRR12609623` (`PRJNA662344`, TB blood, wild relatives `95.68%–98.20%`), `SRR14231757` (`PRJNA721707`, HeLa NextSeq 550, trace k-mers), `SRR16100916` (`PRJNA767056`, hippocampal/lithium HiSeq 4000, `219-nt` trace).
- **PebbleScout `wgs` hits (`UYOA01` 77.6%, `UYNX01` 76.6%):** Verified in ENA as `PRJNA395784` (`library_source = VIRAL RNA`, Brasília wastewater virome, Brazil).

## Pan-Clonal RT-PCR Primers (`decontamination/rt_pcr_primers.tsv`)

SantaLucia (1998) unified nearest-neighbor $T_m$ at `50 mM Na⁺`, **`50 nM`** oligo (`ct/4`), minimal 3' dimer complementarity (`≤3 nt`), zero exact 14/15-mer 3' off-targets in `CP010350.1`, `CP001068.1`, and `CP000685.1`:

- **`ObNC_q` (`165 bp`, Domain A):** `ObNC_qF` `5'-ACAAGGGCAACCTGAGAATTTCGAGC-3'` (`59.7 °C`) / `ObNC_qR` `5'-TGGCCAAACCGTTACATCGGGAG-3'` (`59.2 °C`).
- **`ObNC_circ` (`300 bp`, `nt 862 → 1003|1 → 158`, pan-clonal `v1.1.0`):** `ObNC_circF` `5'-GAACTCCGGTTCTCACTGTACAACG-3'` (`57.6 °C`) / `ObNC_circR` `5'-TCTTGGGAATTGTCTTTGGTGACCTG-3'` (`57.3 °C`). Replaces `v1.0.1` `ObNC_circF` (`nt 814–839`, `348 bp`) to avoid `nt 822` `4T/5T`.
- **`ObNC_full` (`981 bp`, `nt 534 → 1003|1 → 511`):** `ObNC_fullF` `5'-AATGCAAAGCGGTAAGGCAAACTGG-3'` (`59.0 °C`) / `ObNC_fullR` `5'-AACCGTCGAAGCTCGAAATTCTCAGG-3'` (`59.4 °C`).

See [`obelisk_nitrocellulose_preprint.typ`](obelisk_nitrocellulose_preprint.typ) for the full narrative text, figure captions, and bibliography.

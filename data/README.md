# `data/` Inventory & Provenance Guide

This directory holds the raw scan outputs, NCBI PebbleScout audit tables, ENA run manifests, thermodynamic folding results, and exploratory forensic checks referenced in the `obelisk-hunt` repository and preprint.

> **Important orientation note:** [`clonal_eclip_obelisk_1003nt.fa`](clonal_eclip_obelisk_1003nt.fa) preserves the raw Logan self-loop assembly orientation from `SRR14842688`, which is the **reverse complement rotated 193 nt** relative to the canonical `+Oblin-1` genome in [`../decontamination/Clonal_eCLIP_Obelisk_1003nt.fa`](../decontamination/Clonal_eCLIP_Obelisk_1003nt.fa). Both represent the exact same 1,003-nt circular molecule (verified by `scripts/verify_decontam_kit.py`).

## 1. Core Reproducibility Manifests (Derived from ENA & PebbleScout; Asserted in CI)

| File | Scope | Backs |
|---|---|---|
| `manifest_encode_eclip_prjna63443.tsv` | All 818 ENCODE `PRJNA63443` eCLIP runs with ENA `first_public` release dates (`2017`: 481 IP; `2021`: 72 Control + 151 IP; `2025`: 60 Control + 54 IP) and `hrna_2021` coverage | Table 2, Fig. 2A, ENCODE 2021 vs. 2025 denominator split |
| `manifest_clip_2021_8studies.tsv` | All 501 runs across the 8 calendar-year 2021 human eCLIP/seCLIP/iCLIP BioProjects (`PRJNA63443`, `PRJNA678713`, `PRJNA756047`, `PRJNA661432`, `PRJNA691525`, `PRJNA714642`, `PRJEB41023`, `PRJEB44137`), labeled as `input_smi`, `ip`, `ip_isotype`, `non_cl_ctrl`, or `internal_rnaseq` | 8-study & 7-study (non-ENCODE) CMH tests; 4-study same-lab `RNA-Seq` negative controls (`0/163`) |
| `manifest_ripseq_native_2021.tsv` | All 859 human calendar-year 2021 native non-CLIP `RIP-Seq` runs (99 BioProjects, excluding `"clip"` titles and the 13 verified nitrocellulose CLIP studies) | Table 2, Fig. 2A, study-level Fisher test |
| `manifest_frip_hypertribe_stamp.tsv` | Full `≤2021` ENA census of genuine human `fRIP-seq` (320 runs, 6 studies; 3 in 2021), `HyperTRIBE` (18 runs, 2 studies, 2020), and `STAMP` (38 runs, 2 studies, 2021) | Table 2, release-year breakdown, Logan negative-control scan |
| `manifest_aindicus_paired_sludge.tsv` | All 46 paired metagenome (`WGS`, n=20) and metatranscriptome (`RNA-Seq`, n=26) runs in `PRJNA624319` + `PRJNA601861` | Fig. 3C, `Obelisk_Aindicus_1017nt` RNA-only proof (`26/26` vs. `0/20`) |
| `obelisk_000889_clade_ref.tsv` | Compact offline subset of Zheludev et al. (*Cell* 2024) stringent + non-stringent sequences (`Obelisk_000889` 1–6, `ERR2809064`, `SRR5467140`, and top `Obelisk_Aindicus_1017nt` Oblin-1 relatives) | Offline CI assertions for `GTG` start, `-15 TAA` upstream stop, `dN/dS`, covariation (`100:396`), and AA identities |

## 2. Primary `obelisk-hunt` Logan Assembly-Graph Scans

| File(s) | Scope | Backs |
|---|---|---|
| `scan_eclip_000889.jsonl` (+ `runs_eclip_000889.tsv`) | 35 human CLIP/eCLIP/capCLIP runs from `PRJNA63443`, `PRJNA678713`, `PRJNA756047`, `PRJNA576078` (9 closed `self_loop` circles across micro-haplotypes `HapA`/`HapB`/`HapC`) | Results §1 & §3, Fig. 3A, micro-haplotype table |
| `scan_encode_2025.jsonl` (+ `runs_encode_2025.tsv`) | All 114 ENCODE Feb 2025 eCLIP runs (`60` Control + `54` IP, `114/114 ok` in Logan; 10th closed `self_loop` circle `SRR32026190`) | Results §3 longitudinal blind replication (`2025`) |
| `scan_blind_nov2026.jsonl` (+ `runs_blind_nov2026.tsv`) | Blind Nov 2026 mouse macrophage seCLIP (`PRJNA1466807`: `SRR38626602` 802 nt, `SRR38626601` 563 nt) | Results §3, Fig. 3A |
| `scan_membfree_frip_tribe_stamp.jsonl` (+ `runs_membfree_frip_tribe_stamp.tsv`) | Direct Logan scan of 376 human `fRIP-seq` / `HyperTRIBE` / `STAMP` runs (`0` hits to `Clonal_eCLIP_Obelisk_1003nt` across all indexed runs) | Table 2 direct multi-year Logan negative controls |
| `scan_acineto_nonbaumannii_all.jsonl`, `scan_moraxellaceae_other_all.jsonl`, `scan_abaumannii_diverse.jsonl`, `scan_aindicus_wgs.jsonl`, `scan_ajohnsonii_wgs.jsonl` (+ matching `runs_*.tsv`) | Phase-2 1,429-run *Acinetobacter*/Moraxellaceae census (1,311 `ok`, 46 raw candidates across 414 unique RNA / 465 total BioProjects) | Results §5, Fig. 3C |
| `scan_organoids_PRJNA788896.jsonl` (+ `runs_organoids_PRJNA788896.tsv`) | Human intestinal organoids (`33/33` `ok` poly-A runs positive for trace `Obelisk-S.s` index hopping) | Results §5 index-hopping case study |
| `tbrucei_prjna290850.jsonl`, `tbrucei_independent.jsonl` (+ `.tsv`) | *T. brucei* RET1 CLIP (`PRJNA290850`, 2016) vs. independent *T. brucei* RNA-seq controls | Results §3 (historical 2016 detection) & Fig. 3B |
| `pebble_top_verify.jsonl` (+ `.tsv`) | Logan verification of top environmental PebbleScout hits, including `SRR1171183` (2014 reactor `1,017-nt` circular relative of `Obelisk_Aindicus_1017nt`) | Results §5, `Obelisk_Aindicus_1017nt` `dN/dS` |

## 3. PebbleScout Audits, Community X-Ray, and RNA Folding

| File(s) | Description |
|---|---|
| `audit_eclip1003_hrna15.tsv` | Complete annotated table of all 137 `hrna_2021` hits `≥15%` coverage (126 hits `≥20%` across 16 BioProjects: 122 nitrocellulose CLIP + 4 RNA-Seq outliers). |
| `pebble_eclip1003_hrna_2021.tsv`, `pebble_eclip1003_hrna_2021_top1000.tsv` | Raw NCBI PebbleScout `hrna_2021` outputs (460 hits down to `0.93%` cov, all released in calendar year 2021). |
| `pebble_eclip1003_sra_microbe.tsv` | PebbleScout `sra_microbe` sweep capturing historical `2012` (`SRR390359`) and `2016` (`SRR2125766`, `SRR2845187`) hits. |
| `pebble_eclip1003_wgs.tsv`, `pebble_eclip1003_wgs_vol2.tsv` | PebbleScout WGS sweeps. The two high-coverage hits (`UYOA01` `77.6%`, `UYNX01` `76.6%`, `SAMN07414803/04`) are misfiled **viral RNA** viromes (`PRJNA395784`, Brasília wastewater), not bacterial DNA. |
| `pebble_eclip1003_refseq.tsv`, `pebble_eclip1003_meta.tsv`, `pebble_eclip1003_meta_vol2.tsv` | Zero RefSeq hits; environmental wastewater/freshwater `Obelisk_000889` hits. |
| `pebble_aindicus_*.tsv` | PebbleScout `hrna_2021`, `meta`, `meta_vol2` (top-25 & top-500), and `sra_microbe` sweeps for `Obelisk_Aindicus_1017nt`. |
| `nitro_xray_contigs.fa`, `nitro_xray_refseq.tsv` | All 63 assembled contigs `≥500 nt` in blind Nov 2026 mouse seCLIP `SRR38626602` and their PebbleScout RefSeq classifications (Fig. 2C). |
| `viennarna_folding.json` | Exact ViennaRNA 2.8.0 circular MFE, partition function, circular topology, and 100× Altschul–Erickson dinucleotide-shuffle Z-scores (`seed = 42`), including *Cell* 2024 positive controls `Obelisk_alpha_1167nt` and `Obelisk_Ssanguinis_1137nt` (Table 1, Fig. 1A–B). |

## 4. Exploratory Forensic & Purity-Audit Files (Archived for Traceability)

- **Phase-2 candidate RefSeq validation:** `cands_nonbaum_morax.fa`, `cands_nonbaum_morax_refseq.tsv` (13 deduplicated representatives of the 25 non-*baumannii* + other Moraxellaceae candidates), `cands_abaumannii.fa`, `cands_abaumannii_refseq.tsv` (all 21 *A. baumannii* candidates).
- **GC-stratified purity & 16S rRNA checks:** `16s_SRR14848462.*`, `16s_SRR2125766.*`, `16s_SRR28543321.*`, `SRR2125766_top10.*`, `purity_SRR16962873.*`, `purity_SRR28543321.*`, `purity_abaum_hits.*`, `contam_check_abaum.*`, `lowcov_contam_abaum.*`, `srr28543321_highgc.fa`, `tri_kingdom_shared.fa`, `tri_kingdom_refseq.tsv`.
- **Earlier exploratory scans & query FASTAs:** `scan_acinetobacter_rna.jsonl`, `scan_abaum_followup.jsonl`, `scan_oncology_paired.jsonl`, `hrna_top5.*`, `pilot_isolates.tsv`, `meta_abaumannii_all.tsv`, `check_acineto_*`, `cand_SRR5985510_ob674.fa`, `cand_SRR8209789.fa`, `extra_acineto_obelisks.fa`, `named25.fa`, `janhob_q.fa`, `ob889.fa`, `obelisk_000889.fa`, `obelisk_aindicus_1017nt.fa`, `pebble_named25_sra_microbe.tsv`.
- **`clinical_meta/`:** ENA metadata snapshots (`.tsv`) and NCBI BioSample JSONs for candidate human/CLIP BioProjects audited during Phase 1 (`PRJNA63443.tsv` is >12 MB and gitignored; its exact 818-run eCLIP subset is tracked in `manifest_encode_eclip_prjna63443.tsv`).

> **Note on `longest_orf_aa` in JSONL files:** In `v1.0.x` scan outputs (`scan_eclip_000889.jsonl`), `obelisk-hunt` reported the longest upstream bacterial-start ORF (`252 aa` from `TTG` at nt 896) rather than canonical `216-aa` `Oblin-1` (`GTG` at nt 1). As shown in `reproduce_all_stats.py`, both European wild relatives (`ERR2809085`, `ERR2815270`) carry an in-frame `TAA` stop at codon `−15` that abolishes both `252-aa` (`TTG@896`) and `234-aa` (`GTG@950`) extensions while leaving `GTG@1` (`216 aa`) and its canonical Shine–Dalgarno motif (`GAGGAA`, `−13..−8`) intact.

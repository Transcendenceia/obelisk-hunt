# Decontamination & Wet-Lab Validation Usage Guide

This directory provides ready-to-use reference files for removing `Clonal_eCLIP_Obelisk_1003nt` reads from CLIP / eCLIP / seCLIP sequencing libraries and for verifying the circular RNA on blank nitrocellulose membranes.

## Files

| File | Length / Format | Purpose |
| --- | --- | --- |
| `Clonal_eCLIP_Obelisk_1003nt_decontam_filter.fa` | `1,153 nt` FASTA | **Recommended for linear aligners** (`STAR`, `Bowtie2`, `BWA-MEM2`, `minimap2`). Appends the first `150 nt` of the circular genome to the 3' end (`1,003 + 150 = 1,153 nt`) so reads spanning the circular wrap-around junction (`nt 1003 → 1`) align seamlessly. |
| `Clonal_eCLIP_Obelisk_1003nt.fa` | `1,003 nt` FASTA | Exact unit-length closed circular sequence (oriented `+Oblin-1`, `GTG` start at `nt 1..3`, Shine-Dalgarno `GAGGAA` at `-13..-8`). |
| `Obelisk_Aindicus_1017nt.fa` | `1,017 nt` FASTA | Divergent wastewater RNA-only circular Obelisk (`ATG` start at `nt 1..3`). |
| `rt_pcr_primers.tsv` | TSV (3 primer pairs) | Off-target-filtered diagnostic (`165 bp`), pan-clonal divergent circular-junction (`300 bp`, updated in v1.1.0 to avoid the polymorphic `nt 822` poly-T indel; v1.0.1 used `348 bp` starting at `nt 814`), and near-full-circle (`981 bp`) RT-PCR assays. $T_m$ values use SantaLucia (1998) at `50 mM Na+`, `50 nM` oligo (`ct/4`). |

## 1. Combine with *Acinetobacter johnsonii* XBB1 (`CP010350.1`)

If your CLIP pre-filtering step already removes *A. johnsonii* XBB1 (`CP010350.1`) or Repbase repeat reads, concatenate the `1,153-nt` filter before building the contaminant index:

```bash
cat CP010350.1.fa decontamination/Clonal_eCLIP_Obelisk_1003nt_decontam_filter.fa \
  > eclip_nitrocellulose_decontam.fa
```

## 2. Pipeline Integration Examples

### STAR (`YeoLab/eCLIP` / ENCODE repeat-filter stage)

Append `Clonal_eCLIP_Obelisk_1003nt_decontam_filter.fa` to your repeat / contaminant FASTA (e.g. Repbase + `CP010350.1`) and rebuild the pre-filter index:

```bash
STAR --runMode genomeGenerate \
  --genomeDir star_nitrocellulose_decontam \
  --genomeFastaFiles eclip_nitrocellulose_decontam.fa \
  --genomeSAindexNbases 10
```

Then run your usual pre-mapping filter (`--outReadsUnmapped Fastx`) prior to host-genome alignment.

### Bowtie2 (lightweight pre-alignment screen)

```bash
bowtie2-build eclip_nitrocellulose_decontam.fa bt2_nitrocellulose_decontam

# Single-end: discard reads mapping to A. johnsonii XBB1 or Clonal_eCLIP_Obelisk_1003nt
bowtie2 -x bt2_nitrocellulose_decontam -U trimmed_reads.fastq.gz \
  --very-sensitive --un-gz clean_reads.fastq.gz -S /dev/null

# Paired-end (e.g. standard 2x50..2x150 eCLIP): keep only concordantly unmapped pairs
bowtie2 -x bt2_nitrocellulose_decontam -1 R1.trimmed.fastq.gz -2 R2.trimmed.fastq.gz \
  --very-sensitive --un-conc-gz clean_R%.fastq.gz -S /dev/null
```

> **Read-length note:** The `150-nt` 3' wrap (`1,153 nt` total) covers all single/paired short reads up to `150 nt` spanning the circular junction (`nt 1003 → 1`). For longer reads (`250–300 nt` or amplicon/long-read sequencing), build a `2×` tandem dimer (`cat` the `1,003-nt` circle sequence twice).

### minimap2 (rapid audit of existing unmapped FASTQ/BAM reads)

```bash
# Exclude unmapped (4), secondary (256), and supplementary (2048) alignments (-F 2308)
# so reads inside the duplicated nt 1..150 wrap are counted once.
minimap2 -ax sr decontamination/Clonal_eCLIP_Obelisk_1003nt_decontam_filter.fa \
  unmapped_reads.fastq.gz | samtools view -F 2308 -c -
```

### `nf-core/clipseq`

Include `Clonal_eCLIP_Obelisk_1003nt_decontam_filter.fa` inside your custom small-RNA / pre-mapping contaminant FASTA passed to the pre-alignment step, or screen unmapped reads post-hoc with `bowtie2` / `minimap2` above to quantify membrane-derived Obelisk burden per sample (especially in SMInput controls and post-membrane-ligated CLIP variants such as capCLIP, HITS-CLIP, meCLIP, and chimeric eCLIP).

## 3. Verifying Integrity Locally

```bash
python3 scripts/verify_decontam_kit.py
```

This checks exact sequence lengths (`1,003`, `1,153`, `1,017 nt`), exact `150-nt` circular wrap equality, reverse-complement rotation equivalence with `data/clonal_eclip_obelisk_1003nt.fa`, `GTG` start and `GAGGAA` Shine-Dalgarno coordinates, exact SantaLucia (1998) $T_m$ values (`50 mM Na+`, `50 nM` oligo), and exact primer binding positions and circular amplicon sizes (`165`, `300`, and `981 bp`).

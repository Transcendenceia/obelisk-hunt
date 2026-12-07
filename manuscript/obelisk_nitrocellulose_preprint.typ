#set document(
  title: "A clonal circular viroid-like RNA (Obelisk) co-contaminates commercial nitrocellulose membranes alongside Acinetobacter johnsonii and evades standard CLIP/eCLIP decontamination filters",
  author: "Jhon Marlon Basayo Del Castillo",
)

#set page(
  paper: "a4",
  margin: (top: 2.0cm, bottom: 2.0cm, left: 1.95cm, right: 1.95cm),
  header: context {
    if counter(page).get().first() > 1 [
      #set text(size: 7.5pt, fill: rgb("#64748B"))
      #grid(
        columns: (1fr, auto),
        align: (left, right),
        [Clonal Obelisk co-contamination of commercial nitrocellulose membranes (v1.1.0)],
        [Preprint — Not Yet Peer-Reviewed],
      )
      #v(-4pt)
      #line(length: 100%, stroke: 0.4pt + rgb("#CBD5E1"))
    ]
  },
  footer: context {
    set text(size: 8pt, fill: rgb("#64748B"))
    align(center)[Page #counter(page).display() of #counter(page).final().first()]
  },
)

#set text(font: ("Liberation Serif", "DejaVu Serif", "Linux Libertine"), size: 9.6pt, fill: rgb("#1E293B"))
#set par(justify: true, leading: 0.60em, spacing: 0.85em)
#show table: set par(justify: false)
#set heading(numbering: none)

#show heading.where(level: 1): it => {
  v(0.65em)
  set text(font: ("Liberation Sans", "DejaVu Sans"), size: 11.2pt, weight: "bold", fill: rgb("#0F172A"))
  block(it.body)
  v(0.14em)
  line(length: 100%, stroke: 0.5pt + rgb("#CBD5E1"))
  v(0.22em)
}

#show heading.where(level: 2): it => {
  v(0.45em)
  set text(font: ("Liberation Sans", "DejaVu Sans"), size: 9.8pt, weight: "bold", fill: rgb("#1B365D"))
  block(it.body)
  v(0.12em)
}

#show raw.where(block: false): box.with(
  fill: rgb("#F1F5F9"),
  inset: (x: 2.3pt, y: 0pt),
  outset: (y: 1.6pt),
  radius: 2pt,
)
#show raw: set text(font: ("DejaVu Sans Mono", "Liberation Mono"), size: 8.2pt, fill: rgb("#0F172A"))

// ---- Header block ----
#block(
  fill: rgb("#F8FAFC"),
  stroke: (left: 3pt + rgb("#1B365D")),
  inset: (left: 10pt, right: 10pt, top: 6pt, bottom: 6pt),
  width: 100%,
)[
  #text(font: ("Liberation Sans", "DejaVu Sans"), size: 8pt, weight: "bold", fill: rgb("#0E7C7B"))[
    BRIEF COMMUNICATION / TECHNICAL NOTE  •  BIOINFORMATICS & RNA BIOLOGY  •  PREPRINT v1.1.0
  ]
]

#v(0.35em)

#text(font: ("Liberation Sans", "DejaVu Sans"), size: 15pt, weight: "bold", fill: rgb("#0F172A"))[
  A clonal circular viroid-like RNA (Obelisk) co-contaminates commercial nitrocellulose membranes alongside #emph[Acinetobacter johnsonii] and evades standard CLIP/eCLIP decontamination filters
]

#v(0.35em)

#block[
  #set par(justify: false, leading: 0.45em)
  #text(size: 10pt, weight: "bold")[Jhon Marlon Basayo Del Castillo#super[1,\*]] \
  #text(size: 8.5pt, fill: rgb("#475569"))[
    #super[1] Independent Researcher, Trascendent, Vila-real, Spain #h(0.8em) | #h(0.8em) Date: 2026-12-07 (v1.1.0) #h(0.8em) | #h(0.8em) DOI: #link("https://doi.org/10.5281/zenodo.24951225")[`10.5281/zenodo.24951225`] \
    #super[\*] Correspondence: `marlon@trascendent.es` #h(0.8em) | #h(0.8em) Repository: #link("https://github.com/Transcendenceia/obelisk-hunt")[`github.com/Transcendenceia/obelisk-hunt`]
  ]
]

#v(0.55em)

// ---- Abstract box ----
#block(
  fill: rgb("#F8FAFC"),
  stroke: 0.6pt + rgb("#CBD5E1"),
  radius: 3pt,
  inset: 10.5pt,
  width: 100%,
)[
  #text(font: ("Liberation Sans", "DejaVu Sans"), size: 9.4pt, weight: "bold", fill: rgb("#1B365D"))[Abstract]
  #v(0.22em)
  Commercial nitrocellulose membranes used in crosslinking and immunoprecipitation (CLIP/eCLIP/seCLIP) workflows are a documented source of cell-free bacterial RNA derived from #emph[Acinetobacter johnsonii] XBB1 (`CP010350.1`), which enters post-membrane-ligated Size-Matched Input (SMInput) libraries and is routinely mitigated by aligning reads against `CP010350.1` (Van Nostrand et al., #emph[Methods Mol. Biol.] 2017; Sahadevan et al., #emph[Nucleic Acids Res.] 2026). By mining petabase-scale sequencing archives (NCBI PebbleScout, Logan `s3://logan-pub`, and ENA) with a streaming assembly-graph circular-RNA scanner (`obelisk-hunt`), we discovered that this nitrocellulose-associated #emph[A. johnsonii] RNA fraction carries an unannotated, circular 1,003-nt viroid-like RNA (Obelisk), designated #strong[`Clonal_eCLIP_Obelisk_1003nt`]. This replicon forms an exact closed de Bruijn circle (40.88% GC), folds into a thermodynamically stabilized circular rod-like structure (ViennaRNA 2.8.0 circular MFE #sym.minus;322.40 kcal/mol, 69.0% paired, dinucleotide-shuffle #emph[Z] = #sym.minus;8.11, supported by a double compensatory base pair `100:396 U–A` ↔ `A–U` and 6–9 hemi-compensatory pairs), and encodes a canonical 216-aa Oblin-1 protein under strong purifying selection (`dN/dS` = 0.159–0.289; 94.44% AA identity to centroid `Obelisk_000889`, 98.15% to European sludge relative `ERR2815270`) initiated at a conserved bacterial `GTG` start codon preceded by a Shine–Dalgarno motif (`GAGGAA` at #sym.minus;13..#sym.minus;8). Across the calendar-year 2021 human RNA-seq archive (`hrna_2021`), 122/126 (96.8%) hits #sym.gt.eq;20% coverage arise from nitrocellulose-based CLIP protocols across 13 BioProjects, including 41/72 (56.94%) 2021 ENCODE `Control eCLIP` SMInput runs versus 0/151 canonical on-bead-ligated 2021 ENCODE `IP eCLIP` runs (#emph[P] = 1.97 #sym.times 10#super[#sym.minus;25]\; BioSample-level 13/18 vs. 0/21, #emph[P] = 1.05 #sym.times 10#super[#sym.minus;6]). Across 8 independent 2021 eCLIP/seCLIP/iCLIP studies, stratified Cochran–Mantel–Haenszel testing confirms Input enrichment (#emph[P] = 7.05 #sym.times 10#super[#sym.minus;32]\; excluding ENCODE: 33/45 vs. 9/68, #emph[P] = 1.65 #sym.times 10#super[#sym.minus;9]), whereas matched same-lab internal `RNA-Seq` libraries are 0/163 (#emph[P] = 5.35 #sym.times 10#super[#sym.minus;20]) and calendar-year 2021 native non-CLIP `RIP-Seq` runs are 0/859 across 99 studies (#emph[P] = 3.41 #sym.times 10#super[#sym.minus;52]\; study-level #emph[P] #sym.lt.eq; 1.61 #sym.times 10#super[#sym.minus;4]). Direct multi-year Logan scanning yields 0/76 hits across indexed `fRIP-seq`, `HyperTRIBE`, and `STAMP` controls (8 studies) while blindly replicating `Clonal_eCLIP_Obelisk_1003nt` in ENCODE's February 2025 eCLIP submission (15/60 SMInput vs. 1/54 IP, #emph[P] = 2.76 #sym.times 10#super[#sym.minus;4]) and a November 2026 mouse macrophage seCLIP study (`PRJNA1466807`, 99.75% over 802 nt). Across 10 closed circles (`2021–2025`), four tightly linked clonal micro-haplotypes (`99.70%–100.00%`, including 5 zero-SNP North America/Europe circles) contrast sharply with wild Eurasian/North American `Obelisk_000889` relatives (`1.50%–4.47%` divergence). Because it is absent from `CP010350.1`, NCBI RefSeq, and 100 #emph[A. johnsonii] WGS DNA runs, it bypasses existing decontamination filters. We provide a drop-in 1,153-nt junction-padded decontamination FASTA, pan-clonal RT-PCR primers for 1-day blank-membrane testing, and a GC-stratified purity audit across 1,429 #emph[Acinetobacter]/Moraxellaceae runs featuring a second novel RNA-only Obelisk (`Obelisk_Aindicus_1017nt`, `dN/dS` = 0.237, paired RNA vs. DNA #emph[P] = 1.78 #sym.times 10#super[#sym.minus;13]).
]

= Introduction

Obelisks are a recently discovered class of \~1 kb circular, rod-like, viroid-like RNAs encoding a conserved protein superfamily (Oblin-1) that is widespread across human oral and gut metatranscriptomes as well as global wastewater and freshwater environments (Zheludev et al., #emph[Cell] 2024, `PMC11949080`; 29,959 90%-clustered sequences reported, of which 7,202 stringent and 14,235 non-stringent sequences constitute the 21,437 cataloged records distributed in Table S1). To date, only one cellular bacterial host lineage—the Gram-positive commensal #emph[Streptococcus sanguinis] (strain SK36)—has been experimentally verified, leaving the cellular host range of the vast majority of cataloged Obelisk lineages unknown.

In parallel, functional genomics relies heavily on UV-crosslinking and immunoprecipitation protocols—including eCLIP, seCLIP, iCLIP, capCLIP, HITS-CLIP, and meCLIP—that transfer protein–RNA complexes from SDS-PAGE gels onto commercial nitrocellulose membranes prior to RNA excision and library construction. Nearly a decade ago, Van Nostrand et al. (#emph[Methods Mol. Biol.] 2017, `PMC5991800`) experimentally demonstrated by direct Trizol extraction of fresh, cell-free nitrocellulose membranes (with RNase, DNase, and no-RT controls) that standard commercial membranes harbor bona fide bacterial RNA matching #emph[Acinetobacter johnsonii] XBB1 (`CP010350.1`). They further established the biochemical mechanism explaining why this contaminant selectively enriches in Size-Matched Input (SMInput) libraries rather than canonical eCLIP immunoprecipitations (IP): canonical eCLIP IP performs 3' RNA adapter ligation #emph[on-bead prior to] SDS-PAGE and nitrocellulose transfer, whereas SMInput performs 3' RNA adapter ligation #emph[after] eluting RNA from the nitrocellulose membrane. An independent review and pilot analysis by Sahadevan, Sekaran, Hentze et al. (#emph[Nucleic Acids Res.] 2026, `PMC13171450`) recently confirmed that #emph[A. johnsonii] XBB1 remains the predominant nitrocellulose-derived contaminant in modern CLIP datasets.

Standard eCLIP decontamination pipelines consequently include #emph[A. johnsonii] XBB1 (`CP010350.1`) in pre-alignment filtering indices. However, `CP010350.1` represents the chromosomal DNA sequence of #emph[A. johnsonii]. Because Obelisks are extrachromosomal, RNA-only circular replicons absent from bacterial genomes and NCBI RefSeq, any Obelisk carried by nitrocellulose-embedded bacteria would systematically evade `CP010350.1`-based filters and persist undetected in public functional genomics archives. Here, using petabase-scale search (NCBI PebbleScout) and streaming assembly-graph analysis over Logan (`s3://logan-pub`, `PMC12424806`), we uncover, characterize, and provide ready-to-use computational and wet-lab reagents for precisely such an unannotated Obelisk contaminant, while critically evaluating #emph[A. johnsonii] as a candidate Gram-negative host and demonstrating a GC-stratified purity safeguard for archive-based host discovery.

= Results

== 1. Discovery, molecular characterization, and evolutionary validation of `Clonal_eCLIP_Obelisk_1003nt`

Screening the calendar-year 2021 human RNA-seq index (`hrna_2021`) in NCBI PebbleScout with stringent Obelisk centroids from Zheludev et al. (#emph[Cell] 2024) revealed a striking cluster of high-coverage hits matching environmental cluster `Obelisk_000889` in ENCODE and independent CLIP/eCLIP datasets. Streaming assembly-graph reconstruction of Logan `.contigs.fa.zst` files with our Rust scanner `obelisk-hunt` independently recovered #strong[10 closed circular de Bruijn self-loops] (1,033–1,034 nt raw contigs with exact 30-nt Minia/BCALM2 terminal overlap, trimming to #strong[1,003–1,004-nt circles]) across 2021 and 2025 datasets, anchored at 100.00% identity (`HapA`, 1,003 nt) across ENCODE/UCSD (`SRR14842688`, 394.1#sym.times), UT Southwestern (`SRR13067822`, 758.0×; `SRR13067823`, 500.3×; `SRR13067827`, 370.6#sym.times), and MRC-University of Glasgow (`SRR15520607`, 11.8#sym.times).

In canonical `+Oblin-1` orientation (`decontamination/Clonal_eCLIP_Obelisk_1003nt.fa`; raw Logan orientation preserved in `data/clonal_eclip_obelisk_1003nt.fa` as the exact reverse complement rotated 193 nt), `Clonal_eCLIP_Obelisk_1003nt` exhibits all molecular, evolutionary, and thermodynamic hallmarks of a bona fide bacterial-associated Obelisk (Figure 1):

- #strong[Base composition and circularity:] 1,003 nt circular RNA with 40.88% GC—closely matching the 41.43% genomic GC content of #emph[A. johnsonii] XBB1 (`CP010350.1`).
- #strong[Canonical `GTG`-initiated Oblin-1 ORF under strong purifying selection:] A 216-aa open reading frame initiated at the bacterial alternative start codon `GTG` (nt 1..651; stop `TAA` at 649..651), sharing #strong[94.44% (204/216) AA identity] with the `Obelisk_000889_000001_000001` centroid (1,005 nt, Columbia River) and up to #strong[98.15% (212/216) AA identity] with European sludge relative `ERR2815270` (`ERR2809085`: 211/216 = 97.69%). Notably, #strong[all 6/6 stringent `Obelisk_000889` catalog members initiate at `GTG`] (not `ATG`; translated as `M` under bacterial table 11 in #emph[Cell] 2024) preceded by a textbook Shine–Dalgarno motif (`GAGGAA` at #sym.minus;13..#sym.minus;8 within `GTCAAGCGAGGAACAGTCAA`, complementary to the bacterial 16S rRNA 3' anti-SD `ACCTCCTTA` present in `CP010350.1`). Both signature Oblin-1 motifs—`GVGY` (`RYIGVGYKDKGNLR`, nt 451–492) and Domain A (`SSFDGSPSWQEVSM`, nt 496–537)—are intact and 100% conserved in `ERR2809085`/`ERR2815270` (`F168`/`S173`, vs. conservative `Y168`/`T173` in North American relatives). Pairwise Nei–Gojobori comparison across all 5 intact wild `Obelisk_000889` ORFs demonstrates strong purifying selection (#strong[`dN/dS` = 0.159–0.289]\; `dS` = 0.037–0.124, `dN` = 0.009–0.028).
- #strong[Resolution of alternative in-frame start codons (Table 1A):] Two longer upstream in-frame starts share the `TAA` stop—`TTG` at nt 896 (`−36`, 252 aa; reported as `longest_orf_aa` in raw `v1.0.x` JSONL output) and `GTG` at nt 950 (`−18`, 234 aa)—plus a shorter downstream `ATG` at codon `+37` (nt 109, 180 aa). Only #strong[`GTG` at nt 1 (216 aa)] carries a canonical Shine–Dalgarno motif (`GAGGAA`) and the highest upstream purine content (`76.9%` in `−16..−4` vs. `38.5%–61.5%`). Decisively, both closest European wild relatives (`ERR2809085`, `ERR2815270`) carry an #strong[in-frame `TAA` stop codon at position `−15`], completely abolishing both 252-aa and 234-aa extensions while leaving `GTG@+1` intact (`TTG@−36` is also absent from Columbia River `SRR7687097`/`SRR7687106`).
- #strong[Thermodynamic folding and compensatory base-pair evolution (Table 1B; Figure 1A–B):] Exact circular MFE folding (`ViennaRNA 2.8.0`, `md.circ = 1`) versus 100 Altschul–Erickson dinucleotide-preserving circular shuffles confirms highly significant stabilization (`MFE` = #sym.minus;322.40 kcal/mol, #sym.minus;0.3214 kcal/mol/nt, 68.99% paired, #strong[#emph[Z] = #sym.minus;8.11]) directly comparable to #emph[Cell] 2024 positive controls `Obelisk-alpha` (`−0.3236/nt`, #emph[Z] = #sym.minus;8.68) and #emph[S. sanguinis] SK36 `Obelisk-S.s` (`−0.3354/nt`, #emph[Z] = #sym.minus;10.48). Mapping wild `Obelisk_000889` substitutions onto the 346 circular base pairs identifies a #strong[double compensatory switch at `100:396` (`U–A` ↔ `A–U`)] in `SRR7687097`/`SRR7687106` plus #strong[6–9 hemi-compensatory pairs (`G•U` ↔ Watson–Crick)] (`10/15` mutated base pairs preserved in `SRR7687106`).
- #strong[Novelty relative to RefSeq, WGS DNA, and #emph[Cell] 2024:] `Clonal_eCLIP_Obelisk_1003nt` yields 0 hits in NCBI RefSeq and 0 hits across 100 #emph[A. johnsonii] WGS DNA runs (`83 ok` in Logan). Two high-coverage hits in PebbleScout's `wgs` index (`UYOA01` 77.6%, `UYNX01` 76.6%, `SAMN07414803/04`) trace in ENA to `PRJNA395784`—a #strong[`library_source = VIRAL RNA`] wastewater virome from Brasília, Brazil filed under a WGS prefix—confirming strict RNA-only status while extending the environmental `Obelisk_000889` clade to South America. Across the 21,437 sequences in Zheludev et al. (#emph[Cell] 2024; 7,202 stringent + 14,235 non-stringent), every cataloged relative diverges by #strong[1.50%–4.18% (`difflib`) / 1.79%–4.47% (banded Needleman–Wunsch)], including Japan `SRR6960802` (`1,003 nt`, 98.50% / 98.21%), Europe `ERR2809085`/`ERR2815270` (`1,004 nt`, 98.21% / 98.01%), non-stringent `ERR2809064` (unit `1,004 nt`, 98.41%) and partial `SRR5467140` (`764 nt`, 98.43%), `SRR8840714` (`1,005 nt`, 96.92% / 96.62%), and Columbia River `SRR7687097` (`1,005 nt`, 95.82% / 95.53%). Shared upstream `A` at `−2` and `F168`/`S173` Domain A place `Clonal_eCLIP_Obelisk_1003nt` firmly within the #strong[Eurasian wastewater subclade].

#figure(
  image("figures/fig1_structure_and_architecture.svg", width: 100%),
  caption: [
    #strong[Molecular structure, thermodynamic stabilization, and decontamination/RT-PCR architecture of `Clonal_eCLIP_Obelisk_1003nt`.]
    (#strong[A]) Exact ViennaRNA 2.8.0 circular MFE 2D layout (`naview`) colored by `Oblin-1` ORF (nt 1–651, teal), conserved `GVGY` + Domain A motifs (nt 451–537, vermilion), non-coding circle (nt 652–1,003, navy), bacterial `GTG` start/circular junction (`1003→1`), and Shine–Dalgarno `GAGGAA` (nt 991–996).
    (#strong[B]) Native circular MFE compared against 100 Altschul–Erickson dinucleotide-preserving circular shuffles (±1 SD and ±2 SD) for `Clonal_eCLIP_Obelisk_1003nt`, `Obelisk_000889`, `Obelisk_Aindicus_1017nt`, and #emph[Cell] 2024 positive controls `Obelisk-alpha` (`1,167 nt`) and `Obelisk-S.s` SK36 (`1,137 nt`).
    (#strong[C]) Linearized circular map incorporating the 150-nt junction wrap (1,153-nt filter), polymorphic `nt 822` `4T/5T` indel marker, and pan-clonal RT-PCR assays (`ObNC_q`, updated `ObNC_circ` 300 bp, and `ObNC_full`).
  ],
) <fig1>

#v(0.25em)
#block(breakable: false)[
  #text(font: ("Liberation Sans", "DejaVu Sans"), size: 8.2pt, weight: "bold")[
    Table 1A. Evaluation of all four in-frame start-codon candidates sharing `TAA` stop (nt 649–651) in `Clonal_eCLIP_Obelisk_1003nt`.
  ]
  #v(0.15em)
  #set text(size: 7.6pt)
  #table(
    columns: (1.1fr, auto, auto, 1.55fr, auto, auto, 2.3fr),
    align: (left, right, right, left, right, center, left),
    stroke: (x: none, y: 0.4pt + rgb("#CBD5E1")),
    fill: (_, row) => if row == 0 or row == 3 { rgb("#F1F5F9") } else { none },
    inset: (x: 4pt, y: 3.6pt),
    [*Candidate*], [*nt*], [*ORF (aa)*], [*Upstream `−16..−4`*], [*Purine %*], [*SD `GAGGAA`*], [*Evolutionary status in `Obelisk_000889`*],
    [`TTG` (`−36`)], [896], [252], [`TACAACGTGAAAC`], [61.5%], [No], [Absent in `SRR7687097/106`; blocked by `TAA@−15` in Europe],
    [`GTG` (`−18`)], [950], [234], [`GTTTGACCATGAT`], [46.2%], [No], [Blocked by in-frame `TAA@−15` in `ERR2809085`/`ERR2815270`],
    [*`GTG` (`+1`)*], [*1*], [*216*], [*`AGCGAGGAACAGT`*], [*76.9%*], [*Yes (`−13..−8`)*], [*100% conserved (6/6); `dN/dS` = 0.159–0.289*],
    [`ATG` (`+37`)], [109], [180], [`AAAACCTTTTACT`], [38.5%], [No], [Internal truncation missing conserved N-terminus],
  )
]

#v(0.25em)
#block(breakable: false)[
  #text(font: ("Liberation Sans", "DejaVu Sans"), size: 8.2pt, weight: "bold")[
    Table 1B. Exact circular thermodynamic folding (ViennaRNA 2.8.0, `md.circ = 1`, 100 dinucleotide shuffles, `seed = 42`; `data/viennarna_folding.json`).
  ]
  #v(0.15em)
  #set text(size: 7.5pt)
  #table(
    columns: (2.25fr, auto, auto, auto, auto, auto, auto, auto, 1.25fr, auto),
    align: (left, right, right, right, right, right, right, right, right, right),
    stroke: (x: none, y: 0.4pt + rgb("#CBD5E1")),
    fill: (_, row) => if row == 0 { rgb("#F1F5F9") } else { none },
    inset: (x: 3.5pt, y: 3.6pt),
    [*Sequence*], [*Len*], [*GC*], [*Circ MFE*], [*MFE/nt*], [*Ens. FE*], [*Paired*], [*hp / ml*], [*Shuf (mean ± SD)*], [*Z*],
    [*`Clonal_eCLIP_Obelisk_1003nt`*], [1,003], [40.88%], [−322.40], [−0.3214], [−338.63], [68.99%], [12 / 3], [−250.67 ± 8.85], [*−8.11*],
    [*`Obelisk_Aindicus_1017nt`*], [1,017], [51.23%], [−385.50], [−0.3791], [−404.74], [70.80%], [6 / 2], [−332.55 ± 8.80], [*−6.02*],
    [`Obelisk_000889` (wild centroid)], [1,005], [40.90%], [−317.40], [−0.3158], [−333.80], [69.85%], [13 / 3], [−249.53 ± 8.15], [*−8.33*],
    [`Obelisk-alpha` (#emph[Cell] 2024 ctrl)], [1,167], [39.67%], [−377.60], [−0.3236], [−402.50], [73.52%], [2 / 0], [−290.21 ± 10.07], [*−8.68*],
    [`Obelisk-S.s` (SK36 host ctrl)], [1,137], [41.86%], [−381.40], [−0.3354], [−404.83], [72.30%], [4 / 1], [−288.59 ± 8.85], [*−10.48*],
  )
  #text(size: 7.2pt, fill: rgb("#64748B"))[Energies in kcal/mol. `hp / ml`: circular hairpin / multiloop counts including the closed exterior loop (`ext_branches` = 7 counts as 1 exterior multiloop in `1003nt`).]
]

== 2. Nitrocellulose CLIP specificity across calendar-year 2021 `hrna_2021`, multi-study CMH, and direct Logan scans

Because NCBI PebbleScout `hrna_2021` strictly indexes human RNA-seq runs released during #strong[calendar year 2021] (verified on 460/460 rows of `data/pebble_eclip1003_hrna_2021_top1000.tsv`), all `hrna_2021` denominators in `v1.1.0` are matched strictly to calendar year 2021 using tracked ENA manifests (`data/manifest_*.tsv`), eliminating out-of-window `2017`/`2025` runs included in `v1.0.1`. Pre-2021 and 2025 cohorts were instead evaluated directly against Logan assembly graphs (Table 2; Figure 2A–B):

- #strong[122 / 126 (96.8%) `hrna_2021` hits (#sym.gt.eq;20% cov) across 13 BioProjects] derive exclusively from nitrocellulose-transfer CLIP protocols (`PRJNA63443` ENCODE eCLIP, `PRJNA576078` capCLIP, `PRJEB41023` LUC7 seCLIP, `PRJNA756047` OAS1 iCLIP, `PRJNA661432` ALS eCLIP, `PRJNA691525` U2AF1/SRSF2 eCLIP, `PRJNA678713` AGO2 eCLIP, `PRJNA714642` G3BP1 eCLIP, `PRJEB44137` STAT3 seCLIP, `PRJNA762304` chimeric eCLIP, `PRJNA676025` ELAVL3 HITS-CLIP, `PRJNA614917` m6A meCLIP, and `PRJNA725901` HOTAIR meCLIP).
- #strong[ENCODE 2021 canonical eCLIP (`PRJNA63443`, `SRR148*`, Jun–Jul 2021):] Of 818 total ENCODE eCLIP runs in `PRJNA63443`, 223 were released in 2021 (`72` Control eCLIP + `151` IP eCLIP; excluding `481` Jan 2017 `SRR511*` IPs and `114` Feb 2025 `SRR319/320*` runs scanned in Logan below). Exactly #strong[41/72 (56.94%)] Control eCLIP SMInput runs are positive (`HepG2` 18/35, `K562` 21/35, adrenal gland 2/2) versus #strong[0/151 (0.00%)] canonical IP eCLIP runs (20 IPs carry trace 0.93%–3.74% hits confirming index presence; two-sided Fisher #emph[P] = 1.97 #sym.times 10#super[#sym.minus;25]). Collapsing to distinct BioSamples yields #strong[13/18 vs. 0/21] (#emph[P] = 1.05 #sym.times 10#super[#sym.minus;6]). Separation is completely insensitive to the coverage cutoff: IP stays `0/151` from `≥5%` (`49/72`, #emph[P] = 6.1 #sym.times 10#super[#sym.minus;32]) through `≥90%` (`36/72`, #emph[P] = 9.4 #sym.times 10#super[#sym.minus;22]).
- #strong[Multi-study stratified CMH eliminates single-study pseudo-replication:] Across all 8 calendar-year 2021 eCLIP/seCLIP/iCLIP studies with paired Input/SMI and IP libraries (`data/manifest_clip_2021_8studies.tsv`), Cochran–Mantel–Haenszel testing confirms strong Input enrichment (#sym.chi;#super[2] = 138.07, #emph[P] = 7.05 #sym.times 10#super[#sym.minus;32]). #strong[Excluding ENCODE completely (7 independent studies)] retains massive significance: `33/45` (`73.3%`) Input/SMI vs. `9/68` (`13.2%`) IP (CMH #sym.chi;#super[2] = 36.35, #strong[#emph[P] = 1.65 #sym.times 10#super[#sym.minus;9]]). In `PRJEB44137`, #strong[non-crosslinked (`−UV`) membrane controls are `2/2` (`100%`) positive] (`29.0%–31.8%` cov), matching UV-independent elution from nitrocellulose.
- #strong[Matched same-lab internal `RNA-Seq` controls (4 CLIP studies):] Four BioProjects (`PRJNA678713` 0/30, `PRJNA661432` 0/108, `PRJNA691525` 0/13, `PRJEB41023` 0/12) also include standard non-membrane `RNA-Seq` prepared in the same laboratories: #strong[21/29 (72.4%) Input/SMI vs. 0/163 (0.00%) same-lab `RNA-Seq`] (CMH #sym.chi;#super[2] = 83.85, #strong[#emph[P] = 5.35 #sym.times 10#super[#sym.minus;20]]\; pooled Fisher #emph[P] = 7.67 #sym.times 10#super[#sym.minus;22]).
- #strong[Calendar-year 2021 membrane-free RBP controls & study-level test:] Native non-CLIP `RIP-Seq` released in 2021 yields #strong[0/859 (0.00%)] across 99 studies (`data/manifest_ripseq_native_2021.tsv`; Fisher #emph[P] = 3.41 #sym.times 10#super[#sym.minus;52] vs. ENCODE 2021; #emph[P] = 6.79 #sym.times 10#super[#sym.minus;81] vs. 8-study Input `74/117`). Treating each BioProject as a single binary unit, 13 positive CLIP studies versus 0/99 native `RIP-Seq` studies yields #strong[study-level Fisher #emph[P] = 2.12 #sym.times 10#super[#sym.minus;7]] (assuming 50 total 2021 human CLIP studies) and #emph[P] = 1.61 #sym.times 10#super[#sym.minus;4] (conservative 100 CLIP studies). Calendar-year 2021 `STAMP` (`PRJNA700773` + `PRJNA700720`, 38 runs) and `fRIP-seq` (3 runs) are likewise #strong[0/41].
- #strong[Direct multi-year Logan scan of `fRIP-seq`, `HyperTRIBE`, and `STAMP`:] Because 317/320 `fRIP-seq` and 18/18 `HyperTRIBE` human runs precede 2021, we scanned all 376 runs directly with `obelisk-hunt` (`data/scan_membfree_frip_tribe_stamp.jsonl`; 299 `fRIP` + 1 `STAMP` not in Logan; 0 skipped for size up to 250 MB). Detection of `Clonal_eCLIP_Obelisk_1003nt` was #strong[0/76 (0.00%)] across 8 studies (`21` `fRIP-seq`, `18` `HyperTRIBE`, `37` `STAMP`; Fisher #emph[P] = 1.54 #sym.times 10#super[#sym.minus;6] vs. ENCODE Feb 2025 SMInput `15/60`).
- #strong[Non-canonical CLIP IPs & the 4 non-CLIP `RNA-Seq` outliers:] Several CLIP variants with post-membrane ligation or low-input biomass yield positive IP libraries—capCLIP (`PRJNA576078`, 28/32), LUC7 seCLIP (`PRJEB41023`, 5/6 IP + 6/6 Input), HITS-CLIP (`PRJNA676025`, 3), meCLIP (`PRJNA614917`, `PRJNA725901`, 2), chimeric eCLIP (`PRJNA762304`, 2 Input + 2 IP)—so #strong[both SMInput and IP libraries should be decontaminated]. Dissection of the 4 non-CLIP `RNA-Seq` outliers (`3.2%`, accession–BioProject pairs verified in `reproduce_all_stats.py`): `SRR12609421` and `SRR12609623` (`PRJNA662344`, TB blood HiSeq 4000) assemble diverged wild relatives (`95.68%–98.20%`, `~3.3×`); `SRR14231757` (`PRJNA721707`, HeLa NextSeq 550) yields 0 assembled contigs (trace k-mers only); and `SRR16100916` (`PRJNA767056`, hippocampal/lithium HiSeq 4000) yields a single 219-nt trace contig (`99.54%`, `3.2×`).

#v(0.2em)
#block(breakable: false)[
  #text(font: ("Liberation Sans", "DejaVu Sans"), size: 8.2pt, weight: "bold")[
    Table 2. Protocol specificity derived strictly from tracked manifests (`hrna_2021` calendar year 2021 & direct Logan scans).
  ]
  #v(0.15em)
  #set text(size: 7.45pt)
  #table(
    columns: (2.45fr, 1.0fr, 1.05fr, auto, auto, auto, auto, 1.45fr),
    align: (left, left, left, right, right, right, right, right),
    stroke: (x: none, y: 0.4pt + rgb("#CBD5E1")),
    fill: (_, row) => if row == 0 or row == 7 { rgb("#F1F5F9") } else { none },
    inset: (x: 3.6pt, y: 3.6pt),
    [*Human Assay Cohort*], [*Source*], [*Nitrocell.*], [*Runs*], [*Studies*], [*Hits*], [*Rate*], [*Exact Test #emph[P]*],
    [*ENCODE 2021 `Control eCLIP` (`SRR148*`)*], [`hrna_2021`], [Yes], [72], [1], [*41*], [*56.94%*], [Ref (BioSample: `1.05×10⁻⁶`)],
    [ENCODE 2021 `IP eCLIP` (`SRR148*`)], [`hrna_2021`], [Yes (on-bead)], [151], [1], [0], [0.00%], [1.97 × 10#super[−25] (Fisher)],
    [*7 non-ENCODE CLIP Inputs (2021)*], [`hrna_2021`], [Yes], [45], [7], [*33*], [*73.33%*], [CMH vs IP: 1.65 × 10#super[−9]],
    [7 non-ENCODE CLIP IPs (2021)], [`hrna_2021`], [Yes], [68], [7], [9], [13.24%], [8-study CMH: 7.05 × 10#super[−32]],
    [Same-lab internal `RNA-Seq` (4 CLIP)], [`hrna_2021`], [No], [163], [4], [0], [0.00%], [CMH vs `21/29`: 5.35 × 10#super[−20]],
    [Native `RIP-Seq` (2021, excl. CLIP)], [`hrna_2021`], [No], [859], [99], [0], [0.00%], [3.41 × 10#super[−52] (study ≤1.6×10#super[−4])],
    [`STAMP` (38) + `fRIP` (3) (2021)], [`hrna_2021`], [No], [41], [3], [0], [0.00%], [—],
    [*ENCODE Feb 2025 SMInput (`SRR320*`)*], [Logan direct], [Yes], [60], [1], [*15*], [*25.00%*], [vs IP `1/54`: 2.76 × 10#super[−4]],
    [ENCODE Feb 2025 IP (`SRR319/320*`)], [Logan direct], [Yes (on-bead)], [54], [1], [1], [1.85%], [`≥200` k-mer: `10/60` vs `0/54`],
    [`fRIP` (21) + `TRIBE` (18) + `STAMP` (37)], [Logan direct], [No], [76], [8], [0], [0.00%], [vs 2025: 1.54 × 10#super[−6]],
  )
]

#figure(
  image("figures/fig2_protocol_specificity_and_xray.svg", width: 100%),
  caption: [
    #strong[Protocol specificity across exact calendar-year 2021 & direct Logan cohorts and unbiased community X-ray.]
    (#strong[A]) Detection rate of `Clonal_eCLIP_Obelisk_1003nt` derived directly from tracked `data/manifest_*.tsv` (`hrna_2021`, `≥20%` cov) and direct Logan scans (`≥100` exact 21-mers).
    (#strong[B]) Complete breakdown of all 126 `hrna_2021` positive runs (`122/126 = 96.8%` nitrocellulose CLIP across 13 BioProjects vs. 4 dissected non-CLIP outliers).
    (#strong[C]) Unbiased RefSeq taxonomic classification (ranked by `RawScore`) of all 63 contigs #sym.gt.eq;500 nt assembled in the blind Nov 2026 mouse macrophage seCLIP `SMInput1` run (`SRR38626602`): 44/63 (69.8%) map to #emph[Acinetobacter], while `Clonal_eCLIP_Obelisk_1003nt` (`SRR38626602_168089`, 802 nt, 41.0% GC, 12.4#sym.times) leads the 5 RefSeq-absent contigs inside the #emph[A. johnsonii] GC band (41.4%).
  ],
) <fig2>

== 3. Clonal micro-haplotypes (2012–2026) and blind replications in Feb 2025 and Nov 2026

All 10 closed `self_loop` circles recovered across 2021 (`n = 9`) and February 2025 (`n = 1`) define a tightly clustered #strong[clonal micro-complex (`99.70%–100.00%` identity; 4 haplotypes)] clearly separated from every wild relative (`1.50%–4.47%` divergence; Figure 3A):

- #strong[`HapA` (`1,003 nt`, 0 diffs, 100.00%):] 5 closed circles across 3 independent labs and 2 continents—ENCODE/UCSD (`SRR14842688`, 394.1#sym.times), UT Southwestern (`SRR13067822`, 758.0×; `SRR13067823`, 500.3×; `SRR13067827`, 370.6#sym.times), and MRC-Glasgow (`SRR15520607`, 11.8#sym.times)—plus 4 exact linear contigs in Feb 2025 ENCODE (`SRR32025009` 1,002 nt, `SRR32023645` 806 nt, `SRR32030541` 629 nt, `SRR32015539` 501 nt).
- #strong[`HapB` (`1,003 nt`, `T405A` [syn. Thr135] + `TC894CT`, 99.80%):] 2 closed ENCODE HepG2 circles (`SRR14850137`, 82.1×; `SRR14844326`, 39.2#sym.times).
- #strong[`HapC` (`1,004 nt`, `T405A` + `5T@822` + `TC894CT`, 99.70%):] 2 closed ENCODE K562 circles (`SRR14850352`, 42.0×; `SRR14842838`, 68.1#sym.times) and 1 linear Feb 2025 ENCODE HepG2 contig (`SRR32006832`, 997 nt, 65.4#sym.times). Crucially, the #strong[exact same K562 BioSample (`SAMN06121657`)] yielded `HapA` (`ENCLB647BQI`) and `HapC` (`ENCLB989YTO`, `ENCLB859DBB`), proving haplotype identity tracks the library/membrane preparation rather than the human cell line.
- #strong[`HapD` (`1,004 nt`, `5T@822` only, 99.90%):] 1 closed Feb 2025 ENCODE K562 circle (`SRR32026190`, 27.9#sym.times), matching Glasgow's second replicate (`SRR15520606`, 968 nt, 18.7#sym.times).

Historical `sra_microbe` signals extend back to 2012 (#emph[Thermus thermophilus] `SRR390359`) and 2016 (#emph[Trypanosoma brucei] RET1 CLIP `SRR2125766`, 735.8×; #emph[Salmonella enterica] CLIP-Seq `SRR2845187`). Two independent blind prospective replications confirm ongoing persistence:

1. #strong[ENCODE February 2025 eCLIP batch (`PRJNA63443`, `114/114` runs `ok` in Logan; `data/scan_encode_2025.jsonl`):] #strong[15/60 (25.0%)] `Control eCLIP` runs vs. #strong[1/54 (1.9%)] `IP eCLIP` (`SRR32004077`, 126 exact 21-mers, 49.4#sym.times, 0 assembled contigs `≥450 nt`) reach `≥100` 21-mers (Fisher #emph[P] = 2.76 #sym.times 10#super[#sym.minus;4]\; at `≥200` 21-mers: #strong[10/60 vs. 0/54], #emph[P] = 1.46 #sym.times 10#super[#sym.minus;3]), yielding 7 assembled contigs (`501–1,004 nt`, peak contig coverage `1,115.4×` in `SRR32015539`) spanning `HapA`, `HapC`, `HapD`, and `HapB`-like (`SRR32014857`, 643 nt).
2. #strong[November 2026 mouse macrophage seCLIP (`PRJNA1466807`, NovaSeq X Plus; `data/scan_blind_nov2026.jsonl`):] 2/2 indexed `SMInput` replicates are positive: `SRR38626602` (`802 nt`, 12.4#sym.times, 239 contig 21-mers) shows #strong[2 SNPs (`T367A` [L123M], `A459T` [syn. I153]; 99.751%)], and `SRR38626601` (`563 nt`, #strong[7.2#sym.times] contig / 8.0#sym.times run max, 176 contig / 230 run 21-mers) shows #strong[3 SNPs (`T228A` [F76L], `T405A`, `A459T`; 99.467%)]—sharing `A459T` with `SRR38626602` and `T405A` with ENCODE `HapB`/`HapC`.

== 4. Microbial community X-ray and evaluation of #emph[Acinetobacter johnsonii] as a candidate host

Across 10 CLIP/eCLIP/seCLIP runs from 5 independent laboratories spanning 3 eukaryotic clades (human, mouse, and #emph[T. brucei]), chromosomal 10-kb bin mapping against full reference genomes of #emph[A. johnsonii] XBB1 (`CP010350.1`, 3.51 Mb), #emph[Ralstonia pickettii] 12J (`CP001068.1`, 3.94 Mb), and #emph[Flavobacterium johnsoniae] UW101 (`CP000685.1`, 6.10 Mb) showed that #emph[R. pickettii] and #emph[F. johnsoniae] remain flat at 0.8%–1.6% (conserved bacterial 16S/23S rRNA operons only; Spearman #sym.rho vs. Obelisk coverage = 0.150 and 0.512), whereas #emph[A. johnsonii] displays genome-wide transcription reaching 21.1%–27.1% of bins at coarse stride (`40×15`; up to 61.4% [215/350 bins] at fine stride `25×10`; Spearman #sym.rho = 0.720 coarse / 0.897 fine)—a 10#sym.times–35#sym.times chromosomal excess (Figure 3B).

Unbiased RefSeq classification (`PebbleScout refseq`, ranked by `RawScore`) of all 63 contigs #sym.gt.eq;500 nt assembled in `SRR38626602` (Figure 2C) assigned #strong[44/63 (69.8%)] to #emph[Acinetobacter] (predominantly #emph[A. johnsonii]), #strong[5/63 (7.9%)] to `NO_REFSEQ_HIT` (led by `Clonal_eCLIP_Obelisk_1003nt`; the other 4 also sit within 41.5%–44.1% GC), #strong[3/63 (4.8%)] to #emph[Mus musculus], and #strong[11/63 (17.5%)] to minor waterborne bacteria (#emph[Acidovorax temperans], #emph[Bacteriovorax stolpii], #emph[Aquirufa] sp., #emph[Anoxybacillus ayderensis]) or low-coverage conserved fragments. Exact stride-1 k-mer cross-lab checking of every non-#emph[Acinetobacter] non-rRNA contig from `SRR38626602` against ENCODE (`SRR14842688`) and UTSW (`SRR13067822`) returned `0.0%` presence. Combined with Van Nostrand et al.'s (2017) blank-membrane proof, #emph[A. johnsonii] is the sole persistent bacterial partner and a high-confidence, #strong[experimentally falsifiable] candidate Gram-negative host.

#figure(
  image("figures/fig3_clonality_and_gc_forensics.svg", width: 100%),
  caption: [
    #strong[Clonal micro-haplotype complex, #emph[A. johnsonii] chromosomal dominance, and GC-stratified purity forensics.]
    (#strong[A]) Nucleotide divergence (`difflib`) of nitrocellulose CLIP micro-haplotypes (`HapA–D`, 2021–2025) and Nov 2026 mouse seCLIP (`0.00%–0.53%`) versus #emph[Cell] 2024 wild `Obelisk_000889` relatives (`1.50%–4.18%`; denominators corrected to exact unit lengths `1,003–1,005 nt`).
    (#strong[B]) Chromosomal 10-kb bin coverage across 10 CLIP/eCLIP/seCLIP runs (5 labs, 3 eukaryotic clades) with Spearman #sym.rho vs. Obelisk coverage.
    (#strong[C]) Paired RNA-vs.-DNA verification of `Obelisk_Aindicus_1017nt` (`26/26` RNA vs. `0/20` DNA, Fisher #emph[P] = 1.78 #sym.times 10#super[#sym.minus;13]) and #emph[Acinetobacter] WGS DNA negative controls (`0/37`, `0/83`).
    (#strong[D]) High-GC (#sym.gt.eq;60%) contig X-ray across all 9 runs of #emph[A. indicus] `PRJNA1095642`, revealing 36 activated-sludge contigs (#emph[Planctomycetaceae] `WYBS01`) peaking alongside `Obelisk_Aindicus_1017nt` in `SRR28543321`.
  ],
) <fig3>

== 5. Petabase-scale #emph[Acinetobacter] isolate audit (1,429 runs) and GC-stratified purity forensics

Scanning 1,429 ENA/Logan runs (`1,311 ok` across #strong[414 unique RNA / 465 total BioProjects]) with `obelisk-hunt` covered 654 non-#emph[baumannii] #emph[Acinetobacter] RNA-Seq runs (`85` BioProjects; `597 ok`), 56 non-#emph[Acinetobacter] Moraxellaceae RNA-Seq runs (`11` BioProjects; `44 ok`), 581 #emph[A. baumannii] RNA-Seq runs (`322` BioProjects; `550 ok`), plus 38 #emph[A. indicus] (`37 ok`) and 100 #emph[A. johnsonii] (`83 ok`) WGS DNA negative controls (0 DNA hits). Of 46 raw candidates, 43 mapped to bacterial genomic/plasmid RefSeq sequences (tested via 13 deduplicated non-#emph[baumannii]/Moraxellaceae cluster representatives plus all 21 #emph[A. baumannii] candidates), leaving 3 true RefSeq-absent Obelisks:

1. #strong[Novel RNA-only circular Obelisk (`Obelisk_Aindicus_1017nt`) in `PRJNA1095642` (#emph[A. indicus], Guangzhou):] Closed `1,017-nt` circle (`SRR28543321`, 20.9×; replicated in `SRR28543327`), 51.23% GC, encoding a 227-aa `ATG`-initiated Oblin-1 (`GGAG` SD at `−12..−9`, intact `GKGY` and `YDGSPSWQEVAM` Domain A), #strong[0 shared 20-mers] across all 21,437 sequences in Zheludev et al. (#emph[Cell] 2024; max `difflib` AA identity 33.77% vs. `Obelisk_001370`, 30.96% vs. `Obelisk_001025`), stabilized circular fold (`Z = −6.02`, Table 1B), and independent circular reconstruction in a 2014 reactor metatranscriptome (`SRR1171183`, 242.8×; `964/1,017 = 94.79%` nt, `211/227 = 92.95%` AA, #strong[Nei–Gojobori `dN/dS = 0.237`]). Across paired cohorts `PRJNA624319` (`17` RNA + `17` DNA) and `PRJNA601861` (`9` RNA + `3` DNA; `data/manifest_aindicus_paired_sludge.tsv`), it occurs in #strong[26/26 (100%) RNA metatranscriptomes vs. 0/20 (0%) DNA metagenomes] (Fisher #emph[P] = 1.78 #sym.times 10#super[#sym.minus;13]\; Figure 3C).
2. #strong[GC-stratified purity X-ray refutes axenic host attribution in `PRJNA1095642`:] While bulk top-25 contig and 16S rRNA checks appeared 100% #emph[Acinetobacter] (\~39% GC), sampling contigs with GC #sym.gt.eq;60% (#sym.gt.eq;350 nt) exposed #strong[36 high-GC contigs] in `SRR28543321` (vs. 0–8 in the other 8 runs; Figure 3D), including activated-sludge #emph[Planctomycetaceae] (`WYBS01`) matching `PRJNA601861`. Thus, #emph[A. indicus] cannot be claimed as host from archive data alone.
3. #strong[Falsification of both #emph[A. baumannii] hits (`PRJNA400082`, `PRJNA768278`) and organoid NovaSeq control (`PRJNA788896`):] High-GC screening falsified `PRJNA400082` (`Obelisk_000674`, `SRR5985510`: contained a 100.0%-coverage contig of murine cecal anaerobe #emph[Adlercreutzia caecimuris] alongside #emph[E. coli]/#emph[Salmonella] among 11 high-GC contigs) and `PRJNA768278` (`Obelisk-iota`, `SRR16173205`: oral #emph[Actinomyces]/#emph[Pauljensenia] spp. dominating 15 high-GC contigs). Similarly, an apparent IFN-biased `Obelisk-S.s` signal in human intestinal organoids (`PRJNA788896`) resolved upon Logan scanning to uniform `6.9–31.6×` trace carryover across #strong[33/33 (100%)] indexed poly-A libraries on one NovaSeq 6000 lane (`A01058:175:HTWCCDSX2:4`).

= Discussion and Immediate Practical Resources

Three actionable deliverables follow immediately:

1. #strong[Drop-in decontamination for CLIP/eCLIP/seCLIP pipelines:] Append `decontamination/Clonal_eCLIP_Obelisk_1003nt_decontam_filter.fa` (`1,153 nt`, +150-nt 3' circular wrap covering short reads up to 150 nt; use a 2#sym.times dimer for longer reads) alongside `CP010350.1` for #strong[both SMInput and IP libraries].
2. #strong[1-day blank-membrane wet-lab validation assay (`decontamination/rt_pcr_primers.tsv`):] Replicate Van Nostrand et al.'s (2017) blank-membrane Trizol extraction across nitrocellulose lots with DNase I, RNase R, and no-RT controls (#emph[T]#sub[m] under SantaLucia 1998, `50 mM Na⁺`, #strong[`50 nM`] oligo, `ct/4`):
   - #emph[Diagnostic qRT-PCR (`ObNC_q`, 165 bp, Domain A):] `ObNC_qF` (`5'-ACAAGGGCAACCTGAGAATTTCGAGC-3'`, 59.7 °C) and `ObNC_qR` (`5'-TGGCCAAACCGTTACATCGGGAG-3'`, 59.2 °C).
   - #emph[Pan-clonal circular-junction RT-PCR (`ObNC_circ`, 300 bp, `nt 862 → 1003|1 → 158`):] `ObNC_circF` (`5'-GAACTCCGGTTCTCACTGTACAACG-3'`, 57.6 °C) and `ObNC_circR` (`5'-TCTTGGGAATTGTCTTTGGTGACCTG-3'`, 57.3 °C). Updated in `v1.1.0` (from `v1.0.1` `nt 814–839`, 348 bp) to avoid the polymorphic `nt 822` `4T/5T` indel; matches 10/10 closed circles (`HapA–D`) and 4/6 wild `Obelisk_000889` relatives.
   - #emph[Near-full-circle Sanger confirmation (`ObNC_full`, 981 bp, `nt 534 → 1003|1 → 511`):] `ObNC_fullF` (`5'-AATGCAAAGCGGTAAGGCAAACTGG-3'`, 59.0 °C) and `ObNC_fullR` (`5'-AACCGTCGAAGCTCGAAATTCTCAGG-3'`, 59.4 °C).
3. #strong[GC-stratified purity standard for archive host discovery:] Routine high-GC contig screening and paired RNA/DNA controls should precede host claims in AT-rich bacterial transcriptomes.

== Limitations

This study is strictly computational and lacks wet-lab RT-PCR on blank membranes or cultured #emph[A. johnsonii] isolates; nitrocellulose manufacturer and lot identifiers are rarely recorded in SRA metadata. While chromosomal 10-kb bin percentages in Figure 3B summarize the archived 10-run sweep, raw protocol specificity, micro-haplotypes, folding, evolutionary selection, and paired sludge counts are all verified deterministically offline from tracked manifests. Cellular replication in #emph[A. johnsonii] remains a testable hypothesis pending wet-lab validation.

= Methods

- #strong[Petabase search, exact-window manifests, & statistics:] NCBI PebbleScout (`hrna_2021`, `meta`, `meta_vol2`, `sra_microbe`, `wgs`, `wgs_vol2`, `refseq`) and ENA Portal API metadata were frozen as tracked TSV manifests (`data/manifest_*.tsv`). Exact two-sided Fisher's tests, continuity-corrected Cochran–Mantel–Haenszel (CMH) tests, symmetric stop-excluded Nei–Gojobori (1986, Jukes–Cantor, all non-stop 1/2/6-path permutations) `dN/dS`, banded Needleman–Wunsch (`match=2, mism=−2, gap=−3`), and `difflib` identities are verified offline with assertions in `scripts/reproduce_all_stats.py` (Python 3 stdlib only).
- #strong[Assembly-graph circular RNA scanner (`obelisk-hunt`):] Rust (`edition = 2024`, MSRV `1.85`, `unsafe_code = "forbid"`, Clippy pedantic clean, 10 unit tests). Streams zstd-compressed Logan `.contigs.fa.zst` files with a 1 GiB decompression safety ceiling and 500k-node cap, per-contig `≥2` 21-mer vote gating for `best_known_ref` (archived scan JSONLs are additionally gated on `known_kmer_hits_total`), deterministic tie-breaking, pooled HTTP connections, streaming JSONL output, exact 30-nt overlap validation in `walk_dominant_cycle`, rotation-invariant O(n) circular ORF scoring (distinct from linear contig scanning), and extra-FASTA precedence on shared 21-mers.
- #strong[Thermodynamic folding:] `ViennaRNA 2.8.0` (`RNA.md(circ=1)`, `scripts/fold_viennarna.py`) benchmarked against 100 Altschul–Erickson Eulerian dinucleotide-preserving circular shuffles (`seed = 42`), with circular topology counting the closed exterior loop.
- #strong[RT-PCR primer design:] SantaLucia (1998) unified nearest-neighbor parameters (`50 mM Na⁺`, `50 nM` oligo, non-self-complementary `ct/4`), #sym.Delta;#emph[T]#sub[m] #sym.lt.eq; 0.8 °C, minimal 3' dimer complementarity (`≤3 nt`), unique circular binding, and zero exact 14/15-mer 3' off-targets against `CP010350.1`, `CP001068.1`, and `CP000685.1` (`scripts/verify_decontam_kit.py`).

= Data, Code Availability, Licenses, and Disclosures

Software (`src/`, `scripts/`) is licensed under #strong[MIT] (`LICENSE`); manuscript, figures, decontamination FASTAs/primers, and data (`manuscript/`, `decontamination/`, `data/`) are licensed under #strong[CC-BY-4.0] (`LICENSE-CC-BY-4.0`). Archived at #link("https://github.com/Transcendenceia/obelisk-hunt")[`github.com/Transcendenceia/obelisk-hunt`] and Zenodo (DOI: #link("https://doi.org/10.5281/zenodo.24951225")[`10.5281/zenodo.24951225`]). #strong[Competing interests:] None. #strong[AI-assisted tooling disclosure:] LLM-assisted engineering and audit tooling (Angie / OpenClaw) was used under human supervision; all numerical claims, alignments, manifests, folding outputs, and citations were independently verified offline. #strong[Note on `v1.1.0` revisions:] Matched `hrna_2021` denominators strictly to calendar year 2021, added 8-study CMH & same-lab `RNA-Seq` controls, added blind ENCODE Feb 2025 (`114/114`) & membrane-free Logan scans (`0/76`), documented micro-haplotypes `HapA–D`, corrected `Obelisk_000889` start codon (`GTG`), outlier BioProject labels (`PRJNA721707`/`PRJNA767056`), and #emph[T]#sub[m] oligo concentration (`50 nM`), shifted `ObNC_circF` off `nt 822`, and added `dN/dS`, covariation, and #emph[Cell] 2024 folding controls.

= References

#set par(hanging-indent: 1.5em, leading: 0.52em, spacing: 0.42em)
#set text(size: 8.4pt)

1. #strong[Zheludev, I. N., Edgar, R. C., Lopez-Galiano, M. J. et al.] Viroid-like colonists of human microbiomes. #emph[Cell] #strong[187];(23), 6521–6536.e18 (2024). doi:`10.1016/j.cell.2024.09.033` (`PMC11949080`)
2. #strong[Van Nostrand, E. L., Nguyen, T. B., Gelboin-Burkhart, C. et al.] Robust, Cost-Effective Profiling of RNA Binding Protein Targets with Single-end Enhanced Crosslinking and Immunoprecipitation (seCLIP). #emph[Methods Mol. Biol.] #strong[1648], 177–200 (2017). doi:`10.1007/978-1-4939-7204-3_14` (`PMC5991800`)
3. #strong[Sahadevan, S., Sekaran, T., Hentze, M. W. et al.] Signal or noise? RNA-binding proteins and the challenges of binding site assignments. #emph[Nucleic Acids Res.] #strong[54];(9), gkag452 (2026). doi:`10.1093/nar/gkag452` (`PMC13171450`)
4. #strong[Chikhi, R., Lemane, T., Loll-Krippleber, R. et al.] Logan: Planetary-Scale Genome Assembly Surveys Life's Diversity. #emph[bioRxiv] (2025). doi:`10.1101/2024.07.30.605881` (`PMC12424806`; `s3://logan-pub`)
5. #strong[Shiryev, S. A. & Agarwala, R.] Indexing and searching petabase-scale nucleotide resources. #emph[Nature Methods] #strong[21];(6), 994–1002 (2024). doi:`10.1038/s41592-024-02280-z`
6. #strong[Lorenz, R. et al.] ViennaRNA Package 2.0. #emph[Algorithms Mol. Biol.] #strong[6], 26 (2011). doi:`10.1186/1748-7188-6-26` (ViennaRNA v2.8.0 used herein.)

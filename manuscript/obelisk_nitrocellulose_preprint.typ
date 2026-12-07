#set document(
  title: "A clonal circular viroid-like RNA (Obelisk) co-contaminates commercial nitrocellulose membranes alongside Acinetobacter johnsonii and evades standard CLIP/eCLIP decontamination filters",
  author: "Jhon Marlon Basayo Del Castillo",
)

#set page(
  paper: "a4",
  margin: (top: 2.1cm, bottom: 2.1cm, left: 2.0cm, right: 2.0cm),
  header: context {
    if counter(page).get().first() > 1 [
      #set text(size: 7.5pt, fill: rgb("#64748B"))
      #grid(
        columns: (1fr, auto),
        align: (left, right),
        [Clonal Obelisk co-contamination of commercial nitrocellulose membranes],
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

#set text(font: ("Liberation Serif", "DejaVu Serif", "Linux Libertine"), size: 9.8pt, fill: rgb("#1E293B"))
#set par(justify: true, leading: 0.62em, spacing: 0.9em)
#set heading(numbering: none)

#show heading.where(level: 1): it => {
  v(0.7em)
  set text(font: ("Liberation Sans", "DejaVu Sans"), size: 11.5pt, weight: "bold", fill: rgb("#0F172A"))
  block(it.body)
  v(0.15em)
  line(length: 100%, stroke: 0.5pt + rgb("#CBD5E1"))
  v(0.25em)
}

#show heading.where(level: 2): it => {
  v(0.5em)
  set text(font: ("Liberation Sans", "DejaVu Sans"), size: 10pt, weight: "bold", fill: rgb("#1B365D"))
  block(it.body)
  v(0.15em)
}

#show raw.where(block: false): box.with(
  fill: rgb("#F1F5F9"),
  inset: (x: 2.5pt, y: 0pt),
  outset: (y: 1.8pt),
  radius: 2pt,
)
#show raw: set text(font: ("DejaVu Sans Mono", "Liberation Mono"), size: 8.4pt, fill: rgb("#0F172A"))

// ---- Header block ----
#block(
  fill: rgb("#F8FAFC"),
  stroke: (left: 3pt + rgb("#1B365D")),
  inset: (left: 10pt, right: 10pt, top: 6pt, bottom: 6pt),
  width: 100%,
)[
  #text(font: ("Liberation Sans", "DejaVu Sans"), size: 8pt, weight: "bold", fill: rgb("#0E7C7B"))[
    BRIEF COMMUNICATION / TECHNICAL NOTE  •  BIOINFORMATICS & RNA BIOLOGY  •  PREPRINT
  ]
]

#v(0.4em)

#text(font: ("Liberation Sans", "DejaVu Sans"), size: 15.5pt, weight: "bold", fill: rgb("#0F172A"))[
  A clonal circular viroid-like RNA (Obelisk) co-contaminates commercial nitrocellulose membranes alongside #emph[Acinetobacter johnsonii] and evades standard CLIP/eCLIP decontamination filters
]

#v(0.4em)

#block[
  #set par(justify: false, leading: 0.45em)
  #text(size: 10pt, weight: "bold")[Jhon Marlon Basayo Del Castillo#super[1,\*]] \
  #text(size: 8.6pt, fill: rgb("#475569"))[
    #super[1] Independent Researcher, Trascendent, Vila-real, Spain #h(0.8em) | #h(0.8em) Date: 2026-12-07 #h(0.8em) | #h(0.8em) DOI: #link("https://doi.org/10.5281/zenodo.24951225")[`10.5281/zenodo.24951225`] \
    #super[\*] Correspondence: `marlon@trascendent.es` #h(0.8em) | #h(0.8em) Repository: #link("https://github.com/Transcendenceia/obelisk-hunt")[`github.com/Transcendenceia/obelisk-hunt`]
  ]
]

#v(0.6em)

// ---- Abstract box ----
#block(
  fill: rgb("#F8FAFC"),
  stroke: 0.6pt + rgb("#CBD5E1"),
  radius: 3pt,
  inset: 11pt,
  width: 100%,
)[
  #text(font: ("Liberation Sans", "DejaVu Sans"), size: 9.5pt, weight: "bold", fill: rgb("#1B365D"))[Abstract]
  #v(0.25em)
  Commercial nitrocellulose membranes used in crosslinking and immunoprecipitation (CLIP/eCLIP/seCLIP) workflows are a documented source of cell-free bacterial RNA derived from #emph[Acinetobacter johnsonii] XBB1 (`CP010350.1`), which enters post-membrane-ligated Size-Matched Input (SMInput) libraries and is routinely mitigated by aligning reads against `CP010350.1` (Van Nostrand et al., #emph[Methods Mol. Biol.] 2017; Sahadevan et al., #emph[Nucleic Acids Res.] 2026). By mining petabase-scale sequencing archives (NCBI PebbleScout, Logan `s3://logan-pub`, and ENA) with a streaming assembly-graph circular-RNA scanner (`obelisk-hunt`), we discovered that this nitrocellulose-associated #emph[A. johnsonii] RNA fraction carries an unannotated, circular 1,003-nt viroid-like RNA (Obelisk), designated #strong[`Clonal_eCLIP_Obelisk_1003nt`]. This replicon forms an exact closed de Bruijn circle (40.88% GC), folds into a thermodynamically stabilized circular rod-like structure (ViennaRNA 2.8.0 circular MFE #sym.minus;322.40 kcal/mol, 69.0% paired, dinucleotide-shuffle #emph[Z] = #sym.minus;8.11), and encodes a canonical 216-aa Oblin-1 protein (94.44% amino-acid identity to environmental `Obelisk_000889`) initiated at a bacterial `GTG` start codon preceded by a canonical Shine-Dalgarno motif (`GAGGAA` at #sym.minus;13..#sym.minus;8). Across the 2021 human RNA-seq archive (`hrna_2021`), 122/126 (96.8%) hits #sym.gt.eq;20% coverage arise from nitrocellulose-based CLIP studies, including 41/132 (31.06%) ENCODE `Control eCLIP` SMInput runs versus 0/686 canonical on-bead-ligated ENCODE `IP eCLIP` runs (#emph[P] = 8.66 #sym.times 10#super[#sym.minus;36]) and 0/4,059 membrane-free human RBP-mapping runs (`fRIP`, `HyperTRIBE/STAMP`, native `RIP-Seq`; #emph[P] = 3.07 #sym.times 10#super[#sym.minus;65]). Unlike wild `Obelisk_000889` environmental relatives (diverging by 1.50%–4.18%), `Clonal_eCLIP_Obelisk_1003nt` is 100.00% identical (0 SNPs) across independent laboratories in North America and Europe and persists clonally (99.75%, 2 SNPs over 802 nt) in a blind November 2026 mouse macrophage seCLIP study (`PRJNA1466807`). Because it is absent from `CP010350.1`, NCBI RefSeq, and 100 #emph[A. johnsonii] WGS DNA runs, it bypasses existing eCLIP decontamination indices. We provide a drop-in junction-padded decontamination FASTA (1,153 nt), validated diagnostic and divergent circular-junction RT-PCR primers for 1-day blank-membrane testing, and a GC-stratified purity audit—illustrated on 1,429 #emph[Acinetobacter]/Moraxellaceae runs and a second novel RNA-only Obelisk (`Obelisk_Aindicus_1017nt`, paired RNA vs. DNA #emph[P] = 1.78 #sym.times 10#super[#sym.minus;13])—that prevents false cellular host attribution in public bacterial transcriptomes.
]

= Introduction

Obelisks are a recently discovered class of \~1 kb circular, rod-like, viroid-like RNAs encoding a conserved protein superfamily (Oblin-1) that is widespread across human oral and gut metatranscriptomes as well as global wastewater and freshwater environments (Zheludev et al., #emph[Cell] 2024, `PMC11949080`). To date, only one cellular bacterial host lineage—the Gram-positive commensal #emph[Streptococcus sanguinis] (strain SK36)—has been experimentally verified, leaving the cellular host range of the vast majority of the >21,000 cataloged Obelisk lineages unknown.

In parallel, functional genomics relies heavily on UV-crosslinking and immunoprecipitation protocols—including eCLIP, seCLIP, iCLIP, capCLIP, HITS-CLIP, and meCLIP—that transfer protein–RNA complexes from SDS-PAGE gels onto commercial nitrocellulose membranes prior to RNA excision and library construction. Nearly a decade ago, Van Nostrand et al. (#emph[Methods Mol. Biol.] 2017, `PMC5991800`) experimentally demonstrated by direct Trizol extraction of fresh, cell-free nitrocellulose membranes (with RNase, DNase, and no-RT controls) that standard commercial membranes harbor bona fide bacterial RNA matching #emph[Acinetobacter johnsonii] XBB1 (`CP010350.1`). They further established the biochemical mechanism explaining why this contaminant selectively enriches in Size-Matched Input (SMInput) libraries rather than canonical eCLIP immunoprecipitations (IP): canonical eCLIP IP performs 3' RNA adapter ligation #emph[on-bead prior to] SDS-PAGE and nitrocellulose transfer, whereas SMInput performs 3' RNA adapter ligation #emph[after] eluting RNA from the nitrocellulose membrane. An independent review and pilot analysis by Sahadevan, Sekaran, Hentze et al. (#emph[Nucleic Acids Res.] 2026, `PMC13171450`) recently confirmed that #emph[A. johnsonii] XBB1 remains the predominant nitrocellulose-derived contaminant in modern CLIP datasets.

Standard eCLIP decontamination pipelines consequently include #emph[A. johnsonii] XBB1 (`CP010350.1`) in pre-alignment filtering indices. However, `CP010350.1` represents the chromosomal and plasmid DNA sequence of #emph[A. johnsonii]. Because Obelisks are extrachromosomal, RNA-only circular replicons absent from bacterial genomes and NCBI RefSeq, any Obelisk carried by nitrocellulose-embedded bacteria would systematically evade `CP010350.1`-based decontamination filters and persist undetected in public functional genomics archives. Here, using petabase-scale search (NCBI PebbleScout) and streaming assembly-graph analysis over Logan (`s3://logan-pub`, `PMC12424806`), we uncover, characterize, and provide ready-to-use computational and wet-lab reagents for precisely such an unannotated Obelisk contaminant, while critically evaluating #emph[A. johnsonii] as a candidate Gram-negative host and demonstrating a GC-stratified purity safeguard for archive-based host discovery.

= Results

== 1. Discovery and molecular characterization of `Clonal_eCLIP_Obelisk_1003nt`

Screening the 2021 human RNA-seq index (`hrna_2021`) in NCBI PebbleScout with stringent Obelisk centroids from Zheludev et al. (#emph[Cell] 2024) revealed a striking cluster of high-coverage hits matching environmental cluster `Obelisk_000889` in ENCODE and independent CLIP/eCLIP datasets. Streaming assembly-graph reconstruction of Logan `.contigs.fa.zst` files with our Rust scanner `obelisk-hunt` independently recovered an exact closed circular de Bruijn self-loop (1,033 nt raw contig with exact 30-nt Minia/BCALM2 terminal overlap, trimming to a #strong[1,003-nt circle]) at high depth across multiple independent laboratories, including ENCODE/UCSD (`SRR14842688`, 394.1#sym.times), UT Southwestern (`SRR13067822`, 758.0#sym.times), and MRC-University of Glasgow (`SRR15520607`, 11.8#sym.times).

In canonical `+Oblin-1` orientation (`decontamination/Clonal_eCLIP_Obelisk_1003nt.fa`), `Clonal_eCLIP_Obelisk_1003nt` exhibits all molecular and thermodynamic hallmarks of a bona fide bacterial-associated Obelisk (Figure 1):

- #strong[Base composition and circularity:] 1,003 nt circular RNA with 40.88% GC—closely matching the 41.4% genomic GC content of #emph[A. johnsonii] XBB1 (`CP010350.1`).
- #strong[Canonical Oblin-1 ORF with bacterial translation signals:] A 216-aa open reading frame initiated at the bacterial alternative start codon `GTG` (nt 1..651 in canonical orientation; stop codon `TAA` at 649..651) sharing #strong[94.44% (204/216) ungapped amino-acid identity] with the 216-aa `ATG`-initiated Oblin-1 of `Obelisk_000889_000001_000001` (1,005 nt, Columbia River). Immediately upstream of the `GTG` start sits a purine-rich canonical bacterial Shine-Dalgarno ribosome-binding motif (`GAGGAA` at positions #sym.minus;13..#sym.minus;8, within `GTCAAGCGAGGAACAGTCAA` at #sym.minus;20..#sym.minus;1). Both signature Oblin-1 motifs—upstream `GVGY` (`RYIGVGYKDKGNLR`, nt 451–492) and conserved Domain A (`SSFDGSPSWQEVSM`, nt 496–537)—are completely intact. (An internal in-frame canonical `ATG` at codon 37 also yields a 180-aa reading frame preserving both motifs.)
- #strong[Thermodynamic circular folding (ViennaRNA 2.8.0):] Exact circular minimum free energy (MFE) folding (`RNAfold --circ`) versus 100 Altschul-Erickson dinucleotide-preserving circular shuffles confirms highly significant structural stabilization (Table 1; Figure 1A–B): `Clonal_eCLIP_Obelisk_1003nt` folds with MFE = #sym.minus;322.40 kcal/mol (#sym.minus;0.321 kcal/mol/nt), 68.99% paired bases, and #emph[Z] = #sym.minus;8.11.
- #strong[Novelty relative to RefSeq and Zheludev et al. (#emph[Cell] 2024):] `Clonal_eCLIP_Obelisk_1003nt` produces 0 hits in NCBI RefSeq and 0 hits across 100 #emph[A. johnsonii] WGS DNA runs (83/100 indexed in Logan, 0 candidates). Across all 21,437 sequences in the Zheludev et al. (#emph[Cell] 2024) stringent (7,202) and non-stringent (14,235) catalogs—and across 12 Obelisk publications indexed in PubMed Central—no entry connects Obelisks to nitrocellulose, eCLIP, or #emph[Acinetobacter], and every cataloged `Obelisk_000889` environmental relative diverges by 1.50%–4.18% (15–42 nucleotide differences: Japan `SRR6960802` 98.50%, Europe `ERR2809085`/`ERR2815270` 98.21%, Columbia River `SRR7687097` 95.82%).

#figure(
  image("figures/fig1_structure_and_architecture.svg", width: 100%),
  caption: [
    #strong[Molecular structure, thermodynamic stabilization, and decontamination/RT-PCR architecture of `Clonal_eCLIP_Obelisk_1003nt`.]
    (#strong[A]) Exact ViennaRNA 2.8.0 circular MFE 2D layout (`naview`) colored by `Oblin-1` ORF (nt 1–651, teal), conserved `GVGY` + Domain A motifs (nt 451–537, vermilion), non-coding circle (nt 652–1,003, navy), bacterial `GTG` start/circular junction (`1003→1`), and Shine-Dalgarno `GAGGAA` (nt 991–996).
    (#strong[B]) Native circular MFE compared against 100 Altschul-Erickson dinucleotide-preserving circular shuffles (±1 SD and ±2 SD bars) for `Clonal_eCLIP_Obelisk_1003nt` (#emph[Z] = #sym.minus;8.11), its #emph[Cell] 2024 wild relative `Obelisk_000889` (#emph[Z] = #sym.minus;8.33), and novel `Obelisk_Aindicus_1017nt` (#emph[Z] = #sym.minus;6.02).
    (#strong[C]) Linearized circular map incorporating the 150-nt circular-junction wrap (1,153-nt drop-in decontamination filter) and all three off-target-filtered RT-PCR assays (`ObNC_q`, `ObNC_circ`, `ObNC_full`).
  ],
) <fig1>

#v(0.3em)
#block(breakable: false)[
  #text(font: ("Liberation Sans", "DejaVu Sans"), size: 8.4pt, weight: "bold")[
    Table 1. Exact circular thermodynamic folding (ViennaRNA 2.8.0, `md.circ = 1`, 100 dinucleotide-preserving shuffles; `data/viennarna_folding.json`).
  ]
  #v(0.2em)
  #set text(size: 7.9pt)
  #table(
    columns: (2.3fr, auto, auto, auto, auto, auto, auto, 1.3fr, auto),
    align: (left, right, right, right, right, right, right, right, right),
    stroke: (x: none, y: 0.4pt + rgb("#CBD5E1")),
    fill: (_, row) => if row == 0 { rgb("#F1F5F9") } else { none },
    inset: (x: 4pt, y: 4.5pt),
    [*Sequence*], [*Len (nt)*], [*GC (%)*], [*Circ MFE*], [*MFE/nt*], [*Ens. FE*], [*Paired*], [*Shuf MFE (mean ± SD)*], [*Z*],
    [*`Clonal_eCLIP_Obelisk_1003nt`*], [1,003], [40.88], [−322.40], [−0.3214], [−338.63], [68.99%], [−250.67 ± 8.85], [*−8.11*],
    [*`Obelisk_Aindicus_1017nt`*], [1,017], [51.23], [−385.50], [−0.3791], [−404.74], [70.80%], [−332.55 ± 8.80], [*−6.02*],
    [`Obelisk_000889` (#emph[Cell] 2024)], [1,005], [40.90], [−317.40], [−0.3158], [−333.80], [69.85%], [−249.53 ± 8.15], [*−8.33*],
  )
  #text(size: 7.4pt, fill: rgb("#64748B"))[Energies in kcal/mol. `Obelisk_000889` denotes `Obelisk_000889_000001_000001` (Columbia River).]
]

== 2. Absolute specificity to nitrocellulose CLIP protocols and honest protocol-variant nuances

Auditing all 126 runs reaching #sym.gt.eq;20% query coverage for `Clonal_eCLIP_Obelisk_1003nt` across the entire `hrna_2021` human archive (16 BioProjects; `data/audit_eclip1003_hrna15.tsv`) revealed extreme protocol specificity (Table 2; Figure 2A–B):

- #strong[122 / 126 (96.8%) hits across 13 BioProjects] derive exclusively from nitrocellulose-transfer CLIP protocols (`PRJNA63443` ENCODE eCLIP, `PRJNA576078` capCLIP, `PRJEB41023` LUC7 iCLIP/eCLIP, `PRJNA756047` OAS1 eCLIP, `PRJNA661432` ALS eCLIP, `PRJNA691525` U2AF1/SRSF2 eCLIP, `PRJNA678713` AGO2 eCLIP, `PRJNA714642` G3BP1 eCLIP, `PRJEB44137` seCLIP, `PRJNA762304` chimeric eCLIP, `PRJNA676025` ELAVL3 HITS-CLIP, `PRJNA614917` m6A meCLIP, and `PRJNA725901` HOTAIR meCLIP).
- #strong[ENCODE canonical eCLIP (`PRJNA63443`, 818 eCLIP runs):] 41/132 (31.06%) `Control eCLIP` (SMInput) runs are positive (#sym.gt.eq;20%) versus 0/686 (0.00%) canonical `IP eCLIP` runs (two-sided Fisher's exact #emph[P] = 8.66 #sym.times 10#super[#sym.minus;36]). This matches the exact biochemical asymmetry established by Van Nostrand et al. (2017): on-bead 3' adapter ligation excludes nitrocellulose-resident RNA in canonical eCLIP IP, whereas post-membrane 3' ligation captures it in SMInput.
- #strong[Membrane-free human RBP controls (#sym.lt.eq;2021):] Across the complete ENA denominator of human RBP-mapping assays that omit nitrocellulose membrane transfer—320 `fRIP-seq` runs (6 studies), 40 `HyperTRIBE/STAMP` runs (7 studies), and 3,699 native bead-only `RIP-Seq` runs (345 studies)—detection of `Clonal_eCLIP_Obelisk_1003nt` is #strong[0 / 4,059 (0.000%)] (Fisher's exact #emph[P] = 3.07 #sym.times 10#super[#sym.minus;65] vs. ENCODE `Control eCLIP`; #emph[P] = 1.96 #sym.times 10#super[#sym.minus;26] against `fRIP` + `HyperTRIBE/STAMP` alone).
- #strong[Protocol-variant nuance (non-canonical CLIP IPs):] While canonical on-bead-ligated ENCODE eCLIP shows 0/686 IP hits—and standard eCLIP/seCLIP cohorts (`PRJNA756047` 6/6 SMI, `PRJNA691525` 6/6 Input, `PRJNA661432` 5/6 Input, `PRJNA714642` 4/5 Input, `PRJNA678713` 4/5 Input at 100%) are overwhelmingly Input-driven—several nitrocellulose CLIP variants #emph[do] yield Obelisk-positive IP libraries, notably capCLIP (`PRJNA576078`, 28 hits), HITS-CLIP (`PRJNA676025`, 3 hits), meCLIP (`PRJNA614917`, `PRJNA725901`, 2 hits), and chimeric eCLIP (`PRJNA762304`, 2 Input + 2 IP). This is mechanistically expected whenever a variant ligates the 3' RNA adapter after membrane elution or operates near the limit of low-input IP biomass. Accordingly, decontamination should be applied to #strong[both SMInput and IP libraries] in nitrocellulose CLIP variants.
- #strong[Dissection of the 4 non-CLIP `RNA-Seq` outliers (3.2%):] Assembly-level inspection explained each outlier cleanly: `SRR12609421` and `SRR12609623` (`PRJNA662344`, tuberculosis blood HiSeq 4000) assemble diverged wild environmental relatives (95.68%–98.20% identity, 4–7 SNPs over 154–222 nt, \~3.3#sym.times trace depth) rather than the clonal nitrocellulose strain; `SRR14231757` (`PRJNA767056`, HeLa NextSeq 550) yields 0 assembled contigs (trace k-mers only); and `SRR16100916` (`PRJNA721707`, hippocampal HiSeq 4000) yields a single 219-nt trace contig (99.54%, 1 SNP, 3.2#sym.times).

#v(0.3em)
#block(breakable: false)[
  #text(font: ("Liberation Sans", "DejaVu Sans"), size: 8.4pt, weight: "bold")[
    Table 2. Protocol specificity of `Clonal_eCLIP_Obelisk_1003nt` across human RBP-mapping assays (#sym.lt.eq;2021).
  ]
  #v(0.2em)
  #set text(size: 7.9pt)
  #table(
    columns: (2.6fr, 1.35fr, auto, auto, auto, auto, 1.55fr),
    align: (left, left, right, right, right, right, right),
    stroke: (x: none, y: 0.4pt + rgb("#CBD5E1")),
    fill: (_, row) => if row == 0 or row == 6 { rgb("#F1F5F9") } else { none },
    inset: (x: 4.5pt, y: 4.5pt),
    [*Human Assay Cohort (≤2021)*], [*Nitrocellulose*], [*Runs*], [*Studies*], [*Hits ≥20%*], [*Rate*], [*Two-sided Fisher P*],
    [*ENCODE `Control eCLIP` (SMInput)*], [Yes], [132], [1], [*41*], [*31.06%*], [Reference],
    [ENCODE canonical `IP eCLIP`], [Yes (on-bead 3' lig.)], [686], [1], [0], [0.00%], [8.66 × 10#super[−36]],
    [`fRIP-seq` (formaldehyde)], [No], [320], [6], [0], [0.00%], [—],
    [`HyperTRIBE` / `STAMP`], [No], [40], [7], [0], [0.00%], [1.96 × 10#super[−26] (fRIP+TRIBE)],
    [Native `RIP-Seq` (excl. CLIP)], [No], [3,699], [345], [0], [0.00%], [—],
    [*All membrane-free RBP combined*], [*No*], [*4,059*], [*358*], [*0*], [*0.000%*], [*3.07 × 10#super[−65]*],
  )
]

#figure(
  image("figures/fig2_protocol_specificity_and_xray.svg", width: 100%),
  caption: [
    #strong[Protocol specificity across human RBP assays and unbiased community X-ray of blind November 2026 seCLIP.]
    (#strong[A]) Detection rate of `Clonal_eCLIP_Obelisk_1003nt` (#sym.gt.eq;20% coverage) in ENCODE `Control eCLIP` SMInput (41/132) versus on-bead-ligated ENCODE `IP eCLIP` (0/686) and all membrane-free human RBP mapping cohorts (0/4,059).
    (#strong[B]) Complete breakdown of all 126 `hrna_2021` positive runs (122/126 = 96.8% verified nitrocellulose CLIP across 13 BioProjects vs. 4 dissected non-CLIP outliers).
    (#strong[C]) Unbiased RefSeq taxonomic classification of all 63 contigs #sym.gt.eq;500 nt assembled in the blind Nov 2026 mouse macrophage seCLIP `SMInput1` run (`SRR38626602`, NovaSeq X Plus): 44/63 (69.8%) map to #emph[Acinetobacter], while `Clonal_eCLIP_Obelisk_1003nt` (`SRR38626602_168089`, 802 nt, 41.0% GC, 12.4#sym.times) leads the 5 RefSeq-absent contigs and sits directly inside the #emph[A. johnsonii] GC band (41.4%).
  ],
) <fig2>

== 3. Intercontinental clonality (2012–2026) and blind prospective replication in November 2026

Whereas every wild relative in the `Obelisk_000889` cluster across global wastewater and freshwater metatranscriptomes diverges by 15–42 nt (1.50%–4.18%), independent reconstructions of `Clonal_eCLIP_Obelisk_1003nt` from geographically separated human CLIP laboratories show #strong[zero polymorphism (0 SNPs in 1,003 nt, 100.000% identity)] across UCSD/ENCODE (`SRR14842688`, HiSeq 4000), UT Southwestern (`SRR13067822`, HiSeq 2500), and MRC-University of Glasgow (`SRR15520607`, NextSeq 550; #emph[Science] 2021), with signal detectable back to 2012 (#emph[Thermus thermophilus] fractionated dRNA-seq `SRR390359`) and 2016 (#emph[Trypanosoma brucei] RET1 CLIP `SRR2125766`, 735.8#sym.times;; #emph[Salmonella enterica] CLIP-Seq `SRR2845187`; Figure 3A).

To test prospective persistence in modern sequencing workflows, we blindly queried a recently released November 2026 mouse macrophage seCLIP BioProject (`PRJNA1466807`, NovaSeq X Plus; `SRR38626602` `SMInput1`, `SRR38626601` `SMInput2`; paired `IP1`/`IP2` runs not yet indexed in Logan). 2/2 indexed `SMInput` replicates were positive for both `Clonal_eCLIP_Obelisk_1003nt` and #emph[A. johnsonii]: `SRR38626602` assembled an 802-nt Obelisk contig (12.4#sym.times, 146 exact k-mer hits) differing by only 2 substitutions (99.751% identity) from the 2021 human ENCODE/UTSW/Glasgow consensus, and `SRR38626601` assembled a 563-nt contig (8.0#sym.times, 123 hits). Near-clonal identity (99.75%–100.00%) spanning >5 years, two continents, four independent sequencing platforms, and two mammalian host species (human and mouse) strongly points to a shared industrial manufacturing lineage in commercial nitrocellulose membranes.

== 4. Microbial community X-ray and evaluation of #emph[Acinetobacter johnsonii] as a candidate host

Across 10 CLIP/eCLIP/seCLIP runs from 5 independent laboratories spanning 3 eukaryotic clades (human, mouse, and #emph[T. brucei]), chromosomal 10-kb bin mapping against full reference genomes of #emph[A. johnsonii] XBB1 (`CP010350.1`, 3.51 Mb), #emph[Ralstonia pickettii] 12J (`CP001068.1`, 3.94 Mb), and #emph[Flavobacterium johnsoniae] UW101 (`CP000685.1`, 6.10 Mb) showed that #emph[R. pickettii] and #emph[F. johnsoniae] remain flat at 0.8%–1.6% (conserved bacterial 16S/23S rRNA operons only; Spearman #sym.rho = 0.150 and 0.512), whereas #emph[A. johnsonii] displays genome-wide transcription reaching 21.1%–27.1% of bins at coarse stride (40#sym.times;15; up to 61.4% [215/350 bins] at fine stride 25#sym.times;10; Spearman #sym.rho = 0.720 coarse / 0.897 fine stride)—a 10#sym.times–35#sym.times chromosomal signal excess over competing reagent-kitome taxa (Figure 3B).

To rule out an unexamined non-#emph[Acinetobacter] co-contaminant in modern nitrocellulose membranes, we performed an unbiased RefSeq classification (`PebbleScout refseq`) of all 63 contigs #sym.gt.eq;500 nt assembled in the blind November 2026 mouse seCLIP `SMInput1` run (`SRR38626602`; Figure 2C): 44/63 (69.8%) classified to #emph[Acinetobacter] (predominantly #emph[A. johnsonii]), 5/63 (7.9%) returned `NO_REFSEQ_HIT` (led by `Clonal_eCLIP_Obelisk_1003nt`), 3/63 (4.8%) derived from #emph[Mus musculus], and 11/63 (17.5%) matched minor waterborne bacteria (#emph[Acidovorax temperans], #emph[Bacteriovorax stolpii], #emph[Aquirufa] sp., #emph[Anoxybacillus ayderensis]) or short conserved eukaryotic/phage fragments. Crucially, an exact stride-1 k-mer cross-lab check of every non-#emph[Acinetobacter] minor waterborne contig from `SRR38626602` against ENCODE (`SRR14842688`) and UT Southwestern (`SRR13067822`) returned 0.0% presence across all non-rRNA contigs, whereas `SRR38626602_168089` (`Clonal_eCLIP_Obelisk_1003nt`) matched at 147 (`SRR14842688_12152`, 394.1#sym.times) and 146 (`SRR13067822_33553`, 758.0#sym.times) exact hits. Combined with Van Nostrand et al.'s (2017) experimental proof that cell-free blank nitrocellulose membranes directly yield #emph[A. johnsonii] RNA, #emph[A. johnsonii] emerges as the sole persistent bacterial partner across laboratories and a high-confidence candidate Gram-negative cellular host—while remaining explicitly a testable hypothesis pending direct wet-lab verification.

#figure(
  image("figures/fig3_clonality_and_gc_forensics.svg", width: 100%),
  caption: [
    #strong[Intercontinental clonality, #emph[A. johnsonii] chromosomal dominance, and GC-stratified purity forensics.]
    (#strong[A]) Nucleotide divergence of nitrocellulose CLIP isolates (0.00%–0.25%) versus #emph[Cell] 2024 wild environmental `Obelisk_000889` relatives (1.50%–4.18%).
    (#strong[B]) Chromosomal 10-kb bin coverage across 10 CLIP/eCLIP/seCLIP runs (5 labs, 3 eukaryotic clades) comparing #emph[A. johnsonii] XBB1 (`CP010350.1`) against #emph[R. pickettii] 12J and #emph[F. johnsoniae] UW101.
    (#strong[C]) Paired RNA-vs.-DNA verification of novel `Obelisk_Aindicus_1017nt` across two sludge cohorts (`PRJNA624319` + `PRJNA601861`: 26/26 RNA metatranscriptomes vs. 0/20 DNA metagenomes, Fisher #emph[P] = 1.78 #sym.times 10#super[#sym.minus;13]) and #emph[Acinetobacter] WGS DNA negative controls (0/37 #emph[A. indicus], 0/83 #emph[A. johnsonii]).
    (#strong[D]) High-GC (#sym.gt.eq;60%) contig X-ray across all 9 runs of #emph[A. indicus] `PRJNA1095642`, revealing 36 activated-sludge contigs (#emph[Planctomycetaceae] `WYBS01`) peaking alongside `Obelisk_Aindicus_1017nt` in `SRR28543321` and refuting axenic host attribution.
  ],
) <fig3>

== 5. Petabase-scale #emph[Acinetobacter] isolate audit (1,429 runs) and GC-stratified purity forensics

To test whether cultured #emph[Acinetobacter] isolates publicly harbor Obelisks, we scanned 1,429 ENA/Logan runs (1,311 indexed `ok` in Logan across 418+ BioProjects) using `obelisk-hunt` augmented with both novel reference FASTAs: 654 non-#emph[baumannii] #emph[Acinetobacter] RNA-Seq runs (85 BioProjects; 597 ok), 56 non-#emph[Acinetobacter] Moraxellaceae RNA-Seq runs (11 BioProjects; 44 ok), 581 diverse #emph[A. baumannii] RNA-Seq runs (322 BioProjects; 550 ok), plus 38 #emph[A. indicus] (37 ok) and 100 #emph[A. johnsonii] (83 ok) WGS DNA negative controls (0 candidates in all DNA controls).

Of 46 raw circular/Oblin candidates across all 1,311 Logan runs, 43 mapped to bacterial genomic/plasmid sequences in RefSeq, leaving exactly 3 real RefSeq-absent Obelisk signals:

1. #strong[Novel RNA-only circular Obelisk (`Obelisk_Aindicus_1017nt`) in `PRJNA1095642` (#emph[A. indicus], Guangzhou):] Reconstructed as a closed 1,017-nt circle (`SRR28543321`, 20.9#sym.times, replicated in `SRR28543327`), 51.23% GC, encoding a 227-aa `ATG`-initiated Oblin-1 with intact `GKGY` and Domain A (`YDGSPSWQEVAM`) motifs, 0 shared 20-mers against all 21,437 sequences in Zheludev et al. (#emph[Cell] 2024; max 29.2% AA identity), strong circular thermodynamic stabilization (Table 1), and independent circular reconstruction in a 2014 sequencing batch reactor metatranscriptome (`SRR1171183`, 242.8#sym.times). Across two paired environmental metagenome/metatranscriptome cohorts (`PRJNA624319` global fecal sludge and `PRJNA601861` denitrifying activated sludge), `Obelisk_Aindicus_1017nt` appears in 26/26 (100%) RNA metatranscriptomes versus 0/20 (0%) paired DNA metagenomes (Fisher's exact #emph[P] = 1.78 #sym.times 10#super[#sym.minus;13];; Figure 3C), rigorously confirming its RNA-only nature.
2. #strong[GC-stratified purity X-ray refutes axenic host attribution in `PRJNA1095642`:] Although standard top-25 contig and universal 16S rRNA checks initially classified `SRR28543321` as 100% #emph[Acinetobacter], #emph[Acinetobacter] genomes are AT-rich (\~39% GC) whereas `Obelisk_Aindicus_1017nt` has 51.23% GC. Sampling contigs with GC #sym.gt.eq;60% (#sym.gt.eq;350 nt) acted as a forensic X-ray for low-abundance (1%–5%) high-GC community contaminants invisible to bulk 16S audits: `SRR28543321` harbored 36 contigs with GC #sym.gt.eq;60% (peaking sharply over the other 8 runs in `PRJNA1095642`, which had 0–8; Figure 3D), including activated-sludge #emph[Planctomycetaceae] (`WYBS01`) and #emph[Stutzerimonas]/reactor transcripts matching 100.0% to the exact `PRJNA601861` sludge runs positive for `Obelisk_Aindicus_1017nt`. Thus, #emph[A. indicus] cannot be claimed as the cellular host from archive data alone.
3. #strong[Falsification of both #emph[A. baumannii] hits (`PRJNA400082`, `PRJNA768278`) and an organoid NovaSeq control (`PRJNA788896`):] The same high-GC forensic filter immediately falsified both #emph[A. baumannii] hits: `PRJNA400082` (`Obelisk_000674`, strain `AB5075UW`, HiSeq 4000) contained 100.0% #emph[Adlercreutzia caecimuris] (a murine cecal anaerobe, indicating mouse-gut index hopping/cross-contamination), and `PRJNA768278` (`Obelisk-iota`/`epsilon`, strain `ATCC 17978`) contained 11/15 high-GC contigs from human oral #emph[Actinomyces] spp. Similarly, an apparent interferon-biased `Obelisk-S.s` signal in human intestinal organoids (`PRJNA788896`, 8/9 IFN-I vs. 0/9 IFN-III in PebbleScout) resolved upon direct Logan scanning to uniform 6.9–31.6#sym.times `SK36`-identical trace contamination across 33/33 (100%) poly-A libraries sequenced on a single NovaSeq 6000 lane (`A01058:175:HTWCCDSX2:4`) at OHSU, consistent with patterned-flowcell index hopping from high-titer `SK36` libraries.

= Discussion and Immediate Practical Resources

Our findings bridge two previously disconnected literatures: the wet-lab demonstration of #emph[A. johnsonii] XBB1 RNA embedded in commercial nitrocellulose membranes (Van Nostrand et al., 2017; Sahadevan et al., 2026) and the petabase-scale discovery of viroid-like Obelisks (Zheludev et al., 2024). Three actionable outcomes follow immediately:

1. #strong[Drop-in decontamination for CLIP/eCLIP/seCLIP pipelines:] Because `Clonal_eCLIP_Obelisk_1003nt` is absent from `CP010350.1` and RefSeq, laboratories performing eCLIP, seCLIP, capCLIP, HITS-CLIP, or meCLIP—as well as researchers mining public CLIP/ENCODE datasets for unmapped non-coding or viroid-like RNAs—should append `decontamination/Clonal_eCLIP_Obelisk_1003nt_decontam_filter.fa` (1,153 nt, incorporating a 150-nt 3' circular wrap-around extension so linear aligners such as STAR, Bowtie2, and BWA-MEM capture back-splice junction reads) alongside `CP010350.1`.
2. #strong[A 1-day wet-lab validation assay:] Any RNA biology laboratory can directly test both nitrocellulose presence and circularity in a single day by replicating Van Nostrand et al.'s (2017) blank-membrane Trizol extraction across commercial nitrocellulose lots (e.g., Protran/Amersham/Bio-Rad) with DNase I, RNase R (enriching circular over linear RNAs), and no-RT controls, followed by RT-PCR using our off-target-filtered primer sets (`decontamination/rt_pcr_primers.tsv`; Figure 1C):
   - #emph[Diagnostic qRT-PCR (`ObNC_q`, 165 bp, Domain A):] `ObNC_qF` (`5'-ACAAGGGCAACCTGAGAATTTCGAGC-3'`, #emph[T]#sub[m] = 59.7 °C) and `ObNC_qR` (`5'-TGGCCAAACCGTTACATCGGGAG-3'`, #emph[T]#sub[m] = 59.2 °C).
   - #emph[Divergent circular-junction RT-PCR (`ObNC_circ`, 348 bp, spanning nt `1003 → 1`):] `ObNC_circF` (`5'-TCCGTTTTGGCGATTTTGCATCTAAC-3'`, #emph[T]#sub[m] = 57.3 °C) and `ObNC_circR` (`5'-TCTTGGGAATTGTCTTTGGTGACCTG-3'`, #emph[T]#sub[m] = 57.3 °C).
   - #emph[Near-full-circle Sanger confirmation (`ObNC_full`, 981 bp):] `ObNC_fullF` (`5'-AATGCAAAGCGGTAAGGCAAACTGG-3'`, #emph[T]#sub[m] = 59.0 °C) and `ObNC_fullR` (`5'-AACCGTCGAAGCTCGAAATTCTCAGG-3'`, #emph[T]#sub[m] = 59.4 °C).
   Screening environmental and industrial #emph[A. johnsonii] isolates with these same primers provides a direct path to confirm or refute whether #emph[Acinetobacter] represents the second experimentally proven cellular host clade of Obelisks.
3. #strong[Methodological standard for archive-based host discovery:] Our GC-stratified purity X-ray demonstrates that universal 16S rRNA and top-contig summaries are insufficient to prove axenic purity when searching AT-rich bacteria for high-copy viroid-like RNAs. Routine high-GC contig screening and paired RNA/DNA checks should become standard controls before assigning cellular hosts from public SRA runs.

== Limitations

This investigation is strictly computational and relies on public sequencing archives; we have not performed wet-lab RT-PCR on blank nitrocellulose membranes or cultured #emph[A. johnsonii] strains. Commercial nitrocellulose brand and lot identifiers are rarely recorded in SRA metadata, precluding manufacturer-level attribution. Accordingly, while nitrocellulose-associated contamination by `Clonal_eCLIP_Obelisk_1003nt` is decisively established across >13 independent studies and 6+ years, cellular replication within #emph[A. johnsonii] is presented strictly as a high-confidence, experimentally falsifiable hypothesis.

= Methods

- #strong[Petabase search & metadata auditing:] Initial Obelisk homology sweeps used NCBI PebbleScout (`hrna_2021`, `meta`, `meta_vol2`, `sra_microbe`, `wgs`, `wgs_vol2`, `refseq`) and ENA Portal API run metadata. Two-sided Fisher's exact #emph[P]-values were computed via exact hypergeometric log-gamma arithmetic (`scripts/reproduce_all_stats.py`).
- #strong[Assembly-graph circular RNA scanning (`obelisk-hunt`):] Implemented in Rust (`edition = 2024`, `unsafe_code = "forbid"`, Clippy pedantic clean). The scanner streams zstd-compressed Logan `.contigs.fa.zst` assembly graphs (`s3://logan-pub/c/<RUN>/<RUN>.contigs.fa.zst`), indexes canonical 21-mers (stride 3 for the 7,202 stringent #emph[Cell] 2024 references; stride 1 with circular wrap-around for extra FASTA references) and Oblin amino-acid 8-mers, trims Logan's 30-nt Minia/BCALM2 self-loop overlaps, walks dominant-coverage cycles across SNP bubbles, and scores 6-frame circular ORFs (bacterial translation table 11) and banded rod-like self-complementarity.
- #strong[Thermodynamic RNA folding:] Circular minimum free energy, partition-function ensemble free energy, base-pair diversity, and paired-base fractions were computed with ViennaRNA 2.8.0 (`RNA.md(circ=1)`, `scripts/fold_viennarna.py`) and benchmarked against 100 Altschul-Erickson Eulerian dinucleotide-preserving circular shuffles per sequence (`seed = 42`).
- #strong[RT-PCR primer design:] Primers were selected on circular `+Oblin-1` `Clonal_eCLIP_Obelisk_1003nt` using SantaLucia (1998) nearest-neighbor thermodynamics (50 mM Na#super[+], 250 nM oligo), requiring matched #emph[T]#sub[m] (#sym.Delta;#emph[T]#sub[m] #sym.lt.eq;0.8 °C), 3' GC clamp without excessive 3' GC runs, minimal 3' dimer complementarity (#sym.lt.eq;3 nt), and zero exact 15-mer 3'-end off-targets against complete reference genomes of #emph[A. johnsonii] XBB1 (`CP010350.1`), #emph[R. pickettii] 12J (`CP001068.1`), and #emph[F. johnsoniae] UW101 (`CP000685.1`).

= Data, Code Availability, and Disclosures

All Rust source code (`src/`), canonical and junction-padded decontamination FASTA files (`decontamination/`), RT-PCR primer specifications (`decontamination/rt_pcr_primers.tsv`), raw scan outputs (`data/`), ViennaRNA folding outputs (`data/viennarna_folding.json`), figure-generation scripts (`scripts/generate_figures.py`), and offline deterministic verification scripts (`scripts/reproduce_all_stats.py`, `scripts/fold_viennarna.py`) are publicly archived at #link("https://github.com/Transcendenceia/obelisk-hunt")[`https://github.com/Transcendenceia/obelisk-hunt`] and permanently preserved on Zenodo (DOI: #link("https://doi.org/10.5281/zenodo.24951225")[`10.5281/zenodo.24951225`]). #strong[Competing interests:] The author declares no competing financial interests. #strong[AI-assisted tooling disclosure:] Large-language-model-assisted software engineering and data-audit tooling (Angie / OpenClaw) was used under human supervision to implement the Rust scanner, automate statistical reproducibility checks, and draft manuscript text; all numerical claims, alignments, thermodynamic calculations, and citations were independently verified against raw public archives and deterministic offline scripts.

= References

#set par(hanging-indent: 1.5em, leading: 0.55em, spacing: 0.45em)
#set text(size: 8.6pt)

1. #strong[Zheludev, I. N., Edgar, R. C., Lopez-Galiano, M. J. et al.] Viroid-like colonists of human microbiomes. #emph[Cell] #strong[187], 6521–6536.e18 (2024). doi:`10.1016/j.cell.2024.09.033` (`PMC11949080`)
2. #strong[Van Nostrand, E. L., Nguyen, T. B., Gelboin-Burkhart, C. et al.] Robust, Cost-Effective Profiling of RNA Binding Protein Targets with Single-end Enhanced Crosslinking and Immunoprecipitation (seCLIP). #emph[Methods Mol. Biol.] #strong[1648], 177–200 (2017). doi:`10.1007/978-1-4939-7204-3_14` (`PMC5991800`)
3. #strong[Sahadevan, S., Sekaran, T., Hentze, M. W. et al.] Signal or noise? RNA-binding proteins and the challenges of binding site assignments. #emph[Nucleic Acids Res.] #strong[54], gkag452 (2026). doi:`10.1093/nar/gkag452` (`PMC13171450`)
4. #strong[Chikhi, R., Lemane, T., Loll-Krippleber, R. et al.] Logan: Planetary-Scale Genome Assembly Surveys Life's Diversity. #emph[bioRxiv] (2025). doi:`10.1101/2024.07.30.605881` (`PMC12424806`; `s3://logan-pub`)
5. #strong[Shiryev, S. A. & Agarwala, R.] Indexing and searching petabase-scale nucleotide resources (NCBI PebbleScout). #emph[Nature Methods] (2024).
6. #strong[Lorenz, R. et al.] ViennaRNA Package 2.0. #emph[Algorithms Mol. Biol.] #strong[6], 26 (2011). (ViennaRNA v2.8.0 used herein.)

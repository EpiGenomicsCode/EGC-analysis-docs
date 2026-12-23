---
sidebar_label: "ChIP-exo"
sidebar_position: 0
---

import Link from '@docusaurus/Link';
import ThemedImage from '@theme/ThemedImage';
import useBaseUrl from '@docusaurus/useBaseUrl';

# ChIP-exo Tutorials

*Also "ChIP-nexus"*

<div className="tutorial-img-flow-container">
  <ThemedImage
    alt="ChIP-exo cartoon"
    height="300"
    sources={{
      light: useBaseUrl('/img/assays/ChIP-exo.svg'),
      dark: useBaseUrl('/img/assays/ChIP-exo_dark.svg'),
    }}
  />
</div>

## Background Reading

<div className="doc-btn-row">
  <Link href="https://enseqlopedia.com/wiki-entry/dna-sequencing-methods/dna-protein-interactions/chip-seqht-chipchip-exomint-chip/" className="button button--primary">ChIP-Seq / ChIP-exo Overview (Enseqlopedia)</Link>
  <Link href="https://pubmed.ncbi.nlm.nih.gov/23026909/" className="button button--secondary">ChIP-exo 1.0 (Rhee &amp; Pugh, 2012)</Link>
  <Link href="https://pubmed.ncbi.nlm.nih.gov/30030442/" className="button button--secondary">ChIP-exo 5.0 (Rossi et al., 2018)</Link>
</div>

## Recommended Tutorial Path (YEP Reb1, `sacCer3`)

Every ChIP-exo tutorial in this section builds on real **Yeast Epigenome Project (YEP)** **Reb1** alignments (**`12141_filtered.bam`** Replicate 1 and **`12467_filtered.bam`** Replicate 2, `sacCer3`):

1. **[Peak-Calling (`EGC-genetrack` + `CWPair` + `RepMatch`)](/docs/ChIP-exo/peak-calling-genetrack)** — Interactive 4-stage browser lab + native BAM peak calling, strand pairing &amp; replicate matching via [`EpiGenomicsCode/EGC-genetrack`](https://github.com/EpiGenomicsCode/EGC-genetrack) `v3.0.0`.
2. **[Peak-Calling (`ChExMix`)](/docs/ChIP-exo/peak-calling-chexmix)** — Probabilistic mixture-model event calling &amp; motif subtype separation for multi-border footprints.
3. **[Heatmaps &amp; Composite Plots](/docs/ChIP-exo/pileup)** — Interactive heatmap studio + `ScriptManager v0.15` &amp; `CEGRcode/GenoPlotter` Read 1 `5'` pileups.
4. **[Genome Tracks (`bigWig`)](/docs/ChIP-exo/genome-tracks)** — Stranded `1-bp` Read 1 `5'` BigWig generation via direct Python (`pysam` + `pyBigWig`), `deepTools bamCoverage`, or `ScriptManager` + UCSC Kent.

Or jump directly into the standalone **[Interactive Epigenomics Workbench](/workbench)** to inspect real YEP Reb1 loci (`chr12_divergent` &amp; `chr3_tandem`) live in your browser.

---

## Choosing Reference Points (`RefPTs`) &amp; Downstream Steps

Choosing your downstream workflow depends on the biological class of your ChIP-exo target:

- **Sequence-Specific Transcription Factors (ssTFs) — Recommend De Novo Motif Discovery:** Because ChIP-exo resolves **single-base-pair crosslinking barriers**, aligning reads to base-pair-exact motif centers is far sharper than aligning on peak midpoints alone. After calling peaks on **Replicate 1 (`12141`)**, run **[De Novo Motif Discovery (`MEME` &amp; `FIMO`)](/docs/GenomicFeatures/meme-motifs)** on narrow `±30 bp` peak windows, intersect genome-wide `FIMO` hits with peaks (`12141_Motif1_Bound.bed`), and verify nucleotide alignment with **[Four-Color Sequence Plots](/docs/GenomicFeatures/four-color)**.
- **Broad Chromatin Factors (Histones, Remodelers, Pol II):** Factors without a discrete primary DNA sequence motif typically **skip de novo motif discovery** and align directly on chromatin or gene landmarks instead.
- **Universal Next Step (All Targets) — Feature-Relative Peak Pileups:** Regardless of whether you immunoprecipitated an ssTF or a chromatin remodeler, run **[Peak-Pileups Relative to Genomic Features](/docs/GenomicFeatures/pileup)** to map where called binding sites sit relative to `TSSs`, promoters, `TESs`, and enhancer landmarks.

## Handling Replicates Without Circular Reasoning

If you call peaks or build your RefPT sorting order on **`12141` (Rep 1)**, avoid testing signal enrichment on **`12141`** alone—that creates circular selection bias. Hold out **`12467` (Rep 2)** when ranking or plotting comparative occupancy, or require 2-replicate agreement with `EGC-genetrack repmatch`. See the **[Normalization &amp; Replicate Handling](/docs/Workflows/normalization)** workflow for depth scaling (`RPM/CPM`, `NCIS`, `DESeq2`) and BAM merging via `[merge-bam]`.

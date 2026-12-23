---
sidebar_label: "Genomic Features"
sidebar_position: 0
---

import Link from '@docusaurus/Link';
import ThemedImage from '@theme/ThemedImage';
import useBaseUrl from '@docusaurus/useBaseUrl';

# Generalized Workflows &amp; Genomic Features

Once reads are aligned and peaks are called, **generalized epigenomics workflows** connect your binding coordinates across intervals, sequence motifs, normalization controls, and reproducible container environments.

- **Universal Across All Assays:** **[Peak-Pileups Relative to Genomic Features](/docs/GenomicFeatures/pileup)** is recommended across *every* assay (`ChIP-exo`, `ChIP-seq`, `ATAC-seq`, `MNase-seq`, `Benzonase-seq`, `Benzonase ChIP-exo`, `CoPRO`) to quantify how peaks, accessible chromatin, nucleosome dyads, or RNA Pol II pause sites distribute around `TSSs`, promoters, `TESs`, and enhancers.
- **Specific to Sequence-Binding Targets (`ssTFs` &amp; Footprints):** **[De Novo Motif Calling (`MEME` &amp; `FIMO`)](/docs/GenomicFeatures/meme-motifs)** and **[Four-Color Sequence Plots](/docs/GenomicFeatures/four-color)** apply specifically when profiling sequence-specific transcription factors (`ssTF` `ChIP-exo` / `ChIP-seq`) or enriched `ATAC-seq` footprint motifs; broad histone modifications, remodelers, and polymerases generally skip de novo motif discovery.

<div className="tutorial-img-flow-container">
  <ThemedImage
    alt="Genomic Features cartoon"
    height="300"
    sources={{
      light: useBaseUrl('/img/assays/GenomicFeatures.svg'),
      dark: useBaseUrl('/img/assays/GenomicFeatures_dark.svg'),
    }}
  />
</div>

## Modules in Generalized Workflows

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/GenomicFeatures/pileup">Peak-Pileups Relative to TSS &amp; Features</Link>
  <Link className="button button--secondary" to="/docs/GenomicFeatures/meme-motifs">De Novo Motif Calling (MEME &amp; FIMO)</Link>
  <Link className="button button--secondary" to="/docs/GenomicFeatures/four-color">Four-Color Sequence Plots</Link>
  <Link className="button button--secondary" to="/docs/Workflows/normalization">Normalization &amp; Replicates</Link>
  <Link className="button button--secondary" to="/docs/CrossAssay">Multi-Omic Analysis Integration</Link>
  <Link className="button button--outline button--primary" to="/docs/Workflows/containers">Containers &amp; HPC Reproducibility</Link>
</div>

| Workflow | Core Input | Key Tools / Containers | What You Answer |
| :--- | :--- | :--- | :--- |
| **[Peak-Pileups on Features](/docs/GenomicFeatures/pileup)** | Called `.gff`/`.bed` peaks + TSS/TES BED | `bedtools:2.31.1`, `scriptmanager_samtools:1.3`, `CEGRcode/GenoPlotter` | Where do bound TFs sit relative to `-142..-105 bp` upstream promoters? |
| **[MEME Motif Calling](/docs/GenomicFeatures/meme-motifs)** | Narrow `±30 bp` peak FASTAs | `meme:5.5.8` / `meme_mpi:5.5.8`, `bedtools:2.31.1` | What consensus sequence recruits the factor and which FIMO sites are bound vs. unbound? |
| **[Four-Color Sequence Plots](/docs/GenomicFeatures/four-color)** | Oriented `31-bp` FASTA windows | `scriptmanager_samtools:1.3` (`four-color`), `<PileupHeatmapStudio />` | Do my `CWPair` peak midpoints align pixel-for-pixel with the DNA base core? |
| **[Normalization &amp; Replicates](/docs/Workflows/normalization)** | Paired/multi-condition BAMs | `scriptmanager_samtools:1.3`, `deeptools:3.5.6`, `diff_omics_r:1.0` | Should I use Total-Tag RPM/CPM, NCIS background scaling, DESeq2, or RepMatch? |
| **[Multi-Omic Analysis Integration](/docs/CrossAssay)** | Multi-replicate tracks &amp; annotations | `<GenomeTrackBrowser />`, `EGC-genetrack`, `ChExMix` | How do replicates, callers, motifs, and divergent TSSs agree at `chr12` and `chr3`? |
| **[Containers &amp; Reproducibility](/docs/Workflows/containers)** | Apptainer `.sif` images (`oras://ghcr.io/...`) | All 12 `EGC-containers` + UB CCR Slurm / Nextflow / Snakemake | Which exact pinned container runs each step and what recipes are still on the roadmap? |

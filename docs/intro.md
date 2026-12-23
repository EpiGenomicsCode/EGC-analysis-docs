---
sidebar_label: "Getting Started"
sidebar_position: 1
---

import Link from '@docusaurus/Link';

# Getting Started with EGC Analysis Docs

Welcome to **EGC Analysis Docs**—practical, reproducible tutorials for high-resolution epigenomics and functional genomics assays using **[`EpiGenomicsCode/EGC-genetrack`](https://github.com/EpiGenomicsCode/EGC-genetrack)**, **[`ScriptManager`](https://pughlab.mbg.cornell.edu/scriptmanager-docs/)**, **[`CEGRcode/GenoPlotter`](https://github.com/CEGRcode/GenoPlotter)**, and **[`EGC-containers`](https://github.com/EpiGenomicsCode/EGC-containers)**.

<div className="doc-btn-row">
  <Link className="button button--primary" to="/workbench">Launch Interactive Workbench</Link>
  <Link className="button button--secondary" to="/docs/ChIP-exo/peak-calling-genetrack">Start with YEP Reb1 ChIP-exo</Link>
</div>

:::tip Bring Your Own Data vs. JupyterHub
Click **`↑ Upload Data`** in the header of any lab on the [Interactive Workbench](/workbench) to explore your own lightweight processed files (`.scidx`, `.gff`, `.bed`, `.bedGraph`, `.cdt`, `.out`, `.fa`, `.tsv`, up to `15 MB`) **100% locally in your browser**—files never leave your computer. For raw multi-GB `.bam`/`.fastq` files and programmable genome-wide Python/R workflows, run your analyses in **[`EpiGenomicsCode/EGC-jupyterhub`](https://github.com/EpiGenomicsCode/EGC-jupyterhub)** or via the **`EGC-containers`** CLI commands included in every tutorial.
:::

---

## Where Should I Start?

#### I already have aligned `.bam` files
Jump directly to your assay under **Assay-Specific Tutorials** in the left sidebar (for example, **[ChIP-exo](/docs/ChIP-exo)**, **[ChIP-seq](/docs/ChIP-seq)**, **[ATAC-seq](/docs/ATAC-seq)**, **[MNase-seq](/docs/MNase-seq)**, **[Benzonase-seq](/docs/Benzonase-seq)**, **[Benzonase ChIP-exo](/docs/Benzonase-ChIP-exo)**, or **[CoPRO](/docs/CoPRO)**), or test peak calling and heatmaps interactively in the **[Workbench](/workbench)** first.

#### I have raw FASTQ files, but no `.bam` files yet
Run FastQC/fastp trimming with [`qc_trim_toolkit:1.0`](/docs/Workflows/containers) and align with [`aligner_toolkit:1.1`](/docs/Workflows/containers) (`bowtie2`, `bwa`, `STAR`, `samtools`, `picard MarkDuplicates`), paying careful attention to PCR duplicate filtering and mapping-quality thresholds required by your assay.

#### I want cross-assay or feature-anchored workflows
Once you have called peaks (`.gff` / `.bed`) or bigWig tracks, explore **Generalized Workflows**:
- **[Peak-Pileups Relative to Features](/docs/GenomicFeatures/pileup)** (`TSS` / `TES` alignment)
- **[De Novo Motif Calling (`MEME` &amp; `FIMO`)](/docs/GenomicFeatures/meme-motifs)** and **[Four-Color Sequence Plots](/docs/GenomicFeatures/four-color)**
- **[Normalization &amp; Replicate Handling](/docs/Workflows/normalization)** (`RPM/CPM`, `NCIS`, `DESeq2`, `RepMatch`)
- **[Multi-Omic Analysis Integration](/docs/CrossAssay)** (live multi-replicate browser at `chr12` &amp; `chr3`)
- **[Containers &amp; HPC Reproducibility](/docs/Workflows/containers)** (pinned Apptainer images &amp; UB CCR Slurm setup)

#### I do not have my own sequencing data yet
All interactive tutorials in this site are preloaded with **real Yeast Epigenome Project (YEP) Reb1 ChIP-exo data (`12141` &amp; `12467`, `sacCer3`)**, and you can also pull public datasets from [yeastepigenome.org](https://www.yeastepigenome.org/) or the [ENCODE portal](https://www.encodeproject.org/).

---
sidebar_label: "CoPRO"
sidebar_position: 1
---

import Link from '@docusaurus/Link';
import ThemedImage from '@theme/ThemedImage';
import useBaseUrl from '@docusaurus/useBaseUrl';

# CoPRO Tutorials

*Also covers **PRO-cap** and **PRO-seq***

**Coordinated Precision Run-On and sequencing (CoPRO)** captures **both ends of the exact same nascent RNA molecule** inside engaged RNA Polymerase II complexes—mapping the **exact transcription start site (TSS, RNA `5'` end)** and the **exact RNA Pol II active site / pause position (RNA `3'` end)** simultaneously at single-nucleotide resolution.

<div className="tutorial-img-flow-container">
  <ThemedImage
    alt="CoPRO cartoon"
    height="300"
    sources={{
      light: useBaseUrl('/img/assays/CoPRO.svg'),
      dark: useBaseUrl('/img/assays/CoPRO_dark.svg'),
    }}
  />
</div>

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/CoPRO/pileup">Start: Nascent RNA Pileups &amp; Pausing Index</Link>
  <Link className="button button--secondary" to="/docs/CoPRO/genome-track">Signed Stranded BigWig Tracks</Link>
  <Link className="button button--secondary" to="/workbench">Open Interactive Workbench</Link>
</div>

---

## Biological Intuition: Paired-End Nascent RNA Geometry

Whereas RNA-seq measures mature, steady-state mRNAs diluted by splicing and decay, run-on assays (**CoPRO**, **PRO-cap**, **PRO-seq**) tell you **where RNA Pol II is actively transcribing right now**—revealing unstable **enhancer RNAs (eRNAs)**, **divergent upstream transcripts (PROMPTs)**, and **promoter-proximal pausing** (`+25` to `+60 bp` downstream of the TSS).

:::note Paired-End CoPRO vs. Single-End PRO-cap / PRO-seq
CoPRO is a paired-end synthesis of PRO-cap and PRO-seq in which **each mate of the same paired-end fragment reports one end of a single nascent RNA** (the `5'` TSS and the `3'` RNA Pol II active site; separate **capped** vs. **uncapped** libraries also distinguish true capped initiation from processed `5'` ends). Single-end **PRO-cap** or **PRO-seq** analyses follow the same pileup and track logic below, except only **Read 1** is sequenced—**always verify read orientation against known active genes**!
:::

### Always Verify Your Adapter / Strand Orientation!

| Protocol Variant | Which End Is Sequenced? | Strand Relationship to Nascent RNA | Common Trap |
| :--- | :--- | :--- | :--- |
| **CoPRO (PE, Tome et al. 2018)** | **RNA `3'` (Pol II active site)** & **RNA `5'` (TSS)** on opposite mates | **R1** reads the **RNA `3'` end** (**reverse strand** of transcription); **R2** reads the **RNA `5'` end** (**sense strand** of transcription) | Plotting R1 without flipping strand puts `+`-strand gene pausing on the `−` track! |
| **PRO-seq (SE, TruSeq small-RNA)** | **RNA `3'` end** (Pol II active site) | **R1** is the **reverse complement** of the nascent RNA (`−` strand relative to transcription) | Forgetting strand inversion reverses every gene & enhancer! |
| **PRO-cap (SE)** | **RNA `5'` capped end** (TSS) | **R1** aligns on the **same strand** as transcription (depends on kit—confirm!) | Assuming `5'`/`3'` conventions are identical across custom adapter kits |

:::warning Golden Rule Before Plotting Any Nascent RNA Dataset
Before generating genome-wide heatmaps or publishing tracks, **inspect a single highly expressed, well-annotated gene** (e.g., *GAPDH* or *ACTB* in human; *ACT1* in yeast) in IGV. True **RNA `5'` initiation** must sit at the annotated TSS on the **gene's own strand**, and **RNA `3'` Pol II pausing** must sit `~25–60 bp` downstream inside the gene body on the **gene's own strand**!
:::

---

## Read More (Enseqlopedia Primers)

<div className="doc-btn-row">
  <Link className="button button--primary" href="https://enseqlopedia.com/wiki-entry/rna-sequencing-methods/rna-transcription/pro-cap/">PRO-cap (Enseqlopedia)</Link>
  <Link className="button button--primary" href="https://enseqlopedia.com/wiki-entry/rna-sequencing-methods/rna-transcription/pro-seq/">PRO-seq (Enseqlopedia)</Link>
  <Link className="button button--primary" href="https://enseqlopedia.com/wiki-entry/rna-sequencing-methods/rna-transcription/gro-seq/">GRO-seq (Enseqlopedia)</Link>
  <Link className="button button--primary" href="https://enseqlopedia.com/wiki-entry/rna-sequencing-methods/rna-transcription/5-gro-seq/">5&apos;-GRO-seq (Enseqlopedia)</Link>
</div>

---

## Tutorial Roadmap

:::tip Universal Downstream Step: Peak-Pileups Relative to Genomic Features
In addition to gene-level Pausing Index tables, align called **TSS initiation sites, divergent eRNA starts, and Pol II pause sites** relative to **annotated TSS, Promoter, TES, or enhancer landmarks** using [**Peak-Pileups Relative to Genomic Features**](/docs/GenomicFeatures/pileup).
:::

| Page | What You Will Learn | Key Containers & Tools |
| :--- | :--- | :--- |
| [**Pileups, Pausing Index & 2D TSS×Pause Maps**](/docs/CoPRO/pileup) | Separate `5'` TSS and `3'` Pol II active-site pileups, quantify divergent transcription and Pausing Index (`PI`), build 2D paired-end maps, and plot in `GenoPlotter` | `scriptmanager_samtools:1.3`, `bedtools:2.31.1`, `deeptools:3.5.6`, `diff_omics_r:1.0`, `CEGRcode/GenoPlotter` |
| [**Signed Stranded BigWig Tracks**](/docs/CoPRO/genome-track) | Generate exact `1-bp` `+` (positive) / `−` (negative) stranded BigWigs for RNA `5'` TSS and RNA `3'` Pol II active site directly from BAM | `deeptools:3.5.6` (`pysam` + `pyBigWig` or `bamCoverage`), `scriptmanager_samtools:1.3`, `ucsc_kent_toolkit:1.0` |
| [**Peak-Pileups Relative to Genomic Features**](/docs/GenomicFeatures/pileup) | Universal downstream step: position called nascent initiation & Pol II pause peaks relative to TSS, Promoter, TES, or enhancer anchors | `bedtools:2.31.1`, `scriptmanager_samtools:1.3` |
| [**Normalization & Replicates**](/docs/Workflows/normalization) | Total-Tag RPM/CPM, `NCIS`, and `DESeq2` median-of-ratios normalization on gene-body nascent transcription | `diff_omics_r:1.0` |

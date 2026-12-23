---
sidebar_label: "ATAC-seq"
sidebar_position: 1
---

import Link from '@docusaurus/Link';
import ThemedImage from '@theme/ThemedImage';
import useBaseUrl from '@docusaurus/useBaseUrl';

# ATAC-seq Tutorials

**Assay for Transposase-Accessible Chromatin using sequencing (ATAC-seq)** maps genome-wide **chromatin accessibility**—identifying active promoters, enhancers, insulators, and transcription factor binding regions—using a hyperactive **Tn5 transposase** loaded with sequencing adapters. Instead of using antibodies or sonication, Tn5 simultaneously cuts and tags ("tagments") exposed DNA in intact nuclei, making ATAC-seq fast and effective from as few as `500–50,000` cells.

<div className="tutorial-img-flow-container">
  <ThemedImage
    alt="ATAC-seq cartoon"
    height="300"
    sources={{
      light: useBaseUrl('/img/assays/ATAC-seq.svg'),
      dark: useBaseUrl('/img/assays/ATAC-seq_dark.svg'),
    }}
  />
</div>

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/ATAC-seq/pileup">Start: Fragment QC &amp; Pileups</Link>
  <Link className="button button--secondary" to="/docs/ATAC-seq/genome-track">Tn5-Shifted BigWig Tracks</Link>
  <Link className="button button--secondary" to="/workbench">Open Interactive Workbench</Link>
</div>

---

## Biological Intuition: Why Tn5 Geometry Matters

1. **The `+4 / −5 bp` Staggered Insertion Shift**: Tn5 operates as a **dimer** that inserts sequencing adapters into opposite DNA strands separated by **`9 bp`**. As a result, when mapping raw paired-end read `5'` ends to the reference genome, **reads on the `+` strand are shifted `+4 bp`** and **reads on the `−` strand are shifted `−5 bp`** to center each signal directly on the true transposase cleavage event. (This shift is essential for high-resolution TF footprinting; for broad accessibility tracks at `20–50 bp` bins, it has minimal effect.)
2. **Diagnostic Nucleosomal Insert-Size Ladder**: Because Tn5 preferentially cleaves **linker DNA** between nucleosomes rather than tightly wrapped core DNA, a healthy ATAC-seq library displays a unmistakable periodic fragment-length distribution:
   - **Sub-nucleosomal / Nucleosome-Free Region (NFR, `< 100 bp` / `~40–120 bp`)**: Exposed promoters, enhancers, and TF-flanking open DNA.
   - **Mono-nucleosomal (`~180–247 bp`)**: Cuts spanning one wrapped nucleosome (`~147 bp`) plus linker DNA.
   - **Di-nucleosomal (`~315–473 bp`)** and **Tri-nucleosomal (`~558–615 bp`)**: Cuts spanning two or three adjacent nucleosomes.
3. **Mitochondrial DNA (`chrM`) & Sequence Bias**: Mitochondrial genomes lack histones and can soak up `10–50%` of raw reads if not filtered before calculating CPM normalization or calling peaks. Tn5 also exhibits modest intrinsic sequence preference around its cut site, so narrow TF footprints should always be interpreted alongside DNA motif position weight matrices (PWMs) or ChIP-exo confirmation.

---

## ATAC-seq Quality Control Benchmarks

Before interpreting differential accessibility across conditions, verify all four checkpoints:

| QC Metric | Healthy Target | What Failure Means |
| :--- | :--- | :--- |
| **Mitochondrial read fraction (`chrM`)** | Usually `< 20%` (varies by cell type) | High `chrM` wastes sequencing depth; always remove `chrM` before CPM scaling |
| **Insert-size periodicity** | Sharp NFR peak (`< 100 bp`) + clear mono (`~200 bp`) & di (`~400 bp`) bumps | Flat distribution = over-tagmentation or degraded nuclei; huge high-MW tail = under-tagmentation |
| **TSS Enrichment Score** | Strong sharp peak at `TSS` (`> 5–10×` over `±2 kb` flanks in mammals) | Weak enrichment signals failed tagmentation or poor nuclei lysis |
| **FRiP (Fraction of Reads in Peaks)** | Typically `> 0.20` (`20%`, ENCODE optimal `> 0.30`) | Low FRiP indicates high background noise across closed chromatin |

---

## Tutorial Roadmap

:::tip Universal Downstream Step: Peak-Pileups Relative to Genomic Features
Regardless of cell type or perturbation, always align your called ATAC-seq accessibility summits and NFR peaks against **TSS, Promoter, TES, or enhancer landmarks** using [**Peak-Pileups Relative to Genomic Features**](/docs/GenomicFeatures/pileup) to inspect regulatory positioning globally.
:::

| Page | What You Will Do | Containers / Tools |
| :--- | :--- | :--- |
| [**Fragment QC, Cut-Site Calling & Pileups**](/docs/ATAC-seq/pileup) | Remove `chrM`, deduplicate, split NFR vs. mono-nucleosome BAMs, call `5'` cut hotspots with `EGC-genetrack`, and plot TSS heatmaps | `aligner_toolkit:1.1`, `EGC-genetrack`, `scriptmanager_samtools:1.3`, `deeptools:3.5.6`, `CEGRcode/GenoPlotter` |
| [**Genome Browser Tracks (BigWig)**](/docs/ATAC-seq/genome-track) | Generate Tn5-shifted (`+4/−5 bp`) `1-bp` cut-site tracks and NFR/fragment-midpoint CPM BigWigs directly from BAM | `deeptools:3.5.6` (`pysam` + `pyBigWig` or `alignmentSieve` + `bamCoverage`), `ucsc_kent_toolkit:1.0` |
| [**Peak-Pileups Relative to Genomic Features**](/docs/GenomicFeatures/pileup) | Universal downstream step: map accessible summits & NFR peaks relative to TSS, Promoter, TES, or enhancer anchors | `bedtools:2.31.1`, `scriptmanager_samtools:1.3` |
| [**Motif Discovery (`MEME` + `FIMO`)**](/docs/GenomicFeatures/meme-motifs) | Extract accessible peak/NFR windows for TF motif enrichment and scanning | `bedtools:2.31.1`, `meme:5.5.8` / `meme_mpi:5.5.8` |
| [**Normalization & Replicates**](/docs/Workflows/normalization) | Compare Total-Tag CPM/RPM, `NCIS`, and `DESeq2` median-of-ratios without distorting open-chromatin counts | `diff_omics_r:1.0` |

### Read More

<div className="doc-btn-row">
  <Link className="button button--primary" href="https://enseqlopedia.com/wiki-entry/dna-sequencing-methods/dna-protein-interactions/atac-seqfast-atac/">ATAC-Seq/Fast-ATAC (Enseqlopedia)</Link>
</div>

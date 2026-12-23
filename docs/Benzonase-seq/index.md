---
sidebar_label: "Benzonase-seq"
sidebar_position: 1
---

import Link from '@docusaurus/Link';
import ThemedImage from '@theme/ThemedImage';
import useBaseUrl from '@docusaurus/useBaseUrl';

# Benzonase-seq Tutorials

**Benzonase-seq** uses **Benzonase**—a genetically engineered, largely **sequence-agnostic** endonuclease (*Serratia marcescens*)—to digest accessible and linker DNA in intact nuclei without the strong A/T cleavage bias characteristic of micrococcal nuclease (MNase). Because Benzonase digests both DNA and RNA cleanly across GC- and AT-rich sequences, paired-end Benzonase-seq resolves **nucleosome phasing**, **nucleosome-free regions (NFRs)**, and **sub-nucleosomal transcription factor footprints** simultaneously from the same library.

<div className="tutorial-img-flow-container">
  <ThemedImage
    alt="Shared chromatin nuclease digestion schematic (reused from MNase-seq)"
    height="300"
    sources={{
      light: useBaseUrl('/img/assays/MNase-seq.svg'),
      dark: useBaseUrl('/img/assays/MNase-seq_dark.svg'),
    }}
  />
</div>

*Shared chromatin digestion diagram (a dedicated Benzonase-seq illustration will be added in a future docs update).*

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/Benzonase-seq/phasing">Start: Digestion QC &amp; Chromatin Phasing</Link>
  <Link className="button button--secondary" to="/docs/Benzonase-ChIP-exo">Next Assay: Benzonase ChIP-exo</Link>
  <Link className="button button--secondary" to="/workbench">Open Interactive Workbench</Link>
</div>

---

## How Benzonase-seq Compares to Other Chromatin Assays

Choosing the right nuclease or transposase depends on whether you care most about **low sequence bias**, **low cell input**, **nucleosome dyads**, or **single-protein specificity**:

| Assay | Enzyme | Sequence Bias | Primary Readout | Antibody Required? |
| :--- | :--- | :--- | :--- | :--- |
| **Benzonase-seq** | Benzonase endonuclease | **Low (sequence-agnostic)** | Accessible DNA, TF footprints (`<100 bp`), nucleosome phasing (`120–180 bp`) | No |
| [**MNase-seq**](/docs/MNase-seq) | Micrococcal nuclease | High (strong **A/T** preference) | Nucleosome dyads & tightly phased arrays | No |
| [**ATAC-seq**](/docs/ATAC-seq) | Tn5 transposase | Moderate (dimeric insertion motif) | Open chromatin accessibility & low-input profiling | No |
| [**Benzonase ChIP-exo**](/docs/Benzonase-ChIP-exo) | Benzonase + λ-exonuclease | Low (for chromatin release) | Single-bp **TF border** + flanking **nucleosome co-occupancy** | **Yes** |

---

## Why Sequence-Agnostic Digestion Matters

In AT-rich promoters (common in *S. cerevisiae* and distal regulatory elements) and GC-rich mammalian CpG-island promoters:

- **MNase** rapidly chews into AT-rich "fragile nucleosomes" and linker regions, sometimes under-representing genuine nucleosomes on poly(dA:dT) tracts or producing artificial cleavage peaks at `AA/TT` dinucleotides.
- **Benzonase** cleaves accessible chromatin more evenly across base composition, giving a cleaner global view of **accessible promoter edges**, **nucleosome repeat length (NRL)**, and **TF barrier phasing** around anchor factors like CTCF, Reb1, and Abf1.

---

## Tutorial Roadmap

:::tip Universal Downstream Step: Peak-Pileups Relative to Genomic Features
Once nucleosome dyads or sub-nucleosomal footprint peaks are called, run [**Peak-Pileups Relative to Genomic Features**](/docs/GenomicFeatures/pileup) to position them relative to **TSS, Promoter, TES, or enhancer landmarks** across conditions.
:::

- [**Fragment Stratification & Chromatin Phasing**](/docs/Benzonase-seq/phasing) — Digestion QC, separating TF-sized footprints (`<100 bp`) from mono-nucleosomes (`120–180 bp`), calling dyads with `EGC-genetrack --read-mode midpoint`, TSS/barrier phasing pileups, NRL estimation, and `CEGRcode/GenoPlotter` overlays.
- [**Peak-Pileups Relative to Genomic Features**](/docs/GenomicFeatures/pileup) — Universal downstream step: map called dyads and sub-nucleosomal peaks relative to TSS, Promoter, TES, or enhancer anchors.
- [**Benzonase ChIP-exo**](/docs/Benzonase-ChIP-exo) — Add immunoprecipitation + λ-exonuclease trimming to capture **which specific factor** is occupying DNA alongside its flanking nucleosomes.
- [**Normalization & Replicates**](/docs/Workflows/normalization) — Total-Tag RPM/CPM, `NCIS`, and `DESeq2` median-of-ratios.

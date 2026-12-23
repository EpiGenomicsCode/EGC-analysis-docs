---
sidebar_label: "MNase-seq"
sidebar_position: 1
---

import Link from '@docusaurus/Link';
import ThemedImage from '@theme/ThemedImage';
import useBaseUrl from '@docusaurus/useBaseUrl';

# MNase-seq Tutorials

**Micrococcal nuclease sequencing (MNase-seq)** maps **nucleosome positions, occupancy, and linker architecture** genome-wide. Unlike sonication, MNase is an endo-exonuclease that rapidly digests exposed linker DNA between nucleosomes but stalls at the boundaries of the `~147 bp` core DNA tightly wrapped around the histone octamer. Sequencing both ends of the protected DNA fragments lets you recover **exact nucleosome dyad centers** simply by computing the **midpoint of every paired-end fragment**.

<div className="tutorial-img-flow-container">
  <ThemedImage
    alt="MNase-seq cartoon"
    height="300"
    sources={{
      light: useBaseUrl('/img/assays/MNase-seq.svg'),
      dark: useBaseUrl('/img/assays/MNase-seq_dark.svg'),
    }}
  />
</div>

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/MNase-seq/fragment-sizing">Start: Fragment Sizing &amp; V-Plots</Link>
  <Link className="button button--secondary" to="/docs/MNase-seq/pileup">Dyad Calling &amp; TSS Phasing</Link>
  <Link className="button button--secondary" to="/workbench">Open Interactive Workbench</Link>
</div>

---

## Biological Intuition: Promoter Architecture & Titration

Around active eukaryotic promoters, nucleosomes are **statistically phased** relative to the **Transcription Start Site (TSS)**:

- **`−1` nucleosome** sits immediately upstream of the promoter, framing the left edge of the **Nucleosome-Free Region (NFR)** (typically `~100–150 bp` wide in yeast, where factors like Reb1, Abf1, and Rap1 bind—see [Feature-Relative Peak Pileups](/docs/GenomicFeatures/pileup)).
- **`+1` nucleosome** is the most tightly positioned nucleosome in the array, sitting directly downstream of the TSS (`~+50` to `+150 bp` dyad offset in *S. cerevisiae* depending on gene class).
- **`+2`, `+3`, `+4` ... nucleosomes** march into the gene body with gradually decaying phasing amplitude ("fuzziness") separated by the organism's **Nucleosome Repeat Length (NRL)** (`~165 bp` in yeast, `~185–205 bp` in mammals).

### Why Digestion Titration Matters

Because MNase continues nibbling inward from DNA ends over time—and has a well-known **A/T sequence cleavage preference**—every MNase-seq dataset reflects a specific **digestion state**:

| Fragment Size | Biological Interpretation | Digestion Diagnostic |
| :--- | :--- | :--- |
| **`50–100 bp`** | Sub-nucleosomal TF footprints, fragile nucleosomes, or over-digested core DNA | Huge peak here = **over-digested** |
| **`120–180 bp`** (peak `~147 bp`) | **Mono-nucleosomes** (gold standard for dyad calling & TSS phasing) | Dominant sharp peak (`~70–85%`) = **ideal** |
| **`260–360 bp`** | **Di-nucleosomes** (protected adjacent pair + linker) | Dominant peak here = **under-digested** |

:::tip Sequence-bias alternative
If you need to map nucleosomes and TF footprints simultaneously with lower A/T cleavage preference than MNase, compare these workflows with [Benzonase-seq](/docs/Benzonase-seq) and [Benzonase ChIP-exo](/docs/Benzonase-ChIP-exo).
:::

---

## Tutorial Roadmap

:::tip Universal Downstream Step: Peak-Pileups Relative to Genomic Features
After calling nucleosome dyads (`EGC-genetrack --read-mode midpoint`), always run [**Peak-Pileups Relative to Genomic Features**](/docs/GenomicFeatures/pileup) to position dyads relative to **TSS, Promoter, TES, or enhancer landmarks** and quantify NFR width and `+1`/`−1` phasing shifts.
:::

| Page | Goal | Key Containers & Tools |
| :--- | :--- | :--- |
| [**Fragment Sizing, Partitioning & V-Plots**](/docs/MNase-seq/fragment-sizing) | QC insert-size ladders, split sub-/mono-/di-nucleosomal BAMs, and build 2D V-plots around TSSs or TF motifs | `aligner_toolkit:1.1`, `scriptmanager_samtools:1.3`, `deeptools:3.5.6` |
| [**Dyad Calling, TSS Phasing & Heatmaps**](/docs/MNase-seq/pileup) | Call nucleosome dyads with `EGC-genetrack --read-mode midpoint`, build phasing profiles, and layer curves in `GenoPlotter` | `EGC-genetrack`, `scriptmanager_samtools:1.3`, `deeptools:3.5.6`, `CEGRcode/GenoPlotter` |
| [**Peak-Pileups Relative to Genomic Features**](/docs/GenomicFeatures/pileup) | Universal downstream step: align called nucleosome dyads relative to TSS, Promoter, TES, or enhancer anchors | `bedtools:2.31.1`, `scriptmanager_samtools:1.3` |
| [**Normalization & Replicates**](/docs/Workflows/normalization) | Compare Total-Tag RPM/CPM, `NCIS`, and `DESeq2` median-of-ratios across MNase titrations and mutants | `diff_omics_r:1.0` |
| [**Multi-Omic Analysis Integration**](/docs/CrossAssay) | Inspect how real Reb1 ChIP-exo footprints sit inside the promoter NFR upstream of yeast TSSs | [Interactive Workbench](/workbench) |

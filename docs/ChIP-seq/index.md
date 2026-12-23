---
sidebar_label: "ChIP-seq"
sidebar_position: 1
---

import Link from '@docusaurus/Link';
import ThemedImage from '@theme/ThemedImage';
import useBaseUrl from '@docusaurus/useBaseUrl';

# ChIP-seq Tutorials

**Chromatin Immunoprecipitation followed by sequencing (ChIP-seq)** maps where a transcription factor (TF), cofactor, chromatin remodeler, or modified histone binds across an entire genome in vivo. Cells are crosslinked (typically with formaldehyde), chromatin is sheared (usually by sonication into `~150–400 bp` fragments), an antibody enriches fragments bound by the target protein, crosslinks are reversed, and the purified DNA is sequenced.

<div className="tutorial-img-flow-container">
  <ThemedImage
    alt="ChIP-seq workflow cartoon"
    height="300"
    sources={{
      light: useBaseUrl('/img/assays/ChIP-seq.svg'),
      dark: useBaseUrl('/img/assays/ChIP-seq_dark.svg'),
    }}
  />
</div>

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/ChIP-seq/peak-calling">Start: Peak Calling &amp; Differential Binding</Link>
  <Link className="button button--secondary" to="/docs/ChIP-seq/pileup-and-tracks">Pileups &amp; BigWig Tracks</Link>
  <Link className="button button--secondary" to="/workbench">Try Interactive Workbench (YEP ChIP-exo)</Link>
</div>

---

## Biological Intuition: ChIP-seq vs. ChIP-exo

Because standard ChIP-seq relies on random sonication, sequencing reads pile up in **broad mounds** flanking the true binding site rather than stopping at the protein-DNA crosslink itself:

| Feature | ChIP-seq | ChIP-exo |
| :--- | :--- | :--- |
| **Digestion / Fragmentation** | Sonication (random breakpoints, `~150–400 bp`) | Sonication + `5'→3'` λ-exonuclease digestion to crosslink |
| **Spatial Resolution** | `~100–300 bp` (mound around motif) | `1–5 bp` (sharp Watson/Crick borders) |
| **Primary Signal Encoding** | Fragment **midpoint** or extended fragment coverage | **Read 1 `5'` end** (strand-specific exonuclease stop) |
| **Typical Background Control** | **Input chromatin** or matched **IgG** mock IP | Low background; optional Input/IgG or `NCIS` |
| **Best Applications** | Histone PTMs (`H3K4me3`, `H3K27ac`, `H3K27me3`), broad domains, TF discovery with modest depth | Single-bp TF footprints, closely spaced motifs, subunit positioning |

:::tip Need single-nucleotide TF footprints?
If your project maps a sequence-specific transcription factor and you want exact motif-to-border geometry, compare these workflows with the [ChIP-exo tutorials](/docs/ChIP-exo) and explore real *S. cerevisiae* YEP Reb1 data (`12141` / `12467`) in the [Interactive Workbench](/workbench).
:::

---

## Choosing the Right Peak Profile

Not every ChIP-seq target produces the same shape in a genome browser—choose your peak caller settings and visualization strategy to match the underlying biology:

- **Sharp / Narrow Peaks (`~150–500 bp`)**: Sequence-specific transcription factors (e.g., CTCF, Reb1, p53), Pol II initiation peaks, and active promoter/enhancer marks (`H3K4me3`, `H3K27ac`, `H3K4me1`). Look for crisp mounds flanking a nucleosome-free region (NFR) or DNA motif.
- **Broad Domains (`1–100+ kb`)**: Elongation marks (`H3K36me3`), Polycomb repression (`H3K27me3`), and heterochromatin (`H3K9me3`). Signal spreads continuously across gene bodies or repressed loci rather than forming a single summit.
- **Mixed / Composite Targets**: RNA Polymerase II (sharp promoter-proximal peak + broad gene-body tail) and certain chromatin remodelers. Inspect raw tracks alongside your peak calls to avoid splitting or merging domains incorrectly.

---

## End-to-End ChIP-seq Roadmap

| Stage | Goal | Key Tool / Container (`EGC-containers`) | Tutorial |
| :--- | :--- | :--- | :--- |
| **1. QC & Trimming** | Adapter trimming and FastQC/MultiQC reports | `qc_trim_toolkit:1.0` | [Containers Catalog](/docs/Workflows/containers) |
| **2. Alignment & Deduplication** | Align to reference (`bowtie2`/`bwa`), filter `MAPQ`, mark PCR duplicates | `aligner_toolkit:1.1` | [Peak Calling](/docs/ChIP-seq/peak-calling) |
| **3. Peak Calling & Diff. Binding** | Call narrow/broad peaks against Input/IgG; test condition changes | `peak_calling_toolkit:1.0` (`MACS3`, `epic2`, `MACS2`, `EGC-genetrack`), `diff_omics_r:1.0` | [Peak Calling](/docs/ChIP-seq/peak-calling) |
| **4. Tracks, Heatmaps & Composites** | Generate CPM/Input-normalized BigWigs, heatmaps, and `GenoPlotter` `.out` curves | `deeptools:3.5.6`, `scriptmanager_samtools:1.3`, `ucsc_kent_toolkit:1.0` | [Pileups &amp; Tracks](/docs/ChIP-seq/pileup-and-tracks) |
| **5. Downstream Integration** | Peak-to-TSS pileups, `MEME` motifs, normalization, multi-omic tracks | `bedtools:2.31.1`, `meme:5.5.8` / `meme_mpi:5.5.8` | [Feature Pileups](/docs/GenomicFeatures/pileup) · [Motifs](/docs/GenomicFeatures/meme-motifs) |

---

## Further Reading & Next Steps

:::tip Universal Downstream Step + ssTF Motif Guidance
- **Recommended for ALL ChIP-seq targets** (TFs, histone marks, remodelers, Pol II): Run [**Peak-Pileups Relative to Genomic Features**](/docs/GenomicFeatures/pileup) to position called peaks or summits relative to TSS, Promoter, TES, or enhancer landmarks.
- **Recommended specifically for sequence-specific transcription factors (ssTFs):** Run [**De Novo Motif Discovery (`MEME` + `FIMO`)**](/docs/GenomicFeatures/meme-motifs) on narrow `MACS3` summit windows (`±30–100 bp`). Broad histone modifications and chromatin remodelers typically skip de novo motif discovery and proceed directly to feature-anchored pileups.
:::

- [ChIP-seq Peak Calling & Differential Binding](/docs/ChIP-seq/peak-calling) — Alignment QC, narrow vs. broad `MACS3` / `MACS2` calls, FRiP scoring, and `DiffBind` / `csaw` / `ChIPseeker`.
- [ChIP-seq Pileups & BigWig Tracks](/docs/ChIP-seq/pileup-and-tracks) — Fragment-midpoint coverage, direct Python (`pysam` + `pyBigWig`), `deepTools`, `ScriptManager`, and `CEGRcode/GenoPlotter`.
- [Normalization & Replicates](/docs/Workflows/normalization) — Total-Tag RPM/CPM, `NCIS`, Input controls, and `DESeq2` median-of-ratios.
- [Multi-Omic Analysis Integration](/docs/CrossAssay) — Compare real ChIP-exo footprints, fragment midpoints, and promoter annotations side by side.
- [Ensembl / Enseqlopedia ChIP-seq Primer](https://enseqlopedia.com/wiki-entry/dna-sequencing-methods/dna-protein-interactions/chip-seq/) — Background on the experimental ChIP-seq protocol.

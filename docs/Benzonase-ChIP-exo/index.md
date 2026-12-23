---
sidebar_label: "Benzonase ChIP-exo"
sidebar_position: 1
---

import Link from '@docusaurus/Link';
import ThemedImage from '@theme/ThemedImage';
import useBaseUrl from '@docusaurus/useBaseUrl';

# Benzonase ChIP-exo Tutorials

**Benzonase ChIP-exo** replaces mechanical sonication in classic ChIP-exo with **Benzonase endonuclease** digestion before immunoprecipitation and **λ-exonuclease (`5'→3'`) trimming**. That single enzymatic swap preserves **single-nucleotide transcription factor (TF) crosslink borders** on **Read 1** while releasing intact, sequence-unbiased **protein–nucleosome complexes** whose opposite DNA ends (**Read 2 / insert size**) map the **immediately flanking nucleosome edge**—letting you measure **TF–nucleosome co-occupancy on the exact same DNA molecule**.

<div className="tutorial-img-flow-container">
  <ThemedImage
    alt="Benzonase ChIP-exo cartoon"
    height="300"
    sources={{
      light: useBaseUrl('/img/assays/Benzonase-ChIP-exo.svg'),
      dark: useBaseUrl('/img/assays/Benzonase-ChIP-exo_dark.svg'),
    }}
  />
</div>

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/Benzonase-ChIP-exo/tf-nucleosome-pileup">Start: TF–Nucleosome Co-Occupancy Pileups</Link>
  <Link className="button button--secondary" to="/docs/ChIP-exo/peak-calling-genetrack">ChIP-exo Peak Calling (EGC-genetrack)</Link>
  <Link className="button button--secondary" to="/workbench">Try Interactive Workbench (YEP ChIP-exo)</Link>
</div>

---

## Biological Intuition: Why Pair Benzonase with ChIP-exo?

| Feature | Standard ChIP-exo | Benzonase-seq | **Benzonase ChIP-exo** |
| :--- | :--- | :--- | :--- |
| **Chromatin Release** | Sonication | Benzonase endonuclease | **Benzonase endonuclease** |
| **Antibody IP** | Yes (factor-specific) | No (global chromatin) | **Yes (factor-specific)** |
| **Read 1 `5'` Encoding** | Single-bp TF exo border | Random nuclease end | **Single-bp TF exo border** |
| **Read 2 / Fragment Size** | Sonication tail (noisy) | Opposite linker cut | **Adjacent TF/nucleosome edge (informative!)** |
| **Key Biological Question** | *Where is TF X bound to `1 bp`?* | *Where are nucleosomes & NFRs globally?* | ***Is TF X directly bound on/beside a nucleosome?*** |

### Ideal Biological Use Cases

- **Pioneer factors** (e.g., FoxA1, Reb1, Abf1, Oct4/Sox2) engaging partial motifs wrapped along the entry/exit edge of a nucleosome.
- **ATP-dependent chromatin remodelers** (e.g., RSC, SWI/SNF, INO80, ISW1, SWR1) bridging the promoter NFR and the `+1` nucleosome.
- **Transcription pre-initiation complexes (PIC) & Pol II** physically encountering the downstream `+1` nucleosome barrier.
- **Chromatin-resistant heterochromatin / fragile complexes** where mechanical sonication shears apart multi-subunit assemblies or fails to solubilize dense domains.

---

## Tutorial Roadmap

:::tip Universal Downstream Step: Peak-Pileups Relative to Genomic Features
Whether you pull down a pioneer TF, remodeler, or Pol II complex, always run [**Peak-Pileups Relative to Genomic Features**](/docs/GenomicFeatures/pileup) as a universal downstream step to anchor called `EGC-genetrack` / `CWPair` midpoints relative to **TSS, Promoter, TES, or enhancer landmarks**. (For **sequence-specific TFs**, also run [**De Novo Motif Discovery**](/docs/GenomicFeatures/meme-motifs) on Read 1 peak windows.)
:::

- [**TF–Nucleosome Co-Occupancy Pileups**](/docs/Benzonase-ChIP-exo/tf-nucleosome-pileup) — Partition TF-only (`<100 bp`) vs. TF–nucleosome bridged (`150–250 bp`) fragments, call Read 1 TF borders with `EGC-genetrack`, plot Read 1 (`5'` exo wall) vs. Read 2 / midpoint (flanking nucleosome) layers in `ScriptManager` and `CEGRcode/GenoPlotter`, and build direct Python (`pysam` + `pyBigWig`) browser tracks.
- [**ChIP-exo Peak Calling (`EGC-genetrack`)**](/docs/ChIP-exo/peak-calling-genetrack) — Learn the 3-stage `genetrack` → `cwpair` → `repmatch` workflow interactively on real YEP Reb1 data (`12141` / `12467`).
- [**Peak-Pileups Relative to Genomic Features**](/docs/GenomicFeatures/pileup) & [**MEME Motif Discovery**](/docs/GenomicFeatures/meme-motifs) — Anchor TF–nucleosome calls against yeast promoters and extract narrow motif windows for ssTFs.
- [**Multi-Omic Analysis Integration**](/docs/CrossAssay) — Compare exonuclease borders, fragment midpoints, and caller outputs side by side.

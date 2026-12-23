---
sidebar_label: "Four-color sequence plots"
sidebar_position: 1
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';
import DownloadScriptManager from '../DocComponents/DownloadScriptManager.md';
import PileupHeatmapStudio from '@site/src/components/workbench/PileupHeatmapStudio';

# Four-Color DNA Sequence Plots

A **four-color sequence plot** renders each genomic sequence row as single-pixel nucleotide stripes (**`A` / `T` / `C` / `G`**) aligned vertically in the **exact same row order** as your sorted ChIP-exo, ATAC-seq, or MNase-seq heatmap. Because every base appears at exact `x` coordinates relative to the reference center (`0 bp`), a true sequence-specific footprint snaps cleanly into sharp vertical nucleotide stripes right between the Watson and Crick exonuclease walls.

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/GenomicFeatures/meme-motifs">Next: De Novo Motif Discovery (MEME + FIMO)</Link>
  <Link className="button button--secondary" to="/docs/ChIP-exo/pileup">ChIP-exo Tag Pileups</Link>
</div>

---

## Interactive Four-Color + Tag Heatmap Preview

In `<PileupHeatmapStudio />` below, the **Four-Color Sequence (`31-bp`)** canvas sits **row-for-row aligned on the same vertical y-axis** as the **50 real YEP Reb1 (`12141`) Read 1 Tag Heatmap** rows centered on **`MOTIF 1: ATCCGGGTAACA` (`E = 6.6e-445`, `190` sites)**:

<PileupHeatmapStudio initialDataset="reb1_chipexo" />

### What to Look For

1. **Row-for-Row Visual Registration**: Hover any row in the heatmap and confirm that the corresponding `31-bp` sequence strip (`-15 bp` to `+15 bp`) aligns directly across the `A-T-C-C-G-G-G-T-A-A-C-A` core (`0 bp`) between the **Blue (`0, 0, 255`)** Sense and **Red (`255, 0, 0`)** Antisense walls.
2. **Strand Orientation Check**: If some rows show the reverse complement (`TGTTACCCGGAT`) rather than `ATCCGGGTAACA`, you forgot to preserve strand polarity (`+` vs. `-`) in your `.bed` input before running `bedtools getfasta -s` or `ScriptManager fasta-extract`!
3. **Flanking Base Composition**: Even outside the `12-bp` `ATCCGGGTAACA` core, yeast promoter motifs frequently sit inside AT-rich nucleosome-depleted DNA—visible immediately as warm red/green vs. cool blue/yellow contrast changes in the flanking nucleotides.

---

## Generate Four-Color Plots Locally or in `EGC-containers`

To guarantee your four-color sequence image matches your tag heatmap row-for-row, **always derive both the `.bam` pileup windows and the `.fa` sequence windows from the exact same sorted BED file** (`12141_Motif1_Bound.bed`):

<DownloadScriptManager />

<Tabs>
<TabItem value="container" label="Container CLI (EGC-containers)" default>

```bash
# Step 1: Center/expand the exact bound motif BED to 31 bp (+/-15 bp)
apptainer exec \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3 \
  scriptmanager coordinate-manipulation expand-bed -c 31 \
    12141_Motif1_Bound.bed -o 12141_Motif1_31bp.bed

# Step 2: Extract strand-aware FASTA sequences (-s honors strand column 6)
apptainer exec \
  oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1 \
  bedtools getfasta -s -fi sacCer3.fa -bed 12141_Motif1_31bp.bed \
    -fo 12141_Motif1_31bp.fa

# Step 3: Render high-resolution Four-Color PNG via ScriptManager v0.15
apptainer exec \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3 \
  scriptmanager figure-generation four-color \
    12141_Motif1_31bp.fa -o 12141_Motif1_fourcolor.png
```

</TabItem>
<TabItem value="local" label="Local ScriptManager CLI / GUI">

```bash
SM_JAR="ScriptManager-v0.15.jar"

# Expand coordinates to 31 bp and extract FASTA directly with ScriptManager
java -jar "${SM_JAR}" coordinate-manipulation expand-bed -c 31 \
  12141_Motif1_Bound.bed -o 12141_Motif1_31bp.bed

java -jar "${SM_JAR}" sequence-analysis fasta-extract \
  sacCer3.fa 12141_Motif1_31bp.bed -o 12141_Motif1_31bp.fa

# Default A/T/C/G palette or custom pixel dimensions (-x pixel width, -y pixel height)
java -jar "${SM_JAR}" figure-generation four-color \
  -x 6 -y 2 \
  12141_Motif1_31bp.fa -o 12141_Motif1_fourcolor.png
```

In the **ScriptManager GUI**, select **Figure Generation → Four-Color Sequence Plot**, choose your strand-extracted `.fa` file, set pixel dimensions so total image height equals your `Two-Color Heatmap` row height, and click **Generate**.

</TabItem>
</Tabs>

---

## Common Pitfalls

- **Row Mismatch After Sorting Heatmaps**: If you sort your `.cdt` tag heatmap by total tag occupancy *after* running `tag-pileup` (for example with ScriptManager `Sort Matrix`), sort your BED file using the exact same row order *first*, then extract `.fa` and run `tag-pileup` in tandem so both PNG canvases stay aligned row-for-row.
- **Unstranded BED Coordinates (`bedtools getfasta` without `-s`)**: Leaving off `-s` extracts genomic `+`-strand sequence even for `-`-strand motifs, splitting your vertical motif stripe into mixed `ATCCGGGTAACA` and `TGTTACCCGGAT` subsets.

---

## Reproducibility

| Component | Exact Image / Source | Notes |
| :--- | :--- | :--- |
| **Sequence Extraction (`-s`)** | `oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1` | Strand-aware `bedtools getfasta -s` (also available via ScriptManager `fasta-extract`). |
| **Four-Color PNG &amp; Coordinate Expand** | `oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3` | Bundles `ScriptManager 0.15` (`expand-bed`, `fasta-extract`, `four-color`). |
| **Verification Cohort** | YEP Reb1 `12141_Motif1_Bound.bed` (`sacCer3`, `31-bp`) | Centered on `12141_MEME_Motifs.txt` `MOTIF 1: ATCCGGGTAACA` (`E = 6.6e-445`). |

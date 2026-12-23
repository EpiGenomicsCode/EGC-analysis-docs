---
sidebar_position: 2
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';
import FeaturePeakPileupLab from '@site/src/components/workbench/FeaturePeakPileupLab';

# Peak-Pileups Relative to Genomic Features

:::note Universal Across All Assays
Unlike [De Novo Motif Discovery](/docs/GenomicFeatures/meme-motifs) (which targets sequence-specific transcription factors in `ChIP-exo`/`ChIP-seq` or `ATAC-seq` footprints), **feature-relative peak pileups apply universally to every epigenomics assay**—whether positioning `ChIP-exo`/`ChIP-seq` summits, `ATAC-seq` accessible NFRs, `MNase-seq`/`Benzonase-seq` nucleosome dyads, or `CoPRO` transcription initiation/pause peaks around `TSS`, Promoter, `TES`, or enhancer annotations.
:::

Whereas [ChIP-exo Tag Pileups](/docs/ChIP-exo/pileup) plot individual **`5'` Read 1 sequencing tags** around bound factor motifs, **feature-relative peak pileups** ask a higher-level architectural question: *where do called binding peaks (`EGC-genetrack + CWPair` midpoints or `ChExMix` summits) sit relative to genomic landmarks such as **Transcription Start Sites (TSSs)**, promoter regions, **Transcription End Sites (TESs)**, or **Gene Midpoints**?*

This tutorial aligns real **YEP Reb1 (`12141`) called binding peaks** (`sacCer3`, `860` bound loci) across four genome-wide feature anchors in the browser first, then walks through the reproducible CLI and **`EGC-containers`** HPC pipeline.

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/GenomicFeatures/meme-motifs">Next: De Novo Motif Discovery (MEME + FIMO)</Link>
  <Link className="button button--secondary" to="/docs/CrossAssay/">Multi-Omic Analysis Integration</Link>
</div>

---

## Interactive Feature-Relative Peak Pileup Lab (Start Here)

`<FeaturePeakPileupLab />` below loads **real `12141` YEP Reb1 peaks** called independently by **`EGC-genetrack + CWPair`** and **`ChExMix`**, anchored across `860` *S. cerevisiae* (`sacCer3`) genes in **`12141_*_Bound.bed`**:

<FeaturePeakPileupLab initialFeature="tss" />

### Guided Student Experiments

1. **Experiment 1 — Discovering Promoter Geometry (`TSS` Anchor, `-122 bp` Upstream Offset)**
   - Keep **Feature Anchor** set to **`Yeast TSS`** (`12141_TSS_Bound.bed`), **Orientation** on **`Strand-Oriented 5'→3'`**, and compare **`EGC-genetrack + CWPair`** (`1,896` peaks in `±500 bp` across `707` TSSs) against **`ChExMix`** (`747` peaks across `699` TSSs) or **`Overlay Both`**.
   - Look at the density profile and live median offset KPI: Reb1 binding concentrates sharply around **`-122 bp` upstream of the TSS (`~-142` to `-105 bp`)**—the classic promoter border positioning yeast Reb1 upstream of the Nucleosome-Free Region (NFR) and transcription pre-initiation complex (`PIC`).
   - Scroll to the **60-Feature Peak-Position Raster**: notice why `EGC-genetrack` emits multiple dots per locus when dual exonuclease walls form two adjacent W–C pairs, whereas `ChExMix` emits one motif-centered dot per locus (`747` events across `699` bound TSSs).

2. **Experiment 2 — Comparing All Four Feature Anchors (`TSS` → `Promoter` → `TES` → `Gene Midpoint`)**
   - Switch **Feature Anchor** across **`Yeast TSS`** (`median -122 bp`, `707/860` bound), **`Yeast Promoters`** (`median -11 bp`, `711/860` bound), **`Yeast TES`** (`241/860` bound, trailing `3'` signal from closely spaced downstream neighbors), and **`Gene Midpoints`** (`median -307 bp`, skewed away from coding bodies toward promoter edges).
   - Check the **Genome-Wide Feature Enrichment Bar Chart** to see how Reb1 strongly prefers promoter/`TSS` anchors (`~1,900` EGC / `~750` ChExMix peaks) over `TES` (`601` / `232`) and coding-region `Gene Midpoints` (`440` / `178`).

3. **Experiment 3 — Why Orientation Matters (`Strand-Oriented 5'→3'` vs. `Unoriented Genomic +`)**
   - On **`Yeast TSS`**, toggle **Orientation** from **`Strand-Oriented 5'→3'`** to **`Unoriented Genomic +`**.
   - When antisense genes on the Crick strand (`-`) are NOT flipped into `5'→3'` transcriptional orientation, upstream promoters appear on opposite sides of `0 bp` depending on genomic strand—smearing the asymmetric `-122 bp` upstream peak into a broad symmetric bimodal mound!

---

## Reproducible Pipeline (`bedtools:2.31.1` + `scriptmanager_samtools:1.3`)

Running feature-relative peak pileups locally or on HPC uses two containers from [`EGC-containers`](https://github.com/EpiGenomicsCode/EGC-containers):

- **`oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1`** — converts `EGC-genetrack` `S_*.gff` or `ChExMix` `.events` midpoints into clean `1-bp` BED coordinates, computes oriented peak-to-TSS distance distributions (`bedtools window`), and converts peaks to pseudo-BAMs.
- **`oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3`** — expands `12141_TSS_Bound.bed` into oriented `±500 bp` (`1,000 bp`) windows (`expand-bed`) and generates `.out` composite tables for [`CEGRcode/GenoPlotter`](https://github.com/CEGRcode/GenoPlotter) plus `.cdt` heatmaps (`tag-pileup`).

### Step 1: Convert Called Peaks &amp; Run `tag-pileup` Relative to TSSs

<Tabs>
<TabItem value="cli" label="Local CLI / Apptainer Containers" default>

```bash
# Pull EGC-containers once
apptainer pull bedtools_2.31.1.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1
apptainer pull scriptmanager_samtools_1.3.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3

# 1. Convert CWPair S_*.gff midpoints -> sorted 1-bp BED6
awk 'BEGIN{OFS="\t"} !/^#/ && NF>=6 {print $1, $4-1, $4, "peak_"NR, $6, "+"}' \
  cwpair_rep1/S_rep1_12141.gff > 12141_peaks_1bp.bed

apptainer exec bedtools_2.31.1.sif \
  bedtools sort -faidx sacCer3.chrom.sizes -i 12141_peaks_1bp.bed \
  > 12141_peaks_1bp.sorted.bed

# Quantify signed peak distance relative to oriented TSSs (+/-500 bp)
apptainer exec bedtools_2.31.1.sif \
  bedtools window -w 500 -a 12141_TSS_Bound.bed -b 12141_peaks_1bp.sorted.bed \
  | awk 'BEGIN{OFS="\t"} {
      tss = ($6=="-") ? $3 : $2;
      peak = $8;
      rel = ($6=="-") ? (tss - peak) : (peak - tss);
      print $4, $6, tss, peak, rel
    }' > 12141_peaks_rel_to_TSS.tsv

# Convert peak BED -> indexed pseudo-BAM for ScriptManager tag-pileup
apptainer exec bedtools_2.31.1.sif \
  bedtools bedtobam -i 12141_peaks_1bp.sorted.bed -g sacCer3.chrom.sizes \
  > 12141_peaks.unsorted.bam

apptainer exec scriptmanager_samtools_1.3.sif \
  samtools sort -o 12141_peaks.bam 12141_peaks.unsorted.bam
apptainer exec scriptmanager_samtools_1.3.sif \
  samtools index 12141_peaks.bam

# 2. Expand 12141_TSS_Bound.bed (+/-500 bp -> 1000 bp) and pile up peaks
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager coordinate-manipulation expand-bed \
    -c 1000 12141_TSS_Bound.bed -o 12141_TSS_1000bp.bed

apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis tag-pileup \
    --read1 --cpu 4 -s 10 \
    -o 12141_TSS_peaks_composite.out \
    -M 12141_TSS_peaks_matrix \
    12141_TSS_1000bp.bed 12141_peaks.bam
```

</TabItem>
<TabItem value="genoplotter" label="Plotting Peak Overlays in GenoPlotter">

1. Export **`12141_TSS_peaks_composite.out`** from either `<FeaturePeakPileupLab />` (`GenoPlotter Composite (.out)` button) or `ScriptManager` `tag-pileup`.
2. Open [**`CEGRcode/GenoPlotter`**](https://github.com/CEGRcode/GenoPlotter) (`local.html`) to overlay `EGC-genetrack + CWPair` vs. `ChExMix` vs. raw Read 1 `5'` exonuclease traces on the exact `-500 bp` to `+500 bp` anchor axis and export publication SVGs.
3. Keep row sorting consistent across feature anchors when generating companion `two-color-heatmap` matrices with `scriptmanager_samtools:1.3`.

</TabItem>
</Tabs>

---

## Reproducibility

| Component | Exact Image / Source | Notes |
| :--- | :--- | :--- |
| **Interval &amp; BED→BAM Tools** | `oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1` | `bedtools sort`, `bedtools window`, `bedtools bedtobam`. |
| **Pileups, Expansion &amp; BAM Indexing** | `oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3` | `ScriptManager 0.15`, `samtools 1.21`, `htslib 1.21`. |
| **Composite Visualization** | [`CEGRcode/GenoPlotter`](https://github.com/CEGRcode/GenoPlotter) | Direct `.out` composite reader. |
| **Upstream Peak Calling** | `oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0` | Bundles `EGC-genetrack 3.0.0`, `EGC-chexmix 1.0`, `MACS3 3.0.4`, `bedtools 2.31.1`, and `samtools` for calling the input `.gff`/`.bed` peaks from `.bam`. |

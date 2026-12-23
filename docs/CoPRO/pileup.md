---
sidebar_label: "Pileups, pausing index & 2D maps"
sidebar_position: 2
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';
import DownloadScriptManager from '../DocComponents/DownloadScriptManager.md';

# CoPRO Heatmaps, Composite Plots & Pausing Index

Nascent RNA sequencing (**CoPRO**, **PRO-cap**, **PRO-seq**) produces extraordinarily rich TSS- and enhancer-centered geometry because **transcription initiation (`RNA 5'`, TSS)** and **engaged Pol II elongation / pausing (`RNA 3'`, active site)** occur on opposite strands around bidirectional promoters and show sharp directional polarity inside gene bodies.

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/CoPRO/genome-track">Next: Signed Stranded BigWig Tracks</Link>
  <Link className="button button--secondary" to="/docs/Workflows/normalization">Normalization Guide</Link>
  <Link className="button button--secondary" to="/workbench">Open Interactive Workbench</Link>
</div>

---

## Step 1: Verify Read Orientation & Filter (`aligner_toolkit:1.1`)

Before running any pileup, confirm which mate maps the **RNA `5'` TSS** and which mate maps the **RNA `3'` Pol II active site** (see the orientation table on the [CoPRO landing page](/docs/CoPRO)):

1. In standard **CoPRO** (Tome et al., *Nature Methods* 2018):
   - **Read 1 `5'` end** = **RNA `3'` end (Pol II active site)**, aligned **opposite** to the direction of transcription.
   - **Read 2 `5'` end** = **RNA `5'` end (TSS)**, aligned **same strand** as transcription.
2. In single-end **PRO-seq**, Read 1 is also opposite (`−` strand relative to transcription); in single-end **PRO-cap**, Read 1 aligns on the transcription strand.
3. **Always sanity-check** on a highly expressed gene (*ACTB* / *GAPDH* in human, *ACT1* in yeast): sense `5'` initiation must peak at the annotated TSS, and sense `3'` pausing must peak `~+25` to `+60 bp` downstream!

```bash
apptainer pull aligner_toolkit_1.1.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/aligner_toolkit:1.1

# Filter properly paired, uniquely mapped reads (remove rRNA/chrM; deduplicate with UMIs if present!)
apptainer exec aligner_toolkit_1.1.sif bash -c '
  set -euo pipefail
  samtools view -@ 4 -b -f 2 -F 1804 -q 20 bam/copro_dedup.bam > bam/copro_filtered.bam
  samtools index -@ 4 bam/copro_filtered.bam
  samtools flagstat bam/copro_filtered.bam > qc/copro_flagstat.txt
'
```

:::tip Use UMIs when deduplicating CoPRO / PRO-seq!
Highly paused promoters generate thousands of *independent* nascent RNAs sharing identical `5'` and `3'` coordinates. Coordinate-only `picard MarkDuplicates` will falsely collapse true biological pausing signal! Deduplicate using **Unique Molecular Identifiers (UMIs)** (if included in your adapter design) rather than genomic position alone.
:::

---

## Step 2: TSS Pileups for `5'` Initiation vs. `3'` Pol II Active Site

Pile up **both ends** around oriented Transcription Start Sites (`±500 bp`, `1000 bp` window). On an active eukaryotic promoter, you should observe:

- **Sense `5'` TSS (`RNA 5'`)**: Razor-sharp peak right at `0 bp`.
- **Sense `3'` Pol II active site (`RNA 3'`)**: Sharp promoter-proximal **pause peak at `+25` to `+60 bp`**, followed by a lower continuous gene-body elongation plateau.
- **Divergent antisense transcription (`−100` to `−250 bp` upstream in mammals)**: Mirror-image antisense initiation (`RNA 5'`) and antisense pause peak (`RNA 3'`) heading *away* from the gene body!

<Tabs>
<TabItem value="sm" label="ScriptManager + GenoPlotter (.out — Recommended)" default>

<DownloadScriptManager />

Run **`tag-pileup`** inside **`oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3`** separately for **Read 2 (`RNA 5'` TSS)** and **Read 1 (`RNA 3'` Pol II active site)**:

```bash
apptainer pull scriptmanager_samtools_1.3.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3

mkdir -p pileups

# 1. Expand oriented TSS coordinates to +/-500 bp (1000 bp total)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager coordinate-manipulation expand-bed \
    -c 1000 ref/TSS_oriented.bed -o pileups/TSS_1kb.bed

# 2. RNA 5' TSS pileup (Read 2 for standard PE CoPRO; use --read1 for SE PRO-cap)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis tag-pileup \
    --read2 --cpu 4 -s 1 \
    -o pileups/copro_5p_TSS_composite.out \
    -M pileups/copro_5p_TSS_matrix \
    pileups/TSS_1kb.bed bam/copro_filtered.bam

# 3. RNA 3' Pol II active-site pileup (Read 1; NOTE: Sense/Anti labels are INVERTED vs. RNA!)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis tag-pileup \
    --read1 --cpu 4 -s 1 \
    -o pileups/copro_3p_PolII_composite.out \
    -M pileups/copro_3p_PolII_matrix \
    pileups/TSS_1kb.bed bam/copro_filtered.bam

# 4. Total-Tag RPM scaling factor
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis scaling-factor \
    -t bam/copro_filtered.bam -o pileups/copro_RPM_scale.txt

# 5. Render two-color heatmaps (Blue = sense, Red = antisense; swap for R1 RNA 3' strand flip!)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager figure-generation two-color-heatmap \
    --blue pileups/copro_5p_TSS_matrix_sense.cdt -o pileups/copro_5p_sense.png
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager figure-generation two-color-heatmap \
    --red pileups/copro_5p_TSS_matrix_anti.cdt -o pileups/copro_5p_anti.png
```

:::important Remember the Read 1 strand flip on `copro_3p_PolII_composite.out`!
Because Read 1 aligns reverse-complement to the nascent RNA in standard CoPRO/PRO-seq, the **`_anti` row** in `copro_3p_PolII_composite.out` is actually the **sense transcription strand**, and **`_sense`** is the divergent **antisense** strand! Relabel them explicitly inside `CEGRcode/GenoPlotter` (or negate the antisense curve when plotting signed profiles).
:::

</TabItem>
<TabItem value="dt" label="deepTools (Signed BigWigs -> computeMatrix)">

Once you build **transcription-strand-corrected, signed BigWig tracks** in [CoPRO Genome Tracks](/docs/CoPRO/genome-track) (`copro_5p_plus_CPM.bw`, `copro_3p_plus_CPM.bw`, etc.), run `computeMatrix` on **`+`-strand genes** and **`−`-strand genes** (or use `bedtools` / Python to orient signs relative to transcription):

```bash
apptainer exec deeptools_3.5.6.sif computeMatrix reference-point \
  --referencePoint TSS \
  -b 500 -a 500 \
  -R ref/TSS_plus_strand.bed \
  -S tracks/copro_5p_plus_CPM.bw tracks/copro_3p_plus_CPM.bw \
  --skipZeros \
  -o pileups/copro_plus_TSS_matrix.gz

apptainer exec deeptools_3.5.6.sif plotProfile \
  -m pileups/copro_plus_TSS_matrix.gz \
  -out pileups/copro_plus_TSS_profile.pdf \
  --samplesLabel "RNA 5' TSS (CPM)" "RNA 3' Pol II (CPM)"
```

</TabItem>
</Tabs>

---

## Step 3: Paired-End 2D TSS × Pol II Pause Map (Python `pysam`)

Because CoPRO links **both ends of a single nascent RNA**, you can directly see **RNA Pol II elongation distance (`pause − TSS`)** for every molecule—distinguishing promoter-proximal pausing (`20–60 bp`), abortive cycling, and early elongation in a single 2D matrix! Run this script inside **`oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6`**:

```python
#!/usr/bin/env python3
"""Build a 2D CoPRO map: X = RNA 5' TSS offset, Y = RNA 3' Pol II active-site offset."""
import sys
import numpy as np
import pysam

bam_path, tss_bed, out_tsv = sys.argv[1], sys.argv[2], sys.argv[3]
lo, hi = -100, 200  # window relative to oriented TSS
size = hi - lo + 1
mat = np.zeros((size, size), dtype=np.int64)

bam = pysam.AlignmentFile(bam_path, "rb")
with open(tss_bed) as fh:
    for line in fh:
        if not line.strip() or line.startswith("#"):
            continue
        f = line.rstrip().split("\t")
        chrom, start, end = f[0], int(f[1]), int(f[2])
        gene_strand = f[5] if len(f) > 5 else "+"
        tss = end - 1 if gene_strand == "-" else start
        if chrom not in bam.references:
            continue
        for r in bam.fetch(chrom, max(0, tss - 400), tss + 400):
            if (
                r.is_unmapped or r.is_secondary or r.is_supplementary
                or not r.is_proper_pair or not r.is_read1
                or r.mapping_quality < 20
            ):
                continue
            # Standard CoPRO: R1 is opposite to RNA -> RNA strand is inverted R1 strand
            rna_strand = "+" if r.is_reverse else "-"
            if rna_strand != gene_strand:
                continue
            frag_start = min(r.reference_start, r.next_reference_start)
            frag_end = frag_start + abs(r.template_length) - 1
            if rna_strand == "+":
                pos_5p, pos_3p = frag_start, frag_end
                x = pos_5p - tss
                y = pos_3p - tss
            else:
                pos_5p, pos_3p = frag_end, frag_start
                x = tss - pos_5p
                y = tss - pos_3p
            if lo <= x <= hi and lo <= y <= hi:
                mat[y - lo, x - lo] += 1

bam.close()
np.savetxt(out_tsv, mat, delimiter="\t", fmt="%d")
print(f"Saved {size}x{size} CoPRO TSS x Pause matrix to {out_tsv}")
```

*(Plot `np.log1p(mat)` with `origin='lower'`: nascent molecules strictly populate the upper triangle where `y >= x`, with a bright horizontal hotspot at `y ≈ +30..+60 bp` marking promoter-proximal Pol II pausing!)*

---

## Step 4: Computing the Promoter-Proximal Pausing Index (`PI`)

The **Pausing Index (`PI`)** compares active Pol II density in the promoter-proximal pause zone (`TSS` to `+250 bp`) against density in the downstream gene body (`+250 bp` to `TES`, length-normalized to reads per kb):

$$\text{PI} = \frac{\text{Pol II}_{3'\text{ density}}\;[\text{TSS},\, +250\,\text{bp}]}{\text{Pol II}_{3'\text{ density}}\;[+250\,\text{bp},\, \text{TES}]}$$

Compute strand-matched counts per window with **`oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1`** (use `-S` when counting raw CoPRO/PRO-seq R1 reads, because R1 aligns **opposite** to the gene strand!):

```bash
apptainer pull bedtools_2.31.1.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1

# Extract R1-only BAM (RNA 3' Pol II active site)
apptainer exec aligner_toolkit_1.1.sif \
  samtools view -@ 4 -b -f 64 bam/copro_filtered.bam > bam/copro_R1_polII.bam
apptainer exec aligner_toolkit_1.1.sif samtools index bam/copro_R1_polII.bam

# Count strand-corrected Pol II active sites (-S = opposite strand to R1!)
apptainer exec bedtools_2.31.1.sif \
  bedtools coverage -S -counts -a ref/promoter_pause_0_250.bed -b bam/copro_R1_polII.bam \
  > qc/pause_counts.bed

apptainer exec bedtools_2.31.1.sif \
  bedtools coverage -S -counts -a ref/gene_body_250_TES.bed -b bam/copro_R1_polII.bam \
  > qc/genebody_counts.bed
```

Then divide `pause_counts / 0.25 kb` by `genebody_counts / (gene_body_len / 1000)`—and for **differential transcription across replicates**, feed the raw `genebody_counts` matrix straight into **`DESeq2`** inside **`oras://ghcr.io/epigenomicscode/egc-containers/diff_omics_r:1.0`**!

---

## Publication Composites in `CEGRcode/GenoPlotter`

Load `copro_5p_TSS_composite.out` and `copro_3p_PolII_composite.out` into [**`CEGRcode/GenoPlotter`**](https://github.com/CEGRcode/GenoPlotter) (`local.html`) to layer **`5'` initiation** and **`3'` Pol II pausing** on one axis, mirror divergent antisense signal below zero, tune smoothing (`1–5 bp` to keep exact TSS peaks sharp!), and export vector SVGs.

:::tip Universal Next Step: Peak-Pileups Relative to Genomic Features
After exporting TSS initiation or Pol II pause peak coordinates, use [**Peak-Pileups Relative to Genomic Features**](/docs/GenomicFeatures/pileup) to inspect their positional distribution relative to **TSS, Promoter, TES, or enhancer landmarks**.
:::

---

## Common Pitfalls

1. **Forgetting the R1 strand flip:** Standard CoPRO/PRO-seq Read 1 aligns reverse-complement to the nascent RNA. Passing `-s` instead of `-S` to `bedtools coverage` quantifies *antisense* PROMPTs instead of gene-body elongation!
2. **Coordinate-only PCR deduplication:** Collapses genuinely independent paused Pol II molecules stacking at the exact same nucleotide (`+35 bp` downstream of TSS). Deduplicate only with UMIs!
3. **Comparing `PI` on very short genes (`< 1 kb`):** A tiny gene body creates noisy denominators and inflated pausing indices; restrict `PI` summaries to protein-coding genes `>= 1 kb` (or `>= 2 kb`) with non-zero body reads.
4. **Over-smoothing `5'` TSS initiation profiles:** Use `1–3 bp` smoothing on `copro_5p_TSS_composite.out` so focused vs. dispersed TSS initiation patterns remain distinguishable.

---

## Reproducibility

| Component | Exact URI / Source | Notes |
| :--- | :--- | :--- |
| **BAM Filtering & R1 Split** | `oras://ghcr.io/epigenomicscode/egc-containers/aligner_toolkit:1.1` | `samtools 1.21` |
| **Tag Pileups & Heatmaps** | `oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3` | `ScriptManager 0.15`, `samtools 1.21` |
| **Pausing Index Counts** | `oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1` | `bedtools 2.31.1` (`-S` for R1 RNA `3'` strand) |
| **2D TSS×Pause Python / BigWigs** | `oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6` | `python 3.11`, `pysam`, `numpy`, `pyBigWig` |
| **Differential Gene-Body Counts** | `oras://ghcr.io/epigenomicscode/egc-containers/diff_omics_r:1.0` | `R 4.3`, `DESeq2 1.42.0`, `edgeR 4.0.16` |
| **Composite Plotting** | [`CEGRcode/GenoPlotter`](https://github.com/CEGRcode/GenoPlotter) | Direct `.out` plotting (`local.html`) |
| **Normalization Strategy** | Total-Tag **RPM/CPM** & **`DESeq2`** median-of-ratios on gene bodies (see [Normalization](/docs/Workflows/normalization)) | Always verify strand orientation on known active genes! |

---
sidebar_label: "Pileups & BigWig tracks"
sidebar_position: 3
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';
import DownloadScriptManager from '../DocComponents/DownloadScriptManager.md';

# ChIP-seq Pileups & BigWig Genome Tracks

After calling peaks, visually inspecting **normalized genome browser tracks (`.bw`)**, **per-locus heatmaps (`.cdt` / `plotHeatmap`)**, and **average composite profiles (`.out` / `GenoPlotter`)** is essential to verify antibody enrichment, check replicate concordance, and catch biological surprises that summary statistics miss.

Unlike ChIP-exo—which tracks single-base `5'` exonuclease stops—standard **ChIP-seq signal tracks** should represent **fragment midpoints** (for sharp TF/promoter peaks) or **full fragment coverage** (for broad histone domains like `H3K27me3` and `H3K36me3`).

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/GenomicFeatures/pileup">Next: Peak-Pileups Relative to TSSs</Link>
  <Link className="button button--secondary" to="/docs/Workflows/normalization">Normalization Guide</Link>
  <Link className="button button--secondary" to="/workbench">Open Interactive Workbench</Link>
</div>

---

## Part 1: Creating Normalized BigWig Tracks

Compare the three supported EGC track-generation workflows below. Direct Python (`pysam` + `pyBigWig`) gives you complete control over fragment filtering and zero intermediate files, `deepTools bamCoverage` offers convenient one-liners including Input ratio tracks, and `ScriptManager` + UCSC Kent integrates seamlessly with `.out` composite workflows.

<Tabs>
<TabItem value="python" label="Python (pysam + pyBigWig — Recommended)" default>

Running a short Python script inside **`oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6`** (which includes Python `3.11`, `pysam`, and `pyBigWig`) writes CPM-normalized **paired-end fragment midpoint** or **full fragment coverage** BigWig files directly from BAM with no intermediate `bedGraph`:

```bash
apptainer pull deeptools_3.5.6.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6
```

Save as `chipseq_bam_to_bw.py`:

```python
#!/usr/bin/env python3
"""Convert a paired-end ChIP-seq BAM into a CPM-normalized BigWig directly."""
import sys
import numpy as np
import pysam
import pyBigWig

bam_path, out_bw, mode = sys.argv[1], sys.argv[2], sys.argv[3]  # mode: midpoint | coverage
min_mapq = 20
max_frag = 600

bam = pysam.AlignmentFile(bam_path, "rb")
chroms = [(r, l) for r, l in zip(bam.references, bam.lengths)]

# Pass 1: count valid proper-pair fragments for CPM normalization
n_frags = 0
for read in bam.fetch(until_eof=True):
    if (
        read.is_unmapped or read.is_secondary or read.is_supplementary
        or read.is_duplicate or not read.is_proper_pair or not read.is_read1
        or read.mapping_quality < min_mapq
    ):
        continue
    tlen = abs(read.template_length)
    if 0 < tlen <= max_frag:
        n_frags += 1

scale = 1_000_000.0 / max(n_frags, 1)
print(f"Valid fragments: {n_frags:,} (CPM factor: {scale:.6f})")

bw = pyBigWig.open(out_bw, "w")
bw.addHeader(chroms)

# Pass 2: stream chromosome by chromosome to keep RAM bounded
for chrom, length in chroms:
    arr = np.zeros(length, dtype=np.float32)
    for read in bam.fetch(chrom):
        if (
            read.is_unmapped or read.is_secondary or read.is_supplementary
            or read.is_duplicate or not read.is_proper_pair or not read.is_read1
            or read.mapping_quality < min_mapq
        ):
            continue
        tlen = abs(read.template_length)
        if not (0 < tlen <= max_frag):
            continue
        start = min(read.reference_start, read.next_reference_start)
        end = min(start + tlen, length)
        if mode == "midpoint":
            mid = (start + end) // 2
            if 0 <= mid < length:
                arr[mid] += 1.0
        else:
            arr[max(start, 0):end] += 1.0

    nz = np.flatnonzero(arr)
    if nz.size == 0:
        continue
    # Run-length encode adjacent identical values to keep BigWig files compact
    scaled = (arr * scale).astype(np.float64)
    changes = np.flatnonzero(np.diff(scaled) != 0) + 1
    starts = np.concatenate(([0], changes))
    ends = np.concatenate((changes, [length]))
    vals = scaled[starts]
    keep = vals > 0
    if np.any(keep):
        bw.addEntries(
            [chrom] * int(np.sum(keep)),
            starts[keep].tolist(),
            ends=ends[keep].tolist(),
            values=vals[keep].tolist(),
        )

bw.close()
bam.close()
```

Execute inside `deeptools_3.5.6.sif`:

```bash
mkdir -p tracks
# Full fragment coverage (best for histone marks / broad domains)
apptainer exec deeptools_3.5.6.sif \
  python3 chipseq_bam_to_bw.py bam/ip_filtered.bam tracks/ip_fragcov_CPM.bw coverage

# Exact fragment midpoints (best for sharp TF ChIP-seq summits)
apptainer exec deeptools_3.5.6.sif \
  python3 chipseq_bam_to_bw.py bam/ip_filtered.bam tracks/ip_midpoint_CPM.bw midpoint
```

</TabItem>
<TabItem value="deeptools" label="deepTools (bamCoverage / bamCompare)">

Using **`oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6`**:

```bash
mkdir -p tracks logs

# 1. Centered fragment CPM BigWig (narrow TF / promoter histone peaks)
apptainer exec deeptools_3.5.6.sif bamCoverage \
  -b bam/ip_filtered.bam \
  -o tracks/ip_center_CPM.bw \
  --outFileFormat bigwig \
  --binSize 1 \
  --minMappingQuality 1 \
  --centerReads \
  --normalizeUsing CPM > logs/ip_coverage.log 2>&1

# 2. Broad histone mark coverage (larger bin + gentle smoothing keeps file small)
apptainer exec deeptools_3.5.6.sif bamCoverage \
  -b bam/h3k27me3_rep1.bam \
  -o tracks/h3k27me3_CPM.bw \
  --outFileFormat bigwig \
  --binSize 25 \
  --extendReads \
  --smoothLength 75 \
  --normalizeUsing CPM > logs/h3k27me3_coverage.log 2>&1

# 3. Input-normalized log2(IP / Input) track for visual background check
apptainer exec deeptools_3.5.6.sif bamCompare \
  -b1 bam/ip_filtered.bam \
  -b2 bam/input_filtered.bam \
  -o tracks/ip_vs_input_log2.bw \
  --operation log2 \
  --binSize 20 \
  --scaleFactorsMethod readCount \
  --extendReads > logs/ip_bamcompare.log 2>&1
```

</TabItem>
<TabItem value="sm_kent" label="ScriptManager + UCSC Kent">

Use **`scriptmanager_samtools:1.3`** and **`ucsc_kent_toolkit:1.0`** if you prefer ScriptManager's coordinate/track tooling:

```bash
apptainer pull scriptmanager_samtools_1.3.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3
apptainer pull ucsc_kent_toolkit_1.0.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/ucsc_kent_toolkit:1.0

# Export midpoint bedGraph via ScriptManager, sort, and convert to BigWig
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager bam-format-converter bam-to-bedgraph \
    -m -o tracks/ip_midpoint bam/ip_filtered.bam

LC_ALL=C sort -k1,1 -k2,2n tracks/ip_midpoint_combined.bedgraph > tracks/ip_midpoint.sorted.bedGraph

apptainer exec ucsc_kent_toolkit_1.0.sif \
  bedGraphToBigWig tracks/ip_midpoint.sorted.bedGraph ref/genome.chrom.sizes \
    tracks/ip_midpoint.bw
```

</TabItem>
</Tabs>

---

## Part 2: Reference-Point Heatmaps & Composite Profiles

Aggregate ChIP-seq signal around **called peak summits** (to evaluate peak quality and cofactor overlap) or **TSSs / gene bodies** (to inspect promoter vs. elongation distributions).

<Tabs>
<TabItem value="sm_genoplotter" label="ScriptManager + GenoPlotter (.out — Recommended)" default>

<DownloadScriptManager />

Run **`tag-pileup`** inside `scriptmanager_samtools_1.3.sif` using `--midpoint` (unstranded fragment centers), normalize by **Total-Tag RPM** (`scaling-factor -t`) or **NCIS** (`scaling-factor -n -c bam/input_filtered.bam`), and generate both `.cdt` heatmaps and `.out` composite tables for **`CEGRcode/GenoPlotter`**:

```bash
mkdir -p pileups

# 1. Expand 1-bp peak summits or TSSs to +/-1000 bp (2000 bp total)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager coordinate-manipulation expand-bed \
    -c 2000 peaks/tf_rep1_summits.bed -o pileups/summits_2kb.bed

# 2. Pile up paired-end fragment midpoints (combined unstranded trace)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis tag-pileup \
    --midpoint --combined --cpu 4 -s 10 \
    -o pileups/tf_rep1_midpoint_composite.out \
    -M pileups/tf_rep1_midpoint_matrix \
    pileups/summits_2kb.bed bam/ip_filtered.bam

# 3. Compute Total-Tag RPM factor (or swap -t for -n -c bam/input_filtered.bam for NCIS)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis scaling-factor \
    -t bam/ip_filtered.bam -o pileups/tf_rep1_scale.txt

# 4. Render a high-contrast heatmap PNG from the .cdt matrix
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager figure-generation two-color-heatmap \
    --blue pileups/tf_rep1_midpoint_matrix_combined.cdt \
    -o pileups/tf_rep1_midpoint_heatmap.png
```

</TabItem>
<TabItem value="dt_heatmap" label="deepTools (computeMatrix + plotHeatmap)">

If you already built CPM `.bw` files in Part 1, render stacked heatmaps and average profiles across **multiple replicates or histone marks** in a single panel:

```bash
# Reference-point matrix (+/-2 kb around peak summits or TSSs)
apptainer exec deeptools_3.5.6.sif computeMatrix reference-point \
  --referencePoint center \
  -b 2000 -a 2000 \
  -R peaks/tf_rep1_summits.bed \
  -S tracks/ip_center_CPM.bw tracks/input_center_CPM.bw \
  --skipZeros \
  -o pileups/tf_summits_matrix.gz

# Plot heatmap + summary profile
apptainer exec deeptools_3.5.6.sif plotHeatmap \
  -m pileups/tf_summits_matrix.gz \
  -out pileups/tf_summits_heatmap.pdf \
  --colorMap Blues \
  --whatToShow 'plot, heatmap and colorbar' \
  --samplesLabel "IP (CPM)" "Input (CPM)" \
  --refPointLabel "Summit"
```

For gene-body marks such as **`H3K36me3`** or **`Pol II`**, switch `reference-point` to **`scale-regions`** (`-m 3000 -b 1000 -a 1000`) to stretch variable-length genes onto a common `TSS → TES` axis.

</TabItem>
</Tabs>

---

## Publication Composites in `CEGRcode/GenoPlotter`

Open [**`CEGRcode/GenoPlotter`**](https://github.com/CEGRcode/GenoPlotter) (`local.html`) in your browser and drag in one or more `*_composite.out` files (for example `tf_rep1_midpoint_composite.out`, `tf_rep2_midpoint_composite.out`, and `input_midpoint_composite.out`):

1. **Overlay conditions & controls** on a shared axis to confirm IP signal dwarfs Input background.
2. **Tune sliding-window smoothing** (`10–50 bp` for broad ChIP-seq mounds; smaller for sharp promoters) and opacity without regenerating matrices.
3. **Export vector SVGs** with clean publication axis labels and legends.

---

## Normalization Quick Reference

| Comparison Scenario | Recommended Method | Container / Tool |
| :--- | :--- | :--- |
| **Same antibody, similar signal-to-noise across replicates** | Total-Tag **RPM / CPM** | `deeptools:3.5.6` (`--normalizeUsing CPM`) or `scriptmanager scaling-factor -t` |
| **Different background levels (e.g., drug treatment, partial knockdown)** | **NCIS** background scaling | `scriptmanager_samtools:1.3` (`scaling-factor -n -c input.bam`) |
| **Visualizing true IP enrichment over sonication/CNV bias** | **`log2(IP / Input)`** ratio track | `deeptools:3.5.6` (`bamCompare --operation log2`) |
| **Statistical testing across ≥2 biological replicates** | **`DESeq2` median-of-ratios** | `diff_omics_r:1.0` (`DiffBind` / `csaw`) |

See [Normalization & Replicates](/docs/Workflows/normalization) for full mathematical formulas and diagnostic plots.

---

## Common Pitfalls

1. **Using `Read 1 5'` encoding on ChIP-seq:** Plotting raw `5'` ends splits a single TF mound into two offset waves (offset by half a fragment length on `+` and `−` strands). Always use **fragment midpoint** (`--midpoint` / `--centerReads`) or full fragment coverage.
2. **Forgetting to scale tracks before comparing libraries:** Raw tag counts reflect sequencing depth, not occupancy—always compare CPM/RPM, `NCIS`, or `log2(IP/Input)`.
3. **Over-smoothing sharp promoter marks (`H3K4me3`):** A large `--smoothLength 500` blurs the classic bimodal `-1` / `+1` nucleosome peaks flanking the promoter NFR.
4. **Inconsistent chromosome names (`chr1` vs `1`):** `bedGraphToBigWig` and `computeMatrix` silently skip chromosomes whose names differ between your BAM, BED, and `chrom.sizes`.

---

## Reproducibility

| Component | Exact URI / Source | Notes |
| :--- | :--- | :--- |
| **Track & Heatmap Container** | `oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6` | Includes `deepTools 3.5.6`, `python 3.11`, `pysam`, `pyBigWig` |
| **Pileup Container** | `oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3` | Bundles `ScriptManager 0.15`, `samtools 1.21`, `htslib 1.21` |
| **BigWig Conversion** | `oras://ghcr.io/epigenomicscode/egc-containers/ucsc_kent_toolkit:1.0` | UCSC Kent `v502` (`bedGraphToBigWig`) |
| **Composite Plotting** | [`CEGRcode/GenoPlotter`](https://github.com/CEGRcode/GenoPlotter) | Direct drag-and-drop for `*_composite.out` curves (`local.html`) |
| **Interactive Companion** | [Interactive Workbench](/workbench) | Explore real YEP Reb1 ChIP-exo `12141` / `12467` footprints vs. fragment midpoints |

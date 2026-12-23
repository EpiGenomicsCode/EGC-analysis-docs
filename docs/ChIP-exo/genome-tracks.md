---
sidebar_label: "Genome tracks (bigWig)"
sidebar_position: 4
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';
import DownloadScriptManager from '../DocComponents/DownloadScriptManager.md';

# ChIP-exo Genome Tracks (`bigWig`)

Unlike fragment-centered ChIP-seq or ATAC-seq coverage, **ChIP-exo** genome browser tracks must preserve **strand polarity** and **single-base-pair `5'` Read 1 resolution**. Stretching reads across entire fragments erases the razor-sharp $\lambda$-exonuclease crosslinking walls bracketing transcription factor motifs.

This guide compares three ways to turn YEP Reb1 BAMs (**`12141_filtered.bam`**, **`12467_filtered.bam`**) into strand-separated CPM/RPM-normalized `bigWig` tracks using **`EGC-containers`**.

<div className="doc-btn-row">
  <Link className="button button--primary" to="/workbench">Inspect Real 12141/12467 Tracks in Browser</Link>
  <Link className="button button--secondary" to="/docs/ChIP-exo/pileup">Back to Tag Pileups &amp; Heatmaps</Link>
</div>

---

## Choosing a `bigWig` Generation Method

| Approach | Container (`EGC-containers`) | Best For | Intermediate Files |
| :--- | :--- | :--- | :--- |
| **1. Direct Python (`pysam` + `pyBigWig`)** *(Recommended)* | `deeptools:3.5.6` (`python=3.11`, `pysam`, `pyBigWig`, `numpy` included) | Exact `1-bp` `5'` Read 1 (or Tn5 / midpoint) tracks without external `.bedGraph` conversion | **None** (BAM → `.bw` directly) |
| **2. `deepTools bamCoverage`** | `deeptools:3.5.6` | Standard cluster arrays via UB CCR Slurm (`--samFlagInclude` + `--Offset 1`) | **None** |
| **3. `ScriptManager` + UCSC Kent** | `scriptmanager_samtools:1.3` + `ucsc_kent_toolkit:1.0` | ScriptManager GUI users or `EGC-genetrack --bedgraph` peak-envelope overlays | `.bedGraph` + `.chrom.sizes` |

---

## Step-by-Step Track Generation

<Tabs>
<TabItem value="python" label="Recommended: Direct Python (pysam + pyBigWig)" default>

Because **`oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6`** already includes **`python=3.11`**, **`pysam`**, **`pyBigWig`**, and **`numpy`**, you can stream an indexed `.bam` directly into CPM-normalized Forward (`+`) and Reverse (`-`) `1-bp` `bigWig` tracks in one pass—zero temporary `.scidx` or `.bedGraph` files required.

Save the script as `bam_to_stranded_bw.py`:

```python
#!/usr/bin/env python3
"""Convert a sorted, indexed ChIP-exo BAM into CPM-normalized 5' Read 1 stranded bigWigs."""
import argparse
import numpy as np
import pyBigWig
import pysam


def write_track(bw_path, header, counts_by_chrom, scale):
    with pyBigWig.open(bw_path, "w") as bw:
        bw.addHeader(header)
        for chrom, _length in header:
            arr = counts_by_chrom[chrom]
            nz = np.flatnonzero(arr)
            if len(nz) == 0:
                continue
            bw.addEntries(
                [chrom] * len(nz),
                nz.tolist(),
                ends=(nz + 1).tolist(),
                values=(arr[nz] * scale).astype(float).tolist(),
            )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("bam", help="Sorted, indexed input BAM")
    ap.add_argument("out_prefix", help="Output prefix for _forward.bw and _reverse.bw")
    ap.add_argument("--mode", choices=["fiveprime", "tn5", "midpoint"], default="fiveprime")
    ap.add_argument("--min-mapq", type=int, default=1)
    ap.add_argument("--keep-duplicates", action="store_true")
    args = ap.parse_args()

    with pysam.AlignmentFile(args.bam, "rb") as bam:
        header = [(ref, length) for ref, length in zip(bam.references, bam.lengths)]
        fwd = {c: np.zeros(n, dtype=np.float64) for c, n in header}
        rev = {c: np.zeros(n, dtype=np.float64) for c, n in header}
        total = 0

        for read in bam.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if not args.keep_duplicates and read.is_duplicate:
                continue
            if read.mapping_quality < args.min_mapq:
                continue

            chrom = read.reference_name
            chrom_len = len(fwd[chrom])

            if args.mode in ("fiveprime", "tn5"):
                if read.is_paired and not read.is_read1:
                    continue
                if not read.is_reverse:
                    pos = read.reference_start + (4 if args.mode == "tn5" else 0)
                    if 0 <= pos < chrom_len:
                        fwd[chrom][pos] += 1.0
                        total += 1
                else:
                    if read.reference_end is None:
                        continue
                    pos = (read.reference_end - 1) - (5 if args.mode == "tn5" else 0)
                    if 0 <= pos < chrom_len:
                        rev[chrom][pos] += 1.0
                        total += 1
            else:
                if not (read.is_paired and read.is_read1 and read.is_proper_pair):
                    continue
                tlen = abs(read.template_length)
                if tlen == 0:
                    continue
                start = read.reference_start if not read.is_reverse else (read.reference_end - tlen)
                mid = start + tlen // 2
                if 0 <= mid < chrom_len:
                    fwd[chrom][mid] += 1.0
                    total += 1

    scale = 1_000_000.0 / total if total > 0 else 1.0
    write_track(f"{args.out_prefix}_forward.bw", header, fwd, scale)
    write_track(f"{args.out_prefix}_reverse.bw", header, rev, scale)
    print(f"Wrote {args.out_prefix}_{{forward,reverse}}.bw ({total:,} counted tags, CPM scale={scale:.6f})")


if __name__ == "__main__":
    main()
```

Execute directly inside `deeptools_3.5.6.sif`:

```bash
apptainer pull deeptools_3.5.6.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6

apptainer exec deeptools_3.5.6.sif \
  python3 bam_to_stranded_bw.py 12141_filtered.bam results/12141_R1_5p
```

:::tip Reusing This Script for ATAC-seq or MNase-seq
Reusing the same script with `--mode tn5` applies the ATAC-seq `+4 / -5` transposase offset, while `--mode midpoint` writes centered paired-end fragment midpoints (useful for MNase-seq or comparing fragment density against Read 1 `5'` exonuclease walls in IGV).
:::

</TabItem>
<TabItem value="deeptools" label="deepTools bamCoverage (UB CCR Slurm)">

For standard `deepTools` pipelines on **UB CCR (`ub-hpc`)**, **`bamCoverage`** filters Read 1 Forward (`--samFlagInclude 64 --samFlagExclude 16`), Read 1 Reverse (`--samFlagInclude 80`), and selects only the `5'` edge via **`--Offset 1`**:

```bash
#!/bin/bash -l
#SBATCH --job-name=egc_deeptools_bw
#SBATCH --cluster=ub-hpc
#SBATCH --partition=general-compute
#SBATCH --qos=general-compute
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

set -euo pipefail

GROUP="your_group"
PROJECT_DIR="/projects/academic/${GROUP}"
SIF="${PROJECT_DIR}/containers/deeptools_3.5.6.sif"

INPUT_BAM="${PROJECT_DIR}/results/sample1/12141_filtered.bam"
OUT_DIR="${PROJECT_DIR}/results/sample1/bigwig"
SAMPLE="12141"

export APPTAINER_CACHEDIR="${SLURMTMPDIR}"
export APPTAINER_TMPDIR="${SLURMTMPDIR}"
mkdir -p "${OUT_DIR}"

THREADS="${SLURM_CPUS_PER_TASK:-8}"

# Stage indexed BAM to fast node-local scratch ($SLURMTMPDIR)
cp "${INPUT_BAM}" "${INPUT_BAM}.bai" "${SLURMTMPDIR}/"
LOCAL_BAM="${SLURMTMPDIR}/$(basename "${INPUT_BAM}")"

# Read 1 Forward (+) 5' tags, CPM-normalized
apptainer exec \
  --bind "${PROJECT_DIR},${SLURMTMPDIR}" \
  "${SIF}" \
  bamCoverage \
    -p "${THREADS}" \
    -b "${LOCAL_BAM}" \
    -o "${OUT_DIR}/${SAMPLE}_forward.bw" \
    --outFileFormat bigwig \
    --binSize 1 \
    --minMappingQuality 1 \
    --samFlagInclude 64 \
    --samFlagExclude 16 \
    --Offset 1 \
    --smoothLength 10 \
    --normalizeUsing CPM

# Read 1 Reverse (-) 5' tags, CPM-normalized
apptainer exec \
  --bind "${PROJECT_DIR},${SLURMTMPDIR}" \
  "${SIF}" \
  bamCoverage \
    -p "${THREADS}" \
    -b "${LOCAL_BAM}" \
    -o "${OUT_DIR}/${SAMPLE}_reverse.bw" \
    --outFileFormat bigwig \
    --binSize 1 \
    --minMappingQuality 1 \
    --samFlagInclude 80 \
    --Offset 1 \
    --smoothLength 10 \
    --normalizeUsing CPM
```

- Set `--smoothLength 1` (or omit `--smoothLength`) if you want raw unsmoothed `1-bp` exonuclease spikes instead of a `10-bp` smoothed browser profile.
- For **single-end** ChIP-exo BAMs (where `FLAG 64` / Read 1 paired bits are absent), replace `--samFlagInclude 64 --samFlagExclude 16` with `--samFlagExclude 16`, and `--samFlagInclude 80` with `--samFlagInclude 16`.

</TabItem>
<TabItem value="sm_kent" label="ScriptManager + UCSC Kent / EGC-genetrack --bedgraph">

If your workflow already exports sorted `.bedGraph` coverage tracks (for example via `bedtools genomecov -5 -bg -strand +`, `ScriptManager`, or `genetrack --bedgraph`), convert them into compressed indexed `.bw` tracks using **`scriptmanager_samtools:1.3`** + **`ucsc_kent_toolkit:1.0`** (`v502` `bedGraphToBigWig`):

<DownloadScriptManager />

```bash
# 1. Generate sacCer3.chrom.sizes from BAM header (scriptmanager_samtools:1.3)
apptainer exec \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3 \
  samtools idxstats 12141_filtered.bam \
  | awk '$1 != "*" {print $1"\t"$2}' > sacCer3.chrom.sizes

# 2. Extract 1-bp 5' strand bedGraph tracks (bedtools:2.31.1)
apptainer exec \
  oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1 \
  bedtools genomecov -ibam 12141_filtered.bam -5 -bg -strand + \
  | LC_ALL=C sort -k1,1 -k2,2n > 12141_fwd.bedGraph

apptainer exec \
  oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1 \
  bedtools genomecov -ibam 12141_filtered.bam -5 -bg -strand - \
  | LC_ALL=C sort -k1,1 -k2,2n > 12141_rev.bedGraph

# 3. Convert sorted bedGraph -> bigWig (ucsc_kent_toolkit:1.0)
apptainer exec \
  oras://ghcr.io/epigenomicscode/egc-containers/ucsc_kent_toolkit:1.0 \
  bedGraphToBigWig 12141_fwd.bedGraph sacCer3.chrom.sizes 12141_fwd.bw

apptainer exec \
  oras://ghcr.io/epigenomicscode/egc-containers/ucsc_kent_toolkit:1.0 \
  bedGraphToBigWig 12141_rev.bedGraph sacCer3.chrom.sizes 12141_rev.bw
```

You can also pass **`--bedgraph`** directly to `genetrack` inside [`peak_calling_toolkit:1.0`](https://github.com/EpiGenomicsCode/EGC-containers) (`apptainer exec peak_calling_toolkit_1.0.sif genetrack -s 5 -e 20 -F 1 --bedgraph 12141_filtered.bam`) to write Gaussian-smoothed Watson and Crick `.bedGraph` envelopes alongside your `.gff` peak calls, then convert them with `bedGraphToBigWig` above.

</TabItem>
</Tabs>

---

## IGV Visualization Checklist

1. Load **`12141_R1_5p_forward.bw`** (Blue `#0000ff`) and **`12141_R1_5p_reverse.bw`** (Red `#ff0000`) alongside **`cwpair_rep1/S_rep1_12141.gff`** (`EGC-genetrack` + `CWPair` calls) and **`12141_TSS_Bound.bed`** on genome **`sacCer3`**.
2. Right-click both `.bw` tracks and select **Group Autoscale** whenever comparing CPM-normalized Replicate 1 (`12141`) against Replicate 2 (`12467`) so the Y-axis stays identical across tracks.
3. Navigate directly to **`chr12:40,200-40,950`** (`chr12_divergent`) or **`chr3:178,700-179,550`** (`chr3_tandem`) to match the exact real YEP tracks embedded in the [Multi-Omic Analysis Integration](/docs/CrossAssay/) browser.

---

## Reproducibility

| Component | Exact Image / Source | Notes |
| :--- | :--- | :--- |
| **Python (`pysam`/`pyBigWig`) &amp; `deepTools`** | `oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6` | Includes `deepTools 3.5.6`, `python 3.11`, `pysam`, `pyBigWig`, `numpy`. |
| **UCSC Track Utilities** | `oras://ghcr.io/epigenomicscode/egc-containers/ucsc_kent_toolkit:1.0` | UCSC Kent `v502` (`bedGraphToBigWig`, `bigWigToBedGraph`). |
| **Intervals &amp; BAM Utilities** | `bedtools:2.31.1` &amp; `scriptmanager_samtools:1.3` | Bundles `bedtools 2.31.1`, `ScriptManager 0.15`, `samtools 1.21`. |
| **Companion Smoothed Envelope Option** | `oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0` | Bundles `EGC-genetrack 3.0.0` (`genetrack --bedgraph`) alongside `ucsc-bedgraphtobigwig`. |

---
sidebar_label: "Genome tracks (BigWig)"
sidebar_position: 3
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';

# ATAC-seq Genome Browser Tracks (BigWig)

ATAC-seq browser tracks should always be generated from **nuclear, deduplicated, properly paired BAMs** (`bam/atac_nuclear.bam` — see [Fragment QC &amp; Pileups](/docs/ATAC-seq/pileup) Step 1). Depending on your biological question, pick one of two BigWig encodings:

- **Tn5-shifted `5'` cut-site track (`+4 bp` on `+` strand, `−5 bp` on `−` strand, `1-bp` bins)**: Exact transposase insertion resolution for inspecting TF footprints around motifs and narrow promoter accessibility boundaries.
- **Fragment-midpoint / NFR coverage track (`--centerReads` or `≤100 bp` subset)**: Smooth, clean chromatin accessibility hills for locus-level comparisons (`10–100 kb` windows) in IGV or UCSC Genome Browser.

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/ATAC-seq/pileup">Previous: Fragment QC &amp; Pileups</Link>
  <Link className="button button--secondary" to="/docs/Workflows/normalization">Normalization Guide</Link>
</div>

---

## Generating CPM-Normalized ATAC-seq BigWigs

<Tabs>
<TabItem value="python" label="Python (pysam + pyBigWig — Recommended)" default>

Running **`pysam` + `pyBigWig`** directly inside **`oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6`** avoids writing shifted temporary BAMs or gigantic `bedGraph` files, and handles both **exact `+4 / −5 bp` Tn5 cut sites** and **fragment midpoints** in a single pass per chromosome.

```bash
apptainer pull deeptools_3.5.6.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6
```

Save as `atac_bam_to_bw.py`:

```python
#!/usr/bin/env python3
"""Create CPM-normalized ATAC-seq BigWig tracks directly from a nuclear BAM.
Modes:
  tn5_cuts  -> 1-bp Tn5-shifted 5' cleavage sites (+4 on +, -5 on -) from both mates
  midpoint  -> 1-bp fragment centers (optionally restricted to <= max_insert bp)
"""
import sys
import numpy as np
import pysam
import pyBigWig

bam_path, out_bw, mode = sys.argv[1], sys.argv[2], sys.argv[3]
max_insert = int(sys.argv[4]) if len(sys.argv) > 4 else 1000
min_mapq = 20

bam = pysam.AlignmentFile(bam_path, "rb")
chroms = [(r, l) for r, l in zip(bam.references, bam.lengths)]

# Pass 1: count valid nuclear fragments for CPM scaling (1 fragment = 2 Tn5 cuts)
n_frags = 0
for r in bam.fetch(until_eof=True):
    if (
        r.is_unmapped or r.is_secondary or r.is_supplementary
        or r.is_duplicate or not r.is_proper_pair or not r.is_read1
        or r.mapping_quality < min_mapq
    ):
        continue
    if 0 < abs(r.template_length) <= 2000:
        n_frags += 1

scale = 1_000_000.0 / max(n_frags, 1)
print(f"Parent nuclear fragments: {n_frags:,} (CPM scale: {scale:.6f})")

bw = pyBigWig.open(out_bw, "w")
bw.addHeader(chroms)

# Pass 2: stream chromosome by chromosome
for chrom, length in chroms:
    arr = np.zeros(length, dtype=np.float32)
    for r in bam.fetch(chrom):
        if (
            r.is_unmapped or r.is_secondary or r.is_supplementary
            or r.is_duplicate or not r.is_proper_pair
            or r.mapping_quality < min_mapq
        ):
            continue
        tlen = abs(r.template_length)
        if not (0 < tlen <= max_insert):
            continue
        if mode == "tn5_cuts":
            # Count BOTH mates' Tn5-shifted 5' cleavage positions
            if r.is_reverse:
                pos = r.reference_end - 1 - 5  # -5 bp from 5' end on reverse strand
            else:
                pos = r.reference_start + 4    # +4 bp from 5' end on forward strand
            if 0 <= pos < length:
                arr[pos] += 1.0
        elif mode == "midpoint" and r.is_read1:
            start = min(r.reference_start, r.next_reference_start)
            mid = start + tlen // 2
            if 0 <= mid < length:
                arr[mid] += 1.0

    nz = np.flatnonzero(arr)
    if nz.size == 0:
        continue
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

Run inside `deeptools_3.5.6.sif`:

```bash
mkdir -p tracks

# 1. Exact Tn5-shifted 5' cut-site track (all fragments <= 1000 bp)
apptainer exec deeptools_3.5.6.sif \
  python3 atac_bam_to_bw.py bam/atac_nuclear.bam tracks/atac_tn5cuts_CPM.bw tn5_cuts 1000

# 2. NFR (<= 100 bp) fragment-midpoint track scaled by total nuclear fragments
apptainer exec deeptools_3.5.6.sif \
  python3 atac_bam_to_bw.py bam/atac_nuclear.bam tracks/atac_nfr_midpoint_CPM.bw midpoint 100

# 3. Broad mono-nucleosome check (replace filter or keep 1-bp midpoints)
apptainer exec deeptools_3.5.6.sif \
  python3 atac_bam_to_bw.py bam/atac_mono.bam tracks/atac_mono_midpoint_CPM.bw midpoint 300
```

:::note Check the `atac_mono.bam` scaling factor!
In example #3 above, passing `bam/atac_mono.bam` scales by `atac_mono.bam`'s own fragment count—fine for viewing nucleosome positions alone, but if you want quantitative NFR-vs-mono heights inside the same sample, compute `n_frags` from `bam/atac_nuclear.bam` as done inside ScriptManager.
:::

</TabItem>
<TabItem value="deeptools" label="deepTools (bamCoverage / alignmentSieve)">

Using **`oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6`**:

```bash
mkdir -p tracks logs

# Option A: Midpoint-centered ATAC-seq accessibility BigWig (exact EGC-containers recipe)
apptainer exec deeptools_3.5.6.sif bamCoverage \
  -b bam/atac_nuclear.bam \
  -o tracks/atac_center_CPM.bw \
  --outFileFormat bigwig \
  --binSize 1 \
  --minMappingQuality 1 \
  --centerReads \
  --normalizeUsing CPM > logs/atac_center_coverage.log 2>&1

# Option B: Tn5-shifted (+4 / -5 bp) 1-bp cut-site BigWig via alignmentSieve + bamCoverage
apptainer exec deeptools_3.5.6.sif alignmentSieve \
  -b bam/atac_nuclear.bam \
  -o bam/atac_shifted.bam \
  --ATACshift \
  --numberOfProcessors 6

apptainer exec deeptools_3.5.6.sif samtools index bam/atac_shifted.bam 2>/dev/null || \
  apptainer exec aligner_toolkit_1.1.sif samtools index -@ 4 bam/atac_shifted.bam

apptainer exec deeptools_3.5.6.sif bamCoverage \
  -b bam/atac_shifted.bam \
  -o tracks/atac_shifted_cuts_CPM.bw \
  --outFileFormat bigwig \
  --binSize 1 \
  --Offset 1 \
  --normalizeUsing CPM > logs/atac_shifted_coverage.log 2>&1
```

</TabItem>
<TabItem value="sm_kent" label="ScriptManager + UCSC Kent">

Using **`scriptmanager_samtools:1.3`** and **`ucsc_kent_toolkit:1.0`**:

```bash
apptainer pull scriptmanager_samtools_1.3.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3
apptainer pull ucsc_kent_toolkit_1.0.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/ucsc_kent_toolkit:1.0

# Export fragment-midpoint bedGraph from the NFR subset, sort, and convert to BigWig
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager bam-format-converter bam-to-bedgraph \
    -m -o tracks/atac_nfr_midpoint bam/atac_nfr.bam

LC_ALL=C sort -k1,1 -k2,2n tracks/atac_nfr_midpoint_combined.bedgraph \
  > tracks/atac_nfr_midpoint.sorted.bedGraph

apptainer exec ucsc_kent_toolkit_1.0.sif \
  bedGraphToBigWig tracks/atac_nfr_midpoint.sorted.bedGraph ref/genome.chrom.sizes \
    tracks/atac_nfr_midpoint.bw
```

</TabItem>
</Tabs>

---

## Loading & Interpreting Tracks in IGV

1. Load your genome build (e.g., `hg38`, `mm10`, or `sacCer3`) plus gene annotations in [IGV](https://igv.org/).
2. Drag in `atac_tn5cuts_CPM.bw`, `atac_nfr_midpoint_CPM.bw`, and `atac_mono_midpoint_CPM.bw` together.
3. Select the replicate tracks of the same track type → right-click → **Group Autoscale** so Y-axes stay directly comparable across conditions.
4. **Zoom to a housekeeping promoter** (e.g., *GAPDH* or *ACTB* in human; *ACT1* in yeast): you should see a towering NFR peak directly at the annotated TSS flanked immediately downstream by a rhythmic mono-nucleosome bump (`+1` nucleosome).
5. **Zoom tightly (`50–100 bp`) to a CTCF motif**: in `atac_tn5cuts_CPM.bw`, healthy high-depth libraries often display a crisp V-shaped dip right over the bound core flanked by tall Tn5 insertion walls.

---

## Common Pitfalls

1. **Keeping `chrM` in the BAM during `bamCoverage --normalizeUsing CPM`:** Mitochondrial reads soak up a large denominator slice and make every nuclear promoter look artificially weak.
2. **Omitting `--Offset 1` after `alignmentSieve --ATACshift`:** Without `--Offset 1`, `bamCoverage` paints the entire read length (`50–150 bp`) instead of the exact `1-bp` Tn5 cleavage site, erasing TF footprints.
3. **Forgetting to run `samtools index` after `alignmentSieve`:** `bamCoverage` requires a matching `.bai` index next to `bam/atac_shifted.bam`.
4. **Comparing raw unnormalized tracks between `5M` and `50M` read samples:** Always use **CPM / RPM** (or `DESeq2` size factors for differential testing; see [Normalization &amp; Replicates](/docs/Workflows/normalization)).

---

## Reproducibility

| Component | Exact URI / Version | Notes |
| :--- | :--- | :--- |
| **Direct Python & `deepTools`** | `oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6` | `deepTools 3.5.6`, `python 3.11`, `pysam`, `pyBigWig` |
| **BAM Indexing & Filtering** | `oras://ghcr.io/epigenomicscode/egc-containers/aligner_toolkit:1.1` | `samtools 1.21`, `picard 3.1.1` |
| **Alternative BedGraph Converter** | `oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3` | `ScriptManager 0.15`, `samtools 1.21` |
| **BigWig Compression** | `oras://ghcr.io/epigenomicscode/egc-containers/ucsc_kent_toolkit:1.0` | UCSC Kent `v502` (`bedGraphToBigWig`) |
| **Normalization Strategy** | Total-Tag **CPM** on nuclear deduplicated reads (no `chrM`; see [Normalization](/docs/Workflows/normalization)) | Record container commit-pinned tags in manuscripts |

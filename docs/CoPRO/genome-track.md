---
sidebar_label: "Genome tracks (BigWig)"
sidebar_position: 3
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';

# CoPRO / PRO-cap / PRO-seq Genome Browser Tracks (BigWig)

Nascent RNA browser tracks have **two mandatory requirements** to be biologically readable in IGV or UCSC Genome Browser:

1. **Exact `1-bp` end encoding**: Never paint the full read length across the genome—record **only the `1-bp` `RNA 5'` TSS end** (capped initiation) and **only the `1-bp` `RNA 3'` Pol II active site** (pausing / elongation).
2. **Signed stranded tracks (`+` positive, `−` negative)**: Store sense (`+`-strand transcription) as **positive CPM** and antisense (`−`-strand transcription) as **negative CPM**. In IGV, divergent promoters and bidirectional enhancers immediately appear as crisp **upward/downward mirror images**!

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/CoPRO/pileup">Previous: Pileups &amp; Pausing Index</Link>
  <Link className="button button--secondary" to="/docs/Workflows/normalization">Normalization Guide</Link>
</div>

---

## Generating Exact `1-bp` Signed Nascent RNA BigWigs

<Tabs>
<TabItem value="python" label="Python (pysam + pyBigWig — Recommended)" default>

Running **`pysam` + `pyBigWig`** directly inside **`oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6`** produces all four **strand-corrected, signed, CPM-normalized `1-bp` BigWigs** (`5'_plus`, `5'_minus`, `3'_plus`, `3'_minus`) directly from BAM in a single chromosome-by-chromosome pass—with **zero** intermediate `bedGraph` files!

```bash
apptainer pull deeptools_3.5.6.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6
```

Save as `copro_bam_to_bw.py` (set `r1_is_3p_revcomp = True` for standard CoPRO / TruSeq PRO-seq; set `False` if your library puts RNA `5'` on Read 1):

```python
#!/usr/bin/env python3
"""Generate 4 signed, strand-corrected, 1-bp CPM BigWigs from a CoPRO BAM:
  <prefix>_5p_plus.bw,  <prefix>_5p_minus.bw   (RNA 5' TSS initiation)
  <prefix>_3p_plus.bw,  <prefix>_3p_minus.bw   (RNA 3' Pol II active site)
Assumes standard CoPRO orientation: R1 = reverse-complement of RNA 3' end;
                                    R2 = sense strand of RNA 5' end.
"""
import sys
import numpy as np
import pysam
import pyBigWig

bam_path, out_prefix = sys.argv[1], sys.argv[2]
min_mapq = 20

bam = pysam.AlignmentFile(bam_path, "rb")
chroms = [(r, l) for r, l in zip(bam.references, bam.lengths)]

# Pass 1: count valid proper-pair nascent RNA molecules (R1 once per pair)
n_mols = 0
for r in bam.fetch(until_eof=True):
    if (
        r.is_unmapped or r.is_secondary or r.is_supplementary
        or not r.is_proper_pair or not r.is_read1
        or r.mapping_quality < min_mapq
    ):
        continue
    n_mols += 1

scale = 1_000_000.0 / max(n_mols, 1)
print(f"Valid nascent RNA pairs: {n_mols:,} (CPM factor: {scale:.6f})")

def write_arr(bw, chrom, arr, sign):
    vals = arr * (scale * sign)
    nz = np.flatnonzero(vals)
    if nz.size == 0:
        return
    # Emit compact 1-bp non-zero intervals (run-length encoded)
    changes = np.flatnonzero(np.diff(vals) != 0) + 1
    starts = np.concatenate(([0], changes))
    ends = np.concatenate((changes, [len(vals)]))
    v = vals[starts]
    keep = v != 0.0
    if np.any(keep):
        bw.addEntries(
            [chrom] * int(np.sum(keep)),
            starts[keep].tolist(),
            ends=ends[keep].tolist(),
            values=v[keep].tolist(),
        )

bws = {
    "5p_plus": pyBigWig.open(f"{out_prefix}_5p_plus_CPM.bw", "w"),
    "5p_minus": pyBigWig.open(f"{out_prefix}_5p_minus_CPM.bw", "w"),
    "3p_plus": pyBigWig.open(f"{out_prefix}_3p_plus_CPM.bw", "w"),
    "3p_minus": pyBigWig.open(f"{out_prefix}_3p_minus_CPM.bw", "w"),
}
for bw in bws.values():
    bw.addHeader(chroms)

# Pass 2: stream per chromosome
for chrom, length in chroms:
    a5p = np.zeros(length, dtype=np.float32)
    a5m = np.zeros(length, dtype=np.float32)
    a3p = np.zeros(length, dtype=np.float32)
    a3m = np.zeros(length, dtype=np.float32)

    for r in bam.fetch(chrom):
        if (
            r.is_unmapped or r.is_secondary or r.is_supplementary
            or not r.is_proper_pair or r.mapping_quality < min_mapq
        ):
            continue
        if r.is_read1:
            # R1 5' end = RNA 3' Pol II active site (opposite strand to RNA!)
            pos = (r.reference_end - 1) if r.is_reverse else r.reference_start
            if 0 <= pos < length:
                if r.is_reverse:
                    a3p[pos] += 1.0  # R1 on '-' => nascent RNA on '+'
                else:
                    a3m[pos] += 1.0  # R1 on '+' => nascent RNA on '-'
        elif r.is_read2:
            # R2 5' end = RNA 5' TSS (same strand as RNA!)
            pos = (r.reference_end - 1) if r.is_reverse else r.reference_start
            if 0 <= pos < length:
                if r.is_reverse:
                    a5m[pos] += 1.0  # R2 on '-' => nascent RNA on '-'
                else:
                    a5p[pos] += 1.0  # R2 on '+' => nascent RNA on '+'

    write_arr(bws["5p_plus"], chrom, a5p, +1.0)
    write_arr(bws["5p_minus"], chrom, a5m, -1.0)
    write_arr(bws["3p_plus"], chrom, a3p, +1.0)
    write_arr(bws["3p_minus"], chrom, a3m, -1.0)

for bw in bws.values():
    bw.close()
bam.close()
```

Execute inside `deeptools_3.5.6.sif`:

```bash
mkdir -p tracks
apptainer exec deeptools_3.5.6.sif \
  python3 copro_bam_to_bw.py bam/copro_filtered.bam tracks/copro
```

</TabItem>
<TabItem value="deeptools" label="deepTools (bamCoverage)">

Using **`oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6`** (matching the exact `EGC-containers` stranded `5'` Read 1 recipe, adding `--scaleFactor -1` so `−`-strand RNA points downward in IGV; omit `--smoothLength` so exact `1-bp` pause sites stay sharp!):

```bash
mkdir -p tracks logs

# --- RNA 3' Pol II active site (CoPRO R1 or SE PRO-seq; R1 strand INVERTED!) ---
# R1 aligned '-' (flag 80 = 64+16) => RNA on '+' strand (positive signal)
apptainer exec deeptools_3.5.6.sif bamCoverage \
  -b bam/copro_filtered.bam -o tracks/copro_3p_plus_CPM.bw \
  --outFileFormat bigwig --binSize 1 --minMappingQuality 20 \
  --samFlagInclude 80 --Offset 1 --normalizeUsing CPM \
  > logs/3p_plus.log 2>&1

# R1 aligned '+' (flag 64, exclude 16) => RNA on '-' strand (negative signal!)
apptainer exec deeptools_3.5.6.sif bamCoverage \
  -b bam/copro_filtered.bam -o tracks/copro_3p_minus_CPM.bw \
  --outFileFormat bigwig --binSize 1 --minMappingQuality 20 \
  --samFlagInclude 64 --samFlagExclude 16 --Offset 1 \
  --normalizeUsing CPM --scaleFactor -1 \
  > logs/3p_minus.log 2>&1

# --- RNA 5' TSS (CoPRO R2; same strand as RNA!) ---
# R2 aligned '+' (flag 128, exclude 16) => RNA on '+' strand (positive signal)
apptainer exec deeptools_3.5.6.sif bamCoverage \
  -b bam/copro_filtered.bam -o tracks/copro_5p_plus_CPM.bw \
  --outFileFormat bigwig --binSize 1 --minMappingQuality 20 \
  --samFlagInclude 128 --samFlagExclude 16 --Offset 1 \
  --normalizeUsing CPM > logs/5p_plus.log 2>&1

# R2 aligned '-' (flag 144 = 128+16) => RNA on '-' strand (negative signal!)
apptainer exec deeptools_3.5.6.sif bamCoverage \
  -b bam/copro_filtered.bam -o tracks/copro_5p_minus_CPM.bw \
  --outFileFormat bigwig --binSize 1 --minMappingQuality 20 \
  --samFlagInclude 144 --Offset 1 \
  --normalizeUsing CPM --scaleFactor -1 \
  > logs/5p_minus.log 2>&1
```

*(For **single-end PRO-cap**, Read 1 carries the `5'` TSS—drop `--samFlagInclude` / use `0` and `16`, or use `bamCoverage --filterRNAstrand forward/reverse --Offset 1`!)*

</TabItem>
<TabItem value="sm_kent" label="ScriptManager + UCSC Kent">

Using **`scriptmanager_samtools:1.3`** and **`ucsc_kent_toolkit:1.0`**:

```bash
apptainer pull scriptmanager_samtools_1.3.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3
apptainer pull ucsc_kent_toolkit_1.0.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/ucsc_kent_toolkit:1.0

# Export R2 (RNA 5' TSS) and R1 (RNA 3' Pol II active site) stranded bedGraphs
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager bam-format-converter bam-to-bedgraph \
    -2 -o tracks/copro_5p bam/copro_filtered.bam

apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager bam-format-converter bam-to-bedgraph \
    -1 -o tracks/copro_3p bam/copro_filtered.bam

# Sort each bedGraph and convert to BigWig (remember R1 reverse/forward flip!)
for f in tracks/copro_5p_forward.bedgraph tracks/copro_5p_reverse.bedgraph \
         tracks/copro_3p_forward.bedgraph tracks/copro_3p_reverse.bedgraph; do
  LC_ALL=C sort -k1,1 -k2,2n "${f}" > "${f%.bedgraph}.sorted.bedGraph"
  apptainer exec ucsc_kent_toolkit_1.0.sif \
    bedGraphToBigWig "${f%.bedgraph}.sorted.bedGraph" ref/genome.chrom.sizes \
      "${f%.bedgraph}.bw"
done
```

</TabItem>
</Tabs>

---

## Visualizing Divergent Transcription & Pausing in IGV

1. Load **`copro_5p_plus_CPM.bw`** (e.g., deep blue) and **`copro_5p_minus_CPM.bw`** (red) together, right-click both → **Overlay Tracks** (or display stacked with symmetric `min/max`, e.g., `−10` to `+10`).
2. Load **`copro_3p_plus_CPM.bw`** and **`copro_3p_minus_CPM.bw`** right underneath using a matching paired palette.
3. Jump to a classic bidirectional promoter or active housekeeping gene (e.g., *GAPDH*):
   - **`RNA 5'` track** shows a razor-sharp upward (`+`) peak at the gene's TSS and a smaller downward (`−`) peak `150–250 bp` upstream (**divergent antisense initiation**).
   - **`RNA 3'` track** shows a tall upward (`+`) pause peak **`+25` to `+60 bp`** downstream of the TSS followed by continuous elongation signal across the gene body!

---

## Common Pitfalls

1. **Omitting `--Offset 1` in `bamCoverage`:** Without `--Offset 1`, deepTools paints full read lengths (`35–100 bp`), blurring sharp `1-bp` TSS and Pol II pause sites into broad lumps.
2. **Adding `--smoothLength` when inspecting TSS precision:** Smoothing masks single-nucleotide initiation preference (`CA` / `YR` Initiator motif). Keep `smoothLength` off (`0`) for `1-bp` tracks!
3. **Forgetting `--scaleFactor -1` on the `−` strand:** Displaying both strands as positive makes it hard to tell sense elongation apart from antisense transcription or overlapping convergent genes.
4. **Skipping single-gene strand verification:** Always confirm `+`-strand genes produce positive signal and `−`-strand genes produce negative signal before sharing tracks with collaborators!

---

## Reproducibility

| Component | Exact URI / Version | Notes |
| :--- | :--- | :--- |
| **Direct Python & `deepTools`** | `oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6` | `deepTools 3.5.6`, `python 3.11`, `pysam`, `pyBigWig` |
| **Alternative BedGraph Converter** | `oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3` | `ScriptManager 0.15`, `samtools 1.21` |
| **BigWig Compression** | `oras://ghcr.io/epigenomicscode/egc-containers/ucsc_kent_toolkit:1.0` | UCSC Kent `v502` (`bedGraphToBigWig`) |
| **Normalization Strategy** | Total-Tag **CPM** per nascent RNA molecule (see [Normalization](/docs/Workflows/normalization)) | Record container commit-pinned tags in manuscripts |

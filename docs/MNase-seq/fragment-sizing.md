---
sidebar_label: "Fragment sizing & V-plots"
sidebar_position: 2
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';
import FragmentLengthLab from '@site/src/components/workbench/FragmentLengthLab';

# MNase-seq Fragment Sizing, Partitioning & V-Plots

**Always inspect your paired-end insert-size distribution before calling nucleosome dyads!** If an MNase-seq sample is under-digested (`300 bp` di-nucleosomes dominate), fragment midpoints land in the **linker DNA** between two nucleosomes instead of on a dyad. If it is over-digested (`< 120 bp` fragments dominate), A/T-rich nucleosome ends erode asymmetrically and bias dyad calls.

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/MNase-seq/pileup">Next: Dyad Calling &amp; TSS Phasing</Link>
  <Link className="button button--secondary" to="/docs/Benzonase-seq/phasing">Compare: Benzonase-seq Phasing</Link>
</div>

---

## Step 1: Align, Filter & Compute Insert-Size Histogram (`aligner_toolkit:1.1`)

Paired-end sequencing (`2 × 50` to `2 × 100 bp`) is strongly preferred for MNase-seq so every fragment's exact length (`TLEN`) is measured directly rather than assumed. Use **`oras://ghcr.io/epigenomicscode/egc-containers/aligner_toolkit:1.1`** (`bowtie2 2.5.4`, `samtools 1.21`, `picard 3.1.1`):

```bash
apptainer pull aligner_toolkit_1.1.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/aligner_toolkit:1.1

mkdir -p bam qc logs

apptainer exec aligner_toolkit_1.1.sif bash -c '
  set -euo pipefail
  bowtie2 -p 8 --very-sensitive --no-mixed --no-discordant -X 1000 \
    -x ref/genome_index -1 fastq/mnase_R1.fastq.gz -2 fastq/mnase_R2.fastq.gz \
    2> logs/mnase_bowtie2.log \
    | samtools sort -@ 4 -o bam/mnase_sorted.bam -

  picard MarkDuplicates \
    I=bam/mnase_sorted.bam O=bam/mnase_marked.bam M=qc/mnase_dup_metrics.txt \
    REMOVE_DUPLICATES=false VALIDATION_STRINGENCY=LENIENT

  # Keep properly paired, non-duplicate nuclear fragments with MAPQ >= 20
  samtools view -@ 4 -b -f 2 -F 1804 -q 20 bam/mnase_marked.bam > bam/mnase_filtered.bam
  samtools index -@ 4 bam/mnase_filtered.bam

  # Generate insert-size metrics table + PDF histogram
  picard CollectInsertSizeMetrics \
    I=bam/mnase_filtered.bam \
    O=qc/mnase_insert_metrics.txt \
    H=qc/mnase_insert_histogram.pdf \
    M=0.5
'
```

:::tip Read the histogram first!
A healthy mono-nucleosome titration shows a tall symmetric peak centered at **`145–155 bp`** with smaller flanking shoulders around **`~290–330 bp`** (di-nucleosomes) and **`~60–100 bp`** (sub-nucleosomal footprints / fragile nucleosomes).
:::

---

## Step 2: Partition BAMs by Nucleosome Size Class

### Interactive Fragment-Length Gate Lab

Test insert-size filtering interactively before splitting your BAM files. The lab defaults to the **canonical *S. cerevisiae* MNase-seq / Benzonase-seq nucleosomal digestion ladder** (`250,000` model pairs): a sub-nucleosomal shoulder (`~70 bp`), a sharp dominant **`~147 bp` mononucleosome peak**, a clear **`~305 bp` dinucleosome peak**, and a **`~460 bp` trinucleosome peak**. Switch presets (`Mononucleosome`, `NFR / Sub-nucleosomal`, `Dinucleosome`), change the **Assay** dropdown to compare directly against **real YEP Reb1 `12141_filtered.bam` ChIP-exo**, or click **`↑ Upload Data`** to gate your own 2-column `.tsv` insert-size histogram and copy exact **`samtools`** / **`EGC-genetrack --min-insert --max-insert`** commands.

<FragmentLengthLab initialAssay="mnase" initialPreset="mono" />

Split `bam/mnase_filtered.bam` into discrete physical particle classes so you can analyze **TF/sub-nucleosomal particles**, **canonical mono-nucleosomes**, and **di-nucleosomes** independently:

| Size Class | `TLEN` Window | Biological Species | Downstream Use |
| :--- | :--- | :--- | :--- |
| **Sub-nucleosomal** | `50–100 bp` | Transcription factors, fragile nucleosomes, hexasomes | Footprinting & promoter NFR occupancy |
| **Mono-nucleosomal** | `120–180 bp` | Canonical wrapped core nucleosome (`~147 bp` ± trimming) | **Dyad calling (`EGC-genetrack`) & TSS phasing** |
| **Di-nucleosomal** | `260–360 bp` | Two adjacent nucleosomes + protected linker | Assessing under-digestion & chromatin compaction |

```bash
# 1. Sub-nucleosomal (50-100 bp)
apptainer exec aligner_toolkit_1.1.sif bash -c '
  samtools view -h bam/mnase_filtered.bam \
    | awk '\''BEGIN{OFS="\t"} /^@/ || ($9 >= 50 && $9 <= 100) || ($9 <= -50 && $9 >= -100)'\'' \
    | samtools view -@ 4 -b -o bam/mnase_subnuc.bam -
  samtools index -@ 4 bam/mnase_subnuc.bam
'

# 2. Mono-nucleosomal (120-180 bp) — primary input for dyad calling!
apptainer exec aligner_toolkit_1.1.sif bash -c '
  samtools view -h bam/mnase_filtered.bam \
    | awk '\''BEGIN{OFS="\t"} /^@/ || ($9 >= 120 && $9 <= 180) || ($9 <= -120 && $9 >= -180)'\'' \
    | samtools view -@ 4 -b -o bam/mnase_mono.bam -
  samtools index -@ 4 bam/mnase_mono.bam
'

# 3. Di-nucleosomal (260-360 bp)
apptainer exec aligner_toolkit_1.1.sif bash -c '
  samtools view -h bam/mnase_filtered.bam \
    | awk '\''BEGIN{OFS="\t"} /^@/ || ($9 >= 260 && $9 <= 360) || ($9 <= -260 && $9 >= -360)'\'' \
    | samtools view -@ 4 -b -o bam/mnase_di.bam -
  samtools index -@ 4 bam/mnase_di.bam
'
```

### Quick Numeric Size-Class Check (One-Liner)

```bash
apptainer exec aligner_toolkit_1.1.sif samtools view -f 66 bam/mnase_filtered.bam \
  | awk '{len=($9<0)?-$9:$9; tot++;
          if(len>=50 && len<=100) sub_n++;
          else if(len>=120 && len<=180) mono_n++;
          else if(len>=260 && len<=360) di_n++}
         END{printf "Total=%d  Sub(50-100)=%.1f%%  Mono(120-180)=%.1f%%  Di(260-360)=%.1f%%\n",
                    tot, 100*sub_n/tot, 100*mono_n/tot, 100*di_n/tot}'
```

*(Note: SAM flag `66` selects Read 1 of proper pairs so every paired-end fragment is counted exactly once!)*

---

## Step 3: 2D Fragment-Length × Position Maps ("V-Plots")

A **V-plot** (Henikoff et al., *PNAS* 2011) plots **relative distance from a reference anchor** (e.g., TF motif or TSS) on the **X-axis** and **paired-end fragment length (`TLEN`)** on the **Y-axis**:

- **Why does it look like a "V"?** Around a tightly bound protein (like Reb1, Abf1, or CTCF), short fragments (`50–90 bp`) center directly on `0 bp` (the vertex of the V). Longer fragments spanning the protein plus adjacent naked DNA radiate diagonally upward (`Δx ≈ ±Δlength/2`) forming crisp arms, while **`~147 bp` horizontal clouds** flanking the vertex mark the **phased `−1` and `+1` nucleosomes**!

Build a compact 2D V-plot matrix (`X = −500..+500 bp`, `Y = 30..400 bp`) directly from your BAM using Python (`pysam` + `numpy`) inside **`oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6`**:

```python
#!/usr/bin/env python3
"""Compute a strand-oriented 2D V-plot matrix (fragment length x midpoint offset)."""
import sys
import numpy as np
import pysam

bam_path, bed_path, out_tsv = sys.argv[1], sys.argv[2], sys.argv[3]
half_win = 500
min_len, max_len = 30, 400

mat = np.zeros((max_len - min_len + 1, 2 * half_win + 1), dtype=np.int64)
bam = pysam.AlignmentFile(bam_path, "rb")

with open(bed_path) as fh:
    for line in fh:
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.rstrip().split("\t")
        chrom, start, end = fields[0], int(fields[1]), int(fields[2])
        strand = fields[5] if len(fields) > 5 else "+"
        anchor = (start + end) // 2
        if chrom not in bam.references:
            continue
        reg_start = max(0, anchor - half_win - max_len)
        reg_end = anchor + half_win + max_len
        for r in bam.fetch(chrom, reg_start, reg_end):
            if (
                r.is_unmapped or r.is_secondary or r.is_supplementary
                or r.is_duplicate or not r.is_proper_pair or not r.is_read1
                or r.mapping_quality < 20
            ):
                continue
            tlen = abs(r.template_length)
            if not (min_len <= tlen <= max_len):
                continue
            frag_start = min(r.reference_start, r.next_reference_start)
            mid = frag_start + tlen // 2
            offset = (anchor - mid) if strand == "-" else (mid - anchor)
            if -half_win <= offset <= half_win:
                mat[tlen - min_len, offset + half_win] += 1

bam.close()
np.savetxt(out_tsv, mat, delimiter="\t", fmt="%d")
print(f"Wrote {mat.shape[0]}x{mat.shape[1]} V-plot matrix to {out_tsv}")
```

Run it (and plot `out_tsv` with `matplotlib.pyplot.imshow(np.log1p(mat), origin='lower', aspect='auto')` or R `ggplot2`):

```bash
apptainer pull deeptools_3.5.6.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6

apptainer exec deeptools_3.5.6.sif \
  python3 make_vplot.py bam/mnase_filtered.bam ref/TSS_oriented.bed qc/mnase_tss_vplot.tsv
```

---

## Common Pitfalls

1. **Counting both Read 1 and Read 2 in size histograms:** Always require **`-f 66`** (Read 1 of proper pair) or `r.is_read1` in Python—otherwise every fragment is counted twice!
2. **Comparing raw titration conditions with wildly different mono-nucleosome fractions:** An under-digested control vs. an over-digested mutant can mimic "nucleosome loss" at A/T-rich promoters even when chromatin is unchanged. Match insert-size distributions across conditions before claiming occupancy differences!
3. **Forgetting `--no-mixed --no-discordant` and `-X 1000` in `bowtie2`:** Bowtie2 defaults to `-X 500`, which clips valid di- and tri-nucleosomes (`>500 bp`). Always bump `-X 1000` when QCing MNase titrations!
4. **Assuming all `<100 bp` fragments are TFs:** Over-digestion can generate short intranucleosomal fragments inside canonical histone cores—verify crisp V-plot vertices or confirm factor binding with [ChIP-exo](/docs/ChIP-exo).

---

## Reproducibility

| Component | Exact URI / Version | Notes |
| :--- | :--- | :--- |
| **Alignment, Filtering & Insert Metrics** | `oras://ghcr.io/epigenomicscode/egc-containers/aligner_toolkit:1.1` | `bowtie2 2.5.4`, `samtools 1.21`, `picard 3.1.1` |
| **Python V-plot / Analysis** | `oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6` | `python 3.11`, `pysam`, `numpy` |
| **Optional Coordinate Tooling** | `oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3` | `ScriptManager 0.15`, `samtools 1.21` |
| **Next Step** | [MNase-seq Dyad Calling &amp; Phasing](/docs/MNase-seq/pileup) | Run `EGC-genetrack --read-mode midpoint` on `bam/mnase_mono.bam` |

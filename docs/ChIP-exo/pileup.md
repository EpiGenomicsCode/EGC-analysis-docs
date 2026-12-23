---
sidebar_position: 1
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';
import DownloadScriptManager from '../DocComponents/DownloadScriptManager.md';
import PileupHeatmapStudio from '@site/src/components/workbench/PileupHeatmapStudio';

# Heatmap and Composite Plots (Read 1 Tag Pileups)

A **ChIP-exo tag pileup** aligns the `5'` exonuclease stop positions of **Read 1** around a reference cohort—such as *de novo* bound transcription factor motifs—to reveal strand-specific footprint geometry (`Sense` vs. `Antisense` exonuclease barriers) across every locus simultaneously.

This tutorial uses **real Yeast Epigenome Project (YEP) Reb1 ChIP-exo data (`sacCer3`)** from **Replicate 1 (`12141_filtered.bam`)** and **Replicate 2 (`12467_filtered.bam`)**, combining interactive browser exploration with **`ScriptManager v0.15`**, **`CEGRcode/GenoPlotter`**, and UB CCR **`Apptainer` + Slurm** workflows via **`EGC-containers`**.

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/ChIP-exo/peak-calling-genetrack">Next: Peak-Calling (EGC-genetrack)</Link>
  <Link className="button button--secondary" to="/workbench">Open Full Workbench</Link>
</div>

---

## Interactive Heatmap & Composite Studio (Start Here)

`<PileupHeatmapStudio />` below is preloaded with **50 real YEP Reb1 `MEME` Motif 1 sites (`±100 bp` windows around `12141_MEME_Motifs.txt` `MOTIF 1: ATCCGGGTAACA`)**, real Read 1 `5'` pileup matrices from **`12141_filtered.bam`** (`1.27M` R1 tags) and **`12467_filtered.bam`** (`4.82M` R1 tags), **`EGC-genetrack` peak midpoints**, and real `31-bp` aligned DNA sequences (`sacCer3`).

<PileupHeatmapStudio initialDataset="reb1_chipexo" />

### Guided Student Experiments

1. **Experiment 1 — Contrast Saturation Trap (`Contrast` slider + `Raw Tags`)**
   - Keep **Dataset Track** on **`Rep 1 (12141) Sense + Antisense`** in **`Raw Tags`** mode. Set **Contrast Saturation** to `100%` (raw max scaling), then lower it toward **`15–25%`**.
   - At `100%` max-scaling, the top handful of ultra-dense Reb1 sites clamp the colormap ceiling and wash out moderate sites below rank 15 into flat white.
   - Lowering the contrast saturation threshold brings out crisp twin Watson/Crick stripes across the lower rows—showing why contrast Percentile / Max clamping is essential when visualizing heavy-tailed ChIP-exo counts.
   - Note on **two-color strand blending**: Sense (`+`) reads render in pure **Blue `rgb(0, 0, 255)`** (`#0000ff`) and Antisense (`-`) reads render in pure **Red `rgb(255, 0, 0)`** (`#ff0000`) on a white background, while strand overlaps average proportionally toward **Purple `rgb(128, 0, 128)`** (`#800080`) rather than letting one strand overwrite the other.

2. **Experiment 2 — Read 1 `5'` Exonuclease Borders vs. Peak Midpoints**
   - Compare **`Rep 1 (12141) Sense + Antisense`** against **`Peak Midpoints (EGC-genetrack)`**.
   - In **`Sense + Antisense`** view, the composite curve resolves sharp asymmetric exonuclease walls bracketing the `12-bp` motif (`ATCCGGGTAACA`).
   - Switching to **`Peak Midpoints`** collapses those strand walls onto the `CWPair`-inferred binding center (`0 bp`), turning bimodal protection walls into a single tight distribution.

3. **Experiment 3 — Depth Asymmetry & Replicate Holdout (`12141` vs. `12467`)**
   - Switch between **`Rep 1 (12141)`** (`1,272,024` Read 1 tags) and **`Rep 2 (12467)`** (`4,824,767` Read 1 tags) while staying in **`Raw Tags`** mode.
   - Notice **Rep 2** (`12467`) is **`~3.8×`** deeper in raw tag height on the composite Y-axis while **preserving the exact same motif-relative exonuclease spacing**—demonstrating biological reproducibility across different sequencing depths.

4. **Experiment 4 — Normalization Modes (`Raw Tags` vs. `Total-Tag (RPM)` & When to Use `NCIS`)**
   - Toggle **Normalization** between **`Raw Tags`** and **`Total-Tag (RPM)`** while comparing `Rep 1 (12141)` and `Rep 2 (12467)`.
   - **`Total-Tag (RPM)`** scales counts by `1,000,000 / Total_Mapped_Tags` (`-t` in ScriptManager `scale-matrix`), bringing `12141` (`1.27M` tags) and `12467` (`4.82M` tags) onto a directly comparable **Reads Per Million** Y-axis when background ratios are similar.
   - When comparing samples whose **signal-to-noise background differs substantially** (for example, factor knockdowns or stress perturbations where global background shifts relative to bound peaks), use **NCIS normalization** (`scriptmanager read-analysis scaling-factor -n -c <control.bam>`), which estimates the background scaling factor directly from shared genomic bins.

5. **Experiment 5 — Four-Color Sequence Alignment (`31-bp`) + `GenoPlotter` / `SVG` Export**
   - Inspect the **Four-Color Sequence (`31-bp`)** panel and **MEME Motif 1 Logo (`ATCCGGGTAACA`, width `12 bp`, `190` sites, `E = 6.6e-445`)**.
   - Adjust **Moving Average Smooth** (`1` → `5 bp`) to watch sharp exonuclease walls broaden in the composite trace, then test **Export GenoPlotter Composite (`.out`)** and **Export Composite SVG**—the exact `.out` schema generated locally by `ScriptManager` `[tag-pileup]`.

---

## Run Locally or on HPC (`ScriptManager v0.15` + `CEGRcode/GenoPlotter`)

Reproduce the full Read 1 tag-pileup heatmap and composite workflow on your own YEP `12141` / `12467` BAM files and `sacCer3` BED coordinates (`12141_Motif1_Bound.bed` or `12141_TSS_Bound.bed`) using either the **ScriptManager GUI**, **local CLI**, or **`EGC-containers` (`scriptmanager_samtools:1.3`)** with **Apptainer / Slurm**.

<DownloadScriptManager />

### 1. Expand Reference Coordinates & Run `tag-pileup`

Use **`ScriptManager`** (`v0.15`, [ScriptManager Documentation](https://pughlab.mbg.cornell.edu/scriptmanager-docs/)) to expand your motif or TSS midpoints to `±100 bp` (`200 bp` window, `--center 200`) and compute Read 1 (`--read1`) strand-separated matrices (`Sense` & `Antisense`) plus a `.out` composite table.

<Tabs>
<TabItem value="cli" label="Local CLI (ScriptManager v0.15)" default>

```bash
SM_JAR="ScriptManager-v0.15.jar"
MOTIFS="12141_Motif1_Bound.bed"
BAM="12141_filtered.bam"

# 1. Expand 1-bp motif midpoints to a 200-bp window (+/-100 bp)
java -jar "${SM_JAR}" coordinate-manipulation expand-bed \
  -c 200 "${MOTIFS}" -o 12141_Motif1_200bp.bed

# 2. Compute Read 1 5' tag pileup (Sense + Antisense .cdt matrices & GenoPlotter .out)
java -jar "${SM_JAR}" read-analysis tag-pileup \
  --read1 --cpu 4 -s 1 \
  -o 12141_Motif1_composite.out \
  -M 12141_Motif1_matrix \
  12141_Motif1_200bp.bed "${BAM}"

# 3. Compute Total-Tag RPM scaling factor (or use -n -c <control.bam> for NCIS)
java -jar "${SM_JAR}" read-analysis scaling-factor \
  -t "${BAM}" -o 12141_scale.txt

# 4. Scale Sense and Antisense .cdt matrices and render two-color PNG heatmaps
java -jar "${SM_JAR}" read-analysis scale-matrix \
  -s 0.7861 12141_Motif1_matrix_sense.cdt -o 12141_Motif1_sense_RPM.cdt
java -jar "${SM_JAR}" read-analysis scale-matrix \
  -s 0.7861 12141_Motif1_matrix_anti.cdt -o 12141_Motif1_anti_RPM.cdt

java -jar "${SM_JAR}" figure-generation two-color-heatmap \
  --blue 12141_Motif1_sense_RPM.cdt -o 12141_Motif1_sense.png
java -jar "${SM_JAR}" figure-generation two-color-heatmap \
  --red 12141_Motif1_anti_RPM.cdt -o 12141_Motif1_anti.png

# 5. Extract 31-bp sequence and generate a four-color DNA nucleotide PNG
java -jar "${SM_JAR}" coordinate-manipulation expand-bed \
  -c 31 "${MOTIFS}" -o 12141_Motif1_31bp.bed
java -jar "${SM_JAR}" sequence-analysis fasta-extract \
  sacCer3.fa 12141_Motif1_31bp.bed -o 12141_Motif1_31bp.fa
java -jar "${SM_JAR}" figure-generation four-color \
  12141_Motif1_31bp.fa -o 12141_Motif1_fourcolor.png
```

</TabItem>
<TabItem value="hpc" label="UB CCR Slurm + Apptainer (EGC-containers)">

On UB CCR (`ub-hpc`) or any Apptainer cluster, pull **`oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3`** (bundles **`ScriptManager 0.15`**, **`samtools 1.21`**, and **`htslib 1.21`**):

```bash
apptainer pull scriptmanager_samtools_1.3.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3
```

Submit the Slurm job below (adapted directly for `ub-hpc`, staging caches to `${SLURMTMPDIR}` so `/home` quotas are never exceeded):

```bash
#!/bin/bash -l
#SBATCH --job-name=sm_tagpileup
#SBATCH --cluster=ub-hpc
#SBATCH --partition=general-compute
#SBATCH --qos=general-compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

# Stage Apptainer cache in local Slurm scratch
export APPTAINER_CACHEDIR="${SLURMTMPDIR}"
export APPTAINER_TMPDIR="${SLURMTMPDIR}"
export JAVA_OPTS="-Xmx12g"

SIF="/projects/academic/epigenomics/containers/scriptmanager_samtools_1.3.sif"
BAM="/projects/academic/epigenomics/data/bam/12141_filtered.bam"
BED="/projects/academic/epigenomics/data/bed/12141_TSS_Bound.bed"
OUT_PREFIX="/projects/academic/epigenomics/results/12141_TSS"
WINDOW_BP=1000
THREADS="${SLURM_CPUS_PER_TASK}"

mkdir -p "$(dirname "${OUT_PREFIX}")" logs

# Index BAM if .bai is absent
if [ ! -f "${BAM}.bai" ]; then
  apptainer exec --bind /projects/academic/epigenomics "${SIF}" \
    samtools index -@ "${THREADS}" "${BAM}"
fi

# Step 1: Expand BED midpoints to +/-500 bp window (1000 bp total)
EXPANDED_BED="${SLURMTMPDIR}/expanded.bed"
apptainer exec --bind /projects/academic/epigenomics "${SIF}" \
  scriptmanager coordinate-manipulation expand-bed \
    -c "${WINDOW_BP}" \
    "${BED}" \
    -o "${EXPANDED_BED}"

# Step 2: Read 1 5' tag pileup -> GenoPlotter composite (.out) & heatmap matrices (.cdt)
apptainer exec --bind /projects/academic/epigenomics "${SIF}" \
  scriptmanager read-analysis tag-pileup \
    --read1 \
    --cpu "${THREADS}" \
    -o "${OUT_PREFIX}_composite.out" \
    -M "${OUT_PREFIX}_matrix" \
    "${EXPANDED_BED}" \
    "${BAM}"
```

</TabItem>
<TabItem value="gui" label="ScriptManager GUI">

1. Launch `ScriptManager-v0.15.jar` and open **Coordinate Manipulation → Expand BED File** (`--center 200`) on `12141_Motif1_Bound.bed`.
2. Open **Read Analysis → Tag Pileup** (`Read 1`, `Sense & Antisense`, `Smooth 1 bp`), check both **Output Composite Data** (`.out`) and **Output Heatmap Matrix** (`.cdt`), and click **Pileup**.
3. Open **Read Analysis → Scaling Factor** (`Total Tag` or `NCIS` with a control BAM) and **Read Analysis → Scale Matrix** to normalize `.cdt` matrices by depth before plotting with **Figure Generation → Two-Color Heatmap** (matching pure Blue `(0, 0, 255)` Sense, pure Red `(255, 0, 0)` Antisense, and balanced Purple `(128, 0, 128)` overlap blending) and **Four-Color Sequence Plot**.

</TabItem>
</Tabs>

---

### 2. Publication Composite Figures with `CEGRcode/GenoPlotter`

The `.out` composite file produced by both **`ScriptManager` `[tag-pileup]`** and the in-browser **`Export GenoPlotter Composite (.out)`** button feeds directly into [**`CEGRcode/GenoPlotter`**](https://github.com/CEGRcode/GenoPlotter) to render publication-ready strand-separated ChIP-exo traces, overlay replicate datasets (`12141` vs. `12467`), and apply publication typography and moving-average smoothing consistently across figures.

---

## Reproducibility

| Component | Exact Version / Source | Notes |
| :--- | :--- | :--- |
| **Container Image** | `oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3` | Bundles `ScriptManager 0.15`, `samtools 1.21`, `htslib 1.21`. |
| **Composite Plotting** | [`CEGRcode/GenoPlotter`](https://github.com/CEGRcode/GenoPlotter) | Reads `.out` composite files generated by ScriptManager `tag-pileup` or the browser studio export. |
| **Dataset (`sacCer3`)** | YEP Reb1 `12141_filtered.bam` (`1,272,024` R1 tags) & `12467_filtered.bam` (`4,824,767` R1 tags); `12141_MEME_Motifs.txt` (`50` Motif 1 sites) | Normalization uses **Raw Tags**, **Total-Tag (`-t`) RPM**, or **NCIS (`-n -c`)**. |

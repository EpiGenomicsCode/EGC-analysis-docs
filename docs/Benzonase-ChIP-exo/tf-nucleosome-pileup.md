---
sidebar_label: "TF–nucleosome co-occupancy pileups"
sidebar_position: 2
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';
import DownloadScriptManager from '../DocComponents/DownloadScriptManager.md';
import FragmentLengthLab from '@site/src/components/workbench/FragmentLengthLab';

# Benzonase ChIP-exo: TF–Nucleosome Co-Occupancy Pileups

The superpower of **Benzonase ChIP-exo** is that **every single paired-end read pair measures two physical landmarks at once**:

- **Read 1 (`5'` end)** → **Single-nucleotide λ-exonuclease crosslink border** of the immunoprecipitated transcription factor (TF) or chromatin remodeler.
- **Read 2 (`5'` end) & Insert Size (`TLEN`)** → The opposite **Benzonase endonuclease cleavage border**, which reveals whether the TF was isolated **alone (`< 100 bp` fragment)** or **physically co-bound alongside a flanking nucleosome (`~150–250 bp` bridged fragment)**.

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/ChIP-exo/peak-calling-genetrack">ChIP-exo Peak Calling (EGC-genetrack)</Link>
  <Link className="button button--secondary" to="/docs/GenomicFeatures/pileup">Feature-Relative Peak Pileups</Link>
  <Link className="button button--secondary" to="/workbench">Try Interactive Workbench (YEP ChIP-exo)</Link>
</div>

---

## Step 1: Align, Filter & Split by Co-Occupancy Class (`aligner_toolkit:1.1`)

Use **`-X 1000`** during alignment so longer TF–nucleosome bridged fragments are retained alongside compact TF-only footprints:

```bash
apptainer pull aligner_toolkit_1.1.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/aligner_toolkit:1.1

mkdir -p bam qc logs

apptainer exec aligner_toolkit_1.1.sif bash -c '
  set -euo pipefail
  bowtie2 -p 8 --very-sensitive --no-mixed --no-discordant -X 1000 \
    -x ref/genome_index -1 fastq/benz_exo_R1.fastq.gz -2 fastq/benz_exo_R2.fastq.gz \
    2> logs/benz_exo_bowtie2.log \
    | samtools sort -@ 4 -o bam/benz_exo_sorted.bam -

  picard MarkDuplicates \
    I=bam/benz_exo_sorted.bam O=bam/benz_exo_marked.bam M=qc/benz_exo_dup.txt \
    REMOVE_DUPLICATES=false VALIDATION_STRINGENCY=LENIENT

  samtools view -@ 4 -b -f 2 -F 1804 -q 20 bam/benz_exo_marked.bam > bam/benz_exo_filtered.bam
  samtools index -@ 4 bam/benz_exo_filtered.bam

  # Inspect fragment-length distribution (expect TF-only peak + TF-nucleosome shoulder!)
  picard CollectInsertSizeMetrics \
    I=bam/benz_exo_filtered.bam O=qc/benz_exo_insert.txt \
    H=qc/benz_exo_insert.pdf M=0.5
'
```

### Partitioning TF-Only vs. TF–Nucleosome Bridged Fragments

#### Interactive Fragment-Length Gate Lab

Explore the **canonical bimodal Benzonase ChIP-exo distribution** (`250,000` model pairs): a sharp **TF-only footprint peak (`~78 bp`)** and a distinct **TF–nucleosome bridged peak (`~215 bp`)** with a longer tail (`~340 bp`). Adjust the dual sliders or presets to preview retained molecule percentages and exact **`samtools`** / **`EGC-genetrack --min-insert --max-insert`** commands, switch the **Assay** dropdown to compare against real YEP `12141` ChIP-exo, or upload your own 2-column `.tsv` insert-size histogram via **`↑ Upload Data`**.

<FragmentLengthLab initialAssay="benzonase_exo" initialPreset="bridged" />

| Fragment Subset | `TLEN` Window | Physical Interpretation |
| :--- | :--- | :--- |
| **TF-only footprint** | `20–100 bp` | Bound factor inside an open NFR without a covalently bridged nucleosome |
| **TF–nucleosome bridged** | `150–280 bp` | Immunoprecipitated factor directly adjacent to or contacting a flanking nucleosome |

```bash
# TF-only fragments (20-100 bp)
apptainer exec aligner_toolkit_1.1.sif bash -c '
  samtools view -h bam/benz_exo_filtered.bam \
    | awk '\''BEGIN{OFS="\t"} /^@/ || ($9 >= 20 && $9 <= 100) || ($9 <= -20 && $9 >= -100)'\'' \
    | samtools view -@ 4 -b -o bam/benz_exo_tf_only.bam -
  samtools index -@ 4 bam/benz_exo_tf_only.bam
'

# TF-nucleosome bridged fragments (150-280 bp)
apptainer exec aligner_toolkit_1.1.sif bash -c '
  samtools view -h bam/benz_exo_filtered.bam \
    | awk '\''BEGIN{OFS="\t"} /^@/ || ($9 >= 150 && $9 <= 280) || ($9 <= -150 && $9 >= -280)'\'' \
    | samtools view -@ 4 -b -o bam/benz_exo_tf_nuc.bam -
  samtools index -@ 4 bam/benz_exo_tf_nuc.bam
'
```

---

## Step 2: Call Read 1 TF Borders Directly with `EGC-genetrack` (`peak_calling_toolkit:1.0`)

Just like standard ChIP-exo, **Read 1 `5'` ends** form sharp Watson (`+`) and Crick (`−`) λ-exonuclease crosslink walls around the immunoprecipitated TF. Call borders directly from `bam/benz_exo_filtered.bam` using **`EGC-genetrack 3.0.0`** inside **`oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0`** (which also bundles `EGC-chexmix 1.0` and `MEME 5.5.8` with automatic HPC `NUMBA_CACHE_DIR` isolation), keeping `genetrack -F 1` permissive before **`cwpair`** (`-u 0 -d 80` default search window) and applying **`--max-qvalue 0.01`** after pairing!

```bash
apptainer pull peak_calling_toolkit_1.0.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0

# Single-command BAM-direct ChIP-exo border calling, pairing & replicate matching
apptainer exec peak_calling_toolkit_1.0.sif egc-genetrack pipeline \
  -o benz_exo_calls/ \
  --read-mode read1 -s 5 -e 20 -F 1 \
  --cwpair-up 0 --cwpair-down 80 --cwpair-max-qvalue 0.01 \
  --repmatch-distance 50 --repmatch-estimate-fdr \
  bam/benz_exo_rep1_filtered.bam bam/benz_exo_rep2_filtered.bam
```

You can then pass those `1-bp` consensus midpoints (`benz_exo_calls/repmatch/summary.gff`) directly into [**MEME Motif Discovery**](/docs/GenomicFeatures/meme-motifs) and [**Four-Color Sequence Alignment**](/docs/GenomicFeatures/four-color) to confirm the TF motif and align all loci on the exact same strand orientation.

---

## Step 3: Layer Read 1 (TF Wall) vs. Read 2 / Midpoint (Nucleosome Edge)

Once your motif cohort (`motifs_bound.bed`) is oriented, compute **three aligned pileups** around the exact same `±250 bp` window (`500 bp` total):

1. **Read 1 `5'` (`--read1`)**: Sharp TF exonuclease borders directly bracketing `0 bp`.
2. **Read 2 `5'` (`--read2`)**: Far Benzonase cleavage border marking the distal edge of the adjacent nucleosome (`~+150` to `+200 bp` asymmetrically on the side where the nucleosome sits!).
3. **Fragment Midpoints (`--midpoint`)** on `benz_exo_tf_nuc.bam`: Broad density cloud showing the center of the bridged TF–nucleosome complex.

<Tabs>
<TabItem value="sm" label="ScriptManager + GenoPlotter (.out — Recommended)" default>

<DownloadScriptManager />

```bash
apptainer pull scriptmanager_samtools_1.3.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3

mkdir -p pileups

# 1. Expand oriented TF motifs to +/-250 bp (500 bp total)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager coordinate-manipulation expand-bed \
    -c 500 ref/motifs_bound_oriented.bed -o pileups/motifs_500bp.bed

# 2. Read 1 5' (stranded TF exonuclease borders)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis tag-pileup \
    --read1 --cpu 4 -s 1 \
    -o pileups/tf_R1_composite.out \
    -M pileups/tf_R1_matrix \
    pileups/motifs_500bp.bed bam/benz_exo_filtered.bam

# 3. Read 2 5' (stranded Benzonase flanking nucleosome edge!)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis tag-pileup \
    --read2 --cpu 4 -s 5 \
    -o pileups/nuc_R2_composite.out \
    -M pileups/nuc_R2_matrix \
    pileups/motifs_500bp.bed bam/benz_exo_tf_nuc.bam

# 4. Bridged fragment midpoints (TF-nucleosome complex center)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis tag-pileup \
    --midpoint --combined --cpu 4 -s 5 \
    -o pileups/bridged_mid_composite.out \
    -M pileups/bridged_mid_matrix \
    pileups/motifs_500bp.bed bam/benz_exo_tf_nuc.bam

# 5. Parent-library Total-Tag RPM scaling factor (use -n -c control.bam for NCIS!)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis scaling-factor \
    -t bam/benz_exo_filtered.bam -o pileups/benz_exo_parent_RPM.txt

# 6. Render side-by-side two-color heatmaps (sort rows by Read 2 distance or signal!)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager figure-generation two-color-heatmap \
    --blue pileups/tf_R1_matrix_sense.cdt -o pileups/tf_R1_sense.png
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager figure-generation two-color-heatmap \
    --red pileups/tf_R1_matrix_anti.cdt -o pileups/tf_R1_anti.png
```

</TabItem>
<TabItem value="bw" label="Direct Python BigWigs (pysam + pyBigWig in deeptools:3.5.6)">

Use **`oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6`** to stream **stranded `1-bp` Read 1 (TF exo wall)** and **stranded `1-bp` Read 2 (Benzonase nucleosome edge)** CPM BigWigs directly from BAM without intermediates—or use `bamCoverage` with `--samFlagInclude 64` / `80` (R1) and `128` / `144` (R2) as documented in [ChIP-exo Genome Tracks](/docs/ChIP-exo/genome-tracks):

```bash
apptainer pull deeptools_3.5.6.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6

mkdir -p tracks logs

# R1 5' forward & reverse (TF exonuclease borders, CPM)
apptainer exec deeptools_3.5.6.sif bamCoverage \
  -b bam/benz_exo_filtered.bam -o tracks/R1_fwd_CPM.bw \
  --binSize 1 --minMappingQuality 20 --samFlagInclude 64 --samFlagExclude 16 \
  --Offset 1 --normalizeUsing CPM > logs/r1_fwd.log 2>&1

apptainer exec deeptools_3.5.6.sif bamCoverage \
  -b bam/benz_exo_filtered.bam -o tracks/R1_rev_CPM.bw \
  --binSize 1 --minMappingQuality 20 --samFlagInclude 80 \
  --Offset 1 --normalizeUsing CPM > logs/r1_rev.log 2>&1

# R2 5' forward & reverse on bridged fragments (distal nucleosome edge, CPM)
apptainer exec deeptools_3.5.6.sif bamCoverage \
  -b bam/benz_exo_tf_nuc.bam -o tracks/R2_fwd_CPM.bw \
  --binSize 1 --minMappingQuality 20 --samFlagInclude 128 --samFlagExclude 16 \
  --Offset 1 --normalizeUsing CPM > logs/r2_fwd.log 2>&1

apptainer exec deeptools_3.5.6.sif bamCoverage \
  -b bam/benz_exo_tf_nuc.bam -o tracks/R2_rev_CPM.bw \
  --binSize 1 --minMappingQuality 20 --samFlagInclude 144 \
  --Offset 1 --normalizeUsing CPM > logs/r2_rev.log 2>&1
```

</TabItem>
</Tabs>

---

## Publication Co-Occupancy Composites in `CEGRcode/GenoPlotter`

Load `tf_R1_composite.out`, `nuc_R2_composite.out`, and `bridged_mid_composite.out` together into [**`CEGRcode/GenoPlotter`**](https://github.com/CEGRcode/GenoPlotter) (`local.html`):

- Keep **TF Read 1 (`5'`)** at tight smoothing (`1–3 bp`) so the twin exonuclease walls stay razor-sharp.
- Layer **Read 2 (`5'`)** and **bridged midpoints** with gentle smoothing (`5–15 bp`) and semi-transparent shading to clearly visualize asymmetric nucleosome contact on one side of an oriented motif or TSS!
- Export the multi-layer vector **SVG** directly for figures.

---

## Common Pitfalls

1. **Treating Read 1 and Read 2 interchangeably:** In ChIP-exo, **only Read 1** carries the λ-exonuclease crosslink stop. Read 2 maps the **Benzonase cut end**—mixing them (`--read-mode all`) destroys single-bp TF borders!
2. **Pre-filtering `genetrack -F` aggressively before `cwpair`:** Real TF–nucleosome footprints are often strand-imbalanced (one border shielded by the nucleosome). Always keep `-F 1` and filter **after pairing** with `--max-qvalue 0.01`.
3. **Orienting motifs randomly:** If you don't orient motifs (`+` vs `−`) consistently before plotting Read 2, left-flanking and right-flanking nucleosomes average into a symmetric smudge instead of revealing true directional engagement!
4. **Scaling `benz_exo_tf_nuc.bam` independently from `benz_exo_filtered.bam`:** Always normalize fragment-size subsets by the **parent library total tags** when comparing TF-only vs. bridged fractions.

---

## Reproducibility

| Component | Exact URI / Source | Status in `EGC-containers` |
| :--- | :--- | :--- |
| **Alignment & Size Splitting** | `oras://ghcr.io/epigenomicscode/egc-containers/aligner_toolkit:1.1` | Published (`bowtie2 2.5.4`, `samtools 1.21`, `picard 3.1.1`) |
| **TF Border Calling (`EGC-genetrack` / `EGC-chexmix`)** | `oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0` | Published (`EGC-genetrack 3.0.0`, `EGC-chexmix 1.0`, `MEME 5.5.8`) |
| **R1 / R2 / Midpoint Pileups** | `oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3` | Published (`ScriptManager 0.15`, `samtools 1.21`) |
| **Stranded BigWig Tracks** | `oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6` | Published (`deepTools 3.5.6`, `python 3.11`, `pysam`, `pyBigWig`) |
| **Composite Plotting** | [`CEGRcode/GenoPlotter`](https://github.com/CEGRcode/GenoPlotter) | Direct `.out` multi-layer plotting (`local.html`) |
| **Normalization Strategy** | Parent-library Total-Tag **RPM/CPM**, **`NCIS`**, **`DESeq2`** (see [Normalization](/docs/Workflows/normalization)) | Record container commit-pinned tags in manuscripts |

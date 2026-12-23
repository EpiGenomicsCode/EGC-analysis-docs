---
sidebar_label: "Digestion QC & chromatin phasing"
sidebar_position: 2
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';
import DownloadScriptManager from '../DocComponents/DownloadScriptManager.md';
import FragmentLengthLab from '@site/src/components/workbench/FragmentLengthLab';

# Benzonase-seq Fragment Stratification & Chromatin Phasing

Because Benzonase cuts accessible chromatin with minimal base-composition bias, a single paired-end Benzonase-seq dataset lets you measure both **regulatory accessibility / TF footprints** (short fragments, `50–100 bp`) and **phased nucleosome arrays** (mono-nucleosomes, `120–180 bp`) around **Transcription Start Sites (TSSs)** and barrier factors (e.g., **CTCF** in mammals or **Reb1 / Abf1** in yeast).

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/Benzonase-ChIP-exo/tf-nucleosome-pileup">Next: Benzonase ChIP-exo TF–Nucleosome Pileups</Link>
  <Link className="button button--secondary" to="/docs/MNase-seq/fragment-sizing">V-Plot Script Reference</Link>
  <Link className="button button--secondary" to="/workbench">Open Interactive Workbench</Link>
</div>

---

## Step 1: Align, Deduplicate & Check Digestion Window (`aligner_toolkit:1.1`)

Always allow a generous maximum insert size (`-X 1000`) when aligning Benzonase-seq so partially digested di- and tri-nucleosomes are visible in your QC histogram rather than silently dropped:

```bash
apptainer pull aligner_toolkit_1.1.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/aligner_toolkit:1.1

mkdir -p bam qc logs

apptainer exec aligner_toolkit_1.1.sif bash -c '
  set -euo pipefail
  bowtie2 -p 8 --very-sensitive --no-mixed --no-discordant -X 1000 \
    -x ref/genome_index -1 fastq/benz_R1.fastq.gz -2 fastq/benz_R2.fastq.gz \
    2> logs/benz_bowtie2.log \
    | samtools sort -@ 4 -o bam/benz_sorted.bam -

  picard MarkDuplicates \
    I=bam/benz_sorted.bam O=bam/benz_marked.bam M=qc/benz_dup_metrics.txt \
    REMOVE_DUPLICATES=false VALIDATION_STRINGENCY=LENIENT

  samtools view -@ 4 -b -f 2 -F 1804 -q 20 bam/benz_marked.bam > bam/benz_filtered.bam
  samtools index -@ 4 bam/benz_filtered.bam

  picard CollectInsertSizeMetrics \
    I=bam/benz_filtered.bam \
    O=qc/benz_insert_metrics.txt \
    H=qc/benz_insert_histogram.pdf \
    M=0.5
'
```

### Partitioning TF Footprints vs. Mono-Nucleosomes

#### Interactive Fragment-Length Gate Lab

Gate the **canonical *S. cerevisiae* nucleosomal digestion ladder** (`~70 bp` sub-nucleosomal shoulder, sharp **`~147 bp` mononucleosome**, **`~305 bp` dinucleosome**, `~460 bp` trinucleosome) interactively before splitting Benzonase-seq BAMs into sub-nucleosomal (`<100 bp`), mononucleosomal (`130–180 bp`), and dinucleosomal (`260–340 bp`) fractions. Use **`↑ Upload Data`** to load your own 2-column `.tsv` insert-size histogram and copy matching **`samtools`** / **`EGC-genetrack --min-insert --max-insert`** commands.

<FragmentLengthLab initialAssay="mnase" initialPreset="mono" />

```bash
# Sub-nucleosomal protected fragments / TF footprints (50-100 bp)
apptainer exec aligner_toolkit_1.1.sif bash -c '
  samtools view -h bam/benz_filtered.bam \
    | awk '\''BEGIN{OFS="\t"} /^@/ || ($9 >= 50 && $9 <= 100) || ($9 <= -50 && $9 >= -100)'\'' \
    | samtools view -@ 4 -b -o bam/benz_subnuc.bam -
  samtools index -@ 4 bam/benz_subnuc.bam
'

# Mono-nucleosomal fragments (120-180 bp) for phasing & dyad calling
apptainer exec aligner_toolkit_1.1.sif bash -c '
  samtools view -h bam/benz_filtered.bam \
    | awk '\''BEGIN{OFS="\t"} /^@/ || ($9 >= 120 && $9 <= 180) || ($9 <= -120 && $9 >= -180)'\'' \
    | samtools view -@ 4 -b -o bam/benz_mono.bam -
  samtools index -@ 4 bam/benz_mono.bam
'
```

:::tip Parent-library CPM scaling preserves particle ratios
When plotting `benz_subnuc.bam` and `benz_mono.bam` together, normalize both by the **total mapped fragments in `bam/benz_filtered.bam`** rather than each subset's own count. That way a shift in digestion or chromatin opening is visibly reflected in relative curve heights!
:::

---

## Step 2: Call Positioned Nucleosome Dyads (`peak_calling_toolkit:1.0`)

Just like [MNase-seq](/docs/MNase-seq/pileup), canonical mono-nucleosome fragments (`120–180 bp`) center symmetrically on the dyad. Run **`EGC-genetrack 3.0.0`** with **`--read-mode midpoint`** (skipping `cwpair`) inside **`oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0`**:

```bash
apptainer pull peak_calling_toolkit_1.0.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0

# Call mono-nucleosome dyads directly from filtered BAM
apptainer exec peak_calling_toolkit_1.0.sif genetrack \
  --read-mode midpoint --min-mapq 20 --proper-pair \
  --min-insert 120 --max-insert 180 \
  -s 20 -e 140 --max-qvalue 0.01 \
  -o benz_rep1_dyads.gff bam/benz_rep1_filtered.bam

apptainer exec peak_calling_toolkit_1.0.sif genetrack \
  --read-mode midpoint --min-mapq 20 --proper-pair \
  --min-insert 120 --max-insert 180 \
  -s 20 -e 140 --max-qvalue 0.01 \
  -o benz_rep2_dyads.gff bam/benz_rep2_filtered.bam

# Match dyads across replicates (DESeq2 depth scaling; cap span to prevent chaining)
apptainer exec peak_calling_toolkit_1.0.sif repmatch \
  -d 25 --max-span 25 -r 2 --estimate-fdr \
  --output-dir benz_dyads_matched \
  benz_rep1_dyads.gff benz_rep2_dyads.gff
```

---

## Step 3: Phasing Profiles Around TSSs & Barrier Motifs

Build symmetric **barrier phasing pileups** around `CTCF` / `Reb1` motifs (`±1 kb`) or asymmetric **promoter phasing pileups** around oriented TSSs (`−1 kb` to `+1 kb`).

<Tabs>
<TabItem value="sm" label="ScriptManager + GenoPlotter (.out — Recommended)" default>

<DownloadScriptManager />

```bash
apptainer pull scriptmanager_samtools_1.3.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3

mkdir -p pileups

# 1. Expand barrier motifs (e.g., CTCF/Reb1) or oriented TSSs to +/-1000 bp (2000 bp)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager coordinate-manipulation expand-bed \
    -c 2000 ref/anchor_sites.bed -o pileups/anchors_2kb.bed

# 2. Sub-nucleosomal footprint pileup (50-100 bp midpoints)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis tag-pileup \
    --midpoint --combined --cpu 4 -s 5 \
    -o pileups/benz_subnuc_composite.out \
    -M pileups/benz_subnuc_matrix \
    pileups/anchors_2kb.bed bam/benz_subnuc.bam

# 3. Mono-nucleosome phasing pileup (120-180 bp midpoints)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis tag-pileup \
    --midpoint --combined --cpu 4 -s 10 \
    -o pileups/benz_mono_composite.out \
    -M pileups/benz_mono_matrix \
    pileups/anchors_2kb.bed bam/benz_mono.bam

# 4. Parent-library Total-Tag RPM scaling factor (use NCIS if comparing variable background!)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis scaling-factor \
    -t bam/benz_filtered.bam -o pileups/benz_parent_RPM.txt

# 5. Heatmap PNG for visual inspection
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager figure-generation two-color-heatmap \
    --blue pileups/benz_mono_matrix_combined.cdt \
    -o pileups/benz_mono_heatmap.png
```

</TabItem>
<TabItem value="bw" label="deepTools BigWig + computeMatrix">

Using **`oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6`**:

```bash
apptainer pull deeptools_3.5.6.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6

mkdir -p tracks logs pileups

# Mono-nucleosome midpoint CPM BigWig (see ChIP-seq Tracks for direct pysam/pyBigWig option)
apptainer exec deeptools_3.5.6.sif bamCoverage \
  -b bam/benz_mono.bam \
  -o tracks/benz_mono_CPM.bw \
  --outFileFormat bigwig \
  --binSize 1 \
  --minMappingQuality 1 \
  --centerReads \
  --normalizeUsing CPM > logs/benz_mono_bw.log 2>&1

apptainer exec deeptools_3.5.6.sif computeMatrix reference-point \
  --referencePoint center \
  -b 1000 -a 1000 \
  -R ref/anchor_sites.bed \
  -S tracks/benz_mono_CPM.bw \
  --skipZeros \
  -o pileups/benz_anchor_matrix.gz

apptainer exec deeptools_3.5.6.sif plotProfile \
  -m pileups/benz_anchor_matrix.gz \
  -out pileups/benz_anchor_phasing.pdf \
  --samplesLabel "Benzonase Mono-nuc (CPM)"
```

</TabItem>
</Tabs>

---

## Step 4: Estimating Nucleosome Repeat Length (NRL) & Plotting in `GenoPlotter`

The **Nucleosome Repeat Length (NRL)** is the average center-to-center distance between consecutive phased nucleosomes (`dyad → next dyad` = `147 bp` core + linker DNA).

1. **Quick visual estimate in [`CEGRcode/GenoPlotter`](https://github.com/CEGRcode/GenoPlotter) (`local.html`)**: Load `benz_subnuc_composite.out` and `benz_mono_composite.out` together, apply modest smoothing (`10–20 bp`), and read the spacing between the `+1`, `+2`, `+3`, and `+4` peaks (`~165 bp` in *S. cerevisiae*, `~185–205 bp` in mammalian somatic cells).
2. **Quantitative phasing-wave check (Python)**: Fit the peak-to-peak lag using cross-correlation / autocorrelation of your `1-bp` phasing composite vector:

```python
import numpy as np

# Load the 2nd row (values) of a ScriptManager *_composite.out file
with open("pileups/benz_mono_composite.out") as fh:
    offsets = np.array([float(x) for x in fh.readline().rstrip("\n").split("\t")[1:]])
    vals = np.array([float(x) for x in fh.readline().rstrip("\n").split("\t")[1:]])

# Focus on downstream gene-body array (+50 to +900 bp)
mask = (offsets >= 50) & (offsets <= 900)
sig = vals[mask] - vals[mask].mean()
acf = np.correlate(sig, sig, mode="full")[len(sig) - 1 :]

# Search first autocorrelation peak between 145 bp and 230 bp
nrl = 145 + int(np.argmax(acf[145:231]))
print(f"Estimated Nucleosome Repeat Length (NRL): {nrl} bp")
```

:::tip Universal Next Step: Peak-Pileups Relative to Genomic Features
To quantify how your consensus nucleosome dyads (`benz_dyads_matched/summary.gff`) or sub-nucleosomal footprint calls distribute across **TSS, Promoter, TES, or enhancer landmarks**, continue with [**Peak-Pileups Relative to Genomic Features**](/docs/GenomicFeatures/pileup).
:::

---

## Common Pitfalls

1. **Over-digestion via excess Benzonase, `Mg²⁺`, or temperature:** Benzonase requires `Mg²⁺` and stays highly active—over-digestion collapses `120–180 bp` mono-nucleosomes into `<100 bp` smears and erases `+2/+3/+4` phasing waves.
2. **Skipping RNA removal before library quantification:** Benzonase digests both DNA and RNA, so confirm fragment purity by TapeStation/Bioanalyzer before attributing DNA smear tails to chromatin structure.
3. **Comparing Benzonase-seq directly to MNase-seq without accounting for GC/AT bias:** Differences over poly(dA:dT) tracts or CpG islands often reflect enzymatic cleavage preference rather than real histone eviction!
4. **Forgetting to separate replicates before `DESeq2` / `repmatch`:** Never pool replicates solely to boost read depth before estimating empirical FDR or differential occupancy (see [Normalization &amp; Replicates](/docs/Workflows/normalization)).

---

## Reproducibility

| Component | Exact URI / Source | Status in `EGC-containers` |
| :--- | :--- | :--- |
| **Alignment & Size Partitioning** | `oras://ghcr.io/epigenomicscode/egc-containers/aligner_toolkit:1.1` | Published (`bowtie2 2.5.4`, `samtools 1.21`, `picard 3.1.1`) |
| **Dyad Calling & RepMatch** | `oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0` | Published (`EGC-genetrack 3.0.0`, automatic HPC `NUMBA_CACHE_DIR`) |
| **Pileups & Heatmaps** | `oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3` | Published (`ScriptManager 0.15`, `samtools 1.21`) |
| **BigWigs & Profiles** | `oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6` | Published (`deepTools 3.5.6`, `python 3.11`) |
| **Composite Plotting** | [`CEGRcode/GenoPlotter`](https://github.com/CEGRcode/GenoPlotter) | Direct `.out` plotting (`local.html`) |
| **Normalization Strategy** | Parent-library Total-Tag **RPM/CPM**, **`NCIS`** (for shifting background), **`DESeq2`** across replicates | See [Normalization](/docs/Workflows/normalization) |

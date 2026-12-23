---
sidebar_label: "Pileups, fragment classes & cut-site calling"
sidebar_position: 2
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';
import DownloadScriptManager from '../DocComponents/DownloadScriptManager.md';
import FragmentLengthLab from '@site/src/components/workbench/FragmentLengthLab';

# ATAC-seq Heatmaps, Fragment Classes & Composite Plots

A single ATAC-seq BAM file actually contains **two complementary biological signals** mixed together: **short sub-nucleosomal fragments (`< 100 bp`)** marking accessible regulatory DNA and TF flanks, and **mono-nucleosomal fragments (`180–247 bp`)** framing positioned nucleosomes right outside those open regions. Splitting your BAM by insert size before piling up reads around **Transcription Start Sites (TSSs)** or **TF motifs** immediately reveals whether a site is open and flanked by phased nucleosomes.

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/ATAC-seq/genome-track">Next: Tn5-Shifted BigWig Tracks</Link>
  <Link className="button button--secondary" to="/docs/GenomicFeatures/pileup">Feature-Relative Peak Pileups</Link>
  <Link className="button button--secondary" to="/workbench">Open Interactive Workbench</Link>
</div>

---

## Step 1: Remove `chrM`, Deduplicate & Filter (`aligner_toolkit:1.1`)

Always discard mitochondrial reads (`chrM` / `MT`) **before** computing RPM/CPM normalization factors or TSS heatmaps—otherwise a sample with `40%` mitochondrial DNA will appear artificially depleted at nuclear promoters.

```bash
apptainer pull aligner_toolkit_1.1.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/aligner_toolkit:1.1

mkdir -p bam qc logs

# Mark PCR duplicates, filter to proper nuclear pairs with MAPQ >= 20, remove chrM
apptainer exec aligner_toolkit_1.1.sif bash -c '
  set -euo pipefail
  picard MarkDuplicates \
    I=bam/atac_raw_sorted.bam O=bam/atac_marked.bam M=qc/atac_dup_metrics.txt \
    REMOVE_DUPLICATES=false VALIDATION_STRINGENCY=LENIENT

  samtools index -@ 4 bam/atac_marked.bam

  # Keep all nuclear chromosomes except chrM (and MT/random/Un if present)
  NUC_CHROMS=$(samtools idxstats bam/atac_marked.bam \
    | cut -f1 | grep -Ev "^(chrM|MT|\*|chrUn|.*_random|.*_alt)$")

  samtools view -@ 4 -b -f 2 -F 1804 -q 20 bam/atac_marked.bam ${NUC_CHROMS} \
    > bam/atac_nuclear.bam
  samtools index -@ 4 bam/atac_nuclear.bam
  samtools flagstat bam/atac_nuclear.bam > qc/atac_nuclear_flagstat.txt
'
```

---

## Step 2: Stratify Fragments by Nucleosome Size Class

### Interactive Fragment-Length Gate Lab

Explore the **canonical ATAC-seq Tn5 accessibility ladder** (`250,000` model pairs): a sharp **`~65 bp` NFR / sub-nucleosomal peak** (open promoters, enhancers, and TF flanks), a **`~195 bp` mononucleosome peak**, and a **`~375 bp` dinucleosome peak**. Toggle presets (`NFR`, `Mononucleosome`, `Dinucleosome`), compare against real `12141` ChIP-exo in the **Assay** dropdown, or upload your own 2-column `.tsv` insert-size histogram via **`↑ Upload Data`** to preview retained fractions and generate exact **`samtools`** / **`EGC-genetrack --min-insert --max-insert`** filter commands.

<FragmentLengthLab initialAssay="atac" initialPreset="nfr" />

Use `samtools` inside **`aligner_toolkit_1.1.sif`** to separate **NFR / sub-nucleosomal fragments (`≤ 100 bp`)** from **mono-nucleosomal fragments (`180–247 bp`)** (thresholds from Buenrostro et al., *Nature Methods* 2013):

```bash
# Sub-nucleosomal / NFR fraction (<= 100 bp): active promoters, enhancers, TF flanks
apptainer exec aligner_toolkit_1.1.sif bash -c '
  samtools view -h bam/atac_nuclear.bam \
    | awk '\''BEGIN{OFS="\t"} /^@/ || ($9 >= -100 && $9 <= 100 && $9 != 0)'\'' \
    | samtools view -@ 4 -b -o bam/atac_nfr.bam -
  samtools index -@ 4 bam/atac_nfr.bam
'

# Mono-nucleosomal fraction (180-247 bp): flanking +1 / -1 nucleosomes
apptainer exec aligner_toolkit_1.1.sif bash -c '
  samtools view -h bam/atac_nuclear.bam \
    | awk '\''BEGIN{OFS="\t"} /^@/ || ($9 >= 180 && $9 <= 247) || ($9 <= -180 && $9 >= -247)'\'' \
    | samtools view -@ 4 -b -o bam/atac_mono.bam -
  samtools index -@ 4 bam/atac_mono.bam
'
```

:::tip What about `101–179 bp` fragments?
That intermediate band represents a mix of loosely protected sub-nucleosomal particles, TF-dimer footprints, and partially wrapped nucleosomes. Keep `atac_nuclear.bam` for overall accessibility peak calling and TSS enrichment, and use `atac_nfr.bam` vs. `atac_mono.bam` when dissecting nucleosome eviction versus positioning.
:::

---

## Step 3: Calling ATAC-seq Peaks & `5'` Cut Hotspots (`peak_calling_toolkit:1.0`)

Pull **`oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0`** once — it bundles **`EGC-genetrack 3.0.0`**, **`MACS3 3.0.4`** (`callpeak` & `hmmratac`), **`Genrich 0.6.2`**, `samtools`, and `bedtools 2.31.1`, with automatic `NUMBA_CACHE_DIR` handling for read-only `.sif` HPC nodes:

```bash
apptainer pull peak_calling_toolkit_1.0.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0
```

Unlike ChIP-exo—which produces paired Watson/Crick exonuclease borders around one crosslink—both Read 1 and Read 2 `5'` ends of an ATAC-seq fragment are genuine **Tn5 transposase cleavage sites**. Pick the caller that matches your goal:

<Tabs>
<TabItem value="genetrack" label="EGC-genetrack (5' Cut Hotspots)" default>

Call high-resolution unpaired `5'` cleavage hotspots with **`--read-mode all`**, skipping `cwpair`, then match replicates with `repmatch`:

```bash
# Unpaired 5' cut-site calling across BOTH mates (--read-mode all; skip cwpair!)
apptainer exec peak_calling_toolkit_1.0.sif genetrack \
  --read-mode all --min-mapq 20 --proper-pair \
  -s 20 -e 100 --max-qvalue 0.01 \
  -o atac_rep1_cuts.gff bam/atac_rep1_nfr.bam

apptainer exec peak_calling_toolkit_1.0.sif genetrack \
  --read-mode all --min-mapq 20 --proper-pair \
  -s 20 -e 100 --max-qvalue 0.01 \
  -o atac_rep2_cuts.gff bam/atac_rep2_nfr.bam

# Match accessibility hotspots across biological replicates (DESeq2 depth scaling)
apptainer exec peak_calling_toolkit_1.0.sif repmatch \
  -d 50 -r 2 --strand-aware --estimate-fdr \
  --output-dir atac_repmatch_out \
  atac_rep1_cuts.gff atac_rep2_cuts.gff
```

</TabItem>
<TabItem value="macs3" label="MACS3 (callpeak & hmmratac)">

For standard ENCODE-style ATAC-seq `narrowPeak` lists (ideal for `DiffBind`) or joint nucleosome-free/nucleosome modeling (`hmmratac`), run **`macs3`** directly inside **`peak_calling_toolkit_1.0.sif`**:

```bash
# Option A: Narrow accessibility peaks centered on Tn5 cuts
apptainer exec peak_calling_toolkit_1.0.sif macs3 callpeak \
  -t bam/atac_nuclear.bam -f BAM -g hs \
  --nomodel --shift -75 --extsize 150 --keep-dup all -q 0.01 \
  -n atac_rep1 --outdir peaks/

# Option B: Joint NFR + nucleosome-state segmentation (MACS3 hmmratac)
apptainer exec peak_calling_toolkit_1.0.sif macs3 hmmratac \
  -i bam/atac_nuclear.bam -f BAMPE \
  --outdir hmmratac_out -n atac_rep1
```

</TabItem>
<TabItem value="genrich" label="Genrich (Multi-Replicate ATAC-seq)">

`Genrich` natively supports ATAC-seq mode (`-j`), duplicate removal (`-r`), `chrM` exclusion (`-e chrM`), and multi-replicate *p*-value combining. It requires **queryname-sorted** BAMs (`samtools sort -n`):

```bash
apptainer exec peak_calling_toolkit_1.0.sif bash -c '
  samtools sort -n -@ 4 -o bam/atac_rep1.ns.bam bam/atac_rep1_nuclear.bam
  samtools sort -n -@ 4 -o bam/atac_rep2.ns.bam bam/atac_rep2_nuclear.bam
  Genrich -t bam/atac_rep1.ns.bam,bam/atac_rep2.ns.bam \
    -o peaks/atac_genrich.narrowPeak -j -y -r -e chrM -v
'
```

</TabItem>
</Tabs>

---

## Step 4: TSS & Motif Heatmaps + Composite Profiles

Visualize **`atac_nfr.bam`** (sharp open-chromatin peak directly over the TSS) alongside **`atac_mono.bam`** (bimodal `−1` and `+1` nucleosomes flanking the NFR) and check for **Tn5 TF footprinting** (a sharp local dip right at a bound motif center!).

<Tabs>
<TabItem value="sm" label="ScriptManager + GenoPlotter (.out — Recommended)" default>

<DownloadScriptManager />

Run **`tag-pileup`** inside **`oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3`** to build `.out` composites and `.cdt` heatmaps around oriented TSSs (`hg38_TSS.bed` or `sacCer3_TSS.bed`):

```bash
apptainer pull scriptmanager_samtools_1.3.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3

mkdir -p pileups

# 1. Expand oriented TSS coordinates to +/-1000 bp (2000 bp total)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager coordinate-manipulation expand-bed \
    -c 2000 ref/TSS_oriented.bed -o pileups/TSS_2kb.bed

# 2. Pile up fragment midpoints for NFR (<=100 bp) and mono-nucleosome (180-247 bp) BAMs
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis tag-pileup \
    --midpoint --combined --cpu 4 -s 5 \
    -o pileups/atac_nfr_TSS_composite.out \
    -M pileups/atac_nfr_TSS_matrix \
    pileups/TSS_2kb.bed bam/atac_nfr.bam

apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis tag-pileup \
    --midpoint --combined --cpu 4 -s 10 \
    -o pileups/atac_mono_TSS_composite.out \
    -M pileups/atac_mono_TSS_matrix \
    pileups/TSS_2kb.bed bam/atac_mono.bam

# 3. Compute Total-Tag RPM scaling factors from the FULL nuclear library (not the split subset!)
# This preserves the true NFR : mono-nucleosome ratio inside each sample!
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis scaling-factor \
    -t bam/atac_nuclear.bam -o pileups/atac_nuclear_RPM_scale.txt

# 4. Render heatmap PNG
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager figure-generation two-color-heatmap \
    --blue pileups/atac_nfr_TSS_matrix_combined.cdt \
    -o pileups/atac_nfr_TSS_heatmap.png
```

:::important Normalize size-split BAMs by the PARENT library!
When comparing `atac_nfr.bam` and `atac_mono.bam` from the same experiment, **scale both using `atac_nuclear.bam`'s total tag count**—otherwise dividing each subset by its own read count hides genuine biological changes in the NFR-to-nucleosome ratio!
:::

</TabItem>
<TabItem value="dt" label="deepTools (computeMatrix + plotProfile)">

Using **`oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6`** on CPM BigWigs generated in [Genome Browser Tracks](/docs/ATAC-seq/genome-track):

```bash
apptainer exec deeptools_3.5.6.sif computeMatrix reference-point \
  --referencePoint TSS \
  -b 1500 -a 1500 \
  -R ref/TSS_oriented.bed \
  -S tracks/atac_nfr_CPM.bw tracks/atac_mono_CPM.bw \
  --skipZeros \
  -o pileups/atac_TSS_matrix.gz

apptainer exec deeptools_3.5.6.sif plotHeatmap \
  -m pileups/atac_TSS_matrix.gz \
  -out pileups/atac_TSS_heatmap.pdf \
  --colorMap Viridis \
  --samplesLabel "NFR (<=100 bp)" "Mono (180-247 bp)" \
  --refPointLabel "TSS"
```

</TabItem>
</Tabs>

---

## Publication Composites in `CEGRcode/GenoPlotter`

Drag `atac_nfr_TSS_composite.out` and `atac_mono_TSS_composite.out` directly into [**`CEGRcode/GenoPlotter`**](https://github.com/CEGRcode/GenoPlotter) (`local.html`):

- **Color-code size classes** (e.g., teal for NFR `≤100 bp`, slate/purple for mono-nucleosome `180–247 bp`) to produce classic textbook promoter accessibility diagrams.
- **Layer biological replicates or perturbations** (e.g., WT vs. chromatin remodeler depletion) on identical Y-axes to spot NFR collapse or `+1` nucleosome shift.
- **Export vector SVGs** directly from the browser for manuscript panels.

---

## Common Pitfalls

1. **Forgetting to remove `chrM`:** Mitochondrial contamination inflates total read counts and suppresses apparent CPM enrichment across every nuclear promoter and enhancer.
2. **Using `cwpair` on ATAC-seq:** Unlike ChIP-exo, ATAC-seq `5'` ends represent *both* sides of random linker cuts rather than fixed TF exonuclease borders. Always skip `cwpair` (`genetrack --read-mode all`).
3. **Confusing raw fragment midpoints with Tn5 cut sites for motif footprinting:** A narrow TF footprint (`~10–25 bp` dip) disappears if you plot unshifted `100 bp` fragment centers. Use **`+4 / −5 bp` shifted `5'` cut sites** (see [Genome Tracks](/docs/ATAC-seq/genome-track)) when zooming into `FIMO` motifs.
4. **Over-interpreting weak dips at motifs as proof of binding:** Tn5 itself has sequence-specific cleavage bias; compare motif cuts against naked-DNA control estimates or orthogonal [ChIP-exo](/docs/ChIP-exo/pileup) footprints.

---

## Reproducibility

| Component | Exact URI / Source | Status in `EGC-containers` |
| :--- | :--- | :--- |
| **Filtering & Size Splitting** | `oras://ghcr.io/epigenomicscode/egc-containers/aligner_toolkit:1.1` | Published (`samtools 1.21`, `picard 3.1.1`) |
| **Peak & Cut-Site Calling** | `oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0` | Published (`EGC-genetrack 3.0.0`, `MACS3 3.0.4`, `Genrich 0.6.2`) |
| **Pileups & Heatmaps** | `oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3` | Published (`ScriptManager 0.15`, `samtools 1.21`) |
| **Matrix Plotting & BigWigs** | `oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6` | Published (`deepTools 3.5.6`, `python 3.11`) |
| **Composite Plotting** | [`CEGRcode/GenoPlotter`](https://github.com/CEGRcode/GenoPlotter) | Direct `.out` plotting (`local.html`) |
| **Normalization Strategy** | Total-Tag **RPM/CPM** (parent nuclear library) + **`DESeq2`** across replicates (see [Normalization](/docs/Workflows/normalization)) | Record container commit-pinned tags for publications |

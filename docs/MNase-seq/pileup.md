---
sidebar_label: "Dyad calling & TSS phasing"
sidebar_position: 3
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';
import DownloadScriptManager from '../DocComponents/DownloadScriptManager.md';

# MNase-seq Dyad Calling, TSS Phasing & Heatmaps

Once you have verified that your paired-end library contains clean **mono-nucleosomal fragments (`120–180 bp`, `bam/mnase_mono.bam`)** in [Fragment Sizing &amp; V-Plots](/docs/MNase-seq/fragment-sizing), you are ready to:

1. **Call individual nucleosome dyad centers** directly from BAM using **`EGC-genetrack` (`--read-mode midpoint`)** and match them across replicates with **`repmatch`**.
2. **Generate TSS-aligned nucleosome phasing heatmaps and composite curves** using **`ScriptManager`**, **`deepTools`**, and **`CEGRcode/GenoPlotter`**.

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/MNase-seq/fragment-sizing">Previous: Fragment Sizing &amp; V-Plots</Link>
  <Link className="button button--secondary" to="/docs/GenomicFeatures/pileup">Peak-Pileups Relative to TSSs</Link>
  <Link className="button button--secondary" to="/workbench">Open Interactive Workbench</Link>
</div>

---

## Step 1: Call Nucleosome Dyads with `EGC-genetrack` (`peak_calling_toolkit:1.0`)

Because a mono-nucleosome wraps `~147 bp` symmetrically around its **central dyad base pair**, MNase-seq does **not** have opposing Watson/Crick TF exonuclease borders—so we **skip `cwpair`** and call unstranded fragment centers directly using **`EGC-genetrack 3.0.0`** inside **`oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0`** (includes automatic HPC `NUMBA_CACHE_DIR` isolation):

```bash
apptainer pull peak_calling_toolkit_1.0.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0

# Step 1: Call nucleosome dyad midpoints directly from mono-nucleosome BAMs
# (-s 20 smooths slightly fuzzier nucleosomes; -e 140 enforces ~147 bp steric exclusion!)
apptainer exec peak_calling_toolkit_1.0.sif genetrack \
  --read-mode midpoint --min-mapq 20 --proper-pair \
  --min-insert 120 --max-insert 180 \
  -s 20 -e 140 --max-qvalue 0.01 \
  -o mnase_rep1_dyads.gff bam/mnase_rep1_filtered.bam

apptainer exec peak_calling_toolkit_1.0.sif genetrack \
  --read-mode midpoint --min-mapq 20 --proper-pair \
  --min-insert 120 --max-insert 180 \
  -s 20 -e 140 --max-qvalue 0.01 \
  -o mnase_rep2_dyads.gff bam/mnase_rep2_filtered.bam

# Step 2: Match consensus dyads across replicates (--max-span 25 prevents chaining!)
apptainer exec peak_calling_toolkit_1.0.sif repmatch \
  -d 25 --max-span 25 -r 2 --estimate-fdr \
  --output-dir mnase_dyads_matched \
  mnase_rep1_dyads.gff mnase_rep2_dyads.gff
```

**Single-command pipeline equivalent (`--skip-cwpair`):**

```bash
apptainer exec peak_calling_toolkit_1.0.sif egc-genetrack pipeline \
  -o dyads_out/ \
  --read-mode midpoint --min-insert 120 --max-insert 180 \
  -s 20 -e 140 --max-qvalue 0.01 \
  --skip-cwpair --repmatch-distance 25 --repmatch-max-span 25 \
  bam/mnase_rep1_filtered.bam bam/mnase_rep2_filtered.bam
```

### Parameter Rationale for Nucleosomes vs. TFs

| Flag | MNase-seq (Nucleosomes) | ChIP-exo (TF Footprints) | Biological Why |
| :--- | :--- | :--- | :--- |
| **`--read-mode`** | `midpoint` | `read1` | Nucleosome dyad = fragment center; TF border = Read 1 `5'` stop |
| **`-s / --sigma`** | `15–20` | `3–5` | Nucleosome dyads vary naturally by `±10–20 bp` ("fuzziness") |
| **`-e / --exclusion`** | `140` | `20` | Two canonical `147 bp` nucleosomes cannot overlap on the same DNA! |
| **`cwpair`** | **Skip (`--skip-cwpair`)** | **Required** | Unstranded dyad peaks have no W/C border pair |
| **`repmatch --max-span`** | `25` | Optional / `50` | Prevents chaining neighboring nucleosomes across a phased array |

**Key outputs:** `mnase_rep1_dyads.gff` (summit `index=`, tag sum, local background `bg=`, `q`-value), and inside `mnase_dyads_matched/`: `summary.gff` (consensus dyads), `detail.txt` (per-replicate spacing & `DESeq2`-normalized heights), and `orphan.txt` (replicate-only calls).

---

## Step 2: TSS Nucleosome Phasing Heatmaps & BigWig Tracks

<Tabs>
<TabItem value="sm" label="ScriptManager + GenoPlotter (.out — Recommended)" default>

<DownloadScriptManager />

Use **`oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3`** to compute midpoint phasing profiles (`−500 bp` upstream to `+1000 bp` downstream around oriented TSSs) and export `.out` composites for **`CEGRcode/GenoPlotter`**:

```bash
apptainer pull scriptmanager_samtools_1.3.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3

mkdir -p pileups

# 1. Expand oriented TSSs to +/-1000 bp (2000 bp total)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager coordinate-manipulation expand-bed \
    -c 2000 ref/TSS_oriented.bed -o pileups/TSS_2kb.bed

# 2. Pile up mono-nucleosome midpoints (combined unstranded trace)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis tag-pileup \
    --midpoint --combined --cpu 4 -s 10 \
    -o pileups/mnase_mono_TSS_composite.out \
    -M pileups/mnase_mono_TSS_matrix \
    pileups/TSS_2kb.bed bam/mnase_mono.bam

# 3. Compute Total-Tag RPM factor (compare WT vs. remodeler mutant on equal depth)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager read-analysis scaling-factor \
    -t bam/mnase_mono.bam -o pileups/mnase_mono_scale.txt

# 4. Render phasing heatmap PNG (row-sort by +1 nucleosome density or gene expression!)
apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager figure-generation two-color-heatmap \
    --blue pileups/mnase_mono_TSS_matrix_combined.cdt \
    -o pileups/mnase_mono_TSS_heatmap.png
```

</TabItem>
<TabItem value="dt" label="deepTools BigWig + computeMatrix">

Generate a CPM-normalized `1-bp` midpoint BigWig inside **`oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6`** (exact `EGC-containers` recipe; you can also stream directly with `pysam` + `pyBigWig` as shown in [ChIP-seq Tracks](/docs/ChIP-seq/pileup-and-tracks)):

```bash
apptainer pull deeptools_3.5.6.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6

mkdir -p tracks logs pileups

# 1. Centered mono-nucleosome dyad CPM BigWig
apptainer exec deeptools_3.5.6.sif bamCoverage \
  -b bam/mnase_mono.bam \
  -o tracks/mnase_mono_dyad_CPM.bw \
  --outFileFormat bigwig \
  --binSize 1 \
  --minMappingQuality 1 \
  --centerReads \
  --normalizeUsing CPM > logs/mnase_coverage.log 2>&1

# 2. Phasing matrix (-500 bp to +1000 bp around TSS)
apptainer exec deeptools_3.5.6.sif computeMatrix reference-point \
  --referencePoint TSS \
  -b 500 -a 1000 \
  -R ref/TSS_oriented.bed \
  -S tracks/mnase_mono_dyad_CPM.bw \
  --skipZeros \
  -o pileups/mnase_TSS_matrix.gz

# 3. Heatmap + rhythmic +1/+2/+3 phasing profile
apptainer exec deeptools_3.5.6.sif plotHeatmap \
  -m pileups/mnase_TSS_matrix.gz \
  -out pileups/mnase_TSS_phasing.pdf \
  --colorMap Blues \
  --samplesLabel "Mono-nuc dyads (CPM)" \
  --refPointLabel "TSS"
```

</TabItem>
</Tabs>

---

## Interpreting Occupancy vs. Positioning ("Fuzziness")

When comparing wild-type (WT) against a chromatin remodeler mutant (e.g., *isw1Δ*, *chd1Δ*, *rsc*, or *snf2* depletion), separate **two distinct physical changes** on your phasing plot:

- **Occupancy change (peak area / height)**: Fewer cells have a nucleosome anywhere in that window (the curve shrinks vertically without shifting or widening).
- **Positioning / Fuzziness change (peak width / phasing amplitude)**: Nucleosomes are still present at similar density, but spread across a wider range of positions (the `+1`, `+2`, `+3` peaks flatten and fill in the linker valleys).
- **Phase shift (peak center offset)**: The `+1` nucleosome shifts upstream (shrinking the NFR) or downstream (widening the NFR) relative to `TSS = 0 bp`.

Drag WT and mutant `*_TSS_composite.out` files directly into [**`CEGRcode/GenoPlotter`**](https://github.com/CEGRcode/GenoPlotter) (`local.html`) to overlay both curves, adjust smoothing (`10–30 bp`), verify exact peak-to-peak **Nucleosome Repeat Length (NRL)**, and export publication SVGs!

---

## Common Pitfalls

1. **Calling dyads on un-partitioned BAMs containing di-nucleosomes:** Di-nucleosome midpoints fall directly inside linker DNA, creating phantom "nucleosomes" halfway between true `+1` and `+2` positions. Always filter `120–180 bp`!
2. **Using `--exclusion 20` (the ChIP-exo default) for nucleosomes:** With `-e 20`, a single fuzzy nucleosome splits into 2–3 duplicate summits. Use **`-e 140`**!
3. **Confusing raw phasing curves with gene-length or expression groups:** Silent genes show much weaker downstream `+2/+3/+4` phasing than highly transcribed genes—sort your `.cdt` / `plotHeatmap` rows by transcription rate or promoter class.
4. **Assuming A/T-depleted regions lack nucleosomes:** MNase preferentially digests A/T-rich DNA; fragile nucleosomes disappear under aggressive digestion even when present in vivo (compare with [Benzonase-seq](/docs/Benzonase-seq/phasing)).

---

## Reproducibility

| Component | Exact URI / Source | Status in `EGC-containers` |
| :--- | :--- | :--- |
| **Dyad Calling & RepMatch** | `oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0` | Published (`EGC-genetrack 3.0.0`, automatic HPC `NUMBA_CACHE_DIR`) |
| **Pileups & Heatmaps** | `oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3` | Published (`ScriptManager 0.15`, `samtools 1.21`) |
| **BigWigs & Matrices** | `oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6` | Published (`deepTools 3.5.6`, `python 3.11`) |
| **Composite Plotting** | [`CEGRcode/GenoPlotter`](https://github.com/CEGRcode/GenoPlotter) | Direct `.out` plotting (`local.html`) |
| **Normalization Strategy** | Total-Tag **RPM/CPM** & **`DESeq2`** median-of-ratios in `repmatch` (see [Normalization](/docs/Workflows/normalization)) | Record container commit-pinned tags in manuscripts |

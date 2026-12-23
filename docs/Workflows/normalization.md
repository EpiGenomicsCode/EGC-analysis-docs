---
sidebar_label: "Normalization & replicates"
sidebar_position: 1
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';
import NormalizationExplorer from '@site/src/components/workbench/NormalizationExplorer';

# Normalization &amp; Replicate Handling

Comparing chromatin occupancy across replicates, perturbations, or sequencing depths requires separating **technical library differences** (total read depth, background sequencing proportion) from **true biological signal**. Across YEP Reb1 ChIP-exo alone, Replicate 2 (**`12467_filtered.bam`**, **`4,824,767`** Read 1 tags) is **`~3.79×`** deeper than Replicate 1 (**`12141_filtered.bam`**, **`1,272,024`** Read 1 tags)—meaning unnormalized tag heights create nearly a fourfold visual illusion on raw plots.

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/ChIP-exo/pileup">Test Raw vs. RPM in Pileup Studio</Link>
  <Link className="button button--secondary" to="/docs/CrossAssay">Compare Rep 1 vs. Rep 2 Tracks</Link>
</div>

---

## Interactive Normalization Explorer (Start Here)

`<NormalizationExplorer />` below plots the **50 real YEP Reb1 Motif 1 cohorts** (`12141` Rep 1 vs. `12467` Rep 2) across **four live normalization modes** alongside real genome-wide **`NCIS` factors** and **`CEGRcode/GenoPlotter` reference examples** (`33882`, `33883`, `33878`, `32959`):

<NormalizationExplorer />

### Guided Student Experiments (4 Interactive Modes)

Work through the segmented toggle in order (**`Raw Counts`** → **`Total-Tag RPM`** → **`NCIS (Background)`** → **`DESeq2 Median-of-Ratios`**):

1. **`Raw Counts` (`3.79×` Sequencing Depth Illusion):** Start in **`Raw Counts`** and inspect the scatter cloud against the dashed `y = x` diagonal. Every Reb1 motif sits far above `y = x` solely because `12467` (`4,824,767` tags) was sequenced `3.79×` deeper than `12141` (`1,272,024` tags).
2. **`Total-Tag RPM` (Global Depth Scaling):** Click **`Total-Tag RPM`** to scale each library by `10⁶ / Total_Mapped_Tags`. When signal-to-background composition matches cleanly, points swing toward `y = x`.
3. **`NCIS (Background)` (Real Genome-Wide Yeast Bins, `4.23×` Ratio):** Click **`NCIS (Background)`** to inspect the actual genome-wide NCIS calculation comparing **`12467_filtered.bam` vs. `12141_filtered.bam` across `24,139` `500-bp` nuclear yeast bins**:
   - Real `NCIS` finds a **`4.23×` background ratio** across **`75.0%` background bins** (cutoff **`t = 209`**), compared to **`3.79×`** total mapped tags—revealing that `12467` has slightly higher non-specific chromatin background (slightly lower FRiP) than `12141`, placing Rep 2 at `0.74×` per-background enrichment relative to Rep 1.
   - Check the **`GenoPlotter` NCIS Reference Table** (`33882_Swr1_swc3delta` `0.214016`, `33883_Swr1_swc3-177-255delta` `0.300551`, `33878_Swr1_SWR1-TAP` `0.0583486`, `32959_Htz1_swc3D` `0.250795`) to see why NCIS prevents false peak inflation whenever a mutant/degron reduces true global binding while total sequencing depth stays fixed!
4. **`DESeq2 Median-of-Ratios` (Consensus Peak Scaling) + Local Upload:** Switch to **`DESeq2 Median-of-Ratios`** (used inside `EGC-genetrack repmatch` and `diff_omics_r:1.0` `DESeq2`), which matches median peak ratios right onto `y = x`. You can also click **`↑ Upload Data`** in the lab header to load your own 3-column `.tsv`/`.csv` peak-count table (`id, rep1, rep2`) locally in your browser.

---

## Choosing a Normalization Method

| Method | Formula / Idea | When to Use | Tools / Container |
| :--- | :--- | :--- | :--- |
| **Total-Tag RPM / CPM** | Scale counts by `10⁶ / Total_Mapped_Reads` (`-t`) | Biological replicates or samples with stable signal-to-background ratio (e.g., `12141` vs. `12467`) | `scriptmanager_samtools:1.3` (`scaling-factor -t`), `deeptools:3.5.6` (`--normalizeUsing CPM`) |
| **NCIS** (*Normalization of ChIP-seq*) | Estimate scaling factor from **background genomic bins** relative to a control (`-n -c`) | Perturbations or knockdowns where signal drops while total sequenced background reads stay constant or rise | `scriptmanager_samtools:1.3` (`scaling-factor -n -c`) |
| **DESeq2 Median-of-Ratios** | Count tags across consensus peaks and normalize by median ratio per sample | Statistical differential binding across replicate groups (`Replicate 1+2` Condition A vs. Condition B) | `diff_omics_r:1.0` (`DESeq2 1.42.0`, `DiffBind 3.12.0`, `csaw 1.36.0`) |

---

## 1. Total-Tag RPM vs. NCIS vs. DESeq2 (`EGC-containers`)

<Tabs>
<TabItem value="rpm" label="Total-Tag RPM (-t)" default>

When background complexity matches across replicates (such as `12141` vs. `12467` YEP Reb1), compute the total-tag scaling factor (`1e6 / N`) and scale `.cdt` matrices proportionally:

```bash
# Calculate 1e6 / mapped_tags scaling factor for Rep 1 and Rep 2
apptainer exec \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3 \
  scriptmanager read-analysis scaling-factor -t 12141_filtered.bam -o 12141_rpm.txt

apptainer exec \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3 \
  scriptmanager read-analysis scaling-factor -t 12467_filtered.bam -o 12467_rpm.txt

# Apply calculated factor to tag-pileup matrices (.cdt -> scaled .cdt)
SCALE_12141=$(awk '/Scaling factor:/ {print $NF}' 12141_rpm.txt)
apptainer exec \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3 \
  scriptmanager read-analysis scale-matrix \
    -s "${SCALE_12141}" 12141_Motif1_matrix_sense.cdt -o 12141_Motif1_sense_RPM.cdt
```

</TabItem>
<TabItem value="ncis" label="NCIS Background Scaling (-n -c)">

When factor enrichment changes globally across conditions (e.g., `Swr1` / `Htz1` mutants shown in the explorer above), compute **NCIS** factors against a control BAM (`mock_control.bam`) and visualize multi-condition `.out` composites in [**`CEGRcode/GenoPlotter`**](https://github.com/CEGRcode/GenoPlotter):

```bash
# Compute NCIS scaling factor using an Input / IgG / no-tag control BAM
apptainer exec \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3 \
  scriptmanager read-analysis scaling-factor \
    -n -c mock_control.bam \
    12141_filtered.bam \
    -o 12141_ncis.txt
```

</TabItem>
<TabItem value="deseq2" label="DESeq2 / DiffBind Consensus Counting (diff_omics_r:1.0)">

For multi-replicate differential occupancy comparisons, quantify tags inside replicated **consensus peaks** (`EGC-genetrack repmatch` intervals merged across conditions with `bedtools merge`) using **`diff_omics_r:1.0`** (`R 4.3`, `DESeq2 1.42.0`, `DiffBind 3.12.0`, `csaw 1.36.0`):

```bash
apptainer exec \
  oras://ghcr.io/epigenomicscode/egc-containers/diff_omics_r:1.0 \
  Rscript -e '
    library(DESeq2)
    cts <- as.matrix(read.table("consensus_peak_counts.tsv", header=TRUE, row.names=1))
    coldata <- data.frame(condition = factor(c("WT", "WT", "Treated", "Treated")), row.names = colnames(cts))
    dds <- DESeqDataSetFromMatrix(countData = cts, colData = coldata, design = ~ condition)
    dds <- estimateSizeFactors(dds)
    print(sizeFactors(dds))
    dds <- DESeq(dds)
    write.csv(as.data.frame(results(dds)), "differential_binding_deseq2.csv")
  '
```

</TabItem>
</Tabs>

---

## 2. Replicate Handling &amp; Avoiding Circular Selection Bias

1. **Require Replicate Agreement via `EGC-genetrack repmatch`**: On YEP Reb1 **`12141`** (`3,243` pairs) + **`12467`** (`4,140` pairs), `repmatch -d 50 -r 2 --estimate-fdr` retains **`2,634`** replicated binding groups at **`2.1%` empirical spatial FDR** (down from **`99.2%`** unfiltered noise).
2. **Use a Holdout Replicate Whenever Ranking or Filtering `RefPTs`**: Derive peak/motif cohorts or sort orders from **Replicate 1 (`12141`)**, then plot comparative enrichment on **Replicate 2 (`12467`)** to eliminate circular threshold selection bias. Only merge BAMs (`[merge-bam]`) *after* independent replicate QC passes.

---

## Reproducibility

| Component | Exact Image / Source | Notes |
| :--- | :--- | :--- |
| **RPM &amp; NCIS Scaling** | `oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3` | `ScriptManager 0.15` (`scaling-factor -t` / `-n -c`, `scale-matrix`). |
| **CPM Tracks** | `oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6` | `bamCoverage --normalizeUsing CPM`. |
| **Differential Binding (`DESeq2`/`DiffBind`)** | `oras://ghcr.io/epigenomicscode/egc-containers/diff_omics_r:1.0` | `R 4.3`, `DESeq2 1.42.0`, `DiffBind 3.12.0`, `csaw 1.36.0`, `ChIPseeker 1.38.0`. |
| **Composite Plotting** | [`CEGRcode/GenoPlotter`](https://github.com/CEGRcode/GenoPlotter) | Normalized `.out` trace &amp; NCIS comparison (`local.html`). |
| **Replicate Matching (`RepMatch`)** | `oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0` | Bundles `EGC-genetrack 3.0.0` (`repmatch -d 50 -r 2 --normalization deseq`, `cwpair -u 0 -d 80`). |

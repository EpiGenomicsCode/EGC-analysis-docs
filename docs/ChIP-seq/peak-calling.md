---
sidebar_label: "Peak calling & differential binding"
sidebar_position: 2
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';

# ChIP-seq Peak Calling & Differential Binding

Calling peaks turns millions of aligned ChIP-seq fragments into a statistically filtered table of putative protein-bound loci or histone-modified domains. Because sonication bias, GC content, and open chromatin can create false mounds even in the absence of antibody enrichment, reliable ChIP-seq peak calling compares your **IP library** directly against a matched **Input chromatin** (sonicated, un-immunoprecipitated) or **IgG mock IP** control.

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/ChIP-seq/pileup-and-tracks">Next: Pileups &amp; BigWig Tracks</Link>
  <Link className="button button--secondary" to="/docs/GenomicFeatures/meme-motifs">Motif Discovery (MEME + FIMO)</Link>
</div>

---

## Step 1: Alignment, Filtering & Duplicate Marking (`aligner_toolkit:1.1`)

Before calling peaks, filter out unmapped reads, low-quality multi-mappers (which inflate repetitive regions), and PCR duplicates. All alignment and sorting tools are bundled inside **`oras://ghcr.io/epigenomicscode/egc-containers/aligner_toolkit:1.1`** (`bowtie2 2.5.4`, `bwa 0.7.18`, `samtools 1.21`, `picard 3.1.1`).

```bash
# Pull the alignment toolkit container once
apptainer pull aligner_toolkit_1.1.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/aligner_toolkit:1.1

mkdir -p bam qc logs

# Align paired-end ChIP-seq reads, sort, mark duplicates, and filter to MAPQ >= 20
apptainer exec aligner_toolkit_1.1.sif bash -c '
  set -euo pipefail
  bowtie2 -p 8 --very-sensitive --no-mixed --no-discordant \
    -x ref/genome_index -1 fastq/ip_R1.fastq.gz -2 fastq/ip_R2.fastq.gz \
    2> logs/ip_bowtie2.log \
    | samtools sort -@ 4 -o bam/ip_sorted.bam -

  picard MarkDuplicates \
    I=bam/ip_sorted.bam O=bam/ip_marked.bam M=qc/ip_dup_metrics.txt \
    REMOVE_DUPLICATES=false VALIDATION_STRINGENCY=LENIENT

  # Keep properly paired, primary, non-duplicate reads with MAPQ >= 20
  samtools view -@ 4 -b -f 2 -F 1804 -q 20 bam/ip_marked.bam > bam/ip_filtered.bam
  samtools index -@ 4 bam/ip_filtered.bam
  samtools flagstat bam/ip_filtered.bam > qc/ip_flagstat.txt
'
```

Repeat the identical command for your **Input control** (`input_R1.fastq.gz` / `input_R2.fastq.gz` → `bam/input_filtered.bam`) and every biological replicate.

:::tip Why use `-F 1804`?
SAM flag `1804` combines unmapped read (`0x4`), unmapped mate (`0x8`), secondary alignment (`0x100`), QC-failed (`0x200`), and duplicate (`0x400`). Excluding those bits alongside `-f 2` (proper pair) ensures every remaining read belongs to a unique, high-confidence chromatin fragment.
:::

---

## Step 2: Narrow vs. Broad Peak Calling (`peak_calling_toolkit:1.0`)

All recommended ChIP-seq peak callers are pre-packaged together inside **`oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0`** (`MACS3 3.0.4`, `MACS2 2.2.9.1`, `epic2 0.0.54`, `HOMER 5.1`, `MultiGPS 0.74`, and `EGC-genetrack 3.0.0` — see [Containers Catalog](/docs/Workflows/containers)). Pull it once:

```bash
apptainer pull peak_calling_toolkit_1.0.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0
```

<Tabs>
<TabItem value="narrow" label="Narrow Peaks (MACS3 — TFs, H3K4me3, H3K27ac)" default>

Use **narrow peak mode** for transcription factors, cofactors, and sharp promoter/enhancer marks. For paired-end data, pass **`-f BAMPE`** so `MACS3` uses the true sequenced fragment lengths instead of estimating a single-end shift (`d`).

```bash
mkdir -p peaks logs

# Call narrow paired-end peaks with matched Input control
apptainer exec peak_calling_toolkit_1.0.sif macs3 callpeak \
  -t bam/ip_filtered.bam \
  -c bam/input_filtered.bam \
  -f BAMPE \
  -g hs \
  -q 0.01 \
  --keep-dup auto \
  -n tf_rep1 \
  --outdir peaks/ \
  2> logs/macs3_tf_rep1.log
```

**Primary output:** `peaks/tf_rep1_peaks.narrowPeak` (BED6+4 with `fold_enrichment`, `-log10(p)`, `-log10(q)`, and `summit` offset) and `peaks/tf_rep1_summits.bed` (`1-bp` binding summits ideal for [MEME motif discovery](/docs/GenomicFeatures/meme-motifs)).

</TabItem>
<TabItem value="broad" label="Broad Domains (MACS3 --broad / epic2)">

Histone modifications covering entire gene bodies or Polycomb domains (`H3K27me3`, `H3K36me3`, `H3K9me3`) lack a single sharp summit. Use **`macs3 callpeak --broad`** or **`epic2`** (the modern SICER successor, also bundled in `peak_calling_toolkit:1.0`):

```bash
# Option A: MACS3 broad domain calling
apptainer exec peak_calling_toolkit_1.0.sif macs3 callpeak \
  -t bam/h3k27me3_rep1.bam \
  -c bam/input_filtered.bam \
  -f BAMPE \
  -g hs \
  --broad \
  --broad-cutoff 0.1 \
  -q 0.05 \
  --keep-dup auto \
  -n h3k27me3_rep1 \
  --outdir peaks/ \
  2> logs/macs3_h3k27me3_rep1.log

# Option B: epic2 (optimized for diffuse broad histone domains)
apptainer exec peak_calling_toolkit_1.0.sif epic2 \
  -t bam/h3k27me3_rep1.bam \
  -c bam/input_filtered.bam \
  --chromsizes ref/hg38.chrom.sizes \
  --effective-genome-fraction 0.85 \
  --guess-bampe \
  --bin-size 200 --gaps-allowed 3 \
  -o peaks/h3k27me3_epic2_domains.bed
```

**Primary output:** `peaks/h3k27me3_rep1_peaks.broadPeak` (BED6+3), `peaks/h3k27me3_rep1_peaks.gappedPeak`, or `peaks/h3k27me3_epic2_domains.bed`.

</TabItem>
<TabItem value="macs2" label="Legacy MACS2 (Reproducing Published Peaks)">

If reproducing an older workflow originally run with `MACS2`, invoke `macs2 2.2.9.1` directly from the same **`peak_calling_toolkit_1.0.sif`** image:

```bash
apptainer exec peak_calling_toolkit_1.0.sif macs2 callpeak \
  -t bam/ip_filtered.bam \
  -c bam/input_filtered.bam \
  -f BAMPE \
  -g hs \
  -q 0.01 \
  --keep-dup auto \
  -n tf_rep1 \
  --outdir peaks/
```

</TabItem>
</Tabs>

### Essential `callpeak` Parameter Reference

| Flag | Recommended Setting | Meaning & Biological Rationale |
| :--- | :--- | :--- |
| **`-f`** | `BAMPE` (PE) or `BAM` (SE) | `BAMPE` computes exact paired-end fragment coverage; `BAM` estimates fragment shift from strand cross-correlation (add `--nomodel --extsize 200` if model building fails). |
| **`-g`** | `hs` / `mm` / `ce` / `dm` / `1.2e7` | Effective mappable genome size (`hs` = human `2.7e9`, `mm` = mouse `1.87e9`, *S. cerevisiae* `sacCer3` = `1.2e7`). Wrong `-g` drastically distorts *p*-values and *q*-values! |
| **`-q`** | `0.01` (narrow) / `0.05` (broad) | Benjamini–Hochberg FDR cutoff applied to the local Poisson test against Input/background. |
| **`--broad` / `--broad-cutoff`** | `--broad --broad-cutoff 0.1` | Links enriched regions into broad chromatin blocks for spreading histone marks. |
| **`--keep-dup`** | `auto` or `all` (if pre-deduped) | Since Step 1 already removed PCR duplicates via Picard, use `--keep-dup all` if you expect very high true coverage (e.g., compact yeast genomes), or `auto` otherwise. |
| **`-c`** | Matched `input_filtered.bam` | Controls for sonication bias, copy-number variations, and open-chromatin background. |

:::tip Optional: Peak Calling with `EGC-genetrack` (Unpaired Fragment Midpoints)
For sharp ChIP-seq transcription factors in compact genomes (like *S. cerevisiae*), you can also call fragment-center summits directly from BAM with [`EpiGenomicsCode/EGC-genetrack`](https://github.com/EpiGenomicsCode/EGC-genetrack) bundled inside **`peak_calling_toolkit_1.0.sif`**:
`apptainer exec peak_calling_toolkit_1.0.sif genetrack --read-mode midpoint -s 15 -e 100 --control bam/input_filtered.bam --max-qvalue 0.01 -o tf_peaks.gff bam/ip_filtered.bam`
:::

---

## Step 3: Post-Calling QC — Blacklist Filtering & FRiP Score (`bedtools:2.31.1`)

High-signal artifact regions (centromeres, satellite repeats, collapsed genome repeats) produce false peaks even in strong datasets. Remove ENCODE blacklist intervals and compute **FRiP (Fraction of Reads in Peaks)** to quantify enrichment quality:

```bash
apptainer pull bedtools_2.31.1.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1

# 1. Remove blacklist artifact regions
apptainer exec bedtools_2.31.1.sif \
  bedtools intersect -v -a peaks/tf_rep1_peaks.narrowPeak -b ref/blacklist.bed \
  > peaks/tf_rep1_clean.narrowPeak

# 2. Compute FRiP = (reads overlapping peaks) / (total filtered mapped reads)
TOTAL_READS=$(apptainer exec aligner_toolkit_1.1.sif samtools view -c bam/ip_filtered.bam)
READS_IN_PEAKS=$(apptainer exec bedtools_2.31.1.sif \
  bedtools intersect -u -a bam/ip_filtered.bam -b peaks/tf_rep1_clean.narrowPeak \
  | apptainer exec aligner_toolkit_1.1.sif samtools view -c -)
echo "FRiP: ${READS_IN_PEAKS} / ${TOTAL_READS}"
```

**ENCODE rule-of-thumb benchmarks:**
- **TF ChIP-seq:** FRiP ≥ `0.01` (`1%`) minimum; strong antibodies routinely reach `0.05–0.30+`.
- **Promoter histone marks (`H3K4me3`, `H3K27ac`):** FRiP ≥ `0.05–0.40`.
- **Low FRiP (`< 0.01`) with thousands of peaks:** Often indicates poor antibody specificity, insufficient crosslinking, or high PCR duplication—inspect browser tracks before running downstream tests.

---

## Step 4: Annotation & Differential Binding (`diff_omics_r:1.0`)

Never claim a binding site is "gained" or "lost" between two conditions simply by Venn-diagramming peak lists (`peak present in A, absent in B`)—a peak sitting just above `q = 0.01` in Condition A and just below in Condition B will look falsely differential! Instead, test **replicate-aware read counts** using **`DiffBind`**, **`csaw`**, and **`DESeq2`** (plus **`ChIPseeker`** for TSS/gene-body annotation), all pre-installed in **`oras://ghcr.io/epigenomicscode/egc-containers/diff_omics_r:1.0`** (`R 4.3`, `DiffBind 3.12.0`, `csaw 1.36.0`, `DESeq2 1.42.0`, `ChIPseeker 1.38.0`).

```bash
apptainer pull diff_omics_r_1.0.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/diff_omics_r:1.0
```

Prepare a `samples.csv` sheet listing `SampleID,Tissue,Factor,Condition,Replicate,bamReads,ControlID,bamControl,Peaks,PeakCaller`, then run:

```r
# diffbind_and_annotate.R — run via:
# apptainer exec diff_omics_r_1.0.sif Rscript diffbind_and_annotate.R
library(DiffBind)
library(ChIPseeker)

# 1. Load replicates, build consensus peakset, and count reads
db <- dba(sampleSheet = "samples.csv")
db <- dba.count(db, bUseSummarizeOverlaps = TRUE, summits = 200)

# 2. Normalize (DESeq2/RLE library-size factors; no exogenous controls required)
db <- dba.normalize(db, normalize = DBA_NORM_NATIVE, method = DBA_DESEQ2)

# 3. Contrast Treated vs. Control and extract significant sites (FDR < 0.05)
db <- dba.contrast(db, categories = DBA_CONDITION, minMembers = 2)
db <- dba.analyze(db, method = DBA_DESEQ2)
res_gr <- dba.report(db, th = 0.05, bUsePval = FALSE)

# Save differential table for downstream GSEA / motif enrichment
write.table(
  as.data.frame(res_gr),
  file = "peaks/diffbind_treated_vs_ctrl.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)

# 4. Annotate consensus peaks relative to genomic features (TxDb required for your species)
# Example: library(TxDb.Hsapiens.UCSC.hg38.knownGene)
# peak_anno <- annotatePeak(res_gr, TxDb = TxDb.Hsapiens.UCSC.hg38.knownGene,
#                           tssRegion = c(-3000, 3000))
# plotAnnoPie(peak_anno)
```

For **broad histone domains** without fixed consensus widths, prefer **`csaw`** (windowed counts + `edgeR` quasi-likelihood dispersion) inside the same `diff_omics_r:1.0` container—see [Normalization & Replicates](/docs/Workflows/normalization) for choosing between `DESeq2` median-of-ratios, Total-Tag RPM/CPM, and `NCIS`.

### Downstream Recommendations: ssTF Motifs vs. Universal Feature Pileups

- **Sequence-specific transcription factors (ssTFs) — run De Novo Motif Discovery (`MEME` + `FIMO`):** Extract `±30–100 bp` genomic sequences centered on your top narrow `MACS3` summits (`peaks/tf_rep1_summits.bed`) using `bedtools getfasta`, discover the consensus binding motif with `MEME`, and scan the genome with `FIMO` to separate bound vs. unbound sites—follow [**De Novo Motif Discovery (`MEME` + `FIMO`)**](/docs/GenomicFeatures/meme-motifs).
- **Broad histone modifications & chromatin remodelers:** Typically **skip de novo motif discovery** (they lack a single direct DNA recognition sequence) and proceed directly to feature-anchored profiles.
- **ALL ChIP-seq targets (universal step):** Run [**Peak-Pileups Relative to Genomic Features**](/docs/GenomicFeatures/pileup) to quantify how called peaks distribute around TSS, Promoter, TES, or enhancer landmarks.

---

## Common Pitfalls

1. **Calling peaks without a matched Input/IgG control:** Open chromatin at active promoters naturally yields ~2–5× more sonicated reads even without antibody binding, causing false-positive peaks.
2. **Wrong effective genome size (`-g`):** Using `-g hs` on a yeast (`1.2e7`) or *Drosophila* (`dm`) dataset dramatically skews background `λ` and produces inflated peak lists.
3. **Treating Venn-diagram overlaps as differential binding:** Always test count differences across ≥2 biological replicates with `DiffBind` (`DESeq2`) or `csaw` (`edgeR`).
4. **Skipping blacklist filtering:** Unmasked centromeric/satellite repeats absorb mis-mapped reads and dominate top-ranked peak lists and `MEME` motif searches.
5. **Forgetting to separate narrow vs. broad marks:** Calling `H3K27me3` in narrow mode shatters continuous repressed domains into hundreds of tiny disconnected fragments.

---

## Reproducibility

| Component | Exact URI / Version | Status in `EGC-containers` |
| :--- | :--- | :--- |
| **Alignment & Filtering** | `oras://ghcr.io/epigenomicscode/egc-containers/aligner_toolkit:1.1` | Published (`bowtie2 2.5.4`, `samtools 1.21`, `picard 3.1.1`) |
| **Peak Calling (`MACS3`, `epic2`, `MACS2`, `EGC-genetrack`)** | `oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0` | Published (`MACS3 3.0.4`, `epic2 0.0.54`, `MACS2 2.2.9.1`, `EGC-genetrack 3.0.0`, `HOMER 5.1`, `MultiGPS 0.74`) |
| **Blacklist / FRiP Arithmetic** | `oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1` | Published (`bedtools 2.31.1`; also bundled in `peak_calling_toolkit:1.0`) |
| **Differential Binding & Annotation** | `oras://ghcr.io/epigenomicscode/egc-containers/diff_omics_r:1.0` | Published (`R 4.3`, `DiffBind 3.12.0`, `csaw 1.36.0`, `DESeq2 1.42.0`, `ChIPseeker 1.38.0`) |
| **Normalization Strategy** | Matched Input/IgG control + `DESeq2` median-of-ratios (see [Normalization](/docs/Workflows/normalization)) | Record `apptainer inspect --labels` and commit-pinned tags for manuscripts |

---
sidebar_position: 2
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';
import GeneTrackCWPairLab from '@site/src/components/workbench/GeneTrackCWPairLab';

# Peak-Calling (EGC-genetrack + CWPair)

**GeneTrack + CWPair** is a strand-separated peak-calling and peak-pairing pipeline engineered for high-resolution **ChIP-exo** data. This tutorial walks through the **Yeast Epigenome Project (YEP)** **Reb1** ChIP-exo dataset (`sacCer3`, samples **`12141`** and **`12467`**) using the modernized **`EpiGenomicsCode/EGC-genetrack` (`v3.0.0`)** toolkit—starting with an interactive 4-stage browser lab before reproducing the full real-data pipeline on your own machine or cluster.

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/ChIP-exo/pileup">Next: Tag Pileups &amp; Heatmaps</Link>
  <Link className="button button--secondary" to="/workbench">Open Full Workbench</Link>
</div>

---

## Interactive In-Browser Lab (Start Here)

Before running any command locally, inspect how **`EGC-genetrack` (`v3.0.0`)** detects strand-specific `5'` exonuclease borders and pairs them into bound Reb1 footprints directly inside your browser. The workbench below is preloaded with **real YEP Reb1 ChIP-exo Read 1 `5'` tags** from **`12141_filtered.bam`** (`1,272,024` Read 1 tags) and **`12467_filtered.bam`** (`4,824,767` Read 1 tags) at two real `sacCer3` loci:

- **`chr3_tandem`** (`chr3:178,700–179,550`): Two tandemly bound Reb1 motifs (`GGCCGGGTAATA` at `chr3:178,914` `-`, `ATCCGGGTAATG` at `chr3:179,309` `+`, separated by `395 bp`) upstream of `TSS 31766` (`chr3:179,413` `+`), compared against `ChExMix` (`178,914`, `179,298`) and `RepMatch` (`178,924`, `179,303`, `179,309`).
- **`chr12_divergent`** (`chr12:40,200–40,950`): Rank #4 genome-wide Reb1 site (`ATCCGGGTAATA` at `chr12:40,556` `-`) organizing two divergent promoters (`TSS 30216` at `40,438` `-` and `TSS 30149` at `40,657` `+`).

Work through the **four sequential live stages** in `<GeneTrackCWPairLab />` (`1. Raw Reads` → **Run GeneTrack Calling →** → `2. GeneTrack Calling` → **Run CWPair Peak-Pairing →** → `3. CWPair Pairing` → **Run RepMatch (Replicates) →** → `4. RepMatch Replicates`):

<GeneTrackCWPairLab />

### Guided Student Experiments

1. **Stage 1 → Stage 2 — Live Gaussian Smoothing (`-s`), Exclusion (`-e`), &amp; Read Threshold (`-F`)**
   - On **`1. Raw Reads`**, inspect unsmoothed `12141` Read 1 `5'` Watson (`+`) and Crick (`-`) exonuclease walls on **`chr3_tandem`** or **`chr12_divergent`**, then click **`Run GeneTrack Calling →`**.
   - Inside **`2. GeneTrack Calling`**, drag **`-s`** (`1–15`), **`-e`** (`6–45`), and **`-F`** (`0–40`) and watch the Gaussian smoothing envelopes and called strand peaks **update dynamically in real time**:
     - Increasing **`-s`** toward `15` merges fine exonuclease walls into broader envelopes; lowering **`-e`** below `10` creates redundant shoulder peaks (`~10–15 bp` apart) along the same protection shadow.
   - Click **`Run CWPair Peak-Pairing →`** to carry your live Stage 2 peaks directly into strand pairing.

2. **Stage 3 — `CWPair` Pairing Window (`-u 0`/`-d 80`), Mode (`-m`), and Live Filtering (`--max-qvalue` &amp; `-P` Min Pair Score)**
   - Inside **`3. CWPair Pairing`**, start with defaults (**`-u 0`**, **`-d 80`**, **`--max-qvalue 0.01`**) and experiment live with method **`-m`** (`optimal`, `mode`, `closest`, `largest`), search window **`-u`/`-d`**, **`--max-qvalue`**, and the **`-P` Min Pair Score slider (`0–160`)**:
     - Tightening `-d` toward `15` drops legitimate `25–50 bp` Reb1 footprints into unpaired orphans (`×`).
     - Changing **`--max-qvalue`** or dragging **`-P`** immediately moves weak pairs into **muted dashed `filteredPairs`** (displayed directly on the plot and badged in the pair table so you can inspect every filtered call's `score` and `q-value`).
     - Across the full `sacCer3` YEP Reb1 dataset, filtering *after* `cwpair` with `--max-qvalue 0.01` rescues strand-imbalanced footprints where one exonuclease wall is taller than its partner—boosting Motif 1 recall from **90.5% → 96.6%** (`+33` motifs in `12141`) and **95.1% → 97.8%** (`+15` motifs in `12467`), and rescuing up to **`+56`** motifs after 2-replicate `repmatch` at **`2.1%` empirical spatial FDR** (versus `99.2%` unfiltered).
   - Switch loci to **`chr12_divergent`** (`chr12:40,556` Reb1 motif sitting between divergent `TSS 30216` and `TSS 30149`) to verify promoter-centered pairing, then click **`Run RepMatch (Replicates) →`**.

3. **Stage 4 — Live `RepMatch` Consensus Calling Across `12141` (Rep 1) &amp; `12467` (Rep 2)**
   - Inside **`4. RepMatch Replicates`**, view **Rep 1 (`12141`)** and **Rep 2 (`12467`)** aligned in the Dual-Replicate Consensus SVG with Δbp bridges and replicate orphans (`×`).
   - Toggle **`-d` Matching Distance (`5–100 bp`)**, **`-m` (`closest` | `largest`)**, **`-r` (`2 — Consensus Both` | `1 — Union`)**, and **`--normalization` (`deseq` | `legacy`)** to see how DESeq2 size-factor normalization reconciles Rep 2 (`4.82M` tags) with Rep 1 (`1.27M` tags) before exporting RepMatch `.gff`/`.txt`.

:::tip Which Step Comes After Peak Calling?
Always follow peak calling with **[Peak-Pileups Relative to Genomic Features](/docs/GenomicFeatures/pileup)** (to see how binding peaks distribute around `TSSs`, promoters, and `TESs` regardless of factor class). If your target is a **sequence-specific transcription factor (ssTF)** like Reb1, also run **[De Novo Motif Discovery (`MEME` + `FIMO`)](/docs/GenomicFeatures/meme-motifs)**; broad chromatin remodelers, histones, and RNA Pol II generally skip motif discovery.
:::

---

## Understanding the `EGC-genetrack` ChIP-exo Workflow

In **ChIP-exo**, $\lambda$-exonuclease trims each formaldehyde-crosslinked DNA strand `5' → 3'` until it stalls against the bound protein surface. Plotting only the **`5'` end of Read 1** yields two sharp, opposing strand walls bracketing the binding site:

- **Watson (`+` / Forward) peaks** mark the left exonuclease stop boundary.
- **Crick (`-` / Reverse) peaks** mark the right exonuclease stop boundary (`C - W > 0`, typically `15–50 bp` for Reb1).

```text
5'  ========[Read 1 + wall]======>   [  Reb1 Motif  ]   <======[Read 1 - wall]========  3'
                                        ^ midpoint
```

**`EpiGenomicsCode/EGC-genetrack` (`v3.0.0`)** modernizes the classic three-stage ChIP-exo peak-calling workflow in Python (`>= 3.10`) with a **native BGZF + Numba direct BAM/CRAM/SAM reader**—no Perl/Galaxy wrappers, no Python 2 dependencies, and **no manual intermediate `.scidx` conversion required**:

1. **`genetrack`**: Reads indexed `.bam` (or `.scidx`/`.bed`/`.cram`/`.sam`) directly, extracts strand-specific `5'` tag positions, smooths counts with a Gaussian kernel (`-s`), filters shoulders (`-e`) and weak signals (`-F`), and outputs stranded peaks (`.gff`).
2. **`cwpair`**: Pairs forward (`W`) and reverse (`C`) peaks across strands within `[-u, +d]` (default `-u 0 -d 80`), computes binomial/Poisson significance, applies `--max-qvalue` post-pairing FDR filtering, and writes summary (`S_*.gff`), paired (`P_*.txt`), and filtered (`F_*.gff`) tables.
3. **`repmatch`**: Matches paired replicate midpoints within `-d` (default `50 bp`) across `-r` replicates and estimates empirical spatial FDR (`--estimate-fdr`).

---

## Step 1: Download Real YEP Reb1 Data

We will analyze **Replicate 1 (`12141`)** and **Replicate 2 (`12467`)** of *S. cerevisiae* **Reb1** in rich media (**YPD / YEP**, `sacCer3`) from the [Yeast Epigenome Project](https://www.yeastepigenome.org/).

1. Visit [https://www.yeastepigenome.org](https://www.yeastepigenome.org) and click **Search** or **Explore Factors**.

![YEP Home](./image/peak-calling/download-yep-home.png)

2. Search for **Reb1** and select the YPD Reb1 ChIP-exo dataset (`12141` and `12467`).

![YEP Reb1 Search](./image/peak-calling/download-yep-reb1.png)

3. Open the metadata view and download the aligned, deduplicated **`sacCer3` BAM files** and **`.bai` indexes**:
   - **`12141_filtered.bam`** (+ `12141_filtered.bam.bai`, `1,272,024` Read 1 tags)
   - **`12467_filtered.bam`** (+ `12467_filtered.bam.bai`, `4,824,767` Read 1 tags)

![YEP Reb1 Metadata](./image/peak-calling/download-yep-reb1-metadata.png)

Verify both BAMs are sorted and indexed before running multi-threaded reads (using `samtools` or ScriptManager `[bam-indexer]`):

```bash
samtools quickcheck 12141_filtered.bam 12467_filtered.bam
ls -lh 12141_filtered.bam* 12467_filtered.bam*
```

---

## Step 2: Pull `peak_calling_toolkit:1.0` (or Install Locally)

The recommended reproducible path is pulling **`peak_calling_toolkit:1.0`** from [`EpiGenomicsCode/EGC-containers`](https://github.com/EpiGenomicsCode/EGC-containers), which ships **`EGC-genetrack 3.0.0`** preconfigured with `NUMBA_CACHE_DIR` isolation alongside **`samtools`** and **`bedtools`**:

<Tabs>
<TabItem value="container" label="Recommended: Apptainer Container (peak_calling_toolkit:1.0)" default>

```bash
apptainer pull peak_calling_toolkit_1.0.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0

# Confirm CLI entrypoint inside the immutable container
apptainer exec peak_calling_toolkit_1.0.sif egc-genetrack --version
```

</TabItem>
<TabItem value="venv" label="Local Laptop / Dev (Python >= 3.10 venv)">

```bash
python3 -m venv egc-genetrack-env
source egc-genetrack-env/bin/activate

pip install --upgrade pip
pip install "git+https://github.com/EpiGenomicsCode/EGC-genetrack.git@v3.0.0"

# Confirm CLI entrypoints
egc-genetrack --version
```

:::note Optional `samtools` Support
Adding `samtools` in your `PATH` (for example via `conda` or cluster modules) is optional; `EGC-genetrack` includes a built-in native BGZF + Numba BAM reader, and automatically uses `samtools` when reading `.cram`/`.sam` or using multi-threaded decompression (`-t > 1`).
:::

</TabItem>
</Tabs>

---

## Step 3: Run Peak Calling, Pairing, and Replicate Matching

Execute **`EGC-genetrack`** inside `peak_calling_toolkit_1.0.sif` either as a **single end-to-end pipeline** (`egc-genetrack pipeline`) or as **individual subcommands** (`genetrack` → `cwpair` → `repmatch`) when tuning parameters (on local Python `venv` installs, omit the `apptainer exec peak_calling_toolkit_1.0.sif` prefix):

<Tabs>
<TabItem value="pipeline" label="Recommended: Single-Command Pipeline" default>

```bash
apptainer exec peak_calling_toolkit_1.0.sif egc-genetrack pipeline \
  -o results/reb1_yep \
  -s 5 \
  -e 20 \
  -F 1 \
  --cwpair-up 0 \
  --cwpair-down 80 \
  --cwpair-max-qvalue 0.01 \
  --repmatch-distance 50 \
  --repmatch-estimate-fdr \
  12141_filtered.bam \
  12467_filtered.bam
```

On the real YEP Reb1 dataset (`12141` + `12467`), this full end-to-end run completes in **`~2.7 seconds`** (`~330 MB` peak RSS) and produces **`3,243`** Rep 1 pairs (`12141`), **`4,140`** Rep 2 pairs (`12467`), and **`2,634`** replicated `RepMatch` groups at **`2.1%` empirical spatial FDR**.

</TabItem>
<TabItem value="stepwise" label="Step-by-Step Subcommands (genetrack → cwpair → repmatch)">

```bash
mkdir -p peaks cwpair_rep1 cwpair_rep2 repmatch_out

# 1. Strand-specific GeneTrack peak calling directly from BAMs
apptainer exec peak_calling_toolkit_1.0.sif \
  genetrack -s 5 -e 20 -F 1 -o peaks/rep1_12141.gff 12141_filtered.bam
apptainer exec peak_calling_toolkit_1.0.sif \
  genetrack -s 5 -e 20 -F 1 -o peaks/rep2_12467.gff 12467_filtered.bam

# 2. Watson–Crick pairing (-u 0 -d 80) + post-pairing Q-value filtering
apptainer exec peak_calling_toolkit_1.0.sif \
  cwpair -u 0 -d 80 --max-qvalue 0.01 --output-dir cwpair_rep1 peaks/rep1_12141.gff
apptainer exec peak_calling_toolkit_1.0.sif \
  cwpair -u 0 -d 80 --max-qvalue 0.01 --output-dir cwpair_rep2 peaks/rep2_12467.gff

# 3. Replicate matching + empirical spatial FDR estimation
apptainer exec peak_calling_toolkit_1.0.sif \
  repmatch -d 50 -r 2 --estimate-fdr \
    --output-dir repmatch_out \
    cwpair_rep1/S_rep1_12141.gff \
    cwpair_rep2/S_rep2_12467.gff
```

</TabItem>
</Tabs>

### Parameter Reference (`v3.0.0`)

| Tool | Key Flags | Default / Recommended | Biological Meaning |
| :--- | :--- | :--- | :--- |
| `genetrack` | `-s` (sigma) | `5` | Gaussian smoothing width (`bp`). Increase slightly for broad complexes; keep `3–5` for sharp ChIP-exo TF borders. |
| `genetrack` | `-e` (exclusion) | `20` | Minimum `bp` between called peaks on the *same* strand (`4 × sigma` rule of thumb) to remove shoulder ripples. |
| `genetrack` | `-F` (filter) | `1` | Minimum read count threshold before calling a candidate strand peak. |
| `cwpair` | `-u`, `-d` | `0`, `80` | Upstream (`C - W < 0`) and downstream (`C - W > 0`) pairing window limits (`bp`). |
| `cwpair` | `-m` (method) | `optimal` | Pairing disambiguation rule (`optimal`, `mode`, `closest`, `largest`). |
| `cwpair` | `-P`, `--max-qvalue` | `0`, `0.01` | Post-pairing minimum `W+C` score filter (`-P`) and Benjamini–Hochberg FDR cutoff applied *after* strand pairing. |
| `repmatch` | `-d`, `-r` | `50`, `2` | Maximum midpoint distance (`bp`) across at least `r` replicates. |

### Interpreting `CWPair` Outputs (`S_`, `P_`, `F_`)

- **`S_*.gff` (Summary GFF)**: Final paired binding midpoints (`chr`, `midpoint`, combined `W + C` tag score, `C - W` distance, and pair `q`-value). **Use this file as input to `repmatch`, [`MEME`/`FIMO` motif discovery](/docs/GenomicFeatures/meme-motifs), and [TSS feature pileups](/docs/GenomicFeatures/pileup).**
- **`P_*.txt` (Paired Table)**: Tab-delimited table listing individual Watson and Crick coordinates alongside the calculated midpoint and strand ratio:

![CWPair Paired Output](./image/peak-calling/cwpair_output_P.png)

- **`F_*.gff` (Final Summary)**: Distribution statistics (including median `C - W` footprint distance, useful for verifying your `-u`/`-d` bounds match the TF footprint):

![CWPair Final Summary](./image/peak-calling/cwpair_output_F.png)

---

## Step 4: Inspect Calls in a Genome Browser (Optional Track Export)

Once `repmatch` and `cwpair` finish, load **`S_rep1_12141.gff`** (`CWPair` midpoints) and your replicate GFFs into **IGV** (`sacCer3`) alongside stranded signal tracks. For fast bigWig or bedGraph coverage tracks directly from BAMs, run ScriptManager's `[tag-pileup]` or `EGC-containers` `ucsc_kent_toolkit:1.0` (`bedGraphToBigWig`) rather than converting peaks back to `.scidx`:

```bash
# Example: inspect RepMatch GFF peak calls around chr12_divergent (chr12:40200-40950)
awk '$1 == "chr12" && $4 >= 40200 && $5 <= 40950' cwpair_rep1/S_rep1_12141.gff
```

You should see paired Reb1 midpoints aligning directly over the `sacCer3` **`ATCCGGGTAATA`** motif (`chr12:40,556`), cleanly centered between the Watson and Crick Read 1 exonuclease borders:

![IGV Reb1 Browser View](./image/peak-calling/IGV_BrowserShot.png)

:::tip Legacy `.scidx` Conversions Are Not Required
If you specifically need a legacy `.scidx` tabular matrix for archival workflows, ScriptManager (`v0.15`) provides **BAM Format Converter → BAM to scIdx**, though **`EGC-genetrack` (`v3.0.0`) reads `.bam` natively and does not use `.scidx` in standard runs**.
:::

---

## Reproducibility

| Component | Exact Version / Identifier | Notes |
| :--- | :--- | :--- |
| **Peak Caller & Pairer** | [`EpiGenomicsCode/EGC-genetrack`](https://github.com/EpiGenomicsCode/EGC-genetrack) `v3.0.0` | Native BGZF + Numba BAM reader; requires Python `>= 3.10`. |
| **Reference Genome** | *S. cerevisiae* `sacCer3` | Coordinates verified against YEP `12141` & `12467`. |
| **Benchmark Dataset** | YEP Reb1 ChIP-exo `12141_filtered.bam` (`1,272,024` R1 tags) & `12467_filtered.bam` (`4,824,767` R1 tags) | Yielded `3,243` Rep 1 pairs, `4,140` Rep 2 pairs, `2,634` RepMatch groups at `2.1%` empirical spatial FDR. |
| **Container Image (`EGC-containers`)** | `oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0` | Bundles `EGC-genetrack 3.0.0` (`egc-genetrack`, `genetrack`, `cwpair`, `repmatch`), `samtools`, `bedtools`, and automatic `NUMBA_CACHE_DIR` isolation. |

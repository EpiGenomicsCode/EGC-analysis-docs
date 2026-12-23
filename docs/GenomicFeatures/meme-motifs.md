---
sidebar_position: 3
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';
import MemeMotifLab from '@site/src/components/workbench/MemeMotifLab';

# De Novo Motif Discovery (MEME + FIMO)

Once **`EGC-genetrack` + `CWPair`** pinpoints ChIP-exo binding midpoints to single-base-pair resolution, **de novo motif discovery (`MEME`)** recovers the underlying sequence consensus directly from narrow peak windows, **`FIMO`** scans the entire reference genome for candidate motif hits, and **bound vs. unbound partitioning** separates true in vivo binding sites from un-occupied genomic sequences.

This tutorial demonstrates the end-to-end motif workflow on **real YEP Reb1 ChIP-exo (`12141`, `sacCer3`)**, stepping interactively through **`12141_MEME_Motifs.txt`** (`MOTIF 1: ATCCGGGTAACA`, `E = 6.6e-445`) and all **`1,499` genome-wide `FIMO` hits** (`549` bound vs. `950` unbound), then reproducing the run with **`EGC-containers` (`bedtools:2.31.1`, `scriptmanager_samtools:1.3`, `meme:5.5.8`, `meme_mpi:5.5.8`)**.

<div className="doc-btn-row">
  <Link className="button button--primary" to="/docs/GenomicFeatures/four-color">Next: Four-Color Sequence Plots</Link>
  <Link className="button button--secondary" to="/docs/CrossAssay/">Multi-Omic Analysis Integration</Link>
</div>

---

## Interactive 3-Stage MEME &amp; FIMO Discovery Lab (Start Here)

Work through the three progressive stages in `<MemeMotifLab />` (**`1. Peak Sequences`** → **Run MEME →** → **`2. MEME Discovery`** → **Run FIMO Scan →** → **`3. FIMO Scanning`**):

<MemeMotifLab />

### Guided Student Experiments

1. **Stage 1 — Why Narrow `±30 bp` Windows Matter (`1. Peak Sequences`)**
   - Inspect the real unaligned `61-bp` (`±30 bp`) genomic windows extracted around `12141` Reb1 peaks. Notice the `ATCCGGGTAACA`-like motif sits at slightly different offsets and strand orientations (`+` or `-`) within each unaligned sequence—requiring `-revcomp` and local alignment by `MEME`.
   - Click **`Run MEME →`** to advance to motif discovery.

2. **Stage 2 — True Sequence Motifs vs. Promoter AT Tracts vs. Noise (`2. MEME Discovery`)**
   - Toggle between all three real motifs discovered in `12141_MEME_Motifs.txt` and inspect their **Information-Content Sequence Logos (`0–2 bits`)**:
     - **Motif 1 (`Reb1`)**: `[AG][TG][CG]CGGGTAA[CT][ACG]` (`ATCCGGGTAACA`, `190` sites, **`E = 6.6e-445`**, `LLR = 2,028`) — extreme `~2-bit` conservation across the `CGGGTAA` core.
     - **Motif 2 (`Poly-dA:dT NDR`)**: `AAAA[AG][AG][AC]AA[AG]A` (`41` sites, **`E = 1.5e-5`**) — real yeast Nucleosome-Depleted Region AT-rich tracts flanking active Reb1 promoters rather than a second Reb1 DNA-binding motif!
     - **Motif 3 (`Background Noise`)**: `[TC][CG][GA][CT]CGGGTAA` (`8` sites, **`E = 3.9e+2`**) — fails significance (`E ≫ 0.05`) and illustrates why you must inspect E-values instead of trusting every minor output table.
   - Click **`Run FIMO Scan →`** to project Motif 1 genome-wide across `sacCer3`.

3. **Stage 3 — Thresholding `1,499` Genome-Wide `FIMO` Hits (`549` Bound vs. `950` Unbound)**
   - Drag the **FIMO Score Cutoff slider (`8.0–18.5`)** and watch the stacked **Bound vs. Unbound** histogram alongside live **Recall (Bound Captured)** and **Precision (Bound Fraction)** metrics.
   - Even at strict high-scoring `ATCCGGGTAATA`/`GTCCGGGTAACG` sites (`score ≥ 15`), hundreds of canonical motif occurrences across `sacCer3` remain **unbound** in vivo (`950` unbound vs. `549` ChIP-exo bound across all `1,499` hits)—confirming why genomic binding requires chromatin accessibility and competition, not sequence match alone.

---

## Step 1: Expand ChIP-exo Peaks &amp; Extract FASTA (`bedtools:2.31.1` / `scriptmanager_samtools:1.3`)

Start from your replicated or top `EGC-genetrack` + `CWPair` midpoints (`S_rep1_12141.gff`) and extract **`±30 bp` (`61 bp`)** genomic sequences from `sacCer3.fa`:

```bash
# Convert top 250 CWPair midpoints (sorted by tag sum) to 1-bp BED
awk 'BEGIN{OFS="\t"} !/^#/ && NF>=6 {print $1, $4-1, $4, "peak_"NR, $6, "+"}' \
  cwpair_rep1/S_rep1_12141.gff \
  | sort -k5,5gr | head -n 250 > 12141_top250_1bp.bed

# Option A: bedtools:2.31.1 (slop +/-30 bp + getfasta)
apptainer exec \
  oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1 \
  bedtools slop -b 30 -i 12141_top250_1bp.bed -g sacCer3.chrom.sizes \
  > 12141_top250_61bp.bed

apptainer exec \
  oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1 \
  bedtools getfasta -fi sacCer3.fa -bed 12141_top250_61bp.bed \
  -fo 12141_top250_61bp.fa

# Option B: ScriptManager v0.15 (inside scriptmanager_samtools:1.3)
apptainer exec \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3 \
  scriptmanager coordinate-manipulation expand-bed -c 61 \
    12141_top250_1bp.bed -o 12141_top250_61bp_sm.bed

apptainer exec \
  oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3 \
  scriptmanager sequence-analysis fasta-extract \
    sacCer3.fa 12141_top250_61bp_sm.bed -o 12141_top250_61bp_sm.fa
```

---

## Step 2: Run `MEME` (`meme:5.5.8` Local vs. `meme_mpi:5.5.8` UB CCR Slurm)

Because **`meme_mpi:5.5.8`** (`EGC-containers`) preconfigures OpenMPI for Apptainer (`OMPI_MCA_rmaps_base_oversubscribe=1`, `OMPI_MCA_plm=^slurm`, `OMPI_MCA_ras=^slurm`), multi-core motif searches scale cleanly inside Slurm without manual `mpirun` hostfile flags.

<Tabs>
<TabItem value="hpc" label="UB CCR Slurm + Apptainer (meme_mpi:5.5.8)" default>

Pull the container once:

```bash
apptainer pull meme_5.5.8_mpi.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/meme_mpi:5.5.8
```

Submit the batch script (`ub-hpc`):

```bash
#!/bin/bash -l
#SBATCH --job-name=meme_chipexo
#SBATCH --cluster=ub-hpc
#SBATCH --partition=general-compute
#SBATCH --qos=general-compute
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

export APPTAINER_CACHEDIR="${SLURMTMPDIR}"
export APPTAINER_TMPDIR="${SLURMTMPDIR}"

SIF="/projects/academic/epigenomics/containers/meme_5.5.8_mpi.sif"
INPUT_FA="/projects/academic/epigenomics/results/12141_top250_61bp.fa"
OUT_DIR="/projects/academic/epigenomics/results/12141_meme_out"
NPROCS="${SLURM_NTASKS:-16}"

mkdir -p "${OUT_DIR}" logs

# meme_mpi:5.5.8 preconfigures OMPI_MCA_rmaps_base_oversubscribe=1 and OMPI_MCA_plm=^slurm
apptainer exec --bind /projects/academic/epigenomics "${SIF}" \
  meme "${INPUT_FA}" \
    -dna \
    -revcomp \
    -mod zoops \
    -nmotifs 5 \
    -minw 6 \
    -maxw 20 \
    -p "${NPROCS}" \
    -oc "${OUT_DIR}"
```

</TabItem>
<TabItem value="local" label="Local Single-Node Container (meme:5.5.8)">

```bash
apptainer pull meme_5.5.8.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/meme:5.5.8

apptainer exec meme_5.5.8.sif \
  meme 12141_top250_61bp.fa \
    -dna -revcomp -mod zoops -nmotifs 5 -minw 6 -maxw 20 \
    -oc 12141_meme_out
```

</TabItem>
</Tabs>

---

## Step 3: Genome-Wide Scanning (`FIMO`) &amp; Four-Color Validation

Next, scan `sacCer3.fa` with **`FIMO`** (`meme:5.5.8`), intersect hits against ChIP-exo peaks to separate **bound** (`12141_Motif1_Bound.bed`) vs. **unbound** occurrences, and verify nucleotide alignment with a **[Four-Color Sequence Plot](/docs/GenomicFeatures/four-color)**:

```bash
# 1. Scan sacCer3.fa for MOTIF 1 occurrences with FIMO (inside meme:5.5.8)
apptainer exec meme_5.5.8.sif \
  fimo --oc 12141_fimo_out --thresh 1e-4 \
    12141_meme_out/meme.xml sacCer3.fa

# 2. Convert FIMO TSV hits -> 31-bp stranded BED centered on MOTIF 1
awk 'BEGIN{OFS="\t"} NR>1 && !/^#/ && NF>=8 {
  mid = int(($4 + $5) / 2);
  start = (mid > 15) ? mid - 16 : 0;
  end = mid + 15;
  print $3, start, end, $1, $8, $6
}' 12141_fimo_out/fimo.tsv > 12141_fimo_31bp.bed

# 3. Extract stranded FASTA and render Four-Color nucleotide alignment PNG
apptainer exec bedtools_2.31.1.sif \
  bedtools getfasta -s -fi sacCer3.fa -bed 12141_fimo_31bp.bed \
  -fo 12141_fimo_31bp.fa

apptainer exec scriptmanager_samtools_1.3.sif \
  scriptmanager figure-generation four-color \
    12141_fimo_31bp.fa -o 12141_fimo_fourcolor.png
```

See the complete **[Containers &amp; HPC Reproducibility](/docs/Workflows/containers)** catalog for all 13 `EGC-containers` images, including **`peak_calling_toolkit:1.0`** (`EGC-genetrack 3.0.0`, `EGC-chexmix 1.0`, `MACS3 3.0.4`, `MEME 5.5.8`, `samtools`, and `bedtools 2.31.1`).

---

## Reproducibility

| Component | Exact Version / Identifier | Notes |
| :--- | :--- | :--- |
| **Motif Discovery &amp; Scan** | `meme:5.5.8` &amp; `meme_mpi:5.5.8` (`oras://ghcr.io/epigenomicscode/egc-containers/meme_mpi:5.5.8`) | `12141_MEME_Motifs.txt`: Motif 1 `ATCCGGGTAACA` (`E = 6.6e-445`), Motif 2 `Poly-dA:dT` (`E = 1.5e-5`), Motif 3 (`E = 3.9e+2`); `1,499` FIMO hits (`549` bound, `950` unbound). |
| **Upstream Peak Calling** | `oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0` | Bundles `EGC-genetrack 3.0.0`, `EGC-chexmix 1.0`, `MACS3 3.0.4`, `MEME 5.5.8`, `samtools`, and `bedtools 2.31.1`. |
| **Intervals, FASTA &amp; Four-Color Plots** | `bedtools:2.31.1` &amp; `scriptmanager_samtools:1.3` | Matches [`EGC-containers`](https://github.com/EpiGenomicsCode/EGC-containers). |

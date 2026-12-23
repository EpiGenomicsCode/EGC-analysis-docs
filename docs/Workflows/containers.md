---
sidebar_label: "Containers & reproducibility"
sidebar_position: 2
---

import Tabs from '@theme/Tabs';
import TabItem from '@theme/TabItem';
import Link from '@docusaurus/Link';

# Containers &amp; HPC Reproducibility (`EGC-containers`)

Every computational pipeline in **EGC Analysis Docs** targets immutable, version-pinned **Apptainer / Singularity** images published by [`EpiGenomicsCode/EGC-containers`](https://github.com/EpiGenomicsCode/EGC-containers) under **`oras://ghcr.io/epigenomicscode/egc-containers/<tag>`**. Because each container freezes Conda/compiled toolchains inside one `.sif` binary and embeds a full package manifest at `/opt/egc-manifest.txt`, pipelines reproduce identically across laptops, **UB CCR (`ub-hpc`)**, **OSG / HTCondor**, **Nextflow**, and **Snakemake**.

---

## Assay-to-Container Workflow Guide

| Assay or Goal | Container Workflow | What You Get |
| :--- | :--- | :--- |
| **ChIP-exo / PRO-cap** | `aligner_toolkit:1.1` → `peak_calling_toolkit:1.0` (`EGC-genetrack`, `EGC-chexmix`) → `deeptools:3.5.6` | Base-pair binding events, motif subtypes &amp; stranded `5'` signal tracks |
| **ChIP-seq / ATAC-seq / MNase-seq** | `aligner_toolkit:1.1` → `peak_calling_toolkit:1.0` (`MACS3`, `MACS2`, `Genrich`, `HOMER`, `MultiGPS`, `EGC-genetrack`) → `deeptools:3.5.6` | Narrow/broad peak calls, nucleosome/NFR calls, coverage tracks, heatmaps &amp; profiles |
| **CUT&amp;RUN / CUT&amp;Tag &amp; Broad Histones** | `aligner_toolkit:1.1` → `peak_calling_toolkit:1.0` (`SEACR`, `GoPeaks`, `epic2`) → `diff_omics_r:1.0` | Sparse-background peaks, broad histone domains &amp; differential binding |
| **Motif Discovery &amp; Feature Pileups** | `bedtools:2.31.1` → `meme:5.5.8` / `meme_mpi:5.5.8` &amp; `scriptmanager_samtools:1.3` | De novo PWMs, `FIMO` scans, `.out` composites &amp; two-/four-color plots |
| **RNA-seq &amp; 3D HiChIP** | `rnaseq_toolkit:1.0` → `diff_omics_r:1.0` / `fithichip:11.0` | Transcript counts, `DESeq2`/`DiffBind` analysis &amp; HiChIP chromatin loops |

---

## Complete Catalog of Published `EGC-containers` (13 Images)

| Container Target | Output `.sif` | GHCR `oras://` Tag | Pinned Software Stack | Primary Epigenomics Workflows |
| :--- | :--- | :--- | :--- | :--- |
| `qc_trim_toolkit` | `qc_trim_toolkit_1.0.sif` | `qc_trim_toolkit:1.0` | `FastQC` 0.12.1, `MultiQC` 1.27, `fastp` 0.24.0, `Cutadapt` 5.0, `Trim Galore` 0.6.10, `pigz` 2.8 | Raw FASTQ QC, adapter trimming, MultiQC reports |
| `aligner_toolkit` | `aligner_toolkit_1.1.sif` | `aligner_toolkit:1.1` | `bowtie2` 2.5.4, `bwa` 0.7.18, `minimap2` 2.28, `STAR` 2.7.11b, `samtools` 1.21, `htslib` 1.21, `picard` 3.1.1, `pigz` 2.8 | Paired/single alignment, BAM sorting/indexing, duplicate marking |
| `peak_calling_toolkit` | `peak_calling_toolkit_1.0.sif` | `peak_calling_toolkit:1.0` | `EGC-genetrack` 3.0.0, `EGC-chexmix` 1.0, `MACS3` 3.0.4, `MACS2` 2.2.9.1, `Genrich` 0.6.2, `SEACR` 1.3, `GoPeaks` 1.0.0, `epic2` 0.0.54, `HOMER` 5.1, `MultiGPS` 0.74 (+ `MEME` 5.5.8, `samtools`, `bedtools` 2.31.1, `ucsc-bedgraphtobigwig`, `pigz` 2.8) | Unified 10-caller peak calling across ChIP-exo, ChIP-seq, ATAC-seq, CUT&amp;RUN/Tag, MNase-seq &amp; broad histones |
| `bowtie2` | `bowtie2_2.5.4.sif` | `bowtie2:2.5.4` | `bowtie2` 2.5.4 | Lightweight standalone Bowtie2 genome alignment &amp; indexing |
| `bedtools` | `bedtools_2.31.1.sif` | `bedtools:2.31.1` | `bedtools` 2.31.1 | Genomic interval arithmetic, intersections, `slop`, `window`, `getfasta -s`, `genomecov` |
| `deeptools` | `deeptools_3.5.6.sif` | `deeptools:3.5.6` | `deepTools` 3.5.6 (`python` 3.11, `pysam`, `pyBigWig`, `numpy`) | `bamCoverage`, `computeMatrix`, or direct Python `.bam` → `.bw` |
| `scriptmanager_samtools` | `scriptmanager_samtools_1.3.sif` | `scriptmanager_samtools:1.3` | `ScriptManager` 0.15, `samtools` 1.21, `htslib` 1.21 (`bgzip`, `tabix`) | `tag-pileup`, `expand-bed`, `two-color`, `four-color`, `scaling-factor`, OSG fan-out |
| `ucsc_kent_toolkit` | `ucsc_kent_toolkit_1.0.sif` | `ucsc_kent_toolkit:1.0` | UCSC Kent utilities `v502` (`bedGraphToBigWig`, `bigWigToBedGraph`, `bedToBigBed`, `liftOver`, `faToTwoBit`), `pigz` 2.8, `curl` | `bigWig`/`bigBed`/`bedGraph` conversions, `liftOver` |
| `meme` | `meme_5.5.8.sif` | `meme:5.5.8` | `MEME Suite` 5.5.8 | Single-node `meme`, `fimo`, `tomtom`, `meme-chip` |
| `meme_mpi` | `meme_5.5.8_mpi.sif` | `meme_mpi:5.5.8` | `MEME Suite` 5.5.8 + 2-stage OpenMPI (`OMPI_MCA_*` preconfigured for Slurm) | Parallel multi-core `meme -p "${SLURM_NTASKS}"` motif calling |
| `diff_omics_r` | `diff_omics_r_1.0.sif` | `diff_omics_r:1.0` | `R` 4.3, `DESeq2` 1.42.0, `edgeR` 4.0.16, `limma` 3.58.1, `tximport` 1.30.0, `DiffBind` 3.12.0, `csaw` 1.36.0, `ChIPseeker` 1.38.0, `fgsea` 1.28.0, `clusterProfiler` 4.10.0 | Differential chromatin occupancy, peak annotation &amp; GSEA |
| `fithichip` | `fithichip_11.0.sif` | `fithichip:11.0` | `FitHiChIP` 11.0, `HiC-Pro` 3.1.0, `python` 3.11, `R` 4.3 (`bowtie2`, `samtools`, `bedtools`, `macs2`, `cooler`, `hic-straw`, `iced`, `GenomicRanges`, `edgeR`) | HiChIP 3D loop calling &amp; differential chromatin loops |
| `rnaseq_toolkit` | `rnaseq_toolkit_1.0.sif` | `rnaseq_toolkit:1.0` | `STAR` 2.7.11b, `salmon` 1.10.3, `kallisto` 0.51.1, `samtools` 1.21, `htslib` 1.21, `HTSeq` 2.0.9, `subread` (`featureCounts`) 2.1.1, `pigz` 2.8 | Splice-aware RNA-seq alignment &amp; gene quantification |

---

## Unified 10-Caller Bundle (`peak_calling_toolkit:1.0`)

With the release of **`oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0`**, **all epigenomics peak callers** across our tutorials live in a single immutable 2-stage Apptainer `.sif` image (`peak_calling_toolkit_1.0.sif`):

- **10 Pinned Callers Ready Out of the Box:** **`EGC-genetrack 3.0.0`** (`egc-genetrack`, `genetrack`, `cwpair`, `repmatch`), **`EGC-chexmix 1.0`** (`chexmix`), **`MACS3 3.0.4`**, **`MACS2 2.2.9.1`**, **`Genrich 0.6.2`** (`Genrich` / `genrich`), **`SEACR 1.3`** (`SEACR_1.3.sh` / `seacr`), **`GoPeaks 1.0.0`**, **`epic2 0.0.54`**, **`HOMER 5.1`** (`makeTagDirectory`, `findPeaks`), and **`MultiGPS 0.74`** (`multigps`), alongside **`MEME 5.5.8`**, **`samtools`**, **`bedtools 2.31.1`**, and **`bedGraphToBigWig`**.
- **HPC Numba &amp; Java Wrapper Built-In:** A custom `sitecustomize.py` hook automatically isolates **`NUMBA_CACHE_DIR`** to `${SLURMTMPDIR:-/tmp}/egc_numba_<uid>` so `EGC-genetrack` never fails writing to read-only `.sif` layers on compute nodes, and `/usr/local/bin/chexmix` forwards `JAVA_OPTS` and leading `-X*`/`-D*` flags cleanly to `java -Djava.awt.headless=true` with `MEME 5.5.8` already on `PATH`.

---

## Pulling, Testing &amp; Pinning Containers

<Tabs>
<TabItem value="pull" label="Pull Individual or All 13 Containers" default>

```bash
# Bulk-pull all 13 images into a shared project containers/ folder (no root required)
curl -fsSL https://raw.githubusercontent.com/EpiGenomicsCode/EGC-containers/main/examples/ub_ccr/pull_all_containers.sh \
  | bash -s -- /projects/academic/your_group/containers

# Or pull individual containers (including peak_calling_toolkit:1.0)
apptainer pull peak_calling_toolkit_1.0.sif   oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0
apptainer pull scriptmanager_samtools_1.3.sif oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3
apptainer pull deeptools_3.5.6.sif            oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6

# Run embedded %test verification and inspect manifest provenance
apptainer test peak_calling_toolkit_1.0.sif
apptainer exec peak_calling_toolkit_1.0.sif cat /opt/egc-manifest.txt
```

:::info Immutable Manuscript Pinning
For published manuscripts, pin the immutable **commit-SHA tag** emitted by each CI build (e.g., `bedtools:2.31.1-1acd7e2`) rather than the mutable version tag alone.
:::

</TabItem>
<TabItem value="hpc" label="UB CCR Slurm &amp; Nextflow / Snakemake Rules">

1. **Ready-to-Run Slurm Templates (`examples/ub_ccr/`):** [`EGC-containers`](https://github.com/EpiGenomicsCode/EGC-containers/tree/main/examples/ub_ccr) ships UB CCR (`ub-hpc`) templates including **`peak_calling_chipexo_chipseq`** (running `peak_calling_toolkit_1.0.sif`), `qc_trim_reads`, `align_and_dedup`, `deeptools_chipexo_bigwig`, `scriptmanager_chipexo_pileup`, `meme_mpi_parallel`, `rnaseq_star_quant`, `diff_omics_deseq2`, and `fithichip_loops`.
2. **Keep `.sif` files out of `$HOME`:** Store images under `/projects/academic/<your_group>/containers/` (default `$HOME` quota on UB CCR is `25 GB`).
3. **Route caches to `${SLURMTMPDIR}`:** Every Slurm script should export:

```bash
export APPTAINER_CACHEDIR="${SLURMTMPDIR}"
export APPTAINER_TMPDIR="${SLURMTMPDIR}"
```

4. **Bind external project &amp; scratch directories explicitly:** Pass `--bind "/projects/academic/${GROUP},${SLURMTMPDIR}"` so symlinked reference genomes remain visible inside the container.
5. **Nextflow / Snakemake native support:** [`examples/workflows/`](https://github.com/EpiGenomicsCode/EGC-containers/tree/main/examples/workflows) provides drop-in `nextflow.config` and `Snakefile` templates pulling `oras://ghcr.io/...` directly.

</TabItem>
<TabItem value="faq" label="Troubleshooting Common HPC Errors">

| Error Symptom | Fix |
| :--- | :--- |
| `Disk quota exceeded` during `apptainer pull` | Export `APPTAINER_CACHEDIR="${SLURMTMPDIR}"` before pulling so cache blobs avoid `$HOME/.apptainer/cache`. |
| `FATAL: Image file already exists` | Pass `--force` to overwrite an existing `.sif` file cleanly. |
| `No such file or directory` on valid BAM/FASTA paths | Add `--bind /path/to/parent_dir` covering symlinked reference roots outside `$PWD`. |
| `UNAUTHORIZED: authentication required` on `ghcr.io` | Run `apptainer registry logout oras://ghcr.io` to clear expired tokens—all EGC images allow anonymous pulls. |

</TabItem>
</Tabs>

---

## Reproducibility

| Component | Source | Notes |
| :--- | :--- | :--- |
| **Container Registry &amp; `.def` Recipes** | [`EpiGenomicsCode/EGC-containers`](https://github.com/EpiGenomicsCode/EGC-containers) | 13 Apptainer/Singularity images (`Apptainer >= 1.1` / `Singularity CE >= 3.6`, Linux `x86_64`). |
| **Host Isolation &amp; Numba Cache** | Built into every recipe | Sets `PYTHONNOUSERSITE=1`, clears inherited `PYTHONPATH`/`LD_LIBRARY_PATH`/`PERL5LIB`, and auto-isolates `NUMBA_CACHE_DIR` in `peak_calling_toolkit:1.0`. |

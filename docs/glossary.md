---
sidebar_position: 990
---

# Glossary

| Term | Description |
| :--- | :--- |
| **ATAC-seq** | *Assay for Transposase-Accessible Chromatin*: maps open chromatin via hyperactive Tn5 transposase insertion, applying strand-aware **`+4 / -5 bp`** read shifting to center cut sites. |
| **BAM / `.bai`** | Compressed binary sequence alignment format (`BAM`) paired with its coordinate index (`.bai`) required for fast random access in `EGC-genetrack`, `ScriptManager`, `deepTools`, and `IGV`. |
| **BED / GFF** | Tab-delimited genomic interval formats. Standard `BED6` carries 0-based `chrom, start, end, name, score, strand`; `GFF` carries 1-based strand-specific peaks and attributes from `genetrack` / `cwpair`. |
| **Benzonase-seq** | Endonuclease accessibility profiling using Benzonase to capture both translational nucleosome positions and fine rotational minor-groove helical phasing. |
| **`bigWig` (`.bw`) / `bedGraph`** | Compressed indexed continuous genomic signal tracks (`bigWig`) and uncompressed text precursors (`bedGraph`) for viewing strand-specific `5'` tag coverage in genome browsers. |
| **CDT (*Clustered Data Table*)** | Matrix format emitted by `ScriptManager` `tag-pileup` (rows = genomic loci, columns = bp bins relative to a `RefPT`) used as input to scaling and `two-color-heatmap` rendering. |
| **`ChExMix`** | Probabilistic ChIP-exo mixture-model peak caller that combines exonuclease tag profiles with *de novo* sequence motifs to yield single-summit binding events and binding subtypes. |
| **ChIP-exo** | Chromatin immunoprecipitation followed by $\lambda$-exonuclease digestion, stopping at DNA–protein crosslinks so `5'` Read 1 ends map binding walls at single-base-pair resolution. |
| **ChIP-seq** | Chromatin immunoprecipitation followed by fragmentation and sequencing (no exonuclease step), producing broad fragment-scale peaks compared relative to Input or IgG controls. |
| **CoPRO / PRO-cap** | *Coordinated Precision Run-On*: strand-resolved nascent RNA mapping capturing capped RNA `5'` initiation starts alongside active RNA Pol II `3'` pause coordinates. |
| **CPM / RPM** | *Counts / Reads Per Million*: total-tag depth normalization (`10⁶ / Total_Mapped_Tags`) correcting technical library depth differences (`1.27M` vs. `4.82M` tags) when background ratios match. |
| **`CWPair`** | Second stage of `EGC-genetrack` that pairs opposing Watson (`+`) and Crick (`-`) exonuclease walls within `[-u, +d]` to infer protein footprint midpoints (`S_*.gff`, `P_*.txt`, `F_*.gff`). |
| **`EGC-containers`** | Curated version-pinned Apptainer/Singularity images (`oras://ghcr.io/epigenomicscode/egc-containers/<tag>`) guaranteeing identical toolchains on laptops, UB CCR Slurm, OSG, Nextflow, and Snakemake. |
| **`EGC-genetrack`** | Modern Python (`>= 3.10`) implementation (`v3.0.0`) of GeneTrack + CWPair + RepMatch featuring native BGZF/Numba direct BAM reading (`--max-qvalue`, `--estimate-fdr`, `--bedgraph`). |
| **FASTA / `.chrom.sizes`** | Reference nucleotide sequence (`.fa` + `.fai`) and two-column chromosome length table (`chrom\tlength`) required by `bedtools`, `MEME`, `ChExMix`, and `bedGraphToBigWig`. |
| **`FIMO`** | *Find Individual Motif Occurrences* (`MEME Suite`): scans a genome for matches to a discovered `PWM` so peaks can distinguish **bound** vs. **unbound** motif occurrences. |
| **Four-Color Plot** | Nucleotide heatmap encoding `A`, `T`, `C`, and `G` as colored pixel stripes aligned row-for-row with tag pileup heatmaps (`ScriptManager` `four-color`). |
| **Fragment Midpoint** | Center coordinate of a properly paired sequencing insert (`start + |TLEN| / 2`), representing the whole nucleosome dyad in MNase-seq or overall fragment span in ChIP-seq. |
| **`GenoPlotter`** | [`CEGRcode/GenoPlotter`](https://github.com/CEGRcode/GenoPlotter): lightweight browser-based plotting tool for overlaying `.out` composite pileup profiles and exporting publication-ready SVGs. |
| **`MEME` / PFM / PWM** | *Multiple EM for Motif Elicitation*: *de novo* motif finder returning Position Frequency (`PFM`) and Position Weight (`PWM`) matrices (`weblogos`), e.g., Reb1 `ATCCGGGTAACA`. |
| **MNase-seq** | Micrococcal nuclease sequencing enriching ~`147-bp` mononucleosome cores (`120–180 bp` fragment filtering) to map phased `+1 / +2` chromatin arrays around promoters. |
| **NCIS** | *Normalization of ChIP-seq*: estimates background scaling ratios directly from low-count genomic bins against a control BAM when total-tag RPM is distorted by altered binding efficiency. |
| **NFR (*Nucleosome-Free Region*)** | Open, nucleosome-depleted DNA segment immediately upstream of active yeast promoters (for example flanked by Reb1 at `~105–142 bp` upstream of the TSS). |
| **Q-value / Spatial FDR** | Multiple-testing adjusted false discovery rate (`--max-qvalue` in `cwpair` rescues asymmetric footprints; `--estimate-fdr` in `repmatch` empirically checks replicate coincidence). |
| **Read 1 `5'` Tag** | Single-base genomic coordinate where the `5'` end of Read 1 begins (`reference_start` on `+`, `reference_end - 1` on `-`), marking exact $\lambda$-exonuclease or Pol II stall sites. |
| **RefPT** | *Reference Point*: genomic coordinates (`1-bp` `.bed` or `.gff` sites like bound motifs or `TSSs`) centered at `0 bp` for tag pileups and feature-relative profiles. |
| **`RepMatch`** | Third stage of `EGC-genetrack` matching paired binding midpoints across biological replicates within a `-d` bp radius to identify high-confidence reproducible binding events. |
| **`sacCer3`** | *Saccharomyces cerevisiae* S288C reference genome assembly (`UCSC` / SGD release `R64-1-1`, Arabic chromosome names `chr1`–`chr16`) used throughout YEP Reb1 tutorials. |
| **`ScriptManager`** | Cross-platform Java toolkit (`v0.15`) for BAM/BED/CDT manipulation (`expand-bed`, `tag-pileup`, `scaling-factor`, `scale-matrix`, `two-color-heatmap`, `four-color`). |
| **TSS / TES** | *Transcription Start Site* (`5'` promoter start, where yeast Reb1 concentrates ~`105–142 bp` upstream) and *Transcription End Site* (`3'` transcript polyadenylation/termination boundary). |
| **Watson (`+`) &amp; Crick (`-`) Strands** | Forward (`+`) and reverse (`-`) DNA strands; ChIP-exo visualizes `+` strand borders in Blue (`0, 0, 255`) and `-` strand borders in Red (`255, 0, 0`), averaging overlaps to Purple (`128, 0, 128`). |

---
sidebar_label: "Peak calling (ChExMix)"
sidebar_position: 3
---

import Link from '@docusaurus/Link';

# Peak Calling (ChExMix)

**ChExMix** (*ChIP-exo Mixture Model*) is a probabilistic ChIP-exo peak caller that jointly models **Read 1 `5'` crosslinking patterns** and **underlying DNA sequence motifs** to resolve protein–DNA binding events and separate mechanistic binding subtypes.

<div className="doc-btn-row">
  <Link className="button button--primary" to="/workbench">Compare EGC-genetrack vs. ChExMix Live</Link>
  <Link className="button button--secondary" to="/docs/ChIP-exo/peak-calling-genetrack">Compare with EGC-genetrack + CWPair</Link>
</div>

---

## How `ChExMix` Differs from `EGC-genetrack + CWPair`

When a transcription factor crosslinks to DNA at multiple amino-acid/nucleotide contacts within a single binding site, λ-exonuclease stalls at **inner and outer protection borders** on both strands. As you can observe live on the YEP Reb1 dataset in the [Multi-Omic Analysis Integration](/docs/CrossAssay/) browser:

| Locus (`sacCer3`) | `EGC-genetrack` + `CWPair` / `RepMatch` | `ChExMix` Event Summit(s) | Underlying Bound Reb1 Motif(s) |
| :--- | :--- | :--- | :--- |
| **`chr12_divergent`** (`chr12:40,200–40,950`) | `40,504`, `40,526`, `40,561` (`CWPair`), `40,528`, `40,558` (`RepMatch`) | **`40,556`** | `chr12:40,556` (`-`, `ATCCGGGTAATA`) |
| **`chr3_tandem`** (`chr3:178,700–179,550`) | `178,892`, `178,935`, `179,284`, `179,308` (`CWPair`), `178,924`, `179,303`, `179,309` (`RepMatch`) | **`178,914`**, **`179,298`** | `chr3:178,914` (`-`), `chr3:179,309` (`+`) |

Notice the key algorithmic contrast:

- **`EGC-genetrack` + `CWPair`** is **density-first and motif-free**: it finds every local Watson/Crick exonuclease wall cleanly in ~`2.7 s` (`v3.0.0`) without sequence bias, preserving closely spaced sub-footprints when you want raw crosslinking geometry.
- **`ChExMix`** uses Expectation–Maximization (EM) with *de novo* `MEME`-style motif priors to merge multi-border exonuclease shadows belonging to the same protein molecule into a **single motif-aligned summit** and group sites into **binding subtypes** (for example, direct canonical motif binding vs. indirect tethering without the primary motif).

| Use Case | Recommended Caller |
| :--- | :--- |
| Fast exploratory strand-pair footprint discovery (`~2–3 s`), inspecting double crosslinks, or broad/unstructured complexes | **`EGC-genetrack + CWPair`** (`v3.0.0`) |
| Sequence-specific TF binding-site resolution, single-summit motif assignment, or discovering binding subtypes (`MEME`-informed) | **`ChExMix`** |

---

## Running `ChExMix` via `peak_calling_toolkit:1.0`

Pull **`peak_calling_toolkit:1.0`** (`oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0`), which bundles **`EGC-chexmix 1.0`** (`/usr/local/bin/chexmix`) alongside **`MEME 5.5.8`** already configured on `PATH`. Prepare your sorted/indexed `sacCer3` BAM file (`12141_filtered.bam`), chromosome sizes file (`sacCer3.chrom.sizes`), and per-chromosome FASTA directory (`sacCer3_seq/`), then launch `chexmix`:

```bash
apptainer pull peak_calling_toolkit_1.0.sif \
  oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0

apptainer exec peak_calling_toolkit_1.0.sif chexmix -Xmx20G \
  --threads 8 \
  --geninfo sacCer3.chrom.sizes \
  --seq sacCer3_seq/ \
  --expt 12141_filtered.bam \
  --format BAM \
  --out reb1_12141_chexmix \
  --mememinw 6 \
  --mememaxw 18
```

### Helpful Flags & Pitfalls

- **`--ctrl <control.bam>`**: Supply an IgG, mock, or no-tag ChIP-exo control when available so `ChExMix` down-weights hyper-accessible/sonication artifacts (optional if no matched control was sequenced in YEP).
- **`--read1`** / ChIP-exo mode: Verify your BAM retains Read 1 `5'` orientation properly after duplicate filtering; paired-end ChIP-exo `5'` Read 1 alignments match `ChExMix`'s default ChIP-exo expectation.
- **Per-chromosome FASTA directory (`--seq`)**: `ChExMix` expects individual `<chr>.fa` files inside the `--seq` directory rather than one single concatenated FASTA file if not using `--genome`.

---

## Converting `ChExMix` Events for Downstream Pileups & Motif Checks

`ChExMix` writes primary binding coordinates to `*_events.txt` / `.bed`. Convert those summits into a sorted `sacCer3` `1-bp` BED (`12141_chexmix_peaks.bed`) using `bedtools:2.31.1` from [`EGC-containers`](https://github.com/EpiGenomicsCode/EGC-containers):

```bash
# Inspect chr12_divergent and chr3_tandem calls from ChExMix output
awk '$1 ~ /^chr(3|12):/ {print}' reb1_12141_chexmix/reb1_12141_chexmix.events | head

# Convert ChExMix Ch:Coord events (column 1) -> sorted 1-bp BED6
awk 'BEGIN{OFS="\t"} !/^#/ && NF>=3 {
  split($1, a, ":");
  pos = a[2] + 0;
  print a[1], pos - 1, pos, "chexmix_"NR, $2, "+"
}' reb1_12141_chexmix/reb1_12141_chexmix.events \
  | apptainer exec oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1 \
      bedtools sort -faidx sacCer3.chrom.sizes -i stdin \
  > 12141_chexmix_peaks.bed
```

### Recommended Downstream Steps

- **Universal (All ChIP-exo Targets):** Align `12141_chexmix_peaks.bed` against promoters, `TSSs`, and `TESs` in **[Peak-Pileups Relative to Genomic Features](/docs/GenomicFeatures/pileup)** to measure binding architecture across gene features.
- **Sequence-Specific Transcription Factors (ssTFs):** Validate and extend `ChExMix` motif calls via **[De Novo Motif Discovery (`MEME` + `FIMO`)](/docs/GenomicFeatures/meme-motifs)** and **[Four-Color Sequence Plots](/docs/GenomicFeatures/four-color)**. *(Broad chromatin remodelers, histones, and Pol II targets generally skip de novo motif discovery.)*

---

## Reproducibility

| Component | Exact Version / Source | Notes |
| :--- | :--- | :--- |
| **Container Image (`EGC-containers`)** | `oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0` | Bundles `EGC-chexmix 1.0` (`chexmix` wrapper forwarding `-X*`/`JAVA_OPTS`), `MEME 5.5.8` on `PATH`, `bedtools 2.31.1`, and `samtools`. |
| **Upstream Caller** | [`EpiGenomicsCode/EGC-chexmix`](https://github.com/EpiGenomicsCode/EGC-chexmix) `1.0` | Uses Read 1 ChIP-exo strand models + EM motif subtypes (`12141_chexmix_peaks.bed`). |
| **Interval Formatting** | `bedtools:2.31.1` (or bundled `bedtools` inside `peak_calling_toolkit:1.0`) | Used to sort converted `.events` intervals cleanly against `sacCer3.chrom.sizes`. |

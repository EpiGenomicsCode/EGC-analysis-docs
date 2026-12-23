---
sidebar_label: "Multi-Omic Analysis Integration"
sidebar_position: 1
---

# Multi-Omic Analysis Integration

import Link from '@docusaurus/Link';
import GenomeTrackBrowser from '@site/src/components/workbench/GenomeTrackBrowser';

_Compare real YEP Reb1 ChIP-exo replicates, fragment midpoints, peak callers (`EGC-genetrack` vs. `ChExMix`), FIMO motifs, and divergent yeast TSSs_

**Goal:** In real epigenomics analysis, raw reads alone do not tell you whether a binding site is reproducible or how different peak callers interpret complex promoters. In this interactive capstone, you will inspect **real Yeast Epigenome Project (YEP) Reb1 ChIP-exo data** (`12141` Rep 1 & `12467` Rep 2) across two classic *S. cerevisiae* (`sacCer3`) loci—a **divergent promoter** (`chr12:40,200–40,950`) and a **tandem double-motif promoter** (`chr3:178,700–179,550`).

---

## Tracks Included in the Browser

Every track below comes directly from real YEP Reb1 alignments and annotation outputs:

| Track | Source & Encoding | What It Reveals |
|---|---|---|
| **Rep 1 (`12141`) Read 1 $5'$** | `12141_filtered.bam` (1,272,024 Read 1 tags), F/R strands | Exonuclease $5'$ stop walls on Watson (`+`) and Crick (`-`) strands |
| **Rep 2 (`12467`) Read 1 $5'$** | `12467_filtered.bam` (4,824,767 Read 1 tags), F/R strands | Independent replicate validation (~3.79× deeper library) |
| **`12141` Fragment Midpoints** | Paired-end fragment centers from `12141_filtered.bam` | ChIP-seq-style broad density mound without exonuclease directionality |
| **`EGC-genetrack` + `CWPair` / `RepMatch`** | `EGC-genetrack v3.0.0` (`--max-qvalue 0.01`, `repmatch -d 50`) | Strand-paired footprints (`cwpair`) and 2-replicate consensus midpoints |
| **`ChExMix` / `FIMO` / `TSS_Bound`** | `12141_chexmix_peaks.bed`, FIMO `ATCCGGGTAACA` hits, `12141_TSS_Bound.bed` | Mixture-model peak summits, DNA sequence motifs, and promoter TSS orientation |

---

## Interactive Real-Data Track Browser

Use the top bar to switch loci (`chr12_divergent` vs. `chr3_tandem`), zoom/pan, change bin size (`1`, `5`, `10` bp), or toggle **Raw** vs. **RPM** depth normalization. Toggle individual track checkboxes directly in each track's left gutter.

<GenomeTrackBrowser initialLocus="chr12_divergent" />

---

## Guided Integration Cases

Work through each question using the browser above, then reveal the answer key to verify your interpretation.

### Case 1 — Why Depth Normalization Matters Between Rep 1 (`12141`) and Rep 2 (`12467`)

Keep `chr12_divergent` selected (`1 bp` bin size) and compare **Rep 1 (`12141`)** against **Rep 2 (`12467`)** under **Raw** counts, then switch to **RPM**.

- **Question:** In **Raw** mode, Rep 2 peaks appear nearly 4× taller than Rep 1. Does that mean Reb1 is bound 4× more strongly in Replicate 2? What changes when you switch to **RPM**?

<details>
<summary>Reveal Answer (Case 1)</summary>

No—`12467_filtered.bam` simply has **4,824,767** mapped Read 1 tags versus **1,272,024** in `12141_filtered.bam` (~3.79× greater sequencing depth). Switching to **RPM** (reads per million) normalizes library depth and shows nearly identical Watson/Crick exonuclease borders at `chr12:40,556` in both replicates.

</details>

---

### Case 2 — Exonuclease Borders vs. Fragment Midpoints at Divergent Promoters

Zoom tightly around the Rank #4 Reb1 motif (`ATCCGGGTAATA` at `chr12:40,556`, `-` strand) and compare **Rep 1 Read 1 $5'$** against **`12141` Fragment Midpoints** and the flanking **TSS** annotations (`TSS 30216` at `40,438 -` and `TSS 30149` at `40,657 +`).

- **Question:** Where does the bound Reb1 footprint sit relative to the two divergent promoters, and why do fragment midpoints look broader than the Read 1 $5'$ Watson/Crick walls?

<details>
<summary>Reveal Answer (Case 2)</summary>

The single Reb1 motif at `chr12:40,556` sits inside the shared intergenic Nucleosome-Free Region (NFR) roughly **100–120 bp upstream** of both divergent yeast TSSs (`40,438 -` to the left and `40,657 +` to the right), acting as a bidirectional chromatin barrier. Read 1 $5'$ tags pinpoint the sharp Watson/Crick crosslinking barriers flanking the motif, whereas paired-end fragment midpoints smear across the full sonicated fragment length.

</details>

---

### Case 3 — Comparing Callers: `EGC-genetrack` + `CWPair`/`RepMatch` vs. `ChExMix`

Toggle on the **`EGC-genetrack` / `RepMatch`** and **`ChExMix` / `FIMO` / `TSS`** tracks on **`chr12_divergent`**, then switch loci to **`chr3_tandem`** (`chr3:178,700–179,550`).

- **Question:** Look at `chr12:40,504–40,561` and `chr3:178,914` / `179,309`. Why can `CWPair` report multiple nearby Watson–Crick pairs (e.g., `40,504`, `40,526`, `40,561`) around a composite Reb1 footprint while `ChExMix` emits a single motif-aligned event (`40,556` on `chr12`; `178,914` & `179,309` on `chr3`)?

<details>
<summary>Reveal Answer (Case 3)</summary>

`GeneTrack` + `CWPair` calls purely from strand-specific tag density without a motif model, so multi-border ChIP-exo crosslinks (outer + inner exonuclease stops) can generate two closely spaced W–C pairs around one Reb1 site—which `RepMatch` merges/matches across replicates (`40,528` and `40,558` on `chr12`; `178,924`, `179,303`, `179,309` on `chr3`). `ChExMix` incorporates probabilistic mixture modeling and sequence motifs to collapse multi-border crosslinks into a single subtype summit right at the FIMO motif (`40,556`, `178,914`, `179,309`).

</details>

---

### Case 4 — Tandem Binding & Promoter Positioning (`chr3_tandem`)

Switch to **`chr3_tandem`** (`chr3:178,700–179,550`) and inspect the two Reb1 motifs (`178,914 -` and `179,309 +`, 395 bp apart) relative to `TSS 31766` (`179,413 +`).

- **Question:** Which of the two bound Reb1 motifs sits ~104 bp upstream of `TSS 31766`, and which sits further upstream? Can both be resolved independently in Read 1 $5'$ ChIP-exo and `EGC-genetrack`?

<details>
<summary>Reveal Answer (Case 4)</summary>

The downstream motif (`chr3:179,309 +`, `ATCCGGGTAATG`) sits **104 bp upstream** of `TSS 31766` (`179,413 +`)—matching the ~105–142 bp TSS offset seen genome-wide in the [TSS Peak-Pileup tutorial](/docs/GenomicFeatures/pileup)—while the upstream motif (`chr3:178,914 -`, `GGCCGGGTAATA`) sits 499 bp upstream of the TSS. Both sites show clean, independent W–C ChIP-exo borders and strong `CWPair`/`RepMatch` + `ChExMix` calls.

</details>

---

## Reproducibility

| Component | Version / Source | Notes |
|---|---|---|
| **Genome Build** | *S. cerevisiae* `sacCer3` | Arabic chromosome naming (`chr1`–`chr16`) |
| **ChIP-exo Alignments** | YEP Reb1 `12141_filtered.bam` (Rep 1, 1.27M tags) & `12467_filtered.bam` (Rep 2, 4.82M tags) | Rossi et al. (2021) |
| **Peak Calling &amp; Replicate Matching** | [`peak_calling_toolkit:1.0`](https://github.com/EpiGenomicsCode/EGC-containers) | Bundles `EGC-genetrack 3.0.0` (`-s 5 -e 20 -F 1 --cwpair-up 0 --cwpair-down 80 --cwpair-max-qvalue 0.01 --repmatch-distance 50`) and `EGC-chexmix 1.0`. |
| **Motif Discovery & Scanning** | [`EGC-containers`](https://github.com/EpiGenomicsCode/EGC-containers) `meme:5.5.8` / `meme_mpi:5.5.8` | `MEME` Motif 1 (`ATCCGGGTAACA`, `E = 6.6e-445`, 190 sites) + `FIMO` |
| **Pileups, Tracks & Composites** | `scriptmanager_samtools:1.3` (`ScriptManager 0.15`), `ucsc_kent_toolkit:1.0`, [`CEGRcode/GenoPlotter`](https://github.com/CEGRcode/GenoPlotter) | Load `*_composite.out` into `GenoPlotter` (`local.html`) for publication SVGs |

---

## Continue Exploring

Want to overlay genome-wide average profiles across multiple conditions or features (for example, Rep 1 vs. Rep 2 or tags vs. called peaks relative to TSSs)? Export `.out` composite tables from the studio and load them into [`CEGRcode/GenoPlotter`](https://github.com/CEGRcode/GenoPlotter) (`local.html`) to layer curves and export publication SVGs.

<div className="doc-btn-row">
  <Link className="button button--primary" to="/workbench">Open Full Interactive Workbench</Link>
  <Link className="button button--secondary" to="/docs/ChIP-exo/peak-calling-genetrack">ChIP-exo Peak Calling (EGC-genetrack)</Link>
  <Link className="button button--secondary" to="/docs/GenomicFeatures/pileup">Peak-Pileups Relative to TSS</Link>
  <Link className="button button--secondary" to="/docs/GenomicFeatures/meme-motifs">De Novo Motif Calling (MEME)</Link>
</div>

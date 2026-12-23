import React, { useState, useMemo } from 'react';
import { FRAGMENT_SIZE_12141 } from '@site/src/data/toyDatasets/realYepExtras';
import { LabShell } from '@site/src/components/workbench/LabShell';
import styles from './newLabs.module.css';

const PRESETS = [
  {
    id: 'all',
    label: 'All Fragments (1–500 bp)',
    min: 1,
    max: 500,
    note: 'Full paired-end insert distribution across 1–500 bp. Switch the Assay / Library dropdown above to compare canonical MNase-seq, ATAC-seq, and Benzonase ChIP-exo ladders against real YEP 12141 ChIP-exo.',
  },
  {
    id: 'nfr',
    label: 'NFR / Sub-nucleosomal (20–100 bp)',
    min: 20,
    max: 100,
    note: 'Sub-nucleosomal molecules (20–100 bp) capture sequence-specific transcription factor footprints and accessible promoter NFR cleavages in ATAC-seq, MNase-seq, and ChIP-exo.',
  },
  {
    id: 'mono',
    label: 'Mononucleosome (130–180 bp)',
    min: 130,
    max: 180,
    note: 'Canonical ~147 bp core nucleosome-wrapped DNA (130–180 bp). Filtering to this gate before midpoint pileup isolates phased +1/+2/+3 nucleosome dyads without linker distortion.',
  },
  {
    id: 'bridged',
    label: 'TF–Nucleosome Bridged (150–280 bp)',
    min: 150,
    max: 280,
    note: 'Intermediate 150–280 bp fragments span a promoter-bound TF together with an adjacent +1 or -1 nucleosome—the bimodal bridged class analyzed in Benzonase ChIP-exo.',
  },
  {
    id: 'di',
    label: 'Dinucleosome (260–340 bp)',
    min: 260,
    max: 340,
    note: 'Two neighboring nucleosomes plus protected linker DNA (~260–340 bp). Dominance of this band in MNase-seq signals under-digestion where midpoints land in linkers instead of dyads.',
  },
];

const PRESET_ALIASES = {
  all: 'all',
  nfr: 'nfr',
  subnuc: 'nfr',
  subnucleosomal: 'nfr',
  mono: 'mono',
  mononucleosome: 'mono',
  bridged: 'bridged',
  tf_nuc: 'bridged',
  di: 'di',
  dinucleosome: 'di',
};

const ASSAY_ALIASES = {
  mnase: 'mnase',
  benzonase: 'mnase',
  atac: 'atac',
  benzonase_exo: 'benzonase_exo',
  benzonase_chipexo: 'benzonase_exo',
  chipexo_12141: 'chipexo_12141',
  chipexo: 'chipexo_12141',
  '12141': 'chipexo_12141',
};

/**
 * Deterministic Gaussian-mixture fragment ladder builder normalized to exactTotal molecules (1..500 bp).
 */
function buildCanonicalLadder(components, exactTotal = 250000, cutoffRamp = null) {
  const weights = new Array(500);
  let sumW = 0;
  for (let i = 0; i < 500; i += 1) {
    const bp = i + 1;
    let density = 0;
    for (let c = 0; c < components.length; c += 1) {
      const { mean, sd, weight } = components[c];
      const z = (bp - mean) / sd;
      density += (weight / (sd * Math.sqrt(2 * Math.PI))) * Math.exp(-0.5 * z * z);
    }
    if (cutoffRamp) {
      const ramp = 1 / (1 + Math.exp(-(bp - cutoffRamp.mid) / cutoffRamp.width));
      density *= ramp;
    }
    weights[i] = density;
    sumW += density;
  }

  const counts = new Array(500);
  let running = 0;
  let maxIdx = 0;
  for (let i = 0; i < 500; i += 1) {
    const c = Math.round((weights[i] / Math.max(1e-12, sumW)) * exactTotal);
    counts[i] = c;
    running += c;
    if (c > counts[maxIdx]) maxIdx = i;
  }
  // Exact conservation of 250,000 molecules
  counts[maxIdx] += exactTotal - running;
  return counts;
}

const MNASE_COUNTS = buildCanonicalLadder(
  [
    { mean: 70, sd: 18, weight: 0.10 },
    { mean: 147, sd: 13, weight: 0.58 },
    { mean: 305, sd: 24, weight: 0.24 },
    { mean: 460, sd: 26, weight: 0.08 },
  ],
  250000,
  { mid: 28, width: 4 }
);

const ATAC_COUNTS = buildCanonicalLadder(
  [
    { mean: 65, sd: 14, weight: 0.48 },
    { mean: 195, sd: 24, weight: 0.34 },
    { mean: 375, sd: 32, weight: 0.18 },
  ],
  250000,
  { mid: 39, width: 3.2 }
);

const BENZONASE_EXO_COUNTS = buildCanonicalLadder(
  [
    { mean: 78, sd: 15, weight: 0.45 },
    { mean: 215, sd: 28, weight: 0.42 },
    { mean: 340, sd: 40, weight: 0.13 },
  ],
  250000,
  { mid: 28, width: 3.5 }
);

const ASSAY_MODELS = {
  mnase: {
    id: 'mnase',
    label: 'MNase-seq / Benzonase-seq Chromatin Ladder (Canonical S. cerevisiae Model)',
    shortLabel: 'MNase / Benzonase Model',
    bamName: 'mnase_filtered.bam',
    badgePrefix: 'Canonical S. cerevisiae Model',
    counts: MNASE_COUNTS,
    sampledPairs: 250000,
    landmarks: [
      { bp: 70, label: '70 bp (Sub-nuc)' },
      { bp: 147, label: '147 bp (Mono)' },
      { bp: 305, label: '305 bp (Di)' },
      { bp: 460, label: '460 bp (Tri)' },
    ],
    assayNote:
      'Canonical S. cerevisiae chromatin digestion model (250,000 paired fragments): a sharp 147 bp mononucleosome core peak dominates (~58%), flanked by a ~70 bp sub-nucleosomal shoulder, 305 bp dinucleosomes (~24%), and 460 bp trinucleosomes (~8%).',
  },
  atac: {
    id: 'atac',
    label: 'ATAC-seq Tn5 Accessibility Ladder (Canonical Model)',
    shortLabel: 'ATAC-seq Model',
    bamName: 'atac_filtered.bam',
    badgePrefix: 'Canonical Model · ATAC-seq',
    counts: ATAC_COUNTS,
    sampledPairs: 250000,
    landmarks: [
      { bp: 65, label: '65 bp (NFR)' },
      { bp: 195, label: '195 bp (Mono)' },
      { bp: 375, label: '375 bp (Di)' },
    ],
    assayNote:
      'Canonical ATAC-seq Tn5 transposase ladder (250,000 paired fragments): abundant ~65 bp nucleosome-free region (NFR) fragments (~48%) paired with periodic ~195 bp mononucleosomal (~34%) and ~375 bp dinucleosomal (~18%) transposition bands.',
  },
  benzonase_exo: {
    id: 'benzonase_exo',
    label: 'Benzonase ChIP-exo Bimodal Profile (Canonical Model)',
    shortLabel: 'Benzonase ChIP-exo Model',
    bamName: 'benzonase_chipexo.bam',
    badgePrefix: 'Canonical Model · Benzonase ChIP-exo',
    counts: BENZONASE_EXO_COUNTS,
    sampledPairs: 250000,
    landmarks: [
      { bp: 78, label: '78 bp (TF-only)' },
      { bp: 215, label: '215 bp (TF+Nuc)' },
      { bp: 340, label: '340 bp (Tail)' },
    ],
    assayNote:
      'Canonical Benzonase ChIP-exo bimodal profile (250,000 paired fragments): sharp ~78 bp TF-only footprints (~45%) cleanly separate from ~215 bp TF–nucleosome bridged molecules (~42%) and a ~340 bp multi-nucleosome tail.',
  },
  chipexo_12141: {
    id: 'chipexo_12141',
    label: 'Real YEP 12141_filtered.bam ChIP-exo (250k Real Molecules)',
    shortLabel: 'Real YEP 12141 ChIP-exo',
    bamName: '12141_filtered.bam',
    badgePrefix: 'YEP 12141 Real BAM',
    counts: FRAGMENT_SIZE_12141.counts,
    sampledPairs: FRAGMENT_SIZE_12141.sampledPairs,
    landmarks: [
      { bp: 86, label: '86 bp (12141 Peak)' },
      { bp: 147, label: '147 bp (Mono)' },
      { bp: 295, label: '295 bp (Di)' },
    ],
    assayNote:
      'Real 250,000-molecule insert-size distribution extracted from YEP Reb1 12141_filtered.bam (sacCer3): λ-exonuclease digestion trims footprints down to a sharp 86 bp peak (median 127 bp) rather than a mononucleosome ladder.',
  },
};

const ASSAY_ORDER = ['mnase', 'atac', 'benzonase_exo', 'chipexo_12141'];

function computeNiceYTicks(maxVal) {
  const safeMax = Math.max(4, maxVal);
  const rawStep = safeMax / 4;
  const pow10 = Math.pow(10, Math.floor(Math.log10(rawStep)));
  const norm = rawStep / pow10;
  const mult = norm <= 1 ? 1 : norm <= 2 ? 2 : norm <= 2.5 ? 2.5 : norm <= 5 ? 5 : 10;
  const step = mult * pow10;
  const top = Math.ceil(safeMax / step) * step;
  const ticks = [];
  for (let v = 0; v <= top + step * 0.01; v += step) {
    ticks.push(Math.round(v));
  }
  return { ticks, yMax: top };
}

/**
 * Self-contained parser for uploaded 2-column insert-size histograms (.tsv/.txt/.csv),
 * supporting plain `length\tcount`, `samtools stats` (`IS\tlen\tcount`), Picard, and `pe-stat`.
 */
function parseInsertSizeHistogram(text, fileName) {
  const lines = String(text || '').split(/\r?\n/);
  const counts = new Array(500).fill(0);
  let total = 0;
  let parsedRows = 0;

  for (let i = 0; i < lines.length; i += 1) {
    const raw = lines[i].trim();
    if (!raw || raw.startsWith('#')) continue;
    const cols = raw.includes('\t')
      ? raw.split('\t')
      : raw.includes(',')
      ? raw.split(',')
      : raw.split(/\s+/);

    let lenVal;
    let cntVal;
    if (cols[0] === 'IS' && cols.length >= 3) {
      // samtools stats IS line
      lenVal = Number(cols[1]);
      cntVal = Number(cols[2]);
    } else if (cols.length >= 2) {
      lenVal = Number(cols[0]);
      cntVal = Number(cols[1]);
    } else {
      continue;
    }

    if (!Number.isFinite(lenVal) || !Number.isFinite(cntVal) || cntVal < 0) continue;
    const bp = Math.round(lenVal);
    if (bp >= 1 && bp <= 500) {
      counts[bp - 1] += Math.round(cntVal);
      total += Math.round(cntVal);
      parsedRows += 1;
    }
  }

  if (parsedRows < 3 || total <= 0) {
    throw new Error(
      'Could not parse a valid 2-column (length, count) histogram within 1–500 bp. Supports plain TSV/CSV, samtools stats (IS), or Picard metrics.'
    );
  }

  let peakIdx = 0;
  for (let i = 1; i < counts.length; i += 1) {
    if (counts[i] > counts[peakIdx]) peakIdx = i;
  }

  return {
    fileName,
    counts,
    sampledPairs: total,
    landmarks: [
      { bp: peakIdx + 1, label: `${peakIdx + 1} bp (Peak)` },
      { bp: 147, label: '147 bp (Mono)' },
      { bp: 300, label: '300 bp (Di)' },
    ],
  };
}

const SVG_W = 860;
const SVG_H = 278;
const PAD_L = 58;
const PAD_R = 24;
const PAD_T = 30;
const PAD_B = 40;

/**
 * Interactive Paired-End Fragment Length (TLEN) Partitioning Lab
 * supporting canonical MNase/Benzonase, ATAC-seq, Benzonase ChIP-exo ladders,
 * real YEP 12141_filtered.bam (250k molecules), and browser-local histogram upload.
 */
export function FragmentLengthLab({ initialAssay = 'mnase', initialPreset = 'all' }) {
  const resolvedAssay = ASSAY_ALIASES[initialAssay] || 'mnase';
  const resolvedPreset = PRESET_ALIASES[initialPreset] || 'all';
  const startPreset = PRESETS.find((p) => p.id === resolvedPreset) || PRESETS[0];

  const [assayId, setAssayId] = useState(resolvedAssay);
  const [presetId, setPresetId] = useState(startPreset.id);
  const [minLen, setMinLen] = useState(startPreset.min);
  const [maxLen, setMaxLen] = useState(startPreset.max);
  const [hoverBp, setHoverBp] = useState(null);
  const [customHist, setCustomHist] = useState(null);
  const [uploadError, setUploadError] = useState('');

  const isCustom = Boolean(customHist);
  const activeAssay = ASSAY_MODELS[assayId] || ASSAY_MODELS.mnase;
  const counts = isCustom ? customHist.counts : activeAssay.counts;
  const totalSampled = isCustom ? customHist.sampledPairs : activeAssay.sampledPairs;
  const landmarks = isCustom ? customHist.landmarks : activeAssay.landmarks;
  const dataMinBp = 1;
  const dataMaxBp = 500;

  const handleFileUpload = (file, text) => {
    try {
      const parsed = parseInsertSizeHistogram(text, file ? file.name : 'insert_sizes.tsv');
      setCustomHist(parsed);
      setUploadError('');
      setHoverBp(null);
    } catch (err) {
      setUploadError(err instanceof Error ? err.message : 'Failed to parse insert-size file.');
    }
  };

  const handleClearUpload = () => {
    setCustomHist(null);
    setUploadError('');
    setHoverBp(null);
  };

  const handlePresetChange = (nextId) => {
    const found = PRESETS.find((p) => p.id === nextId);
    setPresetId(nextId);
    if (found) {
      setMinLen(found.min);
      setMaxLen(found.max);
    }
  };

  const handleMinSlider = (val) => {
    const clamped = Math.max(1, Math.min(val, maxLen - 5));
    setMinLen(clamped);
    setPresetId('custom');
  };

  const handleMaxSlider = (val) => {
    const clamped = Math.min(500, Math.max(val, minLen + 5));
    setMaxLen(clamped);
    setPresetId('custom');
  };

  const bandStats = useMemo(() => {
    let selected = 0;
    let peakBp = minLen;
    let peakCount = -1;
    let globalMax = 1;

    for (let i = 0; i < counts.length; i += 1) {
      const c = counts[i];
      if (c > globalMax) globalMax = c;
      const bp = dataMinBp + i;
      if (bp >= minLen && bp <= maxLen) {
        selected += c;
        if (c > peakCount) {
          peakCount = c;
          peakBp = bp;
        }
      }
    }

    let medianBp = minLen;
    if (selected > 0) {
      const half = selected / 2;
      let acc = 0;
      for (let i = 0; i < counts.length; i += 1) {
        const bp = dataMinBp + i;
        if (bp < minLen || bp > maxLen) continue;
        acc += counts[i];
        if (acc >= half) {
          medianBp = bp;
          break;
        }
      }
    }

    return {
      selected,
      pct: totalSampled > 0 ? (selected / totalSampled) * 100 : 0,
      peakBp,
      peakCount: Math.max(0, peakCount),
      medianBp,
      globalMax,
    };
  }, [counts, dataMinBp, minLen, maxLen, totalSampled]);

  const { ticks: yTicks, yMax } = useMemo(
    () => computeNiceYTicks(bandStats.globalMax),
    [bandStats.globalMax]
  );

  const activePresetMeta = PRESETS.find((p) => p.id === presetId);

  // SVG plot geometry
  const plotW = SVG_W - PAD_L - PAD_R;
  const plotH = SVG_H - PAD_T - PAD_B;
  const xOf = (bp) => PAD_L + ((bp - dataMinBp) / (dataMaxBp - dataMinBp)) * plotW;
  const yOf = (val) => PAD_T + plotH - (val / Math.max(1, yMax)) * plotH;

  // Build crisp 1-bp / 2-bp density paths
  const { fullAreaPath, fullLinePath, gateAreaPath, gateLinePath } = useMemo(() => {
    const baseY = (PAD_T + plotH).toFixed(1);
    const fullPts = [];
    const gatePts = [];

    for (let i = 0; i < counts.length; i += 2) {
      const bp1 = dataMinBp + i;
      const c1 = counts[i];
      const c2 = i + 1 < counts.length ? counts[i + 1] : c1;
      const avg = (c1 + c2) / 2;
      const bpMid = bp1 + 0.5;
      fullPts.push(`${xOf(bpMid).toFixed(1)},${yOf(avg).toFixed(1)}`);
    }

    for (let bp = minLen; bp <= maxLen; bp += 1) {
      const idx = bp - dataMinBp;
      if (idx < 0 || idx >= counts.length) continue;
      gatePts.push(`${xOf(bp).toFixed(1)},${yOf(counts[idx]).toFixed(1)}`);
    }

    const fullLine = fullPts.length ? `M${fullPts.join(' L')}` : '';
    const fullArea = fullPts.length
      ? `M${xOf(dataMinBp).toFixed(1)},${baseY} L${fullPts.join(' L')} L${xOf(dataMaxBp).toFixed(
          1
        )},${baseY} Z`
      : '';

    const gateLine = gatePts.length ? `M${gatePts.join(' L')}` : '';
    const gateArea = gatePts.length
      ? `M${xOf(minLen).toFixed(1)},${baseY} L${gatePts.join(' L')} L${xOf(maxLen).toFixed(
          1
        )},${baseY} Z`
      : '';

    return {
      fullAreaPath: fullArea,
      fullLinePath: fullLine,
      gateAreaPath: gateArea,
      gateLinePath: gateLine,
    };
  }, [counts, dataMinBp, dataMaxBp, minLen, maxLen, yMax]);

  const handleMouseMove = (e) => {
    const rect = e.currentTarget.getBoundingClientRect();
    if (!rect.width) return;
    const svgX = ((e.clientX - rect.left) / rect.width) * SVG_W;
    const frac = (svgX - PAD_L) / plotW;
    if (frac < 0 || frac > 1) {
      setHoverBp(null);
      return;
    }
    const bp = Math.round(dataMinBp + frac * (dataMaxBp - dataMinBp));
    setHoverBp(Math.max(dataMinBp, Math.min(dataMaxBp, bp)));
  };

  const hoverCount = hoverBp !== null ? counts[hoverBp - dataMinBp] || 0 : 0;
  const hoverInGate = hoverBp !== null && hoverBp >= minLen && hoverBp <= maxLen;
  const activeBam = isCustom ? 'your_sample_filtered.bam' : activeAssay.bamName;

  const downloads = useMemo(
    () => [
      {
        label: 'TLEN Histogram (.tsv)',
        filename: `${isCustom ? 'uploaded' : assayId}_tlen_${minLen}_${maxLen}bp.tsv`,
        getContent: () => {
          const lines = ['tlen_bp\tmolecules\tpct_of_library\tin_selected_gate'];
          for (let i = 0; i < counts.length; i += 1) {
            const bp = dataMinBp + i;
            const c = counts[i];
            const pct = ((c / Math.max(1, totalSampled)) * 100).toFixed(4);
            const inBand = bp >= minLen && bp <= maxLen ? 'yes' : 'no';
            lines.push(`${bp}\t${c}\t${pct}\t${inBand}`);
          }
          return `${lines.join('\n')}\n`;
        },
      },
      {
        label: 'Size-Band Summary (.txt)',
        filename: `${isCustom ? 'uploaded' : assayId}_band_${minLen}_${maxLen}bp_summary.txt`,
        getContent: () =>
          [
            `# Paired-End TLEN Partitioning Summary (${isCustom ? customHist.fileName : activeAssay.label})`,
            `sampled_pairs\t${totalSampled}`,
            `selected_min_bp\t${minLen}`,
            `selected_max_bp\t${maxLen}`,
            `selected_molecules\t${bandStats.selected}`,
            `pct_of_library\t${bandStats.pct.toFixed(2)}%`,
            `band_peak_bp\t${bandStats.peakBp}`,
            `band_median_bp\t${bandStats.medianBp}`,
          ].join('\n') + '\n',
      },
    ],
    [isCustom, customHist, assayId, activeAssay.label, counts, dataMinBp, totalSampled, minLen, maxLen, bandStats]
  );

  const cliCommand = useMemo(() => {
    const outTag = `${minLen}_${maxLen}bp`;
    return [
      `# Option A: Partition paired-end BAM by TLEN (${minLen}–${maxLen} bp) via samtools (aligner_toolkit:1.1)`,
      'apptainer exec oras://ghcr.io/epigenomicscode/egc-containers/aligner_toolkit:1.1 bash -c \'',
      `  samtools view -h ${activeBam} \\`,
      `    | awk '\''BEGIN{OFS="\\t"} /^@/ || ($9 >= ${minLen} && $9 <= ${maxLen}) || ($9 <= -${minLen} && $9 >= -${maxLen})'\'' \\`,
      `    | samtools view -@ 4 -b -o ${activeBam.replace('.bam', '')}_${outTag}.bam -`,
      `  samtools index ${activeBam.replace('.bam', '')}_${outTag}.bam`,
      "'",
      '',
      `# Option B: Call peaks directly on the ${minLen}–${maxLen} bp fragment gate via peak_calling_toolkit:1.0`,
      'apptainer exec oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0 \\',
      `  egc-genetrack pipeline ${activeBam} --min-insert ${minLen} --max-insert ${maxLen} -s 5 -e 20 -F 1 -u 0 -d 80`,
    ].join('\n');
  }, [activeBam, minLen, maxLen]);

  const uploadConfig = useMemo(
    () => ({
      label: 'Upload Insert-Size Histogram (.tsv / .txt)',
      accept: '.tsv,.txt,.csv',
      hint: '2 columns (length, count), samtools stats (IS lines), or Picard CollectInsertSizeMetrics table.',
      activeFileName: customHist ? customHist.fileName : '',
      error: uploadError,
      onFileSelect: handleFileUpload,
      onClear: handleClearUpload,
    }),
    [customHist, uploadError]
  );

  return (
    <LabShell
      title="Paired-End Fragment Length (TLEN) Partitioning Lab"
      subtitle={
        isCustom
          ? `Uploaded insert-size histogram: ${customHist.fileName} (${totalSampled.toLocaleString('en-US')} molecules, 1–500 bp)`
          : `${activeAssay.label} — ${totalSampled.toLocaleString('en-US')} paired fragments (1–500 bp)`
      }
      datasetLabel={
        isCustom ? `${customHist.fileName} · ${minLen}–${maxLen} bp` : `${activeAssay.badgePrefix} · ${minLen}–${maxLen} bp`
      }
      hypothesisPrompt="Switch the Assay / Library dropdown between MNase-seq/Benzonase-seq, ATAC-seq, Benzonase ChIP-exo, and real YEP 12141 ChIP-exo, then gate sub-nucleosomal (20–100 bp), mononucleosome (130–180 bp), bridged (150–280 bp), or dinucleosome (260–340 bp) molecules."
      downloads={downloads}
      cliCommand={cliCommand}
      cliLabel="Reproducibility CLI (samtools + peak_calling_toolkit:1.0)"
      uploadConfig={uploadConfig}
    >
      <div className={styles.nlRoot}>
        {/* Assay Selector + Preset Selector */}
        <div className={styles.toolbar}>
          <div className={styles.controlField} style={{ flex: '1 1 280px' }}>
            <label htmlFor="fl-assay" className={styles.controlLabel}>
              Assay / Library
            </label>
            <select
              id="fl-assay"
              className={styles.select}
              value={isCustom ? 'uploaded' : assayId}
              onChange={(e) => {
                if (e.target.value !== 'uploaded') {
                  setCustomHist(null);
                  setUploadError('');
                  setAssayId(e.target.value);
                  setHoverBp(null);
                }
              }}
            >
              {ASSAY_ORDER.map((id) => (
                <option key={id} value={id}>
                  {ASSAY_MODELS[id].label}
                </option>
              ))}
              {isCustom ? (
                <option value="uploaded">Uploaded: {customHist.fileName}</option>
              ) : null}
            </select>
          </div>

          <div className={styles.controlField} style={{ flex: '1 1 240px' }}>
            <label htmlFor="fl-preset" className={styles.controlLabel}>
              Size-Band Preset
            </label>
            <select
              id="fl-preset"
              className={styles.select}
              value={presetId}
              onChange={(e) => handlePresetChange(e.target.value)}
            >
              {PRESETS.map((p) => (
                <option key={p.id} value={p.id}>
                  {p.label}
                </option>
              ))}
              {presetId === 'custom' ? (
                <option value="custom">
                  Custom Gate ({minLen}–{maxLen} bp)
                </option>
              ) : null}
            </select>
          </div>

          <button
            type="button"
            className={styles.subtleBtn}
            onClick={() => handlePresetChange('all')}
          >
            Reset (1–500 bp)
          </button>
        </div>

        {/* Dual Min / Max Length Sliders (min={1}) */}
        <div className={styles.sliderRow}>
          <div className={styles.sliderItem}>
            <div className={styles.sliderHeader}>
              <label htmlFor="fl-min">Min Length Gate</label>
              <span className={styles.sliderValue}>{minLen} bp</span>
            </div>
            <input
              id="fl-min"
              type="range"
              min={1}
              max={495}
              step={1}
              value={minLen}
              onChange={(e) => handleMinSlider(Number(e.target.value))}
              className={styles.rangeInput}
            />
          </div>

          <div className={styles.sliderItem}>
            <div className={styles.sliderHeader}>
              <label htmlFor="fl-max">Max Length Gate</label>
              <span className={styles.sliderValue}>{maxLen} bp</span>
            </div>
            <input
              id="fl-max"
              type="range"
              min={6}
              max={500}
              step={1}
              value={maxLen}
              onChange={(e) => handleMaxSlider(Number(e.target.value))}
              className={styles.rangeInput}
            />
          </div>
        </div>

        {/* Live KPIs */}
        <div className={styles.kpiGrid}>
          <div className={styles.kpiCard}>
            <div className={styles.kpiLabel}>Selected Molecules</div>
            <div className={styles.kpiValue}>
              {bandStats.selected.toLocaleString('en-US')}
            </div>
            <div className={styles.kpiSub}>
              of {totalSampled.toLocaleString('en-US')} paired fragments
            </div>
          </div>

          <div className={styles.kpiCard}>
            <div className={styles.kpiLabel}>% of Library</div>
            <div className={styles.kpiValue}>{bandStats.pct.toFixed(1)}%</div>
            <div className={styles.kpiSub}>
              Gate [{minLen}, {maxLen}] bp
            </div>
          </div>

          <div className={styles.kpiCard}>
            <div className={styles.kpiLabel}>Band Peak bp</div>
            <div className={styles.kpiValue}>{bandStats.peakBp} bp</div>
            <div className={styles.kpiSub}>
              {bandStats.peakCount.toLocaleString('en-US')} molecules at mode
            </div>
          </div>

          <div className={styles.kpiCard}>
            <div className={styles.kpiLabel}>Band Median bp</div>
            <div className={styles.kpiValue}>{bandStats.medianBp} bp</div>
            <div className={styles.kpiSub}>50th percentile inside gate</div>
          </div>
        </div>

        {/* Fragment-Length Density Histogram SVG */}
        <div className={styles.plotCard}>
          <div className={styles.plotHeader}>
            <span className={styles.plotTitle}>
              Paired-End Fragment Length Density ({isCustom ? customHist.fileName : activeAssay.shortLabel})
            </span>
            <div className={styles.legendRow}>
              <span className={styles.legendItem}>
                <span className={styles.swatch} style={{ background: '#0f766e' }} />
                Selected Gate ({minLen}–{maxLen} bp)
              </span>
              <span className={styles.legendItem}>
                <span className={styles.swatch} style={{ background: '#94a3b8' }} />
                Excluded Library
              </span>
            </div>
          </div>

          <svg
            viewBox={`0 0 ${SVG_W} ${SVG_H}`}
            className={styles.svgChart}
            role="img"
            aria-label={`Paired-end fragment length distribution histogram for ${activeAssay.shortLabel}`}
            onMouseMove={handleMouseMove}
            onMouseLeave={() => setHoverBp(null)}
          >
            {/* Dynamic Horizontal Grid Lines */}
            {yTicks.map((yt) => {
              const y = yOf(yt);
              return (
                <g key={yt}>
                  <line
                    x1={PAD_L}
                    x2={SVG_W - PAD_R}
                    y1={y}
                    y2={y}
                    stroke="var(--nl-grid)"
                    strokeWidth="1"
                  />
                  <text
                    x={PAD_L - 8}
                    y={y + 4}
                    textAnchor="end"
                    fontSize="10.5"
                    fill="var(--nl-text-muted)"
                  >
                    {yt.toLocaleString('en-US')}
                  </text>
                </g>
              );
            })}

            {/* Shaded gate backdrop */}
            <rect
              x={xOf(minLen)}
              y={PAD_T}
              width={Math.max(2, xOf(maxLen) - xOf(minLen))}
              height={plotH}
              fill="rgba(15, 118, 110, 0.08)"
            />

            {/* Assay-Specific Physical Landmarks */}
            {landmarks.map((lm) => {
              const x = xOf(lm.bp);
              return (
                <g key={`${lm.bp}-${lm.label}`}>
                  <line
                    x1={x}
                    x2={x}
                    y1={PAD_T}
                    y2={PAD_T + plotH}
                    stroke="var(--nl-border)"
                    strokeWidth="1"
                    strokeDasharray="3,3"
                  />
                  <text
                    x={x}
                    y={PAD_T - 9}
                    textAnchor="middle"
                    fontSize="9.5"
                    fontWeight="600"
                    fill="var(--nl-text-muted)"
                  >
                    {lm.label}
                  </text>
                </g>
              );
            })}

            {/* Full distribution muted backdrop */}
            <path d={fullAreaPath} fill="rgba(148, 163, 184, 0.28)" />
            <path d={fullLinePath} fill="none" stroke="#94a3b8" strokeWidth="1.5" />

            {/* Selected size-band fill & crisp curve */}
            <path d={gateAreaPath} fill="rgba(15, 118, 110, 0.34)" />
            <path d={gateLinePath} fill="none" stroke="#0f766e" strokeWidth="2.2" />

            {/* Band Median dashed line */}
            <line
              x1={xOf(bandStats.medianBp)}
              x2={xOf(bandStats.medianBp)}
              y1={PAD_T + 12}
              y2={PAD_T + plotH}
              stroke="#d97706"
              strokeWidth="1.6"
              strokeDasharray="4,3"
            />

            {/* Min / Max Gate boundary rails */}
            <line
              x1={xOf(minLen)}
              x2={xOf(minLen)}
              y1={PAD_T}
              y2={PAD_T + plotH}
              stroke="#0f766e"
              strokeWidth="2"
            />
            <line
              x1={xOf(maxLen)}
              x2={xOf(maxLen)}
              y1={PAD_T}
              y2={PAD_T + plotH}
              stroke="#0f766e"
              strokeWidth="2"
            />

            {/* Hover crosshair */}
            {hoverBp !== null ? (
              <g>
                <line
                  x1={xOf(hoverBp)}
                  x2={xOf(hoverBp)}
                  y1={PAD_T}
                  y2={PAD_T + plotH}
                  stroke="var(--nl-primary)"
                  strokeWidth="1.25"
                />
                <circle
                  cx={xOf(hoverBp)}
                  cy={yOf(hoverCount)}
                  r="4"
                  fill={hoverInGate ? '#0f766e' : '#64748b'}
                  stroke="#ffffff"
                  strokeWidth="1.5"
                />
              </g>
            ) : null}

            {/* X-axis ticks */}
            {[1, 50, 100, 150, 200, 250, 300, 350, 400, 450, 500].map((bp) => (
              <g key={bp}>
                <line
                  x1={xOf(bp)}
                  x2={xOf(bp)}
                  y1={PAD_T + plotH}
                  y2={PAD_T + plotH + 5}
                  stroke="var(--nl-text-muted)"
                  strokeWidth="1"
                />
                <text
                  x={xOf(bp)}
                  y={PAD_T + plotH + 18}
                  textAnchor="middle"
                  fontSize="10.5"
                  fill="var(--nl-text-muted)"
                >
                  {bp}
                </text>
              </g>
            ))}

            <text
              x={PAD_L + plotW / 2}
              y={SVG_H - 4}
              textAnchor="middle"
              fontSize="11"
              fontWeight="600"
              fill="var(--nl-text-muted)"
            >
              Paired-End Fragment Length |TLEN| (bp)
            </text>
            <text
              x={14}
              y={PAD_T + plotH / 2}
              textAnchor="middle"
              fontSize="10.5"
              fontWeight="600"
              fill="var(--nl-text-muted)"
              transform={`rotate(-90 14 ${PAD_T + plotH / 2})`}
            >
              Molecules / bp
            </text>
          </svg>

          <div className={styles.hoverBar}>
            {hoverBp !== null ? (
              <>
                <span>
                  TLEN: <strong>{hoverBp} bp</strong> ({hoverInGate ? 'Inside Gate' : 'Excluded'})
                </span>
                <span>
                  Molecules: <strong>{hoverCount.toLocaleString('en-US')}</strong> (
                  {((hoverCount / Math.max(1, totalSampled)) * 100).toFixed(2)}% of library)
                </span>
              </>
            ) : (
              <span>
                Hover along the histogram to inspect single-bp molecule counts (amber dashed line =
                band median {bandStats.medianBp} bp).
              </span>
            )}
          </div>
        </div>

        {/* Assay & Gate Interpretation Callout */}
        <div className={styles.callout} style={{ marginBottom: 0 }}>
          <strong>{isCustom ? 'Uploaded Library Summary:' : 'Assay & Gate Context:'}</strong>{' '}
          {isCustom
            ? `Custom gate ${minLen}–${maxLen} bp selects ${bandStats.selected.toLocaleString('en-US')} fragments (${bandStats.pct.toFixed(1)}% of ${totalSampled.toLocaleString('en-US')}; peak ${bandStats.peakBp} bp, median ${bandStats.medianBp} bp).`
            : `${activeAssay.assayNote} ${
                activePresetMeta && presetId !== 'all' ? activePresetMeta.note : ''
              }`}
        </div>
      </div>
    </LabShell>
  );
}

export default FragmentLengthLab;

import React, { useState, useMemo } from 'react';
import { FEATURE_PEAK_PILEUP } from '@site/src/data/toyDatasets/realYepExtras';
import { LabShell } from '@site/src/components/workbench/LabShell';
import styles from './newLabs.module.css';

const FEATURE_KEYS = ['tss', 'promoter', 'tes', 'genemid'];

const FEATURE_OPTIONS = [
  { key: 'tss', label: 'Yeast TSS', short: 'TSS', bedFile: '12141_TSS_Bound.bed' },
  { key: 'promoter', label: 'Yeast Promoters', short: 'Promoter', bedFile: '12141_Promoter_Bound.bed' },
  { key: 'tes', label: 'Yeast TES', short: 'TES', bedFile: '12141_TES_Bound.bed' },
  { key: 'genemid', label: 'Gene Midpoints', short: 'Gene Body', bedFile: '12141_GENEMID_Bound.bed' },
];

const YEAST_ROMAN_TO_NUM = {
  chrI: 'chr1',
  chrII: 'chr2',
  chrIII: 'chr3',
  chrIV: 'chr4',
  chrV: 'chr5',
  chrVI: 'chr6',
  chrVII: 'chr7',
  chrVIII: 'chr8',
  chrIX: 'chr9',
  chrX: 'chr10',
  chrXI: 'chr11',
  chrXII: 'chr12',
  chrXIII: 'chr13',
  chrXIV: 'chr14',
  chrXV: 'chr15',
  chrXVI: 'chr16',
};

function normalizeChrom(c) {
  const s = String(c || '').trim();
  return YEAST_ROMAN_TO_NUM[s] || s;
}

/**
 * Self-contained parser for uploaded Peaks (.bed or .gff/.gff3).
 */
function parsePeaksBedOrGff(text, fileName) {
  const lines = String(text || '').split(/\r?\n/);
  const peaks = [];
  for (let i = 0; i < lines.length; i += 1) {
    const raw = lines[i].trim();
    if (!raw || raw.startsWith('#') || raw.startsWith('track') || raw.startsWith('browser')) {
      continue;
    }
    const cols = raw.includes('\t') ? raw.split('\t') : raw.split(/\s+/);
    // Detect 9-col GFF (cols[3], cols[4] numeric coordinates)
    if (cols.length >= 8 && Number.isFinite(Number(cols[3])) && Number.isFinite(Number(cols[4]))) {
      const start = Number(cols[3]);
      const end = Number(cols[4]);
      const score = Number.isFinite(Number(cols[5])) ? Number(cols[5]) : 1;
      peaks.push({
        chrom: normalizeChrom(cols[0]),
        mid: Math.round((start + end) / 2),
        score,
      });
    } else if (
      cols.length >= 3 &&
      Number.isFinite(Number(cols[1])) &&
      Number.isFinite(Number(cols[2]))
    ) {
      const start = Number(cols[1]);
      const end = Number(cols[2]);
      const score = cols.length >= 5 && Number.isFinite(Number(cols[4])) ? Number(cols[4]) : 1;
      peaks.push({
        chrom: normalizeChrom(cols[0]),
        mid: Math.round((start + end) / 2),
        score,
      });
    }
  }
  if (peaks.length === 0) {
    throw new Error(
      `No valid peak intervals found in ${fileName}. Expected BED (chrom, start, end) or 9-column GFF.`
    );
  }
  return { fileName, peaks };
}

/**
 * Self-contained parser for uploaded 3–6+ column Features BED (.bed) with strand.
 */
function parseFeaturesBed(text, fileName) {
  const lines = String(text || '').split(/\r?\n/);
  const features = [];
  for (let i = 0; i < lines.length; i += 1) {
    const raw = lines[i].trim();
    if (!raw || raw.startsWith('#') || raw.startsWith('track') || raw.startsWith('browser')) {
      continue;
    }
    const cols = raw.includes('\t') ? raw.split('\t') : raw.split(/\s+/);
    if (cols.length < 3) continue;
    const start = Number(cols[1]);
    const end = Number(cols[2]);
    if (!Number.isFinite(start) || !Number.isFinite(end)) continue;
    const strand = cols.length >= 6 && cols[5] === '-' ? '-' : '+';
    const anchorPos = end - start <= 2 ? Math.round((start + end) / 2) : strand === '-' ? end : start;
    const score = cols.length >= 5 && Number.isFinite(Number(cols[4])) ? Number(cols[4]) : 1;
    features.push({
      id: cols[3] || `feat_${features.length + 1}`,
      chrom: normalizeChrom(cols[0]),
      pos: anchorPos,
      strand,
      score,
    });
  }
  if (features.length === 0) {
    throw new Error(
      `No valid feature intervals found in ${fileName}. Expected 3–6 column BED (chrom, start, end, name, score, strand).`
    );
  }
  return { fileName, features };
}

/**
 * Compute real signed peak-to-feature offsets within +/-maxWin bp via binary search per chromosome.
 */
function computeRelativePileup(peaks, features, maxWin = 500) {
  const byChrom = new Map();
  for (let i = 0; i < peaks.length; i += 1) {
    const p = peaks[i];
    if (!byChrom.has(p.chrom)) byChrom.set(p.chrom, []);
    byChrom.get(p.chrom).push(p.mid);
  }
  byChrom.forEach((arr) => arr.sort((a, b) => a - b));

  const featureChroms = new Set(features.map((f) => f.chrom));
  let sharedChroms = 0;
  featureChroms.forEach((c) => {
    if (byChrom.has(c)) sharedChroms += 1;
  });

  const egcOriented = [];
  const egcUnoriented = [];
  let featuresWithEgcPeak = 0;
  const rasterCandidates = [];

  for (let i = 0; i < features.length; i += 1) {
    const feat = features[i];
    const arr = byChrom.get(feat.chrom);
    if (!arr || arr.length === 0) continue;

    // Lower bound for feat.pos - maxWin
    const loTarget = feat.pos - maxWin;
    const hiTarget = feat.pos + maxWin;
    let lo = 0;
    let hi = arr.length;
    while (lo < hi) {
      const mid = (lo + hi) >> 1;
      if (arr[mid] < loTarget) lo = mid + 1;
      else hi = mid;
    }

    const rowOriented = [];
    for (let j = lo; j < arr.length && arr[j] <= hiTarget; j += 1) {
      const unorient = arr[j] - feat.pos;
      const orient = feat.strand === '-' ? -unorient : unorient;
      egcOriented.push(orient);
      egcUnoriented.push(unorient);
      rowOriented.push(orient);
    }

    if (rowOriented.length > 0) {
      featuresWithEgcPeak += 1;
      rowOriented.sort((a, b) => a - b);
      const nearest = rowOriented.reduce(
        (best, d) => (Math.abs(d) < Math.abs(best) ? d : best),
        rowOriented[0]
      );
      rasterCandidates.push({
        id: feat.id,
        chrom: feat.chrom,
        pos: feat.pos,
        strand: feat.strand,
        score: feat.score,
        egc: rowOriented,
        chex: [],
        nearest,
      });
    }
  }

  // Pick up to 60 well-spaced raster rows sorted by nearest offset
  rasterCandidates.sort((a, b) => a.nearest - b.nearest);
  let raster = rasterCandidates;
  if (rasterCandidates.length > 60) {
    const step = rasterCandidates.length / 60;
    raster = [];
    for (let k = 0; k < 60; k += 1) {
      raster.push(rasterCandidates[Math.floor(k * step)]);
    }
  }

  return {
    totalFeatures: features.length,
    featuresWithEgcPeak,
    featuresWithChexPeak: 0,
    egcOriented,
    egcUnoriented,
    chexOriented: [],
    chexUnoriented: [],
    raster,
    sharedChroms,
  };
}

const DENS_W = 860;
const DENS_H = 250;
const D_PAD_L = 54;
const D_PAD_R = 22;
const D_PAD_T = 24;
const D_PAD_B = 38;

const RAST_W = 540;
const RAST_H = 290;
const R_PAD_L = 44;
const R_PAD_R = 16;
const R_PAD_T = 20;
const R_PAD_B = 34;

const BAR_W = 340;
const BAR_H = 290;
const B_PAD_L = 88;
const B_PAD_R = 46;
const B_PAD_T = 26;
const B_PAD_B = 36;

function computeMedian(nums) {
  if (!nums || nums.length === 0) return null;
  const sorted = nums.slice().sort((a, b) => a - b);
  const mid = Math.floor(sorted.length / 2);
  if (sorted.length % 2 === 1) return sorted[mid];
  return Math.round((sorted[mid - 1] + sorted[mid]) / 2);
}

function binOffsets(offsets, windowBp, binBp) {
  const nBins = Math.max(1, Math.round((2 * windowBp) / binBp));
  const counts = new Array(nBins).fill(0);
  const inWindow = [];
  for (let i = 0; i < offsets.length; i += 1) {
    const d = offsets[i];
    if (d < -windowBp || d > windowBp) continue;
    inWindow.push(d);
    const idx = Math.min(nBins - 1, Math.floor((d + windowBp) / binBp));
    counts[idx] += 1;
  }
  const bins = new Array(nBins);
  for (let i = 0; i < nBins; i += 1) {
    const start = -windowBp + i * binBp;
    const end = start + binBp;
    bins[i] = {
      index: i,
      start,
      end,
      center: start + binBp / 2,
      count: counts[i],
    };
  }
  return { bins, inWindow };
}

function formatSignedBp(val) {
  if (val === null || val === undefined || Number.isNaN(val)) return '—';
  const rounded = Math.round(val);
  if (rounded > 0) return `+${rounded} bp`;
  return `${rounded} bp`;
}

/**
 * Interactive Feature-Relative Peak Pileup Lab built on real YEP 12141 Reb1 peaks
 * (EGC-genetrack + CWPair and ChExMix) anchored to sacCer3 TSS, Promoter, TES, and Gene Midpoints,
 * plus 2-slot browser-local Peaks (.bed/.gff) + Features (.bed) upload.
 */
export function FeaturePeakPileupLab({ initialFeature = 'tss' }) {
  const validInitial = FEATURE_KEYS.includes(initialFeature) ? initialFeature : 'tss';
  const [featureKey, setFeatureKey] = useState(validInitial);
  const [caller, setCaller] = useState('egc'); // 'egc' | 'chex' | 'both'
  const [orientation, setOrientation] = useState('oriented'); // 'oriented' | 'unoriented'
  const [windowBp, setWindowBp] = useState(500);
  const [binBp, setBinBp] = useState(20);
  const [hoverBinIdx, setHoverBinIdx] = useState(null);
  const [hoverRowIdx, setHoverRowIdx] = useState(null);

  const [customPeaks, setCustomPeaks] = useState(null);
  const [customFeatures, setCustomFeatures] = useState(null);
  const [uploadError, setUploadError] = useState('');

  const featureMeta = FEATURE_OPTIONS.find((f) => f.key === featureKey) || FEATURE_OPTIONS[0];
  const builtInFeatureData =
    FEATURE_PEAK_PILEUP.features[featureKey] || FEATURE_PEAK_PILEUP.features.tss;

  const handlePeaksUpload = (file, text) => {
    try {
      const parsed = parsePeaksBedOrGff(text, file ? file.name : 'uploaded_peaks.bed');
      setCustomPeaks(parsed);
      setCaller('egc');
      setUploadError('');
      setHoverBinIdx(null);
      setHoverRowIdx(null);
    } catch (err) {
      setUploadError(err instanceof Error ? err.message : 'Failed to parse peaks file.');
    }
  };

  const handleFeaturesUpload = (file, text) => {
    try {
      const parsed = parseFeaturesBed(text, file ? file.name : 'uploaded_features.bed');
      setCustomFeatures(parsed);
      setUploadError('');
      setHoverBinIdx(null);
      setHoverRowIdx(null);
    } catch (err) {
      setUploadError(err instanceof Error ? err.message : 'Failed to parse features BED file.');
    }
  };

  const handleClearUpload = () => {
    setCustomPeaks(null);
    setCustomFeatures(null);
    setUploadError('');
    setHoverBinIdx(null);
    setHoverRowIdx(null);
  };

  // Compute live custom pileup whenever user uploads Peaks (with optional Features)
  const customComputed = useMemo(() => {
    if (!customPeaks) return null;
    const anchorFeatures = customFeatures
      ? customFeatures.features
      : builtInFeatureData.raster.map((r) => ({
          id: r.id,
          chrom: normalizeChrom(r.chrom),
          pos: r.pos,
          strand: r.strand,
          score: r.score,
        }));
    const res = computeRelativePileup(customPeaks.peaks, anchorFeatures, 500);
    return {
      ...res,
      label: customFeatures
        ? `${customPeaks.fileName} vs. ${customFeatures.fileName}`
        : `${customPeaks.fileName} vs. Embedded ${featureMeta.label} (${anchorFeatures.length} anchors)`,
    };
  }, [customPeaks, customFeatures, builtInFeatureData.raster, featureMeta.label]);

  const isCustomActive = Boolean(customComputed);
  const featureData = isCustomActive ? customComputed : builtInFeatureData;
  const activeCaller = isCustomActive ? 'egc' : caller;

  const egcRaw = orientation === 'oriented' ? featureData.egcOriented : featureData.egcUnoriented;
  const chexRaw = orientation === 'oriented' ? featureData.chexOriented : featureData.chexUnoriented;

  const egcBinned = useMemo(() => binOffsets(egcRaw, windowBp, binBp), [egcRaw, windowBp, binBp]);
  const chexBinned = useMemo(() => binOffsets(chexRaw, windowBp, binBp), [chexRaw, windowBp, binBp]);

  const egcMedian = useMemo(() => computeMedian(egcBinned.inWindow), [egcBinned.inWindow]);
  const chexMedian = useMemo(() => computeMedian(chexBinned.inWindow), [chexBinned.inWindow]);
  const activeMedian = activeCaller === 'chex' ? chexMedian : egcMedian;

  const maxBinCount = useMemo(() => {
    let m = 4;
    if (activeCaller === 'egc' || activeCaller === 'both') {
      for (let i = 0; i < egcBinned.bins.length; i += 1) {
        if (egcBinned.bins[i].count > m) m = egcBinned.bins[i].count;
      }
    }
    if (activeCaller === 'chex' || activeCaller === 'both') {
      for (let i = 0; i < chexBinned.bins.length; i += 1) {
        if (chexBinned.bins[i].count > m) m = chexBinned.bins[i].count;
      }
    }
    return m;
  }, [activeCaller, egcBinned.bins, chexBinned.bins]);

  const modeBin = useMemo(() => {
    const bins = activeCaller === 'chex' ? chexBinned.bins : egcBinned.bins;
    let best = bins[0] || { start: 0, end: 0, center: 0, count: 0 };
    for (let i = 1; i < bins.length; i += 1) {
      if (bins[i].count > best.count) best = bins[i];
    }
    return best;
  }, [activeCaller, egcBinned.bins, chexBinned.bins]);

  // Orient & sort the up-to-60-feature raster rows dynamically
  const rasterRows = useMemo(() => {
    const flipIfUnoriented = (row, arr) => {
      if (orientation === 'oriented' || row.strand !== '-') return arr;
      return arr.map((d) => -d).sort((a, b) => a - b);
    };
    const mapped = featureData.raster.map((row) => {
      const egcPts = flipIfUnoriented(row, row.egc);
      const chexPts = flipIfUnoriented(row, row.chex);
      const pool =
        activeCaller === 'egc'
          ? egcPts
          : activeCaller === 'chex'
          ? chexPts
          : egcPts.length > 0
          ? egcPts
          : chexPts;
      let nearest = orientation === 'oriented' || row.strand !== '-' ? row.nearest : -row.nearest;
      if (pool.length > 0) {
        nearest = pool.reduce((best, d) => (Math.abs(d) < Math.abs(best) ? d : best), pool[0]);
      }
      return {
        ...row,
        egcPts,
        chexPts,
        sortKey: nearest,
      };
    });
    return mapped.sort((a, b) => a.sortKey - b.sortKey);
  }, [featureData.raster, orientation, activeCaller]);

  // Density plot geometry
  const dPlotW = DENS_W - D_PAD_L - D_PAD_R;
  const dPlotH = DENS_H - D_PAD_T - D_PAD_B;
  const dX = (bp) => D_PAD_L + ((bp + windowBp) / (2 * windowBp)) * dPlotW;
  const dY = (val) => D_PAD_T + dPlotH - (val / maxBinCount) * dPlotH;

  const buildAreaPath = (bins) => {
    if (!bins.length) return '';
    const base = (D_PAD_T + dPlotH).toFixed(1);
    const pts = bins.map((b) => `${dX(b.center).toFixed(1)},${dY(b.count).toFixed(1)}`);
    const firstX = dX(bins[0].center).toFixed(1);
    const lastX = dX(bins[bins.length - 1].center).toFixed(1);
    return `M${firstX},${base} L${pts.join(' L')} L${lastX},${base} Z`;
  };

  const buildLinePath = (bins) => {
    if (!bins.length) return '';
    return bins
      .map((b, i) => `${i === 0 ? 'M' : 'L'}${dX(b.center).toFixed(1)},${dY(b.count).toFixed(1)}`)
      .join(' ');
  };

  const xTicks = useMemo(() => {
    const step = windowBp === 200 ? 100 : windowBp === 350 ? 175 : 250;
    const out = [];
    for (let v = -windowBp; v <= windowBp; v += step) out.push(v);
    if (out[out.length - 1] !== windowBp) out.push(windowBp);
    return out;
  }, [windowBp]);

  const yTicks = useMemo(() => {
    const mid = Math.round(maxBinCount / 2);
    return [0, mid, maxBinCount];
  }, [maxBinCount]);

  // Raster plot geometry
  const rPlotW = RAST_W - R_PAD_L - R_PAD_R;
  const rPlotH = RAST_H - R_PAD_T - R_PAD_B;
  const rX = (bp) => R_PAD_L + ((bp + windowBp) / (2 * windowBp)) * rPlotW;
  const rRowH = rPlotH / Math.max(1, rasterRows.length);

  // Genome-wide enrichment bar chart data
  const summaryBars = useMemo(() => {
    const items = FEATURE_OPTIONS.map((opt) => {
      const f = FEATURE_PEAK_PILEUP.features[opt.key];
      const s = FEATURE_PEAK_PILEUP.summary[opt.key];
      return {
        key: opt.key,
        short: opt.short,
        egcCount: s.egcPeaksIn500bp,
        chexCount: s.chexPeaksIn500bp,
        egcPct: (f.featuresWithEgcPeak / f.totalFeatures) * 100,
        chexPct: (f.featuresWithChexPeak / f.totalFeatures) * 100,
        medianOffset: s.medianOffset,
      };
    });
    const maxVal = Math.max(...items.map((it) => Math.max(it.egcCount, it.chexCount)), 1);
    return { items, maxVal };
  }, []);

  const featuresWithActivePeak =
    activeCaller === 'chex' ? featureData.featuresWithChexPeak : featureData.featuresWithEgcPeak;
  const pctWithPeak =
    featureData.totalFeatures > 0
      ? ((featuresWithActivePeak / featureData.totalFeatures) * 100).toFixed(1)
      : '0.0';

  const activeAnchorShort = customFeatures ? 'Feature' : featureMeta.short;

  // Exports
  const downloads = useMemo(() => {
    const prefix = isCustomActive ? 'uploaded' : '12141';
    const tag = `${customFeatures ? 'custom_features' : featureKey}_${orientation}_w${windowBp}_b${binBp}`;
    return [
      {
        label: 'GenoPlotter Composite (.out)',
        filename: `${prefix}_feature_pileup_${tag}.out`,
        getContent: () => {
          const xCols = egcBinned.bins.map((b) => b.start);
          const lines = [`\t${xCols.join('\t')}`];
          if (activeCaller === 'egc' || activeCaller === 'both') {
            lines.push(
              `${prefix}_peaks_${featureKey}_${orientation}\t${egcBinned.bins
                .map((b) => b.count)
                .join('\t')}`
            );
          }
          if (!isCustomActive && (activeCaller === 'chex' || activeCaller === 'both')) {
            lines.push(
              `12141_ChExMix_${featureKey}_${orientation}\t${chexBinned.bins
                .map((b) => b.count)
                .join('\t')}`
            );
          }
          return `${lines.join('\n')}\n`;
        },
      },
      {
        label: 'Feature Peak Distance Table (.tsv)',
        filename: `${prefix}_${featureKey}_peak_distances.tsv`,
        getContent: () => {
          const header =
            'feature_id\tchrom\tfeature_pos\tstrand\tfeature_score\tnearest_offset_bp\tegc_offsets_bp\tchexmix_offsets_bp';
          const body = rasterRows.map((r) =>
            [
              r.id,
              r.chrom,
              r.pos,
              r.strand,
              r.score,
              r.sortKey,
              r.egcPts.length ? r.egcPts.join(',') : 'NA',
              r.chexPts.length ? r.chexPts.join(',') : 'NA',
            ].join('\t')
          );
          return `${[header, ...body].join('\n')}\n`;
        },
      },
    ];
  }, [
    isCustomActive,
    customFeatures,
    featureKey,
    orientation,
    windowBp,
    binBp,
    activeCaller,
    egcBinned.bins,
    chexBinned.bins,
    rasterRows,
  ]);

  const cliCommand = useMemo(() => {
    const orientExpr =
      orientation === 'oriented'
        ? 'rel = ($6 == "-") ? (anchor - peak) : (peak - anchor)'
        : 'rel = peak - anchor';
    const peakBed = isCustomActive
      ? customPeaks.fileName
      : activeCaller === 'chex'
      ? '12141_chexmix_peaks.bed'
      : '12141_egc_cwpair_peaks.bed';
    const featBed = customFeatures ? customFeatures.fileName : featureMeta.bedFile;
    const expandWidth = windowBp * 2;
    return [
      '# Prerequisite: Call EGC-genetrack or ChExMix peaks with oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0',
      `# 1. Measure peak offsets within +/-${windowBp} bp of ${featBed} (bedtools:2.31.1)`,
      'apptainer exec oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1 \\',
      `  bedtools window -w ${windowBp} -a ${featBed} -b ${peakBed} \\`,
      `  | awk 'BEGIN{OFS="\\t"} {anchor=($6=="-")?$3:$2; peak=$8; ${orientExpr}; print $4,$6,anchor,peak,rel}' \\`,
      `  > 12141_${featureKey}_peak_distances.tsv`,
      '',
      `# 2. Build GenoPlotter-ready composite (.out) via ScriptManager (scriptmanager_samtools:1.3)`,
      'apptainer exec oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1 \\',
      `  bedtools bedtobam -i ${peakBed} -g sacCer3.chrom.sizes > 12141_peaks.unsorted.bam`,
      'apptainer exec oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3 \\',
      `  scriptmanager coordinate-manipulation expand-bed -c ${expandWidth} ${featBed} -o ${featureKey}_${expandWidth}bp.bed`,
      'apptainer exec oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3 \\',
      `  scriptmanager read-analysis tag-pileup --read1 -b ${binBp} -o 12141_${featureKey}_composite.out ${featureKey}_${expandWidth}bp.bed 12141_peaks.bam`,
    ].join('\n');
  }, [isCustomActive, customPeaks, customFeatures, featureKey, featureMeta.bedFile, activeCaller, orientation, windowBp, binBp]);

  const uploadConfig = useMemo(
    () => ({
      hint: 'Upload Peaks (.bed or .gff) + optional 6-col Features (.bed with strand). Computes signed relative offsets in-browser.',
      error: uploadError,
      onClear: handleClearUpload,
      slots: [
        {
          id: 'peaks',
          label: 'Peaks (.bed / .gff)',
          accept: '.bed,.gff,.gff3,.txt,.tsv',
          activeFileName: customPeaks ? customPeaks.fileName : '',
          onFileSelect: handlePeaksUpload,
        },
        {
          id: 'features',
          label: 'Features (.bed, optional)',
          accept: '.bed,.txt,.tsv',
          activeFileName: customFeatures ? customFeatures.fileName : '',
          onFileSelect: handleFeaturesUpload,
        },
      ],
    }),
    [customPeaks, customFeatures, uploadError]
  );

  const handleDensityMove = (e) => {
    const rect = e.currentTarget.getBoundingClientRect();
    if (!rect.width) return;
    const svgX = ((e.clientX - rect.left) / rect.width) * DENS_W;
    const frac = (svgX - D_PAD_L) / dPlotW;
    if (frac < 0 || frac > 1) {
      setHoverBinIdx(null);
      return;
    }
    const idx = Math.max(
      0,
      Math.min(egcBinned.bins.length - 1, Math.floor(frac * egcBinned.bins.length))
    );
    setHoverBinIdx(idx);
  };

  const handleRasterMove = (e) => {
    const rect = e.currentTarget.getBoundingClientRect();
    if (!rect.height || rasterRows.length === 0) return;
    const svgY = ((e.clientY - rect.top) / rect.height) * RAST_H;
    const idx = Math.floor((svgY - R_PAD_T) / rRowH);
    if (idx < 0 || idx >= rasterRows.length) {
      setHoverRowIdx(null);
      return;
    }
    setHoverRowIdx(idx);
  };

  const hoveredEgcBin = hoverBinIdx !== null ? egcBinned.bins[hoverBinIdx] : null;
  const hoveredChexBin = hoverBinIdx !== null ? chexBinned.bins[hoverBinIdx] : null;
  const hoveredRow = hoverRowIdx !== null ? rasterRows[hoverRowIdx] : null;

  return (
    <LabShell
      title="Feature-Relative Peak Pileups (TSS, Promoter, TES & Gene Body)"
      subtitle={
        isCustomActive
          ? `${featureData.label} (${customPeaks.peaks.length.toLocaleString('en-US')} peaks vs ${featureData.totalFeatures.toLocaleString('en-US')} features)`
          : `Real YEP Reb1 (12141) called peaks aligned to ${featureData.label} (${featureData.totalFeatures.toLocaleString('en-US')} sacCer3 loci)`
      }
      datasetLabel={
        isCustomActive ? customPeaks.fileName : `YEP 12141 · ${featureMeta.short}`
      }
      hypothesisPrompt="Switch Feature Anchor between Yeast TSS, Promoters, TES, and Gene Midpoints, then toggle Strand-Oriented 5'→3' vs Unoriented Genomic + to see why gene-strand flipping is essential to resolve Reb1's -122 bp upstream NFR barrier."
      downloads={downloads}
      cliCommand={cliCommand}
      cliLabel="Reproducibility CLI (bedtools + ScriptManager)"
      uploadConfig={uploadConfig}
    >
      <div className={styles.nlRoot}>
        {/* Calm Compact Controls */}
        <div className={styles.toolbar}>
          <div className={styles.controlField}>
            <label htmlFor="fpp-feature" className={styles.controlLabel}>
              Feature Anchor
            </label>
            <select
              id="fpp-feature"
              className={styles.select}
              value={customFeatures ? 'custom' : featureKey}
              onChange={(e) => {
                if (e.target.value !== 'custom') {
                  setCustomFeatures(null);
                  setFeatureKey(e.target.value);
                  setHoverBinIdx(null);
                  setHoverRowIdx(null);
                }
              }}
            >
              {FEATURE_OPTIONS.map((opt) => (
                <option key={opt.key} value={opt.key}>
                  {opt.label}
                </option>
              ))}
              {customFeatures ? (
                <option value="custom">Uploaded: {customFeatures.fileName}</option>
              ) : null}
            </select>
          </div>

          {!isCustomActive ? (
            <div className={styles.controlField}>
              <span className={styles.controlLabel}>Peak Caller</span>
              <div className={styles.segmented} role="group" aria-label="Peak caller selection">
                {[
                  { id: 'egc', label: 'EGC-genetrack + CWPair' },
                  { id: 'chex', label: 'ChExMix' },
                  { id: 'both', label: 'Overlay Both' },
                ].map((opt) => (
                  <button
                    key={opt.id}
                    type="button"
                    className={`${styles.segBtn} ${caller === opt.id ? styles.segBtnActive : ''}`}
                    onClick={() => setCaller(opt.id)}
                  >
                    {opt.label}
                  </button>
                ))}
              </div>
            </div>
          ) : null}

          <div className={styles.controlField}>
            <span className={styles.controlLabel}>Orientation</span>
            <div className={styles.segmented} role="group" aria-label="Strand orientation">
              <button
                type="button"
                className={`${styles.segBtn} ${
                  orientation === 'oriented' ? styles.segBtnActive : ''
                }`}
                onClick={() => setOrientation('oriented')}
              >
                Strand-Oriented 5&apos;&rarr;3&apos;
              </button>
              <button
                type="button"
                className={`${styles.segBtn} ${
                  orientation === 'unoriented' ? styles.segBtnActive : ''
                }`}
                onClick={() => setOrientation('unoriented')}
              >
                Unoriented Genomic +
              </button>
            </div>
          </div>

          <div className={styles.controlField}>
            <label htmlFor="fpp-window" className={styles.controlLabel}>
              Window
            </label>
            <select
              id="fpp-window"
              className={styles.select}
              value={windowBp}
              onChange={(e) => {
                setWindowBp(Number(e.target.value));
                setHoverBinIdx(null);
              }}
            >
              <option value={200}>&plusmn;200 bp</option>
              <option value={350}>&plusmn;350 bp</option>
              <option value={500}>&plusmn;500 bp</option>
            </select>
          </div>

          <div className={styles.controlField}>
            <label htmlFor="fpp-bin" className={styles.controlLabel}>
              Bin Size
            </label>
            <select
              id="fpp-bin"
              className={styles.select}
              value={binBp}
              onChange={(e) => {
                setBinBp(Number(e.target.value));
                setHoverBinIdx(null);
              }}
            >
              <option value={10}>10 bp</option>
              <option value={20}>20 bp</option>
              <option value={25}>25 bp</option>
            </select>
          </div>
        </div>

        {/* Upload guidance if user uploaded only Features or zero peaks overlapped */}
        {!customPeaks && customFeatures ? (
          <div className={styles.callout}>
            <strong>Features BED loaded ({customFeatures.features.length.toLocaleString('en-US')} loci):</strong>{' '}
            Upload a matching <code>Peaks (.bed / .gff)</code> file via <code>&uarr; Upload Data</code> to compute
            relative peak offsets against <code>{customFeatures.fileName}</code>.
          </div>
        ) : null}

        {isCustomActive && egcRaw.length === 0 ? (
          <div className={styles.warnCallout}>
            <strong>No overlapping peaks within &plusmn;500 bp:</strong>{' '}
            {customComputed.sharedChroms === 0
              ? 'Uploaded peak chromosome names did not match the active anchor chromosomes. Upload a matching Features (.bed) file from the same genome build in the second upload slot.'
              : 'Chromosomes matched, but no uploaded peak midpoints fell within ±500 bp of the active feature anchors.'}
          </div>
        ) : null}

        {/* Live KPI Strip */}
        <div className={styles.kpiGrid}>
          <div className={styles.kpiCard}>
            <div className={styles.kpiLabel}>Median Peak Offset</div>
            <div className={styles.kpiValue}>{formatSignedBp(activeMedian)}</div>
            <div className={styles.kpiSub}>
              {activeCaller === 'both'
                ? `EGC ${formatSignedBp(egcMedian)} · ChExMix ${formatSignedBp(chexMedian)}`
                : `Relative to ${activeAnchorShort} (0 bp)`}
            </div>
          </div>

          <div className={styles.kpiCard}>
            <div className={styles.kpiLabel}>Peaks in &plusmn;{windowBp} bp</div>
            <div className={styles.kpiValue}>
              {activeCaller === 'both'
                ? `${egcBinned.inWindow.length.toLocaleString('en-US')} / ${chexBinned.inWindow.length.toLocaleString('en-US')}`
                : (activeCaller === 'chex'
                    ? chexBinned.inWindow.length
                    : egcBinned.inWindow.length
                  ).toLocaleString('en-US')}
            </div>
            <div className={styles.kpiSub}>
              {activeCaller === 'both' ? 'EGC-genetrack / ChExMix' : `${binBp}-bp histogram bins`}
            </div>
          </div>

          <div className={styles.kpiCard}>
            <div className={styles.kpiLabel}>Features Bound (&plusmn;500 bp)</div>
            <div className={styles.kpiValue}>{pctWithPeak}%</div>
            <div className={styles.kpiSub}>
              {featuresWithActivePeak.toLocaleString('en-US')} /{' '}
              {featureData.totalFeatures.toLocaleString('en-US')} {activeAnchorShort} loci
            </div>
          </div>

          <div className={styles.kpiCard}>
            <div className={styles.kpiLabel}>Peak Density Mode</div>
            <div className={styles.kpiValue}>{formatSignedBp(modeBin.center)}</div>
            <div className={styles.kpiSub}>
              {modeBin.count.toLocaleString('en-US')} peaks in [{modeBin.start}, {modeBin.end}] bp
            </div>
          </div>
        </div>

        {orientation === 'unoriented' ? (
          <div className={styles.warnCallout}>
            <strong>Unoriented Genomic + Coordinate Trap:</strong> Without flipping minus-strand
            features to <code>5&apos;&rarr;3&apos;</code> orientation, directional upstream promoter
            binding splits into mirrored positive and negative peaks around <code>0 bp</code>,
            artificially flattening directional asymmetry.
          </div>
        ) : null}

        {/* (a) Feature-Relative Peak Density Plot */}
        <div className={styles.plotCard}>
          <div className={styles.plotHeader}>
            <span className={styles.plotTitle}>
              (a) Feature-Relative Peak Density (
              {customFeatures ? customFeatures.fileName : featureMeta.label})
            </span>
            <div className={styles.legendRow}>
              {(activeCaller === 'egc' || activeCaller === 'both') ? (
                <span className={styles.legendItem}>
                  <span className={styles.swatch} style={{ background: '#0e7490' }} />
                  {isCustomActive ? customPeaks.fileName : 'EGC-genetrack + CWPair'}
                </span>
              ) : null}
              {!isCustomActive && (activeCaller === 'chex' || activeCaller === 'both') ? (
                <span className={styles.legendItem}>
                  <span className={styles.swatch} style={{ background: '#d97706' }} />
                  ChExMix Events
                </span>
              ) : null}
              <span className={styles.legendItem}>
                <span
                  className={styles.swatch}
                  style={{ background: 'transparent', borderLeft: '2px dashed #dc2626', width: 4 }}
                />
                0 bp ({activeAnchorShort})
              </span>
            </div>
          </div>

          <svg
            viewBox={`0 0 ${DENS_W} ${DENS_H}`}
            className={styles.svgChart}
            role="img"
            aria-label={`Feature-relative peak density around ${activeAnchorShort}`}
            onMouseMove={handleDensityMove}
            onMouseLeave={() => setHoverBinIdx(null)}
          >
            {/* Horizontal grid lines */}
            {yTicks.map((yt) => {
              const y = dY(yt);
              return (
                <g key={yt}>
                  <line
                    x1={D_PAD_L}
                    x2={DENS_W - D_PAD_R}
                    y1={y}
                    y2={y}
                    stroke="var(--nl-grid)"
                    strokeWidth="1"
                  />
                  <text
                    x={D_PAD_L - 8}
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

            {/* EGC / Uploaded density area & curve */}
            {(activeCaller === 'egc' || activeCaller === 'both') ? (
              <g>
                <path d={buildAreaPath(egcBinned.bins)} fill="rgba(14, 116, 144, 0.2)" />
                <path
                  d={buildLinePath(egcBinned.bins)}
                  fill="none"
                  stroke="#0e7490"
                  strokeWidth="2.4"
                  strokeLinejoin="round"
                />
              </g>
            ) : null}

            {/* ChExMix density area & curve */}
            {!isCustomActive && (activeCaller === 'chex' || activeCaller === 'both') ? (
              <g>
                <path d={buildAreaPath(chexBinned.bins)} fill="rgba(217, 119, 6, 0.2)" />
                <path
                  d={buildLinePath(chexBinned.bins)}
                  fill="none"
                  stroke="#d97706"
                  strokeWidth="2.2"
                  strokeLinejoin="round"
                />
              </g>
            ) : null}

            {/* Live median offset vertical marker */}
            {activeMedian !== null && activeMedian >= -windowBp && activeMedian <= windowBp ? (
              <g>
                <line
                  x1={dX(activeMedian)}
                  x2={dX(activeMedian)}
                  y1={D_PAD_T}
                  y2={D_PAD_T + dPlotH}
                  stroke={activeCaller === 'chex' ? '#d97706' : '#0f766e'}
                  strokeWidth="1.5"
                  strokeDasharray="3,3"
                />
                <rect
                  x={Math.min(
                    DENS_W - D_PAD_R - 108,
                    Math.max(D_PAD_L + 4, dX(activeMedian) - 52)
                  )}
                  y={4}
                  width="104"
                  height="17"
                  rx="4"
                  fill={activeCaller === 'chex' ? '#d97706' : '#0f766e'}
                />
                <text
                  x={
                    Math.min(
                      DENS_W - D_PAD_R - 108,
                      Math.max(D_PAD_L + 4, dX(activeMedian) - 52)
                    ) + 52
                  }
                  y={15.5}
                  textAnchor="middle"
                  fontSize="10"
                  fontWeight="700"
                  fill="#ffffff"
                >
                  Median: {formatSignedBp(activeMedian)}
                </text>
              </g>
            ) : null}

            {/* 0 bp feature anchor line */}
            <line
              x1={dX(0)}
              x2={dX(0)}
              y1={D_PAD_T}
              y2={D_PAD_T + dPlotH}
              stroke="#dc2626"
              strokeWidth="1.6"
              strokeDasharray="5,4"
            />
            <text
              x={dX(0) + 5}
              y={D_PAD_T + 13}
              fontSize="10.5"
              fontWeight="700"
              fill="#dc2626"
            >
              0 bp ({activeAnchorShort})
            </text>

            {/* Hover crosshair */}
            {hoveredEgcBin ? (
              <rect
                x={dX(hoveredEgcBin.start)}
                y={D_PAD_T}
                width={Math.max(2, dX(hoveredEgcBin.end) - dX(hoveredEgcBin.start))}
                height={dPlotH}
                fill="rgba(56, 189, 248, 0.18)"
              />
            ) : null}

            {/* X-axis ticks */}
            {xTicks.map((xt) => {
              const x = dX(xt);
              return (
                <g key={xt}>
                  <line
                    x1={x}
                    x2={x}
                    y1={D_PAD_T + dPlotH}
                    y2={D_PAD_T + dPlotH + 5}
                    stroke="var(--nl-text-muted)"
                    strokeWidth="1"
                  />
                  <text
                    x={x}
                    y={D_PAD_T + dPlotH + 18}
                    textAnchor="middle"
                    fontSize="10.5"
                    fill="var(--nl-text-muted)"
                  >
                    {xt > 0 ? `+${xt}` : `${xt}`}
                  </text>
                </g>
              );
            })}

            <text
              x={D_PAD_L + dPlotW / 2}
              y={DENS_H - 4}
              textAnchor="middle"
              fontSize="11"
              fontWeight="600"
              fill="var(--nl-text-muted)"
            >
              Distance Relative to {activeAnchorShort} (bp ·{' '}
              {orientation === 'oriented' ? "5'→3' Oriented" : 'Unoriented Genomic +'})
            </text>
            <text
              x={14}
              y={D_PAD_T + dPlotH / 2}
              textAnchor="middle"
              fontSize="10.5"
              fontWeight="600"
              fill="var(--nl-text-muted)"
              transform={`rotate(-90 14 ${D_PAD_T + dPlotH / 2})`}
            >
              Peaks / {binBp}-bp Bin
            </text>
          </svg>

          <div className={styles.hoverBar}>
            {hoveredEgcBin ? (
              <>
                <span>
                  Bin:{' '}
                  <strong>
                    [{hoveredEgcBin.start > 0 ? `+${hoveredEgcBin.start}` : hoveredEgcBin.start},{' '}
                    {hoveredEgcBin.end > 0 ? `+${hoveredEgcBin.end}` : hoveredEgcBin.end}] bp
                  </strong>
                </span>
                <span>
                  {isCustomActive ? 'Uploaded Peaks' : 'EGC-genetrack'}:{' '}
                  <strong>{hoveredEgcBin.count.toLocaleString('en-US')}</strong> peaks
                </span>
                {!isCustomActive ? (
                  <span>
                    ChExMix: <strong>{hoveredChexBin.count.toLocaleString('en-US')}</strong> events
                  </span>
                ) : null}
              </>
            ) : (
              <span>
                Hover the density curve to inspect exact bin counts across{' '}
                {featureData.totalFeatures.toLocaleString('en-US')} loci.
              </span>
            )}
          </div>
        </div>

        {/* Bottom 2-Column Row: (b) Peak-Position Raster + (c) Genome-Wide Enrichment Bar Chart */}
        <div className={styles.twoColWide}>
          {/* (b) Peak-Position Raster */}
          <div className={styles.plotCard} style={{ marginBottom: 0 }}>
            <div className={styles.plotHeader}>
              <span className={styles.plotTitle}>
                (b) {rasterRows.length}-Feature Peak-Position Raster (Sorted by Nearest Peak)
              </span>
              <span className={styles.plotMeta}>1 row = 1 genomic locus</span>
            </div>

            <svg
              viewBox={`0 0 ${RAST_W} ${RAST_H}`}
              className={styles.svgChart}
              role="img"
              aria-label={`Feature peak position raster relative to ${activeAnchorShort}`}
              onMouseMove={handleRasterMove}
              onMouseLeave={() => setHoverRowIdx(null)}
            >
              <rect
                x={R_PAD_L}
                y={R_PAD_T}
                width={rPlotW}
                height={rPlotH}
                fill="var(--nl-surface)"
                stroke="var(--nl-border-subtle)"
              />

              {/* Hover row highlight */}
              {hoverRowIdx !== null && rasterRows.length > 0 ? (
                <rect
                  x={R_PAD_L}
                  y={R_PAD_T + hoverRowIdx * rRowH}
                  width={rPlotW}
                  height={rRowH}
                  fill="rgba(56, 189, 248, 0.24)"
                />
              ) : null}

              {/* 0 bp line */}
              <line
                x1={rX(0)}
                x2={rX(0)}
                y1={R_PAD_T}
                y2={R_PAD_T + rPlotH}
                stroke="#dc2626"
                strokeWidth="1.25"
                strokeDasharray="4,3"
              />

              {/* Feature dots */}
              {rasterRows.map((row, idx) => {
                const cy = R_PAD_T + (idx + 0.5) * rRowH;
                return (
                  <g key={`${row.id}-${row.pos}-${idx}`}>
                    {(activeCaller === 'egc' || activeCaller === 'both') &&
                      row.egcPts.map((d, j) => {
                        if (d < -windowBp || d > windowBp) return null;
                        return (
                          <circle
                            key={`e-${j}`}
                            cx={rX(d)}
                            cy={cy}
                            r="2.2"
                            fill="#0e7490"
                            fillOpacity="0.88"
                          />
                        );
                      })}
                    {!isCustomActive &&
                      (activeCaller === 'chex' || activeCaller === 'both') &&
                      row.chexPts.map((d, j) => {
                        if (d < -windowBp || d > windowBp) return null;
                        return (
                          <rect
                            key={`c-${j}`}
                            x={rX(d) - 2}
                            y={cy - 2}
                            width="4"
                            height="4"
                            fill="#d97706"
                            fillOpacity="0.9"
                          />
                        );
                      })}
                  </g>
                );
              })}

              {/* Y-axis row ticks */}
              {rasterRows.length > 0
                ? [1, Math.ceil(rasterRows.length / 3), Math.ceil((2 * rasterRows.length) / 3), rasterRows.length]
                    .filter((v, i, arr) => arr.indexOf(v) === i)
                    .map((rank) => {
                      const y = R_PAD_T + ((rank - 0.5) / Math.max(1, rasterRows.length)) * rPlotH;
                      return (
                        <text
                          key={rank}
                          x={R_PAD_L - 6}
                          y={y + 3.5}
                          textAnchor="end"
                          fontSize="9.5"
                          fill="var(--nl-text-muted)"
                        >
                          #{rank}
                        </text>
                      );
                    })
                : null}

              {/* X-axis ticks */}
              {xTicks.map((xt) => (
                <text
                  key={xt}
                  x={rX(xt)}
                  y={R_PAD_T + rPlotH + 15}
                  textAnchor="middle"
                  fontSize="10"
                  fill="var(--nl-text-muted)"
                >
                  {xt > 0 ? `+${xt}` : `${xt}`}
                </text>
              ))}
              <text
                x={R_PAD_L + rPlotW / 2}
                y={RAST_H - 4}
                textAnchor="middle"
                fontSize="10.5"
                fontWeight="600"
                fill="var(--nl-text-muted)"
              >
                Peak Position Relative to {activeAnchorShort} (bp)
              </text>
            </svg>

            <div className={styles.hoverBar}>
              {hoveredRow ? (
                <>
                  <span>
                    Locus <strong>{hoveredRow.id}</strong> ({hoveredRow.chrom}:
                    {hoveredRow.pos.toLocaleString('en-US')}, {hoveredRow.strand})
                  </span>
                  <span>
                    Nearest: <strong>{formatSignedBp(hoveredRow.sortKey)}</strong>
                  </span>
                </>
              ) : (
                <span>Hover any raster row to inspect that locus&apos;s exact peak offsets.</span>
              )}
            </div>
          </div>

          {/* (c) Compact Genome-Wide Feature Enrichment Bar Chart */}
          <div className={styles.plotCard} style={{ marginBottom: 0 }}>
            <div className={styles.plotHeader}>
              <span className={styles.plotTitle}>(c) YEP 12141 Feature Enrichment Reference</span>
              <span className={styles.plotMeta}>&plusmn;500 bp · click bar</span>
            </div>

            <svg
              viewBox={`0 0 ${BAR_W} ${BAR_H}`}
              className={styles.svgChart}
              role="img"
              aria-label="Genome-wide Reb1 peak enrichment across TSS, Promoter, TES, and Gene Body"
            >
              {summaryBars.items.map((item, idx) => {
                const bandH = (BAR_H - B_PAD_T - B_PAD_B) / summaryBars.items.length;
                const yTop = B_PAD_T + idx * bandH + 6;
                const barWMax = BAR_W - B_PAD_L - B_PAD_R;
                const egcW = (item.egcCount / summaryBars.maxVal) * barWMax;
                const chexW = (item.chexCount / summaryBars.maxVal) * barWMax;
                const isSelected = !customFeatures && item.key === featureKey;

                return (
                  <g
                    key={item.key}
                    style={{ cursor: 'pointer' }}
                    onClick={() => {
                      setCustomFeatures(null);
                      setFeatureKey(item.key);
                    }}
                  >
                    {isSelected ? (
                      <rect
                        x={4}
                        y={yTop - 5}
                        width={BAR_W - 8}
                        height={bandH - 4}
                        rx="6"
                        fill="var(--nl-primary-soft)"
                      />
                    ) : null}

                    <text
                      x={B_PAD_L - 8}
                      y={yTop + 14}
                      textAnchor="end"
                      fontSize="11"
                      fontWeight={isSelected ? '800' : '600'}
                      fill={isSelected ? 'var(--nl-primary)' : 'var(--nl-text)'}
                    >
                      {item.short}
                    </text>
                    <text
                      x={B_PAD_L - 8}
                      y={yTop + 27}
                      textAnchor="end"
                      fontSize="9.5"
                      fill="var(--nl-text-muted)"
                    >
                      {item.egcPct.toFixed(0)}% bound
                    </text>

                    {/* EGC bar */}
                    <rect
                      x={B_PAD_L}
                      y={yTop + 2}
                      width={Math.max(2, egcW)}
                      height="13"
                      rx="3"
                      fill="#0e7490"
                      fillOpacity={isSelected ? 1 : 0.72}
                    />
                    <text
                      x={B_PAD_L + egcW + 5}
                      y={yTop + 12}
                      fontSize="9.5"
                      fontWeight="700"
                      fill="var(--nl-text)"
                    >
                      {item.egcCount.toLocaleString('en-US')}
                    </text>

                    {/* ChExMix bar */}
                    <rect
                      x={B_PAD_L}
                      y={yTop + 18}
                      width={Math.max(2, chexW)}
                      height="11"
                      rx="3"
                      fill="#d97706"
                      fillOpacity={isSelected ? 0.95 : 0.68}
                    />
                    <text
                      x={B_PAD_L + chexW + 5}
                      y={yTop + 27}
                      fontSize="9"
                      fill="var(--nl-text-muted)"
                    >
                      {item.chexCount.toLocaleString('en-US')}
                    </text>
                  </g>
                );
              })}

              <text
                x={B_PAD_L + (BAR_W - B_PAD_L - B_PAD_R) / 2}
                y={BAR_H - 10}
                textAnchor="middle"
                fontSize="10"
                fontWeight="600"
                fill="var(--nl-text-muted)"
              >
                Called Peaks Within &plusmn;500 bp (860 Features)
              </text>
            </svg>

            <div className={styles.hoverBar}>
              <span>
                <strong>Promoter / TSS</strong> capture &gt;81% of bound loci;{' '}
                <strong>Gene Body</strong> is depleted (21%).
              </span>
            </div>
          </div>
        </div>
      </div>
    </LabShell>
  );
}

export default FeaturePeakPileupLab;

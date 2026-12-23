import React, { useState, useMemo, useRef, useEffect } from 'react';
import { REB1_MOTIF_COHORT, REAL_YEP_META } from '../../data/toyDatasets/realYepReb1';
import {
  binSignalSeries,
  computeContrastCap,
  sortPileupRows,
  computeBaseFrequencies,
  smoothMovingAverage,
  mixRedBlueHeatmapColor,
  toCdtMatrix,
  toScriptManagerCompositeOut,
  toFasta,
} from '../../lib/bioformats';
import { parseCdtMatrix, parseCompositeOut, parseFasta } from '../../lib/localUploadParsers';
import { LabShell } from './LabShell';
import styles from './workbench.module.css';

const COMP_W = 540;
const COMP_H = 180;
const C_PAD_L = 44;
const C_PAD_R = 14;
const C_PAD_T = 16;
const C_PAD_B = 26;
const HEATMAP_H = 300;

const SENSE_BLUE = '#0000ff';
const ANTI_RED = '#ff0000';
const OVERLAP_PURPLE = '#800080';

const BASE_COLORS = {
  A: '#dc2626',
  C: '#2563eb',
  G: '#d97706',
  T: '#16a34a',
};

function interpolateColor(rgbLight, rgbHeavy, frac) {
  const f = Math.max(0, Math.min(1, frac));
  const r = Math.round(rgbLight[0] + (rgbHeavy[0] - rgbLight[0]) * f);
  const g = Math.round(rgbLight[1] + (rgbHeavy[1] - rgbLight[1]) * f);
  const b = Math.round(rgbLight[2] + (rgbHeavy[2] - rgbLight[2]) * f);
  return `rgb(${r},${g},${b})`;
}

/**
 * Purpose-built Reb1 ChIP-exo motif pileup studio combining composite profile,
 * exact Red (255,0,0) / Blue (0,0,255) -> Purple (128,0,128) heatmap,
 * y-locked 31-bp MEME Four-Color DNA plot, GenoPlotter exports, and local CDT/OUT/FASTA uploads.
 */
export function PileupHeatmapStudio() {
  const [signalMode, setSignalMode] = useState('rep1_fr'); // 'rep1_fr' | 'rep2_fr' | 'midpoint'
  const [normMode, setNormMode] = useState('rpm'); // 'rpm' | 'raw'
  const [subsetMode, setSubsetMode] = useState('all'); // 'all' | 'top25' | 'strong_motif' | 'plus' | 'minus'
  const [sortBy, setSortBy] = useState('total'); // 'total' | 'motifScore' | 'asymmetry'
  const [binSize, setBinSize] = useState(1);
  const [smoothBins, setSmoothBins] = useState(1);
  const [contrastPct, setContrastPct] = useState(95);
  const [showFourColor, setShowFourColor] = useState(true);

  const [customMatrix, setCustomMatrix] = useState(null); // { fileName, kind: 'cdt' | 'out', ... }
  const [customFasta, setCustomFasta] = useState(null); // { fileName, entries, seqLength }
  const [uploadError, setUploadError] = useState('');

  const [hoverInfo, setHoverInfo] = useState(null);
  const [hoverRowIdx, setHoverRowIdx] = useState(null);
  const [svgSavedMsg, setSvgSavedMsg] = useState(false);

  const heatmapCanvasRef = useRef(null);
  const seqCanvasRef = useRef(null);
  const compositeSvgRef = useRef(null);

  const isCustomOut = customMatrix?.kind === 'out';
  const isCustomCdt = customMatrix?.kind === 'cdt';
  const halfWindow = customMatrix ? customMatrix.halfWindow : REB1_MOTIF_COHORT.halfWindow;
  const totalColsBp = halfWindow * 2 + 1;
  const isTwoColor = !customMatrix && signalMode !== 'midpoint';

  // Authentic sequencing-depth scaling (Total-Tag RPM vs Raw Tags)
  const scaleFactor = useMemo(() => {
    if (normMode === 'raw' || customMatrix) return 1;
    if (signalMode === 'rep2_fr') return 1e6 / REAL_YEP_META.rep2TotalTags;
    return 1e6 / REAL_YEP_META.rep1TotalTags;
  }, [normMode, signalMode, customMatrix]);

  const filteredRawRows = useMemo(() => {
    if (isCustomCdt) return customMatrix.rows;
    const all = REB1_MOTIF_COHORT.rows;
    if (subsetMode === 'top25') {
      return [...all].sort((a, b) => b.totalRep1 - a.totalRep1).slice(0, 25);
    }
    if (subsetMode === 'strong_motif') {
      return all.filter((r) => r.pval <= 1e-5);
    }
    if (subsetMode === 'plus') {
      return all.filter((r) => r.strand === '+');
    }
    if (subsetMode === 'minus') {
      return all.filter((r) => r.strand === '-');
    }
    return all;
  }, [isCustomCdt, customMatrix, subsetMode]);

  const processedRows = useMemo(() => {
    if (isCustomOut) return [];
    const mapped = filteredRawRows.map((row, idx) => {
      const seqOverride = customFasta && customFasta.entries[idx] ? customFasta.entries[idx].seq : row.seq;
      if (isCustomCdt) {
        return {
          ...row,
          seq: seqOverride || '',
          midBinned: row.values,
          asymmetry: 0,
        };
      }

      if (isTwoColor) {
        const fwdArr = signalMode === 'rep2_fr' ? row.rep2F : row.rep1F;
        const revArr = signalMode === 'rep2_fr' ? row.rep2R : row.rep1R;
        const fwdBinned = binSignalSeries(fwdArr, binSize, 'sum').map((v) => v * scaleFactor);
        const revBinned = binSignalSeries(revArr, binSize, 'sum').map((v) => v * scaleFactor);
        let sumF = 0;
        let sumR = 0;
        for (let i = 0; i < fwdBinned.length; i += 1) {
          sumF += fwdBinned[i];
          sumR += revBinned[i];
        }
        return {
          ...row,
          seq: seqOverride || row.seq,
          fwdBinned,
          revBinned,
          totalSignal: sumF + sumR,
          asymmetry: (sumF + sumR) > 0 ? Math.abs(sumF - sumR) / (sumF + sumR) : 0,
        };
      }

      const midBinned = binSignalSeries(row.midpoint, binSize, 'sum').map((v) => v * scaleFactor);
      let sumM = 0;
      for (let i = 0; i < midBinned.length; i += 1) sumM += midBinned[i];
      return {
        ...row,
        seq: seqOverride || row.seq,
        midBinned,
        totalSignal: sumM,
        asymmetry: 0,
      };
    });

    if (isCustomCdt && sortBy === 'total') {
      return [...mapped].sort((a, b) => b.totalSignal - a.totalSignal);
    }
    return isCustomCdt ? mapped : sortPileupRows(mapped, sortBy);
  }, [isCustomOut, isCustomCdt, filteredRawRows, customFasta, signalMode, isTwoColor, binSize, scaleFactor, sortBy]);

  const nCols = useMemo(() => {
    if (isCustomOut) return customMatrix.xOffsets.length;
    if (processedRows.length === 0) return totalColsBp;
    return isTwoColor ? processedRows[0].fwdBinned.length : processedRows[0].midBinned.length;
  }, [isCustomOut, customMatrix, processedRows, isTwoColor, totalColsBp]);

  const binOffsets = useMemo(() => {
    if (isCustomOut) return customMatrix.xOffsets;
    if (isCustomCdt) return customMatrix.offsets;
    const out = new Array(nCols);
    for (let c = 0; c < nCols; c += 1) {
      const start = -halfWindow + c * binSize;
      out[c] = start + (binSize - 1) / 2;
    }
    return out;
  }, [isCustomOut, isCustomCdt, customMatrix, nCols, halfWindow, binSize]);

  const contrastCap = useMemo(() => {
    if (isCustomOut) return 1;
    const vals = [];
    for (let r = 0; r < processedRows.length; r += 1) {
      const row = processedRows[r];
      if (isTwoColor) {
        for (let c = 0; c < row.fwdBinned.length; c += 1) {
          if (row.fwdBinned[c] > 0) vals.push(row.fwdBinned[c]);
          if (row.revBinned[c] > 0) vals.push(row.revBinned[c]);
        }
      } else {
        for (let c = 0; c < row.midBinned.length; c += 1) {
          if (row.midBinned[c] > 0) vals.push(row.midBinned[c]);
        }
      }
    }
    return computeContrastCap(vals, contrastPct);
  }, [isCustomOut, processedRows, isTwoColor, contrastPct]);

  const composite = useMemo(() => {
    if (isCustomOut) {
      const smoothedSeries = customMatrix.series.map((s) => ({
        label: s.label,
        values: smoothMovingAverage(s.values, smoothBins),
      }));
      let maxY = 0.01;
      smoothedSeries.forEach((s) => s.values.forEach((v) => { if (v > maxY) maxY = v; }));
      return { customSeries: smoothedSeries, smoothF: [], smoothR: [], smoothM: [], maxY };
    }

    const n = processedRows.length || 1;
    const rawF = new Array(nCols).fill(0);
    const rawR = new Array(nCols).fill(0);
    const rawM = new Array(nCols).fill(0);

    for (let r = 0; r < processedRows.length; r += 1) {
      const row = processedRows[r];
      if (isTwoColor) {
        for (let c = 0; c < nCols; c += 1) {
          rawF[c] += row.fwdBinned[c] || 0;
          rawR[c] += row.revBinned[c] || 0;
        }
      } else {
        for (let c = 0; c < nCols; c += 1) {
          rawM[c] += row.midBinned[c] || 0;
        }
      }
    }
    const smoothF = smoothMovingAverage(rawF.map((v) => v / n), smoothBins);
    const smoothR = smoothMovingAverage(rawR.map((v) => v / n), smoothBins);
    const smoothM = smoothMovingAverage(rawM.map((v) => v / n), smoothBins);

    let maxY = 0.01;
    for (let c = 0; c < nCols; c += 1) {
      if (isTwoColor) {
        if (smoothF[c] > maxY) maxY = smoothF[c];
        if (smoothR[c] > maxY) maxY = smoothR[c];
      } else if (smoothM[c] > maxY) {
        maxY = smoothM[c];
      }
    }
    return { customSeries: null, smoothF, smoothR, smoothM, maxY };
  }, [isCustomOut, customMatrix, processedRows, nCols, isTwoColor, smoothBins]);

  const seqRowsAvailable = useMemo(
    () => !isCustomOut && (!isCustomCdt || Boolean(customFasta)) && processedRows.some((r) => Boolean(r.seq)),
    [isCustomOut, isCustomCdt, customFasta, processedRows]
  );
  const canShowFourColor = showFourColor && seqRowsAvailable;

  // Draw Signal Heatmap Canvas (exact white background, Red 255,0,0 / Blue 0,0,255 -> Purple 128,0,128; fixed HEATMAP_H = 300)
  useEffect(() => {
    const canvas = heatmapCanvasRef.current;
    if (!canvas || isCustomOut || processedRows.length === 0 || typeof window === 'undefined') return;
    const cssW = canvas.clientWidth || 540;
    const cssH = HEATMAP_H;
    const dpr = window.devicePixelRatio || 1;
    canvas.width = Math.round(cssW * dpr);
    canvas.height = Math.round(cssH * dpr);
    canvas.style.height = `${cssH}px`;

    const ctx = canvas.getContext('2d');
    if (!ctx) return;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

    ctx.fillStyle = '#ffffff';
    ctx.fillRect(0, 0, cssW, cssH);

    const cellW = cssW / Math.max(1, nCols);
    const cellH = cssH / Math.max(1, processedRows.length);

    for (let r = 0; r < processedRows.length; r += 1) {
      const row = processedRows[r];
      const y = r * cellH;
      if (isTwoColor) {
        for (let c = 0; c < nCols; c += 1) {
          const vf = row.fwdBinned[c] || 0;
          const vr = row.revBinned[c] || 0;
          if (vf === 0 && vr === 0) continue;
          const bNorm = Math.min(1, vf / contrastCap);
          const rNorm = Math.min(1, vr / contrastCap);
          const [rr, gg, bb] = mixRedBlueHeatmapColor(rNorm, bNorm);
          ctx.fillStyle = `rgb(${rr},${gg},${bb})`;
          ctx.fillRect(c * cellW, y, Math.ceil(cellW), Math.ceil(cellH));
        }
      } else {
        for (let c = 0; c < nCols; c += 1) {
          const vm = row.midBinned[c] || 0;
          if (vm <= 0) continue;
          const fm = Math.min(1, vm / contrastCap);
          ctx.fillStyle = isCustomCdt
            ? `rgb(${mixRedBlueHeatmapColor(0, fm).join(',')})`
            : interpolateColor([255, 255, 255], [15, 118, 110], fm);
          ctx.fillRect(c * cellW, y, Math.max(1.5, Math.ceil(cellW)), Math.ceil(cellH));
        }
      }
    }

    const centerX = 0.5 * cssW;
    ctx.strokeStyle = 'rgba(15, 23, 42, 0.32)';
    ctx.lineWidth = 1;
    ctx.setLineDash([4, 3]);
    ctx.beginPath();
    ctx.moveTo(centerX, 0);
    ctx.lineTo(centerX, cssH);
    ctx.stroke();
    ctx.setLineDash([]);
  }, [isCustomOut, isCustomCdt, processedRows, nCols, isTwoColor, contrastCap, canShowFourColor]);

  // Draw Four-Color DNA Sequence Plot Canvas (exact HEATMAP_H = 300, top=0, bottom=0)
  useEffect(() => {
    const canvas = seqCanvasRef.current;
    if (!canvas || !canShowFourColor || typeof window === 'undefined') return;
    const cssW = canvas.clientWidth || 300;
    const cssH = HEATMAP_H;
    const dpr = window.devicePixelRatio || 1;
    canvas.width = Math.round(cssW * dpr);
    canvas.height = Math.round(cssH * dpr);
    canvas.style.height = `${cssH}px`;

    const ctx = canvas.getContext('2d');
    if (!ctx) return;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = '#ffffff';
    ctx.fillRect(0, 0, cssW, cssH);

    const seqLen = processedRows[0]?.seq?.length || 31;
    const cellW = cssW / seqLen;
    const cellH = cssH / Math.max(1, processedRows.length);

    for (let r = 0; r < processedRows.length; r += 1) {
      const seq = processedRows[r].seq || '';
      const y = r * cellH;
      for (let c = 0; c < seq.length; c += 1) {
        const ch = seq[c];
        ctx.fillStyle = BASE_COLORS[ch] || '#94a3b8';
        ctx.fillRect(c * cellW, y, Math.ceil(cellW), Math.ceil(cellH));
      }
    }
  }, [processedRows, canShowFourColor]);

  const baseFreqs = useMemo(
    () => (seqRowsAvailable ? computeBaseFrequencies(processedRows) : []),
    [seqRowsAvailable, processedRows]
  );

  // Live PWM bars from custom FASTA OR built-in MEME Motif 1
  const pwmDisplay = useMemo(() => {
    if (customFasta) {
      const mid = Math.floor(baseFreqs.length / 2);
      const start = Math.max(0, mid - 6);
      const slice = baseFreqs.slice(start, start + 12);
      const consensus = slice
        .map((f) => ['A', 'C', 'G', 'T'].sort((a, b) => f[b] - f[a])[0] || 'N')
        .join('');
      return {
        title: `${customFasta.fileName} (${customFasta.entries.length} seqs)`,
        consensus,
        pwm: slice.map((f) => [f.A, f.C, f.G, f.T]),
      };
    }
    return {
      title: `MEME Motif 1 (${REB1_MOTIF_COHORT.memeMotif1.nsites} sites · E = ${REB1_MOTIF_COHORT.memeMotif1.eValue})`,
      consensus: REB1_MOTIF_COHORT.memeMotif1.consensus,
      pwm: REB1_MOTIF_COHORT.memeMotif1.pwm,
    };
  }, [customFasta, baseFreqs]);

  const handleHeatmapHover = (e) => {
    const rect = e.currentTarget.getBoundingClientRect();
    if (!rect.width || !rect.height || !processedRows.length) return;
    const c = Math.max(0, Math.min(nCols - 1, Math.floor(((e.clientX - rect.left) / rect.width) * nCols)));
    const r = Math.max(
      0,
      Math.min(processedRows.length - 1, Math.floor(((e.clientY - rect.top) / rect.height) * processedRows.length))
    );
    const row = processedRows[r];
    if (!row) return;
    const val = isTwoColor
      ? `+${(row.fwdBinned[c] || 0).toFixed(2)} / -${(row.revBinned[c] || 0).toFixed(2)}`
      : `${(row.midBinned[c] || 0).toFixed(2)}`;
    setHoverRowIdx(r);
    setHoverInfo({
      rowLabel: row.id,
      offset: Math.round(binOffsets[c]),
      val,
      meta: row.pval ? `MEME p=${row.pval.toExponential(1)} (${row.site12})` : `Total=${row.totalSignal.toFixed(1)}`,
    });
  };

  const handleSeqHover = (e) => {
    const rect = e.currentTarget.getBoundingClientRect();
    if (!rect.width || !rect.height || !processedRows.length) return;
    const seqLen = processedRows[0]?.seq?.length || 31;
    const seqHalf = Math.floor(seqLen / 2);
    const c = Math.max(0, Math.min(seqLen - 1, Math.floor(((e.clientX - rect.left) / rect.width) * seqLen)));
    const r = Math.max(
      0,
      Math.min(processedRows.length - 1, Math.floor(((e.clientY - rect.top) / rect.height) * processedRows.length))
    );
    const row = processedRows[r];
    if (!row) return;
    const baseChar = (row.seq || '')[c] || 'N';
    setHoverRowIdx(r);
    setHoverInfo({
      rowLabel: row.id,
      offset: c - seqHalf,
      val: `Base ${baseChar}`,
      meta: row.pval ? `MEME p=${row.pval.toExponential(1)} (${row.site12})` : row.name || row.id,
    });
  };

  const clearHover = () => {
    setHoverRowIdx(null);
    setHoverInfo(null);
  };

  const uploadConfig = useMemo(
    () => ({
      hint: 'Load a ScriptManager .cdt tag matrix (rows × bp) or GenoPlotter .out composite trace, plus an optional aligned .fa/.fasta sequence file.',
      error: uploadError,
      slots: [
        {
          id: 'matrix',
          label: 'Upload Matrix/Trace (.cdt / .out)',
          accept: '.cdt,.out,.tab,.txt,.tsv',
          activeFileName: customMatrix?.fileName || '',
          onFileSelect: (file, text) => {
            try {
              const lower = file.name.toLowerCase();
              const parsed = lower.endsWith('.out') ? parseCompositeOut(text) : parseCdtMatrix(text);
              setCustomMatrix({ fileName: file.name, kind: parsed.format, ...parsed });
              setUploadError('');
              setHoverInfo(null);
              setHoverRowIdx(null);
            } catch (firstErr) {
              // Fallback auto-detect between CDT and OUT
              try {
                const parsedOut = parseCompositeOut(text);
                setCustomMatrix({ fileName: file.name, kind: 'out', ...parsedOut });
                setUploadError('');
              } catch {
                setUploadError(firstErr.message);
              }
            }
          },
        },
        {
          id: 'fasta',
          label: 'Aligned Sequences (.fa — Optional)',
          accept: '.fa,.fasta,.fna,.txt',
          activeFileName: customFasta?.fileName || '',
          onFileSelect: (file, text) => {
            try {
              const parsed = parseFasta(text);
              setCustomFasta({ fileName: file.name, ...parsed });
              setShowFourColor(true);
              setUploadError('');
            } catch (err) {
              setUploadError(err.message);
            }
          },
        },
      ],
      onClear: () => {
        setCustomMatrix(null);
        setCustomFasta(null);
        setUploadError('');
        setHoverInfo(null);
        setHoverRowIdx(null);
      },
    }),
    [uploadError, customMatrix, customFasta]
  );

  const handleExportSvg = () => {
    if (typeof window === 'undefined' || !compositeSvgRef.current) return;
    const xml = new XMLSerializer().serializeToString(compositeSvgRef.current);
    const blob = new Blob([xml], { type: 'image/svg+xml;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = `reb1_chipexo_${signalMode}_composite.svg`;
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    URL.revokeObjectURL(url);
    setSvgSavedMsg(true);
    setTimeout(() => setSvgSavedMsg(false), 2000);
  };

  const cPlotW = COMP_W - C_PAD_L - C_PAD_R;
  const cPlotH = COMP_H - C_PAD_T - C_PAD_B;
  const cXOf = (colIdx) => C_PAD_L + (colIdx / Math.max(1, nCols - 1)) * cPlotW;
  const cYOf = (val) => C_PAD_T + cPlotH - (val / Math.max(0.01, composite.maxY)) * cPlotH;

  const makePath = (series) =>
    series
      .map((v, idx) => `${idx === 0 ? 'M' : 'L'}${cXOf(idx).toFixed(1)},${cYOf(v).toFixed(1)}`)
      .join(' ');

  const xAxisTicks = useMemo(() => {
    const step = halfWindow >= 200 ? 100 : 50;
    const ticks = [];
    for (let v = -halfWindow; v <= halfWindow; v += step) ticks.push(v);
    return ticks;
  }, [halfWindow]);

  const cliCommand = useMemo(() => {
    const bamFile = signalMode === 'rep2_fr' ? '12467_filtered.bam' : '12141_filtered.bam';
    const total = signalMode === 'rep2_fr' ? REAL_YEP_META.rep2TotalTags : REAL_YEP_META.rep1TotalTags;
    const rpmFactor = (1e6 / total).toFixed(6);
    const readFlag = signalMode === 'midpoint' ? '-m' : '-1';

    return `# ScriptManager v0.15 TagPileup -> Scaling -> TwoColor / FourColor -> GenoPlotter\njava -jar ScriptManager-v0.15.jar read-analysis tag-pileup 12141_MEME_Motif1_windows.bed ${bamFile} ${readFlag} --bin-size ${binSize} -o reb1_pileup.out\n${
      normMode === 'rpm'
        ? `java -jar ScriptManager-v0.15.jar read-analysis scale-matrix --scaling-factor ${rpmFactor} reb1_pileup_sense.cdt -o reb1_rpm.cdt\n`
        : ''
    }java -jar ScriptManager-v0.15.jar sequence-analysis four-color 12141_MEME_Motif1_31bp.fa -o motif1_4color.png\npython genoplotter.py --composite reb1_pileup.out --smooth ${smoothBins} --output reb1_composite.svg`;
  }, [signalMode, binSize, smoothBins, normMode]);

  const downloads = useMemo(() => {
    const outRows = isCustomOut
      ? composite.customSeries
      : isTwoColor
        ? [
            { label: `${signalMode}_Sense`, values: composite.smoothF },
            { label: `${signalMode}_Antisense`, values: composite.smoothR },
          ]
        : [{ label: `${signalMode}_Midpoints`, values: composite.smoothM }];

    const list = [
      {
        label: 'GenoPlotter Composite (.out)',
        filename: `reb1_chipexo_${signalMode}_bin${binSize}.out`,
        getContent: () =>
          toScriptManagerCompositeOut({
            title: customMatrix ? customMatrix.fileName : `reb1_chipexo_${signalMode}`,
            xOffsets: binOffsets.map((v) => Math.round(v)),
            rows: outRows,
          }),
      },
    ];
    if (!isCustomOut) {
      list.push({
        label: 'Heatmap Matrix (.cdt)',
        filename: `reb1_chipexo_${signalMode}_bin${binSize}.cdt`,
        getContent: () =>
          toCdtMatrix(
            processedRows,
            (r) => (isTwoColor ? r.fwdBinned : r.midBinned),
            halfWindow,
            binSize,
            signalMode
          ),
      });
    }
    if (seqRowsAvailable) {
      list.push({
        label: 'Aligned Motif FASTA (.fa)',
        filename: '12141_MEME_Motif1_31bp.fa',
        getContent: () => toFasta(processedRows),
      });
    }
    return list;
  }, [isCustomOut, isTwoColor, signalMode, composite, customMatrix, binSize, binOffsets, processedRows, halfWindow, seqRowsAvailable]);

  const hoverBandStyle =
    hoverRowIdx !== null && processedRows.length > 0
      ? {
          top: `${(hoverRowIdx / processedRows.length) * 100}%`,
          height: `${(1 / processedRows.length) * 100}%`,
        }
      : null;

  const customPalette = [SENSE_BLUE, ANTI_RED, '#0f766e', '#7c3aed', '#d97706'];

  const compositePanel = (
    <div className={`${styles.plotCard} ${canShowFourColor ? styles.alignedTopCard : ''}`}>
      <div className={styles.plotCardHeader}>
        <span className={styles.plotTitle}>
          Composite Average ({isCustomOut ? `${composite.customSeries.length} traces` : `Motif Center = 0 · n=${processedRows.length}`})
        </span>
        <div className={styles.toolGroup}>
          <button type="button" className={styles.toolBtn} onClick={handleExportSvg}>
            Export SVG
          </button>
          {svgSavedMsg ? (
            <span style={{ fontSize: '0.73rem', color: 'var(--wb-pair)', fontWeight: 700 }}>
              Saved
            </span>
          ) : null}
        </div>
      </div>

      <svg
        ref={compositeSvgRef}
        viewBox={`0 0 ${COMP_W} ${COMP_H}`}
        className={styles.svgResponsive}
        role="img"
        aria-label="Composite ChIP-exo signal around motif center"
      >
        {xAxisTicks.map((t) => {
          const colFrac = (t + halfWindow) / Math.max(1, halfWindow * 2);
          const x = C_PAD_L + colFrac * cPlotW;
          return (
            <g key={t}>
              <line
                x1={x}
                y1={C_PAD_T}
                x2={x}
                y2={C_PAD_T + cPlotH}
                stroke={t === 0 ? 'var(--wb-primary)' : 'var(--wb-grid-line)'}
                strokeDasharray={t === 0 ? '4 2' : '2 3'}
              />
              <text
                x={x}
                y={COMP_H - 6}
                textAnchor="middle"
                fontSize="9.5"
                fontWeight={t === 0 ? '700' : '500'}
                fill="var(--wb-text-muted)"
              >
                {t === 0 ? '0 (Center)' : `${t > 0 ? `+${t}` : t}`}
              </text>
            </g>
          );
        })}

        <line x1={C_PAD_L} y1={C_PAD_T + cPlotH} x2={COMP_W - C_PAD_R} y2={C_PAD_T + cPlotH} stroke="var(--wb-border)" />
        <text x={C_PAD_L - 6} y={C_PAD_T + 9} textAnchor="end" fontSize="9.5" fill="var(--wb-text-muted)">
          {composite.maxY >= 10 ? composite.maxY.toFixed(0) : composite.maxY.toFixed(2)}
        </text>
        <text x={C_PAD_L - 6} y={C_PAD_T + cPlotH} textAnchor="end" fontSize="9.5" fill="var(--wb-text-muted)">
          0
        </text>

        {isCustomOut ? (
          composite.customSeries.map((s, idx) => (
            <path
              key={s.label}
              d={makePath(s.values)}
              fill="none"
              stroke={customPalette[idx % customPalette.length]}
              strokeWidth="2.1"
            />
          ))
        ) : isTwoColor ? (
          <>
            <path d={makePath(composite.smoothF)} fill="none" stroke={SENSE_BLUE} strokeWidth="2.1" />
            <path d={makePath(composite.smoothR)} fill="none" stroke={ANTI_RED} strokeWidth="2.1" />
          </>
        ) : (
          <path d={makePath(composite.smoothM)} fill="none" stroke="var(--wb-pair)" strokeWidth="2.3" />
        )}
      </svg>

      {isTwoColor ? (
        <div className={styles.legendRow} style={{ marginTop: '0.25rem' }}>
          <span className={styles.legendSwatch}>
            <span className={styles.swatchBox} style={{ background: SENSE_BLUE }} />
            <span>Sense (+) Blue</span>
          </span>
          <span className={styles.legendSwatch}>
            <span className={styles.swatchBox} style={{ background: ANTI_RED }} />
            <span>Antisense (-) Red</span>
          </span>
          <span className={styles.legendSwatch}>
            <span className={styles.swatchBox} style={{ background: OVERLAP_PURPLE }} />
            <span>Overlap (Purple)</span>
          </span>
        </div>
      ) : null}
    </div>
  );

  const pwmPanel = canShowFourColor ? (
    <div className={`${styles.pwmCard} ${styles.alignedTopCard}`}>
      <div className={styles.pwmMetaRow}>
        <span>
          <strong>{pwmDisplay.title}</strong>
        </span>
        <span className={styles.pwmConsensus}>{pwmDisplay.consensus}</span>
      </div>

      <svg viewBox="0 0 260 66" className={styles.svgResponsive} role="img" aria-label="Motif base probability matrix">
        {pwmDisplay.pwm.map((probs, colIdx) => {
          const x = 8 + colIdx * 20;
          const barW = 16;
          const hTotal = 42;
          const bases = [
            { b: 'A', p: probs[0] },
            { b: 'C', p: probs[1] },
            { b: 'G', p: probs[2] },
            { b: 'T', p: probs[3] },
          ].sort((a, b) => a.p - b.p);
          let curY = 48;
          return (
            <g key={colIdx}>
              {bases.map((item) => {
                const bh = item.p * hTotal;
                curY -= bh;
                return bh > 0.3 ? (
                  <rect key={item.b} x={x} y={curY} width={barW} height={bh} fill={BASE_COLORS[item.b]} />
                ) : null;
              })}
              <text x={x + barW / 2} y={60} textAnchor="middle" fontSize="9.5" fontWeight="700" fill="var(--wb-text)">
                {pwmDisplay.consensus[colIdx] || ''}
              </text>
            </g>
          );
        })}
      </svg>

      <div className={styles.legendRow} style={{ marginTop: '0.25rem' }}>
        {['A', 'C', 'G', 'T'].map((b) => (
          <span key={b} className={styles.legendSwatch}>
            <span className={styles.swatchBox} style={{ background: BASE_COLORS[b] }} />
            <span>{b}</span>
          </span>
        ))}
        <span style={{ marginLeft: 'auto', fontSize: '0.72rem' }}>
          Core G={Math.round((baseFreqs[Math.floor(baseFreqs.length / 2)]?.G || 0) * 100)}%
        </span>
      </div>
    </div>
  ) : null;

  const heatmapCanvasBox = (
    <div className={styles.canvasRowBox}>
      <canvas
        ref={heatmapCanvasRef}
        className={styles.heatmapCanvas}
        onMouseMove={handleHeatmapHover}
        onMouseLeave={clearHover}
      />
      {hoverBandStyle ? <div className={styles.rowHoverBand} style={hoverBandStyle} /> : null}
    </div>
  );

  const heatmapFooter = (
    <div className={styles.canvasFooterBar}>
      <div className={styles.seqAxisBar}>
        <span>-{halfWindow} bp</span>
        <span>0 (Motif)</span>
        <span>+{halfWindow} bp</span>
      </div>
      <div className={styles.hoverStatus} style={{ borderTop: 'none' }}>
        {hoverInfo ? (
          <>
            <span>
              <strong>{hoverInfo.rowLabel}</strong> · {hoverInfo.meta}
            </span>
            <span>
              Offset: <strong>{hoverInfo.offset >= 0 ? `+${hoverInfo.offset}` : hoverInfo.offset} bp</strong> · Value:{' '}
              <strong>{hoverInfo.val}</strong>
            </span>
          </>
        ) : (
          <span>
            {processedRows.length} rows × {nCols} bins ({customMatrix ? `${customMatrix.binSize}` : binSize} bp) · Hover any row to trace.
          </span>
        )}
      </div>
    </div>
  );

  const seqHalfBp = Math.floor((processedRows[0]?.seq?.length || 31) / 2);

  return (
    <LabShell
      title="ChIP-exo Tag Pileup, Heatmap & 4-Color Studio"
      subtitle="50 top YEP Reb1 MEME Motif 1 windows (±100 bp) · Rep 1 (12141, 1.27M tags) & Rep 2 (12467, 4.82M tags)"
      datasetLabel={
        customMatrix
          ? `${customMatrix.fileName}`
          : `${processedRows.length} MEME Motif 1 Sites`
      }
      hypothesisPrompt="Compare Rep 1 (12141) vs Rep 2 (12467) under Total-Tag RPM vs Raw Tags, observe how Sense Blue (0,0,255) and Antisense Red (255,0,0) blend to Purple (128,0,128) at overlap, and trace rows directly onto the locked 31-bp 4-color DNA sequence plot."
      downloads={downloads}
      cliCommand={cliCommand}
      cliLabel="ScriptManager + MEME + GenoPlotter CLI"
      uploadConfig={uploadConfig}
    >
      {/* Calm, uncluttered control strip using compact selects & a single Saturation slider */}
      <div className={styles.compactToolbar}>
        <div className={styles.toolGroup}>
          <select
            className={styles.selectInput}
            aria-label="Signal mode"
            value={signalMode}
            disabled={Boolean(customMatrix)}
            onChange={(e) => setSignalMode(e.target.value)}
          >
            <option value="rep1_fr">Signal: Rep 1 (12141) F/R</option>
            <option value="rep2_fr">Signal: Rep 2 (12467) F/R</option>
            <option value="midpoint">Signal: 12141 Midpoints</option>
          </select>

          <select
            className={styles.selectInput}
            aria-label="Normalization"
            value={normMode}
            disabled={Boolean(customMatrix)}
            onChange={(e) => setNormMode(e.target.value)}
          >
            <option value="rpm">Normalize: Total-Tag RPM</option>
            <option value="raw">Normalize: Raw Tags</option>
          </select>

          <select
            className={styles.selectInput}
            aria-label="Motif subset"
            value={subsetMode}
            disabled={Boolean(customMatrix)}
            onChange={(e) => setSubsetMode(e.target.value)}
          >
            <option value="all">Subset: All 50 Sites</option>
            <option value="top25">Subset: Top 25 Occupied</option>
            <option value="strong_motif">Subset: Strong Motif (p≤1e-5)</option>
            <option value="plus">Subset: (+) Strand Motifs</option>
            <option value="minus">Subset: (-) Strand Motifs</option>
          </select>

          <select
            className={styles.selectInput}
            aria-label="Sort rows"
            value={sortBy}
            disabled={isCustomOut}
            onChange={(e) => setSortBy(e.target.value)}
          >
            <option value="total">Sort: Total Signal</option>
            {!isCustomCdt ? <option value="motifScore">Sort: MEME p-value</option> : null}
            {!isCustomCdt ? <option value="asymmetry">Sort: F–R Asymmetry</option> : null}
          </select>
        </div>

        <div className={styles.toolGroup}>
          <select
            className={styles.selectInput}
            aria-label="Bin width"
            value={binSize}
            disabled={Boolean(customMatrix)}
            onChange={(e) => setBinSize(Number(e.target.value))}
          >
            <option value={1}>Bin: 1 bp</option>
            <option value={5}>Bin: 5 bp</option>
            <option value={10}>Bin: 10 bp</option>
          </select>

          <select
            className={styles.selectInput}
            aria-label="Moving average smooth"
            value={smoothBins}
            onChange={(e) => setSmoothBins(Number(e.target.value))}
          >
            <option value={1}>Smooth: Raw (1 bin)</option>
            <option value={3}>Smooth: 3 bins</option>
            <option value={5}>Smooth: 5 bins</option>
            <option value={9}>Smooth: 9 bins</option>
          </select>
        </div>
      </div>

      <div className={styles.compactToolbar}>
        <div className={styles.toolGroup} style={{ flex: '1 1 240px', maxWidth: '340px' }}>
          <span className={styles.controlHeader} style={{ minWidth: '132px' }}>
            <span>Saturation Cap</span>
            <span className={styles.controlVal}>p{contrastPct}</span>
          </span>
          <input
            type="range"
            min="70"
            max="100"
            step="1"
            value={contrastPct}
            disabled={isCustomOut}
            onChange={(e) => setContrastPct(Number(e.target.value))}
            className={styles.rangeInput}
            aria-label="Heatmap contrast percentile saturation"
          />
        </div>

        {seqRowsAvailable ? (
          <label className={styles.checkboxLabel}>
            <input
              type="checkbox"
              checked={showFourColor}
              onChange={(e) => setShowFourColor(e.target.checked)}
            />
            <span>Show 4-Color Sequence &amp; MEME PWM</span>
          </label>
        ) : null}
      </div>

      {/* Synchronized Row-Aligned Grid OR Single-Column Composite/Heatmap */}
      {canShowFourColor ? (
        <div className={styles.alignedVizGrid}>
          <div className={styles.vizCellComp}>{compositePanel}</div>
          <div className={styles.vizCellPwm}>{pwmPanel}</div>
          <div className={styles.vizCellHeat}>{heatmapCanvasBox}</div>
          <div className={styles.vizCellSeq}>
            <div className={styles.canvasRowBox}>
              <canvas
                ref={seqCanvasRef}
                className={styles.heatmapCanvas}
                onMouseMove={handleSeqHover}
                onMouseLeave={clearHover}
              />
              {hoverBandStyle ? <div className={styles.rowHoverBand} style={hoverBandStyle} /> : null}
            </div>
          </div>
          <div className={styles.vizCellHeatFoot}>{heatmapFooter}</div>
          <div className={styles.vizCellSeqFoot}>
            <div className={styles.canvasFooterBar}>
              <div className={styles.seqAxisBar}>
                <span>-{seqHalfBp} bp</span>
                <span>0 (Motif)</span>
                <span>+{seqHalfBp} bp</span>
              </div>
              <div className={styles.hoverStatus} style={{ borderTop: 'none' }}>
                <span>Four-Color DNA Plot ({processedRows.length} sites · y-locked)</span>
              </div>
            </div>
          </div>
        </div>
      ) : (
        <div className={styles.heatmapSingleWrap}>
          {compositePanel}
          {!isCustomOut ? (
            <>
              {heatmapCanvasBox}
              {heatmapFooter}
            </>
          ) : null}
        </div>
      )}
    </LabShell>
  );
}

export default PileupHeatmapStudio;

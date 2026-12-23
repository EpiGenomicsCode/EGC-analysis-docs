import React, { useState, useMemo } from 'react';
import {
  NORMALIZATION_REF,
  REB1_REPLICATE_COHORT,
} from '@site/src/data/toyDatasets/realYepExtras';
import { LabShell } from '@site/src/components/workbench/LabShell';
import styles from './newLabs.module.css';

const SCAT_W = 500;
const SCAT_H = 420;
const S_PAD_L = 58;
const S_PAD_R = 24;
const S_PAD_T = 24;
const S_PAD_B = 46;

function computeMedian(nums) {
  if (!nums.length) return 1;
  const s = nums.slice().sort((a, b) => a - b);
  const m = Math.floor(s.length / 2);
  return s.length % 2 === 1 ? s[m] : (s[m - 1] + s[m]) / 2;
}

function computePearson(xs, ys) {
  const n = xs.length;
  if (n < 2) return 0;
  let mx = 0;
  let my = 0;
  for (let i = 0; i < n; i += 1) {
    mx += xs[i];
    my += ys[i];
  }
  mx /= n;
  my /= n;
  let num = 0;
  let dx2 = 0;
  let dy2 = 0;
  for (let i = 0; i < n; i += 1) {
    const dx = xs[i] - mx;
    const dy = ys[i] - my;
    num += dx * dy;
    dx2 += dx * dx;
    dy2 += dy * dy;
  }
  const denom = Math.sqrt(dx2 * dy2);
  return denom > 0 ? num / denom : 0;
}

function formatAxisVal(v, isLog) {
  if (isLog) {
    const val = Math.pow(10, v);
    if (val >= 1000) return `${(val / 1000).toFixed(0)}k`;
    if (val >= 10) return `${Math.round(val)}`;
    return val.toFixed(1);
  }
  if (v >= 1000) return `${(v / 1000).toFixed(1)}k`;
  if (v >= 10 || v === 0) return `${Math.round(v)}`;
  return v.toFixed(1);
}

/**
 * Self-contained parser for uploaded 2-replicate count tables (.tsv / .csv / .txt).
 * Expects 3 columns: id, rep1, rep2 (optional header and optional 4th column pval).
 */
function parseReplicateCountsTable(text, fileName) {
  const lines = String(text || '')
    .split(/\r?\n/)
    .map((l) => l.trim())
    .filter((l) => l && !l.startsWith('#'));
  if (lines.length < 3) {
    throw new Error('Expected at least 3 data rows with columns: id, rep1, rep2.');
  }

  const first = lines[0];
  const sep = first.includes('\t') ? '\t' : first.includes(',') ? ',' : /\s+/;
  let rep1Label = 'Rep 1';
  let rep2Label = 'Rep 2';
  const rows = [];

  for (let i = 0; i < lines.length; i += 1) {
    const cols = lines[i].split(sep).map((c) => c.trim().replace(/^"|"$/g, ''));
    if (cols.length < 3) continue;
    const v1 = Number(cols[1]);
    const v2 = Number(cols[2]);
    if (!Number.isFinite(v1) || !Number.isFinite(v2)) {
      if (i === 0) {
        rep1Label = cols[1] || 'Rep 1';
        rep2Label = cols[2] || 'Rep 2';
      }
      continue;
    }
    if (v1 < 0 || v2 < 0 || (v1 === 0 && v2 === 0)) continue;
    const pvalRaw = cols.length >= 4 ? Number(cols[3]) : null;
    rows.push([
      cols[0] || `locus_${rows.length + 1}`,
      v1,
      v2,
      Number.isFinite(pvalRaw) ? pvalRaw : null,
    ]);
  }

  if (rows.length < 3) {
    throw new Error(
      'Could not parse at least 3 numeric (id, rep1, rep2) rows. Check delimiter and numeric columns.'
    );
  }

  // Estimate total library sums and low-quantile background ratio (NCIS-style)
  let sum1 = 0;
  let sum2 = 0;
  for (let i = 0; i < rows.length; i += 1) {
    sum1 += rows[i][1];
    sum2 += rows[i][2];
  }
  const byTotal = rows
    .filter((r) => r[1] > 0 && r[2] > 0)
    .slice()
    .sort((a, b) => a[1] + a[2] - (b[1] + b[2]));
  const bgCount = Math.max(2, Math.floor(byTotal.length * 0.4));
  let bgSum1 = 0;
  let bgSum2 = 0;
  for (let i = 0; i < bgCount; i += 1) {
    bgSum1 += byTotal[i][1];
    bgSum2 += byTotal[i][2];
  }
  const ncisRatio = bgSum1 > 0 && bgSum2 > 0 ? bgSum2 / bgSum1 : sum2 / Math.max(1, sum1);
  const bgCutoff = byTotal[bgCount - 1]
    ? Math.round(byTotal[bgCount - 1][1] + byTotal[bgCount - 1][2])
    : 0;

  return {
    fileName,
    rep1Label,
    rep2Label,
    rows,
    rep1Total: Math.max(1, sum1),
    rep2Total: Math.max(1, sum2),
    ncisRatio,
    ncisBgCutoff: bgCutoff,
    ncisBgFrac: byTotal.length > 0 ? bgCount / byTotal.length : 0.4,
  };
}

/**
 * Interactive Normalization & Replicate Depth Explorer built on the 50 top real YEP Reb1 motifs
 * (Rep 1 12141: 1.27M tags vs Rep 2 12467: 4.82M tags, 3.79x depth skew, 4.23x NCIS bg ratio)
 * + real GenoPlotter NCIS table + browser-local count table upload.
 */
export function NormalizationExplorer() {
  const [method, setMethod] = useState('raw'); // 'raw' | 'rpm' | 'ncis' | 'deseq2'
  const [axisScale, setAxisScale] = useState('linear'); // 'linear' | 'log'
  const [hoverIdx, setHoverIdx] = useState(null);
  const [customData, setCustomData] = useState(null);
  const [uploadError, setUploadError] = useState('');

  const isCustom = Boolean(customData);
  const activeRows = isCustom ? customData.rows : REB1_REPLICATE_COHORT;
  const rep1Total = isCustom ? customData.rep1Total : NORMALIZATION_REF.yep12141Tags;
  const rep2Total = isCustom ? customData.rep2Total : NORMALIZATION_REF.yep12467Tags;
  const ncisRatio = isCustom
    ? customData.ncisRatio
    : NORMALIZATION_REF.ncis12467Over12141 || 4.23;
  const ncisBgCutoff = isCustom
    ? customData.ncisBgCutoff
    : NORMALIZATION_REF.ncisBgCutoff || 209;
  const ncisBgFrac = isCustom
    ? customData.ncisBgFrac
    : NORMALIZATION_REF.ncisBgFrac || 0.75;
  const depthRatio = rep2Total / Math.max(1, rep1Total);
  const rep1Name = isCustom ? customData.rep1Label : 'Rep 1 (12141 · 1.27M)';
  const rep2Name = isCustom ? customData.rep2Label : 'Rep 2 (12467 · 4.82M)';

  const handleFileUpload = (file, text) => {
    try {
      const parsed = parseReplicateCountsTable(text, file ? file.name : 'uploaded_counts.tsv');
      setCustomData(parsed);
      setUploadError('');
      setHoverIdx(null);
    } catch (err) {
      setUploadError(err instanceof Error ? err.message : 'Failed to parse count table.');
    }
  };

  const handleClearUpload = () => {
    setCustomData(null);
    setUploadError('');
    setHoverIdx(null);
  };

  // Compute all four normalizations cleanly
  const computed = useMemo(() => {
    const r1ScaleRpm = 1e6 / rep1Total;
    const r2ScaleRpm = 1e6 / rep2Total;
    const r1ScaleNcis = 1e6 / rep1Total;
    const r2ScaleNcis = 1e6 / (rep1Total * Math.max(1e-6, ncisRatio));

    // DESeq2 Median-of-Ratios size factors across consensus positive rows
    const r1RatiosToGmean = [];
    const r2RatiosToGmean = [];
    for (let i = 0; i < activeRows.length; i += 1) {
      const [, r1, r2] = activeRows[i];
      if (r1 > 0 && r2 > 0) {
        const gm = Math.sqrt(r1 * r2);
        r1RatiosToGmean.push(r1 / gm);
        r2RatiosToGmean.push(r2 / gm);
      }
    }
    const sf1 = computeMedian(r1RatiosToGmean);
    const sf2 = computeMedian(r2RatiosToGmean);

    const rows = activeRows.map(([id, raw1, raw2, pval]) => ({
      id,
      pval,
      raw1,
      raw2,
      rpm1: raw1 * r1ScaleRpm,
      rpm2: raw2 * r2ScaleRpm,
      ncis1: raw1 * r1ScaleNcis,
      ncis2: raw2 * r2ScaleNcis,
      deseq1: raw1 / sf1,
      deseq2: raw2 / sf2,
    }));

    return { rows, sf1, sf2, r1ScaleRpm, r2ScaleRpm, r1ScaleNcis, r2ScaleNcis };
  }, [activeRows, rep1Total, rep2Total, ncisRatio]);

  const points = useMemo(() => {
    return computed.rows.map((r) => {
      const x =
        method === 'raw'
          ? r.raw1
          : method === 'rpm'
          ? r.rpm1
          : method === 'ncis'
          ? r.ncis1
          : r.deseq1;
      const y =
        method === 'raw'
          ? r.raw2
          : method === 'rpm'
          ? r.rpm2
          : method === 'ncis'
          ? r.ncis2
          : r.deseq2;
      return {
        ...r,
        x,
        y,
        ratio: x > 0 ? y / x : 1,
      };
    });
  }, [computed.rows, method]);

  // Display up to 400 dots in SVG scatter for crisp rendering if user uploads a large peak table
  const displayPoints = useMemo(() => {
    if (points.length <= 400) return points;
    const step = points.length / 400;
    const out = [];
    for (let i = 0; i < 400; i += 1) {
      out.push(points[Math.floor(i * step)]);
    }
    return out;
  }, [points]);

  const stats = useMemo(() => {
    const validRatios = points.filter((p) => p.x > 0 && p.y > 0).map((p) => p.ratio);
    const medianRatio = computeMedian(validRatios);
    const pctErr = Math.abs(medianRatio - 1) * 100;
    const rVal = computePearson(
      points.map((p) => p.x),
      points.map((p) => p.y)
    );
    return { medianRatio, pctErr, rVal };
  }, [points]);

  // Square plot bounds so y = x is always a true 45-degree unity diagonal
  const bounds = useMemo(() => {
    let maxV = 10;
    let minV = Infinity;
    for (let i = 0; i < displayPoints.length; i += 1) {
      const p = displayPoints[i];
      if (p.x > maxV) maxV = p.x;
      if (p.y > maxV) maxV = p.y;
      if (p.x > 0 && p.x < minV) minV = p.x;
      if (p.y > 0 && p.y < minV) minV = p.y;
    }
    if (axisScale === 'log') {
      const safeMin = Number.isFinite(minV) ? Math.max(0.1, minV) : 1;
      const lo = Math.floor(Math.log10(safeMin) * 2) / 2;
      const hi = Math.ceil(Math.log10(Math.max(safeMin * 10, maxV * 1.1)) * 2) / 2;
      return { min: lo, max: Math.max(lo + 1, hi) };
    }
    const mag = Math.pow(10, Math.max(0, Math.floor(Math.log10(maxV)) - 1));
    const niceMax = Math.ceil((maxV * 1.08) / mag) * mag;
    return { min: 0, max: Math.max(10, niceMax) };
  }, [displayPoints, axisScale]);

  const plotSide = Math.min(SCAT_W - S_PAD_L - S_PAD_R, SCAT_H - S_PAD_T - S_PAD_B);
  const plotLeft = S_PAD_L + (SCAT_W - S_PAD_L - S_PAD_R - plotSide) / 2;
  const plotTop = S_PAD_T;
  const plotBottom = plotTop + plotSide;
  const plotRight = plotLeft + plotSide;

  const mapVal = (v) => (axisScale === 'log' ? Math.log10(Math.max(0.1, v)) : v);
  const px = (v) =>
    plotLeft + ((mapVal(v) - bounds.min) / Math.max(1e-6, bounds.max - bounds.min)) * plotSide;
  const py = (v) =>
    plotBottom - ((mapVal(v) - bounds.min) / Math.max(1e-6, bounds.max - bounds.min)) * plotSide;

  const ticks = useMemo(() => {
    const out = [];
    const nSteps = 4;
    for (let i = 0; i <= nSteps; i += 1) {
      out.push(bounds.min + (i / nSteps) * (bounds.max - bounds.min));
    }
    return out;
  }, [bounds]);

  const unitLabel =
    method === 'raw'
      ? isCustom
        ? 'Raw Counts'
        : 'Raw Tags (±100 bp)'
      : method === 'rpm'
      ? isCustom
        ? 'Total-Sum Scaled (RPM)'
        : 'Total-Tag RPM'
      : method === 'ncis'
      ? 'NCIS Background-Scaled RPM'
      : 'DESeq2 Norm. Counts';

  const maxNcis = useMemo(
    () => Math.max(...NORMALIZATION_REF.ncisExamples.map((e) => e.ncis), 0.35),
    []
  );

  const ncisReciprocalScale = 1 / Math.max(1e-6, ncisRatio);

  const methodInsight = useMemo(() => {
    if (isCustom) {
      if (method === 'raw') {
        return `Uploaded table (${points.length.toLocaleString('en-US')} loci): raw median ${customData.rep2Label}/${customData.rep1Label} ratio is ${stats.medianRatio.toFixed(2)}× (total sum ratio ${depthRatio.toFixed(2)}×).`;
      }
      if (method === 'rpm') {
        return `Total-Sum Scaling divides each replicate by its total count sum (${depthRatio.toFixed(2)}×), shifting median ratio to ${stats.medianRatio.toFixed(2)}×.`;
      }
      if (method === 'ncis') {
        return `NCIS-style low-quantile background estimation (${(ncisBgFrac * 100).toFixed(0)}% lowest-count loci, ratio ${ncisRatio.toFixed(2)}×, scale ${ncisReciprocalScale.toFixed(4)}) normalizes against ambient background rather than enriched peaks, giving ${stats.medianRatio.toFixed(2)}× per-background enrichment.`;
      }
      return `DESeq2 Median-of-Ratios computes size factors (sf₁ = ${computed.sf1.toFixed(2)}, sf₂ = ${computed.sf2.toFixed(2)}) across consensus loci, centering median ratio at ${stats.medianRatio.toFixed(2)}× along y = x.`;
    }

    if (method === 'raw') {
      return `Rep 2 (12467, 4.82M tags) was sequenced ${depthRatio.toFixed(2)}× deeper than Rep 1 (12141, 1.27M tags). Every motif floats ~${stats.medianRatio.toFixed(2)}× above the y = x unity line despite identical Reb1 biology.`;
    }
    if (method === 'rpm') {
      return `Total-Tag RPM removes the ${depthRatio.toFixed(2)}× sequencing-depth skew, collapsing median Rep 2 / Rep 1 from 3.12× down to ${stats.medianRatio.toFixed(2)}×. The residual ~18% offset reflects slightly higher genome-wide background in 12467 than 12141.`;
    }
    if (method === 'ncis') {
      return `Genome-wide NCIS across 24,139 500-bp yeast bins finds 12467 carries ${ncisRatio.toFixed(2)}× more ambient background than 12141 (${(ncisBgFrac * 100).toFixed(1)}% background bins, cutoff t = ${ncisBgCutoff}) vs ${depthRatio.toFixed(2)}× total reads—revealing slightly lower FRiP in Rep 2, showing its true ${stats.medianRatio.toFixed(2)}× per-background enrichment relative to Rep 1, and preventing false peak inflation whenever a mutant or perturbation causes global binding loss.`;
    }
    return `DESeq2 Median-of-Ratios estimates replicate size factors (sf₁ = ${computed.sf1.toFixed(2)}, sf₂ = ${computed.sf2.toFixed(2)}) directly from consensus peaks—snapping median Rep 2 / Rep 1 to ${stats.medianRatio.toFixed(2)}× right along y = x regardless of background fraction.`;
  }, [
    isCustom,
    customData,
    method,
    points.length,
    stats.medianRatio,
    depthRatio,
    ncisRatio,
    ncisBgCutoff,
    ncisBgFrac,
    ncisReciprocalScale,
    computed.sf1,
    computed.sf2,
  ]);

  const downloads = useMemo(
    () => [
      {
        label: 'Normalized Replicate Table (.tsv)',
        filename: isCustom
          ? `uploaded_normalized_${method}.tsv`
          : `12141_vs_12467_reb1_50motifs_${method}.tsv`,
        getContent: () => {
          const header =
            'motif_id\tmeme_pval\traw_12141\traw_12467\trpm_12141\trpm_12467\tncis_12141\tncis_12467\tdeseq2_12141\tdeseq2_12467\tactive_rep2_over_rep1';
          const body = points.map((p) =>
            [
              p.id,
              p.pval !== null && p.pval !== undefined ? p.pval.toExponential(2) : 'NA',
              p.raw1,
              p.raw2,
              p.rpm1.toFixed(2),
              p.rpm2.toFixed(2),
              p.ncis1.toFixed(2),
              p.ncis2.toFixed(2),
              p.deseq1.toFixed(2),
              p.deseq2.toFixed(2),
              p.ratio.toFixed(4),
            ].join('\t')
          );
          return `${[header, ...body].join('\n')}\n`;
        },
      },
    ],
    [isCustom, method, points]
  );

  const cliCommand = useMemo(() => {
    return [
      '# 1. Compute Total-Tag RPM scaling factors (scriptmanager_samtools:1.3)',
      'apptainer exec oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3 \\',
      '  scriptmanager read-analysis scaling-factor -t 12141_filtered.bam -o 12141_rpm.txt',
      'apptainer exec oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3 \\',
      '  scriptmanager read-analysis scaling-factor -t 12467_filtered.bam -o 12467_rpm.txt',
      '',
      '# 2. Compute NCIS background-bin scaling factor (12467 vs 12141: 4.23x bg ratio -> scale 0.2364)',
      'apptainer exec oras://ghcr.io/epigenomicscode/egc-containers/scriptmanager_samtools:1.3 \\',
      '  scriptmanager read-analysis scaling-factor -n -c 12141_filtered.bam 12467_filtered.bam -o 12467_ncis.txt',
      '',
      '# 3. Replicate consensus matching with DESeq2 median-of-ratios normalization (peak_calling_toolkit:1.0)',
      'apptainer exec oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0 \\',
      '  repmatch 12141_cwpair_S.gff 12467_cwpair_S.gff -d 50 -r 2 --normalization deseq',
    ].join('\n');
  }, []);

  const uploadConfig = useMemo(
    () => ({
      label: 'Upload Replicate Counts (.tsv / .csv)',
      accept: '.tsv,.csv,.txt',
      hint: '3 columns (id, rep1, rep2), tab or comma separated, optional header row.',
      activeFileName: customData ? customData.fileName : '',
      error: uploadError,
      onFileSelect: handleFileUpload,
      onClear: handleClearUpload,
    }),
    [customData, uploadError]
  );

  const hoveredPoint = hoverIdx !== null ? displayPoints[hoverIdx] : null;

  const dotColor =
    method === 'deseq2'
      ? '#0f766e'
      : method === 'ncis'
      ? '#7c3aed'
      : method === 'rpm'
      ? '#2563eb'
      : '#0e7490';

  return (
    <LabShell
      title="Normalization & Replicate Depth Explorer (RPM, NCIS & DESeq2)"
      subtitle={
        isCustom
          ? `Uploaded 2-replicate count table: ${customData.fileName} (${points.length.toLocaleString('en-US')} loci · ${depthRatio.toFixed(2)}× total-sum ratio)`
          : `50 top real YEP Reb1 motifs: Rep 1 12141 (${(rep1Total / 1e6).toFixed(2)}M tags) vs Rep 2 12467 (${(rep2Total / 1e6).toFixed(2)}M tags · ${depthRatio.toFixed(2)}× depth skew, ${ncisRatio.toFixed(2)}× NCIS bg)`
      }
      datasetLabel={isCustom ? customData.fileName : 'YEP 12141 vs 12467'}
      hypothesisPrompt="Step through Raw Counts → Total-Tag RPM → NCIS (Background) → DESeq2 Median-of-Ratios to see how depth scaling, genome-wide background normalization (4.23× across 24,139 yeast bins), and consensus median-of-ratios separate sequencing depth from enrichment."
      downloads={downloads}
      cliCommand={cliCommand}
      cliLabel="Reproducibility CLI (ScriptManager + peak_calling_toolkit:1.0)"
      uploadConfig={uploadConfig}
    >
      <div className={styles.nlRoot}>
        {/* Compact Controls */}
        <div className={styles.toolbar}>
          <div className={styles.controlField}>
            <span className={styles.controlLabel}>Normalization Method</span>
            <div className={styles.segmented} role="group" aria-label="Normalization method">
              {[
                { id: 'raw', label: 'Raw Counts' },
                { id: 'rpm', label: 'Total-Tag RPM' },
                { id: 'ncis', label: 'NCIS (Background)' },
                { id: 'deseq2', label: 'DESeq2 Median-of-Ratios' },
              ].map((opt) => (
                <button
                  key={opt.id}
                  type="button"
                  className={`${styles.segBtn} ${method === opt.id ? styles.segBtnActive : ''}`}
                  onClick={() => setMethod(opt.id)}
                >
                  {opt.label}
                </button>
              ))}
            </div>
          </div>

          <div className={styles.controlField}>
            <span className={styles.controlLabel}>Axis Scale</span>
            <div className={styles.segmented} role="group" aria-label="Scatter axis scale">
              <button
                type="button"
                className={`${styles.segBtn} ${axisScale === 'linear' ? styles.segBtnActive : ''}`}
                onClick={() => setAxisScale('linear')}
              >
                Linear
              </button>
              <button
                type="button"
                className={`${styles.segBtn} ${axisScale === 'log' ? styles.segBtnActive : ''}`}
                onClick={() => setAxisScale('log')}
              >
                Log&#x2081;&#x2080;
              </button>
            </div>
          </div>
        </div>

        {/* Live KPI Strip */}
        <div className={styles.kpiGrid}>
          <div className={styles.kpiCard}>
            <div className={styles.kpiLabel}>Median Rep 2 / Rep 1</div>
            <div className={styles.kpiValue}>{stats.medianRatio.toFixed(2)}&times;</div>
            <div className={styles.kpiSub}>
              {method === 'ncis'
                ? 'True per-background enrichment'
                : 'Ideal replicate target: 1.00×'}
            </div>
          </div>

          <div className={styles.kpiCard}>
            <div className={styles.kpiLabel}>Median % Error vs y = x</div>
            <div className={styles.kpiValue}>{stats.pctErr.toFixed(1)}%</div>
            <div className={styles.kpiSub}>
              {method === 'raw'
                ? 'Severe depth bias'
                : method === 'rpm'
                ? 'Residual FRiP/background gap'
                : method === 'ncis'
                ? 'Reflects real FRiP difference'
                : 'Zero median scale bias'}
            </div>
          </div>

          <div className={styles.kpiCard}>
            <div className={styles.kpiLabel}>
              {method === 'ncis' ? 'NCIS Background Ratio' : 'Library Depth Ratio'}
            </div>
            <div className={styles.kpiValue}>
              {(method === 'ncis' ? ncisRatio : depthRatio).toFixed(2)}&times;
            </div>
            <div className={styles.kpiSub}>
              {method === 'ncis'
                ? `Scale = ${ncisReciprocalScale.toFixed(4)} (${(ncisBgFrac * 100).toFixed(0)}% bg bins)`
                : isCustom
                ? `${rep2Total.toLocaleString('en-US')} / ${rep1Total.toLocaleString('en-US')}`
                : '4.82M / 1.27M mapped tags'}
            </div>
          </div>

          <div className={styles.kpiCard}>
            <div className={styles.kpiLabel}>Pearson Correlation (r)</div>
            <div className={styles.kpiValue}>{stats.rVal.toFixed(3)}</div>
            <div className={styles.kpiSub}>High r persists despite scale skew</div>
          </div>
        </div>

        {/* Insight Callout */}
        <div className={method === 'raw' ? styles.warnCallout : styles.callout}>
          <strong>
            {method === 'raw'
              ? 'Depth Skew Alert:'
              : method === 'ncis'
              ? 'NCIS Background-Bin Normalization:'
              : 'Normalization Effect:'}
          </strong>{' '}
          {methodInsight}
        </div>

        {/* Side-by-Side: (a) Replicate Scatter Plot + (b) Real GenoPlotter NCIS Panel */}
        <div className={styles.twoColWide}>
          {/* (a) Interactive Rep 1 vs Rep 2 Scatter */}
          <div className={styles.plotCard} style={{ marginBottom: 0 }}>
            <div className={styles.plotHeader}>
              <span className={styles.plotTitle}>
                (a) {isCustom ? `${customData.rep1Label} vs. ${customData.rep2Label}` : 'Rep 1 (12141) vs. Rep 2 (12467)'} (n ={' '}
                {points.length.toLocaleString('en-US')})
              </span>
              <div className={styles.legendRow}>
                <span className={styles.legendItem}>
                  <span className={styles.swatchDot} style={{ background: dotColor }} />
                  {isCustom ? 'Uploaded Loci' : 'Reb1 Motifs'}
                </span>
                <span className={styles.legendItem}>
                  <span
                    className={styles.swatch}
                    style={{
                      background: 'transparent',
                      borderTop: '2px dashed #dc2626',
                      height: 2,
                    }}
                  />
                  y = x Unity
                </span>
              </div>
            </div>

            <svg
              viewBox={`0 0 ${SCAT_W} ${SCAT_H}`}
              className={styles.svgChart}
              role="img"
              aria-label="Scatter plot comparing Replicate 1 and Replicate 2 occupancy under selected normalization"
            >
              <rect
                x={plotLeft}
                y={plotTop}
                width={plotSide}
                height={plotSide}
                fill="var(--nl-surface)"
                stroke="var(--nl-border-subtle)"
              />

              {/* Gridlines + Axis Ticks */}
              {ticks.map((tk) => {
                const frac = (tk - bounds.min) / Math.max(1e-6, bounds.max - bounds.min);
                const gx = plotLeft + frac * plotSide;
                const gy = plotBottom - frac * plotSide;
                const label = formatAxisVal(tk, axisScale === 'log');
                return (
                  <g key={tk.toFixed(4)}>
                    <line
                      x1={gx}
                      x2={gx}
                      y1={plotTop}
                      y2={plotBottom}
                      stroke="var(--nl-grid)"
                      strokeWidth="1"
                    />
                    <line
                      x1={plotLeft}
                      x2={plotRight}
                      y1={gy}
                      y2={gy}
                      stroke="var(--nl-grid)"
                      strokeWidth="1"
                    />
                    <text
                      x={gx}
                      y={plotBottom + 16}
                      textAnchor="middle"
                      fontSize="10"
                      fill="var(--nl-text-muted)"
                    >
                      {label}
                    </text>
                    <text
                      x={plotLeft - 7}
                      y={gy + 3.5}
                      textAnchor="end"
                      fontSize="10"
                      fill="var(--nl-text-muted)"
                    >
                      {label}
                    </text>
                  </g>
                );
              })}

              {/* Dashed y = x unity line */}
              <line
                x1={plotLeft}
                y1={plotBottom}
                x2={plotRight}
                y2={plotTop}
                stroke="#dc2626"
                strokeWidth="1.8"
                strokeDasharray="6,4"
              />
              <text
                x={plotRight - 6}
                y={plotTop + 15}
                textAnchor="end"
                fontSize="10.5"
                fontWeight="700"
                fill="#dc2626"
              >
                y = x (1.0&times;)
              </text>

              {/* Scatter Dots */}
              {displayPoints.map((pt, idx) => {
                const cx = px(pt.x);
                const cy = py(pt.y);
                const isHover = hoverIdx === idx;
                return (
                  <circle
                    key={`${pt.id}-${idx}`}
                    cx={cx}
                    cy={cy}
                    r={isHover ? 6.2 : 4.3}
                    fill={dotColor}
                    fillOpacity={isHover ? 1 : 0.78}
                    stroke="#ffffff"
                    strokeWidth={isHover ? 2 : 1}
                    style={{ cursor: 'pointer' }}
                    onMouseEnter={() => setHoverIdx(idx)}
                    onMouseLeave={() => setHoverIdx(null)}
                  />
                );
              })}

              {/* Axis titles */}
              <text
                x={plotLeft + plotSide / 2}
                y={SCAT_H - 6}
                textAnchor="middle"
                fontSize="11"
                fontWeight="600"
                fill="var(--nl-text-muted)"
              >
                {rep1Name} — {unitLabel}
              </text>
              <text
                x={14}
                y={plotTop + plotSide / 2}
                textAnchor="middle"
                fontSize="11"
                fontWeight="600"
                fill="var(--nl-text-muted)"
                transform={`rotate(-90 14 ${plotTop + plotSide / 2})`}
              >
                {rep2Name} — {unitLabel}
              </text>
            </svg>

            <div className={styles.hoverBar}>
              {hoveredPoint ? (
                <>
                  <span>
                    <strong>{hoveredPoint.id}</strong>
                    {hoveredPoint.pval !== null && hoveredPoint.pval !== undefined
                      ? ` (p=${hoveredPoint.pval.toExponential(1)})`
                      : ''}
                  </span>
                  <span>
                    Rep 1: <strong>{hoveredPoint.x.toFixed(method === 'raw' ? 0 : 1)}</strong> ·
                    Rep 2: <strong>{hoveredPoint.y.toFixed(method === 'raw' ? 0 : 1)}</strong> (
                    <strong>{hoveredPoint.ratio.toFixed(2)}&times;</strong>)
                  </span>
                </>
              ) : (
                <span>
                  Hover any dot to inspect that locus&apos;s Rep 1 vs Rep 2 occupancy and ratio.
                </span>
              )}
            </div>
          </div>

          {/* (b) Real GenoPlotter NCIS Reference Panel */}
          <div className={styles.plotCard} style={{ marginBottom: 0 }}>
            <div className={styles.plotHeader}>
              <span className={styles.plotTitle}>
                (b) Real GenoPlotter NCIS Background Scaling Reference
              </span>
              <span className={styles.plotMeta}>scriptmanager -n -c</span>
            </div>

            {/* Live 12467 vs 12141 (or uploaded) NCIS Banner */}
            <div
              className={`${styles.ncisLiveBanner} ${
                method === 'ncis' ? styles.ncisLiveBannerActive : ''
              }`}
            >
              <strong>
                {isCustom
                  ? `Uploaded Low-Quantile NCIS: ${customData.rep2Label} vs ${customData.rep1Label}`
                  : 'Live YEP Reb1: 12467 vs 12141'}
              </strong>{' '}
              — NCIS = <strong>{ncisRatio.toFixed(2)}&times;</strong>, scale ={' '}
              <strong>{ncisReciprocalScale.toFixed(4)}</strong> (
              {(ncisBgFrac * 100).toFixed(1)}% background bins, cutoff{' '}
              <code>t = {ncisBgCutoff.toLocaleString('en-US')}</code>
              {isCustom ? '' : ', 24,139 500-bp sacCer3 bins'})
            </div>

            <p
              style={{
                fontSize: '0.8rem',
                color: 'var(--nl-text-muted)',
                marginTop: 0,
                lineHeight: 1.48,
              }}
            >
              When a perturbation or mutant (such as <code>swc3&Delta;</code>) reduces global
              chromatin binding while total sequenced reads stay constant,{' '}
              <strong>Total-Tag RPM inflates background reads and exaggerates residual peaks</strong>
              . <strong>NCIS</strong> (<em>Normalization of ChIP-seq</em>) partitions the genome
              into bins, isolates low-count <em>background bins</em> shared with a control, and
              computes a background-based scaling factor directly from the library itself.
            </p>

            <div className={styles.tableWrap} style={{ maxHeight: '250px' }}>
              <table className={styles.dataTable}>
                <thead>
                  <tr>
                    <th>GenoPlotter Library</th>
                    <th>NCIS Factor</th>
                    <th>Relative Scale</th>
                  </tr>
                </thead>
                <tbody>
                  {NORMALIZATION_REF.ncisExamples.map((row) => {
                    const barPct = Math.min(100, (row.ncis / maxNcis) * 100);
                    return (
                      <tr key={row.name}>
                        <td className={styles.mono} style={{ fontSize: '0.73rem' }}>
                          {row.name}
                        </td>
                        <td className={styles.mono} style={{ fontWeight: 700 }}>
                          {row.ncis.toFixed(4)}
                        </td>
                        <td style={{ minWidth: '84px' }}>
                          <div
                            style={{
                              height: '9px',
                              borderRadius: '4px',
                              background: 'var(--nl-surface-alt)',
                              overflow: 'hidden',
                            }}
                          >
                            <div
                              style={{
                                width: `${barPct.toFixed(1)}%`,
                                height: '100%',
                                borderRadius: '4px',
                                background: method === 'ncis' ? '#7c3aed' : '#0e7490',
                              }}
                            />
                          </div>
                        </td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
            </div>

            <div className={styles.hoverBar} style={{ marginTop: '0.6rem' }}>
              <span>
                <strong>Rule of Thumb:</strong> Use <strong>RPM</strong> for matched replicates,{' '}
                <strong>NCIS</strong> when signal-to-background ratio shifts, and{' '}
                <strong>DESeq2</strong> for consensus differential binding.
              </span>
            </div>
          </div>
        </div>
      </div>
    </LabShell>
  );
}

export default NormalizationExplorer;

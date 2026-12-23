import React, { useState, useMemo } from 'react';
import { REAL_YEP_LOCI, REAL_YEP_META } from '../../data/toyDatasets/realYepReb1';
import {
  runGeneTrack,
  runCWPair,
  runRepMatch,
  toGenetrackGff,
  toCwpairDetailedTxt,
  toCwpairOrphansTxt,
  toCwpairSimpleGff,
  toRepMatchSummaryGff,
  toRepMatchDetailTxt,
} from '../../lib/bioformats';
import { parseScidxOrBedGraph, parsePeakGffOrBed } from '../../lib/localUploadParsers';
import { LabShell } from './LabShell';
import styles from './workbench.module.css';

const SVG_W = 860;
const PAD_L = 56;
const PAD_R = 24;
const PAD_T = 30;
const PLOT_W = SVG_W - PAD_L - PAD_R;
const ZERO_Y = 128;
const STRAND_H = 84;
const PAIR_LANE_Y = 244;
const PAIR_LANE_H = 92;

const RM_SVG_H = 348;
const RM_R1_BASE = 82;
const RM_R1_H = 40;
const RM_R2_BASE = 224;
const RM_R2_H = 40;
const RM_ANNO_Y = 282;

const HIST_W = 420;
const HIST_H = 205;
const H_PAD_L = 42;
const H_PAD_R = 14;
const H_PAD_T = 18;
const H_PAD_B = 34;

const LOCUS_ORDER = ['chr3_tandem', 'chr12_divergent'];

/**
 * 2-tier greedy horizontal bounding-box collision packer for SVG labels & pill badges.
 */
function packSvgLabels(items, yRow0, yRow1, { charPx = 5.8, padPx = 8, minX = PAD_L + 4, maxX = SVG_W - PAD_R - 4 } = {}) {
  const sorted = [...items].sort((a, b) => (a.priority ?? 0) - (b.priority ?? 0) || a.x - b.x);
  const row0Boxes = [];
  const row1Boxes = [];
  const fits = (boxes, l, r) => !boxes.some(([bl, br]) => !(r + 4 <= bl || l - 4 >= br));
  const out = [];

  for (let i = 0; i < sorted.length; i += 1) {
    const it = sorted[i];
    const w = Math.max(20, (it.text || '').length * charPx + padPx);
    let left = it.x - w / 2;
    let right = it.x + w / 2;
    if (left < minX) {
      left = minX;
      right = left + w;
    } else if (right > maxX) {
      right = maxX;
      left = right - w;
    }
    const drawX = (left + right) / 2;

    if (fits(row0Boxes, left, right)) {
      row0Boxes.push([left, right]);
      out.push({ ...it, drawX, width: w, y: yRow0 });
    } else if (fits(row1Boxes, left, right)) {
      row1Boxes.push([left, right]);
      out.push({ ...it, drawX, width: w, y: yRow1 });
    }
  }
  return out;
}

/**
 * Clean deduplicated histogram x-ticks across [-upDist, downDist] with no '-0' or colliding numbers.
 */
function computeHistTicks(upDist, downDist) {
  const minVal = -upDist;
  const maxVal = downDist;
  const span = Math.max(10, maxVal - minVal);
  const steps = [10, 20, 25, 40, 50];
  let step = 20;
  for (let i = 0; i < steps.length; i += 1) {
    if (span / steps[i] <= 6) {
      step = steps[i];
      break;
    }
  }
  const ticks = [];
  const first = Math.ceil(minVal / step) * step;
  for (let v = first; v <= maxVal; v += step) {
    ticks.push(v === 0 ? 0 : v);
  }
  if (ticks.length === 0 || ticks[0] > minVal) {
    const cleanMin = minVal === 0 ? 0 : minVal;
    if (!ticks.includes(cleanMin) && Math.abs(cleanMin - (ticks[0] ?? 999)) >= step * 0.55) {
      ticks.unshift(cleanMin);
    }
  }
  if (!ticks.includes(maxVal) && Math.abs(maxVal - ticks[ticks.length - 1]) >= step * 0.55) {
    ticks.push(maxVal);
  }
  return ticks;
}

/**
 * Interactive 4-stage EGC-genetrack v3.0.0 workflow lab:
 * 1. Raw Reads -> 2. GeneTrack Calling -> 3. CWPair Pairing -> 4. RepMatch Replicates
 */
export function GeneTrackCWPairLab({
  initialSigma = 5,
  initialExclusion = 20,
  initialFilter = 1,
  initialUpDist = 0,
  initialDownDist = 80,
  initialStage = 1,
}) {
  const safeInitStage = [1, 2, 3, 4].includes(Number(initialStage)) ? Number(initialStage) : 1;
  const [stage, setStage] = useState(safeInitStage);
  const [locusId, setLocusId] = useState('chr3_tandem');

  // Stage 2: GeneTrack params
  const [sigma, setSigma] = useState(initialSigma);
  const [exclusion, setExclusion] = useState(initialExclusion);
  const [filter, setFilter] = useState(initialFilter);

  // Stage 3: CWPair params
  const [upDist, setUpDist] = useState(initialUpDist);
  const [downDist, setDownDist] = useState(initialDownDist);
  const [method, setMethod] = useState('optimal');
  const [binSize, setBinSize] = useState(1);
  const [pairFilter, setPairFilter] = useState(0);
  const [maxQvalue, setMaxQvalue] = useState(0.01);
  const [showFilteredRows, setShowFilteredRows] = useState(true);

  // Stage 4: RepMatch params
  const [repDist, setRepDist] = useState(50);
  const [repMethod, setRepMethod] = useState('closest');
  const [repRequired, setRepRequired] = useState(2);
  const [repNorm, setRepNorm] = useState('deseq');

  // Client-side local upload states
  const [customSingle, setCustomSingle] = useState(null); // { fileName, ...parsed }
  const [customRep1, setCustomRep1] = useState(null); // { fileName, peaks }
  const [customRep2, setCustomRep2] = useState(null); // { fileName, peaks }
  const [uploadError, setUploadError] = useState('');

  const [hoverIdx, setHoverIdx] = useState(null);

  const builtInLocus = REAL_YEP_LOCI[locusId] || REAL_YEP_LOCI.chr3_tandem;
  const activeLocus = useMemo(() => {
    if (customSingle && stage < 4) {
      return {
        id: `custom_${customSingle.chrom}`,
        title: `${customSingle.fileName} (${customSingle.chrom})`,
        chrom: customSingle.chrom,
        start: customSingle.start,
        end: customSingle.end,
        rep1Fwd: customSingle.rep1Fwd,
        rep1Rev: customSingle.rep1Rev,
        rep2Fwd: customSingle.rep1Fwd,
        rep2Rev: customSingle.rep1Rev,
        motifs: [],
        tsss: [],
      };
    }
    return builtInLocus;
  }, [customSingle, stage, builtInLocus]);

  const nBp = activeLocus.rep1Fwd.length;

  // Stage 2 live calculation (Rep 1)
  const gtResult = useMemo(
    () =>
      runGeneTrack({
        forward: activeLocus.rep1Fwd,
        reverse: activeLocus.rep1Rev,
        chrom: activeLocus.chrom,
        startCoord: activeLocus.start,
        sigma,
        exclusion,
        filter,
      }),
    [activeLocus, sigma, exclusion, filter]
  );

  // Stage 3 live calculation (Rep 1)
  const cwResult = useMemo(
    () =>
      runCWPair({
        watsonPeaks: gtResult.watsonPeaks,
        crickPeaks: gtResult.crickPeaks,
        upDistance: upDist,
        downDistance: downDist,
        method,
        binSize,
        pairFilter,
        maxQvalue,
      }),
    [gtResult, upDist, downDist, method, binSize, pairFilter, maxQvalue]
  );

  // Stage 4 live Rep 2 calculation + RepMatch
  const gtRep2 = useMemo(
    () =>
      runGeneTrack({
        forward: builtInLocus.rep2Fwd,
        reverse: builtInLocus.rep2Rev,
        chrom: builtInLocus.chrom,
        startCoord: builtInLocus.start,
        sigma,
        exclusion,
        filter,
      }),
    [builtInLocus, sigma, exclusion, filter]
  );

  const cwRep2 = useMemo(
    () =>
      runCWPair({
        watsonPeaks: gtRep2.watsonPeaks,
        crickPeaks: gtRep2.crickPeaks,
        upDistance: upDist,
        downDistance: downDist,
        method,
        binSize,
        pairFilter,
        maxQvalue,
      }),
    [gtRep2, upDist, downDist, method, binSize, pairFilter, maxQvalue]
  );

  const isCustomRepMode = Boolean(customRep1 && customRep2);

  const repMatchResult = useMemo(() => {
    const r1Input = isCustomRepMode
      ? customRep1.peaks
      : (customRep1 ? customRep1.peaks : cwResult.pairs);
    const r2Input = isCustomRepMode
      ? customRep2.peaks
      : (customRep2 ? customRep2.peaks : cwRep2.pairs);

    return runRepMatch({
      rep1Pairs: r1Input,
      rep2Pairs: r2Input,
      distance: repDist,
      method: repMethod,
      numRequired: repRequired,
      normalization: repNorm,
      orderIndependent: true,
    });
  }, [isCustomRepMode, customRep1, customRep2, cwResult.pairs, cwRep2.pairs, repDist, repMethod, repRequired, repNorm]);

  // RepMatch SVG plot coordinate window
  const rmView = useMemo(() => {
    if (isCustomRepMode) {
      // Pick chromosome with highest combined peak count for visual plot
      const counts = new Map();
      [...customRep1.peaks, ...customRep2.peaks].forEach((p) => {
        counts.set(p.chrom, (counts.get(p.chrom) || 0) + 1);
      });
      let bestChrom = customRep1.peaks[0]?.chrom || 'chr1';
      let bestN = -1;
      for (const [c, cnt] of counts.entries()) {
        if (cnt > bestN) {
          bestChrom = c;
          bestN = cnt;
        }
      }
      const pChrom1 = customRep1.peaks.filter((p) => p.chrom === bestChrom);
      const pChrom2 = customRep2.peaks.filter((p) => p.chrom === bestChrom);
      const mids = [...pChrom1, ...pChrom2].map((p) => p.midpoint);
      const minM = mids.length ? Math.min(...mids) : 1;
      const maxM = mids.length ? Math.max(...mids) : 1000;
      const pad = Math.max(80, Math.round((maxM - minM) * 0.08));
      const start = Math.max(1, minM - pad);
      const end = Math.max(start + 200, maxM + pad);
      return {
        isPeakOnly: true,
        chrom: bestChrom,
        start,
        end,
        span: end - start + 1,
        pChrom1,
        pChrom2,
      };
    }
    return {
      isPeakOnly: false,
      chrom: builtInLocus.chrom,
      start: builtInLocus.start,
      end: builtInLocus.end,
      span: builtInLocus.rep1Fwd.length,
      pChrom1: cwResult.pairs,
      pChrom2: cwRep2.pairs,
    };
  }, [isCustomRepMode, customRep1, customRep2, builtInLocus, cwResult.pairs, cwRep2.pairs]);

  const xOf = (offset) => PAD_L + (offset / Math.max(1, nBp - 1)) * PLOT_W;
  const rmXOf = (coord) => PAD_L + ((coord - rmView.start) / Math.max(1, rmView.span - 1)) * PLOT_W;

  const maxRaw = useMemo(() => {
    let m = 5;
    for (let i = 0; i < nBp; i += 1) {
      if (activeLocus.rep1Fwd[i] > m) m = activeLocus.rep1Fwd[i];
      if (activeLocus.rep1Rev[i] > m) m = activeLocus.rep1Rev[i];
    }
    return m;
  }, [activeLocus, nBp]);

  const maxSmoothed = useMemo(() => {
    let m = 0.5;
    for (let i = 0; i < nBp; i += 1) {
      if (gtResult.smoothedForward[i] > m) m = gtResult.smoothedForward[i];
      if (gtResult.smoothedReverse[i] > m) m = gtResult.smoothedReverse[i];
    }
    return m;
  }, [gtResult, nBp]);

  const svgH = stage === 3 ? 422 : 340;
  const annoY = stage === 3 ? 348 : 254;
  const annoH = 48;

  const smoothedScale = (maxRaw * 0.78) / Math.max(0.01, maxSmoothed);
  const yUp = (rawVal) => ZERO_Y - (rawVal / maxRaw) * STRAND_H;
  const yDown = (rawVal) => ZERO_Y + (rawVal / maxRaw) * STRAND_H;

  const pairedPeakIds = useMemo(() => {
    const s = new Set();
    cwResult.pairs.forEach((p) => {
      s.add(p.watson.id);
      s.add(p.crick.id);
    });
    return s;
  }, [cwResult.pairs]);

  const fwdCurvePath = useMemo(() => {
    const pts = [];
    for (let i = 0; i < nBp; i += 1) {
      pts.push(`${i === 0 ? 'M' : 'L'}${xOf(i).toFixed(1)},${yUp(gtResult.smoothedForward[i] * smoothedScale).toFixed(1)}`);
    }
    return pts.join(' ');
  }, [gtResult, nBp, smoothedScale, maxRaw]);

  const revCurvePath = useMemo(() => {
    const pts = [];
    for (let i = 0; i < nBp; i += 1) {
      pts.push(`${i === 0 ? 'M' : 'L'}${xOf(i).toFixed(1)},${yDown(gtResult.smoothedReverse[i] * smoothedScale).toFixed(1)}`);
    }
    return pts.join(' ');
  }, [gtResult, nBp, smoothedScale, maxRaw]);

  const primaryMotifs = useMemo(() => {
    const seen = [];
    const motifsList = stage === 4 ? builtInLocus.motifs : activeLocus.motifs;
    const sorted = [...motifsList].sort((a, b) => b.score - a.score);
    for (let i = 0; i < sorted.length; i += 1) {
      const m = sorted[i];
      if (seen.some((s) => Math.abs(s.center - m.center) < 15)) continue;
      seen.push(m);
    }
    return seen.sort((a, b) => a.center - b.center);
  }, [activeLocus, builtInLocus, stage]);

  const handleSvgMouseMove = (e) => {
    const rect = e.currentTarget.getBoundingClientRect();
    if (!rect.width) return;
    const svgX = ((e.clientX - rect.left) / rect.width) * SVG_W;
    const frac = (svgX - PAD_L) / PLOT_W;
    if (frac < 0 || frac > 1) {
      setHoverIdx(null);
      return;
    }
    setHoverIdx(Math.max(0, Math.min(nBp - 1, Math.round(frac * (nBp - 1)))));
  };

  const handleReset = () => {
    setStage(safeInitStage);
    setSigma(initialSigma);
    setExclusion(initialExclusion);
    setFilter(initialFilter);
    setUpDist(initialUpDist);
    setDownDist(initialDownDist);
    setMethod('optimal');
    setBinSize(1);
    setPairFilter(0);
    setMaxQvalue(0.01);
    setRepDist(50);
    setRepMethod('closest');
    setRepRequired(2);
    setRepNorm('deseq');
    setCustomSingle(null);
    setCustomRep1(null);
    setCustomRep2(null);
    setUploadError('');
  };

  const uploadConfig = useMemo(() => {
    if (stage === 4) {
      return {
        hint: 'Upload 9-column CWPair/GeneTrack .gff or 3–6 column .bed peak files for Rep 1 and Rep 2 (matches across all chromosomes).',
        error: uploadError,
        slots: [
          {
            id: 'rep1',
            label: 'Rep 1 Peaks (.gff/.bed)',
            accept: '.gff,.gff3,.bed,.txt',
            activeFileName: customRep1?.fileName || '',
            onFileSelect: (file, text) => {
              try {
                const parsed = parsePeakGffOrBed(text);
                setCustomRep1({ fileName: file.name, peaks: parsed.peaks });
                setUploadError('');
              } catch (err) {
                setUploadError(err.message);
              }
            },
          },
          {
            id: 'rep2',
            label: 'Rep 2 Peaks (.gff/.bed)',
            accept: '.gff,.gff3,.bed,.txt',
            activeFileName: customRep2?.fileName || '',
            onFileSelect: (file, text) => {
              try {
                const parsed = parsePeakGffOrBed(text);
                setCustomRep2({ fileName: file.name, peaks: parsed.peaks });
                setUploadError('');
              } catch (err) {
                setUploadError(err.message);
              }
            },
          },
        ],
        onClear: () => {
          setCustomRep1(null);
          setCustomRep2(null);
          setUploadError('');
        },
      };
    }

    return {
      label: 'Upload .scidx / .tab / .bedGraph',
      accept: '.scidx,.tab,.bedGraph,.bedgraph,.bg,.txt',
      hint: 'Accepts 5-column ScriptManager scIDX (.scidx/.tab) or 4-column BedGraph. Files wider than 2 kb automatically window onto the peak-highest 1 kb region.',
      activeFileName: customSingle?.fileName || '',
      error: uploadError,
      onFileSelect: (file, text) => {
        try {
          const parsed = parseScidxOrBedGraph(text);
          setCustomSingle({ fileName: file.name, ...parsed });
          setUploadError('');
          setHoverIdx(null);
        } catch (err) {
          setUploadError(err.message);
        }
      },
      onClear: () => {
        setCustomSingle(null);
        setUploadError('');
      },
    };
  }, [stage, uploadError, customSingle, customRep1, customRep2]);

  const cliCommand = useMemo(() => {
    const prefix = `12141_${activeLocus.id}`;
    const qFlag = maxQvalue < 1 ? ` --max-qvalue ${maxQvalue}` : '';
    const pFlag = pairFilter > 0 ? ` -P ${pairFilter}` : '';
    const pctImg = 'oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0';
    return `# Run via EGC peak_calling_toolkit:1.0 (bundles EGC-genetrack 3.0.0, EGC-chexmix 1.0, samtools, bedtools)\n# pull once: apptainer pull peak_calling_toolkit_1.0.sif ${pctImg}\n\n# Stage 2: Direct BAM peak calling (GeneTrack)\napptainer exec ${pctImg} genetrack 12141_filtered.bam -s ${sigma} -e ${exclusion} -F ${filter} -o ${prefix}_peaks.gff\n\n# Stage 3: Bipartite Watson-Crick pairing + BH FDR / -P filtering (CWPair)\napptainer exec ${pctImg} cwpair ${prefix}_peaks.gff -u ${upDist} -d ${downDist} -b ${binSize} -m ${method}${pFlag}${qFlag} -o ${prefix}_cwpair\n\n# Stage 4: Multi-replicate matching & DESeq2 normalization (RepMatch)\napptainer exec ${pctImg} repmatch 12141_cwpair_S.gff 12467_cwpair_S.gff -d ${repDist} -m ${repMethod} -r ${repRequired} --normalization ${repNorm} -o repmatch_out\n\n# Full 1-command automated pipeline across Rep 1 (12141) & Rep 2 (12467)\napptainer exec ${pctImg} egc-genetrack pipeline -o pipeline_out -s ${sigma} -e ${exclusion} -F ${filter} --cwpair-up ${upDist} --cwpair-down ${downDist} --cwpair-method ${method}${pFlag}${maxQvalue < 1 ? ` --cwpair-max-qvalue ${maxQvalue}` : ''} --repmatch-distance ${repDist} --repmatch-method ${repMethod} --repmatch-replicates ${repRequired} --repmatch-normalization ${repNorm} 12141_filtered.bam 12467_filtered.bam`;
  }, [activeLocus.id, sigma, exclusion, filter, upDist, downDist, binSize, method, pairFilter, maxQvalue, repDist, repMethod, repRequired, repNorm]);

  const downloads = useMemo(() => {
    const list = [
      {
        label: 'GeneTrack Peaks (.gff)',
        filename: `${activeLocus.id}_genetrack_s${sigma}_e${exclusion}_F${filter}.gff`,
        getContent: () => toGenetrackGff(gtResult.allPeaks),
      },
      {
        label: 'CWPair Pairs (.txt)',
        filename: `${activeLocus.id}_cwpair_${method}_D.txt`,
        getContent: () => toCwpairDetailedTxt(cwResult.pairs),
      },
      {
        label: 'CWPair Midpoints (.gff)',
        filename: `${activeLocus.id}_cwpair_${method}_S.gff`,
        getContent: () => toCwpairSimpleGff(cwResult.pairs),
      },
      {
        label: 'CWPair Orphans (.txt)',
        filename: `${activeLocus.id}_cwpair_${method}_O.txt`,
        getContent: () => toCwpairOrphansTxt(cwResult.orphans),
      },
    ];
    if (stage === 4) {
      list.push(
        {
          label: 'RepMatch Summary (.gff)',
          filename: `repmatch_${builtInLocus.id}_d${repDist}_${repNorm}.gff`,
          getContent: () => toRepMatchSummaryGff(repMatchResult.groups),
        },
        {
          label: 'RepMatch Detail (.txt)',
          filename: `repmatch_${builtInLocus.id}_d${repDist}_${repNorm}.txt`,
          getContent: () => toRepMatchDetailTxt(repMatchResult.groups),
        }
      );
    }
    return list;
  }, [activeLocus.id, builtInLocus.id, sigma, exclusion, filter, method, gtResult, cwResult, stage, repDist, repNorm, repMatchResult]);

  const xTicks = useMemo(() => {
    const out = [];
    const firstTick = Math.ceil(activeLocus.start / 150) * 150;
    for (let pos = firstTick; pos <= activeLocus.end; pos += 150) {
      out.push({ pos, offset: pos - activeLocus.start });
    }
    return out;
  }, [activeLocus]);

  const rmXTicks = useMemo(() => {
    const out = [];
    const step = Math.max(100, Math.round(rmView.span / 5 / 50) * 50 || 150);
    const firstTick = Math.ceil(rmView.start / step) * step;
    for (let pos = firstTick; pos <= rmView.end; pos += step) out.push(pos);
    return out;
  }, [rmView]);

  const maxScorePeak = useMemo(() => {
    let m = 0;
    gtResult.allPeaks.forEach((p) => {
      if (p.score > m) m = p.score;
    });
    return m;
  }, [gtResult]);

  // Histogram bars (Stage 3)
  const histData = cwResult.finalHistogram;
  const maxHistCount = useMemo(() => {
    let m = 1;
    for (let i = 0; i < histData.length; i += 1) {
      if (histData[i].count > m) m = histData[i].count;
    }
    return m;
  }, [histData]);

  const hPlotW = HIST_W - H_PAD_L - H_PAD_R;
  const hPlotH = HIST_H - H_PAD_T - H_PAD_B;
  const hXOf = (distVal) =>
    H_PAD_L + ((distVal - -upDist) / Math.max(1, downDist + upDist)) * hPlotW;
  const rawHoverTotal = hoverIdx !== null ? activeLocus.rep1Fwd[hoverIdx] + activeLocus.rep1Rev[hoverIdx] : 0;

  // Render RepMatch max values for upper/lower track heights
  const rmMax1 = useMemo(() => {
    let m = 5;
    if (rmView.isPeakOnly) {
      rmView.pChrom1.forEach((p) => { if (p.value > m) m = p.value; });
      return m;
    }
    builtInLocus.rep1Fwd.forEach((v) => { if (v > m) m = v; });
    builtInLocus.rep1Rev.forEach((v) => { if (v > m) m = v; });
    return m;
  }, [rmView, builtInLocus]);

  const rmMax2 = useMemo(() => {
    let m = 5;
    if (rmView.isPeakOnly) {
      rmView.pChrom2.forEach((p) => { if (p.value > m) m = p.value; });
      return m;
    }
    builtInLocus.rep2Fwd.forEach((v) => { if (v > m) m = v; });
    builtInLocus.rep2Rev.forEach((v) => { if (v > m) m = v; });
    return m;
  }, [rmView, builtInLocus]);

  const histTicks = useMemo(() => computeHistTicks(upDist, downDist), [upDist, downDist]);

  return (
    <LabShell
      title="EGC-genetrack: 4-Stage Peak Calling, Pairing & RepMatch"
      subtitle={`Real YEP Reb1 ChIP-exo BAMs (12141 ${(REAL_YEP_META.rep1TotalTags / 1e6).toFixed(2)}M · 12467 ${(REAL_YEP_META.rep2TotalTags / 1e6).toFixed(2)}M) — ${
        stage === 4
          ? (isCustomRepMode ? `Uploaded "${customRep1.fileName}" vs "${customRep2.fileName}"` : builtInLocus.title)
          : activeLocus.title
      }`}
      datasetLabel={
        stage === 4 && isCustomRepMode
          ? `RepMatch (${rmView.chrom}, ${repMatchResult.stats.matchedCount} matched)`
          : `${activeLocus.chrom}:${activeLocus.start.toLocaleString('en-US')}–${activeLocus.end.toLocaleString('en-US')}`
      }
      hypothesisPrompt="Step forward through each live stage: inspect raw 5' tags, call strand summits with live -s/-e/-F controls, filter C–W borders with --max-qvalue and -P, and match consensus peaks across replicates with RepMatch."
      downloads={downloads}
      cliCommand={cliCommand}
      cliLabel="Reproducibility CLI (EGC-genetrack)"
      uploadConfig={uploadConfig}
    >
      {/* Top 4-Stage Stepper + Locus Selector */}
      <div className={styles.compactToolbar}>
        <div className={styles.stepperGroup} role="tablist" aria-label="EGC-genetrack 4-stage pipeline">
          {[
            { num: 1, label: '1. Raw Reads' },
            { num: 2, label: '2. GeneTrack Calling' },
            { num: 3, label: '3. CWPair Pairing' },
            { num: 4, label: '4. RepMatch Replicates' },
          ].map((s) => (
            <button
              key={s.num}
              type="button"
              role="tab"
              aria-selected={stage === s.num}
              className={`${styles.stepBtn} ${
                stage === s.num ? styles.stepBtnActive : stage > s.num ? styles.stepBtnDone : ''
              }`}
              onClick={() => setStage(s.num)}
            >
              <span>{s.label}</span>
            </button>
          ))}
        </div>

        <div className={styles.toolGroup}>
          <select
            className={styles.selectInput}
            aria-label="Select genomic locus"
            value={locusId}
            onChange={(e) => {
              setLocusId(e.target.value);
              setCustomSingle(null);
            }}
          >
            {LOCUS_ORDER.map((id) => (
              <option key={id} value={id}>
                {REAL_YEP_LOCI[id].title}
              </option>
            ))}
          </select>
          <button type="button" className={styles.toolBtn} onClick={handleReset}>
            Reset
          </button>
        </div>
      </div>

      {/* Stage 1: Raw Reads ONLY (NO sliders shown) */}
      {stage === 1 ? (
        <div className={styles.stageActionBar}>
          <div className={styles.stageSummaryText}>
            <strong>Stage 1 — Raw Read 1 5&apos; Tags:</strong> Showing unsmoothed Watson (<code>+</code>, {activeLocus.rep1Fwd.reduce((a, b) => a + b, 0).toLocaleString('en-US')} tags) and Crick (<code>-</code>, {activeLocus.rep1Rev.reduce((a, b) => a + b, 0).toLocaleString('en-US')} tags) exonuclease borders
            {customSingle?.autoWindowed ? ` (auto-windowed from ${customSingle.originalSpan.toLocaleString('en-US')} bp)` : ''}. Launch Gaussian peak calling next to tune <code>-s</code>, <code>-e</code>, and <code>-F</code> live.
          </div>
          <button type="button" className={styles.primaryActionBtn} onClick={() => setStage(2)}>
            <span>Run GeneTrack Calling</span>
            <span aria-hidden="true">→</span>
          </button>
        </div>
      ) : null}

      {/* Stage 2: Live GeneTrack Calling (-s, -e, -F ONLY) */}
      {stage === 2 ? (
        <>
          <div className={styles.stageActionBar}>
            <div className={styles.stageSummaryText}>
              <strong>Stage 2 — Live GeneTrack Calling:</strong> Adjust Gaussian width (<code>-s</code>), exclusion zone (<code>-e</code>), and read floor (<code>-F</code>) below — curves and called summits update immediately.
            </div>
            <div className={styles.toolGroup}>
              <button type="button" className={styles.toolBtn} onClick={() => setStage(1)}>
                ← Raw Reads
              </button>
              <button type="button" className={styles.primaryActionBtn} onClick={() => setStage(3)}>
                <span>Run CWPair Peak-Pairing</span>
                <span aria-hidden="true">→</span>
              </button>
            </div>
          </div>

          <div className={styles.kpiGrid}>
            <div className={styles.kpiCard}>
              <div className={styles.kpiLabel}>Watson Peaks (+)</div>
              <div className={styles.kpiValue} style={{ color: 'var(--wb-fwd)' }}>
                {gtResult.watsonPeaks.length}
              </div>
            </div>
            <div className={styles.kpiCard}>
              <div className={styles.kpiLabel}>Crick Peaks (-)</div>
              <div className={styles.kpiValue} style={{ color: 'var(--wb-rev)' }}>
                {gtResult.crickPeaks.length}
              </div>
            </div>
            <div className={styles.kpiCard}>
              <div className={styles.kpiLabel}>Total Strand Calls</div>
              <div className={styles.kpiValue}>{gtResult.allPeaks.length}</div>
            </div>
            <div className={styles.kpiCard}>
              <div className={styles.kpiLabel}>Top Peak Score</div>
              <div className={styles.kpiValue}>{maxScorePeak} tags</div>
            </div>
          </div>

          <div className={styles.controlsGridThreeCol}>
            <div className={styles.controlItem}>
              <div className={styles.controlHeader}>
                <span>Gaussian Sigma (-s)</span>
                <span className={styles.controlVal}>{sigma} bp</span>
              </div>
              <input
                type="range"
                min="1"
                max="15"
                step="1"
                value={sigma}
                onChange={(e) => setSigma(Number(e.target.value))}
                className={styles.rangeInput}
              />
            </div>

            <div className={styles.controlItem}>
              <div className={styles.controlHeader}>
                <span>Exclusion Zone (-e)</span>
                <span className={styles.controlVal}>{exclusion} bp</span>
              </div>
              <input
                type="range"
                min="6"
                max="45"
                step="1"
                value={exclusion}
                onChange={(e) => setExclusion(Number(e.target.value))}
                className={styles.rangeInput}
              />
            </div>

            <div className={styles.controlItem}>
              <div className={styles.controlHeader}>
                <span>Min Tag Filter (-F)</span>
                <span className={styles.controlVal}>&gt; {filter}</span>
              </div>
              <input
                type="range"
                min="0"
                max="40"
                step="1"
                value={filter}
                onChange={(e) => setFilter(Number(e.target.value))}
                className={styles.rangeInput}
              />
            </div>
          </div>
        </>
      ) : null}

      {/* Stage 3: Live CWPair Pairing (-m, -u/-d, --max-qvalue, -P ONLY) */}
      {stage === 3 ? (
        <>
          <div className={styles.stageActionBar}>
            <div className={styles.stageSummaryText}>
              <strong>Stage 3 — Live CWPair Pairing:</strong> Solid teal marks <strong>kept pairs</strong>; muted dashed bridges mark pairs dropped by <code>--max-qvalue</code> or <code>-P</code>. Vary thresholds below to inspect filtering live before RepMatch.
            </div>
            <div className={styles.toolGroup}>
              <button type="button" className={styles.toolBtn} onClick={() => setStage(2)}>
                ← Adjust GeneTrack (-s/-e/-F)
              </button>
              <button type="button" className={styles.primaryActionBtn} onClick={() => setStage(4)}>
                <span>Run RepMatch (Replicates)</span>
                <span aria-hidden="true">→</span>
              </button>
            </div>
          </div>

          <div className={styles.kpiGrid}>
            <div className={styles.kpiCard}>
              <div className={styles.kpiLabel}>Kept Pairs (of Raw)</div>
              <div className={styles.kpiValue} style={{ color: 'var(--wb-pair)' }}>
                {cwResult.stats.pairCount} / {cwResult.rawPairCount}
              </div>
            </div>
            <div className={styles.kpiCard}>
              <div className={styles.kpiLabel}>Filtered Out (q / -P)</div>
              <div className={styles.kpiValue}>
                {cwResult.filteredCount}
              </div>
            </div>
            <div className={styles.kpiCard}>
              <div className={styles.kpiLabel}>Modal C–W Spacing</div>
              <div className={styles.kpiValue}>{Math.round(cwResult.modeDistance)} bp</div>
            </div>
            <div className={styles.kpiCard}>
              <div className={styles.kpiLabel}>Unpaired Orphans</div>
              <div className={styles.kpiValue}>{cwResult.stats.orphanCount}</div>
            </div>
          </div>

          <div className={styles.controlsGridThreeCol}>
            <div className={styles.controlItem}>
              <div className={styles.controlHeader}>
                <span>Pairing Method (-m)</span>
                <span className={styles.controlVal}>{method}</span>
              </div>
              <select
                value={method}
                onChange={(e) => setMethod(e.target.value)}
                className={styles.selectInput}
              >
                <option value="optimal">optimal (bipartite min-cost)</option>
                <option value="mode">mode (greedy modal distance)</option>
                <option value="closest">closest (nearest C-W)</option>
                <option value="largest">largest (highest tag sum)</option>
              </select>
            </div>

            <div className={styles.controlItem}>
              <div className={styles.controlHeader}>
                <span>C–W Window (-u / -d)</span>
                <span className={styles.controlVal}>
                  {upDist > 0 ? `-${upDist}` : '0'}..+{downDist} bp
                </span>
              </div>
              <div style={{ display: 'flex', gap: '0.4rem' }}>
                <input
                  type="range"
                  min="0"
                  max="80"
                  step="5"
                  value={upDist}
                  onChange={(e) => setUpDist(Number(e.target.value))}
                  className={styles.rangeInput}
                  aria-label="Upstream distance -u"
                />
                <input
                  type="range"
                  min="20"
                  max="140"
                  step="5"
                  value={downDist}
                  onChange={(e) => setDownDist(Number(e.target.value))}
                  className={styles.rangeInput}
                  aria-label="Downstream distance -d"
                />
              </div>
            </div>

            <div className={styles.controlItem}>
              <div className={styles.controlHeader}>
                <span>BH FDR (--max-qvalue)</span>
                <span className={styles.controlVal}>
                  {maxQvalue >= 1 ? 'off' : `q ≤ ${maxQvalue}`}
                </span>
              </div>
              <select
                value={String(maxQvalue)}
                onChange={(e) => setMaxQvalue(Number(e.target.value))}
                className={styles.selectInput}
                aria-label="BH FDR max q-value"
              >
                <option value="1">No q-cutoff (off)</option>
                <option value="0.2">q ≤ 0.20</option>
                <option value="0.05">q ≤ 0.05</option>
                <option value="0.01">q ≤ 0.01</option>
                <option value="1e-10">q ≤ 1e-10</option>
                <option value="1e-30">q ≤ 1e-30</option>
              </select>
            </div>

            <div className={styles.controlItem}>
              <div className={styles.controlHeader}>
                <span>Min Pair Score (-P)</span>
                <span className={styles.controlVal}>{pairFilter === 0 ? 'off (0)' : `> ${pairFilter}`}</span>
              </div>
              <input
                type="range"
                min="0"
                max="160"
                step="5"
                value={pairFilter}
                onChange={(e) => setPairFilter(Number(e.target.value))}
                className={styles.rangeInput}
                aria-label="Minimum pair score -P"
              />
            </div>
          </div>
        </>
      ) : null}

      {/* Main Signal Plot for Stages 1–3 */}
      {stage < 4 ? (
        <div className={styles.plotCard}>
          <div className={styles.plotCardHeader}>
            <span className={styles.plotTitle}>
              {stage === 1
                ? `Raw Read 1 5' Exonuclease Tags (${activeLocus.chrom}:${activeLocus.start.toLocaleString('en-US')}–${activeLocus.end.toLocaleString('en-US')})`
                : stage === 2
                  ? `Gaussian Envelope (σ=${sigma} bp) & Strand Peak Summits`
                  : `Paired W–C Binding Midpoints & Post-Pairing Filtering (-m ${method})`}
            </span>
            <div className={styles.legendRow}>
              <span className={styles.legendSwatch}>
                <span className={styles.swatchBox} style={{ background: 'var(--wb-fwd)' }} />
                <span>Watson (+)</span>
              </span>
              <span className={styles.legendSwatch}>
                <span className={styles.swatchBox} style={{ background: 'var(--wb-rev)' }} />
                <span>Crick (-)</span>
              </span>
              {stage >= 3 ? (
                <>
                  <span className={styles.legendSwatch}>
                    <span className={styles.swatchBox} style={{ background: 'var(--wb-pair)' }} />
                    <span>Kept Pair</span>
                  </span>
                  <span className={styles.legendSwatch}>
                    <span className={styles.swatchBox} style={{ background: '#64748b' }} />
                    <span>Filtered-Out Pair</span>
                  </span>
                  <span className={styles.legendSwatch}>
                    <span className={styles.swatchBox} style={{ background: '#f59e0b' }} />
                    <span>Orphan</span>
                  </span>
                </>
              ) : null}
            </div>
          </div>

          <svg
            viewBox={`0 0 ${SVG_W} ${svgH}`}
            className={styles.svgResponsive}
            onMouseMove={handleSvgMouseMove}
            onMouseLeave={() => setHoverIdx(null)}
            role="img"
            aria-label="YEP Reb1 ChIP-exo peak calling plot"
          >
            <line
              x1={PAD_L}
              y1={ZERO_Y}
              x2={SVG_W - PAD_R}
              y2={ZERO_Y}
              stroke="var(--wb-border)"
              strokeWidth="1.2"
            />

            <text x={PAD_L - 8} y={PAD_T + 18} textAnchor="end" fontSize="10" fill="var(--wb-fwd)">
              +{maxRaw}
            </text>
            <text x={PAD_L - 8} y={ZERO_Y + 3} textAnchor="end" fontSize="10" fill="var(--wb-text-muted)">
              0
            </text>
            <text x={PAD_L - 8} y={ZERO_Y + STRAND_H} textAnchor="end" fontSize="10" fill="var(--wb-rev)">
              -{maxRaw}
            </text>

            {xTicks.map((t) => {
              const x = xOf(t.offset);
              return (
                <g key={t.pos}>
                  <line
                    x1={x}
                    y1={PAD_T}
                    x2={x}
                    y2={annoY - 4}
                    stroke="var(--wb-grid-line)"
                    strokeDasharray="3 3"
                  />
                  <text
                    x={x}
                    y={svgH - 8}
                    textAnchor="middle"
                    fontSize="10"
                    fill="var(--wb-text-muted)"
                  >
                    {t.pos.toLocaleString('en-US')}
                  </text>
                </g>
              );
            })}

            {activeLocus.rep1Fwd.map((v, i) => {
              if (v <= 0) return null;
              return (
                <line
                  key={`f-${i}`}
                  x1={xOf(i)}
                  y1={ZERO_Y}
                  x2={xOf(i)}
                  y2={yUp(v)}
                  stroke="var(--wb-fwd)"
                  strokeWidth={nBp > 800 ? 1.3 : 1.5}
                  opacity={stage === 1 ? 0.88 : 0.35}
                />
              );
            })}
            {activeLocus.rep1Rev.map((v, i) => {
              if (v <= 0) return null;
              return (
                <line
                  key={`r-${i}`}
                  x1={xOf(i)}
                  y1={ZERO_Y}
                  x2={xOf(i)}
                  y2={yDown(v)}
                  stroke="var(--wb-rev)"
                  strokeWidth={nBp > 800 ? 1.3 : 1.5}
                  opacity={stage === 1 ? 0.88 : 0.35}
                />
              );
            })}

            {stage >= 2 ? (
              <>
                <path
                  d={fwdCurvePath}
                  fill="none"
                  stroke="var(--wb-fwd)"
                  strokeWidth="2.1"
                  strokeLinejoin="round"
                />
                <path
                  d={revCurvePath}
                  fill="none"
                  stroke="var(--wb-rev)"
                  strokeWidth="2.1"
                  strokeLinejoin="round"
                />

                {/* Stage 2: all GeneTrack summits crisp + collision-packed labels. Stage 3: kept summits crisp + collision-packed, unpaired/filtered ghosts at opacity 0.10 */}
                {(() => {
                  const wItems = [];
                  const wElements = gtResult.watsonPeaks.map((pk) => {
                    const x = xOf(pk.offset);
                    const y = Math.max(PAD_T + 8, yUp(pk.smoothedHeight * smoothedScale) - 4);
                    const isKeptInStage3 = stage === 2 || pairedPeakIds.has(pk.id);
                    if (isKeptInStage3 && (stage === 3 || pk.score >= 12)) {
                      wItems.push({ key: `wl-${pk.id}`, x, text: `W(${pk.score})`, priority: -pk.score });
                    }
                    if (!isKeptInStage3) {
                      return (
                        <polygon
                          key={pk.id}
                          points={`${x},${y} ${x - 3.5},${y - 5.5} ${x + 3.5},${y - 5.5}`}
                          fill="var(--wb-fwd)"
                          opacity="0.10"
                        />
                      );
                    }
                    return (
                      <g key={pk.id}>
                        <line x1={x} y1={ZERO_Y} x2={x} y2={y + 5} stroke="var(--wb-fwd)" strokeWidth="1.1" strokeDasharray="2 2" />
                        <polygon points={`${x},${y} ${x - 4.5},${y - 7} ${x + 4.5},${y - 7}`} fill="var(--wb-fwd)" />
                      </g>
                    );
                  });

                  const cItems = [];
                  const cElements = gtResult.crickPeaks.map((pk) => {
                    const x = xOf(pk.offset);
                    const y = Math.min(ZERO_Y + STRAND_H - 4, yDown(pk.smoothedHeight * smoothedScale) + 4);
                    const isKeptInStage3 = stage === 2 || pairedPeakIds.has(pk.id);
                    if (isKeptInStage3 && (stage === 3 || pk.score >= 12)) {
                      cItems.push({ key: `cl-${pk.id}`, x, text: `C(${pk.score})`, priority: -pk.score });
                    }
                    if (!isKeptInStage3) {
                      return (
                        <polygon
                          key={pk.id}
                          points={`${x},${y} ${x - 3.5},${y + 5.5} ${x + 3.5},${y + 5.5}`}
                          fill="var(--wb-rev)"
                          opacity="0.10"
                        />
                      );
                    }
                    return (
                      <g key={pk.id}>
                        <line x1={x} y1={ZERO_Y} x2={x} y2={y - 5} stroke="var(--wb-rev)" strokeWidth="1.1" strokeDasharray="2 2" />
                        <polygon points={`${x},${y} ${x - 4.5},${y + 7} ${x + 4.5},${y + 7}`} fill="var(--wb-rev)" />
                      </g>
                    );
                  });

                  const wLabels = packSvgLabels(wItems, 14, 25);
                  const cLabels = packSvgLabels(cItems, 224, 236);

                  return (
                    <>
                      {wElements}
                      {cElements}
                      {wLabels.map((lbl) => (
                        <text key={lbl.key} x={lbl.drawX} y={lbl.y} textAnchor="middle" fontSize="9.2" fontWeight="700" fill="var(--wb-fwd)">
                          {lbl.text}
                        </text>
                      ))}
                      {cLabels.map((lbl) => (
                        <text key={lbl.key} x={lbl.drawX} y={lbl.y} textAnchor="middle" fontSize="9.2" fontWeight="700" fill="var(--wb-rev)">
                          {lbl.text}
                        </text>
                      ))}
                    </>
                  );
                })()}
              </>
            ) : null}

            {/* Dedicated CWPair Calls Lane (Stage 3 ONLY: y=244..336 completely below Crick track!) */}
            {stage === 3 ? (
              <>
                <rect
                  x={PAD_L}
                  y={PAIR_LANE_Y}
                  width={PLOT_W}
                  height={PAIR_LANE_H}
                  rx="4"
                  fill="var(--wb-surface)"
                  stroke="var(--wb-border-subtle)"
                />
                <text x={PAD_L - 8} y={PAIR_LANE_Y + 34} textAnchor="end" fontSize="9.5" fontWeight="700" fill="var(--wb-pair)">
                  CWPair
                </text>
                <text x={PAD_L - 8} y={PAIR_LANE_Y + 46} textAnchor="end" fontSize="8.5" fill="var(--wb-text-muted)">
                  calls
                </text>

                {(() => {
                  const pillItems = cwResult.pairs.map((pair) => ({
                    key: `pill-${pair.id}`,
                    x: xOf(pair.offsetMidpoint),
                    text: `${pair.cwDistance}bp`,
                    priority: -pair.pairScore,
                    pair,
                  }));
                  const placedPills = packSvgLabels(pillItems, 274, 292, { charPx: 5.8, padPx: 12 });

                  return (
                    <>
                      {/* Kept Pairs at y = 264 + faint vertical midpoint guides up to ZERO_Y */}
                      {cwResult.pairs.map((pair) => {
                        const wx = xOf(pair.watson.offset);
                        const cx = xOf(pair.crick.offset);
                        const mx = xOf(pair.offsetMidpoint);
                        return (
                          <g key={pair.id}>
                            <line
                              x1={mx}
                              y1={ZERO_Y}
                              x2={mx}
                              y2={264}
                              stroke="var(--wb-pair)"
                              strokeWidth="1.1"
                              strokeDasharray="2 3"
                              opacity="0.22"
                            />
                            <line x1={wx} y1={264} x2={cx} y2={264} stroke="var(--wb-pair)" strokeWidth="2.4" />
                            <circle cx={mx} cy={264} r="4.5" fill="var(--wb-pair)" stroke="var(--wb-bg)" strokeWidth="1.4">
                              <title>{`Kept Pair: mid=${pair.midpoint}, cw=${pair.cwDistance}bp, sum=${pair.pairScore}, q=${pair.qValue.toExponential(2)}`}</title>
                            </circle>
                          </g>
                        );
                      })}

                      {/* 2-row collision-packed C-W distance pill badges strictly inside CWPair lane */}
                      {placedPills.map((pl) => (
                        <g key={pl.key}>
                          <rect
                            x={pl.drawX - pl.width / 2}
                            y={pl.y}
                            width={pl.width}
                            height="14"
                            rx="3"
                            fill="var(--wb-bg)"
                            stroke="var(--wb-pair)"
                            strokeWidth="0.9"
                          />
                          <text x={pl.drawX} y={pl.y + 10.2} textAnchor="middle" fontSize="8.8" fontWeight="700" fill="var(--wb-pair)">
                            {pl.text}
                          </text>
                        </g>
                      ))}

                      {/* Bottom sub-row y = 318: Filtered-out pairs & unmatched orphans */}
                      {cwResult.filteredPairs.map((fp) => {
                        const wx = xOf(fp.watson.offset);
                        const cx = xOf(fp.crick.offset);
                        const mx = xOf(fp.offsetMidpoint);
                        return (
                          <g key={`filt-${fp.id}`} opacity="0.48">
                            <line
                              x1={wx}
                              y1={318}
                              x2={cx}
                              y2={318}
                              stroke="#64748b"
                              strokeWidth="1.2"
                              strokeDasharray="3 3"
                            />
                            <circle cx={mx} cy={318} r="3.2" fill="var(--wb-bg)" stroke="#64748b" strokeWidth="1.2">
                              <title>{`Filtered (${fp.filterReason}): sum=${fp.pairScore}, q=${fp.qValue.toExponential(2)}`}</title>
                            </circle>
                          </g>
                        );
                      })}

                      {cwResult.orphans.map((o) => {
                        const ox = xOf(o.offset);
                        return (
                          <g key={`orp-${o.id}`} opacity="0.82">
                            <line x1={ox - 2.6} y1={318 - 2.6} x2={ox + 2.6} y2={318 + 2.6} stroke="#f59e0b" strokeWidth="1.4" />
                            <line x1={ox - 2.6} y1={318 + 2.6} x2={ox + 2.6} y2={318 - 2.6} stroke="#f59e0b" strokeWidth="1.4" />
                            <title>{`Orphan ${o.strand} at ${o.pos} (${o.score} tags · ${o.reason})`}</title>
                          </g>
                        );
                      })}
                    </>
                  );
                })()}
              </>
            ) : null}

            {/* Genomic Feature Track (collision-packed Reb1 & TSS labels across 2 clean sub-rows) */}
            <rect
              x={PAD_L}
              y={annoY}
              width={PLOT_W}
              height={annoH}
              rx="4"
              fill="var(--wb-surface)"
              stroke="var(--wb-border-subtle)"
            />
            <text x={PAD_L - 8} y={annoY + 26} textAnchor="end" fontSize="9.5" fontWeight="700" fill="var(--wb-text-muted)">
              Features
            </text>

            {(() => {
              const featLabelItems = [];
              primaryMotifs.forEach((m) => {
                if (m.seq.includes('GGGTA')) {
                  featLabelItems.push({
                    key: `fl-m-${m.center}`,
                    x: xOf(m.center - activeLocus.start),
                    text: `Reb1 (${m.strand}) ${m.seq}`,
                    fill: 'var(--wb-text)',
                    priority: -m.score,
                  });
                }
              });
              activeLocus.tsss.forEach((tss) => {
                featLabelItems.push({
                  key: `fl-t-${tss.pos}`,
                  x: xOf(tss.pos - activeLocus.start),
                  text: `TSS (${tss.strand})`,
                  fill: '#ea580c',
                  priority: -tss.score,
                });
              });
              const packedFeats = packSvgLabels(featLabelItems, annoY + 29, annoY + 42);

              return (
                <>
                  {primaryMotifs.map((m) => {
                    const mx = xOf(m.center - activeLocus.start);
                    const mw = Math.max(8, ((m.end - m.start + 1) / nBp) * PLOT_W);
                    const isReb1 = m.seq.includes('GGGTA');
                    return (
                      <rect
                        key={`motif-${m.center}`}
                        x={mx - mw / 2}
                        y={annoY + 6}
                        width={mw}
                        height="10"
                        rx="2"
                        fill={isReb1 ? '#0e7490' : '#94a3b8'}
                        opacity={isReb1 ? 0.92 : 0.65}
                      />
                    );
                  })}

                  {activeLocus.tsss.map((tss) => {
                    const tx = xOf(tss.pos - activeLocus.start);
                    const dir = tss.strand === '+' ? 16 : -16;
                    return (
                      <g key={`tss-${tss.pos}`}>
                        <line x1={tx} y1={annoY + 4} x2={tx} y2={annoY + 17} stroke="#ea580c" strokeWidth="2" />
                        <line x1={tx} y1={annoY + 4} x2={tx + dir} y2={annoY + 4} stroke="#ea580c" strokeWidth="2" />
                      </g>
                    );
                  })}

                  {packedFeats.map((fl) => (
                    <text key={fl.key} x={fl.drawX} y={fl.y} textAnchor="middle" fontSize="8.6" fontWeight="700" fill={fl.fill}>
                      {fl.text}
                    </text>
                  ))}
                </>
              );
            })()}

            {hoverIdx !== null ? (
              <line x1={xOf(hoverIdx)} y1={PAD_T} x2={xOf(hoverIdx)} y2={annoY + annoH} stroke="var(--wb-primary)" strokeWidth="1.1" strokeDasharray="3 2" />
            ) : null}
          </svg>

          <div className={styles.hoverStatus}>
            {hoverIdx !== null ? (
              <>
                <span>
                  Position: <strong>{activeLocus.chrom}:{(activeLocus.start + hoverIdx).toLocaleString('en-US')}</strong>
                </span>
                <span>
                  5&apos; F: <strong style={{ color: 'var(--wb-fwd)' }}>{activeLocus.rep1Fwd[hoverIdx]}</strong> · R:{' '}
                  <strong style={{ color: 'var(--wb-rev)' }}>{activeLocus.rep1Rev[hoverIdx]}</strong> · Total: <strong>{rawHoverTotal}</strong>
                </span>
              </>
            ) : (
              <span>Hover over any base position to inspect exact 1-bp tag counts.</span>
            )}
          </div>
        </div>
      ) : null}

      {/* Stage 3 Bottom: C-W Histogram + Kept & Filtered Pair Table */}
      {stage === 3 ? (
        <div className={styles.splitRow}>
          <div className={styles.plotCard} style={{ marginBottom: 0 }}>
            <div className={styles.plotCardHeader}>
              <span className={styles.plotTitle}>
                C–W Distance Histogram (mode = {Math.round(cwResult.modeDistance)} bp)
              </span>
              <select
                value={binSize}
                onChange={(e) => setBinSize(Number(e.target.value))}
                className={styles.selectInput}
                aria-label="Histogram bin size"
              >
                <option value={1}>Bin 1 bp</option>
                <option value={5}>Bin 5 bp</option>
                <option value={10}>Bin 10 bp</option>
              </select>
            </div>
            <svg viewBox={`0 0 ${HIST_W} ${HIST_H}`} className={styles.svgResponsive}>
              <line x1={H_PAD_L} y1={H_PAD_T + hPlotH} x2={HIST_W - H_PAD_R} y2={H_PAD_T + hPlotH} stroke="var(--wb-border)" />
              {histTicks.map((tick) => {
                const tx = hXOf(tick);
                return (
                  <g key={tick}>
                    <line x1={tx} y1={H_PAD_T} x2={tx} y2={H_PAD_T + hPlotH} stroke={tick === 0 ? 'var(--wb-border)' : 'var(--wb-grid-line)'} strokeDasharray="2 2" />
                    <text x={tx} y={HIST_H - 10} textAnchor="middle" fontSize="10" fill="var(--wb-text-muted)">
                      {tick}
                    </text>
                  </g>
                );
              })}
              <line x1={hXOf(cwResult.modeDistance)} y1={H_PAD_T} x2={hXOf(cwResult.modeDistance)} y2={H_PAD_T + hPlotH} stroke="var(--wb-pair)" strokeWidth="1.5" strokeDasharray="4 2" />
              {histData.map((b) => {
                if (b.count === 0) return null;
                const bx1 = hXOf(b.binStart);
                const bx2 = hXOf(b.binEnd + 1);
                const bw = Math.max(2.5, bx2 - bx1);
                const bh = (b.count / maxHistCount) * hPlotH;
                return (
                  <rect key={b.binStart} x={bx1} y={H_PAD_T + hPlotH - bh} width={bw} height={bh} fill="var(--wb-pair)" opacity="0.86">
                    <title>{`C-W=${b.label} bp: ${b.count} pairs`}</title>
                  </rect>
                );
              })}
            </svg>
          </div>

          <div className={styles.plotCard} style={{ marginBottom: 0 }}>
            <div className={styles.plotCardHeader}>
              <span className={styles.plotTitle}>CWPair Midpoints ({cwResult.pairs.length} kept)</span>
              <label className={styles.checkboxLabel} style={{ fontSize: '0.74rem' }}>
                <input
                  type="checkbox"
                  checked={showFilteredRows}
                  onChange={(e) => setShowFilteredRows(e.target.checked)}
                />
                <span>Show Filtered ({cwResult.filteredPairs.length})</span>
              </label>
            </div>
            <div className={styles.compactTableWrap} style={{ maxHeight: '215px', overflowY: 'auto' }}>
              <table className={styles.compactTable}>
                <thead>
                  <tr>
                    <th>Midpoint</th>
                    <th>W / C</th>
                    <th>C–W</th>
                    <th>Sum</th>
                    <th>q-val</th>
                    <th>Status</th>
                  </tr>
                </thead>
                <tbody>
                  {cwResult.pairs.map((p) => (
                    <tr key={p.id}>
                      <td><code>{p.midpoint.toLocaleString('en-US')}</code></td>
                      <td>
                        <span style={{ color: 'var(--wb-fwd)' }}>{p.watson.score}</span> /{' '}
                        <span style={{ color: 'var(--wb-rev)' }}>{p.crick.score}</span>
                      </td>
                      <td><strong>{p.cwDistance} bp</strong></td>
                      <td>{p.pairScore}</td>
                      <td><code>{p.qValue < 1e-4 ? p.qValue.toExponential(1) : p.qValue.toFixed(3)}</code></td>
                      <td><span className={styles.badgeKept}>Kept</span></td>
                    </tr>
                  ))}
                  {showFilteredRows
                    ? cwResult.filteredPairs.map((fp) => (
                        <tr key={`row-filt-${fp.id}`} className={styles.rowFilteredMuted}>
                          <td><code>{fp.midpoint.toLocaleString('en-US')}</code></td>
                          <td>{fp.watson.score} / {fp.crick.score}</td>
                          <td>{fp.cwDistance} bp</td>
                          <td>{fp.pairScore}</td>
                          <td><code>{fp.qValue < 1e-4 ? fp.qValue.toExponential(1) : fp.qValue.toFixed(3)}</code></td>
                          <td>
                            <span className={styles.badgeFiltered}>
                              {fp.filterReason === 'both' ? 'q & -P' : fp.filterReason === 'pairScore' ? `-P≤${pairFilter}` : 'q-cut'}
                            </span>
                          </td>
                        </tr>
                      ))
                    : null}
                  {cwResult.pairs.length === 0 && (!showFilteredRows || cwResult.filteredPairs.length === 0) ? (
                    <tr>
                      <td colSpan={6} style={{ textAlign: 'center', color: 'var(--wb-text-muted)' }}>
                        No CWPair candidates found within {upDist > 0 ? `-${upDist}` : '0'}..+{downDist} bp.
                      </td>
                    </tr>
                  ) : null}
                </tbody>
              </table>
            </div>
          </div>
        </div>
      ) : null}

      {/* Stage 4: Live RepMatch Replicates */}
      {stage === 4 ? (
        <>
          <div className={styles.stageActionBar}>
            <div className={styles.stageSummaryText}>
              <strong>Stage 4 — Live RepMatch Consensus &amp; Normalization:</strong>{' '}
              {isCustomRepMode
                ? `Matching uploaded "${customRep1.fileName}" vs "${customRep2.fileName}" across ${repMatchResult.stats.rep1Count} + ${repMatchResult.stats.rep2Count} peaks.`
                : `Matching Stage 2/3 CWPair peaks across Rep 1 (12141, 1.27M tags) and Rep 2 (12467, 4.82M tags — 3.79× deeper) and computing DESeq2 / legacy size factors.`}
            </div>
            <button type="button" className={styles.toolBtn} onClick={() => setStage(3)}>
              ← Adjust CWPair
            </button>
          </div>

          <div className={styles.kpiGrid}>
            <div className={styles.kpiCard}>
              <div className={styles.kpiLabel}>Rep 1 Pairs</div>
              <div className={styles.kpiValue}>{repMatchResult.stats.rep1Count}</div>
            </div>
            <div className={styles.kpiCard}>
              <div className={styles.kpiLabel}>Rep 2 Pairs</div>
              <div className={styles.kpiValue}>{repMatchResult.stats.rep2Count}</div>
            </div>
            <div className={styles.kpiCard}>
              <div className={styles.kpiLabel}>Matched Consensus</div>
              <div className={styles.kpiValue} style={{ color: 'var(--wb-pair)' }}>
                {repMatchResult.stats.matchedCount}
              </div>
            </div>
            <div className={styles.kpiCard}>
              <div className={styles.kpiLabel}>Replicate Orphans</div>
              <div className={styles.kpiValue}>{repMatchResult.stats.orphanCount}</div>
            </div>
            <div className={styles.kpiCard}>
              <div className={styles.kpiLabel}>Size Factors (R1 / R2)</div>
              <div className={styles.kpiValue} style={{ fontSize: '0.92rem' }}>
                {repMatchResult.stats.sf1.toFixed(2)}× / {repMatchResult.stats.sf2.toFixed(2)}×
              </div>
            </div>
          </div>

          <div className={styles.controlsGridThreeCol}>
            <div className={styles.controlItem}>
              <div className={styles.controlHeader}>
                <span>Match Distance (-d)</span>
                <span className={styles.controlVal}>{repDist} bp</span>
              </div>
              <input
                type="range"
                min="5"
                max="100"
                step="5"
                value={repDist}
                onChange={(e) => setRepDist(Number(e.target.value))}
                className={styles.rangeInput}
              />
            </div>

            <div className={styles.controlItem}>
              <div className={styles.controlHeader}>
                <span>Match Method (-m)</span>
                <span className={styles.controlVal}>{repMethod}</span>
              </div>
              <select
                value={repMethod}
                onChange={(e) => setRepMethod(e.target.value)}
                className={styles.selectInput}
              >
                <option value="closest">closest (min Δbp)</option>
                <option value="largest">largest (max score)</option>
              </select>
            </div>

            <div className={styles.controlItem}>
              <div className={styles.controlHeader}>
                <span>Required Replicates (-r)</span>
                <span className={styles.controlVal}>-r {repRequired}</span>
              </div>
              <select
                value={String(repRequired)}
                onChange={(e) => setRepRequired(Number(e.target.value))}
                className={styles.selectInput}
              >
                <option value="2">2 — Consensus Both</option>
                <option value="1">1 — Union All</option>
              </select>
            </div>

            <div className={styles.controlItem}>
              <div className={styles.controlHeader}>
                <span>Normalization (--normalization)</span>
                <span className={styles.controlVal}>{repNorm}</span>
              </div>
              <select
                value={repNorm}
                onChange={(e) => setRepNorm(e.target.value)}
                className={styles.selectInput}
              >
                <option value="deseq">deseq (DESeq2 median-of-ratios)</option>
                <option value="legacy">legacy (matched median)</option>
              </select>
            </div>
          </div>

          {/* Dual-Replicate Consensus SVG */}
          <div className={styles.plotCard}>
            <div className={styles.plotCardHeader}>
              <span className={styles.plotTitle}>
                Dual-Replicate Consensus View ({rmView.chrom}:{rmView.start.toLocaleString('en-US')}–{rmView.end.toLocaleString('en-US')})
              </span>
              <div className={styles.legendRow}>
                <span className={styles.legendSwatch}>
                  <span className={styles.swatchBox} style={{ background: 'var(--wb-pair)' }} />
                  <span>Consensus Link (Δbp)</span>
                </span>
                <span className={styles.legendSwatch}>
                  <span className={styles.swatchBox} style={{ background: '#f59e0b' }} />
                  <span>Replicate-Only Orphan</span>
                </span>
              </div>
            </div>

            <svg viewBox={`0 0 ${SVG_W} ${RM_SVG_H}`} className={styles.svgResponsive} role="img" aria-label="RepMatch consensus between Rep 1 and Rep 2">
              <text x={PAD_L - 8} y={RM_R1_BASE - 12} textAnchor="end" fontSize="9.5" fontWeight="700" fill="var(--wb-text)">
                Rep 1
              </text>
              <text x={PAD_L - 8} y={RM_R1_BASE + 2} textAnchor="end" fontSize="8.5" fill="var(--wb-text-muted)">
                (12141)
              </text>
              <line x1={PAD_L} y1={RM_R1_BASE} x2={SVG_W - PAD_R} y2={RM_R1_BASE} stroke="var(--wb-border)" />

              <text x={PAD_L - 8} y={RM_R2_BASE - 12} textAnchor="end" fontSize="9.5" fontWeight="700" fill="var(--wb-text)">
                Rep 2
              </text>
              <text x={PAD_L - 8} y={RM_R2_BASE + 2} textAnchor="end" fontSize="8.5" fill="var(--wb-text-muted)">
                (12467)
              </text>
              <line x1={PAD_L} y1={RM_R2_BASE} x2={SVG_W - PAD_R} y2={RM_R2_BASE} stroke="var(--wb-border)" />

              {rmXTicks.map((pos) => {
                const x = rmXOf(pos);
                return (
                  <g key={pos}>
                    <line x1={x} y1={24} x2={x} y2={RM_ANNO_Y - 6} stroke="var(--wb-grid-line)" strokeDasharray="3 3" />
                    <text x={x} y={RM_SVG_H - 6} textAnchor="middle" fontSize="9.5" fill="var(--wb-text-muted)">
                      {pos.toLocaleString('en-US')}
                    </text>
                  </g>
                );
              })}

              {/* Raw strand profiles or peak impulses */}
              {!rmView.isPeakOnly ? (
                <>
                  {builtInLocus.rep1Fwd.map((v, i) => (v > 0 ? (
                    <line key={`rm1f-${i}`} x1={rmXOf(builtInLocus.start + i)} y1={RM_R1_BASE} x2={rmXOf(builtInLocus.start + i)} y2={RM_R1_BASE - (v / rmMax1) * RM_R1_H} stroke="var(--wb-fwd)" strokeWidth="1.2" opacity="0.55" />
                  ) : null))}
                  {builtInLocus.rep1Rev.map((v, i) => (v > 0 ? (
                    <line key={`rm1r-${i}`} x1={rmXOf(builtInLocus.start + i)} y1={RM_R1_BASE} x2={rmXOf(builtInLocus.start + i)} y2={RM_R1_BASE + (v / rmMax1) * RM_R1_H} stroke="var(--wb-rev)" strokeWidth="1.2" opacity="0.55" />
                  ) : null))}
                  {builtInLocus.rep2Fwd.map((v, i) => (v > 0 ? (
                    <line key={`rm2f-${i}`} x1={rmXOf(builtInLocus.start + i)} y1={RM_R2_BASE} x2={rmXOf(builtInLocus.start + i)} y2={RM_R2_BASE - (v / rmMax2) * RM_R2_H} stroke="var(--wb-fwd)" strokeWidth="1.2" opacity="0.55" />
                  ) : null))}
                  {builtInLocus.rep2Rev.map((v, i) => (v > 0 ? (
                    <line key={`rm2r-${i}`} x1={rmXOf(builtInLocus.start + i)} y1={RM_R2_BASE} x2={rmXOf(builtInLocus.start + i)} y2={RM_R2_BASE + (v / rmMax2) * RM_R2_H} stroke="var(--wb-rev)" strokeWidth="1.2" opacity="0.55" />
                  ) : null))}
                </>
              ) : (
                <>
                  {rmView.pChrom1.map((p, idx) => (
                    <line key={`up1-${idx}`} x1={rmXOf(p.midpoint)} y1={RM_R1_BASE} x2={rmXOf(p.midpoint)} y2={RM_R1_BASE - (p.value / rmMax1) * RM_R1_H} stroke="var(--wb-fwd)" strokeWidth="2.4" />
                  ))}
                  {rmView.pChrom2.map((p, idx) => (
                    <line key={`up2-${idx}`} x1={rmXOf(p.midpoint)} y1={RM_R2_BASE} x2={rmXOf(p.midpoint)} y2={RM_R2_BASE - (p.value / rmMax2) * RM_R2_H} stroke="var(--wb-fwd)" strokeWidth="2.4" />
                  ))}
                </>
              )}

              {/* Consensus links across matched pairs on rmView.chrom (collision-packed Δbp inside gap y=144..176) */}
              {(() => {
                const matchedOnChrom = repMatchResult.groups.filter((g) => g.chrom === rmView.chrom);
                const deltaBadges = packSvgLabels(
                  matchedOnChrom
                    .filter((g) => g.status === 'consensus')
                    .map((g) => ({
                      key: `db-${g.id}`,
                      x: (rmXOf(g.rep1.midpoint) + rmXOf(g.rep2.midpoint)) / 2,
                      text: `Δ${g.deltaBp}bp`,
                      priority: -g.normSum,
                    })),
                  140,
                  158,
                  { charPx: 5.8, padPx: 12 }
                );

                return (
                  <>
                    {matchedOnChrom.map((g) => {
                      if (g.status !== 'consensus') {
                        const ox = rmXOf(g.midpoint);
                        const oy = g.rep1 ? RM_R1_BASE + 36 : RM_R2_BASE - 36;
                        return (
                          <circle key={g.id} cx={ox} cy={oy} r="4" fill="#f59e0b" stroke="var(--wb-bg)" strokeWidth="1.2" />
                        );
                      }
                      const x1 = rmXOf(g.rep1.midpoint);
                      const x2 = rmXOf(g.rep2.midpoint);
                      return (
                        <g key={g.id}>
                          <circle cx={x1} cy={RM_R1_BASE + 40} r="4" fill="var(--wb-pair)" />
                          <circle cx={x2} cy={RM_R2_BASE - 40} r="4" fill="var(--wb-pair)" />
                          <line x1={x1} y1={RM_R1_BASE + 40} x2={x2} y2={RM_R2_BASE - 40} stroke="var(--wb-pair)" strokeWidth="2.2" />
                        </g>
                      );
                    })}
                    {deltaBadges.map((db) => (
                      <g key={db.key}>
                        <rect x={db.drawX - db.width / 2} y={db.y} width={db.width} height="14" rx="3" fill="var(--wb-bg)" stroke="var(--wb-pair)" strokeWidth="1" />
                        <text x={db.drawX} y={db.y + 10.2} textAnchor="middle" fontSize="8.8" fontWeight="700" fill="var(--wb-pair)">
                          {db.text}
                        </text>
                      </g>
                    ))}
                  </>
                );
              })()}

              {/* Unmatched orphans when -r 2 */}
              {repMatchResult.orphans
                .filter((o) => o.chrom === rmView.chrom)
                .map((o, idx) => {
                  const ox = rmXOf(o.midpoint);
                  const oy = o.replicateId === 1 ? RM_R1_BASE + 40 : RM_R2_BASE - 40;
                  return (
                    <g key={`rm-orp-${idx}`}>
                      <line x1={ox - 3.5} y1={oy - 3.5} x2={ox + 3.5} y2={oy + 3.5} stroke="#f59e0b" strokeWidth="1.8" />
                      <line x1={ox - 3.5} y1={oy + 3.5} x2={ox + 3.5} y2={oy - 3.5} stroke="#f59e0b" strokeWidth="1.8" />
                    </g>
                  );
                })}

              {/* Feature track (built-in locus, collision-packed) */}
              {!rmView.isPeakOnly ? (
                <>
                  <rect x={PAD_L} y={RM_ANNO_Y} width={PLOT_W} height="46" rx="4" fill="var(--wb-surface)" stroke="var(--wb-border-subtle)" />
                  <text x={PAD_L - 8} y={RM_ANNO_Y + 26} textAnchor="end" fontSize="9.5" fontWeight="700" fill="var(--wb-text-muted)">
                    Features
                  </text>
                  {(() => {
                    const rmLabels = packSvgLabels(
                      [
                        ...primaryMotifs
                          .filter((m) => m.seq.includes('GGGTA'))
                          .map((m) => ({ key: `rm-flm-${m.center}`, x: rmXOf(m.center), text: `Reb1 (${m.strand})`, fill: 'var(--wb-text)', priority: -m.score })),
                        ...builtInLocus.tsss.map((tss) => ({ key: `rm-flt-${tss.pos}`, x: rmXOf(tss.pos), text: `TSS (${tss.strand})`, fill: '#ea580c', priority: -tss.score })),
                      ],
                      RM_ANNO_Y + 28,
                      RM_ANNO_Y + 40
                    );
                    return (
                      <>
                        {primaryMotifs.map((m) => {
                          const mx = rmXOf(m.center);
                          const mw = Math.max(8, ((m.end - m.start + 1) / rmView.span) * PLOT_W);
                          const isReb1 = m.seq.includes('GGGTA');
                          return <rect key={`rm-m-${m.center}`} x={mx - mw / 2} y={RM_ANNO_Y + 5} width={mw} height="10" rx="2" fill={isReb1 ? '#0e7490' : '#94a3b8'} />;
                        })}
                        {builtInLocus.tsss.map((tss) => {
                          const tx = rmXOf(tss.pos);
                          const dir = tss.strand === '+' ? 14 : -14;
                          return (
                            <g key={`rm-tss-${tss.pos}`}>
                              <line x1={tx} y1={RM_ANNO_Y + 4} x2={tx} y2={RM_ANNO_Y + 16} stroke="#ea580c" strokeWidth="2" />
                              <line x1={tx} y1={RM_ANNO_Y + 4} x2={tx + dir} y2={RM_ANNO_Y + 4} stroke="#ea580c" strokeWidth="2" />
                            </g>
                          );
                        })}
                        {rmLabels.map((lbl) => (
                          <text key={lbl.key} x={lbl.drawX} y={lbl.y} textAnchor="middle" fontSize="8.5" fontWeight="700" fill={lbl.fill}>
                            {lbl.text}
                          </text>
                        ))}
                      </>
                    );
                  })()}
                </>
              ) : null}
            </svg>
          </div>

          {/* Stage 4 Matched Consensus Table */}
          <div className={styles.plotCard} style={{ marginBottom: 0 }}>
            <div className={styles.plotCardHeader}>
              <span className={styles.plotTitle}>
                RepMatch Groups ({repMatchResult.groups.length} shown · Median Δ = {repMatchResult.stats.medianDeltaBp !== null ? `${repMatchResult.stats.medianDeltaBp} bp` : 'NA'})
              </span>
              <span style={{ fontSize: '0.75rem', color: 'var(--wb-text-muted)' }}>
                {repNorm.toUpperCase()} scale factors: R1={repMatchResult.stats.sf1.toFixed(2)}×, R2={repMatchResult.stats.sf2.toFixed(2)}×
              </span>
            </div>
            <div className={styles.compactTableWrap} style={{ maxHeight: '220px', overflowY: 'auto' }}>
              <table className={styles.compactTable}>
                <thead>
                  <tr>
                    <th>Midpoint</th>
                    <th>Δbp</th>
                    <th>Rep 1 Raw → Norm</th>
                    <th>Rep 2 Raw → Norm</th>
                    <th>Status</th>
                  </tr>
                </thead>
                <tbody>
                  {repMatchResult.groups.slice(0, 80).map((g) => (
                    <tr key={g.id}>
                      <td><code>{g.chrom}:{g.midpoint.toLocaleString('en-US')}</code></td>
                      <td>{g.deltaBp !== null ? <strong>{g.deltaBp} bp</strong> : '—'}</td>
                      <td>
                        {g.rep1
                          ? `${g.rep1.value.toFixed(0)} → ${g.rep1Norm.toFixed(1)}`
                          : '—'}
                      </td>
                      <td>
                        {g.rep2
                          ? `${g.rep2.value.toFixed(0)} → ${g.rep2Norm.toFixed(1)}`
                          : '—'}
                      </td>
                      <td>
                        <span className={g.status === 'consensus' ? styles.badgeKept : styles.badgeOrphan}>
                          {g.status === 'consensus' ? 'Consensus' : g.status === 'rep1_only' ? 'Rep 1 Only' : 'Rep 2 Only'}
                        </span>
                      </td>
                    </tr>
                  ))}
                  {repMatchResult.groups.length === 0 ? (
                    <tr>
                      <td colSpan={5} style={{ textAlign: 'center', color: 'var(--wb-text-muted)' }}>
                        No consensus peaks matched within {repDist} bp. Increase -d or switch -r to Union.
                      </td>
                    </tr>
                  ) : null}
                </tbody>
              </table>
            </div>
          </div>
        </>
      ) : null}
    </LabShell>
  );
}

export default GeneTrackCWPairLab;

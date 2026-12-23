import React, { useState, useMemo, useRef } from 'react';
import { REAL_YEP_LOCI, REAL_YEP_META } from '../../data/toyDatasets/realYepReb1';
import { binSignalSeries, toBedGraph, toBed } from '../../lib/bioformats';
import { parseScidxOrBedGraph, parsePeakGffOrBed } from '../../lib/localUploadParsers';
import { LabShell } from './LabShell';
import styles from './workbench.module.css';

const PLOT_SVG_W = 680;
const TRACK_H = 74;
const EGC_TRACK_H = 94;
const ANNO_H = 110;
const AXIS_H = 26;

const LOCUS_ORDER = ['chr12_divergent', 'chr3_tandem'];

const TRACK_DEFS = [
  { id: 'rep1_exo', label: "Rep 1 (12141) 5'", sub: '1.27M tags', color: 'var(--wb-fwd)' },
  { id: 'rep2_exo', label: "Rep 2 (12467) 5'", sub: '4.82M tags', color: '#7c3aed' },
  { id: 'rep1_midpoint', label: '12141 Midpoints', sub: 'paired-end', color: 'var(--wb-pair)' },
  { id: 'egc_calls', label: 'EGC CWPair / RepMatch', sub: 'called peaks', color: '#0e7490' },
  { id: 'annotations', label: 'ChExMix / Motifs / TSS', sub: 'sacCer3', color: '#ea580c' },
];

function computeTicks(startCoord, endCoord) {
  const span = Math.max(1, endCoord - startCoord + 1);
  const rawStep = span / 5;
  const steps = [10, 20, 25, 50, 100, 150, 200, 250];
  let step = 100;
  for (let i = 0; i < steps.length; i += 1) {
    if (steps[i] >= rawStep) {
      step = steps[i];
      break;
    }
  }
  const first = Math.ceil(startCoord / step) * step;
  const ticks = [];
  for (let p = first; p <= endCoord; p += step) {
    ticks.push(p);
  }
  return ticks;
}

/**
 * 2-tier greedy horizontal bounding-box label placement helper (~5.7px/char + 8px gap).
 * Items sorted left-to-right (or priority order pre-checked); returns placed { item, y, xAnchor }.
 */
function packTwoRowLabels(items, yRow0, yRow1, pxWidth = PLOT_SVG_W) {
  const sorted = [...items].sort((a, b) => (a.priority ?? 0) - (b.priority ?? 0) || a.x - b.x);
  // Keep placed bounding boxes per row so high-priority items claim slots cleanly first
  const placedRow0 = [];
  const placedRow1 = [];
  const fits = (intervals, left, right) =>
    !intervals.some(([l, r]) => !(right + 6 <= l || left - 6 >= r));

  const out = [];
  for (let i = 0; i < sorted.length; i += 1) {
    const it = sorted[i];
    const estW = Math.max(22, (it.text || '').length * 5.7 + 6);
    let left = it.x - estW / 2;
    let right = it.x + estW / 2;
    if (left < 4) {
      left = 4;
      right = left + estW;
    } else if (right > pxWidth - 4) {
      right = pxWidth - 4;
      left = right - estW;
    }
    const drawX = (left + right) / 2;

    if (fits(placedRow0, left, right)) {
      placedRow0.push([left, right]);
      out.push({ ...it, drawX, y: yRow0 });
    } else if (fits(placedRow1, left, right)) {
      placedRow1.push([left, right]);
      out.push({ ...it, drawX, y: yRow1 });
    }
    // If both rows collide, cleanly omit label text (markers/bars remain visible & hoverable)
  }
  return out;
}

/**
 * Interactive multi-replicate ChIP-exo & genomic feature browser with collision-free
 * annotations and 100% browser-local BedGraph / scIDX / BED / GFF file upload support.
 */
export function GenomeTrackBrowser({ initialLocus = 'chr12_divergent' }) {
  const validInitial = REAL_YEP_LOCI[initialLocus] ? initialLocus : 'chr12_divergent';
  const [locusId, setLocusId] = useState(validInitial);

  const [customSignal, setCustomSignal] = useState(null); // { fileName, chrom, start, end, rep1Fwd, rep1Rev }
  const [customPeaks, setCustomPeaks] = useState(null); // { fileName, peaks }
  const [uploadError, setUploadError] = useState('');

  const builtInLocus = REAL_YEP_LOCI[locusId] || REAL_YEP_LOCI.chr12_divergent;
  const activeLocus = useMemo(() => {
    if (customSignal) {
      const zeros = new Array(customSignal.rep1Fwd.length).fill(0);
      return {
        ...builtInLocus,
        id: `custom_${customSignal.chrom}`,
        title: `${customSignal.fileName} (${customSignal.chrom})`,
        subtitle: `Uploaded local signal across ${customSignal.chrom}:${customSignal.start.toLocaleString('en-US')}–${customSignal.end.toLocaleString('en-US')}`,
        chrom: customSignal.chrom,
        start: customSignal.start,
        end: customSignal.end,
        rep1Fwd: customSignal.rep1Fwd,
        rep1Rev: customSignal.rep1Rev,
        rep2Fwd: zeros,
        rep2Rev: zeros,
        rep1Midpoint: zeros,
        motifs: customSignal.chrom === builtInLocus.chrom ? builtInLocus.motifs : [],
        chexmix: customSignal.chrom === builtInLocus.chrom ? builtInLocus.chexmix : [],
        tsss: customSignal.chrom === builtInLocus.chrom ? builtInLocus.tsss : [],
        cwpair1: customSignal.chrom === builtInLocus.chrom ? builtInLocus.cwpair1 : [],
        repmatch: customSignal.chrom === builtInLocus.chrom ? builtInLocus.repmatch : [],
      };
    }
    return builtInLocus;
  }, [customSignal, builtInLocus]);

  const totalLen = activeLocus.rep1Fwd.length;

  const [viewStartIdx, setViewStartIdx] = useState(0);
  const [viewEndIdx, setViewEndIdx] = useState(totalLen - 1);
  const [binSize, setBinSize] = useState(1);
  const [normMode, setNormMode] = useState('rpm');
  const [visibleTracks, setVisibleTracks] = useState({
    rep1_exo: true,
    rep2_exo: true,
    rep1_midpoint: true,
    egc_calls: true,
    annotations: true,
  });
  const [hoverIdx, setHoverIdx] = useState(null);
  const [dragState, setDragState] = useState(null);
  const svgContainerRef = useRef(null);

  const handleLocusChange = (nextId) => {
    const nextLoc = REAL_YEP_LOCI[nextId] || REAL_YEP_LOCI.chr12_divergent;
    setLocusId(nextLoc.id);
    setCustomSignal(null);
    setViewStartIdx(0);
    setViewEndIdx(nextLoc.rep1Fwd.length - 1);
    setHoverIdx(null);
  };

  const safeStart = Math.max(0, Math.min(totalLen - 40, viewStartIdx));
  const safeEnd = Math.min(totalLen - 1, Math.max(safeStart + 39, viewEndIdx));
  const viewLen = safeEnd - safeStart + 1;
  const viewStartCoord = activeLocus.start + safeStart;
  const viewEndCoord = activeLocus.start + safeEnd;

  const scale12141 = normMode === 'rpm' && !customSignal ? 1e6 / REAL_YEP_META.rep1TotalTags : 1;
  const scale12467 = normMode === 'rpm' ? 1e6 / REAL_YEP_META.rep2TotalTags : 1;

  const xOfIdx = (idx) => ((idx - safeStart) / Math.max(1, viewLen - 1)) * PLOT_SVG_W;

  const zoomBy = (factor) => {
    const center = Math.round((safeStart + safeEnd) / 2);
    const nextSpan = Math.max(60, Math.min(totalLen, Math.round(viewLen * factor)));
    let nextS = Math.max(0, Math.round(center - nextSpan / 2));
    let nextE = nextS + nextSpan - 1;
    if (nextE >= totalLen) {
      nextE = totalLen - 1;
      nextS = Math.max(0, nextE - nextSpan + 1);
    }
    setViewStartIdx(nextS);
    setViewEndIdx(nextE);
  };

  const panByFrac = (frac) => {
    const delta = Math.round(viewLen * frac);
    let nextS = safeStart + delta;
    let nextE = safeEnd + delta;
    if (nextS < 0) {
      nextS = 0;
      nextE = Math.min(totalLen - 1, viewLen - 1);
    }
    if (nextE >= totalLen) {
      nextE = totalLen - 1;
      nextS = Math.max(0, nextE - viewLen + 1);
    }
    setViewStartIdx(nextS);
    setViewEndIdx(nextE);
  };

  const resetView = () => {
    setViewStartIdx(0);
    setViewEndIdx(totalLen - 1);
  };

  const binned = useMemo(() => {
    const sliceArr = (arr, scale) => {
      const sub = arr.slice(safeStart, safeEnd + 1);
      const b = binSignalSeries(sub, binSize, 'sum');
      return scale === 1 ? b : b.map((v) => v * scale);
    };
    const f1 = sliceArr(activeLocus.rep1Fwd, scale12141);
    const r1 = sliceArr(activeLocus.rep1Rev, scale12141);
    const f2 = sliceArr(activeLocus.rep2Fwd, scale12467);
    const r2 = sliceArr(activeLocus.rep2Rev, scale12467);
    const mid = sliceArr(activeLocus.rep1Midpoint, scale12141);

    let maxStrand = 0.001;
    for (let i = 0; i < f1.length; i += 1) {
      if (f1[i] > maxStrand) maxStrand = f1[i];
      if (r1[i] > maxStrand) maxStrand = r1[i];
      if (f2[i] > maxStrand) maxStrand = f2[i];
      if (r2[i] > maxStrand) maxStrand = r2[i];
    }
    let maxMid = 0.001;
    for (let i = 0; i < mid.length; i += 1) {
      if (mid[i] > maxMid) maxMid = mid[i];
    }
    return { f1, r1, f2, r2, mid, maxStrand, maxMid };
  }, [activeLocus, safeStart, safeEnd, binSize, scale12141, scale12467]);

  // Filter non-redundant motifs keeping highest score / GGGTA Reb1 core first
  const visibleMotifs = useMemo(() => {
    const inView = activeLocus.motifs.filter(
      (m) => m.end >= viewStartCoord && m.start <= viewEndCoord
    );
    return [...inView].sort(
      (a, b) => Number(b.seq.includes('GGGTA')) - Number(a.seq.includes('GGGTA')) || b.score - a.score
    );
  }, [activeLocus.motifs, viewStartCoord, viewEndCoord]);

  const xTicks = useMemo(() => computeTicks(viewStartCoord, viewEndCoord), [viewStartCoord, viewEndCoord]);

  const handleTrackMouseDown = (e) => {
    setDragState({
      startX: e.clientX,
      origStart: safeStart,
      origEnd: safeEnd,
      width: e.currentTarget.getBoundingClientRect().width || 600,
    });
  };

  const handleTrackMouseMove = (e) => {
    const rect = e.currentTarget.getBoundingClientRect();
    if (!rect.width) return;
    if (dragState) {
      const dx = e.clientX - dragState.startX;
      const bpShift = Math.round((-dx / dragState.width) * (dragState.origEnd - dragState.origStart + 1));
      let nextS = dragState.origStart + bpShift;
      let nextE = dragState.origEnd + bpShift;
      const span = dragState.origEnd - dragState.origStart + 1;
      if (nextS < 0) {
        nextS = 0;
        nextE = span - 1;
      }
      if (nextE >= totalLen) {
        nextE = totalLen - 1;
        nextS = Math.max(0, nextE - span + 1);
      }
      setViewStartIdx(nextS);
      setViewEndIdx(nextE);
      return;
    }
    const frac = Math.max(0, Math.min(1, (e.clientX - rect.left) / rect.width));
    const idx = Math.round(safeStart + frac * (viewLen - 1));
    setHoverIdx(Math.max(0, Math.min(totalLen - 1, idx)));
  };

  const handleTrackMouseUp = () => setDragState(null);
  const toggleTrack = (id) => setVisibleTracks((prev) => ({ ...prev, [id]: !prev[id] }));

  const uploadConfig = useMemo(
    () => ({
      label: 'Upload Signal (.bedGraph/.scidx) or Peaks (.bed/.gff)',
      accept: '.bedGraph,.bedgraph,.bg,.scidx,.tab,.bed,.gff,.gff3,.txt',
      hint: 'Signal tracks replace Rep 1 signal (auto-windowed to ≤2 kb around strongest signal); BED/GFF files overlay onto the Called Peaks track.',
      activeFileName: [customSignal?.fileName, customPeaks?.fileName].filter(Boolean).join(' + '),
      error: uploadError,
      onFileSelect: (file, text) => {
        try {
          const low = file.name.toLowerCase();
          const isPeakExt = low.endsWith('.bed') || low.endsWith('.gff') || low.endsWith('.gff3');
          if (isPeakExt) {
            const parsed = parsePeakGffOrBed(text);
            setCustomPeaks({ fileName: file.name, peaks: parsed.peaks });
          } else {
            // Try scIDX/BedGraph first, fall back to peak GFF/BED if extension is .txt
            try {
              const sig = parseScidxOrBedGraph(text);
              setCustomSignal({ fileName: file.name, ...sig });
              setViewStartIdx(0);
              setViewEndIdx(sig.rep1Fwd.length - 1);
              setHoverIdx(null);
            } catch (sigErr) {
              const parsed = parsePeakGffOrBed(text);
              setCustomPeaks({ fileName: file.name, peaks: parsed.peaks });
            }
          }
          setUploadError('');
        } catch (err) {
          setUploadError(err.message);
        }
      },
      onClear: () => {
        setCustomSignal(null);
        setCustomPeaks(null);
        setUploadError('');
        setViewStartIdx(0);
        setViewEndIdx(builtInLocus.rep1Fwd.length - 1);
      },
    }),
    [customSignal, customPeaks, uploadError, builtInLocus]
  );

  const cliCommand = useMemo(() => {
    const region = `${activeLocus.chrom}:${viewStartCoord}-${viewEndCoord}`;
    const normFlag = normMode === 'rpm' ? '--normalizeUsing CPM' : '--normalizeUsing None';
    const pctImg = 'oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0';
    return `# Real YEP Reb1 ChIP-exo tracks at ${region} (sacCer3)\n# Depth comparison: 12141 (${REAL_YEP_META.rep1TotalTags.toLocaleString('en-US')} tags) vs 12467 (${REAL_YEP_META.rep2TotalTags.toLocaleString('en-US')} tags = ${(REAL_YEP_META.rep2TotalTags / REAL_YEP_META.rep1TotalTags).toFixed(2)}x deeper)\n\n# 1. Automated EGC-genetrack + RepMatch (or ChExMix) via peak_calling_toolkit:1.0\napptainer exec ${pctImg} egc-genetrack pipeline -o pipeline_out -s 5 -e 20 -F 1 --cwpair-up 0 --cwpair-down 80 --cwpair-method optimal --cwpair-max-qvalue 0.01 --repmatch-distance 50 --repmatch-normalization deseq --repmatch-estimate-fdr 12141_filtered.bam 12467_filtered.bam\napptainer exec ${pctImg} repmatch 12141_cwpair.gff 12467_cwpair.gff -d 50 --normalization deseq --estimate-fdr\napptainer exec ${pctImg} chexmix -Xmx20G --threads 8 --geninfo sacCer3.chrom.sizes --expt 12141_filtered.bam --format BAM --out chexmix_out/12141\n\n# 2. Direct 5' stranded BigWig tracks via deepTools (oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6)\napptainer exec oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6 bamCoverage -b 12141_filtered.bam -o 12141_fwd.bw --samFlagInclude 64 --samFlagExclude 16 --Offset 1 -bs ${binSize} ${normFlag}\napptainer exec oras://ghcr.io/epigenomicscode/egc-containers/deeptools:3.5.6 bamCoverage -b 12141_filtered.bam -o 12141_rev.bw --samFlagInclude 80 --Offset 1 -bs ${binSize} ${normFlag}\n# Or zero-intermediate 1-bp stranded BigWigs in Python using pysam + pyBigWig`;
  }, [activeLocus.chrom, viewStartCoord, viewEndCoord, binSize, normMode]);

  const downloads = useMemo(
    () => [
      {
        label: "12141 5' Forward (.bedGraph)",
        filename: `${activeLocus.id}_12141_fwd_${normMode}.bedGraph`,
        getContent: () =>
          toBedGraph(activeLocus.chrom, activeLocus.start, activeLocus.rep1Fwd, binSize, {
            name: `${activeLocus.id}_12141_Fwd_${normMode}`,
            color: '37,99,235',
            scale: scale12141,
          }),
      },
      {
        label: "12467 5' Forward (.bedGraph)",
        filename: `${activeLocus.id}_12467_fwd_${normMode}.bedGraph`,
        getContent: () =>
          toBedGraph(activeLocus.chrom, activeLocus.start, activeLocus.rep2Fwd, binSize, {
            name: `${activeLocus.id}_12467_Fwd_${normMode}`,
            color: '124,58,237',
            scale: scale12467,
          }),
      },
      {
        label: 'Motifs & TSSs (.bed)',
        filename: `${activeLocus.id}_annotations.bed`,
        getContent: () => {
          const feats = [
            ...activeLocus.motifs.map((m, i) => ({
              chrom: activeLocus.chrom,
              start: m.start,
              end: m.end,
              name: `MEME_${i + 1}_${m.seq}`,
              score: Math.round(m.score * 10),
              strand: m.strand,
            })),
            ...activeLocus.tsss.map((t) => ({
              chrom: activeLocus.chrom,
              start: t.pos,
              end: t.pos + 1,
              name: `TSS_${t.id}`,
              score: Math.round(t.score),
              strand: t.strand,
            })),
          ];
          return toBed(feats);
        },
      },
    ],
    [activeLocus, normMode, binSize, scale12141, scale12467]
  );

  const renderStrandBars = (fwdBins, revBins, maxVal, fwdColor, revColor) => {
    const midY = TRACK_H / 2;
    const halfH = TRACK_H / 2 - 6;
    return (
      <svg
        viewBox={`0 0 ${PLOT_SVG_W} ${TRACK_H}`}
        className={styles.svgResponsive}
        preserveAspectRatio="none"
        style={{ height: `${TRACK_H}px` }}
      >
        <line x1={0} y1={midY} x2={PLOT_SVG_W} y2={midY} stroke="var(--wb-border-subtle)" strokeWidth="1" />
        {xTicks.map((p) => {
          const x = xOfIdx(p - activeLocus.start);
          return <line key={p} x1={x} y1={0} x2={x} y2={TRACK_H} stroke="var(--wb-grid-line)" strokeDasharray="2 3" />;
        })}
        {fwdBins.map((v, bi) => {
          const bp0 = safeStart + bi * binSize;
          const bp1 = Math.min(safeEnd + 1, bp0 + binSize);
          const x = xOfIdx(bp0);
          const w = Math.max(1.2, xOfIdx(bp1 - 0.1) - x);
          const hF = v > 0 ? Math.max(1.5, (v / maxVal) * halfH) : 0;
          const rv = revBins[bi] || 0;
          const hR = rv > 0 ? Math.max(1.5, (rv / maxVal) * halfH) : 0;
          return (
            <g key={bi}>
              {hF > 0 ? <rect x={x} y={midY - hF} width={w} height={hF} fill={fwdColor} opacity="0.88" /> : null}
              {hR > 0 ? <rect x={x} y={midY} width={w} height={hR} fill={revColor} opacity="0.88" /> : null}
            </g>
          );
        })}
        <text x={PLOT_SVG_W - 6} y={11} textAnchor="end" fontSize="9" fill="var(--wb-text-muted)">
          ±{normMode === 'rpm' && !customSignal ? maxVal.toFixed(1) : Math.round(maxVal)} {normMode === 'rpm' && !customSignal ? 'RPM' : 'tags'}
        </text>
        {hoverIdx !== null ? (
          <line x1={xOfIdx(hoverIdx)} y1={0} x2={xOfIdx(hoverIdx)} y2={TRACK_H} stroke="var(--wb-primary)" strokeWidth="1" strokeDasharray="3 2" />
        ) : null}
      </svg>
    );
  };

  const renderMidpointBars = () => {
    const baseY = TRACK_H - 6;
    const hScale = TRACK_H - 14;
    return (
      <svg
        viewBox={`0 0 ${PLOT_SVG_W} ${TRACK_H}`}
        className={styles.svgResponsive}
        preserveAspectRatio="none"
        style={{ height: `${TRACK_H}px` }}
      >
        <line x1={0} y1={baseY} x2={PLOT_SVG_W} y2={baseY} stroke="var(--wb-border-subtle)" strokeWidth="1" />
        {xTicks.map((p) => {
          const x = xOfIdx(p - activeLocus.start);
          return <line key={p} x1={x} y1={0} x2={x} y2={TRACK_H} stroke="var(--wb-grid-line)" strokeDasharray="2 3" />;
        })}
        {binned.mid.map((v, bi) => {
          if (v <= 0) return null;
          const bp0 = safeStart + bi * binSize;
          const bp1 = Math.min(safeEnd + 1, bp0 + binSize);
          const x = xOfIdx(bp0);
          const w = Math.max(1.2, xOfIdx(bp1 - 0.1) - x);
          const h = Math.max(1.5, (v / binned.maxMid) * hScale);
          return <rect key={bi} x={x} y={baseY - h} width={w} height={h} fill="var(--wb-pair)" opacity="0.82" />;
        })}
        <text x={PLOT_SVG_W - 6} y={11} textAnchor="end" fontSize="9" fill="var(--wb-text-muted)">
          {normMode === 'rpm' && !customSignal ? binned.maxMid.toFixed(1) : Math.round(binned.maxMid)} {normMode === 'rpm' && !customSignal ? 'RPM' : 'frags'}
        </text>
        {hoverIdx !== null ? (
          <line x1={xOfIdx(hoverIdx)} y1={0} x2={xOfIdx(hoverIdx)} y2={TRACK_H} stroke="var(--wb-primary)" strokeWidth="1" strokeDasharray="3 2" />
        ) : null}
      </svg>
    );
  };

  // Collision-packed EGC CWPair + RepMatch calls (and uploaded BED/GFF overlay)
  const renderEgcCallsTrack = () => {
    const cwRawItems = activeLocus.cwpair1
      .map((cp, idx) => {
        const mx = xOfIdx(cp.mid - activeLocus.start);
        return {
          key: `cp-${cp.mid}-${idx}`,
          x: mx,
          wx: xOfIdx(cp.w - activeLocus.start),
          cx: xOfIdx(cp.c - activeLocus.start),
          text: `CWPair ${cp.cw}bp (q=${cp.q})`,
          priority: -cp.val,
          cp,
        };
      })
      .filter((it) => Math.max(it.wx, it.cx) >= 0 && Math.min(it.wx, it.cx) <= PLOT_SVG_W);

    const rmRawItems = activeLocus.repmatch
      .map((rm, idx) => ({
        key: `rm-${rm.mid}-${idx}`,
        x: xOfIdx(rm.mid - activeLocus.start),
        text: `RepMatch (${rm.val.toFixed(0)})`,
        priority: -rm.val,
        rm,
      }))
      .filter((it) => it.x >= -10 && it.x <= PLOT_SVG_W + 10);

    const cwLabels = packTwoRowLabels(cwRawItems, 12, 23);
    const rmLabels = packTwoRowLabels(rmRawItems, 76, 88);

    const customPeaksInView = customPeaks
      ? customPeaks.peaks.filter(
          (p) => p.chrom === activeLocus.chrom && p.midpoint >= viewStartCoord && p.midpoint <= viewEndCoord
        )
      : [];

    return (
      <svg
        viewBox={`0 0 ${PLOT_SVG_W} ${EGC_TRACK_H}`}
        className={styles.svgResponsive}
        preserveAspectRatio="none"
        style={{ height: `${EGC_TRACK_H}px` }}
      >
        <line x1={0} y1={46} x2={PLOT_SVG_W} y2={46} stroke="var(--wb-border-subtle)" strokeDasharray="3 3" />
        {xTicks.map((p) => {
          const x = xOfIdx(p - activeLocus.start);
          return <line key={p} x1={x} y1={0} x2={x} y2={EGC_TRACK_H} stroke="var(--wb-grid-line)" strokeDasharray="2 3" />;
        })}

        {/* Lane 1: CWPair 12141 brackets & midpoints */}
        {cwRawItems.map((it) => (
          <g key={it.key}>
            <line x1={it.wx} y1={34} x2={it.cx} y2={34} stroke="#0e7490" strokeWidth="2.2" />
            <circle cx={it.x} cy={34} r="3.5" fill="#0e7490" />
          </g>
        ))}
        {cwLabels.map((lbl) => (
          <text key={`lbl-${lbl.key}`} x={lbl.drawX} y={lbl.y} textAnchor="middle" fontSize="8.5" fontWeight="700" fill="#0e7490">
            {lbl.text}
          </text>
        ))}

        {/* Lane 2: RepMatch triangles */}
        {rmRawItems.map((it) => (
          <polygon key={it.key} points={`${it.x},53 ${it.x - 5},61 ${it.x + 5},61`} fill="var(--wb-pair)" />
        ))}
        {rmLabels.map((lbl) => (
          <text key={`lbl-${lbl.key}`} x={lbl.drawX} y={lbl.y} textAnchor="middle" fontSize="8.5" fontWeight="700" fill="var(--wb-pair)">
            {lbl.text}
          </text>
        ))}

        {/* Optional Uploaded BED/GFF peak markers */}
        {customPeaksInView.map((p, i) => {
          const px = xOfIdx(p.midpoint - activeLocus.start);
          return (
            <rect key={`up-${i}`} x={px - 2} y={39} width={4} height={14} rx="1" fill="#d97706" opacity="0.9">
              <title>{`Uploaded ${p.id}: ${p.chrom}:${p.midpoint} (score ${p.score})`}</title>
            </rect>
          );
        })}

        {hoverIdx !== null ? (
          <line x1={xOfIdx(hoverIdx)} y1={0} x2={xOfIdx(hoverIdx)} y2={EGC_TRACK_H} stroke="var(--wb-primary)" strokeWidth="1" strokeDasharray="3 2" />
        ) : null}
      </svg>
    );
  };

  // 3 separated annotation sub-lanes: ChExMix | MEME/FIMO Motifs | Annotated TSSs
  const renderAnnotationsTrack = () => {
    const chexRaw = activeLocus.chexmix
      .map((cxPos) => ({
        key: `cx-${cxPos}`,
        x: xOfIdx(cxPos - activeLocus.start),
        text: `ChExMix ${cxPos.toLocaleString('en-US')}`,
        priority: 0,
      }))
      .filter((it) => it.x >= -10 && it.x <= PLOT_SVG_W + 10);
    const chexLabels = packTwoRowLabels(chexRaw, 12, 23);

    const motifItems = visibleMotifs.map((m, idx) => {
      const mx = xOfIdx(m.center - activeLocus.start);
      const mw = Math.max(7, ((m.end - m.start + 1) / viewLen) * PLOT_SVG_W);
      const isReb1 = m.seq.includes('GGGTA');
      return {
        key: `m-${m.center}-${idx}`,
        x: mx,
        mw,
        isReb1,
        text: isReb1 ? `${m.seq} (${m.strand})` : m.seq,
        priority: isReb1 ? -100 - m.score : -m.score,
      };
    });
    const motifLabels = packTwoRowLabels(motifItems, 61, 71);

    const tssItems = activeLocus.tsss
      .map((t) => ({
        key: `tss-${t.pos}`,
        x: xOfIdx(t.pos - activeLocus.start),
        dir: t.strand === '+' ? 16 : -16,
        text: `TSS_${t.id} (${t.strand})`,
        priority: -t.score,
      }))
      .filter((it) => it.x >= -10 && it.x <= PLOT_SVG_W + 10);
    const tssLabels = packTwoRowLabels(tssItems, 98, 108);

    return (
      <svg
        viewBox={`0 0 ${PLOT_SVG_W} ${ANNO_H}`}
        className={styles.svgResponsive}
        preserveAspectRatio="none"
        style={{ height: `${ANNO_H}px` }}
      >
        <line x1={0} y1={35} x2={PLOT_SVG_W} y2={35} stroke="var(--wb-border-subtle)" strokeDasharray="2 3" />
        <line x1={0} y1={74} x2={PLOT_SVG_W} y2={74} stroke="var(--wb-border-subtle)" strokeDasharray="2 3" />
        {xTicks.map((p) => {
          const x = xOfIdx(p - activeLocus.start);
          return <line key={p} x1={x} y1={0} x2={x} y2={ANNO_H} stroke="var(--wb-grid-line)" strokeDasharray="2 3" />;
        })}

        {/* Sub-lane 1: ChExMix */}
        {chexRaw.map((c) => (
          <line key={c.key} x1={c.x} y1={4} x2={c.x} y2={32} stroke="#9333ea" strokeWidth="1.9" strokeDasharray="3 2" />
        ))}
        {chexLabels.map((lbl) => (
          <text key={`lbl-${lbl.key}`} x={lbl.drawX} y={lbl.y} textAnchor="middle" fontSize="8.3" fontWeight="700" fill="#9333ea">
            {lbl.text}
          </text>
        ))}

        {/* Sub-lane 2: MEME/FIMO Motifs */}
        {motifItems.map((m) => (
          <rect
            key={m.key}
            x={m.x - m.mw / 2}
            y={39}
            width={m.mw}
            height={11}
            rx="2"
            fill={m.isReb1 ? '#0e7490' : '#94a3b8'}
            opacity={m.isReb1 ? 0.92 : 0.65}
          />
        ))}
        {motifLabels.map((lbl) => (
          <text key={`lbl-${lbl.key}`} x={lbl.drawX} y={lbl.y} textAnchor="middle" fontSize="8.3" fontWeight="700" fill="var(--wb-text)">
            {lbl.text}
          </text>
        ))}

        {/* Sub-lane 3: TSSs */}
        {tssItems.map((t) => (
          <g key={t.key}>
            <line x1={t.x} y1={77} x2={t.x} y2={90} stroke="#ea580c" strokeWidth="2" />
            <line x1={t.x} y1={77} x2={t.x + t.dir} y2={77} stroke="#ea580c" strokeWidth="2" />
          </g>
        ))}
        {tssLabels.map((lbl) => (
          <text key={`lbl-${lbl.key}`} x={lbl.drawX} y={lbl.y} textAnchor="middle" fontSize="8.3" fontWeight="700" fill="#ea580c">
            {lbl.text}
          </text>
        ))}

        {hoverIdx !== null ? (
          <line x1={xOfIdx(hoverIdx)} y1={0} x2={xOfIdx(hoverIdx)} y2={ANNO_H} stroke="var(--wb-primary)" strokeWidth="1" strokeDasharray="3 2" />
        ) : null}
      </svg>
    );
  };

  const renderTrackSvg = (id) => {
    if (!visibleTracks[id]) return null;
    if (id === 'rep1_exo') return renderStrandBars(binned.f1, binned.r1, binned.maxStrand, 'var(--wb-fwd)', 'var(--wb-rev)');
    if (id === 'rep2_exo') return renderStrandBars(binned.f2, binned.r2, binned.maxStrand, '#7c3aed', '#ec4899');
    if (id === 'rep1_midpoint') return renderMidpointBars();
    if (id === 'egc_calls') return renderEgcCallsTrack();
    if (id === 'annotations') return renderAnnotationsTrack();
    return null;
  };

  // Nearby annotations at hover cursor (within +/-15 bp)
  const hoverCoord = hoverIdx !== null ? activeLocus.start + hoverIdx : null;
  const nearbyFeatures = useMemo(() => {
    if (hoverCoord === null) return [];
    const hits = [];
    activeLocus.cwpair1.forEach((cp) => {
      if (Math.abs(cp.mid - hoverCoord) <= 15) hits.push(`CWPair(${cp.cw}bp, q=${cp.q})`);
    });
    activeLocus.repmatch.forEach((rm) => {
      if (Math.abs(rm.mid - hoverCoord) <= 15) hits.push(`RepMatch(${rm.val.toFixed(0)})`);
    });
    activeLocus.chexmix.forEach((cx) => {
      if (Math.abs(cx - hoverCoord) <= 15) hits.push(`ChExMix(${cx})`);
    });
    activeLocus.motifs.forEach((m) => {
      if (hoverCoord >= m.start - 5 && hoverCoord <= m.end + 5) hits.push(`${m.seq}(${m.strand})`);
    });
    activeLocus.tsss.forEach((t) => {
      if (Math.abs(t.pos - hoverCoord) <= 15) hits.push(`TSS_${t.id}(${t.strand})`);
    });
    return hits;
  }, [hoverCoord, activeLocus]);

  return (
    <LabShell
      title="Multi-Replicate ChIP-exo & Genomic Feature Browser"
      subtitle={activeLocus.subtitle}
      datasetLabel={`${activeLocus.chrom}:${viewStartCoord.toLocaleString('en-US')}–${viewEndCoord.toLocaleString('en-US')} (${viewLen} bp)`}
      hypothesisPrompt="Toggle Raw vs Total-Tag RPM to harmonize Rep 1 (12141, 1.27M tags) and Rep 2 (12467, 4.82M tags — 3.79x deeper), zoom into the Reb1 motif footprint, and compare fragment midpoints against TSS positions."
      downloads={downloads}
      cliCommand={cliCommand}
      cliLabel="Reproducibility CLI"
      uploadConfig={uploadConfig}
    >
      {/* Clean Single Top Control Bar */}
      <div className={styles.compactToolbar}>
        <div className={styles.toolGroup}>
          <select
            className={styles.selectInput}
            aria-label="Select genomic locus"
            value={locusId}
            onChange={(e) => handleLocusChange(e.target.value)}
          >
            {LOCUS_ORDER.map((id) => (
              <option key={id} value={id}>
                {REAL_YEP_LOCI[id].title}
              </option>
            ))}
          </select>

          <button type="button" className={styles.toolBtn} onClick={() => panByFrac(-0.25)} disabled={safeStart === 0} title="Pan left">
            &lt;
          </button>
          <button type="button" className={styles.toolBtn} onClick={() => zoomBy(0.6)} title="Zoom in">
            +
          </button>
          <button type="button" className={styles.toolBtn} onClick={() => zoomBy(1.6)} title="Zoom out">
            -
          </button>
          <button type="button" className={styles.toolBtn} onClick={() => panByFrac(0.25)} disabled={safeEnd >= totalLen - 1} title="Pan right">
            &gt;
          </button>
          <button type="button" className={styles.toolBtn} onClick={resetView}>
            Reset
          </button>
        </div>

        <div className={styles.toolGroup}>
          <select
            className={styles.selectInput}
            aria-label="Bin size"
            value={binSize}
            onChange={(e) => setBinSize(Number(e.target.value))}
          >
            <option value={1}>Bin: 1 bp</option>
            <option value={5}>Bin: 5 bp</option>
            <option value={10}>Bin: 10 bp</option>
          </select>

          <select
            className={styles.selectInput}
            aria-label="Signal normalization"
            value={normMode}
            onChange={(e) => setNormMode(e.target.value)}
          >
            <option value="rpm">Normalize: RPM</option>
            <option value="raw">Normalize: Raw Tags</option>
          </select>
        </div>
      </div>

      {/* Synchronized Track Stack with Gutter Checkboxes */}
      <div className={styles.trackStack}>
        <div className={styles.trackRow} style={{ background: 'var(--wb-surface)' }}>
          <div className={styles.trackGutter} style={{ padding: '0.25rem 0.65rem' }}>
            <span style={{ fontWeight: 700, fontSize: '0.73rem', color: 'var(--wb-text-muted)' }}>
              {activeLocus.chrom} (sacCer3)
            </span>
          </div>
          <div className={styles.trackCanvasCell}>
            <svg viewBox={`0 0 ${PLOT_SVG_W} ${AXIS_H}`} className={styles.svgResponsive} style={{ height: `${AXIS_H}px` }}>
              <line x1={0} y1={AXIS_H - 1} x2={PLOT_SVG_W} y2={AXIS_H - 1} stroke="var(--wb-border)" />
              {xTicks.map((p) => {
                const x = xOfIdx(p - activeLocus.start);
                return (
                  <g key={p}>
                    <line x1={x} y1={AXIS_H - 6} x2={x} y2={AXIS_H - 1} stroke="var(--wb-text-muted)" />
                    <text x={x} y={14} textAnchor="middle" fontSize="9.5" fontWeight="600" fill="var(--wb-text-muted)">
                      {p.toLocaleString('en-US')}
                    </text>
                  </g>
                );
              })}
            </svg>
          </div>
        </div>

        {TRACK_DEFS.map((tr) => {
          const isVis = Boolean(visibleTracks[tr.id]);
          return (
            <div key={tr.id} className={styles.trackRow}>
              <div className={`${styles.trackGutter} ${isVis ? '' : styles.trackGutterHidden}`}>
                <label className={styles.checkboxLabel}>
                  <input type="checkbox" checked={isVis} onChange={() => toggleTrack(tr.id)} />
                  <span className={styles.swatchBox} style={{ background: tr.color }} />
                  <span>{tr.label}</span>
                </label>
                <span className={styles.trackSubMeta}>{tr.sub}</span>
              </div>

              <div
                ref={tr.id === 'rep1_exo' ? svgContainerRef : null}
                className={styles.trackCanvasCell}
                style={{ cursor: dragState ? 'grabbing' : 'crosshair' }}
                onMouseDown={handleTrackMouseDown}
                onMouseMove={handleTrackMouseMove}
                onMouseUp={handleTrackMouseUp}
                onMouseLeave={() => {
                  handleTrackMouseUp();
                  setHoverIdx(null);
                }}
              >
                {isVis ? (
                  renderTrackSvg(tr.id)
                ) : (
                  <div style={{ padding: '0.35rem 0.65rem', fontSize: '0.73rem', color: 'var(--wb-text-muted)' }}>
                    Track hidden — check box to display
                  </div>
                )}
              </div>
            </div>
          );
        })}
      </div>

      {/* Synchronized Base-Pair Hover Readout */}
      <div className={styles.crosshairReadout}>
        {hoverIdx !== null ? (
          <>
            <span className={styles.readoutChip}>
              {activeLocus.chrom}:{hoverCoord.toLocaleString('en-US')}
            </span>
            <span className={styles.readoutChip}>
              12141: +{activeLocus.rep1Fwd[hoverIdx]} / -{activeLocus.rep1Rev[hoverIdx]}
            </span>
            <span className={styles.readoutChip}>
              12467: +{activeLocus.rep2Fwd[hoverIdx]} / -{activeLocus.rep2Rev[hoverIdx]}
            </span>
            <span className={styles.readoutChip}>
              Midpoint: {activeLocus.rep1Midpoint[hoverIdx]}
            </span>
            {nearbyFeatures.length > 0 ? (
              <span className={styles.readoutChip} style={{ borderColor: 'var(--wb-primary)' }}>
                At cursor: {nearbyFeatures.join(' · ')}
              </span>
            ) : null}
          </>
        ) : (
          <span style={{ color: 'var(--wb-text-muted)' }}>
            Drag across tracks to pan, use +/- to zoom, or hover any coordinate for 1-bp values and nearby calls.
          </span>
        )}
      </div>
    </LabShell>
  );
}

export default GenomeTrackBrowser;

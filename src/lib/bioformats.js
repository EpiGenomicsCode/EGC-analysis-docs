/**
 * Pure-JS bioinformatics format serializers and quantitative analysis helpers
 * for EGC-genetrack v3.0.0, ScriptManager v0.15, MEME, GenoPlotter, BedGraph, BED, CDT, and FASTA.
 *
 * Zero browser-only APIs; safe in Node SSR and JavaScriptCore unit tests.
 */

const DEFAULT_HEADER_TIMESTAMP = '2025-03-10 12:00:00.000';

/**
 * Serialize strand-separated tag positions into ScriptManager scIDX (.tab) format.
 */
export function toScidxTab(positions, options = {}) {
  const {
    sampleName = '12141_filtered.bam',
    encoding = 'READ1',
    includeZeros = false,
  } = options;
  const lines = [
    `#${DEFAULT_HEADER_TIMESTAMP};${sampleName};${encoding}`,
    'chrom\tindex\tforward\treverse\tvalue',
  ];
  for (let i = 0; i < positions.length; i += 1) {
    const p = positions[i];
    const total = (p.forward || 0) + (p.reverse || 0);
    if (!includeZeros && total === 0) continue;
    lines.push(`${p.chrom}\t${p.pos}\t${p.forward || 0}\t${p.reverse || 0}\t${total}`);
  }
  return `${lines.join('\n')}\n`;
}

/**
 * Serialize EGC-genetrack called peaks to 9-column GFF format (index=<summit>;bg=<local_bg>).
 */
export function toGenetrackGff(peaks) {
  const lines = ['##gff-version 3'];
  const sorted = [...peaks].sort((a, b) => a.start - b.start || (a.strand > b.strand ? 1 : -1));
  for (let i = 0; i < sorted.length; i += 1) {
    const pk = sorted[i];
    const bgStr = pk.localBg !== undefined ? `;bg=${pk.localBg.toFixed(2)}` : '';
    const attrs = `stddev=${pk.stddev.toFixed(2)};index=${pk.pos};height=${pk.smoothedHeight.toFixed(2)}${bgStr}`;
    lines.push(
      `${pk.chrom}\tgenetrack\tpeak\t${pk.start}\t${pk.end}\t${pk.score}\t${pk.strand}\t.\t${attrs}`
    );
  }
  return `${lines.join('\n')}\n`;
}

/**
 * Serialize CWPair detailed matched pairs (D_*.txt).
 */
export function toCwpairDetailedTxt(pairs) {
  const lines = [
    'chrom\tstart\tend\tmidpoint\tcw_distance\tw_summit\tw_score\tc_summit\tc_score\tpair_score\tq_value',
  ];
  for (let i = 0; i < pairs.length; i += 1) {
    const p = pairs[i];
    const qStr = p.qValue !== undefined && p.qValue !== null ? p.qValue.toExponential(2) : 'NA';
    lines.push(
      `${p.chrom}\t${p.start}\t${p.end}\t${p.midpoint}\t${p.cwDistance}\t${p.watson.pos}\t${p.watson.score}\t${p.crick.pos}\t${p.crick.score}\t${p.pairScore}\t${qStr}`
    );
  }
  return `${lines.join('\n')}\n`;
}

/**
 * Serialize CWPair unmatched orphan peaks (O_*.txt).
 */
export function toCwpairOrphansTxt(orphans) {
  const lines = ['chrom\tstrand\tstart\tend\tsummit\tscore\treason'];
  for (let i = 0; i < orphans.length; i += 1) {
    const o = orphans[i];
    lines.push(
      `${o.chrom}\t${o.strand}\t${o.start}\t${o.end}\t${o.pos}\t${o.score}\t${o.reason}`
    );
  }
  return `${lines.join('\n')}\n`;
}

/**
 * Serialize CWPair simple paired calls (S_*.gff).
 */
export function toCwpairSimpleGff(pairs) {
  const lines = ['##gff-version 3'];
  for (let i = 0; i < pairs.length; i += 1) {
    const p = pairs[i];
    const qAttr = p.qValue !== undefined && p.qValue !== null ? `;q=${p.qValue.toExponential(2)}` : '';
    lines.push(
      `${p.chrom}\tcwpair\tpaired_peak\t${p.midpoint}\t${p.midpoint}\t${p.pairScore}\t.\t.\tcw_dist=${p.cwDistance};w=${p.watson.pos};c=${p.crick.pos}${qAttr}`
    );
  }
  return `${lines.join('\n')}\n`;
}

/**
 * Serialize pileup matrix rows into Java TreeView / ScriptManager CDT (.cdt) format.
 */
export function toCdtMatrix(rows, matrixExtractor, windowRadius, binSize = 1, label = 'signal') {
  const firstVec = rows.length > 0 ? matrixExtractor(rows[0], 0) : [];
  const nCols = firstVec.length;
  const offsets = new Array(nCols);
  for (let c = 0; c < nCols; c += 1) {
    const bpStart = -windowRadius + c * binSize;
    offsets[c] = binSize === 1 ? `${bpStart}` : `${bpStart}..${bpStart + binSize - 1}`;
  }
  const lines = [`GID\tNAME\t${offsets.join('\t')}`];
  for (let r = 0; r < rows.length; r += 1) {
    const row = rows[r];
    const vec = matrixExtractor(row, r);
    const formatted = vec.map((v) => (Number.isInteger(v) ? String(v) : Number(v).toFixed(3)));
    lines.push(`${row.id}\t${row.id}_${label}\t${formatted.join('\t')}`);
  }
  return `${lines.join('\n')}\n`;
}

/**
 * Serialize aligned genomic sequences around motif windows into FASTA (.fa) for ScriptManager four-color.
 */
export function toFasta(rows) {
  const lines = [];
  for (let i = 0; i < rows.length; i += 1) {
    const r = rows[i];
    const seq = r.seq || r.seq101 || '';
    if (!seq) continue;
    const half = Math.floor(seq.length / 2);
    const meta = r.pval !== undefined
      ? `pval=${r.pval} site=${r.site12 || ''} tags=${r.totalRep1 ?? 0}`
      : `score=${r.motifScore ?? r.score ?? 0}`;
    lines.push(
      `>${r.id} ${r.chrom}:${(r.center ?? r.tss ?? 0) - half}-${(r.center ?? r.tss ?? 0) + half}(${r.strand}) ${meta}`
    );
    lines.push(seq);
  }
  return `${lines.join('\n')}\n`;
}

/**
 * Serialize genomic annotations into 6-column 0-based half-open BED (.bed).
 */
export function toBed(features) {
  const lines = [];
  for (let i = 0; i < features.length; i += 1) {
    const f = features[i];
    const bedStart = Math.max(0, (f.start || 1) - 1);
    const bedEnd = Math.max(bedStart + 1, f.end || bedStart + 1);
    lines.push(
      `${f.chrom || 'chr1'}\t${bedStart}\t${bedEnd}\t${f.name || f.id}\t${f.score ?? 0}\t${f.strand || '.'}`
    );
  }
  return `${lines.join('\n')}\n`;
}

/**
 * Serialize 1D track values into UCSC/IGV BedGraph (.bedGraph).
 */
export function toBedGraph(chrom, baseStart1Based, values, binSize = 1, trackMeta = {}) {
  const {
    name = 'EGC_Track',
    description = 'Generated by EGC Analysis Workbench',
    color = '8,65,84',
    scale = 1,
    negate = false,
  } = trackMeta;
  const lines = [
    `track type=bedGraph name="${name}" description="${description}" visibility=full color=${color}`,
  ];
  const binned = binSignalSeries(values, binSize, 'sum');
  for (let i = 0; i < binned.length; i += 1) {
    const rawVal = binned[i];
    if (rawVal === 0) continue;
    const bedStart = baseStart1Based - 1 + i * binSize;
    const bedEnd = Math.min(baseStart1Based - 1 + values.length, bedStart + binSize);
    const scaled = rawVal * scale * (negate ? -1 : 1);
    const valStr = Number.isInteger(scaled) ? String(scaled) : scaled.toFixed(3);
    lines.push(`${chrom}\t${bedStart}\t${bedEnd}\t${valStr}`);
  }
  return `${lines.join('\n')}\n`;
}

/**
 * Lanczos log-gamma approximation for numerically stable Poisson tail probabilities.
 */
function logGamma(z) {
  const coef = [
    76.18009172947146,
    -86.50532032941677,
    24.01409824083091,
    -1.231739572450155,
    0.001208650973866179,
    -0.000005395239384953,
  ];
  let x = z;
  let y = z;
  let tmp = x + 5.5;
  tmp -= (x + 0.5) * Math.log(tmp);
  let ser = 1.000000000190015;
  for (let j = 0; j < coef.length; j += 1) {
    y += 1;
    ser += coef[j] / y;
  }
  return -tmp + Math.log((2.5066282746310005 * ser) / x);
}

/**
 * Exact Poisson upper-tail p-value P(X >= k | lambda) in log-space.
 */
export function poissonUpperTailP(k, lambda) {
  const count = Math.floor(k);
  if (count <= 0) return 1;
  const lam = Math.max(1e-6, lambda);
  if (count <= lam) {
    // Upper tail via direct sum of lower tail
    let lower = 0;
    for (let i = 0; i < count; i += 1) {
      lower += Math.exp(-lam + i * Math.log(lam) - logGamma(i + 1));
    }
    return Math.max(0, Math.min(1, 1 - lower));
  }
  // Upper tail sum directly from count until negligible
  let upper = 0;
  for (let i = count; i < count + 200; i += 1) {
    const term = Math.exp(-lam + i * Math.log(lam) - logGamma(i + 1));
    upper += term;
    if (term < 1e-16 && i > count + 5) break;
  }
  return Math.max(1e-300, Math.min(1, upper));
}

/**
 * Benjamini-Hochberg FDR adjustment returning step-up q-values in original order.
 */
export function benjaminiHochberg(pValues) {
  const m = pValues.length;
  if (m === 0) return [];
  const indexed = pValues.map((p, idx) => ({ p: Number.isFinite(p) ? p : 1, idx }));
  indexed.sort((a, b) => a.p - b.p);
  const qSorted = new Array(m);
  let minSoFar = 1;
  for (let i = m - 1; i >= 0; i -= 1) {
    const rank = i + 1;
    const rawQ = (indexed[i].p * m) / rank;
    minSoFar = Math.min(minSoFar, rawQ);
    qSorted[i] = Math.min(1, Math.max(0, minSoFar));
  }
  const out = new Array(m);
  for (let i = 0; i < m; i += 1) {
    out[indexed[i].idx] = qSorted[i];
  }
  return out;
}

/**
 * Compute Gaussian-smoothed array (normalized kernel sum = 1).
 */
export function smoothGaussian(raw, sigma) {
  const n = raw.length;
  if (sigma <= 0.2) {
    return raw.map((v) => Number(v));
  }
  const radius = Math.ceil(sigma * 4);
  const kernel = new Array(radius * 2 + 1);
  let kSum = 0;
  for (let k = -radius; k <= radius; k += 1) {
    const w = Math.exp(-(k * k) / (2 * sigma * sigma));
    kernel[k + radius] = w;
    kSum += w;
  }
  for (let i = 0; i < kernel.length; i += 1) {
    kernel[i] /= kSum;
  }

  const out = new Array(n).fill(0);
  for (let i = 0; i < n; i += 1) {
    let acc = 0;
    for (let k = -radius; k <= radius; k += 1) {
      const idx = i + k;
      if (idx >= 0 && idx < n) {
        acc += raw[idx] * kernel[k + radius];
      }
    }
    out[i] = acc;
  }
  return out;
}

function callStrandPeaks({
  raw,
  smoothed,
  strand,
  chrom,
  startCoord,
  exclusion,
  filter,
  upWidth,
  downWidth,
}) {
  const n = smoothed.length;
  const candidates = [];

  for (let i = 1; i < n - 1; i += 1) {
    const cur = smoothed[i];
    if (cur <= 0) continue;
    if (cur > smoothed[i - 1] && cur >= smoothed[i + 1]) {
      candidates.push({ offset: i, smoothedHeight: cur });
    }
  }

  // Greedy highest-smoothed-peak-first suppression within exclusion zone
  candidates.sort((a, b) => b.smoothedHeight - a.smoothedHeight || a.offset - b.offset);

  const blocked = new Uint8Array(n);
  const peaks = [];
  const exclRadius = Math.max(1, Math.floor(exclusion / 2));
  const bgFlankRadius = 80;

  // Trimmed ambient locus rate (bottom 90% excludes TF footprints over active promoters)
  const sortedRaw = [...raw].sort((a, b) => a - b);
  const cut90 = Math.max(1, Math.floor(sortedRaw.length * 0.90));
  let trimSum = 0;
  for (let i = 0; i < cut90; i += 1) trimSum += sortedRaw[i];
  const trim90Rate = trimSum / cut90;
  const capVal = Math.max(1, sortedRaw[Math.floor(sortedRaw.length * 0.85)] || 1);

  for (let c = 0; c < candidates.length; c += 1) {
    const cand = candidates[c];
    if (blocked[cand.offset]) continue;

    const blockStart = Math.max(0, cand.offset - (exclusion - 1));
    const blockEnd = Math.min(n - 1, cand.offset + (exclusion - 1));
    for (let b = blockStart; b <= blockEnd; b += 1) {
      blocked[b] = 1;
    }

    const pStartIdx = Math.max(0, cand.offset - upWidth);
    const pEndIdx = Math.min(n - 1, cand.offset + downWidth);
    const peakWidth = pEndIdx - pStartIdx + 1;
    let rawSum = 0;
    let weightedSum = 0;
    let weightedSq = 0;
    for (let j = pStartIdx; j <= pEndIdx; j += 1) {
      const cnt = raw[j];
      rawSum += cnt;
      weightedSum += cnt * j;
    }
    const meanIdx = rawSum > 0 ? weightedSum / rawSum : cand.offset;
    for (let j = pStartIdx; j <= pEndIdx; j += 1) {
      const cnt = raw[j];
      const diff = j - meanIdx;
      weightedSq += cnt * diff * diff;
    }
    const stddev = rawSum > 0 ? Math.sqrt(weightedSq / rawSum) : 0;

    // Local flanking background excluding immediate exonuclease peak footprint
    const flankStart = Math.max(0, cand.offset - bgFlankRadius);
    const flankEnd = Math.min(n - 1, cand.offset + bgFlankRadius);
    let flankSum = 0;
    let flankBp = 0;
    for (let j = flankStart; j <= flankEnd; j += 1) {
      if (j >= pStartIdx - 6 && j <= pEndIdx + 6) continue;
      // Trim neighbor peak summits using p85 locus cap
      flankSum += Math.min(raw[j], capVal);
      flankBp += 1;
    }
    const flankRate = flankBp > 0 ? flankSum / flankBp : trim90Rate;
    const rate = Math.max(0.05, 0.7 * trim90Rate + 0.3 * flankRate);
    const localBg = Math.max(0.25, rate * peakWidth);

    // GeneTrack `-F=<FILTER>`: outputs peaks with raw tag count > filter
    if (rawSum > filter) {
      peaks.push({
        id: `${strand === '+' ? 'W' : 'C'}_${startCoord + cand.offset}`,
        chrom,
        strand,
        offset: cand.offset,
        pos: startCoord + cand.offset,
        start: startCoord + Math.max(0, cand.offset - exclRadius),
        end: startCoord + Math.min(n - 1, cand.offset + exclRadius),
        score: rawSum,
        smoothedHeight: cand.smoothedHeight,
        stddev,
        localBg,
      });
    }
  }

  return peaks.sort((a, b) => a.pos - b.pos);
}

/**
 * Run EGC-genetrack Gaussian smoothing + strand-specific peak calling on F/R tag arrays.
 */
export function runGeneTrack({
  forward,
  reverse,
  chrom = 'chr1',
  startCoord = 1,
  sigma = 5,
  exclusion = 20,
  filter = 1,
  upWidth,
  downWidth,
}) {
  const halfExcl = Math.max(1, Math.floor(exclusion / 2));
  const up = upWidth ?? halfExcl;
  const down = downWidth ?? halfExcl;

  const smoothedForward = smoothGaussian(forward, sigma);
  const smoothedReverse = smoothGaussian(reverse, sigma);

  const watsonPeaks = callStrandPeaks({
    raw: forward,
    smoothed: smoothedForward,
    strand: '+',
    chrom,
    startCoord,
    exclusion,
    filter,
    upWidth: up,
    downWidth: down,
  });

  const crickPeaks = callStrandPeaks({
    raw: reverse,
    smoothed: smoothedReverse,
    strand: '-',
    chrom,
    startCoord,
    exclusion,
    filter,
    upWidth: up,
    downWidth: down,
  });

  return {
    smoothedForward,
    smoothedReverse,
    watsonPeaks,
    crickPeaks,
    allPeaks: [...watsonPeaks, ...crickPeaks].sort((a, b) => a.pos - b.pos),
  };
}

function buildDistanceHistogram(distances, upDistance, downDistance, binSize) {
  const safeBin = Math.max(1, binSize);
  const minVal = -upDistance;
  const maxVal = downDistance;
  const bins = [];
  for (let start = minVal; start <= maxVal; start += safeBin) {
    const end = Math.min(maxVal, start + safeBin - 1);
    bins.push({
      binStart: start,
      binEnd: end,
      binCenter: (start + end) / 2,
      label: safeBin === 1 ? `${start}` : `${start}..${end}`,
      count: 0,
      weight: 0,
    });
  }

  for (let i = 0; i < distances.length; i += 1) {
    const d = distances[i];
    const dist = typeof d === 'number' ? d : d.distance;
    const w = typeof d === 'number' ? 1 : (d.weight || 1);
    if (dist < minVal || dist > maxVal) continue;
    const idx = Math.min(bins.length - 1, Math.floor((dist - minVal) / safeBin));
    if (idx >= 0 && idx < bins.length) {
      bins[idx].count += 1;
      bins[idx].weight += w;
    }
  }
  return bins;
}

/**
 * Exact min-cost max-cardinality bipartite matching (Successive Shortest Augmenting Path / SPFA)
 * for EGC-genetrack `-m optimal`, minimizing total deviation from modal C-W spacing.
 */
function optimalBipartiteMatch(nW, nC, candidates, modeDistance) {
  if (nW === 0 || nC === 0 || candidates.length === 0) return [];
  // Nodes: S = 0, Watson 1..nW, Crick nW+1..nW+nC, T = nW+nC+1
  const S = 0;
  const T = nW + nC + 1;
  const V = T + 1;
  const adj = Array.from({ length: V }, () => []);

  const addEdge = (u, v, cap, cost, candIdx = -1) => {
    const a = { to: v, rev: adj[v].length, cap, cost, candIdx };
    const b = { to: u, rev: adj[u].length, cap: 0, cost: -cost, candIdx: -1 };
    adj[u].push(a);
    adj[v].push(b);
  };

  for (let wi = 0; wi < nW; wi += 1) addEdge(S, 1 + wi, 1, 0);
  for (let ci = 0; ci < nC; ci += 1) addEdge(1 + nW + ci, T, 1, 0);
  for (let idx = 0; idx < candidates.length; idx += 1) {
    const c = candidates[idx];
    // Primary objective: distance deviation from mode; small secondary bonus for stronger pairScore
    const cost = Math.abs(c.distance - modeDistance) - c.pairScore * 1e-5;
    addEdge(1 + c.wi, 1 + nW + c.ci, 1, cost, idx);
  }

  // Augment max flow (every unit of flow = 1 matched pair)
  const INF = 1e18;
  while (true) {
    const dist = new Array(V).fill(INF);
    const parentV = new Array(V).fill(-1);
    const parentE = new Array(V).fill(-1);
    const inQ = new Uint8Array(V);
    const queue = [S];
    dist[S] = 0;
    inQ[S] = 1;

    for (let head = 0; head < queue.length; head += 1) {
      const u = queue[head];
      inQ[u] = 0;
      for (let ei = 0; ei < adj[u].length; ei += 1) {
        const e = adj[u][ei];
        if (e.cap > 0 && dist[u] + e.cost + 1e-12 < dist[e.to]) {
          dist[e.to] = dist[u] + e.cost;
          parentV[e.to] = u;
          parentE[e.to] = ei;
          if (!inQ[e.to]) {
            queue.push(e.to);
            inQ[e.to] = 1;
          }
        }
      }
    }

    if (parentV[T] === -1) break;
    let cur = T;
    while (cur !== S) {
      const pv = parentV[cur];
      const pe = parentE[cur];
      const edge = adj[pv][pe];
      edge.cap -= 1;
      adj[cur][edge.rev].cap += 1;
      cur = pv;
    }
  }

  const chosen = [];
  for (let wi = 0; wi < nW; wi += 1) {
    const u = 1 + wi;
    for (let ei = 0; ei < adj[u].length; ei += 1) {
      const e = adj[u][ei];
      if (e.candIdx >= 0 && e.cap === 0) {
        chosen.push(candidates[e.candIdx]);
      }
    }
  }
  return chosen;
}

/**
 * Run EGC-genetrack CWPair Watson-Crick peak pairing across [-upDistance, +downDistance].
 * Supports methods 'optimal' | 'mode' | 'closest' | 'largest' and post-pairing -P / --max-qvalue filtering.
 */
export function runCWPair({
  watsonPeaks,
  crickPeaks,
  upDistance = 0,
  downDistance = 80,
  method = 'optimal',
  binSize = 1,
  pairFilter = 0,
  maxQvalue = null,
}) {
  const candidates = [];
  for (let wi = 0; wi < watsonPeaks.length; wi += 1) {
    const w = watsonPeaks[wi];
    for (let ci = 0; ci < crickPeaks.length; ci += 1) {
      const c = crickPeaks[ci];
      const dist = c.pos - w.pos;
      if (dist >= -upDistance && dist <= downDistance) {
        candidates.push({
          wi,
          ci,
          w,
          c,
          distance: dist,
          absDistance: Math.abs(dist),
          pairScore: w.score + c.score,
          weight: Math.min(w.score, c.score),
        });
      }
    }
  }

  const previewHistogram = buildDistanceHistogram(candidates, upDistance, downDistance, binSize);

  // Determine modal C-W distance from preview histogram
  let modeBin = null;
  for (let i = 0; i < previewHistogram.length; i += 1) {
    const b = previewHistogram[i];
    if (b.count === 0) continue;
    if (
      !modeBin ||
      b.weight > modeBin.weight ||
      (b.weight === modeBin.weight && b.count > modeBin.count) ||
      (b.weight === modeBin.weight && b.count === modeBin.count && Math.abs(b.binCenter) < Math.abs(modeBin.binCenter))
    ) {
      modeBin = b;
    }
  }
  const modeDistance = modeBin ? modeBin.binCenter : 26;

  let rawChosenCandidates = [];
  if (method === 'optimal') {
    rawChosenCandidates = optimalBipartiteMatch(
      watsonPeaks.length,
      crickPeaks.length,
      candidates,
      modeDistance
    );
  } else {
    const sorted = [...candidates];
    if (method === 'mode') {
      sorted.sort(
        (a, b) =>
          Math.abs(a.distance - modeDistance) - Math.abs(b.distance - modeDistance) ||
          b.pairScore - a.pairScore ||
          a.absDistance - b.absDistance
      );
    } else if (method === 'closest') {
      sorted.sort(
        (a, b) =>
          a.absDistance - b.absDistance ||
          b.pairScore - a.pairScore
      );
    } else {
      // 'largest'
      sorted.sort(
        (a, b) =>
          b.pairScore - a.pairScore ||
          Math.abs(a.distance - modeDistance) - Math.abs(b.distance - modeDistance)
      );
    }

    const usedW = new Set();
    const usedC = new Set();
    for (let i = 0; i < sorted.length; i += 1) {
      const cand = sorted[i];
      if (usedW.has(cand.wi) || usedC.has(cand.ci)) continue;
      usedW.add(cand.wi);
      usedC.add(cand.ci);
      rawChosenCandidates.push(cand);
    }
  }

  // Score each chosen pair with combined Poisson p-value & BH q-value
  const pairObjects = rawChosenCandidates.map((cand) => {
    const left = Math.min(cand.w.pos, cand.c.pos);
    const right = Math.max(cand.w.pos, cand.c.pos);
    const localBg = Math.max(0.5, (cand.w.localBg ?? 1) + (cand.c.localBg ?? 1));
    const pValue = poissonUpperTailP(cand.pairScore, localBg);
    return {
      wi: cand.wi,
      ci: cand.ci,
      id: `Pair_${cand.w.pos}_${cand.c.pos}`,
      chrom: cand.w.chrom,
      watson: cand.w,
      crick: cand.c,
      start: left,
      end: right,
      midpoint: Math.round((cand.w.pos + cand.c.pos) / 2),
      offsetMidpoint: Math.round((cand.w.offset + cand.c.offset) / 2),
      cwDistance: cand.distance,
      pairScore: cand.pairScore,
      localBg,
      pValue,
      qValue: pValue,
    };
  });

  if (pairObjects.length > 0) {
    const qVals = benjaminiHochberg(pairObjects.map((p) => p.pValue));
    for (let i = 0; i < pairObjects.length; i += 1) {
      pairObjects[i].qValue = qVals[i];
    }
  }

  // Post-pairing filtering (`-P` pairFilter and `--max-qvalue`)
  let scoreCutoff = 0;
  if (pairFilter > 0 && pairObjects.length > 0) {
    if (pairFilter >= 1) {
      scoreCutoff = pairFilter;
    } else {
      const scores = pairObjects.map((p) => p.pairScore).sort((a, b) => a - b);
      const p95Idx = Math.min(scores.length - 1, Math.floor(0.95 * (scores.length - 1)));
      scoreCutoff = pairFilter * scores[p95Idx];
    }
  }

  const pairs = [];
  const filteredPairs = [];
  const filteredPairPeakIndices = new Set();
  const usedW = new Set();
  const usedC = new Set();
  let filteredCount = 0;

  for (let i = 0; i < pairObjects.length; i += 1) {
    const p = pairObjects[i];
    const failsScore = pairFilter > 0 && p.pairScore <= scoreCutoff;
    const failsQ = maxQvalue !== null && maxQvalue !== undefined && maxQvalue < 1 && p.qValue > maxQvalue;
    if (failsScore || failsQ) {
      filteredCount += 1;
      filteredPairPeakIndices.add(`W:${p.wi}`);
      filteredPairPeakIndices.add(`C:${p.ci}`);
      filteredPairs.push({
        ...p,
        filterReason: failsScore && failsQ ? 'both' : (failsScore ? 'pairScore' : 'qvalue'),
      });
    } else {
      usedW.add(p.wi);
      usedC.add(p.ci);
      pairs.push(p);
    }
  }

  pairs.sort((a, b) => a.midpoint - b.midpoint);
  filteredPairs.sort((a, b) => a.midpoint - b.midpoint);

  const orphans = [];
  for (let wi = 0; wi < watsonPeaks.length; wi += 1) {
    if (!usedW.has(wi)) {
      const wasFiltered = filteredPairPeakIndices.has(`W:${wi}`);
      const hasAnyCandidate = candidates.some((c) => c.wi === wi);
      orphans.push({
        ...watsonPeaks[wi],
        reason: wasFiltered
          ? 'filtered_post_pairing'
          : (hasAnyCandidate ? 'outcompeted_in_pairing' : 'no_crick_within_window'),
      });
    }
  }
  for (let ci = 0; ci < crickPeaks.length; ci += 1) {
    if (!usedC.has(ci)) {
      const wasFiltered = filteredPairPeakIndices.has(`C:${ci}`);
      const hasAnyCandidate = candidates.some((c) => c.ci === ci);
      orphans.push({
        ...crickPeaks[ci],
        reason: wasFiltered
          ? 'filtered_post_pairing'
          : (hasAnyCandidate ? 'outcompeted_in_pairing' : 'no_watson_within_window'),
      });
    }
  }
  orphans.sort((a, b) => a.pos - b.pos);

  const finalHistogram = buildDistanceHistogram(
    pairs.map((p) => ({ distance: p.cwDistance, weight: p.pairScore })),
    upDistance,
    downDistance,
    binSize
  );

  const totalPeaks = watsonPeaks.length + crickPeaks.length;
  const pairedPeaksCount = pairs.length * 2;
  return {
    pairs,
    filteredPairs,
    rawPairCount: pairObjects.length,
    scoreCutoff,
    orphans,
    candidatesCount: candidates.length,
    previewHistogram,
    finalHistogram,
    modeDistance,
    filteredCount,
    stats: {
      watsonCount: watsonPeaks.length,
      crickCount: crickPeaks.length,
      pairCount: pairs.length,
      rawPairCount: pairObjects.length,
      orphanCount: orphans.length,
      filteredCount,
      pairedFraction: totalPeaks > 0 ? pairedPeaksCount / totalPeaks : 0,
      medianCwDist:
        pairs.length > 0
          ? [...pairs].sort((a, b) => a.cwDistance - b.cwDistance)[Math.floor(pairs.length / 2)].cwDistance
          : null,
    },
  };
}

function medianFloat(arr) {
  if (!arr || arr.length === 0) return 0;
  const s = [...arr].sort((a, b) => a - b);
  const mid = Math.floor(s.length / 2);
  return s.length % 2 === 1 ? s[mid] : (s[mid - 1] + s[mid]) / 2;
}

function normalizeRepPeak(raw, replicateId, idx) {
  const mid = Math.round(raw.midpoint ?? raw.pos ?? Math.round(((raw.start || 0) + (raw.end || 0)) / 2));
  const val = Number(raw.pairScore ?? raw.value ?? raw.score ?? 1);
  return {
    id: raw.id || `R${replicateId}_${mid}_${idx}`,
    chrom: raw.chrom || 'chr1',
    midpoint: mid,
    offsetMidpoint: raw.offsetMidpoint ?? null,
    value: Number.isFinite(val) ? val : 1,
    cwDistance: raw.cwDistance ?? raw.distance ?? 0,
    replicateId,
  };
}

/**
 * EGC-genetrack v3.0.0 two-replicate peak matching + DESeq2 / legacy normalization.
 */
export function runRepMatch({
  rep1Pairs = [],
  rep2Pairs = [],
  distance = 50,
  method = 'closest',
  numRequired = 2,
  normalization = 'deseq',
  orderIndependent = true,
}) {
  const r1All = rep1Pairs.map((p, i) => normalizeRepPeak(p, 1, i));
  const r2All = rep2Pairs.map((p, i) => normalizeRepPeak(p, 2, i));

  // Partition strictly by chromosome
  const chroms = new Set();
  r1All.forEach((p) => chroms.add(p.chrom));
  r2All.forEach((p) => chroms.add(p.chrom));

  const matchedTwoRep = [];
  const orphans = [];

  const sortedChroms = [...chroms].sort((a, b) => a.localeCompare(b, undefined, { numeric: true }));

  for (let ci = 0; ci < sortedChroms.length; ci += 1) {
    const chrom = sortedChroms[ci];
    const p1 = r1All.filter((p) => p.chrom === chrom);
    const p2 = r2All.filter((p) => p.chrom === chrom);
    const used1 = new Uint8Array(p1.length);
    const used2 = new Uint8Array(p2.length);

    const pickBestPartner = (seed, candidatesArr, usedArr) => {
      let bestIdx = -1;
      let bestDist = Infinity;
      let bestVal = -Infinity;
      for (let j = 0; j < candidatesArr.length; j += 1) {
        if (usedArr[j]) continue;
        const cand = candidatesArr[j];
        const dist = Math.abs(cand.midpoint - seed.midpoint);
        if (dist > distance) continue;
        if (method === 'largest') {
          if (
            cand.value > bestVal ||
            (cand.value === bestVal && dist < bestDist)
          ) {
            bestIdx = j;
            bestDist = dist;
            bestVal = cand.value;
          }
        } else {
          // 'closest'
          if (
            dist < bestDist ||
            (dist === bestDist && cand.value > bestVal)
          ) {
            bestIdx = j;
            bestDist = dist;
            bestVal = cand.value;
          }
        }
      }
      return bestIdx;
    };

    if (orderIndependent) {
      // Pool peaks globally by descending value, breaking ties by midpoint & replicate
      const pool = [
        ...p1.map((pk, idx) => ({ rep: 1, idx, pk })),
        ...p2.map((pk, idx) => ({ rep: 2, idx, pk })),
      ].sort(
        (a, b) =>
          b.pk.value - a.pk.value ||
          a.pk.midpoint - b.pk.midpoint ||
          a.rep - b.rep
      );

      for (let s = 0; s < pool.length; s += 1) {
        const item = pool[s];
        if (item.rep === 1 && used1[item.idx]) continue;
        if (item.rep === 2 && used2[item.idx]) continue;

        if (item.rep === 1) {
          const partnerIdx = pickBestPartner(item.pk, p2, used2);
          if (partnerIdx >= 0) {
            used1[item.idx] = 1;
            used2[partnerIdx] = 1;
            matchedTwoRep.push({ chrom, rep1: item.pk, rep2: p2[partnerIdx], status: 'consensus' });
          }
        } else {
          const partnerIdx = pickBestPartner(item.pk, p1, used1);
          if (partnerIdx >= 0) {
            used2[item.idx] = 1;
            used1[partnerIdx] = 1;
            matchedTwoRep.push({ chrom, rep1: p1[partnerIdx], rep2: item.pk, status: 'consensus' });
          }
        }
      }
    } else {
      // Replicate 1 order
      const r1Idx = p1.map((_, idx) => idx).sort((a, b) => p1[b].value - p1[a].value || p1[a].midpoint - p1[b].midpoint);
      for (let s = 0; s < r1Idx.length; s += 1) {
        const i1 = r1Idx[s];
        if (used1[i1]) continue;
        const partnerIdx = pickBestPartner(p1[i1], p2, used2);
        if (partnerIdx >= 0) {
          used1[i1] = 1;
          used2[partnerIdx] = 1;
          matchedTwoRep.push({ chrom, rep1: p1[i1], rep2: p2[partnerIdx], status: 'consensus' });
        }
      }
    }

    for (let i = 0; i < p1.length; i += 1) {
      if (!used1[i]) orphans.push(p1[i]);
    }
    for (let i = 0; i < p2.length; i += 1) {
      if (!used2[i]) orphans.push(p2[i]);
    }
  }

  // Compute DESeq2 median-of-ratios or legacy matched-median size factors (sf1, sf2)
  let sf1 = 1;
  let sf2 = 1;
  const completePairs = matchedTwoRep.filter((g) => g.rep1.value > 0 && g.rep2.value > 0);
  if (completePairs.length > 0) {
    if (normalization === 'legacy') {
      const m1 = medianFloat(completePairs.map((g) => g.rep1.value));
      const m2 = medianFloat(completePairs.map((g) => g.rep2.value));
      const gMed = (m1 + m2) / 2;
      sf1 = m1 > 0 ? gMed / m1 : 1;
      sf2 = m2 > 0 ? gMed / m2 : 1;
    } else {
      // 'deseq' median-of-ratios
      const ratios1 = [];
      const ratios2 = [];
      for (let i = 0; i < completePairs.length; i += 1) {
        const v1 = completePairs[i].rep1.value;
        const v2 = completePairs[i].rep2.value;
        const gm = Math.sqrt(v1 * v2);
        ratios1.push(v1 / gm);
        ratios2.push(v2 / gm);
      }
      const rawS1 = medianFloat(ratios1);
      const rawS2 = medianFloat(ratios2);
      const sMed = (rawS1 + rawS2) / 2;
      sf1 = rawS1 > 0 && sMed > 0 ? sMed / rawS1 : 1;
      sf2 = rawS2 > 0 && sMed > 0 ? sMed / rawS2 : 1;
    }
  }

  const finalGroups = matchedTwoRep.map((g, idx) => {
    const mid = Math.round((g.rep1.midpoint + g.rep2.midpoint) / 2);
    const deltaBp = Math.abs(g.rep2.midpoint - g.rep1.midpoint);
    const rep1Norm = g.rep1.value * sf1;
    const rep2Norm = g.rep2.value * sf2;
    return {
      id: `RM_${g.chrom}_${mid}_${idx}`,
      chrom: g.chrom,
      midpoint: mid,
      deltaBp,
      status: 'consensus',
      rep1: g.rep1,
      rep2: g.rep2,
      rep1Norm,
      rep2Norm,
      normSum: rep1Norm + rep2Norm,
    };
  });

  const finalOrphans = [];
  for (let i = 0; i < orphans.length; i += 1) {
    const o = orphans[i];
    if (numRequired <= 1) {
      const isR1 = o.replicateId === 1;
      const rNorm = o.value * (isR1 ? sf1 : sf2);
      finalGroups.push({
        id: `RM_${o.chrom}_${o.midpoint}_single_${i}`,
        chrom: o.chrom,
        midpoint: o.midpoint,
        deltaBp: null,
        status: isR1 ? 'rep1_only' : 'rep2_only',
        rep1: isR1 ? o : null,
        rep2: isR1 ? null : o,
        rep1Norm: isR1 ? rNorm : 0,
        rep2Norm: isR1 ? 0 : rNorm,
        normSum: rNorm,
      });
    } else {
      finalOrphans.push(o);
    }
  }

  finalGroups.sort((a, b) => a.chrom.localeCompare(b.chrom, undefined, { numeric: true }) || a.midpoint - b.midpoint);
  finalOrphans.sort((a, b) => a.chrom.localeCompare(b.chrom, undefined, { numeric: true }) || a.midpoint - b.midpoint);

  const deltas = matchedTwoRep.map((g) => Math.abs(g.rep2.midpoint - g.rep1.midpoint));
  const medianDeltaBp = deltas.length > 0 ? medianFloat(deltas) : null;

  return {
    groups: finalGroups,
    orphans: finalOrphans,
    stats: {
      rep1Count: r1All.length,
      rep2Count: r2All.length,
      matchedCount: matchedTwoRep.length,
      unionCount: finalGroups.length,
      orphanCount: finalOrphans.length,
      sf1,
      sf2,
      medianDeltaBp,
    },
  };
}

/**
 * Serialize RepMatch consensus groups to 9-column GFF3 (summary.gff).
 */
export function toRepMatchSummaryGff(groups) {
  const lines = ['##gff-version 3'];
  for (let i = 0; i < groups.length; i += 1) {
    const g = groups[i];
    const reps = g.status === 'consensus' ? 2 : 1;
    const dAttr = g.deltaBp !== null ? `;delta_bp=${g.deltaBp}` : '';
    lines.push(
      `${g.chrom}\trepmatch\tmatched_peak\t${g.midpoint}\t${g.midpoint}\t${g.normSum.toFixed(1)}\t.\t.\tid=${g.id};replicates=${reps};status=${g.status}${dAttr}`
    );
  }
  return `${lines.join('\n')}\n`;
}

/**
 * Serialize RepMatch detailed multi-replicate table (detail.txt).
 */
export function toRepMatchDetailTxt(groups) {
  const lines = [
    'chrom\tmidpoint\tstatus\tdelta_bp\trep1_mid\trep1_raw\trep1_norm\trep2_mid\trep2_raw\trep2_norm',
  ];
  for (let i = 0; i < groups.length; i += 1) {
    const g = groups[i];
    lines.push(
      `${g.chrom}\t${g.midpoint}\t${g.status}\t${g.deltaBp !== null ? g.deltaBp : 'NA'}\t${g.rep1 ? g.rep1.midpoint : 'NA'}\t${g.rep1 ? g.rep1.value : 0}\t${g.rep1Norm.toFixed(2)}\t${g.rep2 ? g.rep2.midpoint : 'NA'}\t${g.rep2 ? g.rep2.value : 0}\t${g.rep2Norm.toFixed(2)}`
    );
  }
  return `${lines.join('\n')}\n`;
}

/**
 * Bin a 1D numeric signal array into fixed-width bins.
 */
export function binSignalSeries(arr, binSize = 1, mode = 'sum') {
  if (binSize <= 1) return arr.slice();
  const out = [];
  for (let i = 0; i < arr.length; i += binSize) {
    let sum = 0;
    let count = 0;
    const end = Math.min(arr.length, i + binSize);
    for (let j = i; j < end; j += 1) {
      sum += arr[j];
      count += 1;
    }
    out.push(mode === 'mean' && count > 0 ? sum / count : sum);
  }
  return out;
}

/**
 * Shift forward (+4) and reverse (-5) strand arrays with zero-padding at boundaries.
 */
export function shiftStrandArrays(forward, reverse, fwdShift = 4, revShift = -5) {
  const n = forward.length;
  const shiftedFwd = new Array(n).fill(0);
  const shiftedRev = new Array(n).fill(0);
  for (let i = 0; i < n; i += 1) {
    const fTarget = i + fwdShift;
    if (fTarget >= 0 && fTarget < n) shiftedFwd[fTarget] += forward[i];
    const rTarget = i + revShift;
    if (rTarget >= 0 && rTarget < n) shiftedRev[rTarget] += reverse[i];
  }
  return { forward: shiftedFwd, reverse: shiftedRev };
}

/**
 * Compute percentile value (0..100) over a numeric array.
 * Uses positive values if available so sparse matrices don't collapse to 0 at low percentiles.
 */
export function computeContrastCap(values, percentile = 95) {
  if (!values || values.length === 0) return 1;
  const positives = [];
  let maxVal = 0;
  for (let i = 0; i < values.length; i += 1) {
    const v = values[i];
    if (v > maxVal) maxVal = v;
    if (v > 0) positives.push(v);
  }
  if (positives.length === 0) return 1;
  positives.sort((a, b) => a - b);
  const clamped = Math.max(1, Math.min(100, percentile));
  if (clamped >= 100) return Math.max(0.001, maxVal);
  const idx = Math.min(
    positives.length - 1,
    Math.max(0, Math.floor((clamped / 100) * (positives.length - 1)))
  );
  return Math.max(0.001, positives[idx]);
}

/**
 * Sort pileup rows consistently by requested metric across motif and TSS cohorts.
 */
export function sortPileupRows(rows, sortBy = 'total') {
  const copy = [...rows];
  if (sortBy === 'motifScore' || sortBy === 'pval') {
    copy.sort(
      (a, b) =>
        (a.pval !== undefined && b.pval !== undefined ? a.pval - b.pval : (b.motifScore ?? b.score ?? 0) - (a.motifScore ?? a.score ?? 0)) ||
        (b.totalSignal ?? 0) - (a.totalSignal ?? 0)
    );
  } else if (sortBy === 'peaks' || sortBy === 'totalPeaks') {
    copy.sort(
      (a, b) =>
        (b.totalPeaks ?? 0) - (a.totalPeaks ?? 0) ||
        (b.totalSignal ?? 0) - (a.totalSignal ?? 0)
    );
  } else if (sortBy === 'expression' || sortBy === 'tssScore') {
    copy.sort(
      (a, b) =>
        (b.score ?? 0) - (a.score ?? 0) ||
        (b.totalSignal ?? 0) - (a.totalSignal ?? 0)
    );
  } else if (sortBy === 'asymmetry') {
    copy.sort(
      (a, b) =>
        (b.asymmetry ?? 0) - (a.asymmetry ?? 0) ||
        (b.totalSignal ?? 0) - (a.totalSignal ?? 0)
    );
  } else {
    // 'total'
    copy.sort(
      (a, b) =>
        (b.totalSignal ?? 0) - (a.totalSignal ?? 0) ||
        (b.totalPeaks ?? 0) - (a.totalPeaks ?? 0)
    );
  }
  return copy;
}

/**
 * Compute per-position A/C/G/T base frequencies across aligned genomic sequences.
 */
export function computeBaseFrequencies(rows) {
  if (!rows || rows.length === 0) return [];
  const sampleSeq = rows[0].seq || rows[0].seq101 || '';
  const len = sampleSeq.length;
  if (len === 0) return [];
  const freqs = new Array(len);
  const n = rows.length;
  for (let i = 0; i < len; i += 1) {
    let a = 0;
    let c = 0;
    let g = 0;
    let t = 0;
    for (let r = 0; r < n; r += 1) {
      const seq = rows[r].seq || rows[r].seq101 || '';
      const ch = seq[i];
      if (ch === 'A') a += 1;
      else if (ch === 'C') c += 1;
      else if (ch === 'G') g += 1;
      else if (ch === 'T') t += 1;
    }
    freqs[i] = { A: a / n, C: c / n, G: g / n, T: t / n };
  }
  return freqs;
}

/**
 * Serialize horizontal ScriptManager tag-pileup (.out) composite matrix expected by CEGRcode/GenoPlotter.
 */
export function toScriptManagerCompositeOut({ title = '', xOffsets = [], rows = [] }) {
  const header = `${title}\t${xOffsets.join('\t')}`;
  const lines = [header];
  for (let i = 0; i < rows.length; i += 1) {
    const row = rows[i];
    const formatted = (row.values || []).map((v) =>
      Number.isInteger(v) ? String(v) : Number(v).toFixed(4)
    );
    lines.push(`${row.label}\t${formatted.join('\t')}`);
  }
  return `${lines.join('\n')}\n`;
}

/**
 * Centered sliding-window moving average for composite profiles (mirrors GenoPlotter smoothing).
 */
export function smoothMovingAverage(values, windowSizeBins = 1) {
  if (!values || values.length === 0 || windowSizeBins <= 1) {
    return values ? values.slice() : [];
  }
  const n = values.length;
  const half = Math.floor(windowSizeBins / 2);
  const out = new Array(n);
  for (let i = 0; i < n; i += 1) {
    const start = Math.max(0, i - half);
    const end = Math.min(n - 1, i + half);
    let sum = 0;
    for (let j = start; j <= end; j += 1) {
      sum += values[j];
    }
    out[i] = sum / (end - start + 1);
  }
  return out;
}

/**
 * Blend normalized Antisense (-, red 255,0,0) and Sense (+, blue 0,0,255) intensities
 * onto a crisp white background so equal overlap produces pure purple (128, 0, 128).
 */
export function mixRedBlueHeatmapColor(rIn, bIn) {
  const r = Math.max(0, Math.min(1, rIn));
  const b = Math.max(0, Math.min(1, bIn));
  const tot = r + b;
  if (tot <= 0) return [255, 255, 255];
  const wr = r / tot;
  const wb = b / tot;
  const pureR = 255 * wr;
  const pureB = 255 * wb;
  const alpha = Math.max(r, b);
  return [
    Math.round(255 * (1 - alpha) + pureR * alpha),
    Math.round(255 * (1 - alpha)),
    Math.round(255 * (1 - alpha) + pureB * alpha),
  ];
}

export default {
  toScidxTab,
  toGenetrackGff,
  toCwpairDetailedTxt,
  toCwpairOrphansTxt,
  toCwpairSimpleGff,
  toRepMatchSummaryGff,
  toRepMatchDetailTxt,
  toCdtMatrix,
  toScriptManagerCompositeOut,
  toFasta,
  toBed,
  toBedGraph,
  poissonUpperTailP,
  benjaminiHochberg,
  smoothGaussian,
  smoothMovingAverage,
  runGeneTrack,
  runCWPair,
  runRepMatch,
  binSignalSeries,
  shiftStrandArrays,
  computeContrastCap,
  sortPileupRows,
  computeBaseFrequencies,
  mixRedBlueHeatmapColor,
};

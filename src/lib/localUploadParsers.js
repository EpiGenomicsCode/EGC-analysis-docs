/**
 * Pure-JS client-side bioinformatics parsers for browser-local file uploads.
 * Supports ScriptManager .scidx/.tab, UCSC .bedGraph, GeneTrack/CWPair .gff/.gff3,
 * 3-6 col .bed, ScriptManager .cdt, GenoPlotter .out, and multi-FASTA (.fa/.fasta).
 *
 * Zero network calls, zero browser-only globals; safe in Node SSR and JSC tests.
 */

const MAX_LOCUS_SPAN_BP = 2000;

function stripBomAndSplitLines(text) {
  if (typeof text !== 'string' || !text.trim()) {
    throw new Error('Uploaded file is empty.');
  }
  const clean = text.charCodeAt(0) === 0xfeff ? text.slice(1) : text;
  return clean.split(/\r?\n/);
}

/**
 * Extract peak-centered <= 2 kb window from dense chromosome signal map
 * if the uploaded scIDX/BedGraph spans a wider genomic region.
 */
function windowLocusSignal(chrom, fwdMap, revMap, minPos, maxPos) {
  const fullSpan = maxPos - minPos + 1;
  let winStart = minPos;
  let winEnd = maxPos;
  let autoWindowed = false;

  if (fullSpan > MAX_LOCUS_SPAN_BP) {
    autoWindowed = true;
    // Locate coordinate with strongest local +/-20bp density
    const positions = [];
    for (const k of fwdMap.keys()) positions.push(k);
    for (const k of revMap.keys()) positions.push(k);
    positions.sort((a, b) => a - b);

    let bestPos = minPos + Math.floor(fullSpan / 2);
    let bestLocal = -1;
    // Sliding check on unique nonzero coordinates
    const seen = new Set();
    for (let i = 0; i < positions.length; i += 1) {
      const p = positions[i];
      if (seen.has(p)) continue;
      seen.add(p);
      let acc = 0;
      for (let d = -25; d <= 25; d += 1) {
        acc += (fwdMap.get(p + d) || 0) + (revMap.get(p + d) || 0);
      }
      if (acc > bestLocal) {
        bestLocal = acc;
        bestPos = p;
      }
    }
    winStart = Math.max(minPos, bestPos - 500);
    winEnd = Math.min(maxPos, winStart + 1000);
    if (winEnd - winStart < 800 && minPos < winEnd - 800) {
      winStart = Math.max(minPos, winEnd - 1000);
    }
  }

  const len = winEnd - winStart + 1;
  const rep1Fwd = new Array(len).fill(0);
  const rep1Rev = new Array(len).fill(0);

  for (const [pos, val] of fwdMap.entries()) {
    if (pos >= winStart && pos <= winEnd) {
      rep1Fwd[pos - winStart] += val;
    }
  }
  for (const [pos, val] of revMap.entries()) {
    if (pos >= winStart && pos <= winEnd) {
      rep1Rev[pos - winStart] += val;
    }
  }

  return {
    chrom,
    start: winStart,
    end: winEnd,
    rep1Fwd,
    rep1Rev,
    autoWindowed,
    originalSpan: fullSpan,
  };
}

/**
 * Parse 5-column ScriptManager scIDX (.scidx / .tab) or 4-column UCSC BedGraph (.bedGraph / .bg).
 */
export function parseScidxOrBedGraph(text) {
  const lines = stripBomAndSplitLines(text);
  const byChrom = new Map();
  let scidxHits = 0;
  let bgHits = 0;

  const ensureChrom = (chrom) => {
    if (!byChrom.has(chrom)) {
      byChrom.set(chrom, {
        fwd: new Map(),
        rev: new Map(),
        minPos: Infinity,
        maxPos: -Infinity,
        totalSignal: 0,
      });
    }
    return byChrom.get(chrom);
  };

  for (let i = 0; i < lines.length; i += 1) {
    const line = lines[i].trim();
    if (!line || line.startsWith('#')) continue;
    const lower = line.toLowerCase();
    if (lower.startsWith('track ') || lower.startsWith('browser ') || lower.startsWith('chrom\t')) continue;

    const cols = line.split(/\s+/);
    if (cols.length >= 5) {
      const idx = Number(cols[1]);
      const fwd = Number(cols[2]);
      const rev = Number(cols[3]);
      if (Number.isFinite(idx) && Number.isFinite(fwd) && Number.isFinite(rev)) {
        scidxHits += 1;
        const pos = Math.round(idx);
        const rec = ensureChrom(cols[0]);
        const fVal = Math.max(0, fwd);
        const rVal = Math.max(0, rev);
        if (fVal > 0) rec.fwd.set(pos, (rec.fwd.get(pos) || 0) + fVal);
        if (rVal > 0) rec.rev.set(pos, (rec.rev.get(pos) || 0) + rVal);
        rec.minPos = Math.min(rec.minPos, pos);
        rec.maxPos = Math.max(rec.maxPos, pos);
        rec.totalSignal += fVal + rVal;
        continue;
      }
    }

    if (cols.length >= 4) {
      const s0 = Number(cols[1]);
      const e0 = Number(cols[2]);
      const val = Number(cols[3]);
      if (Number.isFinite(s0) && Number.isFinite(e0) && Number.isFinite(val) && e0 > s0) {
        bgHits += 1;
        const rec = ensureChrom(cols[0]);
        const start1 = Math.max(1, Math.round(s0) + 1);
        const end1 = Math.round(e0);
        // Guard against single huge empty bedGraph spans (>200 kb interval)
        const clampedEnd = Math.min(end1, start1 + 5000);
        const absVal = Math.abs(val);
        for (let p = start1; p <= clampedEnd; p += 1) {
          if (val >= 0) {
            rec.fwd.set(p, (rec.fwd.get(p) || 0) + absVal);
          } else {
            rec.rev.set(p, (rec.rev.get(p) || 0) + absVal);
          }
        }
        rec.minPos = Math.min(rec.minPos, start1);
        rec.maxPos = Math.max(rec.maxPos, clampedEnd);
        rec.totalSignal += absVal * (clampedEnd - start1 + 1);
      }
    }
  }

  if (scidxHits === 0 && bgHits === 0) {
    throw new Error(
      'Could not parse as scIDX (5-col: chrom, index, forward, reverse, value) or BedGraph (4-col: chrom, start, end, value).'
    );
  }

  // Pick chromosome with highest total signal
  let bestChrom = null;
  let bestRec = null;
  for (const [chrom, rec] of byChrom.entries()) {
    if (!bestRec || rec.totalSignal > bestRec.totalSignal) {
      bestChrom = chrom;
      bestRec = rec;
    }
  }

  if (!bestChrom || !Number.isFinite(bestRec.minPos)) {
    throw new Error('No numeric intervals found in uploaded scIDX/BedGraph file.');
  }

  const windowed = windowLocusSignal(
    bestChrom,
    bestRec.fwd,
    bestRec.rev,
    bestRec.minPos,
    bestRec.maxPos
  );

  return {
    ...windowed,
    format: scidxHits >= bgHits ? 'scidx' : 'bedGraph',
    recordCount: scidxHits + bgHits,
  };
}

/**
 * Parse 9-column GeneTrack/CWPair GFF/GFF3 or 3-6+ column BED peak files.
 */
export function parsePeakGffOrBed(text) {
  const lines = stripBomAndSplitLines(text);
  const peaks = [];
  const chromSet = new Set();
  let format = 'gff';

  for (let i = 0; i < lines.length; i += 1) {
    const line = lines[i].trim();
    if (!line || line.startsWith('#')) continue;
    const lower = line.toLowerCase();
    if (lower.startsWith('track ') || lower.startsWith('browser ') || lower.startsWith('chrom\t')) continue;

    const cols = line.includes('\t') ? line.split('\t') : line.split(/\s+/);

    if (cols.length >= 9) {
      const start = Number(cols[3]);
      const end = Number(cols[4]);
      if (!Number.isFinite(start) || !Number.isFinite(end)) continue;
      format = 'gff';
      const rawScore = cols[5] === '.' ? 1 : Number(cols[5]);
      const value = Number.isFinite(rawScore) ? rawScore : 1;
      const strand = ['+', '-', '.'].includes(cols[6]) ? cols[6] : '.';
      const attrs = cols[8] || '';
      const idxMatch = attrs.match(/(?:^|;)\s*(?:index|summit)\s*=\s*(-?\d+)/i);
      const cwMatch = attrs.match(/(?:^|;)\s*(?:cw_dist(?:ance)?)\s*=\s*(-?\d+)/i);
      const midpoint = idxMatch ? Number(idxMatch[1]) : Math.round((start + end) / 2);
      const cwDistance = cwMatch ? Number(cwMatch[1]) : 0;

      chromSet.add(cols[0]);
      peaks.push({
        id: `GFF_${cols[0]}_${midpoint}_${peaks.length}`,
        chrom: cols[0],
        start: Math.round(start),
        end: Math.round(end),
        midpoint: Math.round(midpoint),
        pos: Math.round(midpoint),
        value,
        score: value,
        pairScore: value,
        strand,
        cwDistance,
      });
      continue;
    }

    if (cols.length >= 3) {
      const start0 = Number(cols[1]);
      const end0 = Number(cols[2]);
      if (!Number.isFinite(start0) || !Number.isFinite(end0)) continue;
      format = 'bed';
      const name = cols[3] && cols[3] !== '.' ? cols[3] : `BED_${peaks.length + 1}`;
      const score = cols[4] !== undefined && cols[4] !== '.' && Number.isFinite(Number(cols[4]))
        ? Number(cols[4])
        : 1;
      const strand = cols[5] && ['+', '-', '.'].includes(cols[5]) ? cols[5] : '.';
      const start1 = Math.round(start0) + 1;
      const end1 = Math.max(start1, Math.round(end0));
      const midpoint = Math.round((start1 + end1) / 2);

      chromSet.add(cols[0]);
      peaks.push({
        id: `${name}_${midpoint}`,
        name,
        chrom: cols[0],
        start: start1,
        end: end1,
        midpoint,
        pos: midpoint,
        value: score,
        score,
        pairScore: score,
        strand,
        cwDistance: 0,
      });
    }
  }

  if (peaks.length === 0) {
    throw new Error('No valid 9-column GFF/GFF3 or BED (>=3 column) peak intervals found.');
  }

  return {
    peaks,
    format,
    chroms: [...chromSet],
  };
}

/**
 * Parse ScriptManager / Java TreeView CDT (.cdt) tag matrix.
 */
export function parseCdtMatrix(text) {
  const lines = stripBomAndSplitLines(text).filter((l) => l.trim().length > 0);
  if (lines.length < 2) {
    throw new Error('CDT file must contain a header row and at least one signal row.');
  }

  const headerCols = lines[0].split('\t');
  if (headerCols.length < 5) {
    throw new Error('Expected tab-delimited CDT header (GID, NAME, offset columns...).');
  }

  // Detect optional GWEIGHT / extra metadata columns by finding first numeric offset header
  let firstDataCol = 2;
  for (let c = 2; c < Math.min(headerCols.length, 6); c += 1) {
    const tok = headerCols[c].split('..')[0];
    if (Number.isFinite(Number(tok))) {
      firstDataCol = c;
      break;
    }
  }

  const offsets = headerCols.slice(firstDataCol).map((tok, idx) => {
    const parts = tok.split('..').map(Number);
    if (parts.length === 2 && Number.isFinite(parts[0]) && Number.isFinite(parts[1])) {
      return (parts[0] + parts[1]) / 2;
    }
    const single = Number(tok);
    return Number.isFinite(single) ? single : idx - Math.floor((headerCols.length - firstDataCol) / 2);
  });

  const rows = [];
  for (let r = 1; r < lines.length; r += 1) {
    const cols = lines[r].split('\t');
    if (cols[0] === 'EWEIGHT' || cols[0] === 'AID' || cols.length <= firstDataCol) continue;
    const values = new Array(offsets.length);
    let totalSignal = 0;
    for (let c = 0; c < offsets.length; c += 1) {
      const v = Number(cols[firstDataCol + c]);
      const clean = Number.isFinite(v) ? v : 0;
      values[c] = clean;
      totalSignal += Math.abs(clean);
    }
    rows.push({
      id: cols[0] || `Row_${r}`,
      name: cols[1] || cols[0] || `Row_${r}`,
      values,
      totalSignal,
    });
  }

  if (rows.length === 0) {
    throw new Error('CDT file contained header columns but zero valid signal rows.');
  }

  const binSize = offsets.length >= 2 ? Math.max(1, Math.round(Math.abs(offsets[1] - offsets[0]))) : 1;
  const halfWindow = Math.round(Math.max(Math.abs(offsets[0] || 100), Math.abs(offsets[offsets.length - 1] || 100)));

  return {
    format: 'cdt',
    offsets,
    binSize,
    halfWindow,
    rows,
  };
}

/**
 * Parse GenoPlotter / ScriptManager horizontal composite (.out) file.
 */
export function parseCompositeOut(text) {
  const lines = stripBomAndSplitLines(text).filter((l) => l.trim().length > 0 && !l.trim().startsWith('#'));
  if (lines.length < 2) {
    throw new Error('Composite .out file must contain a header coordinate row and at least one trace row.');
  }

  const headerParts = lines[0].split('\t');
  if (headerParts.length < 4) {
    throw new Error('Expected tab-delimited composite .out format (title\\t-100\\t...\\t100).');
  }

  const xOffsets = headerParts.slice(1).map((tok) => Number(tok.trim()));
  if (xOffsets.some((v) => !Number.isFinite(v))) {
    throw new Error('Header row of composite .out must contain numeric relative coordinate offsets.');
  }

  const series = [];
  for (let r = 1; r < lines.length; r += 1) {
    const parts = lines[r].split('\t');
    if (parts.length < xOffsets.length + 1) continue;
    const values = xOffsets.map((_, c) => {
      const v = Number(parts[c + 1]);
      return Number.isFinite(v) ? v : 0;
    });
    series.push({
      label: parts[0].trim() || `Series_${r}`,
      values,
    });
  }

  if (series.length === 0) {
    throw new Error('Composite .out header parsed, but zero matching data series rows were found.');
  }

  const binSize = xOffsets.length >= 2 ? Math.max(1, Math.round(Math.abs(xOffsets[1] - xOffsets[0]))) : 1;
  const halfWindow = Math.round(Math.max(Math.abs(xOffsets[0]), Math.abs(xOffsets[xOffsets.length - 1])));

  return {
    format: 'out',
    title: headerParts[0].trim() || 'Composite',
    xOffsets,
    binSize,
    halfWindow,
    series,
  };
}

/**
 * Parse multi-FASTA (.fa / .fasta) aligned sequences.
 */
export function parseFasta(text) {
  const lines = stripBomAndSplitLines(text);
  const entries = [];
  let curHeader = null;
  let curSeq = [];

  const flush = () => {
    if (curHeader !== null) {
      const seq = curSeq.join('').toUpperCase().replace(/[^ACGTN]/g, 'N');
      if (seq.length > 0) {
        const id = curHeader.split(/\s+/)[0] || `seq_${entries.length + 1}`;
        entries.push({ id, header: curHeader, seq });
      }
    }
  };

  for (let i = 0; i < lines.length; i += 1) {
    const line = lines[i].trim();
    if (!line) continue;
    if (line.startsWith('>')) {
      flush();
      curHeader = line.slice(1).trim();
      curSeq = [];
    } else if (curHeader !== null) {
      curSeq.push(line.replace(/\s+/g, ''));
    }
  }
  flush();

  if (entries.length === 0) {
    throw new Error('No valid FASTA records (`>id` + ACGT sequence) found in uploaded file.');
  }

  return {
    entries,
    seqLength: entries[0].seq.length,
  };
}

export default {
  parseScidxOrBedGraph,
  parsePeakGffOrBed,
  parseCdtMatrix,
  parseCompositeOut,
  parseFasta,
};

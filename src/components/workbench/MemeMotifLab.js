import React, { useState, useMemo } from 'react';
import { MEME_MOTIF_LAB } from '@site/src/data/toyDatasets/realYepExtras';
import { LabShell } from '@site/src/components/workbench/LabShell';
import styles from './newLabs.module.css';

const BASES = ['A', 'C', 'G', 'T'];
const BASE_IDX = { A: 0, C: 1, G: 2, T: 3 };

const BASE_FILL = {
  A: '#16a34a', // green
  C: '#2563eb', // blue
  G: '#ea580c', // orange
  T: '#dc2626', // red
};

const COMPLEMENT = { A: 'T', T: 'A', C: 'G', G: 'C', N: 'N' };

function reverseComplement(seq) {
  let out = '';
  for (let i = seq.length - 1; i >= 0; i -= 1) {
    out += COMPLEMENT[seq[i]] || 'N';
  }
  return out;
}

function hammingDist(a, b) {
  let d = 0;
  for (let i = 0; i < a.length; i += 1) {
    if (a[i] !== b[i]) d += 1;
  }
  return d;
}

const MOTIF_ANNOTATIONS = {
  1: {
    title: 'Motif 1: Reb1 · E=6.6e-445 · 190 sites',
    shortLabel: 'Canonical Reb1 Recognition Core',
    verdict: 'Significant biological motif (E ≪ 0.05)',
    note: 'Positions 4–10 (CGGGTAA) hit ~2.0 bits of information content—matching the exact in vivo Reb1 DNA-binding consensus centered at ChIP-exo CWPair midpoints.',
  },
  2: {
    title: 'Motif 2: Poly-dA:dT NDR · E=1.5e-5 · 41 sites',
    shortLabel: 'Promoter Poly-dA:dT Tract',
    verdict: 'Secondary chromatin-context element',
    note: 'A-tracts stiffen yeast promoter DNA to exclude nucleosomes adjacent to Reb1 sites—a real genomic neighborhood feature rather than Reb1’s direct contact motif.',
  },
  3: {
    title: 'Motif 3: Background Noise · E=3.9e+2 · 8 sites',
    shortLabel: 'Low-Support Residual Fragment',
    verdict: 'Reject (E-value = 390 > 0.05)',
    note: 'Only 8 sequences contribute and E = 3.9e+2 means ~390 equally strong patterns are expected by chance. Always check MEME E-values before running FIMO.',
  },
};

/**
 * Self-contained FASTA parser + fast in-browser enriched k-mer motif discovery (9-mer seed + PWM).
 */
function parseFastaAndDiscover(text, fileName) {
  const lines = String(text || '').split(/\r?\n/);
  const records = [];
  let curHeader = '';
  let curSeq = [];

  for (let i = 0; i < lines.length; i += 1) {
    const raw = lines[i].trim();
    if (!raw) continue;
    if (raw.startsWith('>')) {
      if (curHeader && curSeq.length > 0) {
        const seq = curSeq.join('').toUpperCase().replace(/[^ACGTN]/g, '');
        if (seq.length >= 10) records.push({ coord: curHeader, seq });
      }
      curHeader = raw.slice(1).split(/\s+/)[0] || `seq_${records.length + 1}`;
      curSeq = [];
    } else {
      curSeq.push(raw);
    }
  }
  if (curHeader && curSeq.length > 0) {
    const seq = curSeq.join('').toUpperCase().replace(/[^ACGTN]/g, '');
    if (seq.length >= 10) records.push({ coord: curHeader, seq });
  }

  if (records.length < 4) {
    throw new Error(
      `Expected at least 4 FASTA sequences (>=10 bp) in ${fileName}. Found ${records.length}.`
    );
  }

  const capped = records.slice(0, 400);
  const k = 9;
  const kmerSeqCounts = new Map();

  for (let r = 0; r < capped.length; r += 1) {
    const seq = capped[r].seq;
    const seen = new Set();
    for (let p = 0; p <= seq.length - k; p += 1) {
      const sub = seq.slice(p, p + k);
      if (sub.includes('N')) continue;
      const rc = reverseComplement(sub);
      const canon = sub < rc ? sub : rc;
      if (!seen.has(canon)) {
        seen.add(canon);
        kmerSeqCounts.set(canon, (kmerSeqCounts.get(canon) || 0) + 1);
      }
    }
  }

  const rankedSeeds = Array.from(kmerSeqCounts.entries())
    .sort((a, b) => b[1] - a[1])
    .slice(0, 300);

  if (rankedSeeds.length === 0) {
    throw new Error(`No valid ${k}-mers (ACGT) found in ${fileName}.`);
  }

  // Pick up to 3 distinct enriched seeds (separated by >2 mismatches on either strand)
  const chosenSeeds = [];
  for (let i = 0; i < rankedSeeds.length && chosenSeeds.length < 3; i += 1) {
    const [seed] = rankedSeeds[i];
    const rcSeed = reverseComplement(seed);
    const tooClose = chosenSeeds.some(
      (prev) => hammingDist(prev, seed) <= 2 || hammingDist(prev, rcSeed) <= 2
    );
    if (!tooClose) chosenSeeds.push(seed);
  }

  // Build PWM & aligned sampleSites for each discovered motif
  const motifs = chosenSeeds.map((seed, mIdx) => {
    const rcSeed = reverseComplement(seed);
    const matches = [];
    for (let r = 0; r < capped.length; r += 1) {
      const seq = capped[r].seq;
      let bestDist = 3;
      let bestPos = -1;
      let bestStrand = '+';
      let bestCore = '';

      for (let p = 0; p <= seq.length - k; p += 1) {
        const sub = seq.slice(p, p + k);
        if (sub.includes('N')) continue;
        const dFwd = hammingDist(sub, seed);
        if (dFwd < bestDist) {
          bestDist = dFwd;
          bestPos = p;
          bestStrand = '+';
          bestCore = sub;
        }
        const dRev = hammingDist(sub, rcSeed);
        if (dRev < bestDist) {
          bestDist = dRev;
          bestPos = p;
          bestStrand = '-';
          bestCore = reverseComplement(sub);
        }
      }
      if (bestPos >= 0) {
        let left = '';
        let right = '';
        if (bestStrand === '+') {
          left = seq.slice(Math.max(0, bestPos - 10), bestPos);
          right = seq.slice(bestPos + k, bestPos + k + 10);
        } else {
          left = reverseComplement(seq.slice(bestPos + k, bestPos + k + 10));
          right = reverseComplement(seq.slice(Math.max(0, bestPos - 10), bestPos));
        }
        matches.push({
          coord: capped[r].coord,
          strand: bestStrand,
          offset: bestPos + 1,
          dist: bestDist,
          left,
          core: bestCore,
          right,
        });
      }
    }

    const nsites = Math.max(1, matches.length);
    const pwm = [];
    let llr = 0;
    for (let col = 0; col < k; col += 1) {
      const cnt = [0, 0, 0, 0];
      for (let j = 0; j < matches.length; j += 1) {
        const bIdx = BASE_IDX[matches[j].core[col]];
        if (bIdx !== undefined) cnt[bIdx] += 1;
      }
      const probs = cnt.map((c) => c / nsites);
      pwm.push(probs);
      for (let b = 0; b < 4; b += 1) {
        if (probs[b] > 0) llr += cnt[b] * Math.log(probs[b] / 0.25);
      }
    }

    // Estimate per-site p-value approximation from log-odds score
    const scoredSites = matches
      .map((m) => {
        let score = 0;
        for (let col = 0; col < k; col += 1) {
          const bIdx = BASE_IDX[m.core[col]];
          const p = bIdx !== undefined ? pwm[col][bIdx] : 0.25;
          score += Math.log2((p + 0.04) / 0.25);
        }
        return {
          coord: m.coord,
          strand: m.strand,
          offset: m.offset,
          pval: Math.pow(2, -Math.max(1, score)),
          left: m.left,
          core: m.core,
          right: m.right,
          score,
        };
      })
      .sort((a, b) => b.score - a.score);

    const log10E = -Math.max(0, llr / Math.LN10 - 6);
    const eValue =
      log10E < -2 ? `1.0e${Math.round(log10E)}` : Math.pow(10, log10E).toExponential(1);

    return {
      id: mIdx + 1,
      width: k,
      nsites: matches.length,
      llr: Math.round(llr),
      eValue,
      regex: seed,
      pwm,
      sampleSites: scoredSites.slice(0, 30),
    };
  });

  // Stage 3: Score every uploaded sequence against Motif 1 PWM
  const m1 = motifs[0];
  const allScores = [];
  for (let r = 0; r < capped.length; r += 1) {
    const seq = capped[r].seq;
    let bestScore = -999;
    let bestPos = 0;
    let bestStrand = '+';
    let bestCore = seq.slice(0, k);

    for (let p = 0; p <= seq.length - k; p += 1) {
      const sub = seq.slice(p, p + k);
      if (sub.includes('N')) continue;
      let sf = 0;
      let sr = 0;
      const rc = reverseComplement(sub);
      for (let col = 0; col < k; col += 1) {
        const bf = BASE_IDX[sub[col]];
        const br = BASE_IDX[rc[col]];
        sf += Math.log2(((bf !== undefined ? m1.pwm[col][bf] : 0.25) + 0.04) / 0.25);
        sr += Math.log2(((br !== undefined ? m1.pwm[col][br] : 0.25) + 0.04) / 0.25);
      }
      if (sf > bestScore) {
        bestScore = sf;
        bestPos = p;
        bestStrand = '+';
        bestCore = sub;
      }
      if (sr > bestScore) {
        bestScore = sr;
        bestPos = p;
        bestStrand = '-';
        bestCore = rc;
      }
    }
    if (bestScore > -900) {
      allScores.push({
        chrom: capped[r].coord,
        start: bestPos + 1,
        end: bestPos + k,
        strand: bestStrand,
        score: Number(bestScore.toFixed(2)),
        pval: Math.pow(2, -Math.max(1, bestScore)),
        seq: bestCore,
        bound: bestScore >= 9,
      });
    }
  }

  allScores.sort((a, b) => b.score - a.score);
  const minS = Math.floor(Math.min(...allScores.map((h) => h.score), 4));
  const maxS = Math.ceil(Math.max(...allScores.map((h) => h.score), minS + 4));
  const fimoScoreBins = [];
  for (let s = minS; s < maxS; s += 1) {
    fimoScoreBins.push({ scoreMin: s, scoreMax: s + 1, bound: 0, unbound: 0 });
  }
  let boundHits = 0;
  let unboundHits = 0;
  for (let i = 0; i < allScores.length; i += 1) {
    const h = allScores[i];
    const bIdx = Math.max(0, Math.min(fimoScoreBins.length - 1, Math.floor(h.score - minS)));
    if (h.bound) {
      fimoScoreBins[bIdx].bound += 1;
      boundHits += 1;
    } else {
      fimoScoreBins[bIdx].unbound += 1;
      unboundHits += 1;
    }
  }

  const unalignedWindows = capped.slice(0, 18).map((rec) => {
    const trimmed = rec.seq.slice(0, 61);
    const pad = '·'.repeat(Math.max(0, 61 - trimmed.length));
    return {
      coord: rec.coord,
      strand: '+',
      offset: 1,
      rawFastaSeq: rec.seq,
      display61: `${trimmed}${pad}`,
    };
  });

  return {
    mode: 'fasta',
    fileName,
    seqCount: records.length,
    unalignedWindows,
    motifs,
    fimoTotalHits: allScores.length,
    fimoBoundHits: boundHits,
    fimoUnboundHits: unboundHits,
    fimoScoreBins,
    fimoTopTable: allScores.slice(0, 50),
    scoreMin: minS,
    scoreMax: maxS,
  };
}

/**
 * Self-contained parser for uploaded FIMO .tsv files (MEME Suite 10-col fimo.tsv or 8-col EGC export).
 */
function parseFimoTsv(text, fileName) {
  const lines = String(text || '')
    .split(/\r?\n/)
    .map((l) => l.trim())
    .filter((l) => l && !l.startsWith('#'));

  const hits = [];
  for (let i = 0; i < lines.length; i += 1) {
    const cols = lines[i].split('\t');
    if (cols.length < 7) continue;
    // MEME Suite fimo.tsv: motif_id, motif_alt_id, sequence_name, start, stop, strand, score, p-value, q-value, matched_sequence
    if (cols.length >= 10 && Number.isFinite(Number(cols[3])) && Number.isFinite(Number(cols[6]))) {
      const statusCol = cols.length >= 11 ? cols[10].toLowerCase() : '';
      hits.push({
        chrom: cols[2],
        start: Number(cols[3]),
        end: Number(cols[4]),
        strand: cols[5] === '-' ? '-' : '+',
        score: Number(cols[6]),
        pval: Number.isFinite(Number(cols[7])) ? Number(cols[7]) : 1e-4,
        seq: cols[9] || '—',
        bound: statusCol ? statusCol === 'bound' || statusCol === 'true' || statusCol === '1' : true,
      });
    } else if (
      Number.isFinite(Number(cols[1])) &&
      Number.isFinite(Number(cols[2])) &&
      Number.isFinite(Number(cols[4]))
    ) {
      // 8-col EGC export: chrom, start, end, strand, score, p_value, matched_sequence, chip_exo_status
      const statusCol = (cols[7] || '').toLowerCase();
      hits.push({
        chrom: cols[0],
        start: Number(cols[1]),
        end: Number(cols[2]),
        strand: cols[3] === '-' ? '-' : '+',
        score: Number(cols[4]),
        pval: Number.isFinite(Number(cols[5])) ? Number(cols[5]) : 1e-4,
        seq: cols[6] || '—',
        bound: statusCol ? statusCol === 'bound' || statusCol === 'true' || statusCol === '1' : true,
      });
    }
  }

  if (hits.length === 0) {
    throw new Error(
      `No FIMO hits parsed from ${fileName}. Expected MEME Suite fimo.tsv (10 cols) or EGC FIMO .tsv (8 cols).`
    );
  }

  hits.sort((a, b) => b.score - a.score);
  const minS = Math.floor(Math.min(...hits.map((h) => h.score)));
  const maxS = Math.ceil(Math.max(...hits.map((h) => h.score), minS + 2));
  const fimoScoreBins = [];
  for (let s = minS; s < maxS; s += 1) {
    fimoScoreBins.push({ scoreMin: s, scoreMax: s + 1, bound: 0, unbound: 0 });
  }
  let boundHits = 0;
  let unboundHits = 0;
  for (let i = 0; i < hits.length; i += 1) {
    const h = hits[i];
    const bIdx = Math.max(0, Math.min(fimoScoreBins.length - 1, Math.floor(h.score - minS)));
    if (h.bound) {
      fimoScoreBins[bIdx].bound += 1;
      boundHits += 1;
    } else {
      fimoScoreBins[bIdx].unbound += 1;
      unboundHits += 1;
    }
  }

  return {
    mode: 'fimo',
    fileName,
    fimoTotalHits: hits.length,
    fimoBoundHits: boundHits,
    fimoUnboundHits: unboundHits,
    fimoScoreBins,
    fimoTopTable: hits.slice(0, 60),
    scoreMin: minS,
    scoreMax: maxS,
  };
}

/**
 * Pure SVG geometric letter paths in a 100x100 glyph box (y=0 top, y=100 bottom)
 * so Shannon information-content logos stack with pixel-exact bit heights across all browsers.
 */
function BaseGlyph({ base, x, yTop, width, height }) {
  if (height < 1.2) return null;
  const fill = BASE_FILL[base] || '#64748b';
  const sx = width / 100;
  const sy = height / 100;
  const transform = `translate(${x.toFixed(2)}, ${yTop.toFixed(2)}) scale(${sx.toFixed(
    4
  )}, ${sy.toFixed(4)})`;

  if (base === 'A') {
    return (
      <g transform={transform}>
        <path
          d="M42,0 L58,0 L96,100 L77,100 L68,74 L32,74 L23,100 L4,100 Z M50,20 L37,58 L63,58 Z"
          fill={fill}
          fillRule="evenodd"
        />
      </g>
    );
  }
  if (base === 'C') {
    return (
      <g transform={transform}>
        <path
          d="M94,30 C88,10 72,0 52,0 C22,0 4,21 4,50 C4,79 22,100 52,100 C73,100 89,89 94,68 L74,64 C71,76 63,83 52,83 C34,83 24,69 24,50 C24,31 34,17 52,17 C63,17 71,24 74,34 Z"
          fill={fill}
        />
      </g>
    );
  }
  if (base === 'G') {
    return (
      <g transform={transform}>
        <path
          d="M94,29 C88,10 72,0 52,0 C22,0 4,21 4,50 C4,79 22,100 53,100 C72,100 85,93 95,82 L95,46 L52,46 L52,62 L76,62 L76,74 C70,80 62,83 53,83 C35,83 24,70 24,50 C24,31 35,17 52,17 C64,17 72,23 75,33 Z"
          fill={fill}
        />
      </g>
    );
  }
  // T
  return (
    <g transform={transform}>
      <path d="M4,0 L96,0 L96,18 L60,18 L60,100 L40,100 L40,18 L4,18 Z" fill={fill} />
    </g>
  );
}

function renderColoredBases(seq, dim = false) {
  const chars = [];
  for (let i = 0; i < seq.length; i += 1) {
    const ch = seq[i];
    if (ch === '·') {
      chars.push(
        <span key={i} className={styles.basePad}>
          ·
        </span>
      );
    } else {
      const cls =
        ch === 'A'
          ? styles.baseA
          : ch === 'C'
          ? styles.baseC
          : ch === 'G'
          ? styles.baseG
          : ch === 'T'
          ? styles.baseT
          : styles.basePad;
      chars.push(
        <span key={i} className={dim ? `${cls} ${styles.baseFlank}` : cls}>
          {ch}
        </span>
      );
    }
  }
  return chars;
}

function computeLogoColumns(pwm) {
  return pwm.map((probs, idx) => {
    let entropy = 0;
    for (let b = 0; b < 4; b += 1) {
      const p = probs[b];
      if (p > 0) entropy -= p * Math.log2(p);
    }
    const ic = Math.max(0, 2 - entropy);
    const letters = BASES.map((base, bIdx) => ({
      base,
      prob: probs[bIdx],
      bits: probs[bIdx] * ic,
    }))
      .filter((x) => x.prob > 0.0001)
      .sort((a, b) => a.bits - b.bits);

    const topLetter = letters[letters.length - 1] || { base: 'N', prob: 0 };
    return {
      pos: idx + 1,
      ic,
      probs,
      letters,
      consensus: topLetter.base,
    };
  });
}

function toMemeFileText(motif) {
  const lines = [
    'MEME version 5',
    '',
    'ALPHABET= ACGT',
    '',
    'strands: + -',
    '',
    'Background letter frequencies (sacCer3 uniform approx):',
    'A 0.309 C 0.191 G 0.191 T 0.309',
    '',
    `MOTIF MOTIF_${motif.id} ${motif.regex}`,
    `letter-probability matrix: alength= 4 w= ${motif.width} nsites= ${motif.nsites} E= ${motif.eValue}`,
  ];
  for (let i = 0; i < motif.pwm.length; i += 1) {
    const row = motif.pwm[i].map((p) => p.toFixed(6).padStart(9, ' ')).join(' ');
    lines.push(` ${row}`);
  }
  return `${lines.join('\n')}\n`;
}

const LOGO_W = 680;
const LOGO_H = 215;
const L_PAD_L = 46;
const L_PAD_R = 18;
const L_PAD_T = 18;
const L_PAD_B = 34;

const HIST_W = 760;
const HIST_H = 235;
const H_PAD_L = 52;
const H_PAD_R = 20;
const H_PAD_T = 24;
const H_PAD_B = 38;

/**
 * Interactive 3-Stage MEME De Novo Motif Discovery & FIMO Genome-Wide Scanning Lab
 * powered by real YEP Reb1 (12141) peak windows, Motifs 1/2/3 PWMs, 1,499 FIMO hits,
 * plus browser-local FASTA (.fa) k-mer discovery and FIMO (.tsv) upload.
 */
export function MemeMotifLab() {
  const [stage, setStage] = useState(1); // 1: Peak Sequences, 2: MEME Discovery, 3: FIMO Scanning
  const [motifId, setMotifId] = useState(1);
  const [hoverLogoCol, setHoverLogoCol] = useState(null);
  const [scoreCutoff, setScoreCutoff] = useState(12.0);
  const [statusFilter, setStatusFilter] = useState('all'); // 'all' | 'bound' | 'unbound'
  const [hoverHistIdx, setHoverHistIdx] = useState(null);

  const [customUpload, setCustomUpload] = useState(null);
  const [uploadError, setUploadError] = useState('');

  const handleFileUpload = (file, text) => {
    const fname = file ? file.name : 'uploaded_file';
    const trimmed = String(text || '').trim();
    const looksFasta =
      trimmed.startsWith('>') ||
      /\.(fa|fasta|fna)$/i.test(fname);

    try {
      if (looksFasta) {
        const parsed = parseFastaAndDiscover(text, fname);
        setCustomUpload(parsed);
        setMotifId(1);
        setStage(1);
        setScoreCutoff(Math.max(parsed.scoreMin, Math.min(parsed.scoreMax - 0.5, 9.0)));
        setStatusFilter('all');
        setUploadError('');
      } else {
        const parsed = parseFimoTsv(text, fname);
        setCustomUpload(parsed);
        setStage(3);
        const midCut = Math.round(((parsed.scoreMin + parsed.scoreMax) / 2) * 2) / 2;
        setScoreCutoff(Math.max(parsed.scoreMin, Math.min(parsed.scoreMax - 0.5, midCut)));
        setStatusFilter('all');
        setUploadError('');
      }
      setHoverLogoCol(null);
      setHoverHistIdx(null);
    } catch (err) {
      setUploadError(err instanceof Error ? err.message : 'Failed to parse uploaded file.');
    }
  };

  const handleClearUpload = () => {
    setCustomUpload(null);
    setUploadError('');
    setMotifId(1);
    setScoreCutoff(12.0);
    setStatusFilter('all');
    setHoverLogoCol(null);
    setHoverHistIdx(null);
  };

  const isCustomFasta = customUpload && customUpload.mode === 'fasta';
  const isCustomFimo = customUpload && customUpload.mode === 'fimo';

  const motifList = isCustomFasta ? customUpload.motifs : MEME_MOTIF_LAB.motifs;
  const activeMotif = motifList.find((m) => m.id === motifId) || motifList[0];

  const activeMeta = useMemo(() => {
    if (isCustomFasta) {
      return {
        title: `Motif ${activeMotif.id}: ${activeMotif.regex} · ${activeMotif.nsites} sites`,
        shortLabel: `In-Browser Enriched 9-mer Seed #${activeMotif.id}`,
        verdict: `Found in ${activeMotif.nsites} / ${customUpload.seqCount} uploaded sequences`,
        note: `Fast browser-local k-mer seed & 2-mismatch PWM refinement on ${customUpload.fileName}. Run MEME v5.5.8 (CLI below) for full EM optimization and rigorous E-values.`,
      };
    }
    return MOTIF_ANNOTATIONS[activeMotif.id] || MOTIF_ANNOTATIONS[1];
  }, [isCustomFasta, activeMotif, customUpload]);

  // Stage 1: Built-in 18 real unaligned 61-bp peak windows OR uploaded FASTA windows
  const unalignedWindows = useMemo(() => {
    if (isCustomFasta) return customUpload.unalignedWindows;
    return MEME_MOTIF_LAB.motifs[0].sampleSites.slice(0, 18).map((site) => {
      const cleanLeft = site.left === '.' ? '' : site.left;
      const cleanRight = site.right === '.' ? '' : site.right;
      const orientedSeq = `${cleanLeft}${site.core}${cleanRight}`;
      const genomicSeg = site.strand === '-' ? reverseComplement(orientedSeq) : orientedSeq;
      const segStart0 =
        site.strand === '-'
          ? Math.max(0, Math.min(61 - genomicSeg.length, site.offset - 1 - cleanRight.length))
          : Math.max(0, Math.min(61 - genomicSeg.length, site.offset - 1 - cleanLeft.length));
      const padLeft = '·'.repeat(segStart0);
      const padRight = '·'.repeat(Math.max(0, 61 - segStart0 - genomicSeg.length));
      return {
        coord: site.coord,
        strand: site.strand,
        offset: site.offset,
        rawFastaSeq: genomicSeg,
        display61: `${padLeft}${genomicSeg}${padRight}`.slice(0, 61),
      };
    });
  }, [isCustomFasta, customUpload]);

  // Stage 2: Shannon Information Content Logo columns
  const logoCols = useMemo(() => computeLogoColumns(activeMotif.pwm), [activeMotif.pwm]);
  const consensusSeq = useMemo(() => logoCols.map((c) => c.consensus).join(''), [logoCols]);
  const totalIC = useMemo(() => logoCols.reduce((acc, c) => acc + c.ic, 0), [logoCols]);

  // Stage 3 data source (built-in 1,499 FIMO hits OR custom FASTA / custom FIMO)
  const stage3Source = customUpload || {
    fimoTotalHits: MEME_MOTIF_LAB.fimoTotalHits,
    fimoBoundHits: MEME_MOTIF_LAB.fimoBoundHits,
    fimoUnboundHits: MEME_MOTIF_LAB.fimoUnboundHits,
    fimoScoreBins: MEME_MOTIF_LAB.fimoScoreBins,
    fimoTopTable: MEME_MOTIF_LAB.fimoTopTable,
    scoreMin: 8,
    scoreMax: 19,
  };

  const sliderMin = customUpload ? stage3Source.scoreMin : 8.0;
  const sliderMax = customUpload ? Math.max(stage3Source.scoreMin + 0.5, stage3Source.scoreMax - 0.5) : 18.5;
  const clampedCutoff = Math.max(sliderMin, Math.min(sliderMax, scoreCutoff));

  const fimoStats = useMemo(() => {
    const bins = stage3Source.fimoScoreBins;
    let boundPass = 0;
    let unboundPass = 0;
    let maxBinTotal = 1;

    const annotatedBins = bins.map((b) => {
      const total = b.bound + b.unbound;
      if (total > maxBinTotal) maxBinTotal = total;
      let frac = 0;
      if (clampedCutoff <= b.scoreMin) {
        frac = 1;
      } else if (clampedCutoff < b.scoreMax) {
        frac = (b.scoreMax - clampedCutoff) / Math.max(1e-6, b.scoreMax - b.scoreMin);
      }
      const bPass = Math.round(b.bound * frac);
      const uPass = Math.round(b.unbound * frac);
      boundPass += bPass;
      unboundPass += uPass;
      return {
        ...b,
        total,
        frac,
        boundPct: total > 0 ? (b.bound / total) * 100 : 0,
      };
    });

    const totalPass = boundPass + unboundPass;
    const recall =
      stage3Source.fimoBoundHits > 0 ? (boundPass / stage3Source.fimoBoundHits) * 100 : 0;
    const precision = totalPass > 0 ? (boundPass / totalPass) * 100 : 0;

    return {
      bins: annotatedBins,
      maxBinTotal,
      boundPass,
      unboundPass,
      totalPass,
      recall,
      precision,
    };
  }, [stage3Source, clampedCutoff]);

  const filteredTopHits = useMemo(() => {
    return stage3Source.fimoTopTable.filter((hit) => {
      if (hit.score < clampedCutoff) return false;
      if (statusFilter === 'bound' && !hit.bound) return false;
      if (statusFilter === 'unbound' && hit.bound) return false;
      return true;
    });
  }, [stage3Source.fimoTopTable, clampedCutoff, statusFilter]);

  // Exports
  const downloads = useMemo(
    () => [
      {
        label: `MEME PWM Motif ${activeMotif.id} (.meme)`,
        filename: `${isCustomFasta ? 'uploaded' : '12141_reb1'}_motif${activeMotif.id}.meme`,
        getContent: () => toMemeFileText(activeMotif),
      },
      {
        label: 'FIMO Filtered Hits (.tsv)',
        filename: `${customUpload ? 'uploaded' : '12141'}_fimo_score_ge_${clampedCutoff.toFixed(1)}.tsv`,
        getContent: () => {
          const header =
            'chrom\tstart\tend\tstrand\tscore\tp_value\tmatched_sequence\tchip_exo_status';
          const rows = filteredTopHits.map((h) =>
            [
              h.chrom,
              h.start,
              h.end,
              h.strand,
              h.score.toFixed(2),
              h.pval.toExponential(2),
              h.seq,
              h.bound ? 'bound' : 'unbound',
            ].join('\t')
          );
          return `${[header, ...rows].join('\n')}\n`;
        },
      },
      {
        label: 'Peak Sequences (.fa)',
        filename: `${isCustomFasta ? 'uploaded' : '12141'}_peak_windows.fa`,
        getContent: () => {
          const lines = [];
          for (let i = 0; i < unalignedWindows.length; i += 1) {
            const w = unalignedWindows[i];
            lines.push(`>${w.coord} motif_strand=${w.strand} motif_offset=${w.offset}`);
            lines.push(w.rawFastaSeq);
          }
          return `${lines.join('\n')}\n`;
        },
      },
    ],
    [activeMotif, isCustomFasta, customUpload, clampedCutoff, filteredTopHits, unalignedWindows]
  );

  const cliCommand = useMemo(() => {
    const faFile = isCustomFasta ? customUpload.fileName : '12141_top250_61bp.fa';
    return [
      '# Stage 1: Expand top 12141 CWPair midpoints (called via oras://ghcr.io/epigenomicscode/egc-containers/peak_calling_toolkit:1.0) +/-30 bp -> 61 bp & extract FASTA (bedtools:2.31.1)',
      'apptainer exec oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1 \\',
      '  bedtools slop -b 30 -i 12141_top250_1bp.bed -g sacCer3.chrom.sizes > 12141_top250_61bp.bed',
      'apptainer exec oras://ghcr.io/epigenomicscode/egc-containers/bedtools:2.31.1 \\',
      `  bedtools getfasta -fi sacCer3.fa -bed 12141_top250_61bp.bed -fo ${faFile}`,
      '',
      '# Stage 2: De novo motif discovery (meme:5.5.8 local or meme_mpi:5.5.8 on HPC Slurm)',
      'apptainer exec oras://ghcr.io/epigenomicscode/egc-containers/meme:5.5.8 \\',
      `  meme ${faFile} -dna -revcomp -mod zoops -nmotifs 3 -minw 6 -maxw 20 -oc 12141_meme_out`,
      '',
      '# HPC Slurm parallel equivalent (meme_mpi:5.5.8)',
      'apptainer exec oras://ghcr.io/epigenomicscode/egc-containers/meme_mpi:5.5.8 \\',
      `  meme ${faFile} -p 16 -dna -revcomp -mod zoops -nmotifs 3 -minw 6 -maxw 20 -oc 12141_meme_out`,
      '',
      `# Stage 3: Scan sacCer3 genome with FIMO & filter matches (score cutoff >= ${clampedCutoff.toFixed(1)})`,
      'apptainer exec oras://ghcr.io/epigenomicscode/egc-containers/meme:5.5.8 \\',
      '  fimo --thresh 1e-4 --oc 12141_fimo_out 12141_meme_out/meme.txt sacCer3.fa',
    ].join('\n');
  }, [isCustomFasta, customUpload, clampedCutoff]);

  const uploadConfig = useMemo(
    () => ({
      label: 'Upload FASTA (.fa) or FIMO (.tsv)',
      accept: '.fa,.fasta,.fna,.tsv,.txt',
      hint: 'Upload peak sequences (.fa) for instant in-browser k-mer motif discovery & logo, or FIMO output (.tsv) to inspect Stage 3.',
      activeFileName: customUpload ? customUpload.fileName : '',
      error: uploadError,
      onFileSelect: handleFileUpload,
      onClear: handleClearUpload,
    }),
    [customUpload, uploadError]
  );

  // Logo SVG dimensions
  const lPlotW = LOGO_W - L_PAD_L - L_PAD_R;
  const lPlotH = LOGO_H - L_PAD_T - L_PAD_B;
  const colStep = lPlotW / Math.max(1, logoCols.length);

  // Histogram SVG dimensions
  const hPlotW = HIST_W - H_PAD_L - H_PAD_R;
  const hPlotH = HIST_H - H_PAD_T - H_PAD_B;
  const histMin = stage3Source.scoreMin;
  const histMax = Math.max(histMin + 1, stage3Source.scoreMax);
  const hXOfScore = (s) => H_PAD_L + ((s - histMin) / (histMax - histMin)) * hPlotW;
  const hYOfCount = (c) => H_PAD_T + hPlotH - (c / fimoStats.maxBinTotal) * hPlotH;

  const xScoreTicks = useMemo(() => {
    const span = histMax - histMin;
    const step = span > 15 ? 2 : 1;
    const out = [];
    for (let sc = histMin; sc <= histMax; sc += step) out.push(sc);
    return out;
  }, [histMin, histMax]);

  const hoveredCol = hoverLogoCol !== null ? logoCols[hoverLogoCol] : null;
  const hoveredBin = hoverHistIdx !== null ? fimoStats.bins[hoverHistIdx] : null;

  return (
    <LabShell
      title="De Novo Motif Discovery & Genome-Wide FIMO Scanning"
      subtitle={
        isCustomFasta
          ? `Uploaded FASTA (${customUpload.fileName}, ${customUpload.seqCount.toLocaleString('en-US')} sequences) → In-Browser k-mer PWM Discovery → Score Scan`
          : isCustomFimo
          ? `Uploaded FIMO Hits (${customUpload.fileName}, ${stage3Source.fimoTotalHits.toLocaleString('en-US')} hits)`
          : 'Real YEP Reb1 (12141) 61-bp peak windows → MEME v5.5.8 PWMs (Motifs 1/2/3) → 1,499 sacCer3 FIMO matches'
      }
      datasetLabel={customUpload ? customUpload.fileName : 'YEP 12141 · MEME + FIMO'}
      hypothesisPrompt="Step through all 3 stages: inspect raw unaligned 61-bp peak sequences where the motif is hidden at varying offsets and strands, run MEME to compare Motif 1 vs Motif 2 vs Motif 3 noise logos, then scan sacCer3 with FIMO to see why strong sequence matches alone do not guarantee in vivo binding."
      downloads={downloads}
      cliCommand={cliCommand}
      cliLabel="Reproducibility CLI (bedtools + MEME/FIMO)"
      uploadConfig={uploadConfig}
    >
      <div className={styles.nlRoot}>
        {/* 3-Stage Stepper Bar */}
        <div className={styles.stepperBar}>
          <div className={styles.stepperGroup} role="tablist" aria-label="MEME & FIMO walkthrough stages">
            {[
              { num: 1, label: '1. Peak Sequences' },
              { num: 2, label: '2. MEME Discovery' },
              { num: 3, label: '3. FIMO Scanning' },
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
                <span>{stage > s.num ? '✓' : ''}</span>
                <span>{s.label}</span>
              </button>
            ))}
          </div>

          {stage === 2 ? (
            <div className={styles.controlField}>
              <select
                aria-label="Select discovered MEME motif"
                className={styles.select}
                value={motifId}
                onChange={(e) => {
                  setMotifId(Number(e.target.value));
                  setHoverLogoCol(null);
                }}
              >
                {motifList.map((m) => (
                  <option key={m.id} value={m.id}>
                    {isCustomFasta
                      ? `Motif ${m.id}: ${m.regex} · E≈${m.eValue} · ${m.nsites} sites`
                      : MOTIF_ANNOTATIONS[m.id]?.title || `Motif ${m.id}`}
                  </option>
                ))}
              </select>
            </div>
          ) : null}
        </div>

        {/* STAGE 1: Unaligned Peak Window Sequences */}
        {stage === 1 ? (
          <div>
            <div className={styles.stageActionBar}>
              <div className={styles.stageSummary}>
                <strong>
                  Stage 1 — Unaligned {isCustomFasta ? 'Uploaded FASTA' : '61-bp ChIP-exo Peak'}{' '}
                  Windows:
                </strong>{' '}
                {isCustomFasta
                  ? `Showing the first ${unalignedWindows.length} of ${customUpload.seqCount.toLocaleString('en-US')} sequences from ${customUpload.fileName}. Click Run MEME to run in-browser enriched k-mer discovery and build live Shannon IC sequence logos.`
                  : 'Below are 18 real sacCer3 sequences centered on 12141 CWPair summits (genomic + strand). Notice the Reb1 motif is visually buried at varying offsets (15–43 bp) and on both + and - strands.'}
              </div>
              <button
                type="button"
                className={styles.primaryBtn}
                onClick={() => setStage(2)}
              >
                Run MEME &rarr;
              </button>
            </div>

            <div className={styles.plotCard}>
              <div className={styles.plotHeader}>
                <span className={styles.plotTitle}>
                  {unalignedWindows.length} Unaligned Peak Windows (
                  {isCustomFasta ? customUpload.fileName : '12141_top250_61bp.fa'})
                </span>
                <div className={styles.legendRow}>
                  {BASES.map((b) => (
                    <span key={b} className={styles.legendItem}>
                      <span className={styles.swatch} style={{ background: BASE_FILL[b] }} />
                      {b}
                    </span>
                  ))}
                </div>
              </div>

              <div className={styles.seqContainer}>
                <div
                  className={styles.seqRow}
                  style={{ borderBottom: '1px solid var(--nl-border-subtle)', marginBottom: '0.25rem' }}
                >
                  <span className={styles.seqCoord} style={{ fontWeight: 700 }}>
                    Sequence Window
                  </span>
                  <span className={styles.seqOffset} style={{ fontWeight: 700 }}>
                    Strand
                  </span>
                  <span className={styles.seqCoord} style={{ letterSpacing: '0.06em' }}>
                    1 ········ 10 ········ 20 ········ 31(summit) ······· 50 ······· 61
                  </span>
                </div>
                {unalignedWindows.map((row, idx) => (
                  <div key={`${row.coord}-${idx}`} className={styles.seqRow}>
                    <span className={styles.seqCoord}>{row.coord}</span>
                    <span className={styles.seqOffset}>{row.strand}</span>
                    <span className={styles.seqBases}>{renderColoredBases(row.display61)}</span>
                  </div>
                ))}
              </div>
            </div>
          </div>
        ) : null}

        {/* STAGE 2: MEME Discovery (Logo + Aligned Sites) */}
        {stage === 2 ? (
          <div>
            <div className={styles.stageActionBar}>
              <div className={styles.stageSummary}>
                <strong>Stage 2 — {activeMeta.shortLabel}:</strong> {activeMeta.note}
              </div>
              <button
                type="button"
                className={styles.primaryBtn}
                onClick={() => setStage(3)}
              >
                Run FIMO Scan &rarr;
              </button>
            </div>

            <div className={styles.kpiGrid}>
              <div className={styles.kpiCard}>
                <div className={styles.kpiLabel}>MEME E-value</div>
                <div className={styles.kpiValue}>{activeMotif.eValue}</div>
                <div className={styles.kpiSub}>{activeMeta.verdict}</div>
              </div>
              <div className={styles.kpiCard}>
                <div className={styles.kpiLabel}>Contributing Sites</div>
                <div className={styles.kpiValue}>
                  {activeMotif.nsites.toLocaleString('en-US')}
                </div>
                <div className={styles.kpiSub}>
                  Width {activeMotif.width} bp · LLR {activeMotif.llr.toLocaleString('en-US')}
                </div>
              </div>
              <div className={styles.kpiCard}>
                <div className={styles.kpiLabel}>Consensus Sequence</div>
                <div className={styles.kpiValue}>{consensusSeq}</div>
                <div className={styles.kpiSub}>{activeMotif.regex}</div>
              </div>
              <div className={styles.kpiCard}>
                <div className={styles.kpiLabel}>Total Information</div>
                <div className={styles.kpiValue}>{totalIC.toFixed(1)} bits</div>
                <div className={styles.kpiSub}>
                  Max possible {(activeMotif.width * 2).toFixed(1)} bits
                </div>
              </div>
            </div>

            {/* Authentic SVG Information-Content Sequence Logo (0-2 bits) */}
            <div className={styles.plotCard}>
              <div className={styles.plotHeader}>
                <span className={styles.plotTitle}>
                  Information-Content Sequence Logo (Motif {activeMotif.id} · R&#x1D62; = 2 &minus;
                  H&#x1D62;)
                </span>
                <div className={styles.legendRow}>
                  {BASES.map((b) => (
                    <span key={b} className={styles.legendItem}>
                      <span className={styles.swatch} style={{ background: BASE_FILL[b] }} />
                      {b}
                    </span>
                  ))}
                </div>
              </div>

              <svg
                viewBox={`0 0 ${LOGO_W} ${LOGO_H}`}
                className={styles.svgChart}
                role="img"
                aria-label={`MEME Motif ${activeMotif.id} information content sequence logo`}
              >
                {/* Y-axis gridlines: 0, 1, 2 bits */}
                {[0, 0.5, 1.0, 1.5, 2.0].map((bits) => {
                  const y = L_PAD_T + lPlotH - (bits / 2) * lPlotH;
                  const major = bits === 0 || bits === 1 || bits === 2;
                  return (
                    <g key={bits}>
                      <line
                        x1={L_PAD_L}
                        x2={LOGO_W - L_PAD_R}
                        y1={y}
                        y2={y}
                        stroke="var(--nl-grid)"
                        strokeWidth={major ? '1.1' : '0.6'}
                        strokeDasharray={major ? undefined : '3,3'}
                      />
                      {major ? (
                        <text
                          x={L_PAD_L - 8}
                          y={y + 4}
                          textAnchor="end"
                          fontSize="10.5"
                          fill="var(--nl-text-muted)"
                        >
                          {bits.toFixed(1)}
                        </text>
                      ) : null}
                    </g>
                  );
                })}

                <text
                  x={13}
                  y={L_PAD_T + lPlotH / 2}
                  textAnchor="middle"
                  fontSize="10.5"
                  fontWeight="700"
                  fill="var(--nl-text-muted)"
                  transform={`rotate(-90 13 ${L_PAD_T + lPlotH / 2})`}
                >
                  Information (bits)
                </text>

                {/* Stacked base columns */}
                {logoCols.map((col, cIdx) => {
                  const colX = L_PAD_L + cIdx * colStep;
                  const padX = Math.max(3, colStep * 0.08);
                  const glyphW = colStep - padX * 2;
                  let accBits = 0;

                  return (
                    <g
                      key={col.pos}
                      onMouseEnter={() => setHoverLogoCol(cIdx)}
                      onMouseLeave={() => setHoverLogoCol(null)}
                      style={{ cursor: 'pointer' }}
                    >
                      <rect
                        x={colX}
                        y={L_PAD_T}
                        width={colStep}
                        height={lPlotH}
                        fill={
                          hoverLogoCol === cIdx ? 'rgba(56, 189, 248, 0.14)' : 'transparent'
                        }
                      />
                      {col.letters.map((item) => {
                        const yBottom = L_PAD_T + lPlotH - (accBits / 2) * lPlotH;
                        const hPx = (item.bits / 2) * lPlotH;
                        accBits += item.bits;
                        return (
                          <BaseGlyph
                            key={item.base}
                            base={item.base}
                            x={colX + padX}
                            yTop={yBottom - hPx}
                            width={glyphW}
                            height={hPx}
                          />
                        );
                      })}
                      <text
                        x={colX + colStep / 2}
                        y={L_PAD_T + lPlotH + 16}
                        textAnchor="middle"
                        fontSize="11"
                        fontWeight="700"
                        fill="var(--nl-text-muted)"
                      >
                        {col.pos}
                      </text>
                    </g>
                  );
                })}

                <text
                  x={L_PAD_L + lPlotW / 2}
                  y={LOGO_H - 3}
                  textAnchor="middle"
                  fontSize="10.5"
                  fontWeight="600"
                  fill="var(--nl-text-muted)"
                >
                  Motif Column Position (5&apos;&rarr;3&apos;)
                </text>
              </svg>

              <div className={styles.hoverBar}>
                {hoveredCol ? (
                  <>
                    <span>
                      Column <strong>#{hoveredCol.pos}</strong> · IC:{' '}
                      <strong>{hoveredCol.ic.toFixed(2)} bits</strong>
                    </span>
                    <span>
                      A:{(hoveredCol.probs[0] * 100).toFixed(1)}% · C:
                      {(hoveredCol.probs[1] * 100).toFixed(1)}% · G:
                      {(hoveredCol.probs[2] * 100).toFixed(1)}% · T:
                      {(hoveredCol.probs[3] * 100).toFixed(1)}%
                    </span>
                  </>
                ) : (
                  <span>
                    Hover any logo column to inspect Shannon entropy bit height and exact PWM base
                    frequencies.
                  </span>
                )}
              </div>
            </div>

            {/* Aligned Colored Motif Instances Table */}
            <div className={styles.plotCard} style={{ marginBottom: 0 }}>
              <div className={styles.plotHeader}>
                <span className={styles.plotTitle}>
                  Aligned Motif {activeMotif.id} Instances ({activeMotif.sampleSites.length} top
                  sites)
                </span>
                <span className={styles.plotMeta}>Strand-oriented onto discovered PWM</span>
              </div>

              <div className={styles.tableWrap}>
                <table className={styles.dataTable}>
                  <thead>
                    <tr>
                      <th>Peak Window</th>
                      <th>Strand</th>
                      <th>Offset</th>
                      <th>p-value</th>
                      <th>Aligned Site (Flank · Core · Flank)</th>
                    </tr>
                  </thead>
                  <tbody>
                    {activeMotif.sampleSites.map((s, idx) => {
                      const leftStr = (s.left === '.' ? '' : s.left).padStart(10, '·');
                      const rightStr = (s.right === '.' ? '' : s.right).padEnd(10, '·');
                      return (
                        <tr key={`${s.coord}-${s.offset}-${s.strand}-${idx}`}>
                          <td className={styles.mono}>{s.coord}</td>
                          <td className={styles.mono}>{s.strand}</td>
                          <td className={styles.mono}>{s.offset} bp</td>
                          <td className={styles.mono}>{s.pval.toExponential(2)}</td>
                          <td className={`${styles.mono} ${styles.seqBases}`}>
                            <span>{renderColoredBases(leftStr, true)}</span>
                            <span className={styles.seqCoreBox}>
                              {renderColoredBases(s.core, false)}
                            </span>
                            <span>{renderColoredBases(rightStr, true)}</span>
                          </td>
                        </tr>
                      );
                    })}
                  </tbody>
                </table>
              </div>
            </div>
          </div>
        ) : null}

        {/* STAGE 3: FIMO Scanning */}
        {stage === 3 ? (
          <div>
            <div className={styles.stageActionBar}>
              <div className={styles.stageSummary}>
                <strong>
                  Stage 3 —{' '}
                  {isCustomFimo
                    ? `Uploaded FIMO Table (${customUpload.fileName})`
                    : isCustomFasta
                    ? `In-Browser PWM Scan (${customUpload.fileName})`
                    : 'Genome-Wide FIMO Scan (Motif 1 on sacCer3)'}
                  :
                </strong>{' '}
                <strong>{stage3Source.fimoTotalHits.toLocaleString('en-US')}</strong> total matches
                (<strong>{stage3Source.fimoBoundHits.toLocaleString('en-US')}</strong>{' '}
                {isCustomFasta ? 'high-scoring' : 'bound'} /{' '}
                <strong>{stage3Source.fimoUnboundHits.toLocaleString('en-US')}</strong>{' '}
                {isCustomFasta ? 'lower-scoring' : 'unbound'}).
              </div>
              <button
                type="button"
                className={styles.subtleBtn}
                onClick={() => setStage(2)}
              >
                &larr; Back to MEME Logo
              </button>
            </div>

            {/* FIMO Score Cutoff Slider */}
            <div className={styles.sliderRow}>
              <div className={styles.sliderItem}>
                <div className={styles.sliderHeader}>
                  <label htmlFor="fimo-cutoff">FIMO Log-Odds Score Cutoff</label>
                  <span className={styles.sliderValue}>&ge; {clampedCutoff.toFixed(1)}</span>
                </div>
                <input
                  id="fimo-cutoff"
                  type="range"
                  min={sliderMin}
                  max={sliderMax}
                  step={0.5}
                  value={clampedCutoff}
                  onChange={(e) => setScoreCutoff(Number(e.target.value))}
                  className={styles.rangeInput}
                />
              </div>

              <div className={styles.controlField}>
                <label htmlFor="fimo-status-filter" className={styles.controlLabel}>
                  Hit Table Filter
                </label>
                <select
                  id="fimo-status-filter"
                  className={styles.select}
                  value={statusFilter}
                  onChange={(e) => setStatusFilter(e.target.value)}
                >
                  <option value="all">All Passing Top Hits</option>
                  <option value="bound">Bound / High-Score Only</option>
                  <option value="unbound">Unbound / Low-Score Only</option>
                </select>
              </div>
            </div>

            {/* Live FIMO KPIs */}
            <div className={styles.kpiGrid}>
              <div className={styles.kpiCard}>
                <div className={styles.kpiLabel}>Hits Passing</div>
                <div className={styles.kpiValue}>
                  {fimoStats.totalPass.toLocaleString('en-US')}
                </div>
                <div className={styles.kpiSub}>
                  of {stage3Source.fimoTotalHits.toLocaleString('en-US')} total hits
                </div>
              </div>

              <div className={styles.kpiCard}>
                <div className={styles.kpiLabel}>Bound Captured (Recall)</div>
                <div className={styles.kpiValue}>{fimoStats.recall.toFixed(1)}%</div>
                <div className={styles.kpiSub}>
                  {fimoStats.boundPass.toLocaleString('en-US')} /{' '}
                  {stage3Source.fimoBoundHits.toLocaleString('en-US')} bound sites
                </div>
              </div>

              <div className={styles.kpiCard}>
                <div className={styles.kpiLabel}>Bound Fraction (Precision)</div>
                <div className={styles.kpiValue}>{fimoStats.precision.toFixed(1)}%</div>
                <div className={styles.kpiSub}>
                  {fimoStats.unboundPass.toLocaleString('en-US')} unbound passing
                </div>
              </div>

              <div className={styles.kpiCard}>
                <div className={styles.kpiLabel}>Score Gate</div>
                <div className={styles.kpiValue}>&ge; {clampedCutoff.toFixed(1)}</div>
                <div className={styles.kpiSub}>
                  Drag {sliderMin.toFixed(1)}–{sliderMax.toFixed(1)} to tune cutoff
                </div>
              </div>
            </div>

            {/* Stacked Bound vs Unbound Score Histogram SVG */}
            <div className={styles.plotCard}>
              <div className={styles.plotHeader}>
                <span className={styles.plotTitle}>
                  FIMO Score Distribution (Bound vs. Unbound)
                </span>
                <div className={styles.legendRow}>
                  <span className={styles.legendItem}>
                    <span className={styles.swatch} style={{ background: '#0f766e' }} />
                    {isCustomFasta ? 'Strong Match' : 'ChIP-exo Bound'} (
                    {stage3Source.fimoBoundHits.toLocaleString('en-US')})
                  </span>
                  <span className={styles.legendItem}>
                    <span className={styles.swatch} style={{ background: '#94a3b8' }} />
                    {isCustomFasta ? 'Weak Match' : 'Unbound in vivo'} (
                    {stage3Source.fimoUnboundHits.toLocaleString('en-US')})
                  </span>
                </div>
              </div>

              <svg
                viewBox={`0 0 ${HIST_W} ${HIST_H}`}
                className={styles.svgChart}
                role="img"
                aria-label="Stacked histogram of bound versus unbound FIMO motif hits by score"
              >
                {/* Horizontal gridlines */}
                {[0, Math.round(fimoStats.maxBinTotal / 2), fimoStats.maxBinTotal].map((yt) => {
                  const y = hYOfCount(yt);
                  return (
                    <g key={yt}>
                      <line
                        x1={H_PAD_L}
                        x2={HIST_W - H_PAD_R}
                        y1={y}
                        y2={y}
                        stroke="var(--nl-grid)"
                        strokeWidth="1"
                      />
                      <text
                        x={H_PAD_L - 8}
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

                {/* Stacked bars */}
                {fimoStats.bins.map((b, idx) => {
                  const x1 = hXOfScore(b.scoreMin) + 3;
                  const x2 = hXOfScore(b.scoreMax) - 3;
                  const bw = Math.max(6, x2 - x1);
                  const yBase = H_PAD_T + hPlotH;
                  const yBoundTop = hYOfCount(b.bound);
                  const yTotalTop = hYOfCount(b.total);
                  const opacity = b.frac > 0 ? 0.92 : 0.25;

                  return (
                    <g
                      key={b.scoreMin}
                      onMouseEnter={() => setHoverHistIdx(idx)}
                      onMouseLeave={() => setHoverHistIdx(null)}
                      style={{ cursor: 'pointer' }}
                    >
                      <rect
                        x={x1}
                        y={yTotalTop}
                        width={bw}
                        height={Math.max(0, yBoundTop - yTotalTop)}
                        fill="#94a3b8"
                        fillOpacity={opacity}
                      />
                      <rect
                        x={x1}
                        y={yBoundTop}
                        width={bw}
                        height={Math.max(0, yBase - yBoundTop)}
                        fill="#0f766e"
                        fillOpacity={opacity}
                      />
                      {hoverHistIdx === idx ? (
                        <rect
                          x={x1 - 1}
                          y={yTotalTop - 1}
                          width={bw + 2}
                          height={Math.max(0, yBase - yTotalTop) + 2}
                          fill="none"
                          stroke="var(--nl-primary)"
                          strokeWidth="1.5"
                        />
                      ) : null}
                    </g>
                  );
                })}

                {/* Interactive Cutoff Line */}
                <g>
                  <line
                    x1={hXOfScore(clampedCutoff)}
                    x2={hXOfScore(clampedCutoff)}
                    y1={H_PAD_T - 4}
                    y2={H_PAD_T + hPlotH}
                    stroke="#dc2626"
                    strokeWidth="2"
                    strokeDasharray="5,3"
                  />
                  <rect
                    x={Math.min(
                      HIST_W - H_PAD_R - 92,
                      Math.max(H_PAD_L + 2, hXOfScore(clampedCutoff) - 44)
                    )}
                    y={3}
                    width="88"
                    height="17"
                    rx="4"
                    fill="#dc2626"
                  />
                  <text
                    x={
                      Math.min(
                        HIST_W - H_PAD_R - 92,
                        Math.max(H_PAD_L + 2, hXOfScore(clampedCutoff) - 44)
                      ) + 44
                    }
                    y={14.5}
                    textAnchor="middle"
                    fontSize="10"
                    fontWeight="700"
                    fill="#ffffff"
                  >
                    Cutoff &ge; {clampedCutoff.toFixed(1)}
                  </text>
                </g>

                {/* X-axis ticks */}
                {xScoreTicks.map((sc) => (
                  <text
                    key={sc}
                    x={hXOfScore(sc)}
                    y={H_PAD_T + hPlotH + 17}
                    textAnchor="middle"
                    fontSize="10.5"
                    fill="var(--nl-text-muted)"
                  >
                    {sc}
                  </text>
                ))}

                <text
                  x={H_PAD_L + hPlotW / 2}
                  y={HIST_H - 4}
                  textAnchor="middle"
                  fontSize="11"
                  fontWeight="600"
                  fill="var(--nl-text-muted)"
                >
                  FIMO Log-Odds Match Score (Motif 1 PWM)
                </text>
                <text
                  x={14}
                  y={H_PAD_T + hPlotH / 2}
                  textAnchor="middle"
                  fontSize="10.5"
                  fontWeight="600"
                  fill="var(--nl-text-muted)"
                  transform={`rotate(-90 14 ${H_PAD_T + hPlotH / 2})`}
                >
                  Total Hits
                </text>
              </svg>

              <div className={styles.hoverBar}>
                {hoveredBin ? (
                  <>
                    <span>
                      Score Bin <strong>[{hoveredBin.scoreMin}, {hoveredBin.scoreMax})</strong>
                    </span>
                    <span>
                      Bound: <strong>{hoveredBin.bound.toLocaleString('en-US')}</strong> · Unbound:{' '}
                      <strong>{hoveredBin.unbound.toLocaleString('en-US')}</strong> (
                      <strong>{hoveredBin.boundPct.toFixed(1)}%</strong> bound)
                    </span>
                  </>
                ) : (
                  <span>
                    Hover any score bin to inspect the bound-vs-unbound ratio across{' '}
                    {stage3Source.fimoTotalHits.toLocaleString('en-US')} FIMO matches.
                  </span>
                )}
              </div>
            </div>

            {/* Filtered FIMO Hit Table */}
            <div className={styles.plotCard} style={{ marginBottom: 0 }}>
              <div className={styles.plotHeader}>
                <span className={styles.plotTitle}>
                  Representative High-Scoring FIMO Hits Passing Cutoff ({filteredTopHits.length}{' '}
                  shown)
                </span>
                <span className={styles.plotMeta}>
                  {customUpload
                    ? `Filtered from ${customUpload.fileName}`
                    : 'Notice exact ATCCGGGTAATA sites that remain unbound in vivo'}
                </span>
              </div>

              <div className={styles.tableWrap}>
                <table className={styles.dataTable}>
                  <thead>
                    <tr>
                      <th>Locus / Sequence</th>
                      <th>Strand</th>
                      <th>FIMO Score</th>
                      <th>p-value</th>
                      <th>Matched Sequence</th>
                      <th>Status</th>
                    </tr>
                  </thead>
                  <tbody>
                    {filteredTopHits.length === 0 ? (
                      <tr>
                        <td
                          colSpan={6}
                          style={{ color: 'var(--nl-text-muted)', textAlign: 'center' }}
                        >
                          No representative hits pass Score &ge; {clampedCutoff.toFixed(1)} under
                          the current status filter. Lower the cutoff or select &quot;All Passing
                          Top Hits&quot;.
                        </td>
                      </tr>
                    ) : (
                      filteredTopHits.map((hit, idx) => (
                        <tr key={`${hit.chrom}:${hit.start}-${hit.end}:${hit.strand}-${idx}`}>
                          <td className={styles.mono}>
                            {hit.chrom}:{hit.start.toLocaleString('en-US')}–
                            {hit.end.toLocaleString('en-US')}
                          </td>
                          <td className={styles.mono}>{hit.strand}</td>
                          <td className={styles.mono} style={{ fontWeight: 700 }}>
                            {hit.score.toFixed(2)}
                          </td>
                          <td className={styles.mono}>{hit.pval.toExponential(2)}</td>
                          <td className={`${styles.mono} ${styles.seqBases}`}>
                            {renderColoredBases(hit.seq, false)}
                          </td>
                          <td>
                            <span
                              className={hit.bound ? styles.badgeBound : styles.badgeUnbound}
                            >
                              {hit.bound ? 'Bound' : 'Unbound'}
                            </span>
                          </td>
                        </tr>
                      ))
                    )}
                  </tbody>
                </table>
              </div>
            </div>
          </div>
        ) : null}
      </div>
    </LabShell>
  );
}

export default MemeMotifLab;

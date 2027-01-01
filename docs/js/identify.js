// identify.js: names an unknown nrfA sequence in the visitor's own browser.
//
// Same method as scripts/05_validate_refdb.R and scripts/09_classify_asvs.R:
// local alignment to the 933 primer-region peptides, BLOSUM62, gap opening 10,
// gap extension 1, identity = identical amino acids / length of the query.
// Nothing is sent anywhere.
const NrfaId = (() => {
  const AA = 'ARNDCQEGHILKMFPSTWYVBZX';
  const B62 = `4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0 -2 -1 0
-1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3 -1 0 -1
-2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3 3 0 -1
-2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3 4 1 -1
0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1 -3 -3 -2
-1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2 0 3 -1
-1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2 1 4 -1
0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3 -1 -2 -1
-2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3 0 0 -1
-1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3 -3 -3 -1
-1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1 -4 -3 -1
-1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2 0 1 -1
-1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1 -3 -1 -1
-2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1 -3 -3 -1
-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2 -2 -1 -2
1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2 0 0 0
0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0 -1 -1 0
-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3 -4 -3 -2
-2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1 -3 -2 -1
0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4 -3 -2 -1
-2 -1 3 4 -3 0 1 -1 0 -3 -4 0 -3 -3 -2 0 -1 -4 -3 -3 4 1 -1
-1 0 0 1 -3 3 4 -2 0 -3 -3 1 -1 -3 -1 0 -1 -3 -2 -2 1 4 -1
0 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -2 0 0 -2 -1 -1 -1 -1 -1`
    .split('\n').map(r => r.split(' ').map(Number));
  const W = 23, SUB = new Int32Array(W * W);
  B62.forEach((r, i) => r.forEach((v, j) => { SUB[i * W + j] = v; }));
  const enc = s => Uint8Array.from(s, c => { const i = AA.indexOf(c); return i < 0 ? 22 : i; });

  // Best local alignment score and its number of identical amino acids.
  // A gap of n amino acids costs 10 + n, as in Biostrings/pwalign. Both sequences are
  // read from their ends, because pwalign does so: it decides between equal alignments.
  function align(q, s) {
    const n = s.length, H = new Int32Array(n + 1), HM = new Int32Array(n + 1);
    const F = new Int32Array(n + 1).fill(-1e6), FM = new Int32Array(n + 1);
    let best = 0, bm = 0;
    for (let i = q.length - 1; i >= 0; i--) {
      const row = q[i] * W, a = q[i];
      let diag = 0, dm = 0, E = -1e6, EM = 0, left = 0, lm = 0;
      for (let j = 1; j <= n; j++) {
        const b = s[n - j];
        const up = H[j], um = HM[j];
        if (up - 11 > F[j] - 1) { F[j] = up - 11; FM[j] = um; } else F[j] -= 1;
        if (left - 11 > E - 1) { E = left - 11; EM = lm; } else E -= 1;
        let h = diag + SUB[row + b], m = dm + (a === b ? 1 : 0);
        if (F[j] > h) { h = F[j]; m = FM[j]; }
        if (E > h) { h = E; m = EM; }
        if (h <= 0) { h = 0; m = 0; }
        diag = up; dm = um; H[j] = h; HM[j] = m; left = h; lm = m;
        if (h > best) { best = h; bm = m; }
      }
    }
    return [best, bm];
  }

  // The piece between the two primer motifs, as in scripts/04_insilico_amplicon.py
  function region(seq) {
    for (const a of seq.matchAll(/QCH.E/g)) {
      const e = a.index + 5, k = seq.slice(e).search(/C..CH[ML]/);
      if (k >= 50 && k <= 90) return seq.slice(e + 1, e + k);
    }
    return null;
  }

  const CODE = 'KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF';
  function translate(dna) {
    let p = '';
    for (let i = 0; i + 3 <= dna.length; i += 3) {
      const [a, b, c] = [0, 1, 2].map(k => 'ACGT'.indexOf(dna[i + k]));
      p += a < 0 || b < 0 || c < 0 ? 'X' : CODE[16 * a + 4 * b + c];
    }
    return p;
  }
  const PAIR = { A: 'T', C: 'G', G: 'C', T: 'A' };
  const revcomp = d => [...d].reverse().map(c => PAIR[c] || 'N').join('');

  function parse(text) {
    const recs = [];
    let cur = null;
    for (const line of text.split(/\r?\n/)) {
      const t = line.trim();
      if (!t) continue;
      if (t[0] === '>') recs.push(cur = { name: t.slice(1).trim() || 'Sequence ' + (recs.length + 1), seq: '' });
      else { if (!cur) recs.push(cur = { name: 'Your sequence', seq: '' }); cur.seq += t.replace(/[\s\d.\-]/g, '').toUpperCase(); }
    }
    return recs;
  }

  // Peptides to search with: the protein itself, or every open stretch of the six DNA frames
  function candidates(raw) {
    const seq = raw.replace(/\*+$/, '');
    if (!seq) return { error: 'There is no sequence here.' };
    if (/[^A-Z*]/.test(seq)) return { error: 'This contains characters that are not DNA or protein letters.' };
    const dna = seq.replace(/[^ACGTUN]/g, '').length / seq.length >= 0.9;
    if (dna) {
      if (seq.length > 6000) return { error: 'This DNA is longer than 6,000 letters. Paste only the nrfA gene or the amplicon.' };
      const f = seq.replace(/U/g, 'T'), list = [];
      for (const [strand, d] of [['forward', f], ['reverse', revcomp(f)]])
        for (let k = 0; k < 3; k++)
          for (const p of translate(d.slice(k)).split('*')) if (p.length >= 20) list.push({ pep: p, from: `${strand} strand, reading frame ${k + 1}` });
      return list.length ? { type: 'DNA', list } : { error: 'This DNA is too short, or has stop codons in every reading frame. At least 60 letters are needed.' };
    }
    if (seq.includes('*')) return { error: 'This protein has a stop (*) in the middle. Check the reading frame.' };
    if (seq.length < 20) return { error: 'This protein is too short. At least 20 amino acids are needed.' };
    if (seq.length > 2000) return { error: 'This protein is longer than 2,000 amino acids. Paste only NrfA.' };
    return { type: 'protein', list: [{ pep: seq, from: null }] };
  }

  // Records of data/nrfA_reference.json -> the primer-region peptides, in database order
  // (sorted by seq_id), which decides between references with equal scores.
  const prepare = rows => {
    const refs = rows.map(r => ({ ...r, pep: region(r.seq) })).filter(r => r.pep)
      .sort((a, b) => (a.id < b.id ? -1 : 1)).map(r => ({ ...r, code: enc(r.pep) }));
    refs.all = rows;
    return refs;
  };
  const pause = () => new Promise(r => setTimeout(r));

  // refs: output of prepare(). thr: { nrfA, clade, phylum, cls } in % identity.
  async function identify(raw, refs, thr, { skip, tick } = {}) {
    const c = candidates(raw);
    if (c.error) return c;
    let win = null, t = Date.now();
    for (const cand of c.list) {
      const cut = region(cand.pep), pep = cut || cand.pep, q = enc(pep), hits = [];
      for (let i = 0; i < refs.length; i++) {
        if (skip && skip(refs[i])) continue;
        const [score, same] = align(q, refs[i].code);
        hits.push({ ref: refs[i], score, same });
        if (tick && Date.now() - t > 40) { tick(); await pause(); t = Date.now(); }
      }
      hits.sort((a, b) => b.score - a.score);       // stable: first reference wins a tie, like which.max in R
      if (!win || hits[0].score > win.hits[0].score) win = { cut: !!cut, pep, from: cand.from, hits: hits.slice(0, 5) };
    }
    const len = win.pep.length;
    // region: 50 to 90 aa, the size the thresholds were tested on. long: no primer sites, so
    // identity is counted over the reference peptide, as for the ONR proteins in script 05.
    const mode = len < 50 ? 'short' : len <= 90 ? 'region' : 'long';
    for (const h of win.hits) h.identity = Math.round(1000 * h.same / (mode === 'long' ? h.ref.pep.length : len)) / 10;
    // A pasted piece of a reference protein is reported even where no name can be given
    const exact = refs.all.find(r => c.list.some(p => p.pep.length >= 50 && r.seq.includes(p.pep))) || null;
    const top = win.hits[0], id = top.identity, ok = mode !== 'short' && id >= thr.nrfA;
    return {
      type: c.type, exact, mode, len, cut: win.cut, from: win.from, pep: win.pep, hits: win.hits, identity: id, nrfA: ok,
      clade: ok && id >= thr.clade ? top.ref.clade : null,
      phylum: ok && mode === 'region' && id >= thr.phylum ? top.ref.phylum : null,
      cls: ok && mode === 'region' && id >= thr.cls ? top.ref.cls : null
    };
  }
  return { parse, identify, prepare, region, align, enc };
})();
if (typeof module !== 'undefined') module.exports = NrfaId;

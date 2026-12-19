/* HelixForge Standalone Client-Side Engine — Part 1
 * Matrices, Alignment/MSA, BLAST, HMM, Motif, Monte Carlo & Sandboxes, Genomics, NGS, Omics ML
 */
(() => {
  "use strict";

  const HF = (typeof window !== "undefined" ? (window._HFEngine = window._HFEngine || {}) : (global._HFEngine = global._HFEngine || {}));

  /* ---------------- Seeded PRNG (Mulberry32 + Box-Muller) ---------------- */
  function createRng(seed = 42) {
    let a = (seed >>> 0) || 1;
    function random() {
      a |= 0;
      a = (a + 0x6d2b79f5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    }
    function uniform(lo, hi) { return lo + (hi - lo) * random(); }
    function randint(lo, hi) { return lo + Math.floor(random() * (hi - lo + 1)); }
    function randrange(n) { return Math.floor(random() * n); }
    function choice(arr) { return arr[Math.floor(random() * arr.length)]; }
    function shuffle(arr) {
      for (let i = arr.length - 1; i > 0; i--) {
        const j = Math.floor(random() * (i + 1));
        [arr[i], arr[j]] = [arr[j], arr[i]];
      }
      return arr;
    }
    function sampleIndices(n, k) {
      const idx = Array.from({ length: n }, (_, i) => i);
      shuffle(idx);
      return idx.slice(0, k);
    }
    function gauss(mu = 0, sigma = 1) {
      let u1 = 0, u2 = 0;
      while (u1 <= 1e-12) u1 = random();
      u2 = random();
      return mu + sigma * Math.sqrt(-2.0 * Math.log(u1)) * Math.cos(2.0 * Math.PI * u2);
    }
    return { random, uniform, randint, randrange, choice, shuffle, sampleIndices, gauss };
  }

  function roundN(v, n = 2) {
    const f = Math.pow(10, n);
    return Math.round((v + Number.EPSILON) * f) / f;
  }

  function parseSequencesPayload(raw) {
    if (Array.isArray(raw)) {
      return raw.map((item, idx) =>
        typeof item === "object" && item !== null
          ? { name: String(item.name || `Seq_${idx + 1}`), seq: String(item.seq || "") }
          : { name: `Seq_${idx + 1}`, seq: String(item) }
      );
    }
    const text = String(raw || "");
    const lines = text.split(/\r?\n/).map((l) => l.trim()).filter(Boolean);
    if (lines.some((l) => l.startsWith(">"))) {
      const records = [];
      let name = null;
      let buf = [];
      for (const ln of lines) {
        if (ln.startsWith(">")) {
          if (name !== null && buf.length) records.push({ name, seq: buf.join("") });
          name = ln.slice(1).trim() || `Seq_${records.length + 1}`;
          buf = [];
        } else {
          buf.push(ln);
        }
      }
      if (name !== null && buf.length) records.push({ name, seq: buf.join("") });
      return records;
    }
    return lines.map((ln, i) => ({ name: `Seq_${i + 1}`, seq: ln }));
  }

  /* ---------------- Biological Matrices & Constants ---------------- */
  const CODON_TABLE = {
    TTT: "F", TTC: "F", TTA: "L", TTG: "L", CTT: "L", CTC: "L", CTA: "L", CTG: "L",
    ATT: "I", ATC: "I", ATA: "I", ATG: "M", GTT: "V", GTC: "V", GTA: "V", GTG: "V",
    TCT: "S", TCC: "S", TCA: "S", TCG: "S", CCT: "P", CCC: "P", CCA: "P", CCG: "P",
    ACT: "T", ACC: "T", ACA: "T", ACG: "T", GCT: "A", GCC: "A", GCA: "A", GCG: "A",
    TAT: "Y", TAC: "Y", TAA: "*", TAG: "*", CAT: "H", CAC: "H", CAA: "Q", CAG: "Q",
    AAT: "N", AAC: "N", AAA: "K", AAG: "K", GAT: "D", GAC: "D", GAA: "E", GAG: "E",
    TGT: "C", TGC: "C", TGA: "*", TGG: "W", CGT: "R", CGC: "R", CGA: "R", CGG: "R",
    AGT: "S", AGC: "S", AGA: "R", AGG: "R", GGT: "G", GGC: "G", GGA: "G", GGG: "G",
  };
  const AA_1_TO_3 = {
    A: "ALA", R: "ARG", N: "ASN", D: "ASP", C: "CYS", Q: "GLN", E: "GLU", G: "GLY", H: "HIS", I: "ILE",
    L: "LEU", K: "LYS", M: "MET", F: "PHE", P: "PRO", S: "SER", T: "THR", W: "TRP", Y: "TYR", V: "VAL",
  };
  const AA_3_TO_1 = Object.fromEntries(Object.entries(AA_1_TO_3).map(([k, v]) => [v, k]));
  const AA_WEIGHTS = {
    A: 89.09, R: 174.20, N: 132.12, D: 133.10, C: 121.16, Q: 146.15, E: 147.13, G: 75.07, H: 155.16, I: 131.18,
    L: 131.18, K: 146.19, M: 149.21, F: 165.19, P: 115.13, S: 105.09, T: 119.12, W: 204.23, Y: 181.19, V: 117.15,
  };
  const KYTE_DOOLITTLE = {
    I: 4.5, V: 4.2, L: 3.8, F: 2.8, C: 2.5, M: 1.9, A: 1.8, G: -0.4, T: -0.7, S: -0.8,
    W: -0.9, Y: -1.3, P: -1.6, H: -3.2, E: -3.5, Q: -3.5, D: -3.5, N: -3.5, K: -3.9, R: -4.5,
  };
  const CHOU_FASMAN = {
    A: [1.42, 0.83, 0.66], R: [0.98, 0.93, 0.95], N: [0.67, 0.89, 1.56], D: [1.01, 0.54, 1.46], C: [0.70, 1.19, 1.19],
    Q: [1.11, 1.10, 0.98], E: [1.51, 0.37, 0.74], G: [0.57, 0.75, 1.56], H: [1.00, 0.87, 0.95], I: [1.08, 1.60, 0.47],
    L: [1.21, 1.30, 0.59], K: [1.16, 0.74, 1.01], M: [1.45, 1.05, 0.60], F: [1.13, 1.38, 0.60], P: [0.57, 0.55, 1.52],
    S: [0.77, 0.75, 1.43], T: [0.83, 1.19, 0.96], W: [1.08, 1.37, 0.96], Y: [0.69, 1.47, 1.14], V: [1.06, 1.70, 0.50],
  };
  const PKA_N_TERM = 8.6, PKA_C_TERM = 3.6;
  const PKA_POS = { K: 10.8, R: 12.5, H: 6.5 };
  const PKA_NEG = { D: 3.9, E: 4.1, C: 8.5, Y: 10.1 };
  const BLOSUM62_ORDER = "ARNDCQEGHILKMFPSTWYV";
  const _B62 = [
    [4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0],
    [-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3],
    [-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3],
    [-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3],
    [0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1],
    [-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2],
    [-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2],
    [0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3],
    [-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3],
    [-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3],
    [-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1],
    [-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2],
    [-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1],
    [-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1],
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2],
    [1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2],
    [0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0],
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3],
    [-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1],
    [0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4],
  ];
  const _P250 = [
    [2,-2,0,0,-2,0,0,1,-1,-1,-2,-1,-1,-3,1,1,1,-6,-3,0],
    [-2,6,0,-1,-4,1,-1,-3,2,-2,-3,3,0,-4,0,0,-1,2,-4,-2],
    [0,0,2,2,-4,1,1,0,2,-2,-3,1,-2,-3,0,1,0,-4,-2,-2],
    [0,-1,2,4,-5,2,3,1,1,-2,-4,0,-3,-6,-1,0,0,-7,-4,-2],
    [-2,-4,-4,-5,12,-5,-5,-3,-3,-2,-6,-5,-5,-4,-3,0,-2,-8,0,-2],
    [0,1,1,2,-5,4,2,-1,3,-2,-2,1,-1,-5,0,-1,-1,-5,-4,-2],
    [0,-1,1,3,-5,2,4,0,1,-2,-3,0,-2,-5,-1,0,0,-7,-4,-2],
    [1,-3,0,1,-3,-1,0,5,-2,-3,-4,-2,-3,-5,0,1,0,-7,-5,-1],
    [-1,2,2,1,-3,3,1,-2,6,-2,-2,0,-2,-2,0,-1,-1,-3,0,-2],
    [-1,-2,-2,-2,-2,-2,-2,-3,-2,5,2,-2,2,1,-2,-1,0,-5,-1,4],
    [-2,-3,-3,-4,-6,-2,-3,-4,-2,2,6,-3,4,2,-3,-3,-2,-2,-1,2],
    [-1,3,1,0,-5,1,0,-2,0,-2,-3,5,0,-5,-1,0,0,-3,-4,-2],
    [-1,0,-2,-3,-5,-1,-2,-3,-2,2,4,0,6,0,-2,-2,-1,-4,-2,2],
    [-3,-4,-3,-6,-4,-5,-5,-5,-2,1,2,-5,0,9,-5,-3,-3,0,7,-1],
    [1,0,0,-1,-3,0,-1,0,0,-2,-3,-1,-2,-5,6,1,0,-6,-5,-1],
    [1,0,1,0,0,-1,0,1,-1,-1,-3,0,-2,-3,1,2,1,-2,-3,-1],
    [1,-1,0,0,-2,-1,0,0,-1,0,-2,0,-1,-3,0,1,3,-5,-3,0],
    [-6,2,-4,-7,-8,-5,-7,-7,-3,-5,-2,-3,-4,0,-6,-2,-5,17,0,-6],
    [-3,-4,-2,-4,0,-4,-4,-5,0,-1,-1,-4,-2,7,-5,-3,-3,0,10,-2],
    [0,-2,-2,-2,-2,-2,-2,-1,-2,4,2,-2,2,-1,-1,-1,0,-6,-2,4],
  ];
  const BLOSUM62 = {};
  const PAM250 = {};
  for (let i = 0; i < BLOSUM62_ORDER.length; i++) {
    for (let j = 0; j < BLOSUM62_ORDER.length; j++) {
      const k = BLOSUM62_ORDER[i] + BLOSUM62_ORDER[j];
      BLOSUM62[k] = _B62[i][j];
      PAM250[k] = _P250[i][j];
    }
  }
  const RESTRICTION_ENZYMES = {
    EcoRI: ["GAATTC", 1], BamHI: ["GGATCC", 1], HindIII: ["AAGCTT", 1], XhoI: ["CTCGAG", 1],
    SalI: ["GTCGAC", 1], PstI: ["CTGCAG", 5], KpnI: ["GGTACC", 5], SacI: ["GAGCTC", 5],
    SmaI: ["CCCGGG", 3], EcoRV: ["GATATC", 3], NotI: ["GCGGCCGC", 2], PacI: ["TTAATTAA", 5],
    BglII: ["AGATCT", 1], NcoI: ["CCATGG", 1], NdeI: ["CATATG", 2], XbaI: ["TCTAGA", 1],
  };

  function scorePair(a, b, matrix = "identity", match = 2, mismatch = -1) {
    const au = a.toUpperCase(), bu = b.toUpperCase();
    if (matrix === "blosum62") { const v = BLOSUM62[au + bu]; return v !== undefined ? v : (au !== bu ? -4 : 4); }
    if (matrix === "pam250") { const v = PAM250[au + bu]; return v !== undefined ? v : (au !== bu ? -4 : 4); }
    return au === bu ? match : mismatch;
  }

  /* ---------------- Substitution Matrix Explorer ---------------- */
  const AA_BACKGROUND_FREQ = {
    A: 0.074, R: 0.052, N: 0.045, D: 0.054, C: 0.025, Q: 0.034, E: 0.054, G: 0.074, H: 0.026, I: 0.068,
    L: 0.099, K: 0.058, M: 0.025, F: 0.047, P: 0.039, S: 0.057, T: 0.051, W: 0.013, Y: 0.032, V: 0.073,
  };

  function substitutionMatrixExplorer(name = "blosum62") {
    const key = String(name || "blosum62").toLowerCase() === "pam250" ? "pam250" : "blosum62";
    const mat = key === "pam250" ? PAM250 : BLOSUM62;
    const label = key === "pam250" ? "PAM250 (percent accepted mutation, 250 MY)" : "BLOSUM62 (blocks, 62% identity clustering)";
    const order = BLOSUM62_ORDER.split("");
    const p = AA_BACKGROUND_FREQ;
    const matrix = [], cells = [];
    for (const a of order) {
      const row = [];
      for (const b of order) {
        const s = mat[a + b] ?? 0;
        row.push(s);
        const bits = s / 2;
        const pI = p[a] ?? 0.05, pJ = p[b] ?? 0.05;
        cells.push({ row: a, col: b, score: s, bits: roundN(bits, 2), odds: roundN(Math.pow(2, bits), 3), expected_pair_freq: roundN(Math.min(1, pI * pJ * Math.pow(2, bits)), 4) });
      }
      matrix.push(row);
    }
    const flat = matrix.flat();
    const expectedScore = order.reduce((acc, a, i) => acc + order.reduce((s2, b, j) => s2 + (p[a] ?? 0.05) * (p[b] ?? 0.05) * matrix[i][j], 0), 0);
    let informationBits = 0;
    order.forEach((a, i) => order.forEach((b, j) => {
      const bits = matrix[i][j] / 2;
      informationBits += (p[a] ?? 0.05) * (p[b] ?? 0.05) * Math.pow(2, bits) * bits;
    }));
    return {
      name: key, label, order, matrix,
      diagonal: order.map((a) => mat[a + a] ?? 0),
      min_score: Math.min(...flat), max_score: Math.max(...flat),
      mean_score: roundN(flat.reduce((a, b) => a + b, 0) / flat.length, 3),
      expected_score: roundN(expectedScore, 3),
      information_bits: roundN(informationBits, 3),
      most_frequent_residue: order.reduce((best, a) => ((p[a] ?? 0) > (p[best] ?? 0) ? a : best), order[0]),
      background_freq: Object.fromEntries(order.map((a) => [a, p[a] ?? 0.05])),
      cells,
      formula: "score_ij = 2 * log2( q_ij / (p_i * p_j) )  [half-bit units]",
    };
  }

  /* ---------------- Karlin-Altschul Statistics ---------------- */
  const KARLIN_ALTSCHUL_PARAMS = {
    blastp: { lambda: 0.318, K: 0.134, H: 0.40, matrix: "BLOSUM62, gap 11/1" },
    blastn: { lambda: 1.33, K: 0.621, H: 0.78, matrix: "blastn reward 2 / penalty -3" },
  };

  function karlinAltschulStats(rawScore = 50, queryLength = 100, dbLength = 5000000, program = "blastp", evalueCutoff = 10) {
    const prog = String(program).toLowerCase() === "blastn" ? "blastn" : "blastp";
    const params = KARLIN_ALTSCHUL_PARAMS[prog];
    const lam = params.lambda, kStat = params.K, hStat = params.H;
    const m = Math.max(1, Math.round(queryLength)), n = Math.max(1, Math.round(dbLength));
    const score = +rawScore, ln2 = Math.log(2);
    const bitScore = (lam * score - Math.log(kStat)) / ln2;
    const eValue = m * n * Math.exp(-lam * score);
    const requiredRaw = (Math.log(m * n / Math.max(evalueCutoff, 1e-300)) + Math.log(kStat)) / lam;
    const requiredBit = Math.log(m * n / Math.max(evalueCutoff, 1e-300)) / ln2;
    const maxScore = Math.max(score * 2, requiredRaw * 1.3, 40);
    const scoreCurve = [];
    for (let step = 0; step <= 40; step++) {
      const s = roundN((maxScore * step) / 40, 2);
      const e = m * n * Math.exp(-lam * s);
      scoreCurve.push({ raw_score: s, e_value: Number(e.toPrecision(3)), neg_log10_e: roundN(-Math.log10(Math.max(e, 1e-300)), 3) });
    }
    const dbCurve = [];
    for (let expo = 2; expo <= 10; expo++) {
      const d = Math.pow(10, expo);
      const e = m * d * Math.exp(-lam * score);
      dbCurve.push({ db_length: d, e_value: Number(e.toPrecision(3)), neg_log10_e: roundN(-Math.log10(Math.max(e, 1e-300)), 3) });
    }
    const verdict = eValue <= evalueCutoff
      ? "Significant hit at the chosen E-value cutoff"
      : (eValue <= 10 ? "Suggestive hit; confirm with a larger database or profile method" : "Not significant; score is consistent with random chance");
    return {
      program: prog, lambda: lam, k: kStat, h: hStat, scoring_scheme: params.matrix,
      raw_score: score, query_length: m, db_length: n, search_space: m * n,
      bit_score: roundN(bitScore, 2), e_value: Number(eValue.toPrecision(3)),
      p_value: Number((1 - Math.exp(-Math.min(eValue, 50))).toPrecision(3)),
      evalue_cutoff: evalueCutoff, required_bit_score: roundN(requiredBit, 2), required_raw_score: roundN(requiredRaw, 2),
      verdict, score_curve: scoreCurve, db_curve: dbCurve,
      formula: "S' = (lambda*S - ln K)/ln2   |   E = m*n*exp(-lambda*S)",
    };
  }

  /* ---------------- Phase Plane & Nullclines ---------------- */
  function toggleSwitchEquilibria(alpha1 = 6, alpha2 = 6, hillN = 3) {
    const g = (u) => {
      const v = alpha2 / (1 + Math.pow(Math.max(u, 0), hillN));
      return alpha1 / (1 + Math.pow(v, hillN)) - u;
    };
    const samples = 400, lo = 0, hi = Math.max(alpha1, 1e-3);
    const roots = [];
    let prevU = lo, prevG = g(prevU);
    for (let k = 1; k <= samples; k++) {
      const u = lo + ((hi - lo) * k) / samples;
      const gu = g(u);
      if (Math.abs(gu) < 1e-12) roots.push(u);
      else if (prevG * gu < 0) {
        let a = prevU, b = u, ga = prevG;
        for (let it = 0; it < 50; it++) {
          const mid = 0.5 * (a + b), gm = g(mid);
          if (ga * gm <= 0) b = mid;
          else { a = mid; ga = gm; }
        }
        roots.push(0.5 * (a + b));
      }
      prevU = u; prevG = gu;
    }
    const dedup = [];
    for (const r of roots) if (!dedup.length || Math.abs(r - dedup[dedup.length - 1]) > 1e-4) dedup.push(r);
    return dedup.map((uStar) => {
      const vStar = alpha2 / (1 + Math.pow(Math.max(uStar, 0), hillN));
      const dfDv = (-alpha1 * hillN * Math.pow(Math.max(vStar, 1e-12), hillN - 1)) / Math.pow(1 + Math.pow(vStar, hillN), 2);
      const dgDu = (-alpha2 * hillN * Math.pow(Math.max(uStar, 1e-12), hillN - 1)) / Math.pow(1 + Math.pow(uStar, hillN), 2);
      const detJ = 1 - dfDv * dgDu;
      return { u: roundN(uStar, 3), v: roundN(vStar, 3), stability: detJ > 0 ? "stable" : "unstable saddle" };
    });
  }

  function phasePlane(model = "genetic_toggle_switch", grid = 21, xMax = null, yMax = null, params = {}) {
    const p = params || {};
    let names, rhs;
    if (model === "genetic_toggle_switch") {
      const alpha1 = +(p.alpha1 ?? 6), alpha2 = +(p.alpha2 ?? 6), hill = +(p.hill_n ?? 3);
      names = ["Repressor_U", "Repressor_V"];
      rhs = (x, y) => [alpha1 / (1 + Math.pow(Math.max(y, 0), hill)) - x, alpha2 / (1 + Math.pow(Math.max(x, 0), hill)) - y];
    } else {
      const alpha = +(p.alpha ?? 0.9), beta = +(p.beta ?? 0.05), delta = +(p.delta ?? 0.025), gamma = +(p.gamma ?? 0.6);
      names = ["Prey", "Predator"];
      rhs = (x, y) => [alpha * x - beta * x * y, delta * x * y - gamma * y];
    }
    const n = Math.max(9, Math.min(Math.round(grid), 41));
    const xm = Math.max(1e-3, +(xMax ?? (model === "genetic_toggle_switch" ? +(p.alpha1 ?? 6) * 1.3 : 70)));
    const ym = Math.max(1e-3, +(yMax ?? (model === "genetic_toggle_switch" ? +(p.alpha2 ?? 6) * 1.3 : 22)));
    const field = [];
    for (let i = 0; i < n; i++) {
      const x = (xm * i) / (n - 1);
      for (let j = 0; j < n; j++) {
        const y = (ym * j) / (n - 1);
        const [dx, dy] = rhs(x, y);
        field.push({ x: roundN(x, 4), y: roundN(y, 4), dx: roundN(dx, 4), dy: roundN(dy, 4) });
      }
    }
    const xNull = [], yNull = [];
    const steps = 60;
    for (let k = 0; k <= steps; k++) {
      const val = (model === "genetic_toggle_switch" ? xm : ym) * k / steps;
      if (model === "genetic_toggle_switch") {
        const hill = +(p.hill_n ?? 3);
        xNull.push([roundN(+(p.alpha1 ?? 6) / (1 + Math.pow(val, hill)), 4), roundN(val, 4)]);
        yNull.push([roundN(val, 4), roundN(+(p.alpha2 ?? 6) / (1 + Math.pow(val, hill)), 4)]);
      } else {
        xNull.push([roundN(+(p.gamma ?? 0.6) / +(p.delta ?? 0.025), 4), roundN(val, 4)]);
        yNull.push([roundN(val, 4), roundN(+(p.alpha ?? 0.9) / +(p.beta ?? 0.05), 4)]);
      }
    }
    const equilibria = model === "genetic_toggle_switch"
      ? toggleSwitchEquilibria(+(p.alpha1 ?? 6), +(p.alpha2 ?? 6), +(p.hill_n ?? 3))
      : [{ x: roundN(+(p.gamma ?? 0.6) / +(p.delta ?? 0.025), 3), y: roundN(+(p.alpha ?? 0.9) / +(p.beta ?? 0.05), 3), stability: "neutral centre" }, { x: 0, y: 0, stability: "unstable saddle" }];
    return { model, species: names, x_max: roundN(xm, 3), y_max: roundN(ym, 3), grid: n, field, x_nullcline: xNull, y_nullcline: yNull, equilibria, axes: { x: names[0], y: names[1] } };
  }

  /* ---------------- Alignment & MSA ---------------- */
  function tokenizeAlign(seq, tokenMode = "char") {
    if (tokenMode === "word") return seq.trim().split(/\s+/).filter(Boolean);
    if (tokenMode === "raw_char") return seq.trim().split("");
    return seq.trim().toUpperCase().split("");
  }
  function tokenScore(a, b, matrix, match, mismatch, tokenMode) {
    if (tokenMode === "word" || tokenMode === "raw_char") return a === b ? match : mismatch;
    return scorePair(a, b, matrix, match, mismatch);
  }
  function formatAlignment(aln1, aln2, matrix, match, mismatch, tokenMode) {
    const mid = [];
    let identities = 0, positives = 0, gaps = 0;
    for (let i = 0; i < aln1.length; i++) {
      const a = aln1[i], b = aln2[i];
      if (a === "-" || b === "-") { mid.push(" "); gaps++; }
      else if (a === b) { mid.push("|"); identities++; positives++; }
      else if (tokenScore(a, b, matrix, match, mismatch, tokenMode) > 0) { mid.push(":"); positives++; }
      else mid.push(".");
    }
    const len = Math.max(aln1.length, 1);
    const sep = tokenMode === "word" ? " " : "";
    return {
      aligned_seq1: aln1.join(sep), midline: mid.join(sep), aligned_seq2: aln2.join(sep),
      aligned_tokens1: aln1, aligned_tokens2: aln2, length: aln1.length,
      identities, identity_pct: roundN(100 * identities / len, 2),
      positives, similarity_pct: roundN(100 * positives / len, 2), gaps,
    };
  }

  function needlemanWunsch(seq1, seq2, opts = {}) {
    const matrix = opts.matrix ?? "identity";
    let match = opts.match ?? 2, mismatch = opts.mismatch ?? -1;
    let gapOpen = opts.gap_open ?? -5, gapExtend = opts.gap_extend ?? -1;
    let affine = opts.affine ?? true;
    const returnMatrix = opts.return_matrix ?? true;
    const tokenMode = opts.token_mode ?? "char";
    const levenshtein = opts.levenshtein ?? false;
    const t1 = tokenizeAlign(seq1, tokenMode), t2 = tokenizeAlign(seq2, tokenMode);
    const n = t1.length, m = t2.length;
    if (levenshtein) { match = 0; mismatch = -1; gapOpen = -1; affine = false; }

    let score, aln1 = [], aln2 = [], path = [], matrixOut = null, cellDetails = null;
    if (!affine) {
      const gap = gapOpen;
      const dp = Array.from({ length: n + 1 }, () => Array(m + 1).fill(0));
      const ptr = Array.from({ length: n + 1 }, () => Array(m + 1).fill(0));
      const details = n * m <= 2500 ? Array.from({ length: n + 1 }, () => Array.from({ length: m + 1 }, () => ({ dir: "init", formula: "Base (0,0) = 0" }))) : null;
      for (let i = 1; i <= n; i++) {
        dp[i][0] = i * gap; ptr[i][0] = 2;
        if (details) details[i][0] = { dir: "up", up: dp[i - 1][0] + gap, formula: `Up: ${dp[i - 1][0]} + (${gap}) = ${dp[i][0]}` };
      }
      for (let j = 1; j <= m; j++) {
        dp[0][j] = j * gap; ptr[0][j] = 3;
        if (details) details[0][j] = { dir: "left", left: dp[0][j - 1] + gap, formula: `Left: ${dp[0][j - 1]} + (${gap}) = ${dp[0][j]}` };
      }
      for (let i = 1; i <= n; i++) {
        for (let j = 1; j <= m; j++) {
          const sub = tokenScore(t1[i - 1], t2[j - 1], matrix, match, mismatch, tokenMode);
          const diag = dp[i - 1][j - 1] + sub, up = dp[i - 1][j] + gap, left = dp[i][j - 1] + gap;
          const best = Math.max(diag, up, left);
          dp[i][j] = best;
          ptr[i][j] = best === diag ? 1 : (best === up ? 2 : 3);
          if (details) {
            const chosen = best === diag ? "diag" : (best === up ? "up" : "left");
            details[i][j] = { dir: chosen, sub, diag, up, left, formula: `Diag=${dp[i - 1][j - 1]}+(${sub})=${diag} | Up=${dp[i - 1][j]}+(${gap})=${up} | Left=${dp[i][j - 1]}+(${gap})=${left} -> ${best} (${chosen})` };
          }
        }
      }
      path.push([n, m]);
      let i = n, j = m;
      while (i > 0 || j > 0) {
        if (ptr[i][j] === 1) { aln1.push(t1[i - 1]); aln2.push(t2[j - 1]); i--; j--; }
        else if (ptr[i][j] === 2) { aln1.push(t1[i - 1]); aln2.push("-"); i--; }
        else { aln1.push("-"); aln2.push(t2[j - 1]); j--; }
        path.push([i, j]);
      }
      score = dp[n][m];
      matrixOut = returnMatrix && n * m <= 2500 ? dp : null;
      cellDetails = returnMatrix ? details : null;
    } else {
      const NEG_INF = -1e9;
      const M = Array.from({ length: n + 1 }, () => Array(m + 1).fill(NEG_INF));
      const X = Array.from({ length: n + 1 }, () => Array(m + 1).fill(NEG_INF));
      const Y = Array.from({ length: n + 1 }, () => Array(m + 1).fill(NEG_INF));
      M[0][0] = 0;
      for (let i = 1; i <= n; i++) X[i][0] = gapOpen + (i - 1) * gapExtend;
      for (let j = 1; j <= m; j++) Y[0][j] = gapOpen + (j - 1) * gapExtend;
      for (let i = 1; i <= n; i++) {
        for (let j = 1; j <= m; j++) {
          const sub = tokenScore(t1[i - 1], t2[j - 1], matrix, match, mismatch, tokenMode);
          M[i][j] = Math.max(M[i - 1][j - 1], X[i - 1][j - 1], Y[i - 1][j - 1]) + sub;
          X[i][j] = Math.max(M[i - 1][j] + gapOpen, X[i - 1][j] + gapExtend, Y[i - 1][j] + gapOpen);
          Y[i][j] = Math.max(M[i][j - 1] + gapOpen, Y[i][j - 1] + gapExtend, X[i][j - 1] + gapOpen);
        }
      }
      score = Math.max(M[n][m], X[n][m], Y[n][m]);
      let st = score === M[n][m] ? "M" : (score === X[n][m] ? "X" : "Y");
      path.push([n, m]);
      let i = n, j = m;
      while (i > 0 || j > 0) {
        if (st === "M") {
          const sub = tokenScore(t1[i - 1], t2[j - 1], matrix, match, mismatch, tokenMode);
          const prev = M[i][j] - sub;
          aln1.push(t1[i - 1]); aln2.push(t2[j - 1]);
          st = prev === M[i - 1][j - 1] ? "M" : (prev === X[i - 1][j - 1] ? "X" : "Y");
          i--; j--;
        } else if (st === "X") {
          aln1.push(t1[i - 1]); aln2.push("-");
          if (i === 1 && j === 0) st = "M";
          else if (X[i][j] === X[i - 1][j] + gapExtend) st = "X";
          else if (X[i][j] === M[i - 1][j] + gapOpen) st = "M";
          else st = "Y";
          i--;
        } else {
          aln1.push("-"); aln2.push(t2[j - 1]);
          if (j === 1 && i === 0) st = "M";
          else if (Y[i][j] === Y[i][j - 1] + gapExtend) st = "Y";
          else if (Y[i][j] === M[i][j - 1] + gapOpen) st = "M";
          else st = "X";
          j--;
        }
        path.push([i, j]);
      }
      const dp = Array.from({ length: n + 1 }, (_, r) => Array.from({ length: m + 1 }, (__, c) => Math.max(M[r][c], X[r][c], Y[r][c])));
      dp[0][0] = 0;
      matrixOut = returnMatrix && n * m <= 2500 ? dp : null;
      if (returnMatrix && n * m <= 2500) {
        cellDetails = Array.from({ length: n + 1 }, (_, r) =>
          Array.from({ length: m + 1 }, (__, c) => ({
            dir: "affine",
            formula: `M=${M[r][c] > -1e8 ? M[r][c] : "-inf"}, X=${X[r][c] > -1e8 ? X[r][c] : "-inf"}, Y=${Y[r][c] > -1e8 ? Y[r][c] : "-inf"} -> ${dp[r][c]}`,
          }))
        );
      }
    }
    aln1.reverse(); aln2.reverse(); path.reverse();
    const res = formatAlignment(aln1, aln2, matrix, match, mismatch, tokenMode);
    return Object.assign(res, {
      algorithm: levenshtein ? "Levenshtein Edit Distance" : (affine ? "Needleman-Wunsch (Gotoh Affine)" : "Needleman-Wunsch (Linear)"),
      score: levenshtein ? Math.abs(score) : score,
      edit_distance: levenshtein ? Math.abs(score) : null,
      traceback: matrixOut ? path : [],
      dp_matrix: matrixOut, cell_details: cellDetails,
      tokens1: t1, tokens2: t2,
      seq1: tokenMode !== "word" ? t1.join("") : t1.join(" "),
      seq2: tokenMode !== "word" ? t2.join("") : t2.join(" "),
    });
  }

  function smithWaterman(seq1, seq2, opts = {}) {
    const matrix = opts.matrix ?? "identity", match = opts.match ?? 3, mismatch = opts.mismatch ?? -2;
    const gapPenalty = opts.gap_penalty ?? -2, returnMatrix = opts.return_matrix ?? true, tokenMode = opts.token_mode ?? "char";
    const t1 = tokenizeAlign(seq1, tokenMode), t2 = tokenizeAlign(seq2, tokenMode);
    const n = t1.length, m = t2.length;
    const dp = Array.from({ length: n + 1 }, () => Array(m + 1).fill(0));
    const ptr = Array.from({ length: n + 1 }, () => Array(m + 1).fill(0));
    const details = n * m <= 2500 ? Array.from({ length: n + 1 }, () => Array.from({ length: m + 1 }, () => ({ dir: "zero", formula: "0 (Local floor)" }))) : null;
    let bestScore = 0, bestI = 0, bestJ = 0;
    for (let i = 1; i <= n; i++) {
      for (let j = 1; j <= m; j++) {
        const sub = tokenScore(t1[i - 1], t2[j - 1], matrix, match, mismatch, tokenMode);
        const diag = dp[i - 1][j - 1] + sub, up = dp[i - 1][j] + gapPenalty, left = dp[i][j - 1] + gapPenalty;
        const val = Math.max(0, diag, up, left);
        dp[i][j] = val;
        let chosen;
        if (val === 0) { ptr[i][j] = 0; chosen = "zero"; }
        else if (val === diag) { ptr[i][j] = 1; chosen = "diag"; }
        else if (val === up) { ptr[i][j] = 2; chosen = "up"; }
        else { ptr[i][j] = 3; chosen = "left"; }
        if (details) details[i][j] = { dir: chosen, formula: `max(0, Diag=${diag}, Up=${up}, Left=${left}) = ${val} (${chosen})` };
        if (val > bestScore) { bestScore = val; bestI = i; bestJ = j; }
      }
    }
    let i = bestI, j = bestJ;
    const end1 = i, end2 = j, aln1 = [], aln2 = [], path = [[i, j]];
    while (i > 0 && j > 0 && dp[i][j] > 0) {
      if (ptr[i][j] === 1) { aln1.push(t1[i - 1]); aln2.push(t2[j - 1]); i--; j--; }
      else if (ptr[i][j] === 2) { aln1.push(t1[i - 1]); aln2.push("-"); i--; }
      else { aln1.push("-"); aln2.push(t2[j - 1]); j--; }
      path.push([i, j]);
    }
    path.reverse(); aln1.reverse(); aln2.reverse();
    const res = formatAlignment(aln1, aln2, matrix, match, mismatch, tokenMode);
    return Object.assign(res, {
      algorithm: "Smith-Waterman (Local)", score: bestScore,
      start1: i + 1, end1, start2: j + 1, end2,
      traceback: returnMatrix && n * m <= 2500 ? path : [],
      dp_matrix: returnMatrix && n * m <= 2500 ? dp : null,
      cell_details: returnMatrix ? details : null,
      tokens1: t1, tokens2: t2,
      seq1: tokenMode !== "word" ? t1.join("") : t1.join(" "),
      seq2: tokenMode !== "word" ? t2.join("") : t2.join(" "),
    });
  }

  function dotPlot(seq1, seq2, window = 5, threshold = 4) {
    const s1 = seq1.trim().toUpperCase(), s2 = seq2.trim().toUpperCase();
    const w = Math.max(1, Math.min(window, Math.min(s1.length, s2.length) || 1));
    const th = Math.max(1, Math.min(threshold, w));
    const comp = { A: "T", T: "A", C: "G", G: "C", U: "A" };
    const s2rc = s2.split("").reverse().map((c) => comp[c] || c).join("");
    const points = [], revPoints = [];
    for (let i = 0; i <= s1.length - w; i++) {
      for (let j = 0; j <= s2.length - w; j++) {
        let m = 0, rm = 0;
        for (let k = 0; k < w; k++) {
          if (s1[i + k] === s2[j + k]) m++;
          if (s1[i + k] === s2rc[j + k]) rm++;
        }
        if (m >= th && points.length < 4000) points.push([i + Math.floor(w / 2), j + Math.floor(w / 2), m]);
        if (rm >= th && revPoints.length < 4000) revPoints.push([i + Math.floor(w / 2), s2.length - 1 - (j + Math.floor(w / 2)), rm]);
      }
    }
    return { seq1: s1, seq2: s2, window: w, threshold: th, forward_points: points, reverse_points: revPoints };
  }

  function alignProfiles(prof1, prof2, matrix = "identity", match = 2, mismatch = -1, gapPenalty = -3) {
    const n = prof1[0].length, m = prof2[0].length;
    function colScore(c1, c2) {
      let tot = 0, cnt = 0;
      for (const sa of prof1) {
        const a = sa[c1];
        for (const sb of prof2) {
          const b = sb[c2];
          if (a === "-" && b === "-") tot += 0;
          else if (a === "-" || b === "-") tot += gapPenalty;
          else tot += scorePair(a, b, matrix, match, mismatch);
          cnt++;
        }
      }
      return tot / Math.max(cnt, 1);
    }
    const dp = Array.from({ length: n + 1 }, () => Array(m + 1).fill(0));
    const ptr = Array.from({ length: n + 1 }, () => Array(m + 1).fill(0));
    for (let i = 1; i <= n; i++) { dp[i][0] = i * gapPenalty; ptr[i][0] = 2; }
    for (let j = 1; j <= m; j++) { dp[0][j] = j * gapPenalty; ptr[0][j] = 3; }
    for (let i = 1; i <= n; i++) {
      for (let j = 1; j <= m; j++) {
        const d = dp[i - 1][j - 1] + colScore(i - 1, j - 1), u = dp[i - 1][j] + gapPenalty, l = dp[i][j - 1] + gapPenalty;
        const best = Math.max(d, u, l);
        dp[i][j] = best; ptr[i][j] = best === d ? 1 : (best === u ? 2 : 3);
      }
    }
    const out1 = prof1.map(() => []), out2 = prof2.map(() => []);
    let i = n, j = m;
    while (i > 0 || j > 0) {
      if (ptr[i][j] === 1) {
        prof1.forEach((s, idx) => out1[idx].push(s[i - 1]));
        prof2.forEach((s, idx) => out2[idx].push(s[j - 1]));
        i--; j--;
      } else if (ptr[i][j] === 2) {
        prof1.forEach((s, idx) => out1[idx].push(s[i - 1]));
        prof2.forEach((_, idx) => out2[idx].push("-"));
        i--;
      } else {
        prof1.forEach((_, idx) => out1[idx].push("-"));
        prof2.forEach((s, idx) => out2[idx].push(s[j - 1]));
        j--;
      }
    }
    return [out1.map((x) => x.reverse().join("")), out2.map((x) => x.reverse().join(""))];
  }

  function multipleSequenceAlignment(sequences, matrix = "blosum62", gapPenalty = -4) {
    const cleaned = sequences.map((it, i) => ({ name: it.name || `Seq_${i + 1}`, seq: (it.seq || "").trim().toUpperCase() })).filter((x) => x.seq);
    if (cleaned.length < 2) throw new Error("Provide at least 2 sequences for Multiple Sequence Alignment.");
    const k = cleaned.length;
    const dist = Array.from({ length: k }, () => Array(k).fill(0));
    for (let i = 0; i < k; i++) {
      for (let j = i + 1; j < k; j++) {
        const aln = needlemanWunsch(cleaned[i].seq, cleaned[j].seq, { matrix, gap_open: gapPenalty, gap_extend: -1, affine: true, return_matrix: false });
        dist[i][j] = dist[j][i] = roundN(1.0 - aln.identity_pct / 100.0, 4);
      }
    }
    const clusters = {};
    for (let i = 0; i < k; i++) clusters[i] = { indices: [i], profile: [cleaned[i].seq], size: 1 };
    let active = Array.from({ length: k }, (_, i) => i);
    const cDist = {};
    for (let i = 0; i < k; i++) for (let j = i + 1; j < k; j++) cDist[`${i},${j}`] = dist[i][j];
    const getD = (a, b) => cDist[a < b ? `${a},${b}` : `${b},${a}`];
    const setD = (a, b, v) => { cDist[a < b ? `${a},${b}` : `${b},${a}`] = v; };
    let nextId = k;
    const mergeSteps = [];
    while (active.length > 1) {
      let bestPair = [active[0], active[1]], bestD = Infinity;
      for (let ia = 0; ia < active.length; ia++) {
        for (let ib = ia + 1; ib < active.length; ib++) {
          const d = getD(active[ia], active[ib]);
          if (d < bestD) { bestD = d; bestPair = [active[ia], active[ib]]; }
        }
      }
      const [a, b] = bestPair;
      const [p1, p2] = alignProfiles(clusters[a].profile, clusters[b].profile, matrix, 2, -1, gapPenalty);
      clusters[nextId] = { indices: [...clusters[a].indices, ...clusters[b].indices], profile: [...p1, ...p2], size: clusters[a].size + clusters[b].size };
      mergeSteps.push({ left: clusters[a].indices.map((i) => cleaned[i].name), right: clusters[b].indices.map((i) => cleaned[i].name), distance: roundN(bestD, 4) });
      const rem = active.filter((x) => x !== a && x !== b);
      for (const r of rem) setD(nextId, r, (clusters[a].size * getD(a, r) + clusters[b].size * getD(b, r)) / (clusters[a].size + clusters[b].size));
      active = [...rem, nextId++];
    }
    const fin = clusters[active[0]];
    const alignedMap = {};
    fin.indices.forEach((idx, i) => { alignedMap[idx] = fin.profile[i]; });
    const alignedRecords = cleaned.map((c, i) => ({ name: c.name, aligned: alignedMap[i] }));
    const alnLen = alignedRecords[0].aligned.length;
    const consensus = [], conservation = [], colFreqs = [];
    for (let col = 0; col < alnLen; col++) {
      const counts = {};
      let nonGap = 0;
      for (const rec of alignedRecords) {
        const ch = rec.aligned[col];
        if (ch !== "-") { counts[ch] = (counts[ch] || 0) + 1; nonGap++; }
      }
      if (!nonGap) { consensus.push("-"); conservation.push(0); colFreqs.push({}); }
      else {
        const entries = Object.entries(counts).sort((a, b) => b[1] - a[1]);
        const topCh = entries[0][0];
        consensus.push(counts[topCh] / k >= 0.5 ? topCh : topCh.toLowerCase());
        const ent = -Object.values(counts).reduce((acc, c) => acc + (c / nonGap) * Math.log2(c / nonGap), 0);
        const maxEnt = Math.log2(Math.min(20, Math.max(entries.length, 2)));
        const cons = Math.max(0, 1 - (maxEnt > 0 ? ent / maxEnt : 0)) * (nonGap / k);
        conservation.push(roundN(cons, 3));
        colFreqs.push(Object.fromEntries(entries.map(([ch, c]) => [ch, roundN(c / k, 3)])));
      }
    }
    return {
      aligned: alignedRecords, alignment_length: alnLen, consensus: consensus.join(""),
      conservation, column_frequencies: colFreqs, pairwise_distances: dist,
      names: cleaned.map((c) => c.name), guide_tree_steps: mergeSteps,
    };
  }

  /* ---------------- BLAST ---------------- */
  const BUILTIN_PROTEIN_DB = [
    { id: "sp|P0CG48|UBC_HUMAN", title: "Polyubiquitin-C [Homo sapiens]", seq: "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG" },
    { id: "sp|P04637|P53_HUMAN", title: "Cellular tumor antigen p53 [Homo sapiens]", seq: "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPRMPEAAPPVAPAPAAPTPAAPAPAPSWPLSSSVPSQKTYQGSYGFRLGFLHSGTAKSVTCTYSPALNKMFCQLAKTCPVQLWVDSTPPPGTRVRAMAIYKQSQHMTEVVRRCPHHERCSDSDGLAPPQHLIRVEGNLRVEYLDDRNTFRHSVVVPYEPPEVGSDCTTIHYNYMCNSSCMGGMNRRPILTIITLEDSSGNLLGRNSFEVRVCACPGRDRRTEEENLRKKGEPHHELPPGSTKRALPNNTSSSPQPKKKPLDGEYFTLQIRGRERFEMFRELNEALELKDAQAGKEPGGSRAHSSHLKSKKGQSTSRHKKLMFKTEGPDSD" },
    { id: "sp|P01308|INS_HUMAN", title: "Insulin [Homo sapiens]", seq: "MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKTRREAEDLQVGQVELGGGPGAGSLQPLALEGSLQKRGIVEQCCTSICSLYQLENYCN" },
    { id: "sp|P69905|HBA_HUMAN", title: "Hemoglobin subunit alpha [Homo sapiens]", seq: "MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR" },
    { id: "sp|P68871|HBB_HUMAN", title: "Hemoglobin subunit beta [Homo sapiens]", seq: "MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDLSTPDAVMGNPKVKAHGKKVLGAFSDGLAHLDNLKGTFATLSELHCDKLHVDPENFRLLGNVLVCVLAHHFGKEFTPPVQAAYQKVVAGVANALAHKYH" },
    { id: "sp|P42212|GFP_AEQVI", title: "Green fluorescent protein [Aequorea victoria]", seq: "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKQHDFFKSAMPEGYVQERTIFFKDDGNYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNYNSHNVYIMADKQKNGIKVNFKIRHNIEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSALSKDPNEKRDHMVLLEFVTAAGITHGMDELYK" },
    { id: "sp|P00698|LYSC_CHICK", title: "Lysozyme C [Gallus gallus]", seq: "MRSLLILVLCFLPLAALGKVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSRWWCNDGRTPGSRNLCNIPCSALLSSDITASVNCAKKIVSDGNGMNAWVAWRNRCKGTDVQAWIRGCRL" },
    { id: "sp|P99999|CYC_HUMAN", title: "Cytochrome c [Homo sapiens]", seq: "MGDVEKGKKIFIMKCSQCHTVEKGGKHKTGPNLHGLFGRKTGQAPGYSYTAANKNKGIIWGEDTLMEYLENPKKYIPGTKMIFVGIKKKEERADLIAYLKKATNE" },
  ];
  const BUILTIN_DNA_DB = [
    { id: "NM_000546.6", title: "Homo sapiens TP53 mRNA (CDS fragment)", seq: "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCAGACCTATGGAAACTACTTCCTGAAAACAACGTTCTGTCCCCCTTGCCGTCCCAAGCAATGGATGATTTGATGCTGTCCCCGGACGATATTGAACAATGGTTCACTGAAGACCCAGGTCCAGATGAAGCTCCCAGAATGCCAGAGGCTGCTCCCCCCGTGGCCCCTGCACCAGCAGCTCCTACACCGGCGGCCCCTGCACCAGCCCCCTCCTGGCCCCTGTCATCTTCTGTCCCTTCCCAGAAAACCTACCAGGGCAGCTACGGTTTCCGTCTGGGCTTCTTGCATTCTGGGACAGCCAAGTCTGTGACTTGCACGTACTCCCCTGCCCTCAACAAGATGTTTTGCCAACTGGCCAAGACCTGCCCTGTGCAGCTGTGGGTTGATTCCACACCCCCGCCCGGCACCCGCGTCCGCGCCATGGCCATCTACAAGCAGTCACAGCACATGACGGAGGTTGTGAGGCGCTGCCCCCACCATGAGCGCTGCTCAGATAGCGATGGTCTGGCCCCTCCTCAGCATCTTATCCGAGTGGAAGGAAATTTGCGTGTGGAGTATTTGGATGACAGAAACACTTTTCGACATAGTGTGGTGGTGCCCTATGAGCCGCCTGAGGTTGGCTCTGACTGTACCACCATCCACTACAACTACATGTGTAACAGTTCCTGCATGGGCGGCATGAACCGGAGGCCCATCCTCACCATCATCACACTGGAAGACTCCAGTGGTAATCTACTGGGACGGAACAGCTTTGAGGTGCGTGTTTGTGCCTGTCCTGGGAGAGACCGGCGCACAGAGGAAGAGAATCTCCGCAAGAAAGGGGAGCCTCACCACGAGCTGCCCCCAGGGAGCACTAAGCGAGCACTGCCCAACAACACCAGCTCCTCTCCCCAGCCAAAGAAGAAACCACTGGATGGAGAATATTTCACCCTTCAGATCCGTGGGCGTGAGCGCTTCGAGATGTTCCGAGAGCTGAATGAGGCCTTGGAACTCAAGGATGCCCAGGCTGGGAAGGAGCCAGGGGGGAGCAGGGCTCACTCCAGCCACCTGAAGTCCAAAAAGGGTCAGTCTACCTCCCGCCATAAAAAACTCATGTTCAAGACAGAAGGGCCTGACTCAGACTGA" },
    { id: "NM_000207.3", title: "Homo sapiens Insulin (INS) mRNA CDS", seq: "ATGGCCCTGTGGATGCGCCTCCTGCCCCTGCTGGCGCTGCTGGCCCTCTGGGGACCTGACCCAGCCGCAGCCTTTGTGAACCAACACCTGTGCGGCTCACACCTGGTGGAAGCTCTCTACCTAGTGTGCGGGGAACGAGGCTTCTTCTACACACCCAAGACCCGCCGGGAGGCAGAGGACCTGCAGGTGGGGCAGGTGGAGCTGGGCGGGGGCCCTGGTGCAGGCAGCCTGCAGCCCTTGGCCCTGGAGGGGTCCCTGCAGAAGCGTGGCATTGTGGAACAATGCTGTACCAGCATCTGCTCCCTCTACCAGCTGGAGAACTACTGCAACTAG" },
    { id: "NM_000518.5", title: "Homo sapiens Hemoglobin subunit beta (HBB) CDS", seq: "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTGAGCTGCACTGTGACAAGCTGCACGTGGATCCTGAGAACTTCAGGCTCCTGGGCAACGTGCTGGTCTGTGTGCTGGCCCATCACTTTGGCAAAGAATTCACCCCACCAGTGCAGGCTGCCTATCAGAAAGTGGTGGCTGGTGTGGCTAATGCCCTGGCCCACAAGTATCACTAA" },
    { id: "NC_045512_S_RBD", title: "SARS-CoV-2 Spike Receptor Binding Domain (nucleotide fragment)", seq: "AGAGTCCAACCAACAGAATCTATTGTTAGATTTCCTAATATTACAAACTTGTGCCCTTTTGGTGAAGTTTTTAACGCCACCAGATTTGCATCTGTTTATGCTTGGAACAGGAAGAGAATCAGCAACTGTGTTGCTGATTATTCTGTCCTATATAATTCCGCATCATTTTCCACTTTTAAGTGTTATGGAGTGTCTCCTACTAAATTAAATGATCTCTGCTTTACTAATGTCTATGCAGATTCATTTGTAATTAGAGGTGATGAAGTCAGACAAATCGCTCCAGGGCAAACTGGAAAGATTGCTGATTATAATTATAAATTACCAGATGATTTTACAGGCTGCGTTATAGCTTGGAATTCTAACAATCTTGATTCTAAGGTTGGTGGTAATTATAATTACCTGTATAGATTGTTTAGGAAGTCTAATCTCAAACCTTTTGAGAGAGATATTTCAACTGAAATCTATCAGGCCGGTAGCACACCTTGTAATGGTGTTGAAGGTTTTAATTGTTACTTTCCTTTACAATCATATGGTTTCCAACCCACTAATGGTGTTGGTTACCAACCATACAGAGTAGTAGTACTTTCTTTTGAACTTCTACATGCACCAGCAACTGTTTGTGGACCTAAAAAGTCTACTAATTTGGTTAAAAACAAATGTGTCAATTTCAACTTCAATGGTTTAACAGGCACAGGTGTTCTTACTGAGTCTAACAAAAAGTTTCTGCCTTTCCAACAATTTGGCAGAGACATTGCTGACACTACTGATGCTGTCCGTGATCCACAGACACTTGAGATTCTTGACATTACACCATGTTCTTTTGGTGGTGTCAGTGTTATAACACCAGGAACAAATACTTCTAACCAGGTTGCTGTTCTTTATCAGGATGTTAACTGCACAGAAGTCCCTGTTGCTATTCATGCAGATCAACTTACTCCTACTTGGCGTGTTTATTCTACAGGTTCTAATGTTTTTCAAACACGTGCAGGCTGTTTAATAGGGGCTGAACATGTCAACAACTCATATGAGTGTGACATACCCATTGGTGCAGGTATATGCGCTAGTTATCAGACTCAGACTAATTCTCCTCGGCGGGCACGTAGTGTAGCTAGTCAATCCATCATTGCCTACACTATGTCACTTGGTGCAGAAAATTCAGTTGCTTACTCTAATAACTCTATTGCCATACCCACAAATTTTACTATTAGTGTTACCACAGAAATTCTACCAGTGTCTATGACCAAGACATCAGTAGATTGTACAATGTACATTTGTGGTGATTCAACTGAATGCAGCAATCTTTTGTTGCAATATGGCAGTTTTTGTACACAATTAAACCGTGCTTTAACTGGAATAGCTGTTGAACAAGACAAAAACACCCAAGAAGTTTTTGCACAAGTCAAACAAATTTACAAAACACCACCAATTAAAGATTTTGGTGGTTTTAATTTTTCACAAATATTACCAGATCCATCAAAACCAAGCAAGAGGTCATTTATTGAAGATCTACTTTTCAACAAAGTGACACTTGCAGATGCTGGCTTCATCAAACAATATGGTGATTGCCTTGGTGATATTGCTGCTAGAGACCTCATTTGTGCACAAAAGTTTAACGGCCTTACTGTTTTGCCACCTTTGCTCACAGATGAAATGATTGCTCAATACACTTCTGCACTGTTAGCGGGTACAATCACTTCTGGTTGGACCTTTGGTGCAGGTGCTGCATTACAAATACCATTTGCTATGCAAATGGCTTATAGGTTTAATGGTATTGGAGTTACACAGAATGTTCTCTATGAGAACCAAAAATTGATTGCCAACCAATTTAATAGTGCTATTGGCAAAATTCAAGACTCACTTTCTTCCACAGCAAGTGCACTTGGAAAACTTCAAGATGTGGTCAACCAAAATGCACAAGCTTTAAACACGCTTGTTAAACAACTTAGCTCCAATTTTGGTGCAATTTCAAGTGTTTTAAATGATATCCTTTCACGTCTTGACAAAGTTGAGGCTGAAGTGCAAATTGATAGGTTGATCACAGGCAGACTTCAAAGTTTGCAGACATATGTGACTCAACAATTAATTAGAGCTGCAGAAATCAGAGCTTCTGCTAATCTTGCTGCTACTAAAATGTCAGAGTGTGTACTTGGACAATCAAAAAGAGTTGATTTTTGTGGAAAGGGCTATCATCTTATGTCCTTCCCTCAGTCAGCACCTCATGGTGTAGTCTTCTTGCATGTGACTTATGTCCCTGCACAAGAAAAGAACTTCACAACTGCTCCTGCCATTTGTCATGATGGAAAAGCACACTTTCCTCGTGAAGGTGTCTTTGTTTCAAATGGCACACACTGGTTTGTAACACAAAGGAATTTTTATGAACCACAAATCATTACTACAGACAACACATTTGTGTCTGGTAACTGTGATGTTGTAATAGGAATTGTCAACAACACAGTTTATGATCCTTTGCAACCTGAATTAGACTCATTCAAGGAGGAGTTAGATAAATATTTTAAGAATCATACATCACCAGATGTTGATTTAGGTGACATCTCTGGCATTAATGCTTCAGTTGTAAACATTCAAAAAGAAATTGACCGCCTCAATGAGGTTGCCAAGAATTTAAATGAATCTCTCATCGATCTCCAAGAACTTGGAAAGTATGAGCAGTATATAAAATGGCCATGGTACATTTGGCTAGGTTTTATAGCTGGCTTGATTGCCATAGTAATGGTGACAATTATGCTTTGCTGTATGACCAGTTGCTGTAGTTGTCTCAAGGGCTGTTGTTCTTGTGGATCCTGCTGCAAATTTGATGAAGACGACTCTGAGCCAGTGCTCAAAGGAGTCAAATTACATTACACATAA" },
  ];

  function neighborhoodWords(kmer, threshold = 11) {
    const k = kmer.length, results = [];
    const maxRem = Array.from({ length: k }, (_, i) => 4 * (k - 1 - i));
    const cur = [];
    function dfs(pos, score) {
      if (score + (pos > 0 ? maxRem[pos - 1] : 4 * k) < threshold) return;
      if (pos === k) { if (score >= threshold) results.push([cur.join(""), score]); return; }
      const qch = kmer[pos];
      for (const aa of BLOSUM62_ORDER) {
        const s = BLOSUM62[qch + aa] ?? -4;
        cur.push(aa); dfs(pos + 1, score + s); cur.pop();
      }
    }
    dfs(0, 0);
    return results;
  }

  function parseFastaDb(text) {
    const records = [];
    let curId = null, curTitle = "", buf = [];
    for (const raw of text.split(/\r?\n/)) {
      const line = raw.trim();
      if (!line) continue;
      if (line.startsWith(">")) {
        if (curId !== null && buf.length) records.push({ id: curId, title: curTitle, seq: buf.join("").toUpperCase() });
        const hdr = line.slice(1).trim();
        const sp = hdr.indexOf(" ");
        curId = sp === -1 ? (hdr || `seq_${records.length + 1}`) : hdr.slice(0, sp);
        curTitle = sp === -1 ? curId : hdr.slice(sp + 1).trim();
        buf = [];
      } else {
        if (curId === null) { curId = `seq_${records.length + 1}`; curTitle = curId; }
        buf.push(line);
      }
    }
    if (curId !== null && buf.length) records.push({ id: curId, title: curTitle, seq: buf.join("").toUpperCase() });
    return records;
  }

  function runBlast(query, program = "blastp", customDbFasta = "", wordSize = null, evalueCutoff = 10.0, maxHits = 10) {
    const q = query.trim().toUpperCase().replace(/[^A-Z]/g, "");
    if (!q) throw new Error("Query sequence cannot be empty.");
    const isProt = program.toLowerCase() === "blastp";
    const k = Math.max(2, Math.min(wordSize || (isProt ? 3 : 7), q.length));
    const db = customDbFasta.trim() ? parseFastaDb(customDbFasta) : (isProt ? BUILTIN_PROTEIN_DB : BUILTIN_DNA_DB);
    const lam = isProt ? 0.267 : 1.37, kStat = isProt ? 0.041 : 0.711;
    const totalDbLen = Math.max(db.reduce((a, r) => a + r.seq.length, 0), 1);
    const matrixName = isProt ? "blosum62" : "identity";
    const seedIndex = {};
    if (isProt) {
      const thresh = k === 3 ? 11 : Math.max(7, 4 * k - 2);
      for (let i = 0; i <= q.length - k; i++) {
        const w = q.slice(i, i + k);
        if (k <= 3) {
          for (const [nw] of neighborhoodWords(w, thresh)) (seedIndex[nw] = seedIndex[nw] || []).push(i);
        } else (seedIndex[w] = seedIndex[w] || []).push(i);
      }
    } else {
      for (let i = 0; i <= q.length - k; i++) {
        const w = q.slice(i, i + k);
        (seedIndex[w] = seedIndex[w] || []).push(i);
      }
    }
    const hits = [];
    for (const rec of db) {
      const subj = rec.seq;
      if (subj.length < k) continue;
      const seedHits = [];
      for (let j = 0; j <= subj.length - k; j++) {
        const w = subj.slice(j, j + k);
        if (seedIndex[w]) for (const qi of seedIndex[w]) seedHits.push([qi, j]);
      }
      if (!seedHits.length) continue;
      const xDrop = isProt ? 22 : 15;
      let bestHsp = -1, bestReg = [0, q.length, 0, subj.length];
      const seenDiags = new Set();
      for (const [qi, sj] of seedHits.slice(0, 200)) {
        const key = `${qi - sj},${Math.floor(qi / 10)}`;
        if (seenDiags.has(key)) continue;
        seenDiags.add(key);
        let lq = qi, ls = sj, cur = 0, bestL = 0, bestLPos = [qi, sj];
        while (lq > 0 && ls > 0) {
          lq--; ls--;
          cur += scorePair(q[lq], subj[ls], matrixName, 2, -3);
          if (cur > bestL) { bestL = cur; bestLPos = [lq, ls]; }
          else if (bestL - cur > xDrop) break;
        }
        let initS = 0;
        for (let t = 0; t < k; t++) initS += scorePair(q[qi + t], subj[sj + t], matrixName, 2, -3);
        let rq = qi + k, rs = sj + k, bestR = 0, bestRPos = [rq, rs];
        cur = 0;
        while (rq < q.length && rs < subj.length) {
          cur += scorePair(q[rq], subj[rs], matrixName, 2, -3);
          rq++; rs++;
          if (cur > bestR) { bestR = cur; bestRPos = [rq, rs]; }
          else if (bestR - cur > xDrop) break;
        }
        const tot = initS + bestL + bestR;
        if (tot > bestHsp) {
          bestHsp = tot;
          const pad = 25;
          bestReg = [Math.max(0, bestLPos[0] - pad), Math.min(q.length, bestRPos[0] + pad), Math.max(0, bestLPos[1] - pad), Math.min(subj.length, bestRPos[1] + pad)];
        }
      }
      const [qLo, qHi, sLo, sHi] = bestReg;
      const gapped = smithWaterman(q.slice(qLo, qHi), subj.slice(sLo, sHi), { matrix: matrixName, match: 2, mismatch: -3, gap_penalty: isProt ? -5 : -4, return_matrix: false });
      const rawScore = Math.max(gapped.score, bestHsp);
      const bitScore = (lam * rawScore - Math.log(kStat)) / Math.LN2;
      const eVal = q.length * totalDbLen * Math.exp(-lam * rawScore);
      if (eVal <= evalueCutoff && rawScore > 0) {
        hits.push({
          id: rec.id, title: rec.title, subject_length: subj.length, raw_score: rawScore,
          bit_score: roundN(bitScore, 1), e_value: Number(eVal.toExponential(3)),
          identity_pct: gapped.identity_pct, similarity_pct: gapped.similarity_pct, alignment_length: gapped.length,
          query_start: qLo + gapped.start1, query_end: qLo + gapped.end1,
          subject_start: sLo + gapped.start2, subject_end: sLo + gapped.end2,
          aligned_query: gapped.aligned_seq1, midline: gapped.midline, aligned_subject: gapped.aligned_seq2,
          seed_hits: seedHits.length,
        });
      }
    }
    hits.sort((a, b) => (b.bit_score - a.bit_score) || (a.e_value - b.e_value));
    return { program, query_length: q.length, word_size: k, database_sequences: db.length, database_residues: totalDbLen, hits: hits.slice(0, maxHits) };
  }

  /* ---------------- HMM ---------------- */
  const HMM_PRESETS = {
    cpg_island: {
      name: "Bio: CpG Island Detector (DNA)", domain: "bio", states: ["Background", "CpG_Island"], alphabet: ["A", "C", "G", "T"],
      start_prob: { Background: 0.7, CpG_Island: 0.3 },
      trans_prob: { Background: { Background: 0.94, CpG_Island: 0.06 }, CpG_Island: { Background: 0.10, CpG_Island: 0.90 } },
      emit_prob: { Background: { A: 0.29, C: 0.21, G: 0.21, T: 0.29 }, CpG_Island: { A: 0.15, C: 0.35, G: 0.35, T: 0.15 } },
      sample_seq: "AATTATTATATATAAATCGCGCGCGCGCGCCGCGGCCGCGCGCGTATATAAATTATTGCGCGCGGCGCGCGC",
    },
    gene_exon_intron: {
      name: "Bio: Eukaryotic Exon / 5'-Splice / Intron HMM", domain: "bio", states: ["Exon", "Splice5", "Intron"], alphabet: ["A", "C", "G", "T"],
      start_prob: { Exon: 0.9, Splice5: 0.05, Intron: 0.05 },
      trans_prob: { Exon: { Exon: 0.90, Splice5: 0.10, Intron: 0.00 }, Splice5: { Exon: 0.00, Splice5: 0.05, Intron: 0.95 }, Intron: { Exon: 0.08, Splice5: 0.02, Intron: 0.90 } },
      emit_prob: { Exon: { A: 0.25, C: 0.27, G: 0.27, T: 0.21 }, Splice5: { A: 0.05, C: 0.05, G: 0.65, T: 0.25 }, Intron: { A: 0.32, C: 0.18, G: 0.18, T: 0.32 } },
      sample_seq: "ATGCGCTGCCAGGTCGTACCTGAGGTAAGTTTATTATATTTTAAATTATTTATATACAGGCTGCCATGGCG",
    },
    transmembrane: {
      name: "Bio: Transmembrane Helix Topology HMM (Protein)", domain: "bio", states: ["Soluble", "TM_Helix"], alphabet: "ACDEFGHIKLMNPQRSTVWY".split(""),
      start_prob: { Soluble: 0.8, TM_Helix: 0.2 },
      trans_prob: { Soluble: { Soluble: 0.92, TM_Helix: 0.08 }, TM_Helix: { Soluble: 0.08, TM_Helix: 0.92 } },
      emit_prob: {
        Soluble: { A: 0.07, C: 0.02, D: 0.07, E: 0.08, F: 0.03, G: 0.07, H: 0.03, I: 0.03, K: 0.08, L: 0.05, M: 0.02, N: 0.06, P: 0.06, Q: 0.06, R: 0.07, S: 0.08, T: 0.06, V: 0.04, W: 0.01, Y: 0.03 },
        TM_Helix: { A: 0.10, C: 0.02, D: 0.01, E: 0.01, F: 0.09, G: 0.07, H: 0.01, I: 0.13, K: 0.01, L: 0.18, M: 0.04, N: 0.01, P: 0.02, Q: 0.01, R: 0.01, S: 0.04, T: 0.05, V: 0.13, W: 0.03, Y: 0.03 },
      },
      sample_seq: "MKKDDEEKKNQRSVLILVLILVLLFAIVVLLIGILKKEEEDDRRKKNNQSTVLLAVILVGLIFVLLAIKKDRR",
    },
    dishonest_casino: {
      name: "Non-Bio: Dishonest Casino (Fair vs Loaded Die)", domain: "sandbox", states: ["Fair", "Loaded"], alphabet: ["1", "2", "3", "4", "5", "6"],
      start_prob: { Fair: 0.85, Loaded: 0.15 },
      trans_prob: { Fair: { Fair: 0.95, Loaded: 0.05 }, Loaded: { Fair: 0.10, Loaded: 0.90 } },
      emit_prob: { Fair: { 1: 1/6, 2: 1/6, 3: 1/6, 4: 1/6, 5: 1/6, 6: 1/6 }, Loaded: { 1: 0.10, 2: 0.10, 3: 0.10, 4: 0.10, 5: 0.10, 6: 0.50 } },
      sample_seq: "1 3 5 2 4 1 6 6 6 3 6 6 6 6 2 6 6 5 1 2 4 3 1 5 2 6 6 6 6 6 1 3",
    },
    weather_mood: {
      name: "Non-Bio: Weather Inference (Sunny/Rainy from Walk/Shop/Clean)", domain: "sandbox", states: ["Sunny", "Rainy"], alphabet: ["WALK", "SHOP", "CLEAN"],
      start_prob: { Sunny: 0.6, Rainy: 0.4 },
      trans_prob: { Sunny: { Sunny: 0.75, Rainy: 0.25 }, Rainy: { Sunny: 0.30, Rainy: 0.70 } },
      emit_prob: { Sunny: { WALK: 0.60, SHOP: 0.30, CLEAN: 0.10 }, Rainy: { WALK: 0.10, SHOP: 0.35, CLEAN: 0.55 } },
      sample_seq: "WALK WALK SHOP CLEAN CLEAN CLEAN SHOP WALK WALK WALK CLEAN CLEAN",
    },
    market_regime: {
      name: "Non-Bio: Quantitative Finance (Bull / Bear Market Regime)", domain: "sandbox", states: ["Bull", "Bear"], alphabet: ["UP", "FLAT", "DOWN"],
      start_prob: { Bull: 0.7, Bear: 0.3 },
      trans_prob: { Bull: { Bull: 0.88, Bear: 0.12 }, Bear: { Bull: 0.15, Bear: 0.85 } },
      emit_prob: { Bull: { UP: 0.60, FLAT: 0.25, DOWN: 0.15 }, Bear: { UP: 0.15, FLAT: 0.25, DOWN: 0.60 } },
      sample_seq: "UP UP FLAT UP UP DOWN DOWN DOWN FLAT DOWN DOWN UP UP FLAT UP UP",
    },
  };

  const EPS = 1e-12;
  const hmmLog = (x) => Math.log(Math.max(x, EPS));
  function tokenizeObs(seq) {
    const s = seq.trim().toUpperCase();
    if (!s) return [];
    if (s.includes(" ") || s.includes(",")) return s.replace(/,/g, " ").split(/\s+/).filter(Boolean);
    return s.split("").filter((c) => /[A-Z0-9]/.test(c));
  }
  function normalizeRow(row) {
    const tot = Object.values(row).reduce((a, v) => a + Math.max(0, v), 0);
    if (tot <= 0) { const u = 1 / Math.max(Object.keys(row).length, 1); return Object.fromEntries(Object.keys(row).map((k) => [k, u])); }
    return Object.fromEntries(Object.entries(row).map(([k, v]) => [k, Math.max(0, v) / tot]));
  }

  function viterbiDecode(sequence, states, startProb, transProb, emitProb) {
    const seq = tokenizeObs(sequence);
    if (!seq.length) throw new Error("Input observation sequence is empty.");
    const T = seq.length;
    const dp = Array.from({ length: T }, () => ({}));
    const bp = Array.from({ length: T }, () => ({}));
    for (const s of states) {
      dp[0][s] = hmmLog(startProb[s] ?? EPS) + hmmLog((emitProb[s] && emitProb[s][seq[0]]) ?? EPS);
      bp[0][s] = "";
    }
    for (let t = 1; t < T; t++) {
      const obs = seq[t];
      for (const s of states) {
        const em = hmmLog((emitProb[s] && emitProb[s][obs]) ?? EPS);
        let bestVal = -1e18, bestPrev = states[0];
        for (const ps of states) {
          const val = dp[t - 1][ps] + hmmLog((transProb[ps] && transProb[ps][s]) ?? EPS) + em;
          if (val > bestVal) { bestVal = val; bestPrev = ps; }
        }
        dp[t][s] = bestVal; bp[t][s] = bestPrev;
      }
    }
    let bestLast = states[0];
    for (const s of states) if (dp[T - 1][s] > dp[T - 1][bestLast]) bestLast = s;
    const path = Array(T).fill("");
    path[T - 1] = bestLast;
    for (let t = T - 1; t > 0; t--) path[t - 1] = bp[t][path[t]];
    const sep = seq.some((x) => x.length > 1) ? " " : "";
    const segments = [];
    let segStart = 0;
    for (let i = 1; i <= T; i++) {
      if (i === T || path[i] !== path[segStart]) {
        segments.push({ state: path[segStart], start: segStart + 1, end: i, length: i - segStart, subsequence: seq.slice(segStart, i).join(sep) });
        segStart = i;
      }
    }
    const trellis = [];
    for (let t = 0; t < Math.min(T, 80); t++) {
      trellis.push({ t: t + 1, obs: seq[t], chosen_state: path[t], scores: Object.fromEntries(states.map((s) => [s, roundN(dp[t][s], 3)])), backptr: { ...bp[t] } });
    }
    return { sequence: seq.join(sep), tokens: seq, viterbi_path: path, log_probability: roundN(dp[T - 1][bestLast], 4), segments, trellis };
  }

  function forwardBackward(sequence, states, startProb, transProb, emitProb) {
    const seq = tokenizeObs(sequence);
    if (!seq.length) throw new Error("Input observation sequence is empty.");
    const T = seq.length;
    const alpha = Array.from({ length: T }, () => ({}));
    const scales = Array(T).fill(0);
    let c0 = 0;
    for (const s of states) { alpha[0][s] = (startProb[s] ?? EPS) * ((emitProb[s] && emitProb[s][seq[0]]) ?? EPS); c0 += alpha[0][s]; }
    c0 = Math.max(c0, EPS); scales[0] = 1 / c0;
    for (const s of states) alpha[0][s] *= scales[0];
    for (let t = 1; t < T; t++) {
      const obs = seq[t];
      let ct = 0;
      for (const s of states) {
        let acc = 0;
        for (const ps of states) acc += alpha[t - 1][ps] * ((transProb[ps] && transProb[ps][s]) ?? EPS);
        alpha[t][s] = acc * ((emitProb[s] && emitProb[s][obs]) ?? EPS);
        ct += alpha[t][s];
      }
      ct = Math.max(ct, EPS); scales[t] = 1 / ct;
      for (const s of states) alpha[t][s] *= scales[t];
    }
    const logLik = -scales.reduce((a, sc) => a + Math.log(Math.max(sc, EPS)), 0);
    const beta = Array.from({ length: T }, () => ({}));
    for (const s of states) beta[T - 1][s] = scales[T - 1];
    for (let t = T - 2; t >= 0; t--) {
      const obsNext = seq[t + 1];
      for (const s of states) {
        let acc = 0;
        for (const ns of states) acc += ((transProb[s] && transProb[s][ns]) ?? EPS) * ((emitProb[ns] && emitProb[ns][obsNext]) ?? EPS) * beta[t + 1][ns];
        beta[t][s] = acc * scales[t];
      }
    }
    const posterior = [];
    for (let t = 0; t < T; t++) {
      const raw = {};
      let tot = 0;
      for (const s of states) { raw[s] = alpha[t][s] * beta[t][s]; tot += raw[s]; }
      tot = tot || EPS;
      posterior.push(Object.fromEntries(states.map((s) => [s, roundN(raw[s] / tot, 4)])));
    }
    return { tokens: seq, states, log_likelihood: roundN(logLik, 4), posterior, alpha, beta, scales };
  }

  function baumWelchTrain(sequences, states, alphabet, maxIter = 30, seed = 42) {
    const seqsTok = sequences.filter((s) => s.trim()).map(tokenizeObs).filter((s) => s.length);
    if (!seqsTok.length) throw new Error("Provide at least one training sequence.");
    if (!alphabet || !alphabet.length) alphabet = Array.from(new Set(seqsTok.flat())).sort();
    const rng = createRng(seed);
    let startP = normalizeRow(Object.fromEntries(states.map((s) => [s, 0.5 + rng.random()])));
    let transP = Object.fromEntries(states.map((s) => [s, normalizeRow(Object.fromEntries(states.map((ns) => [ns, (s === ns ? 2.0 : 0.5) + rng.random()])))]));
    let emitP = Object.fromEntries(states.map((s) => [s, normalizeRow(Object.fromEntries(alphabet.map((sym) => [sym, 0.5 + rng.random()])))]));
    const llHist = [];
    for (let it = 0; it < maxIter; it++) {
      const startAcc = Object.fromEntries(states.map((s) => [s, 1e-4]));
      const transNum = Object.fromEntries(states.map((s) => [s, Object.fromEntries(states.map((ns) => [ns, 1e-4]))]));
      const transDen = Object.fromEntries(states.map((s) => [s, 1e-4 * states.length]));
      const emitNum = Object.fromEntries(states.map((s) => [s, Object.fromEntries(alphabet.map((sym) => [sym, 1e-4]))]));
      const emitDen = Object.fromEntries(states.map((s) => [s, 1e-4 * alphabet.length]));
      let totalLl = 0;
      for (const tokSeq of seqsTok) {
        const seqStr = tokSeq.some((x) => x.length > 1) ? tokSeq.join(" ") : tokSeq.join("");
        const fb = forwardBackward(seqStr, states, startP, transP, emitP);
        totalLl += fb.log_likelihood;
        const { alpha, beta, posterior: gamma } = fb;
        const T = tokSeq.length;
        for (const s of states) {
          startAcc[s] += gamma[0][s];
          for (let t = 0; t < T; t++) {
            const sym = tokSeq[t];
            if (sym in emitNum[s]) emitNum[s][sym] += gamma[t][s];
            emitDen[s] += gamma[t][s];
          }
        }
        for (let t = 0; t < T - 1; t++) {
          const obsNext = tokSeq[t + 1];
          let xiSum = 0;
          const xiTmp = {};
          for (const s of states) for (const ns of states) {
            const val = alpha[t][s] * transP[s][ns] * (emitP[ns][obsNext] ?? EPS) * beta[t + 1][ns];
            xiTmp[`${s}|${ns}`] = val; xiSum += val;
          }
          xiSum = Math.max(xiSum, EPS);
          for (const s of states) {
            transDen[s] += gamma[t][s];
            for (const ns of states) transNum[s][ns] += xiTmp[`${s}|${ns}`] / xiSum;
          }
        }
      }
      startP = normalizeRow(startAcc);
      transP = Object.fromEntries(states.map((s) => [s, normalizeRow(Object.fromEntries(states.map((ns) => [ns, transNum[s][ns] / transDen[s]])))]));
      emitP = Object.fromEntries(states.map((s) => [s, normalizeRow(Object.fromEntries(alphabet.map((sym) => [sym, emitNum[s][sym] / emitDen[s]])))]));
      llHist.push(roundN(totalLl, 4));
      if (llHist.length >= 2 && Math.abs(llHist[llHist.length - 1] - llHist[llHist.length - 2]) < 1e-4) break;
    }
    return {
      states, alphabet, iterations: llHist.length, log_likelihood_history: llHist,
      learned_start: Object.fromEntries(Object.entries(startP).map(([k, v]) => [k, roundN(v, 4)])),
      learned_trans: Object.fromEntries(states.map((s) => [s, Object.fromEntries(states.map((ns) => [ns, roundN(transP[s][ns], 4)]))])),
      learned_emit: Object.fromEntries(states.map((s) => [s, Object.fromEntries(alphabet.map((a) => [a, roundN(emitP[s][a], 4)]))])),
    };
  }

  function buildProfileHmm(alignedSeqs, query = "") {
    const seqs = alignedSeqs.map((s) => s.trim().toUpperCase()).filter(Boolean);
    if (seqs.length < 2) throw new Error("Need at least 2 aligned sequences of equal length.");
    const L = seqs[0].length;
    if (seqs.some((s) => s.length !== L)) throw new Error("All aligned sequences must have identical length.");
    let matchCols = [];
    for (let c = 0; c < L; c++) if (seqs.filter((s) => s[c] !== "-").length / seqs.length >= 0.5) matchCols.push(c);
    if (!matchCols.length) matchCols = Array.from({ length: L }, (_, i) => i);
    const alpha = Array.from(new Set(seqs.join("").split("").filter((c) => c !== "-"))).sort();
    const alphabet = alpha.length ? alpha : ["A", "C", "G", "T"];
    const matchEmissions = matchCols.map((col) => {
      const counts = Object.fromEntries(alphabet.map((sym) => [sym, 0.5]));
      for (const s of seqs) if (s[col] in counts) counts[s[col]] += 1;
      return Object.fromEntries(Object.entries(normalizeRow(counts)).map(([k, v]) => [k, roundN(v, 4)]));
    });
    const res = { num_match_states: matchCols.length, match_columns: matchCols.map((c) => c + 1), alphabet, match_emissions: matchEmissions };
    if (query.trim()) {
      const q = query.trim().toUpperCase().replace(/[^A-Z]/g, "");
      const M = matchCols.length, dp = Array.from({ length: M + 1 }, () => Array(q.length + 1).fill(-1e9)), gapPen = -2.0;
      dp[0][0] = 0;
      for (let i = 1; i <= M; i++) dp[i][0] = dp[i - 1][0] + gapPen;
      for (let j = 1; j <= q.length; j++) dp[0][j] = dp[0][j - 1] + gapPen;
      const bg = 1 / Math.max(alphabet.length, 1);
      for (let i = 1; i <= M; i++) {
        const em = matchEmissions[i - 1];
        for (let j = 1; j <= q.length; j++) {
          const p = em[q[j - 1]] ?? EPS, lod = Math.log2(Math.max(p, EPS) / bg);
          dp[i][j] = Math.max(dp[i - 1][j - 1] + lod, dp[i - 1][j] + gapPen, dp[i][j - 1] + gapPen);
        }
      }
      res.query_log_odds_score = roundN(dp[M][q.length], 3);
    }
    return res;
  }

  /* ---------------- Motif Discovery (Gibbs & EM) ---------------- */
  function detectMotifAlpha(seqs) {
    const chars = new Set(seqs.join("").split(""));
    const dna = new Set(["A", "C", "G", "T", "U", "N"]);
    if ([...chars].every((c) => dna.has(c))) return ["A", "C", "G", "T"];
    return chars.size > 4 ? [...chars].sort() : ["A", "C", "G", "T"];
  }
  function buildPwmAndIc(instances, alphabet, bg, pseudocount = 0.5) {
    const W = instances[0].length, N = instances.length, A = alphabet.length;
    const pwm = [], logo = [], colIc = [];
    let totalIc = 0;
    for (let j = 0; j < W; j++) {
      const counts = Object.fromEntries(alphabet.map((s) => [s, pseudocount]));
      for (const inst of instances) if (inst[j] in counts) counts[inst[j]] += 1;
      const denom = N + A * pseudocount;
      const probs = Object.fromEntries(alphabet.map((s) => [s, counts[s] / denom]));
      pwm.push(Object.fromEntries(alphabet.map((s) => [s, roundN(probs[s], 4)])));
      const ent = -Object.values(probs).reduce((acc, p) => acc + (p > 0 ? p * Math.log2(p) : 0), 0);
      const ic = Math.max(0, Math.log2(Math.max(A, 2)) - ent);
      colIc.push(roundN(ic, 3)); totalIc += ic;
      logo.push(Object.fromEntries(alphabet.map((s) => [s, roundN(probs[s] * ic, 4)])));
    }
    return { pwm, logo, totalIc: roundN(totalIc, 3), colIc };
  }

  function generatePlantedMotifBenchmark(nSeqs = 20, seqLen = 80, plantedMotif = "TATAWAWR", mutationRate = 0.10, seed = 42) {
    const iupac = { A: "A", C: "C", G: "G", T: "T", W: "AT", R: "AG", Y: "CT", S: "GC", M: "AC", K: "GT" };
    const bases = ["A", "C", "G", "T"], probs = [0.28, 0.22, 0.22, 0.28];
    const rng = createRng(seed);
    const motif = plantedMotif.trim().toUpperCase().replace(/[^ACGTWRYSMK]/g, "") || "TATAWAWR";
    const w = motif.length, L = Math.max(w + 10, seqLen), sequences = [], truePositions = [];
    const pickWeighted = () => {
      const r = rng.random();
      let c = 0;
      for (let i = 0; i < 4; i++) { c += probs[i]; if (r <= c) return bases[i]; }
      return "T";
    };
    for (let s = 0; s < Math.max(2, nSeqs); s++) {
      const arr = Array.from({ length: L }, pickWeighted);
      const pos = rng.randint(0, L - w);
      truePositions.push(pos + 1);
      for (let j = 0; j < w; j++) {
        if (rng.random() < mutationRate) arr[pos + j] = rng.choice(bases);
        else arr[pos + j] = rng.choice((iupac[motif[j]] || motif[j]).split(""));
      }
      sequences.push(arr.join(""));
    }
    return { planted_motif: motif, sequences, true_positions_1based: truePositions };
  }

  function computeLogOddsAndL(instances, pwm, bg, alphabet) {
    const W = pwm.length, A = alphabet.length;
    const logOdds = pwm.map((col) => {
      const row = {};
      for (const sym of alphabet) {
        const qv = Math.max(col[sym] ?? 1e-6, 1e-6);
        const bv = Math.max(bg[sym] ?? 1 / A, 1e-6);
        row[sym] = roundN(Math.log2(qv / bv), 3);
      }
      return row;
    });
    let totalL = 0;
    for (const inst of instances) {
      for (let j = 0; j < W; j++) {
        const qv = Math.max(pwm[j][inst[j]] ?? 1e-6, 1e-6);
        const bv = Math.max(bg[inst[j]] ?? 1 / A, 1e-6);
        totalL += Math.log2(qv / bv);
      }
    }
    return { logOdds, totalL: roundN(totalL, 4) };
  }

  function buildFirstIterBreakdown(seqs, starts, heldIdx, W, alphabet, bg, alpha, profile, weights, probs) {
    const A = alphabet.length;
    const bg0 = Object.fromEntries(alphabet.map((s) => [s, 0]));
    const rawPos = Array.from({ length: W }, () => Object.fromEntries(alphabet.map((s) => [s, 0])));
    const alignments = [];
    for (let i = 0; i < seqs.length; i++) {
      const seq = seqs[i], pos = starts[i];
      if (i === heldIdx) { alignments.push({ seq_index: i + 1, excluded: true, sequence: seq }); continue; }
      const motif = seq.slice(pos, pos + W);
      alignments.push({ seq_index: i + 1, excluded: false, prefix: seq.slice(0, pos), motif, suffix: seq.slice(pos + W) });
      for (let j = 0; j < W; j++) if (motif[j] in rawPos[j]) rawPos[j][motif[j]]++;
      for (const ch of seq.slice(0, pos) + seq.slice(pos + W)) if (ch in bg0) bg0[ch]++;
    }
    const probDerivations = [];
    const aTot = A * alpha;
    for (let j = 0; j < W; j++) {
      const colTot = Object.values(rawPos[j]).reduce((x, y) => x + y, 0);
      const terms = alphabet.slice(0, 8).map((sym) => `P(${sym})=(${rawPos[j][sym]}+${alpha})/(${colTot}+${aTot})=${(profile[j][sym] ?? 0).toFixed(4)}`);
      probDerivations.push({ pos: j + 1, formula: terms.join(", ") });
    }
    const seqZ = seqs[heldIdx], windowMath = [];
    let cum = 0;
    const maxW = Math.min(weights.length, 36);
    for (let pos = 0; pos < maxW; pos++) {
      const seg = seqZ.slice(pos, pos + W), qT = [], pT = [];
      let qV = 1, pV = 1;
      for (let j = 0; j < W; j++) {
        const ch = seg[j], qp = profile[j][ch] ?? 1e-4, pp = Math.max(bg[ch] ?? 1 / A, 1e-4);
        qT.push(qp.toFixed(3)); pT.push(pp.toFixed(3)); qV *= qp; pV *= pp;
      }
      cum += probs[pos];
      windowMath.push({
        pos_0based: pos, pos_1based: pos + 1, segment: seg,
        q_formula: qT.join(" * "), q_val: roundN(qV, 8),
        p_formula: pT.join(" * "), p_val: roundN(pV, 8),
        weight_qp: roundN(weights[pos], 4), norm_prob: roundN(probs[pos], 4), cum_prob: roundN(cum, 4),
      });
    }
    return { held_out_seq_index: heldIdx + 1, alignments, raw_count_matrix: { bg0, positions: rawPos }, prob_derivations: probDerivations, window_math: windowMath };
  }

  function gibbsMotifSampler(sequences, motifWidth = 8, iterations = 200, restarts = 5, pseudocount = 0.5, seed = 42, rawText = false, patience = 50, annealing = false, targetMotif = "") {
    const seqs = rawText
      ? sequences.map((s) => s.trim().toUpperCase().replace(/ /g, "_")).filter(Boolean)
      : sequences.map((s) => s.trim().toUpperCase().replace(/U/g, "T").replace(/[^A-Z]/g, "")).filter(Boolean);
    if (seqs.length < 2) throw new Error("Provide at least 2 sequences/strings for Gibbs motif sampling.");
    const cleanTarget = String(targetMotif || "").trim().toUpperCase().replace(/[^A-Z]/g, "");
    const effW = cleanTarget ? cleanTarget.length : motifWidth;
    const W = Math.max(3, Math.min(effW, Math.min(...seqs.map((s) => s.length))));
    const alphabet = detectMotifAlpha(seqs), A = alphabet.length;
    const alpha = Math.max(0.05, +pseudocount || 0.5);
    const bgCounts = Object.fromEntries(alphabet.map((s) => [s, alpha]));
    let totChars = A * alpha;
    for (const s of seqs) for (const ch of s) if (ch in bgCounts) { bgCounts[ch] += 1; totChars += 1; }
    const bg = Object.fromEntries(alphabet.map((s) => [s, bgCounts[s] / totChars]));
    const rng = createRng(seed), N = seqs.length;
    let bestOverallIc = -1, bestStarts = [], bestIcTrace = [], bestStepTrace = [], firstBreakdown = null;
    let earlyStoppedRestarts = 0, phaseShiftsAccepted = 0;

    for (let rIdx = 0; rIdx < Math.max(1, restarts); rIdx++) {
      let starts = seqs.map((s) => rng.randint(0, s.length - W));
      const icTrace = [], stepTrace = [];
      let bestRunIc = -1, bestRunStarts = starts.slice(), patienceCounter = 0;

      for (let it = 0; it < iterations; it++) {
        const beta = annealing ? (0.5 + 1.0 * (it / Math.max(iterations - 1, 1))) : 1.0;
        const z = it % N;
        const other = seqs.filter((_, i) => i !== z).map((s, idx) => s.slice(starts[idx >= z ? idx + 1 : idx], starts[idx >= z ? idx + 1 : idx] + W));
        const profile = [], denom = (N - 1) + A * alpha;
        for (let j = 0; j < W; j++) {
          const c = Object.fromEntries(alphabet.map((sym) => [sym, alpha]));
          for (const inst of other) if (inst[j] in c) c[inst[j]] += 1;
          profile.push(Object.fromEntries(alphabet.map((sym) => [sym, c[sym] / denom])));
        }
        const seqZ = seqs[z], weights = [];
        for (let pos = 0; pos <= seqZ.length - W; pos++) {
          const sub = seqZ.slice(pos, pos + W);
          let ratio = 1.0;
          for (let j = 0; j < W; j++) ratio *= (profile[j][sub[j]] ?? 1e-4) / Math.max(bg[sub[j]] ?? 1 / A, 1e-4);
          if (annealing) ratio = Math.pow(Math.max(ratio, 1e-12), beta);
          weights.push(Math.max(ratio, 1e-12));
        }
        const totW = weights.reduce((a, b) => a + b, 0);
        const probs = weights.map((w) => w / totW);
        if (!firstBreakdown) firstBreakdown = buildFirstIterBreakdown(seqs, starts, z, W, alphabet, bg, alpha, profile, weights, probs);

        let r = rng.random() * totW, cum = 0, chosen = 0;
        for (let pos = 0; pos < weights.length; pos++) { cum += weights[pos]; if (cum >= r) { chosen = pos; break; } }
        starts[z] = chosen;

        if (annealing && (it + 1) % 20 === 0) {
          let curIcPre = buildPwmAndIc(seqs.map((s, i) => s.slice(starts[i], starts[i] + W)), alphabet, bg, alpha).totalIc;
          for (const sh of [-1, 1]) {
            const cand = starts.map((st, i) => Math.max(0, Math.min(seqs[i].length - W, st + sh)));
            const candIc = buildPwmAndIc(seqs.map((s, i) => s.slice(cand[i], cand[i] + W)), alphabet, bg, alpha).totalIc;
            if (candIc > curIcPre + 1e-6) { starts = cand; curIcPre = candIc; phaseShiftsAccepted++; }
          }
        }

        const curInst = seqs.map((s, i) => s.slice(starts[i], starts[i] + W));
        const { totalIc } = buildPwmAndIc(curInst, alphabet, bg, alpha);
        if (it < 24) stepTrace.push({ iteration: it + 1, held_out_seq: z + 1, chosen_start_1based: chosen + 1, chosen_window: seqZ.slice(chosen, chosen + W), position_probs: probs.slice(0, 60).map((p) => roundN(p, 4)), ic_bits: totalIc, beta: roundN(beta, 2) });
        if (totalIc > bestRunIc + 1e-6) { bestRunIc = totalIc; bestRunStarts = starts.slice(); patienceCounter = 0; }
        else patienceCounter++;
        if (it % Math.max(1, Math.floor(iterations / 40)) === 0 || it === iterations - 1) icTrace.push(totalIc);
        if (it >= 24 && patience > 0 && patienceCounter >= patience) {
          earlyStoppedRestarts++;
          if (!icTrace.length || icTrace[icTrace.length - 1] !== totalIc) icTrace.push(totalIc);
          break;
        }
      }
      if (bestRunIc > bestOverallIc) { bestOverallIc = bestRunIc; bestStarts = bestRunStarts; bestIcTrace = icTrace; bestStepTrace = stepTrace; }
    }
    const instances = seqs.map((s, i) => s.slice(bestStarts[i], bestStarts[i] + W));
    const { pwm, logo, totalIc, colIc } = buildPwmAndIc(instances, alphabet, bg, alpha);
    const { logOdds, totalL } = computeLogOddsAndL(instances, pwm, bg, alphabet);
    const consensus = pwm.map((col) => Object.entries(col).sort((a, b) => b[1] - a[1])[0][0]).join("");
    const matchPcts = [];
    const sites = instances.map((inst, i) => {
      let llr = 0;
      for (let j = 0; j < W; j++) llr += Math.log2(Math.max(pwm[j][inst[j]] ?? 1e-4, 1e-4) / Math.max(bg[inst[j]] ?? 1 / A, 1e-4));
      const row = { sequence_index: i + 1, start: bestStarts[i] + 1, end: bestStarts[i] + W, site: inst, llr_bits: roundN(llr, 2) };
      if (cleanTarget && cleanTarget.length === W) {
        let m = 0;
        for (let j = 0; j < W; j++) if (inst[j] === cleanTarget[j]) m++;
        const pct = roundN(100 * m / W, 1);
        row.target_match_pct = pct; matchPcts.push(pct);
      }
      return row;
    });
    let targetComparison = null;
    if (cleanTarget && cleanTarget.length === W) {
      let cm = 0;
      for (let j = 0; j < W; j++) if (consensus[j] === cleanTarget[j]) cm++;
      targetComparison = {
        target_motif: cleanTarget,
        consensus_match_pct: roundN(100 * cm / W, 1),
        mean_site_match_pct: roundN(matchPcts.reduce((a, b) => a + b, 0) / Math.max(matchPcts.length, 1), 1),
      };
    }
    return {
      algorithm: "Gibbs Sampler" + (annealing ? " (Annealed + Phase-Shift)" : ""),
      motif_width: W, pseudocount: alpha, consensus, total_information_bits: totalIc,
      convergence_score_l: totalL, column_ic: colIc, alphabet,
      background_probs: Object.fromEntries(alphabet.map((s) => [s, roundN(bg[s], 4)])),
      pwm, log_odds_matrix: logOdds, logo, sites, ic_history: bestIcTrace, step_trace: bestStepTrace,
      first_iter_breakdown: firstBreakdown, early_stopped_restarts: earlyStoppedRestarts,
      phase_shifts_accepted: phaseShiftsAccepted, target_comparison: targetComparison,
    };
  }

  function emMotifFinder(sequences, motifWidth = 8, iterations = 40, seed = 42, rawText = false) {
    const seqs = rawText
      ? sequences.map((s) => s.trim().toUpperCase().replace(/ /g, "_")).filter(Boolean)
      : sequences.map((s) => s.trim().toUpperCase().replace(/U/g, "T").replace(/[^A-Z]/g, "")).filter(Boolean);
    if (seqs.length < 2) throw new Error("Provide at least 2 sequences for EM motif discovery.");
    const W = Math.max(3, Math.min(motifWidth, Math.min(...seqs.map((s) => s.length))));
    const alphabet = detectMotifAlpha(seqs), A = alphabet.length, rng = createRng(seed);
    const seedPos = rng.randint(0, seqs[0].length - W), seedSub = seqs[0].slice(seedPos, seedPos + W);
    let pwm = seedSub.split("").map((ch) => Object.fromEntries(alphabet.map((sym) => [sym, sym === ch ? 0.7 : 0.3 / Math.max(A - 1, 1)])));
    const bg = Object.fromEntries(alphabet.map((s) => [s, 1 / A])), icHist = [];
    let bestStarts = seqs.map(() => 0);
    for (let it = 0; it < iterations; it++) {
      const Z = seqs.map((s) => {
        const scores = [];
        for (let j = 0; j <= s.length - W; j++) {
          let p = 1.0;
          for (let k = 0; k < W; k++) p *= Math.max(pwm[k][s[j + k]] ?? 1e-4, 1e-4);
          scores.push(p);
        }
        const tot = scores.reduce((a, b) => a + b, 0) || 1e-12;
        return scores.map((x) => x / tot);
      });
      const newPwm = [];
      for (let k = 0; k < W; k++) {
        const counts = Object.fromEntries(alphabet.map((sym) => [sym, 0.25]));
        seqs.forEach((s, idx) => Z[idx].forEach((zij, j) => { const ch = s[j + k]; if (ch in counts) counts[ch] += zij; }));
        const tot = Object.values(counts).reduce((a, b) => a + b, 0);
        newPwm.push(Object.fromEntries(alphabet.map((sym) => [sym, counts[sym] / tot])));
      }
      pwm = newPwm;
      bestStarts = Z.map((z) => z.reduce((best, v, j, arr) => (v > arr[best] ? j : best), 0));
      const inst = seqs.map((s, i) => s.slice(bestStarts[i], bestStarts[i] + W));
      icHist.push(buildPwmAndIc(inst, alphabet, bg).totalIc);
    }
    bestStarts = seqs.map((s) => {
      let bestJ = 0, bestS = -1e18;
      for (let j = 0; j <= s.length - W; j++) {
        let sc = 0;
        for (let k = 0; k < W; k++) sc += Math.log2(Math.max(pwm[k][s[j + k]] ?? 1e-4, 1e-4));
        if (sc > bestS) { bestS = sc; bestJ = j; }
      }
      return bestJ;
    });
    const instances = seqs.map((s, i) => s.slice(bestStarts[i], bestStarts[i] + W));
    const { pwm: pwmOut, logo, totalIc, colIc } = buildPwmAndIc(instances, alphabet, bg);
    const { logOdds, totalL } = computeLogOddsAndL(instances, pwmOut, bg, alphabet);
    const consensus = pwmOut.map((col) => Object.entries(col).sort((a, b) => b[1] - a[1])[0][0]).join("");
    const sites = instances.map((inst, i) => ({
      sequence_index: i + 1, start: bestStarts[i] + 1, end: bestStarts[i] + W, site: inst,
      llr_bits: roundN(inst.split("").reduce((acc, ch, k) => acc + Math.log2(Math.max(pwmOut[k][ch] ?? 1e-4, 1e-4) * A), 0), 2),
    }));
    return { algorithm: "Expectation Maximization (MEME-style)", motif_width: W, consensus, total_information_bits: totalIc, convergence_score_l: totalL, column_ic: colIc, alphabet, background_probs: Object.fromEntries(alphabet.map((s) => [s, roundN(bg[s], 4)])), pwm: pwmOut, log_odds_matrix: logOdds, logo, sites, ic_history: icHist };
  }

  /* ---------------- Monte Carlo & Sandbox Simulations ---------------- */
  function hpEnergy(coords, hpSeq) {
    const posMap = new Map();
    coords.forEach(([x, y], i) => posMap.set(`${x},${y}`, i));
    let contacts = 0;
    const pairs = [];
    for (let i = 0; i < coords.length; i++) {
      if (hpSeq[i] !== "H") continue;
      const [x, y] = coords[i];
      for (const [dx, dy] of [[1, 0], [-1, 0], [0, 1], [0, -1]]) {
        const j = posMap.get(`${x + dx},${y + dy}`);
        if (j !== undefined && j > i + 1 && hpSeq[j] === "H") { contacts++; pairs.push([i, j]); }
      }
    }
    return [-contacts, pairs];
  }

  function hpLatticeFoldingMc(seq, steps = 1500, tempStart = 2.5, tempEnd = 0.25, seed = 42) {
    const raw = seq.trim().toUpperCase().replace(/[^A-Z]/g, "");
    if (raw.length < 4) throw new Error("Sequence length must be at least 4.");
    const hydro = new Set("AVILMFYWCG".split(""));
    const hpSeq = raw.split("").every((c) => c === "H" || c === "P") ? raw : raw.split("").map((c) => (hydro.has(c) ? "H" : "P")).join("");
    const N = hpSeq.length, rng = createRng(seed);
    let coords = Array.from({ length: N }, (_, i) => [i, 0]);
    let [curE, curContacts] = hpEnergy(coords, hpSeq);
    let bestCoords = coords.map((c) => c.slice()), bestE = curE, bestContacts = curContacts.slice();
    const trace = [];
    let accepted = 0;
    const sampleEvery = Math.max(1, Math.floor(steps / 60));
    for (let step = 0; step < steps; step++) {
      const T = tempStart * Math.pow(tempEnd / Math.max(tempStart, 1e-6), step / Math.max(steps - 1, 1));
      const k = rng.randint(1, N - 2), [px, py] = coords[k], rot = rng.choice([1, 2, 3]);
      const next = coords.slice(0, k + 1), occ = new Set(next.map(([x, y]) => `${x},${y}`));
      let valid = true;
      for (let i = k + 1; i < N; i++) {
        const dx = coords[i][0] - px, dy = coords[i][1] - py;
        const [nx, ny] = rot === 1 ? [px - dy, py + dx] : (rot === 2 ? [px - dx, py - dy] : [px + dy, py - dx]);
        const key = `${nx},${ny}`;
        if (occ.has(key)) { valid = false; break; }
        occ.add(key); next.push([nx, ny]);
      }
      if (!valid) { if (step % sampleEvery === 0) trace.push({ step, energy: curE, best_energy: bestE, temp: roundN(T, 3) }); continue; }
      const [newE, newC] = hpEnergy(next, hpSeq);
      const dE = newE - curE;
      if (dE <= 0 || rng.random() < Math.exp(-dE / Math.max(T, 1e-6))) {
        coords = next; curE = newE; curContacts = newC; accepted++;
        if (curE < bestE) { bestE = curE; bestCoords = coords.map((c) => c.slice()); bestContacts = newC.slice(); }
      }
      if (step % sampleEvery === 0 || step === steps - 1) trace.push({ step, energy: curE, best_energy: bestE, temp: roundN(T, 3) });
    }
    const minX = Math.min(...bestCoords.map((c) => c[0])), minY = Math.min(...bestCoords.map((c) => c[1]));
    return {
      hp_sequence: hpSeq, original_sequence: raw, steps, acceptance_rate: roundN(accepted / Math.max(steps, 1), 3),
      best_energy: bestE, hh_contacts: bestContacts.length, contact_pairs: bestContacts,
      coordinates: bestCoords.map(([x, y]) => [x - minX, y - minY]), energy_trace: trace,
    };
  }

  function knuthPoisson(lam, rng) {
    if (lam <= 0) return 0;
    if (lam > 30) return Math.max(0, Math.round(rng.gauss(lam, Math.sqrt(lam))));
    const L = Math.exp(-lam);
    let k = 0, p = 1.0;
    while (true) { k++; p *= Math.max(rng.random(), 1e-12); if (p <= L) return k - 1; }
  }

  function autocorrelationExact(chain, maxLag = 60) {
    const n = chain.length;
    if (n < 2) return [1.0];
    const mean = chain.reduce((a, b) => a + b, 0) / n;
    const cen = chain.map((x) => x - mean);
    const var0 = cen.reduce((a, c) => a + c * c, 0);
    if (var0 < 1e-15) return Array(Math.min(maxLag, n)).fill(1.0);
    const acf = [1.0], lim = Math.min(maxLag, n);
    for (let k = 1; k < lim; k++) {
      let cov = 0;
      for (let i = 0; i < n - k; i++) cov += cen[i] * cen[i + k];
      acf.push(cov / var0);
    }
    return acf;
  }

  function computeMcDiagnostics(chains, alpha = 0.05) {
    const valid = chains.filter((c) => c.length >= 6);
    if (!valid.length) return { r_hat: 1.0, converged: true, ess: 0, hpd: [0, 0], acf_chains: [[1]] };
    const split = [];
    for (const c of valid) { const h = Math.floor(c.length / 2); split.push(c.slice(0, h), c.slice(h, 2 * h)); }
    const nS = split[0].length, mS = split.length;
    const means = split.map((sc) => sc.reduce((a, b) => a + b, 0) / nS);
    const vars = split.map((sc, i) => sc.reduce((a, x) => a + (x - means[i]) ** 2, 0) / Math.max(nS - 1, 1));
    const W = vars.reduce((a, b) => a + b, 0) / mS;
    let rHat = 1.0;
    if (W >= 1e-15) {
      const gm = means.reduce((a, b) => a + b, 0) / mS;
      const B = nS * means.reduce((a, mu) => a + (mu - gm) ** 2, 0) / Math.max(mS - 1, 1);
      rHat = Math.sqrt(Math.max((((nS - 1) / nS) * W + (1 / nS) * B) / W, 1.0));
    }
    let totalEss = 0;
    const acfCurves = [];
    for (const c of valid) {
      const acf = autocorrelationExact(c, Math.min(120, c.length - 1));
      acfCurves.push(acf.slice(0, 60).map((v) => roundN(v, 4)));
      let rhoSum = 0;
      for (let k = 1; k < acf.length - 1; k += 2) { const pair = acf[k] + acf[k + 1]; if (pair < 0) break; rhoSum += pair; }
      totalEss += c.length / Math.max(1, 1 + 2 * rhoSum);
    }
    const pooled = valid.flat().sort((a, b) => a - b);
    const nInc = Math.max(1, Math.min(pooled.length - 1, Math.floor((1 - alpha) * pooled.length)));
    let bestW = Infinity, lo = pooled[0], hi = pooled[pooled.length - 1];
    for (let i = 0; i < pooled.length - nInc; i++) {
      const w = pooled[i + nInc] - pooled[i];
      if (w < bestW) { bestW = w; lo = pooled[i]; hi = pooled[i + nInc]; }
    }
    return { r_hat: roundN(rHat, 4), converged: rHat < 1.05, ess: roundN(totalEss, 1), hpd: [roundN(lo, 4), roundN(hi, 4)], acf_chains: acfCurves };
  }

  function estimate3dVolumeAndSasa(coords, vdwRadius = 0.55, probeRadius = 0.35, nVol = 8000, nSphere = 120, seed = 42) {
    const rng = createRng(seed), pad = vdwRadius + probeRadius;
    const xs = coords.map((c) => c[0]), ys = coords.map((c) => c[1]), zs = coords.map((c) => c[2]);
    const minX = Math.min(...xs) - pad, maxX = Math.max(...xs) + pad;
    const minY = Math.min(...ys) - pad, maxY = Math.max(...ys) + pad;
    const minZ = Math.min(...zs) - pad, maxZ = Math.max(...zs) + pad;
    const boxVol = (maxX - minX) * (maxY - minY) * (maxZ - minZ), r2 = vdwRadius * vdwRadius;
    let inside = 0;
    for (let s = 0; s < nVol; s++) {
      const px = rng.uniform(minX, maxX), py = rng.uniform(minY, maxY), pz = rng.uniform(minZ, maxZ);
      for (const [cx, cy, cz] of coords) { if ((px - cx) ** 2 + (py - cy) ** 2 + (pz - cz) ** 2 <= r2) { inside++; break; } }
    }
    const pHat = inside / Math.max(nVol, 1), vol = boxVol * pHat, volSe = boxVol * Math.sqrt(pHat * (1 - pHat) / Math.max(nVol, 1));
    const rAcc = vdwRadius + probeRadius, rAcc2 = rAcc * rAcc, sphArea = 4 * Math.PI * rAcc2;
    let totalSasa = 0;
    coords.forEach(([cx, cy, cz], i) => {
      let exposed = 0;
      for (let k = 0; k < nSphere; k++) {
        const gx = rng.gauss(0, 1), gy = rng.gauss(0, 1), gz = rng.gauss(0, 1);
        const nrm = Math.hypot(gx, gy, gz) || 1;
        const tx = cx + rAcc * gx / nrm, ty = cy + rAcc * gy / nrm, tz = cz + rAcc * gz / nrm;
        let blocked = false;
        for (let j = 0; j < coords.length; j++) {
          if (j === i) continue;
          const [ox, oy, oz] = coords[j];
          if ((tx - ox) ** 2 + (ty - oy) ** 2 + (tz - oz) ** 2 <= rAcc2 - 1e-9) { blocked = true; break; }
        }
        if (!blocked) exposed++;
      }
      totalSasa += sphArea * (exposed / nSphere);
    });
    return { vol: roundN(vol, 2), sasa: roundN(totalSasa, 2), volSe: roundN(volSe, 3) };
  }

  function offLatticeProteinRemc(seqIn, nReplicas = 6, tMin = 0.15, tMax = 2.0, steps = 900, swapInterval = 20, seed = 42) {
    const raw = seqIn.trim().toUpperCase().replace(/[^A-Z]/g, "");
    if (raw.length < 4) throw new Error("Sequence length must be at least 4.");
    const hydro = new Set("AVILMFYWCG".split(""));
    let hpSeq = [...new Set(raw)].every((c) => c === "H" || c === "P") ? raw : raw.split("").map((c) => hydro.has(c) ? "H" : "P").join("");
    if (hpSeq.length > 36) hpSeq = hpSeq.slice(0, 36);
    const N = hpSeq.length, rng = createRng(seed), R = Math.max(3, Math.min(nReplicas, 10)), nSteps = Math.max(150, Math.min(steps, 3000));
    const kBond = 30.0, eps = 1.5, ratio = Math.pow(Math.max(tMax, tMin + 0.05) / Math.max(tMin, 0.05), 1 / Math.max(R - 1, 1));
    const temperatures = Array.from({ length: R }, (_, r) => roundN(tMin * Math.pow(ratio, r), 4));
    const betas = temperatures.map((T) => 1 / T);
    const initChain = () => {
      const c = [[0, 0, 0]], ang = 35 * Math.PI / 180, ca = Math.cos(ang), sa = Math.sin(ang);
      for (let i = 1; i < N; i++) c.push([c[i - 1][0] + ca, c[i - 1][1] + sa * (i % 2 === 0 ? 1 : -1), c[i - 1][2] + 0.05 * rng.gauss(0, 1)]);
      return c;
    };
    const energyOf = (c) => {
      let eB = 0, eL = 0;
      for (let i = 0; i < N - 1; i++) { const bl = Math.hypot(c[i + 1][0] - c[i][0], c[i + 1][1] - c[i][1], c[i + 1][2] - c[i][2]); eB += 0.5 * kBond * (bl - 1) ** 2; }
      for (let i = 0; i < N; i++) for (let j = i + 2; j < N; j++) {
        const d2 = Math.max((c[i][0] - c[j][0]) ** 2 + (c[i][1] - c[j][1]) ** 2 + (c[i][2] - c[j][2]) ** 2, 0.25);
        const inv6 = (1 / d2) ** 3, cIj = (hpSeq[i] === "H" && hpSeq[j] === "H") ? 1.0 : -0.2;
        eL += 4 * eps * (inv6 * inv6 - cIj * inv6);
      }
      return eB + eL;
    };
    const rGyr = (c) => {
      const mx = c.reduce((s, p) => s + p[0], 0) / N, my = c.reduce((s, p) => s + p[1], 0) / N, mz = c.reduce((s, p) => s + p[2], 0) / N;
      return Math.sqrt(c.reduce((s, p) => s + (p[0] - mx) ** 2 + (p[1] - my) ** 2 + (p[2] - mz) ** 2, 0) / N);
    };
    const propose = (c, scale) => {
      const nc = c.map((p) => p.slice());
      if (rng.random() < 0.7 || N < 4) { const idx = rng.randrange(N); nc[idx][0] += rng.gauss(0, scale); nc[idx][1] += rng.gauss(0, scale); nc[idx][2] += rng.gauss(0, scale); }
      else {
        const piv = rng.randint(1, N - 2);
        let ax = rng.gauss(0, 1), ay = rng.gauss(0, 1), az = rng.gauss(0, 1);
        const nrm = Math.hypot(ax, ay, az) || 1; ax /= nrm; ay /= nrm; az /= nrm;
        const th = rng.uniform(-0.35, 0.35) * scale / 0.18, ct = Math.cos(th), st = Math.sin(th), [ox, oy, oz] = nc[piv];
        for (let i = piv + 1; i < N; i++) {
          const vx = nc[i][0] - ox, vy = nc[i][1] - oy, vz = nc[i][2] - oz;
          const kx = ay * vz - az * vy, ky = az * vx - ax * vz, kz = ax * vy - ay * vx, kd = ax * vx + ay * vy + az * vz;
          nc[i][0] = ox + vx * ct + kx * st + ax * kd * (1 - ct);
          nc[i][1] = oy + vy * ct + ky * st + ay * kd * (1 - ct);
          nc[i][2] = oz + vz * ct + kz * st + az * kd * (1 - ct);
        }
      }
      return nc;
    };
    const replicas = Array.from({ length: R }, initChain), energies = replicas.map(energyOf);
    let bestE = Math.min(...energies), bestCoords = replicas[energies.indexOf(bestE)].map((p) => p.slice());
    const eHist = Array.from({ length: R }, () => []), coldHotTrace = [], rgTrace = [], every = Math.max(1, Math.floor(nSteps / 60));
    let swapAtt = 0, swapAcc = 0;
    for (let step = 0; step < nSteps; step++) {
      for (let r = 0; r < R; r++) {
        const scale = Math.min(0.35, 0.12 * Math.sqrt(temperatures[r] / temperatures[0])), prop = propose(replicas[r], scale), pe = energyOf(prop), dE = pe - energies[r];
        if (dE <= 0 || rng.random() < Math.exp(-betas[r] * dE)) { replicas[r] = prop; energies[r] = pe; if (pe < bestE) { bestE = pe; bestCoords = prop.map((p) => p.slice()); } }
        if (step >= Math.floor(nSteps / 2)) eHist[r].push(energies[r]);
      }
      if ((step + 1) % swapInterval === 0) {
        const par = Math.floor((step + 1) / swapInterval) % 2;
        for (let r = par; r < R - 1; r += 2) {
          swapAtt++; const delta = (betas[r] - betas[r + 1]) * (energies[r + 1] - energies[r]);
          if (delta >= 0 || rng.random() < Math.exp(Math.min(delta, 50))) { [replicas[r], replicas[r + 1]] = [replicas[r + 1], replicas[r]]; [energies[r], energies[r + 1]] = [energies[r + 1], energies[r]]; swapAcc++; }
        }
      }
      if (step % every === 0 || step === nSteps - 1) {
        coldHotTrace.push({ step: step + 1, cold_energy: roundN(energies[0], 3), hot_energy: roundN(energies[R - 1], 3), best_energy: roundN(bestE, 3) });
        rgTrace.push({ step: step + 1, rg: roundN(rGyr(replicas[0]), 3) });
      }
    }
    const heatCapacity = temperatures.map((T, r) => {
      const vals = eHist[r].length ? eHist[r] : [energies[r]], mu = vals.reduce((a, b) => a + b, 0) / vals.length;
      const v = vals.reduce((a, x) => a + (x - mu) ** 2, 0) / vals.length;
      return { temp: T, cv: roundN(v / (T * T), 3) };
    });
    const { vol, sasa, volSe } = estimate3dVolumeAndSasa(bestCoords, 0.55, 0.35, 8000, 120, seed);
    return {
      mode: "offlattice_3d_remc", hp_sequence: hpSeq, original_sequence: raw, n_replicas: R, steps: nSteps,
      lowest_energy: roundN(bestE, 3), final_rg: roundN(rGyr(bestCoords), 3), swap_acceptance_rate: roundN(swapAcc / Math.max(1, swapAtt), 3),
      molecular_volume: vol, volume_se: volSe, molecular_sasa: sasa,
      coordinates_3d: bestCoords.map((p) => p.map((x) => roundN(x, 3))), cold_hot_trace: coldHotTrace, rg_trace: rgTrace, heat_capacity: heatCapacity,
    };
  }

  function computeFanoFactors(trajectory, species) {
    const tail = trajectory.slice(Math.floor(trajectory.length / 2));
    const use = tail.length ? tail : trajectory, fano = {};
    for (const sp of species) {
      const vals = use.map((pt) => +(pt[sp] ?? 0));
      const mu = vals.reduce((a, b) => a + b, 0) / Math.max(vals.length, 1);
      const v = vals.reduce((a, x) => a + (x - mu) ** 2, 0) / Math.max(vals.length, 1);
      fano[sp] = mu > 1e-9 ? roundN(v / mu, 3) : 0;
    }
    return fano;
  }

  function gillespieSsa(model = "gene_expression", tMax = 50.0, seed = 42, params = {}, solver = "ssa") {
    const p = params || {};
    let species, initState, propsFn;
    if (model === "telegraph_autoreg") {
      species = ["G_off", "G_on", "mRNA", "Protein"];
      initState = { G_off: +(p.G_off0 ?? 1), G_on: +(p.G_on0 ?? 0), mRNA: +(p.mRNA0 ?? 0), Protein: +(p.Protein0 ?? 0) };
      const kOn = +(p.k_on ?? 0.15), kOff = +(p.k_off ?? 0.25), alpha = +(p.feedback_alpha ?? 0.01);
      const kTx = +(p.k_tx ?? 3.5), kTl = +(p.k_tl ?? 2.0), dM = +(p.d_m ?? 0.30), dP = +(p.d_p ?? 0.08);
      propsFn = (st) => [[kOn * st.G_off, { G_off: -1, G_on: 1 }], [kOff * (1 + alpha * st.Protein) * st.G_on, { G_off: 1, G_on: -1 }], [kTx * st.G_on, { mRNA: 1 }], [kTl * st.mRNA, { Protein: 1 }], [dM * st.mRNA, { mRNA: -1 }], [dP * st.Protein, { Protein: -1 }]];
    } else if (model === "gene_expression") {
      species = ["mRNA", "Protein"];
      initState = { mRNA: +(p.mRNA0 ?? 0), Protein: +(p.Protein0 ?? 0) };
      const kTx = +(p.k_tx ?? 2.0), kTl = +(p.k_tl ?? 5.0), dM = +(p.d_m ?? 0.5), dP = +(p.d_p ?? 0.1);
      propsFn = (st) => [[kTx, { mRNA: 1 }], [dM * st.mRNA, { mRNA: -1 }], [kTl * st.mRNA, { Protein: 1 }], [dP * st.Protein, { Protein: -1 }]];
    } else if (model === "toggle_switch") {
      species = ["Repressor_A", "Repressor_B"];
      initState = { Repressor_A: +(p.A0 ?? 15), Repressor_B: +(p.B0 ?? 5) };
      const alpha = +(p.alpha ?? 18), K = +(p.K ?? 12), n = +(p.hill_n ?? 2.5), deg = +(p.deg ?? 0.35);
      propsFn = (st) => [[alpha / (1 + Math.pow(st.Repressor_B / K, n)), { Repressor_A: 1 }], [deg * st.Repressor_A, { Repressor_A: -1 }], [alpha / (1 + Math.pow(st.Repressor_A / K, n)), { Repressor_B: 1 }], [deg * st.Repressor_B, { Repressor_B: -1 }]];
    } else {
      species = ["Susceptible", "Infected", "Recovered"];
      initState = { Susceptible: +(p.S0 ?? 180), Infected: +(p.I0 ?? 5), Recovered: +(p.R0 ?? 0) };
      const beta = +(p.beta ?? 0.004), gamma = +(p.gamma ?? 0.2);
      propsFn = (st) => [[beta * st.Susceptible * st.Infected, { Susceptible: -1, Infected: 1 }], [gamma * st.Infected, { Infected: -1, Recovered: 1 }]];
    }
    const downsample = (traj) => traj.length <= 160 ? traj : [...traj.filter((_, i) => i % Math.floor(traj.length / 160) === 0), traj[traj.length - 1]];
    const runExact = (subRng) => {
      const st = { ...initState }; let t = 0, events = 0; const traj = [{ t: 0, ...st }];
      while (t < tMax && events < 8000) {
        const props = propsFn(st), a0 = props.reduce((acc, [r]) => acc + r, 0);
        if (a0 <= 1e-12) break;
        t += -Math.log(Math.max(subRng.random(), 1e-12)) / a0;
        if (t > tMax) break;
        const u2 = subRng.random() * a0; let cum = 0;
        for (const [rate, delta] of props) { cum += rate; if (cum >= u2) { for (const [sp, dv] of Object.entries(delta)) st[sp] = Math.max(0, st[sp] + dv); break; } }
        events++; traj.push({ t: roundN(t, 3), ...st });
      }
      return { traj: downsample(traj), st, events };
    };
    const runTau = (subRng, tauStep = 0.35) => {
      const st = { ...initState }; let t = 0, leaps = 0; const traj = [{ t: 0, ...st }];
      while (t < tMax && leaps < 4000) {
        const props = propsFn(st); let dt;
        if (model === "telegraph_autoreg") {
          const aProm = props[0][0] + props[1][0];
          const dtSw = -Math.log(Math.max(subRng.random(), 1e-12)) / Math.max(aProm, 1e-12);
          dt = Math.min(tauStep, dtSw, tMax - t);
          for (const [rate, delta] of props.slice(2)) {
            const k = knuthPoisson(rate * dt, subRng);
            if (k > 0) for (const [sp, dv] of Object.entries(delta)) st[sp] = Math.max(0, st[sp] + k * dv);
          }
          if (dt === dtSw && aProm > 1e-12) { if (st.G_off === 1) { st.G_off = 0; st.G_on = 1; } else { st.G_off = 1; st.G_on = 0; } }
        } else {
          dt = Math.min(tauStep, tMax - t);
          for (const [rate, delta] of props) {
            const k = knuthPoisson(rate * dt, subRng);
            if (k > 0) for (const [sp, dv] of Object.entries(delta)) st[sp] = Math.max(0, st[sp] + k * dv);
          }
        }
        t += dt; leaps++; traj.push({ t: roundN(t, 3), ...st });
      }
      return { traj: downsample(traj), st, events: leaps };
    };
    let res, tauTraj = null, tauFano = null;
    if (solver === "tau_leaping") res = runTau(createRng(seed));
    else if (solver === "compare") {
      res = runExact(createRng(seed));
      const tRes = runTau(createRng(seed + 1));
      tauTraj = tRes.traj; tauFano = computeFanoFactors(tauTraj, species);
    } else res = runExact(createRng(seed));
    return { model, solver, species, t_max: tMax, total_events: res.events, final_state: res.st, fano_factors: computeFanoFactors(res.traj, species), trajectory: res.traj, tau_trajectory: tauTraj, tau_fano_factors: tauFano };
  }

  function bayesianPhyloK2pMcmc(seq1 = "", seq2 = "", nChains = 4, nSteps = 2400, burnIn = 600, simulate = false, trueD = 0.38, trueKappa = 3.4, seqLen = 900, seed = 42) {
    const rng = createRng(seed), purines = new Set(["A", "G"]), pyrimidines = new Set(["C", "T"]);
    let s1, s2, usedTrue = null;
    if (simulate || (!seq1.trim() && !seq2.trim())) {
      const bases = ["A", "C", "G", "T"], Lsim = Math.max(50, Math.min(seqLen, 3000));
      const anc = Array.from({ length: Lsim }, () => rng.choice(bases));
      const pTs = 0.25 + 0.25 * Math.exp(-4 * trueD / (trueKappa + 2)) - 0.5 * Math.exp(-2 * (trueKappa + 1) * trueD / (trueKappa + 2));
      const pTv = 0.5 - 0.5 * Math.exp(-4 * trueD / (trueKappa + 2)), pSame = 1 - pTs - pTv;
      const tsMap = { A: "G", G: "A", C: "T", T: "C" }, tvMap = { A: ["C", "T"], G: ["C", "T"], C: ["A", "G"], T: ["A", "G"] };
      s1 = anc.join("");
      s2 = anc.map((b) => { const r = rng.random(); return r < pSame ? b : (r < pSame + pTs ? tsMap[b] : rng.choice(tvMap[b])); }).join("");
      usedTrue = { d: roundN(trueD, 3), kappa: roundN(trueKappa, 3) };
    } else {
      s1 = seq1.trim().toUpperCase().replace(/U/g, "T").replace(/[^ACGT]/g, "");
      s2 = seq2.trim().toUpperCase().replace(/U/g, "T").replace(/[^ACGT]/g, "");
    }
    const L = Math.min(s1.length, s2.length);
    if (L < 10) throw new Error("Provide two aligned DNA sequences of at least 10 bp, or use Simulate mode.");
    let nMatch = 0, nTs = 0, nTv = 0;
    for (let i = 0; i < L; i++) {
      if (s1[i] === s2[i]) nMatch++;
      else if ((purines.has(s1[i]) && purines.has(s2[i])) || (pyrimidines.has(s1[i]) && pyrimidines.has(s2[i]))) nTs++;
      else nTv++;
    }
    const logPost = (d, k) => {
      if (d <= 1e-6 || k <= 1e-6 || d > 8 || k > 40) return -1e18;
      const e1 = Math.exp(-4 * d / (k + 2)), e2 = Math.exp(-2 * (k + 1) * d / (k + 2));
      const pTs = 0.25 + 0.25 * e1 - 0.5 * e2, pTv = 0.5 - 0.5 * e1, pSame = 1 - pTs - pTv;
      if (pTs <= 1e-14 || pTv <= 1e-14 || pSame <= 1e-14) return -1e18;
      return nMatch * Math.log(pSame) + nTs * Math.log(pTs) + nTv * Math.log(pTv) - d + Math.log(k) - 0.5 * k;
    };
    const M = Math.max(2, Math.min(nChains, 6)), S = Math.max(400, Math.min(nSteps, 5000)), B = Math.min(burnIn, Math.floor(S / 2));
    const dChains = [], kChains = [];
    let totalAcc = 0;
    for (let c = 0; c < M; c++) {
      let curD = rng.uniform(0.05, 1.0), curK = rng.uniform(0.6, 5.5), curLp = logPost(curD, curK);
      const dc = [], kc = [];
      for (let s = 0; s < S; s++) {
        const pD = curD * Math.exp(rng.gauss(0, 0.06)), pK = curK * Math.exp(rng.gauss(0, 0.25)), pLp = logPost(pD, pK);
        const lh = (pLp - curLp) + Math.log(Math.max(pD, 1e-9) / Math.max(curD, 1e-9)) + Math.log(Math.max(pK, 1e-9) / Math.max(curK, 1e-9));
        if (lh >= 0 || Math.log(Math.max(rng.random(), 1e-12)) < lh) { curD = pD; curK = pK; curLp = pLp; if (s >= B) totalAcc++; }
        if (s >= B) { dc.push(curD); kc.push(curK); }
      }
      dChains.push(dc); kChains.push(kc);
    }
    const dDiag = computeMcDiagnostics(dChains), kDiag = computeMcDiagnostics(kChains);
    const dAll = dChains.flat(), kAll = kChains.flat(), stride = Math.max(1, Math.floor(dAll.length / 350));
    const jointSamples = [];
    for (let i = 0; i < dAll.length; i += stride) jointSamples.push([roundN(dAll[i], 4), roundN(kAll[i], 3)]);
    return {
      length: L, matches: nMatch, transitions: nTs, transversions: nTv, n_chains: M, steps_per_chain: S - B, true_params: usedTrue,
      d_mean: roundN(dAll.reduce((a, b) => a + b, 0) / dAll.length, 4),
      kappa_mean: roundN(kAll.reduce((a, b) => a + b, 0) / kAll.length, 3),
      rhat_d: dDiag.r_hat, rhat_kappa: kDiag.r_hat, ess_d: dDiag.ess, ess_kappa: kDiag.ess,
      d_hpd: dDiag.hpd, kappa_hpd: kDiag.hpd, acceptance_rate: roundN(totalAcc / (M * (S - B)), 3),
      acf_d_chains: dDiag.acf_chains.map((c) => c.slice(0, 50)), joint_samples: jointSamples,
    };
  }

  function mcmcJukesCantor(seq1, seq2, samples = 1200, burnIn = 250, seed = 42) {
    const s1 = seq1.trim().toUpperCase(), s2 = seq2.trim().toUpperCase(), L = Math.min(s1.length, s2.length);
    if (L < 5) throw new Error("Sequences must be at least 5 bp long.");
    let diffs = 0;
    for (let i = 0; i < L; i++) if (s1[i] !== s2[i]) diffs++;
    const same = L - diffs;
    const logPost = (d) => (d <= 1e-5 || d >= 3.0) ? -1e18 : same * Math.log(Math.max(1 - 0.75 * (1 - Math.exp(-4 * d / 3)), 1e-12)) + diffs * Math.log(Math.max(0.75 * (1 - Math.exp(-4 * d / 3)), 1e-12)) - d;
    const rng = createRng(seed);
    let curD = Math.max(0.02, Math.min(1.5, diffs / L)), curLp = logPost(curD), accepted = 0;
    const chain = [];
    for (let i = 0; i < samples + burnIn; i++) {
      const propD = curD + rng.gauss(0, 0.05), propLp = logPost(propD);
      if (propLp - curLp >= Math.log(Math.max(rng.random(), 1e-12))) { curD = propD; curLp = propLp; if (i >= burnIn) accepted++; }
      if (i >= burnIn) chain.push(roundN(curD, 4));
    }
    const sorted = chain.slice().sort((a, b) => a - b), meanD = chain.reduce((a, b) => a + b, 0) / chain.length;
    const lo = sorted[0], hi = sorted[sorted.length - 1], bins = 16, width = Math.max((hi - lo) / bins, 1e-4), hist = Array(bins).fill(0);
    for (const v of chain) hist[Math.min(bins - 1, Math.floor((v - lo) / width))]++;
    const step = Math.max(1, Math.floor(chain.length / 120));
    return {
      length: L, differences: diffs, p_distance: roundN(diffs / L, 4), posterior_mean_d: roundN(meanD, 4),
      credible_interval_95: [sorted[Math.floor(0.025 * sorted.length)], sorted[Math.floor(0.975 * sorted.length)]],
      acceptance_rate: roundN(accepted / samples, 3), trace: chain.filter((_, i) => i % step === 0),
      histogram: hist.map((c, b) => ({ bin_center: roundN(lo + (b + 0.5) * width, 4), count: c })),
    };
  }

  function tspSimulatedAnnealing(cities = null, numCities = 20, steps = 2500, tempStart = 120, tempEnd = 0.2, seed = 42) {
    const rng = createRng(seed);
    const pts = (!cities || cities.length < 4)
      ? Array.from({ length: Math.max(5, numCities) }, () => [roundN(rng.uniform(8, 92), 2), roundN(rng.uniform(8, 92), 2)])
      : cities.map((c) => [+c[0], +c[1]]);
    const n = pts.length;
    const dist = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (__, j) => Math.hypot(pts[i][0] - pts[j][0], pts[i][1] - pts[j][1])));
    const tourLen = (t) => t.reduce((acc, v, i) => acc + dist[v][t[(i + 1) % n]], 0);
    const tour = rng.shuffle(Array.from({ length: n }, (_, i) => i));
    const initialTour = tour.slice(), initialLength = tourLen(tour);
    let curLen = initialLength, bestTour = tour.slice(), bestLen = curLen, accepted = 0;
    const trace = [], sampleEvery = Math.max(1, Math.floor(steps / 60));
    for (let step = 0; step < steps; step++) {
      const T = tempStart * Math.pow(tempEnd / Math.max(tempStart, 1e-6), step / Math.max(steps - 1, 1));
      const i = rng.randint(0, n - 2), j = rng.randint(i + 1, n - 1);
      if (i === 0 && j === n - 1) continue;
      const a = tour[(i - 1 + n) % n], b = tour[i], c = tour[j], d = tour[(j + 1) % n];
      const delta = (dist[a][c] + dist[b][d]) - (dist[a][b] + dist[c][d]);
      if (delta <= 0 || rng.random() < Math.exp(-delta / Math.max(T, 1e-6))) {
        let l = i, r = j;
        while (l < r) { [tour[l], tour[r]] = [tour[r], tour[l]]; l++; r--; }
        curLen += delta; accepted++;
        if (curLen < bestLen) { bestLen = curLen; bestTour = tour.slice(); }
      }
      if (step % sampleEvery === 0 || step === steps - 1) trace.push({ step, length: roundN(curLen, 2), best_length: roundN(bestLen, 2), temp: roundN(T, 2) });
    }
    return {
      cities: pts, initial_tour: initialTour, initial_length: roundN(initialLength, 2), best_tour: bestTour, best_length: roundN(bestLen, 2),
      improvement_pct: roundN(100 * (initialLength - bestLen) / Math.max(initialLength, 1e-6), 1),
      acceptance_rate: roundN(accepted / Math.max(steps, 1), 3), trace,
    };
  }

  function isingModel2d(size = 24, temperature = 2.27, sweeps = 80, seed = 42) {
    const L = Math.max(8, Math.min(size, 40)), T = Math.max(0.2, Math.min(temperature, 6.0)), rng = createRng(seed);
    const grid = Array.from({ length: L }, () => Array.from({ length: L }, () => rng.choice([-1, 1])));
    const b4 = Math.exp(-4 / T), b8 = Math.exp(-8 / T), trace = [], nSpins = L * L;
    for (let sw = 0; sw < sweeps; sw++) {
      for (let k = 0; k < nSpins; k++) {
        const i = rng.randrange(L), j = rng.randrange(L), s = grid[i][j];
        const nb = grid[(i + 1) % L][j] + grid[(i - 1 + L) % L][j] + grid[i][(j + 1) % L] + grid[i][(j - 1 + L) % L];
        const dE = 2 * s * nb;
        if (dE <= 0 || rng.random() < (dE === 4 ? b4 : (dE === 8 ? b8 : Math.exp(-dE / T)))) grid[i][j] = -s;
      }
      if (sw % Math.max(1, Math.floor(sweeps / 40)) === 0 || sw === sweeps - 1) {
        let sumS = 0, energy = 0;
        for (let r = 0; r < L; r++) for (let c = 0; c < L; c++) {
          sumS += grid[r][c]; energy -= grid[r][c] * (grid[(r + 1) % L][c] + grid[r][(c + 1) % L]);
        }
        trace.push({ sweep: sw + 1, abs_magnetization: roundN(Math.abs(sumS) / nSpins, 3), energy_per_spin: roundN(energy / nSpins, 3) });
      }
    }
    return {
      size: L, temperature: T, critical_temp: 2.269,
      phase: T < 2.269 ? "Ordered Ferromagnetic (T < Tc)" : "Disordered Paramagnetic (T > Tc)",
      final_magnetization: trace[trace.length - 1].abs_magnetization,
      final_energy: trace[trace.length - 1].energy_per_spin, grid, trace,
    };
  }

  function monteCarloPi(samples = 1200, seed = 42) {
    const N = Math.max(50, Math.min(samples, 5000)), rng = createRng(seed), points = [], trace = [], step = Math.max(1, Math.floor(N / 60));
    let inside = 0;
    for (let i = 1; i <= N; i++) {
      const x = rng.uniform(-1, 1), y = rng.uniform(-1, 1), hit = x * x + y * y <= 1 ? 1 : 0;
      if (hit) inside++;
      if (i <= 1500) points.push([roundN(x, 3), roundN(y, 3), hit]);
      if (i % step === 0 || i === N) { const est = 4 * inside / i; trace.push({ n: i, pi_est: roundN(est, 4), error: roundN(Math.abs(est - Math.PI), 4) }); }
    }
    const piHat = 4 * inside / N;
    return { samples: N, inside_circle: inside, pi_estimate: roundN(piHat, 5), true_pi: roundN(Math.PI, 5), abs_error: roundN(Math.abs(piHat - Math.PI), 5), points, trace };
  }

  function mcmc2dSampler(target = "banana", steps = 1200, stepSize = 0.65, nChains = 4, seed = 42) {
    const st = Math.max(120, Math.min(steps, 4000)), chainsCount = Math.max(2, Math.min(nChains, 6)), rng = createRng(seed);
    const logD = (x, y) => {
      if (target === "bimodal") return Math.log(Math.max(Math.exp(-0.5 * (Math.pow((x + 1.8) / 0.7, 2) + Math.pow((y + 1.2) / 0.7, 2))) + Math.exp(-0.5 * (Math.pow((x - 1.8) / 0.7, 2) + Math.pow((y - 1.2) / 0.7, 2))), 1e-18));
      if (target === "ring") return -0.5 * Math.pow((Math.hypot(x, y) - 2.4) / 0.35, 2);
      return -0.5 * (Math.pow(x / 1.4, 2) + Math.pow((y - 0.35 * (x * x - 1.5)) / 0.55, 2));
    };
    const allSamples = [], rejected = [], xChains = [], yChains = [];
    let accepted = 0; const burn = Math.floor(st / 5);
    for (let c = 0; c < chainsCount; c++) {
      let x = c > 0 ? rng.uniform(-1.5, 1.5) : 0, y = c > 0 ? rng.uniform(-1.5, 1.5) : 0, curLp = logD(x, y);
      const xc = [], yc = [];
      for (let i = 0; i < st; i++) {
        const px = x + rng.gauss(0, stepSize), py = y + rng.gauss(0, stepSize), propLp = logD(px, py);
        if (propLp - curLp >= Math.log(Math.max(rng.random(), 1e-12))) { x = px; y = py; curLp = propLp; accepted++; }
        else if (rejected.length < 400) rejected.push([roundN(px, 3), roundN(py, 3)]);
        if (i >= burn) { xc.push(x); yc.push(y); allSamples.push([roundN(x, 3), roundN(y, 3)]); }
      }
      xChains.push(xc); yChains.push(yc);
    }
    const dx = computeMcDiagnostics(xChains), dy = computeMcDiagnostics(yChains);
    const stride = Math.max(1, Math.floor(allSamples.length / 1200));
    return {
      target, steps: st, n_chains: chainsCount, step_size: stepSize, acceptance_rate: roundN(accepted / (st * chainsCount), 3),
      samples: allSamples.filter((_, i) => i % stride === 0).slice(0, 1200), rejected,
      diagnostics: { rhat_x: dx.r_hat, rhat_y: dy.r_hat, ess_x: dx.ess, ess_y: dy.ess, hpd_x: dx.hpd, hpd_y: dy.hpd, acf_x_chains: dx.acf_chains.map((c) => c.slice(0, 45)) },
    };
  }

  function mcApplications(mode = "integration", samples = 8000, integrand = "exp_neg_x2", dim = 2, nWalkers = 250, nSteps = 120, nResamples = 2000, seed = 42) {
    const rng = createRng(seed), N = Math.max(100, Math.min(samples, 40000));
    if (mode === "region") {
      const lo = -1.2, hi = 1.2, boxArea = (hi - lo) ** 2, points = [], trace = [], step = Math.max(1, Math.floor(N / 60));
      let inside = 0;
      for (let i = 1; i <= N; i++) {
        const x = rng.uniform(lo, hi), y = rng.uniform(lo, hi), rb = 0.8 + 0.3 * Math.cos(3 * Math.atan2(y, x)), hit = (x * x + y * y) <= (rb * rb) ? 1 : 0;
        if (hit) inside++;
        if (i <= 1500) points.push([roundN(x, 3), roundN(y, 3), hit]);
        if (i % step === 0 || i === N) trace.push({ n: i, area_est: roundN(boxArea * inside / i, 4) });
      }
      const pHat = inside / N, area = boxArea * pHat, se = boxArea * Math.sqrt(pHat * (1 - pHat) / N);
      const exactArea = Math.PI * (0.8 ** 2 + 0.5 * (0.3 ** 2));
      return { mode: "region", samples: N, inside_count: inside, area_estimate: roundN(area, 5), std_error: roundN(se, 5), exact_area: roundN(exactArea, 5), points, trace };
    }
    if (mode === "diffusion") {
      const Ddim = Math.max(1, Math.min(dim, 3)), Wc = Math.max(20, Math.min(nWalkers, 600)), Sc = Math.max(20, Math.min(nSteps, 300));
      const sigma = 0.5, dt = 1.0, msd = Array(Sc + 1).fill(0), samplePaths = [];
      for (let w = 0; w < Wc; w++) {
        const pos = Array(Ddim).fill(0), path = w < 6 ? [[0, 0]] : null;
        for (let t = 1; t <= Sc; t++) {
          for (let d = 0; d < Ddim; d++) pos[d] += rng.gauss(0, sigma);
          msd[t] += pos.reduce((s, c) => s + c * c, 0);
          if (path) path.push([roundN(pos[0], 3), roundN(Ddim > 1 ? pos[1] : t * dt, 3)]);
        }
        if (path) samplePaths.push(path);
      }
      const msdNorm = msd.map((v) => roundN(v / Wc, 4)), times = Array.from({ length: Sc + 1 }, (_, t) => t * dt);
      let num = 0, den = 0;
      for (let t = 1; t <= Sc; t++) { num += times[t] * msdNorm[t]; den += times[t] * times[t]; }
      const estD = (num / Math.max(den, 1e-12)) / (2 * Ddim), theoD = (sigma * sigma) / (2 * dt);
      return { mode: "diffusion", dim: Ddim, n_walkers: Wc, n_steps: Sc, estimated_d: roundN(estD, 4), theoretical_d: roundN(theoD, 4), times, msd: msdNorm, theory_msd: times.map((t) => roundN(2 * Ddim * theoD * t, 4)), sample_paths: samplePaths };
    }
    if (mode === "permutation") {
      const Rc = Math.max(200, Math.min(nResamples, 6000));
      const grpA = Array.from({ length: 30 }, () => rng.gauss(10.0, 2.0)), grpB = Array.from({ length: 30 }, () => rng.gauss(11.6, 2.0));
      const mean = (arr) => arr.reduce((a, b) => a + b, 0) / arr.length, obsDiff = mean(grpB) - mean(grpA), pooled = [...grpA, ...grpB];
      const nullDiffs = [], bootDiffs = [];
      for (let i = 0; i < Rc; i++) {
        const perm = rng.shuffle(pooled.slice());
        nullDiffs.push(mean(perm.slice(30)) - mean(perm.slice(0, 30)));
        const bA = Array.from({ length: 30 }, () => rng.choice(grpA)), bB = Array.from({ length: 30 }, () => rng.choice(grpB));
        bootDiffs.push(mean(bB) - mean(bA));
      }
      const pVal = (nullDiffs.filter((d) => Math.abs(d) >= Math.abs(obsDiff)).length + 1) / (Rc + 1);
      bootDiffs.sort((a, b) => a - b);
      const loH = Math.min(...nullDiffs), hiH = Math.max(...nullDiffs), bins = 18, bw = Math.max((hiH - loH) / bins, 1e-4), hist = Array(bins).fill(0);
      for (const d of nullDiffs) hist[Math.min(bins - 1, Math.floor((d - loH) / bw))]++;
      return { mode: "permutation", n_resamples: Rc, observed_diff: roundN(obsDiff, 4), p_value: roundN(pVal, 5), bootstrap_ci_95: [roundN(bootDiffs[Math.floor(0.025 * Rc)], 4), roundN(bootDiffs[Math.floor(0.975 * Rc)], 4)], histogram: hist.map((c, b) => ({ bin_center: roundN(loH + (b + 0.5) * bw, 3), count: c })) };
    }
    let a = 0, b = 1, exactVal = 0.746824, label = "int_0^1 exp(-x^2) dx", fn = (x) => Math.exp(-x * x);
    if (integrand === "sin_x") { b = Math.PI; exactVal = 2.0; label = "int_0^pi sin(x) dx"; fn = Math.sin; }
    else if (integrand === "x2_exp_x") { exactVal = Math.E - 2.0; label = "int_0^1 x^2 exp(x) dx"; fn = (x) => x * x * Math.exp(x); }
    const w = b - a, yC = Array.from({ length: N }, () => w * fn(a + w * rng.random()));
    const meanC = yC.reduce((s, v) => s + v, 0) / N, varC = yC.reduce((s, v) => s + (v - meanC) ** 2, 0) / Math.max(N - 1, 1), seC = Math.sqrt(varC / N);
    const nPairs = Math.max(50, Math.floor(N / 2)), yA = Array.from({ length: nPairs }, () => { const u = rng.random(); return 0.5 * w * (fn(a + w * u) + fn(a + w * (1 - u))); });
    const meanA = yA.reduce((s, v) => s + v, 0) / nPairs, varA = yA.reduce((s, v) => s + (v - meanA) ** 2, 0) / Math.max(nPairs - 1, 1), seA = Math.sqrt(varA / nPairs);
    const vrf = (seC * seC) / Math.max(seA * seA, 1e-18), trace = [], stepC = Math.max(1, Math.floor(N / 55));
    let rC = 0, rA = 0;
    for (let i = 0; i < N; i++) {
      rC += yC[i];
      if (i % 2 === 0 && Math.floor(i / 2) < nPairs) rA += yA[Math.floor(i / 2)];
      if ((i + 1) % stepC === 0 || i === N - 1) trace.push({ evals: i + 1, crude: roundN(rC / (i + 1), 5), antithetic: roundN(rA / Math.max(Math.floor(i / 2) + 1, 1), 5) });
    }
    return { mode: "integration", integrand: label, exact_value: roundN(exactVal, 6), samples: N, crude_estimate: roundN(meanC, 5), crude_se: roundN(seC, 5), antithetic_estimate: roundN(meanA, 5), antithetic_se: roundN(seA, 5), variance_reduction_factor: roundN(vrf, 2), trace };
  }

  /* ---------------- Genomics & NGS ---------------- */
  const DNA_COMP = { A: "T", T: "A", C: "G", G: "C", N: "N" };
  function reverseComplement(seq) {
    const s = seq.trim().toUpperCase().replace(/U/g, "T").replace(/[^A-Z]/g, "");
    return s.split("").reverse().map((c) => DNA_COMP[c] || c).join("");
  }
  function translateDna(dna, frame = 0) {
    const s = dna.trim().toUpperCase().replace(/U/g, "T").replace(/[^A-Z]/g, "");
    let aa = "";
    for (let i = frame; i <= s.length - 3; i += 3) aa += CODON_TABLE[s.slice(i, i + 3)] || "X";
    return aa;
  }
  function analyzeDnaAndOrfs(seq, minOrfAa = 15, window = 20) {
    const s = seq.trim().toUpperCase().replace(/U/g, "T").replace(/[^A-Z]/g, "");
    if (!s) throw new Error("DNA sequence cannot be empty.");
    const L = s.length, rc = reverseComplement(s), mrna = s.replace(/T/g, "U");
    const countC = (str, ch) => { let c = 0; for (const x of str) if (x === ch) c++; return c; };
    const aCnt = countC(s, "A"), cCnt = countC(s, "C"), gCnt = countC(s, "G"), tCnt = countC(s, "T");
    const gcPct = roundN(100 * (gCnt + cCnt) / L, 2), atPct = roundN(100 * (aCnt + tCnt) / L, 2);
    const tm = L < 14 ? 2 * (aCnt + tCnt) + 4 * (gCnt + cCnt) : 64.9 + 41 * (gCnt + cCnt - 16.4) / L;
    const w = Math.max(4, Math.min(window, L)), step = Math.max(1, Math.floor(w / 4)), gcProfile = [];
    for (let i = 0; i <= Math.max(0, L - w); i += step) {
      const sub = s.slice(i, i + w), g = countC(sub, "G"), c = countC(sub, "C");
      gcProfile.push({ pos: i + 1 + Math.floor(w / 2), gc_pct: roundN(100 * (g + c) / sub.length, 2), gc_skew: roundN((g - c) / Math.max(g + c, 1), 3) });
    }
    const frames = {}, orfs = [];
    for (const [strand, seqStr] of [["+", s], ["-", rc]]) {
      for (let f = 0; f < 3; f++) {
        const prot = translateDna(seqStr, f);
        frames[`${strand}${f + 1}`] = prot;
        let i = 0;
        while (i < prot.length) {
          if (prot[i] === "M") {
            const stop = prot.indexOf("*", i);
            if (stop !== -1) {
              const orfAa = prot.slice(i, stop);
              if (orfAa.length >= minOrfAa) {
                let ns = f + i * 3 + 1, ne = f + (stop + 1) * 3;
                if (strand === "-") [ns, ne] = [L - ne + 1, L - ns + 1];
                orfs.push({ strand, frame: `${strand}${f + 1}`, nt_start: ns, nt_end: ne, aa_length: orfAa.length, nt_length: orfAa.length * 3 + 3, protein: orfAa });
              }
              i = stop + 1; continue;
            }
          }
          i++;
        }
      }
    }
    orfs.sort((a, b) => b.aa_length - a.aa_length);
    const codons = {};
    for (let i = 0; i <= L - 3; i += 3) { const c = s.slice(i, i + 3); codons[c] = (codons[c] || 0) + 1; }
    return {
      length: L, gc_pct: gcPct, at_pct: atPct, tm_celsius: roundN(tm, 2),
      counts: { A: aCnt, C: cCnt, G: gCnt, T: tCnt }, reverse_complement: rc, mrna, frames,
      orfs: orfs.slice(0, 25), gc_profile: gcProfile,
      codon_usage: Object.fromEntries(Object.entries(codons).sort((a, b) => b[1] - a[1]).slice(0, 24)),
    };
  }
  function analyzeProteinProperties(seq) {
    const s = seq.trim().toUpperCase().replace(/[^A-Z]/g, "");
    if (!s) throw new Error("Protein sequence cannot be empty.");
    const L = s.length;
    const mw = s.split("").reduce((a, aa) => a + (AA_WEIGHTS[aa] ?? 110), 0) - (L - 1) * 18.015;
    function netCharge(ph) {
      let q = Math.pow(10, PKA_N_TERM - ph) / (1 + Math.pow(10, PKA_N_TERM - ph)) - Math.pow(10, ph - PKA_C_TERM) / (1 + Math.pow(10, ph - PKA_C_TERM));
      for (const aa of s) {
        if (PKA_POS[aa]) q += Math.pow(10, PKA_POS[aa] - ph) / (1 + Math.pow(10, PKA_POS[aa] - ph));
        else if (PKA_NEG[aa]) q -= Math.pow(10, ph - PKA_NEG[aa]) / (1 + Math.pow(10, ph - PKA_NEG[aa]));
      }
      return q;
    }
    let lo = 0, hi = 14;
    for (let it = 0; it < 40; it++) { const mid = 0.5 * (lo + hi); if (netCharge(mid) > 0) lo = mid; else hi = mid; }
    const gravy = s.split("").reduce((a, aa) => a + (KYTE_DOOLITTLE[aa] ?? 0), 0) / L;
    const count = (ch) => s.split("").filter((x) => x === ch).length;
    const extRed = count("W") * 5500 + count("Y") * 1490;
    const extOx = extRed + Math.floor(count("C") / 2) * 125;
    const comp = {};
    for (const aa of Array.from(new Set(s.split(""))).sort()) comp[aa] = count(aa);
    return {
      length: L, molecular_weight_da: roundN(mw, 2), isoelectric_point: roundN(0.5 * (lo + hi), 2),
      charge_at_ph7: roundN(netCharge(7.0), 2), gravy: roundN(gravy, 3),
      aromaticity: roundN((count("F") + count("W") + count("Y")) / L, 3),
      extinction_coeff_reduced: extRed, extinction_coeff_cystines: extOx, composition: comp,
    };
  }
  function restrictionDigest(seq, enzymes = null, circular = false) {
    const s = seq.trim().toUpperCase().replace(/U/g, "T").replace(/[^A-Z]/g, "");
    if (!s) throw new Error("DNA sequence cannot be empty.");
    const L = s.length, chosen = enzymes || Object.keys(RESTRICTION_ENZYMES), search = s + (circular ? s.slice(0, 15) : "");
    const cuts = [], cutPos = [];
    for (const enz of chosen) {
      if (!RESTRICTION_ENZYMES[enz]) continue;
      const [site, offset] = RESTRICTION_ENZYMES[enz];
      let start = 0;
      while (true) {
        const idx = search.indexOf(site, start);
        if (idx === -1 || idx >= L) break;
        const cp = (idx + offset) % L;
        cuts.push({ enzyme: enz, recognition: site, site_start: idx + 1, cut_position: cp });
        cutPos.push(cp);
        start = idx + 1;
      }
    }
    const sortedCuts = Array.from(new Set(cutPos)).sort((a, b) => a - b);
    let fragments;
    if (!sortedCuts.length) fragments = [L];
    else if (circular) fragments = sortedCuts.slice(0, -1).map((c, i) => sortedCuts[i + 1] - c).concat([L - sortedCuts[sortedCuts.length - 1] + sortedCuts[0]]);
    else { const pts = [0, ...sortedCuts.filter((p) => p > 0 && p < L), L]; fragments = pts.slice(0, -1).map((p, i) => pts[i + 1] - p); }
    fragments.sort((a, b) => b - a);
    return { sequence_length: L, circular, cuts: cuts.sort((a, b) => a.cut_position - b.cut_position), fragments_bp: fragments, num_fragments: fragments.length };
  }
  function designCrisprGrnas(seq, nuclease = "SpCas9") {
    const s = seq.trim().toUpperCase().replace(/U/g, "T").replace(/[^A-Z]/g, "");
    if (s.length < 25) throw new Error("Sequence must be at least 25 bp for CRISPR gRNA design.");
    const rc = reverseComplement(s), L = s.length, cands = [];
    const scoreSpacer = (sp) => {
      const gc = sp.split("").filter((c) => c === "G" || c === "C").length / sp.length;
      let sc = 65 + (gc >= 0.4 && gc <= 0.65 ? 20 : -Math.abs(gc - 0.52) * 80);
      if (sp.includes("TTTT")) sc -= 25;
      if (sp[sp.length - 1] === "G") sc += 8;
      if (sp[sp.length - 4] === "C") sc += 5;
      if (sp.includes("GGGG") || sp.includes("AAAA")) sc -= 10;
      return roundN(Math.max(5, Math.min(99, sc)), 1);
    };
    for (const [strand, str] of [["+", s], ["-", rc]]) {
      if (nuclease === "Cas12a") {
        for (let i = 0; i < str.length - 27; i++) {
          const pam = str.slice(i, i + 4);
          if (pam.startsWith("TTT") && "ACG".includes(pam[3])) {
            const sp = str.slice(i + 4, i + 27);
            cands.push({ strand, start: strand === "+" ? i + 1 : L - (i + 27) + 1, pam, spacer: sp, gc_pct: roundN(100 * sp.split("").filter((c) => c === "G" || c === "C").length / 23, 1), efficiency_score: scoreSpacer(sp) });
          }
        }
      } else {
        for (let i = 20; i < str.length - 2; i++) {
          const pam = str.slice(i, i + 3);
          if (pam.endsWith("GG")) {
            const sp = str.slice(i - 20, i);
            cands.push({ strand, start: strand === "+" ? i - 19 : L - (i + 3) + 1, pam, spacer: sp, gc_pct: roundN(100 * sp.split("").filter((c) => c === "G" || c === "C").length / 20, 1), efficiency_score: scoreSpacer(sp) });
          }
        }
      }
    }
    cands.sort((a, b) => b.efficiency_score - a.efficiency_score);
    return { nuclease, sequence_length: L, total_guides: cands.length, guides: cands.slice(0, 30) };
  }
  function analyzeFastqQc(fastqText) {
    const lines = fastqText.split(/\r?\n/).map((l) => l.trim()).filter(Boolean);
    if (lines.length < 4) throw new Error("Provide at least one 4-line FASTQ record.");
    const reads = [];
    for (let i = 0; i + 3 < lines.length; ) {
      if (lines[i].startsWith("@")) {
        const seq = lines[i + 1].trim().toUpperCase(), qual = lines[i + 3].trim();
        reads.push([seq, seq.split("").map((_, k) => k < qual.length ? qual.charCodeAt(k) - 33 : 30)]);
        i += 4;
      } else i++;
    }
    if (!reads.length) throw new Error("No valid FASTQ records starting with '@' found.");
    const maxLen = Math.max(...reads.map(([s]) => s.length)), perBase = [];
    for (let pos = 0; pos < maxLen; pos++) {
      const vals = reads.filter(([, q]) => pos < q.length).map(([, q]) => q[pos]).sort((a, b) => a - b);
      if (vals.length) {
        const n = vals.length;
        perBase.push({ pos: pos + 1, mean: roundN(vals.reduce((a, b) => a + b, 0) / n, 2), median: vals[Math.floor(n / 2)], q25: vals[Math.floor(n / 4)], q75: vals[Math.floor((3 * n) / 4)], min: vals[0], max: vals[n - 1] });
      }
    }
    const gcVals = reads.map(([s]) => roundN(100 * s.split("").filter((c) => c === "G" || c === "C").length / Math.max(s.length, 1), 1));
    const meanQ = reads.map(([, q]) => roundN(q.reduce((a, b) => a + b, 0) / Math.max(q.length, 1), 2));
    return {
      num_reads: reads.length, min_length: Math.min(...reads.map(([s]) => s.length)), max_length: maxLen,
      overall_mean_q: roundN(meanQ.reduce((a, b) => a + b, 0) / meanQ.length, 2),
      overall_gc_pct: roundN(gcVals.reduce((a, b) => a + b, 0) / gcVals.length, 2),
      per_base_quality: perBase, read_gc_pcts: gcVals.slice(0, 200),
    };
  }

  function callVariantsPileup(reference, reads) {
    const ref = reference.trim().toUpperCase().replace(/[^A-Z]/g, "");
    const cleaned = reads.map((r) => r.trim().toUpperCase().replace(/[^A-Z]/g, "")).filter(Boolean);
    if (ref.length < 10 || !cleaned.length) throw new Error("Provide a reference (>=10 bp) and at least 1 read.");
    const L = ref.length, pileup = Array.from({ length: L }, () => ({ A: 0, C: 0, G: 0, T: 0 }));
    let mapped = 0;
    for (const r of cleaned) {
      if (r.length > L) continue;
      let bestPos = 0, bestMm = r.length + 1;
      for (let pos = 0; pos <= L - r.length; pos++) {
        let mm = 0;
        for (let k = 0; k < r.length; k++) if (r[k] !== ref[pos + k]) mm++;
        if (mm < bestMm) { bestMm = mm; bestPos = pos; }
      }
      if (bestMm <= Math.max(2, Math.floor(r.length / 4))) {
        mapped++;
        for (let k = 0; k < r.length; k++) if (r[k] in pileup[bestPos + k]) pileup[bestPos + k][r[k]]++;
      }
    }
    const variants = [], cov = [];
    const vcf = ["##fileformat=VCFv4.2", "##source=HelixForge_PileupCaller", `##contig=<ID=chr1,length=${L}>`, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE"];
    for (let i = 0; i < L; i++) {
      const counts = pileup[i], dp = counts.A + counts.C + counts.G + counts.T;
      cov.push({ pos: i + 1, depth: dp });
      if (!dp) continue;
      const refB = ref[i];
      const [altB, altCnt] = Object.entries(counts).filter(([b]) => b !== refB).sort((a, b) => b[1] - a[1])[0];
      const vaf = altCnt / dp;
      if (altCnt >= 2 && vaf >= 0.2) {
        const gt = vaf >= 0.8 ? "1/1" : "0/1";
        const gq = Math.min(99, Math.max(10, Math.round(10 * (altCnt * Math.log10(Math.max(vaf, 0.05)) + (dp - altCnt) * Math.log10(Math.max(1 - vaf, 0.05)) - (altCnt * Math.log10(0.01) + (dp - altCnt) * Math.log10(0.99))))));
        variants.push({ pos: i + 1, ref: refB, alt: altB, depth: dp, alt_count: altCnt, vaf: roundN(vaf, 3), genotype: gt, qual: gq });
        vcf.push(`chr1\t${i + 1}\t.\t${refB}\t${altB}\t${gq}\tPASS\tDP=${dp};AF=${vaf.toFixed(3)}\tGT:GQ\t${gt}:${gq}`);
      }
    }
    return { reference_length: L, total_reads: cleaned.length, mapped_reads: mapped, mean_depth: roundN(cov.reduce((a, c) => a + c.depth, 0) / L, 2), variants_count: variants.length, variants, coverage_track: cov, vcf_text: vcf.join("\n") };
  }

  function erfcApprox(x) {
    const z = Math.abs(x), t = 1 / (1 + 0.5 * z);
    const ans = t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
    return x >= 0 ? ans : 2 - ans;
  }

  function gwasManhattan(nSnps = 360, seed = 42) {
    const rng = createRng(seed), n = Math.max(100, Math.min(nSnps, 800)), chroms = 12, spc = Math.floor(n / chroms);
    const causal = new Map([[`2,${Math.floor(spc / 2)}`, ["rs7903146 (TCF7L2)", 34]], [`6,${Math.floor(spc / 3)}`, ["rs9272346 (HLA-DQA1)", 42]], [`10,${Math.floor((2 * spc) / 3)}`, ["rs429358 (APOE)", 28]]]);
    const snps = [], chi2Vals = [];
    let gIdx = 0;
    for (let c = 1; c <= chroms; c++) {
      for (let pos = 0; pos < spc; pos++) {
        gIdx++;
        let rsid, chi2;
        if (causal.has(`${c},${pos}`)) [rsid, chi2] = causal.get(`${c},${pos}`);
        else if ([[2, Math.floor(spc / 2)], [6, Math.floor(spc / 3)], [10, Math.floor((2 * spc) / 3)]].some(([cc, cp]) => cc === c && Math.abs(pos - cp) <= 2)) {
          chi2 = rng.uniform(12, 24); rsid = `rs${100000 + gIdx}`;
        } else { const z = rng.gauss(0, 1); chi2 = z * z; rsid = `rs${100000 + gIdx}`; }
        const pVal = Math.max(1e-16, erfcApprox(Math.sqrt(chi2 / 2))), negLogP = -Math.log10(pVal);
        chi2Vals.push(chi2);
        snps.push({ index: gIdx, chr: c, pos: (pos + 1) * 100000, rsid, chi2: roundN(chi2, 2), p_value: Number(pVal.toExponential(2)), neg_log10_p: roundN(negLogP, 2) });
      }
    }
    const sortedChi2 = chi2Vals.slice().sort((a, b) => a - b);
    const lambdaGc = roundN(sortedChi2[Math.floor(sortedChi2.length / 2)] / 0.454936, 3);
    const obsSorted = snps.map((s) => s.neg_log10_p).sort((a, b) => a - b), m = obsSorted.length, qq = [];
    for (let i = 0; i < m; i += Math.max(1, Math.floor(m / 80))) qq.push({ expected: roundN(-Math.log10((m - i) / (m + 1)), 3), observed: obsSorted[i] });
    return { total_snps: snps.length, chromosomes: chroms, lambda_gc: lambdaGc, gw_significance_neglog10p: roundN(-Math.log10(5e-8), 2), snps, qq_plot: qq, top_hits: snps.slice().sort((a, b) => b.neg_log10_p - a.neg_log10_p).slice(0, 12) };
  }

  function chipseqPeakCaller(length = 160, zThresh = 2.5, seed = 42) {
    const rng = createRng(seed), L = Math.max(60, Math.min(length, 400));
    const centers = [Math.floor(0.2 * L), Math.floor(0.55 * L), Math.floor(0.82 * L)], signal = [];
    for (let i = 0; i < L; i++) {
      const bg = Math.max(1, Math.trunc(rng.gauss(6, 2)));
      const bump = centers.reduce((acc, c) => acc + Math.trunc(32 * Math.exp(-0.5 * Math.pow((i - c) / 2.8, 2))), 0);
      signal.push(bg + bump);
    }
    const meanBg = signal.reduce((a, b) => a + b, 0) / L;
    const stdBg = Math.max(1, Math.sqrt(signal.reduce((a, x) => a + Math.pow(x - meanBg, 2), 0) / L));
    const peaks = [];
    let inPeak = false, start = 0;
    for (let i = 0; i < L; i++) {
      const z = (signal[i] - meanBg) / stdBg;
      if (z >= zThresh && !inPeak) { inPeak = true; start = i; }
      else if ((z < zThresh || i === L - 1) && inPeak) {
        const end = z < zThresh ? i : i + 1, seg = signal.slice(start, end);
        const maxVal = Math.max(...seg), summRel = seg.indexOf(maxVal);
        peaks.push({ peak_id: peaks.length + 1, start: start + 1, end, summit: start + summRel + 1, max_signal: maxVal, z_score: roundN((maxVal - meanBg) / stdBg, 2) });
        inPeak = false;
      }
    }
    return { length: L, background_mean: roundN(meanBg, 2), z_threshold: zThresh, signal: signal.map((cov, i) => ({ pos: i + 1, coverage: cov })), peaks };
  }

  Object.assign(HF, {
    createRng, roundN, parseSequencesPayload, CODON_TABLE, AA_1_TO_3, AA_3_TO_1, AA_WEIGHTS,
    KYTE_DOOLITTLE, CHOU_FASMAN, BLOSUM62_ORDER, BLOSUM62, PAM250, scorePair, erfcApprox,
    AA_BACKGROUND_FREQ, substitutionMatrixExplorer, karlinAltschulStats, toggleSwitchEquilibria, phasePlane,
    needlemanWunsch, smithWaterman, dotPlot, multipleSequenceAlignment, runBlast,
    HMM_PRESETS, viterbiDecode, forwardBackward, baumWelchTrain, buildProfileHmm,
    generatePlantedMotifBenchmark, gibbsMotifSampler, emMotifFinder, computeMcDiagnostics, offLatticeProteinRemc, bayesianPhyloK2pMcmc, hpLatticeFoldingMc, gillespieSsa, mcmcJukesCantor,
    tspSimulatedAnnealing, isingModel2d, monteCarloPi, mcmc2dSampler, mcApplications,
    analyzeDnaAndOrfs, analyzeProteinProperties, restrictionDigest, designCrisprGrnas, analyzeFastqQc,
    callVariantsPileup, gwasManhattan, chipseqPeakCaller,
  });
})();

/* HelixForge Standalone Client-Side Engine — Part 2
 * Structure, Structural Pro (AF3/DMS/Kabsch/KVFinder/Docking), Protein Design & MD,
 * Omics ML, Systems Bio, Phylogenetics, RNA/Assembly/BWT, PopGen/SMILES, Algo Lab & Router
 */
(() => {
  "use strict";

  const HF = (typeof window !== "undefined" ? window._HFEngine : global._HFEngine);
  const {
    createRng, roundN, parseSequencesPayload, CODON_TABLE, AA_1_TO_3, AA_3_TO_1,
    KYTE_DOOLITTLE, CHOU_FASMAN, BLOSUM62_ORDER, BLOSUM62, erfcApprox,
    needlemanWunsch, smithWaterman, dotPlot, multipleSequenceAlignment, runBlast,
    HMM_PRESETS, viterbiDecode, forwardBackward, baumWelchTrain, buildProfileHmm,
    gibbsMotifSampler, emMotifFinder, hpLatticeFoldingMc, gillespieSsa, mcmcJukesCantor,
    tspSimulatedAnnealing, isingModel2d, monteCarloPi, mcmc2dSampler,
    analyzeDnaAndOrfs, analyzeProteinProperties, restrictionDigest, designCrisprGrnas, analyzeFastqQc,
    callVariantsPileup, gwasManhattan, chipseqPeakCaller,
  } = HF;

  /* ---------------- Jacobi Eigen & Vector Math ---------------- */
  function jacobiEigenSymmetric(mat, maxIter = 80) {
    const n = mat.length;
    const A = mat.map((r) => r.map(Number));
    const V = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (__, j) => (i === j ? 1 : 0)));
    for (let it = 0; it < maxIter; it++) {
      let p = 0, q = 1, maxVal = 0;
      for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
        const val = Math.abs(A[i][j]);
        if (val > maxVal) { maxVal = val; p = i; q = j; }
      }
      if (maxVal < 1e-10) break;
      const app = A[p][p], aqq = A[q][q], apq = A[p][q];
      const theta = Math.abs(app - aqq) < 1e-12 ? Math.PI / 4 : 0.5 * Math.atan2(2 * apq, aqq - app);
      const c = Math.cos(theta), s = Math.sin(theta);
      for (let i = 0; i < n; i++) {
        if (i !== p && i !== q) {
          const aip = A[i][p], aiq = A[i][q];
          A[i][p] = A[p][i] = c * aip - s * aiq;
          A[i][q] = A[q][i] = s * aip + c * aiq;
        }
      }
      A[p][p] = c * c * app - 2 * s * c * apq + s * s * aqq;
      A[q][q] = s * s * app + 2 * s * c * apq + c * c * aqq;
      A[p][q] = A[q][p] = 0;
      for (let i = 0; i < n; i++) {
        const vip = V[i][p], viq = V[i][q];
        V[i][p] = c * vip - s * viq;
        V[i][q] = s * vip + c * viq;
      }
    }
    const evals = Array.from({ length: n }, (_, i) => A[i][i]);
    const order = Array.from({ length: n }, (_, i) => i).sort((a, b) => evals[b] - evals[a]);
    return [order.map((i) => evals[i]), Array.from({ length: n }, (_, row) => order.map((i) => V[row][i]))];
  }

  /* ---------------- Omics ML ---------------- */
  function runPcaClustering(preset = "scrna_pbmc", csvText = "", kClusters = 4, seed = 42) {
    let featNames, rows, trueLabels = [];
    if (csvText.trim()) {
      const lines = csvText.trim().split(/\r?\n/).map((l) => l.trim()).filter(Boolean);
      const headers = lines[0].split(",").map((h) => h.trim());
      rows = [];
      for (const ln of lines.slice(1)) {
        const parts = ln.split(",").map((p) => p.trim()), vals = [];
        let label = null;
        for (const p of parts) {
          const num = Number(p);
          if (p !== "" && !Number.isNaN(num)) vals.push(num);
          else label = p;
        }
        if (vals.length) { rows.push(vals); if (label !== null) trueLabels.push(label); }
      }
      featNames = headers.slice(0, rows[0].length);
    } else if (preset === "iris_nonbio") {
      const rng = createRng(seed);
      featNames = ["Sepal_Len", "Sepal_Wid", "Petal_Len", "Petal_Wid"];
      const groups = [["Setosa", [5.0, 3.4, 1.5, 0.25]], ["Versicolor", [5.9, 2.8, 4.3, 1.3]], ["Virginica", [6.6, 3.0, 5.5, 2.0]]];
      rows = [];
      for (const [gn, means] of groups) for (let i = 0; i < 20; i++) { rows.push(means.map((m) => roundN(Math.max(0.1, rng.gauss(m, 0.35)), 2))); trueLabels.push(gn); }
    } else {
      const rng = createRng(seed);
      featNames = ["CD3D", "CCR7", "MS4A1", "CD79A", "CD14", "LYZ", "NKG7", "GNLY"];
      const types = [["CD4_T_Cell", [4.8, 4.2, 0.2, 0.1, 0.2, 0.3, 0.4, 0.2]], ["B_Cell", [0.2, 1.1, 4.9, 4.6, 0.3, 0.2, 0.1, 0.1]], ["CD14_Monocyte", [0.3, 0.2, 0.2, 0.2, 5.1, 4.9, 0.4, 0.3]], ["NK_Cell", [1.1, 0.3, 0.1, 0.1, 0.3, 0.4, 5.0, 4.8]]];
      rows = [];
      for (const [cn, means] of types) for (let i = 0; i < 18; i++) { rows.push(means.map((m) => roundN(Math.max(0, rng.gauss(m, 0.65)), 2))); trueLabels.push(cn); }
    }
    const n = rows.length, p = rows[0].length;
    if (n < 3 || p < 2) throw new Error("Need at least 3 samples and 2 numeric features for PCA.");
    const means = Array.from({ length: p }, (_, j) => rows.reduce((a, r) => a + r[j], 0) / n);
    const stds = Array.from({ length: p }, (_, j) => Math.max(1e-6, Math.sqrt(rows.reduce((a, r) => a + Math.pow(r[j] - means[j], 2), 0) / n)));
    const Z = rows.map((r) => r.map((v, j) => (v - means[j]) / stds[j]));
    const cov = Array.from({ length: p }, () => Array(p).fill(0));
    for (let j1 = 0; j1 < p; j1++) for (let j2 = j1; j2 < p; j2++) {
      let val = 0;
      for (let i = 0; i < n; i++) val += Z[i][j1] * Z[i][j2];
      cov[j1][j2] = cov[j2][j1] = val / Math.max(n - 1, 1);
    }
    const [evals, evecs] = jacobiEigenSymmetric(cov);
    const totVar = Math.max(evals.reduce((a, v) => a + Math.max(0, v), 0), 1e-9);
    const varExp = evals.slice(0, Math.min(3, p)).map((v) => roundN(100 * Math.max(0, v) / totVar, 2));
    const pcPts = Z.map((row) => [
      roundN(row.reduce((a, v, j) => a + v * evecs[j][0], 0), 3),
      roundN(row.reduce((a, v, j) => a + v * evecs[j][1], 0), 3),
    ]);
    const k = Math.max(2, Math.min(kClusters, n)), rng = createRng(seed);
    const centroids = rng.sampleIndices(n, k).map((idx) => Z[idx].slice());
    const assign = Array(n).fill(0);
    for (let it = 0; it < 25; it++) {
      let changed = false;
      for (let i = 0; i < n; i++) {
        let bestC = 0, bestD = Infinity;
        for (let c = 0; c < k; c++) {
          let d = 0;
          for (let j = 0; j < p; j++) d += Math.pow(Z[i][j] - centroids[c][j], 2);
          if (d < bestD) { bestD = d; bestC = c; }
        }
        if (bestC !== assign[i]) { assign[i] = bestC; changed = true; }
      }
      for (let c = 0; c < k; c++) {
        const mem = Z.filter((_, i) => assign[i] === c);
        if (mem.length) centroids[c] = Array.from({ length: p }, (_, j) => mem.reduce((a, m) => a + m[j], 0) / mem.length);
      }
      if (!changed) break;
    }
    const clusterProfiles = [];
    for (let c = 0; c < k; c++) {
      const mem = rows.filter((_, i) => assign[i] === c);
      if (!mem.length) continue;
      const prof = Object.fromEntries(featNames.map((fn, j) => [fn, roundN(mem.reduce((a, m) => a + m[j], 0) / mem.length, 2)]));
      const topFeat = Object.entries(prof).sort((a, b) => b[1] - a[1])[0][0];
      clusterProfiles.push({ cluster: c + 1, count: mem.length, top_marker: topFeat, means: prof });
    }
    return {
      n_samples: n, n_features: p, features: featNames, variance_explained_pct: varExp,
      points: pcPts.map((pt, i) => ({ id: i + 1, pc1: pt[0], pc2: pt[1], cluster: assign[i] + 1, label: i < trueLabels.length ? trueLabels[i] : `Sample_${i + 1}` })),
      cluster_profiles: clusterProfiles,
    };
  }

  function differentialExpressionVolcano(seed = 42) {
    const rng = createRng(seed);
    const spec = [
      ["TP53", 3.1, 0.7, "DNA Repair / Apoptosis"], ["MYC", -2.4, 0.6, "Cell Cycle"], ["EGFR", 2.8, 0.8, "RTK Signaling"],
      ["BRCA1", 1.9, 0.5, "DNA Repair / Apoptosis"], ["CDK2", 2.2, 0.6, "Cell Cycle"], ["VEGFA", 2.6, 0.7, "Angiogenesis"],
      ["CASP3", -2.1, 0.5, "DNA Repair / Apoptosis"], ["BAX", -1.8, 0.6, "DNA Repair / Apoptosis"], ["GAPDH", 0.08, 0.2, "Metabolism"],
      ["ACTB", -0.05, 0.2, "Cytoskeleton"], ["STAT3", 1.7, 0.55, "JAK-STAT Signaling"], ["KRAS", 2.1, 0.65, "RTK Signaling"],
      ["IL6", 3.3, 0.85, "Inflammation"], ["TNF", 2.5, 0.75, "Inflammation"], ["BCL2", 1.6, 0.5, "DNA Repair / Apoptosis"],
      ["LDHA", 2.0, 0.5, "Metabolism"], ["PTEN", -2.2, 0.6, "PI3K-AKT"], ["FOXO3", -1.6, 0.5, "PI3K-AKT"],
      ["E2F1", 1.95, 0.55, "Cell Cycle"], ["RPL13A", 0.12, 0.22, "Ribosome"], ["HIF1A", 2.3, 0.6, "Angiogenesis"],
      ["MMP9", 2.9, 0.7, "ECM Remodeling"], ["CDKN1A", -1.9, 0.5, "Cell Cycle"], ["ALB", -0.25, 0.3, "Metabolism"],
    ];
    const normCdf = (x) => 1 - 0.5 * erfcApprox(x / Math.SQRT2);
    const results = spec.map(([gene, trueFc, sd, pathway]) => {
      const ctrl = Array.from({ length: 6 }, () => rng.gauss(6, sd)), treat = Array.from({ length: 6 }, () => rng.gauss(6 + trueFc, sd));
      const m1 = ctrl.reduce((a, b) => a + b, 0) / 6, m2 = treat.reduce((a, b) => a + b, 0) / 6;
      const v1 = ctrl.reduce((a, x) => a + (x - m1) ** 2, 0) / 5, v2 = treat.reduce((a, x) => a + (x - m2) ** 2, 0) / 5;
      const se = Math.sqrt(Math.max(v1 / 6 + v2 / 6, 1e-6)), tStat = (m2 - m1) / se;
      const pVal = Math.max(1e-12, 2 * (1 - normCdf(Math.abs(tStat))));
      return { gene, pathway, log2_fc: roundN(m2 - m1, 3), p_value: pVal, neg_log10_p: roundN(-Math.log10(pVal), 2) };
    });
    results.sort((a, b) => a.p_value - b.p_value);
    const m = results.length, pwCounts = {};
    results.forEach((r, idx) => {
      const fdr = Math.min(1, r.p_value * m / (idx + 1));
      r.fdr = Number(fdr.toExponential(2)); r.p_value = Number(r.p_value.toExponential(2));
      r.status = fdr < 0.05 && r.log2_fc >= 1 ? "UP" : (fdr < 0.05 && r.log2_fc <= -1 ? "DOWN" : "NS");
      pwCounts[r.pathway] = pwCounts[r.pathway] || { total: 0, sig: 0 };
      pwCounts[r.pathway].total++;
      if (r.status !== "NS") pwCounts[r.pathway].sig++;
    });
    const pathways = Object.entries(pwCounts).map(([pw, v]) => ({ pathway: pw, sig_genes: v.sig, total_genes: v.total, ratio: roundN(v.sig / v.total, 2) })).sort((a, b) => (b.sig_genes - a.sig_genes) || (b.ratio - a.ratio));
    return { genes: results, pathways };
  }

  function clusterSequencesKmer(sequences, k = 4, minJaccard = 0.25) {
    const cleaned = sequences.map((it, i) => ({ name: it.name || `Seq_${i + 1}`, seq: (it.seq || "").trim().toUpperCase().replace(/[^A-Z]/g, "") })).filter((c) => c.seq);
    if (cleaned.length < 2) throw new Error("Provide at least 2 sequences for clustering.");
    k = Math.max(2, Math.min(k, Math.min(...cleaned.map((c) => c.seq.length))));
    const kmers = cleaned.map((c) => { const s = new Set(); for (let i = 0; i <= c.seq.length - k; i++) s.add(c.seq.slice(i, i + k)); return s; });
    const order = Array.from({ length: cleaned.length }, (_, i) => i).sort((a, b) => cleaned[b].seq.length - cleaned[a].seq.length);
    const clusters = [], assigned = new Set();
    for (const rep of order) {
      if (assigned.has(rep)) continue;
      assigned.add(rep);
      const members = [{ name: cleaned[rep].name, length: cleaned[rep].seq.length, jaccard: 1.0 }];
      for (const cand of order) {
        if (assigned.has(cand)) continue;
        let inter = 0;
        for (const x of kmers[rep]) if (kmers[cand].has(x)) inter++;
        const union = Math.max(kmers[rep].size + kmers[cand].size - inter, 1);
        const jac = inter / union;
        if (jac >= minJaccard) { assigned.add(cand); members.push({ name: cleaned[cand].name, length: cleaned[cand].seq.length, jaccard: roundN(jac, 3) }); }
      }
      clusters.push({ representative: cleaned[rep].name, size: members.length, members });
    }
    return { k, min_jaccard: minJaccard, num_clusters: clusters.length, clusters };
  }

  /* ---------------- 3D Structure, AF3, DMS, Pockets, Docking ---------------- */
  const vecSub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const norm = (a) => Math.sqrt(Math.max(dot(a, a), 1e-12));
  function dihedral(p0, p1, p2, p3) {
    const b0 = vecSub(p0, p1), b1 = vecSub(p2, p1), b2 = vecSub(p3, p2), b1l = norm(b1), b1u = b1.map((x) => x / b1l);
    const v = vecSub(b0, b1u.map((x) => dot(b0, b1u) * x)), w = vecSub(b2, b1u.map((x) => dot(b2, b1u) * x));
    return (Math.atan2(dot(cross(b1u, v), w), dot(v, w)) * 180) / Math.PI;
  }

  function predictSecondaryStructure(seq) {
    const s = seq.trim().toUpperCase().replace(/[^A-Z]/g, "");
    if (!s) throw new Error("Protein sequence cannot be empty.");
    const n = s.length, ss = [], pA = [], pB = [], pT = [], hydro = [], wheel = [], plddt = [];
    for (let i = 0; i < n; i++) {
      const seg = s.slice(Math.max(0, i - 2), Math.min(n, i + 3)).split("");
      const pa = seg.reduce((a, aa) => a + (CHOU_FASMAN[aa]?.[0] ?? 1), 0) / seg.length;
      const pb = seg.reduce((a, aa) => a + (CHOU_FASMAN[aa]?.[1] ?? 1), 0) / seg.length;
      const pt = seg.reduce((a, aa) => a + (CHOU_FASMAN[aa]?.[2] ?? 1), 0) / seg.length;
      pA.push(roundN(pa, 3)); pB.push(roundN(pb, 3)); pT.push(roundN(pt, 3));
      ss.push(pa > 1.05 && pa >= pb && pa >= pt ? "H" : (pb > 1.05 && pb > pa ? "E" : "C"));
      const hseg = s.slice(Math.max(0, i - 3), Math.min(n, i + 4)).split("");
      hydro.push(roundN(hseg.reduce((a, aa) => a + (KYTE_DOOLITTLE[aa] ?? 0), 0) / hseg.length, 3));
    }
    for (let i = 0; i < Math.min(n, 18); i++) {
      const rad = (i * 100 * Math.PI) / 180;
      wheel.push({ pos: i + 1, aa: s[i], x: roundN(Math.cos(rad), 3), y: roundN(Math.sin(rad), 3), hydropathy: KYTE_DOOLITTLE[s[i]] ?? 0 });
    }
    for (let i = 0; i < n; i++) {
      const base = ss[i] === "H" || ss[i] === "E" ? 88 : 64, tp = i < 4 || i >= n - 4 ? 14 : 0;
      plddt.push(roundN(Math.max(35, Math.min(97.5, base - tp + Math.max(-6, Math.min(8, hydro[i] * 1.8)))), 1));
    }
    const cnt = (c) => ss.filter((x) => x === c).length;
    return {
      sequence: s, length: n, ss_string: ss.join(""),
      helix_pct: roundN(100 * cnt("H") / n, 1), sheet_pct: roundN(100 * cnt("E") / n, 1), coil_pct: roundN(100 * cnt("C") / n, 1),
      p_alpha: pA, p_beta: pB, p_turn: pT, hydropathy: hydro, plddt, mean_plddt: roundN(plddt.reduce((a, b) => a + b, 0) / n, 1), helical_wheel: wheel,
    };
  }

  function placeAtom(p1, p2, p3, bondLen, bondAngDeg, dihDeg) {
    const bc = vecSub(p3, p2), bcl = norm(bc), bcu = bc.map((x) => x / bcl);
    const nv = cross(vecSub(p2, p1), bcu), nl = norm(nv), nu = nv.map((x) => x / nl), mu = cross(nu, bcu);
    const th = ((180 - bondAngDeg) * Math.PI) / 180, ph = (dihDeg * Math.PI) / 180;
    const dx = bondLen * Math.cos(th), dy = bondLen * Math.sin(th) * Math.cos(ph), dz = bondLen * Math.sin(th) * Math.sin(ph);
    return [p3[0] + dx * bcu[0] + dy * mu[0] + dz * nu[0], p3[1] + dx * bcu[1] + dy * mu[1] + dz * nu[1], p3[2] + dx * bcu[2] + dy * mu[2] + dz * nu[2]];
  }
  const padL = (s, w) => String(s).padStart(w, " ");
  const padR = (s, w) => String(s).padEnd(w, " ");
  function fmtPdbAtom(id, aname, res3, chain, resnum, pos, bfac, elem) {
    return `ATOM  ${padL(id, 5)}  ${padR(aname, 3)} ${padL(res3, 3)} ${chain}${padL(resnum, 4)}    ${padL(pos[0].toFixed(3), 8)}${padL(pos[1].toFixed(3), 8)}${padL(pos[2].toFixed(3), 8)}  1.00${padL(bfac.toFixed(2), 6)}           ${padL(elem, 2)}`;
  }

  function generatePdbFromSequence(seq, title = "Predicted 3D Fold", ssOverride = null, chainId = "A") {
    const s = seq.trim().toUpperCase().replace(/[^A-Z]/g, ""), pred = predictSecondaryStructure(s);
    const ss = ssOverride && ssOverride.length === s.length ? ssOverride : pred.ss_string, plddt = pred.plddt;
    const lines = [`HEADER    PREDICTED STRUCTURE - ${title.slice(0, 40)}`];
    let nPos = [0, 0, 0], caPos = [1.458, 0, 0], cPos = [2.009, 1.42, 0], atomId = 1, prevC = null, prevCa = null;
    for (let i = 0; i < s.length; i++) {
      const res3 = AA_1_TO_3[s[i]] || "ALA", bfac = plddt[i], sec = ss[i];
      let phi, psi;
      if (sec === "H") { phi = -57; psi = -47; }
      else if (sec === "E") { phi = -130; psi = 135; }
      else { phi = -75 + 35 * Math.sin(i * 0.9); psi = i % 3 === 0 ? 140 : -20 + 40 * Math.cos(i * 0.7); }
      if (i > 0 && prevCa && prevC) {
        nPos = placeAtom(prevCa, prevC, cPos, 1.329, 116.2, psi);
        caPos = placeAtom(prevC, cPos, nPos, 1.458, 121.7, 180);
        cPos = placeAtom(cPos, nPos, caPos, 1.525, 111.1, phi);
      }
      const oPos = placeAtom(nPos, caPos, cPos, 1.231, 120.8, psi + 180);
      for (const [an, el, pos] of [["N", "N", nPos], ["CA", "C", caPos], ["C", "C", cPos], ["O", "O", oPos]]) {
        lines.push(fmtPdbAtom(atomId++, an, res3, chainId, i + 1, pos, bfac, el));
      }
      prevCa = caPos; prevC = cPos;
    }
    lines.push("TER", "END");
    return lines.join("\n");
  }

  function generateBdnaPdb(bpSeq = "CGCGAATTCGCG") {
    const comp = { A: "T", T: "A", G: "C", C: "G" }, bname = { A: "DA", T: "DT", G: "DG", C: "DC" };
    const lines = ["HEADER    B-DNA DOUBLE HELIX (1BNA-LIKE)"], rise = 3.38, twist = (36 * Math.PI) / 180, rp = 9.2, rc1 = 5.4;
    let atomId = 1;
    for (let i = 0; i < bpSeq.length; i++) {
      const b = bpSeq[i], ang = i * twist, z = i * rise - (bpSeq.length * rise) / 2, rn = bname[b] || "DA";
      for (const [an, el, pos] of [
        ["P", "P", [rp * Math.cos(ang - 0.3), rp * Math.sin(ang - 0.3), z - 0.8]],
        ["O5'", "O", [rp * 0.92 * Math.cos(ang - 0.15), rp * 0.92 * Math.sin(ang - 0.15), z - 0.2]],
        ["C1'", "C", [rc1 * Math.cos(ang), rc1 * Math.sin(ang), z]],
        ["N1", "N", [2.1 * Math.cos(ang), 2.1 * Math.sin(ang), z]],
      ]) lines.push(fmtPdbAtom(atomId++, an, rn, "A", i + 1, pos, 92, el));
    }
    lines.push("TER");
    const rev = bpSeq.split("").reverse();
    for (let i = 0; i < rev.length; i++) {
      const b = rev[i], idx = bpSeq.length - 1 - i, ang = idx * twist + (140 * Math.PI) / 180, z = idx * rise - (bpSeq.length * rise) / 2, rn = bname[comp[b] || "T"] || "DT";
      for (const [an, el, pos] of [
        ["P", "P", [rp * Math.cos(ang + 0.3), rp * Math.sin(ang + 0.3), z + 0.8]],
        ["O5'", "O", [rp * 0.92 * Math.cos(ang + 0.15), rp * 0.92 * Math.sin(ang + 0.15), z + 0.2]],
        ["C1'", "C", [rc1 * Math.cos(ang), rc1 * Math.sin(ang), z]],
        ["N1", "N", [2.1 * Math.cos(ang), 2.1 * Math.sin(ang), z]],
      ]) lines.push(fmtPdbAtom(atomId++, an, rn, "B", i + 1, pos, 92, el));
    }
    lines.push("TER", "END");
    return lines.join("\n");
  }

  let _samplesCache = null;
  function getSampleStructures() {
    if (_samplesCache) return _samplesCache;
    const insA = generatePdbFromSequence("GIVEQCCTSICSLYQLENYCN", "Insulin Chain A", "CCHHHHHHCCCCCHHHHHHCC", "A").replace(/\nEND$/, "");
    const insB = generatePdbFromSequence("FVNQHLCGSHLVEALYLVCGERGFFYTPKT", "Insulin Chain B", "CCCCCCCHHHHHHHHHHHCCCCCCCCCCCC", "B");
    const shiftedB = [];
    for (let line of insB.split("\n")) {
      if (line.startsWith("ATOM")) {
        const x = parseFloat(line.slice(30, 38)) + 10, y = parseFloat(line.slice(38, 46)) + 6, z = parseFloat(line.slice(46, 54)) + 4;
        line = line.slice(0, 30) + padL(x.toFixed(3), 8) + padL(y.toFixed(3), 8) + padL(z.toFixed(3), 8) + line.slice(54);
      }
      if (!line.startsWith("HEADER")) shiftedB.push(line);
    }
    _samplesCache = {
      "1UBQ_AF": { id: "1UBQ_AF", name: "Ubiquitin (AlphaFold-style Beta-Grasp Fold, 76 aa)", source: "Built-in Sample (AlphaFold pLDDT annotated)", pdb: generatePdbFromSequence("MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG", "UBIQUITIN BETA-GRASP", "CCEEEEEEECCEEEEEECCCHHHHHHHHHHHHCCCCCCCEEEEEEEECCCCCCCCEEEEEEECCCCCEEEEEEECCCC", "A") },
      "1L2Y_TC": { id: "1L2Y_TC", name: "Trp-Cage Miniprotein (1L2Y-style, 20 aa)", source: "Built-in Sample", pdb: generatePdbFromSequence("NLYIQWLKDGGPSSGRPPPS", "TRP-CAGE MINIPROTEIN", "CCHHHHHHHHCCCCCCCCCC", "A") },
      "TIM_BARREL": { id: "TIM_BARREL", name: "Alpha/Beta Rossmann/TIM Fold Motif (63 aa)", source: "Built-in Sample", pdb: generatePdbFromSequence("MKLAVIGAGAVGSVLAHLQAKGFEVTVVDLNDKALAEAVKNAGITIVSGGKGDVLGAIKALKE", "ALPHA-BETA TIM MOTIF", "CCEEEEECCHHHHHHHHHHCCCCEEEEECCHHHHHHHHHHCCCEEEEECCCHHHHHHHHHHCC", "A") },
      "INSULIN_AB": { id: "INSULIN_AB", name: "Human Insulin Heterodimer (Chains A & B)", source: "Built-in Sample", pdb: insA + "\n" + shiftedB.join("\n") },
      "1BNA_DNA": { id: "1BNA_DNA", name: "B-DNA Double Helix (Dickerson Dodecamer 1BNA-like)", source: "Built-in Sample", pdb: generateBdnaPdb("CGCGAATTCGCG") },
    };
    return _samplesCache;
  }

  function parsePdbStructure(pdbText) {
    const atoms = [], helices = [], sheets = [];
    for (const line of pdbText.split(/\r?\n/)) {
      const rec = line.slice(0, 6).trim();
      if (rec === "HELIX" && line.length >= 38) {
        const st = parseInt(line.slice(21, 25), 10), en = parseInt(line.slice(33, 37), 10);
        if (!Number.isNaN(st) && !Number.isNaN(en)) helices.push([line[19].trim() || "A", st, en]);
      } else if (rec === "SHEET" && line.length >= 38) {
        const st = parseInt(line.slice(22, 26), 10), en = parseInt(line.slice(33, 37), 10);
        if (!Number.isNaN(st) && !Number.isNaN(en)) sheets.push([line[21].trim() || "A", st, en]);
      } else if ((rec === "ATOM" || rec === "HETATM") && line.length >= 54) {
        const serial = parseInt(line.slice(6, 11), 10), name = line.slice(12, 16).trim(), resname = line.slice(17, 20).trim();
        const chain = (line[21] || "A").trim() || "A", resseq = parseInt(line.slice(22, 26), 10);
        const x = parseFloat(line.slice(30, 38)), y = parseFloat(line.slice(38, 46)), z = parseFloat(line.slice(46, 54));
        if (Number.isNaN(x) || Number.isNaN(y) || Number.isNaN(z) || Number.isNaN(resseq)) continue;
        const bfac = line.length >= 66 && line.slice(60, 66).trim() ? parseFloat(line.slice(60, 66)) : 75.0;
        const elem = (line.length >= 78 && line.slice(76, 78).trim()) ? line.slice(76, 78).trim() : (name[0] || "C");
        atoms.push({
          serial: Number.isNaN(serial) ? atoms.length + 1 : serial, name, resname, aa: AA_3_TO_1[resname] || (resname[0] || "X"),
          chain, resseq, x: roundN(x, 3), y: roundN(y, 3), z: roundN(z, 3),
          bfactor: roundN(Number.isNaN(bfac) ? 75 : bfac, 2), elem: elem.toUpperCase(), is_het: rec === "HETATM",
        });
      }
    }
    if (!atoms.length) throw new Error("No valid ATOM/HETATM records found in PDB input.");
    const resMap = new Map();
    atoms.forEach((a, idx) => {
      const k = `${a.chain}:${a.resseq}`;
      if (!resMap.has(k)) resMap.set(k, { chain: a.chain, resseq: a.resseq, resname: a.resname, aa: a.aa, bfactor: a.bfactor, atoms: {}, atom_indices: [], ss: "C" });
      const r = resMap.get(k);
      r.atoms[a.name] = [a.x, a.y, a.z];
      r.atom_indices.push(idx);
    });
    const residues = [...resMap.values()];
    for (const r of residues) {
      for (const [hc, hs, he] of helices) if (r.chain === hc && hs <= r.resseq && r.resseq <= he) r.ss = "H";
      for (const [sc, ssS, ssE] of sheets) if (r.chain === sc && ssS <= r.resseq && r.resseq <= ssE) r.ss = "E";
    }
    const rama = [];
    for (let i = 0; i < residues.length; i++) {
      const r = residues[i];
      let phi = null, psi = null;
      if (i > 0 && residues[i - 1].chain === r.chain) {
        const pc = residues[i - 1].atoms.C, np = r.atoms.N, ca = r.atoms.CA, cp = r.atoms.C;
        if (pc && np && ca && cp) phi = roundN(dihedral(pc, np, ca, cp), 1);
      }
      if (i + 1 < residues.length && residues[i + 1].chain === r.chain) {
        const np = r.atoms.N, ca = r.atoms.CA, cp = r.atoms.C, nn = residues[i + 1].atoms.N;
        if (np && ca && cp && nn) psi = roundN(dihedral(np, ca, cp, nn), 1);
      }
      if (!helices.length && !sheets.length && phi !== null && psi !== null) {
        if (phi >= -100 && phi <= -30 && psi >= -75 && psi <= -15) r.ss = "H";
        else if (phi >= -165 && phi <= -85 && psi >= 90 && psi <= 170) r.ss = "E";
      }
      if (phi !== null && psi !== null) rama.push({ chain: r.chain, resseq: r.resseq, resname: r.resname, aa: r.aa, phi, psi, ss: r.ss });
    }
    const backbone = [];
    for (const r of residues) {
      const pt = r.atoms.CA || r.atoms["C1'"] || r.atoms.P;
      if (pt) backbone.push({ chain: r.chain, resseq: r.resseq, resname: r.resname, aa: r.aa, x: pt[0], y: pt[1], z: pt[2], bfactor: r.bfactor, ss: r.ss });
    }
    const bbSub = backbone.slice(0, 120);
    const contactMap = bbSub.map((p1) => bbSub.map((p2) => roundN(Math.hypot(p1.x - p2.x, p1.y - p2.y, p1.z - p2.z), 2)));
    const bonds = [];
    if (atoms.length <= 1500) {
      for (const r of residues) {
        const idxs = r.atom_indices;
        for (let ii = 0; ii < idxs.length; ii++) for (let jj = ii + 1; jj < idxs.length; jj++) {
          const a1 = atoms[idxs[ii]], a2 = atoms[idxs[jj]];
          if ((a1.x - a2.x) ** 2 + (a1.y - a2.y) ** 2 + (a1.z - a2.z) ** 2 <= 3.61) bonds.push([idxs[ii], idxs[jj]]);
        }
      }
      for (let i = 0; i < residues.length - 1; i++) {
        const r1 = residues[i], r2 = residues[i + 1];
        if (r1.chain !== r2.chain) continue;
        const cIdx = r1.atom_indices.find((idx) => atoms[idx].name === "C");
        const nIdx = r2.atom_indices.find((idx) => atoms[idx].name === "N");
        if (cIdx !== undefined && nIdx !== undefined) {
          const a1 = atoms[cIdx], a2 = atoms[nIdx];
          if ((a1.x - a2.x) ** 2 + (a1.y - a2.y) ** 2 + (a1.z - a2.z) ** 2 <= 4.0) bonds.push([cIdx, nIdx]);
        }
      }
    }
    const chains = Array.from(new Set(atoms.map((a) => a.chain))).sort();
    const chainSeqs = Object.fromEntries(chains.map((ch) => [ch, residues.filter((r) => r.chain === ch).map((r) => r.aa).join("")]));
    return {
      atom_count: atoms.length, residue_count: residues.length, chains, chain_sequences: chainSeqs,
      atoms, bonds, backbone, ramachandran: rama, contact_map: contactMap,
      plddt_mean: roundN(residues.reduce((a, r) => a + r.bfactor, 0) / Math.max(residues.length, 1), 2), pdb_text: pdbText,
    };
  }

  async function fetchRcsbPdb(pdbId) {
    const pid = pdbId.trim().toUpperCase(), samples = getSampleStructures();
    if (samples[pid]) {
      const p = parsePdbStructure(samples[pid].pdb);
      p.source = samples[pid].source; p.title = samples[pid].name; return p;
    }
    if (typeof fetch === "function") {
      try {
        const resp = await fetch(`https://files.rcsb.org/download/${pid}.pdb`);
        if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
        const text = await resp.text();
        const p = parsePdbStructure(text);
        p.source = `RCSB PDB Live (${pid})`; p.title = `RCSB PDB ${pid}`; return p;
      } catch (e) {
        throw new Error(`Could not fetch RCSB PDB '${pid}' (${e.message}). Try a built-in sample ID (1UBQ_AF, 1L2Y_TC, TIM_BARREL, INSULIN_AB, 1BNA_DNA) or upload a PDB file.`);
      }
    }
    throw new Error(`Unknown offline sample '${pid}'.`);
  }

  async function fetchAlphafoldDb(uniprotId) {
    const uid = uniprotId.trim().toUpperCase();
    if (typeof fetch === "function") {
      try {
        const resp = await fetch(`https://alphafold.ebi.ac.uk/api/prediction/${uid}`);
        if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
        const meta = await resp.json();
        if (!Array.isArray(meta) || !meta.length) throw new Error(`No AlphaFold prediction found for ${uid}`);
        const entry = meta[0];
        const pdbResp = await fetch(entry.pdbUrl);
        const pdbText = await pdbResp.text();
        const parsed = parsePdbStructure(pdbText);
        let paeMatrix = null;
        if (entry.paeDocUrl) {
          try {
            const paeResp = await fetch(entry.paeDocUrl);
            const paeRaw = await paeResp.json();
            if (Array.isArray(paeRaw) && paeRaw[0] && paeRaw[0].predicted_aligned_error) {
              const mat = paeRaw[0].predicted_aligned_error, step = Math.max(1, Math.floor(mat.length / 80));
              paeMatrix = mat.filter((_, i) => i % step === 0).map((row) => row.filter((_, j) => j % step === 0));
            }
          } catch (_) { paeMatrix = null; }
        }
        parsed.source = `AlphaFold DB Live (${uid})`; parsed.title = entry.uniprotDescription || uid; parsed.pae_matrix = paeMatrix;
        return parsed;
      } catch (e) {
        throw new Error(`AlphaFold DB lookup failed for '${uid}' (${e.message}). In offline mode, use Predict 3D + pLDDT or Insulin A/B Complex.`);
      }
    }
    throw new Error("Offline environment cannot query AlphaFold DB.");
  }

  function foldLocal(sequence) {
    const s = sequence.trim().toUpperCase().replace(/[^A-Z]/g, "");
    if (s.length < 5) throw new Error("Protein sequence must be at least 5 amino acids.");
    const pred = predictSecondaryStructure(s);
    const pdbText = generatePdbFromSequence(s, "HelixForge Local Fold");
    const parsed = parsePdbStructure(pdbText);
    const nBb = Math.min(parsed.backbone.length, 80), step = Math.max(1, Math.floor(s.length / Math.max(nBb, 1))), pae = [];
    for (let i = 0; i < s.length && pae.length < nBb; i += step) {
      const row = [];
      for (let j = 0; j < s.length && row.length < nBb; j += step) {
        const d = Math.abs(i - j);
        row.push(d < 5 ? 1.2 : ((pred.ss_string[i] === "H" || pred.ss_string[i] === "E") && (pred.ss_string[j] === "H" || pred.ss_string[j] === "E") && d < 25 ? roundN(3.5 + 0.15 * d, 1) : roundN(Math.min(28, 6 + 0.35 * d), 1)));
      }
      pae.push(row);
    }
    parsed.prediction_mode = "Local NeRF + Chou-Fasman 3D Predictor (Standalone)";
    parsed.secondary_structure = pred;
    parsed.pae_matrix = pae;
    return parsed;
  }

  function kabschAlignStructures(pdb1Text, pdb2Text) {
    const p1 = parsePdbStructure(pdb1Text), p2 = parsePdbStructure(pdb2Text);
    const bb1 = p1.backbone, bb2 = p2.backbone, L = Math.min(bb1.length, bb2.length);
    if (L < 3) throw new Error("Need at least 3 aligned backbone residues in each structure.");
    const pts1 = bb1.slice(0, L).map((b) => [b.x, b.y, b.z]), pts2 = bb2.slice(0, L).map((b) => [b.x, b.y, b.z]);
    const c1 = [0, 1, 2].map((k) => pts1.reduce((a, p) => a + p[k], 0) / L);
    const c2 = [0, 1, 2].map((k) => pts2.reduce((a, p) => a + p[k], 0) / L);
    const P = pts1.map((p) => [p[0] - c1[0], p[1] - c1[1], p[2] - c1[2]]), Q = pts2.map((p) => [p[0] - c2[0], p[1] - c2[1], p[2] - c2[2]]);
    const S = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (let i = 0; i < L; i++) for (let r = 0; r < 3; r++) for (let c = 0; c < 3; c++) S[r][c] += Q[i][r] * P[i][c];
    const [[Sxx, Sxy, Sxz], [Syx, Syy, Syz], [Szx, Szy, Szz]] = S;
    const N = [
      [Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx],
      [Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz],
      [Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy],
      [Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz],
    ];
    const [, vecs] = jacobiEigenSymmetric(N), [w, x, y, z] = [0, 1, 2, 3].map((r) => vecs[r][0]);
    const R = [[1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)], [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)], [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]];
    const d0 = Math.max(0.5, 1.24 * Math.cbrt(Math.max(L, 16) - 15) - 1.8), disp = [];
    let sqSum = 0, tmSum = 0;
    for (let i = 0; i < L; i++) {
      const [qx, qy, qz] = Q[i];
      const rx = R[0][0] * qx + R[0][1] * qy + R[0][2] * qz + c1[0], ry = R[1][0] * qx + R[1][1] * qy + R[1][2] * qz + c1[1], rz = R[2][0] * qx + R[2][1] * qy + R[2][2] * qz + c1[2];
      const d = Math.hypot(rx - pts1[i][0], ry - pts1[i][1], rz - pts1[i][2]);
      sqSum += d * d; tmSum += 1 / (1 + Math.pow(d / d0, 2));
      disp.push({ pos: i + 1, res1: `${bb1[i].aa}${bb1[i].resseq}`, res2: `${bb2[i].aa}${bb2[i].resseq}`, ca_distance: roundN(d, 3) });
    }
    return { aligned_residues: L, rmsd_angstrom: roundN(Math.sqrt(sqSum / L), 3), tm_score: roundN(tmSum / L, 4), rotation_matrix: R.map((row) => row.map((v) => roundN(v, 4))), per_residue_displacement: disp };
  }

  function findBindingPockets(pdbText, gridStep = 2.4) {
    const atoms = parsePdbStructure(pdbText).atoms;
    if (atoms.length < 12) throw new Error("Structure too small for cavity detection.");
    const xs = atoms.map((a) => a.x), ys = atoms.map((a) => a.y), zs = atoms.map((a) => a.z);
    const minX = Math.min(...xs) - 2, maxX = Math.max(...xs) + 2, minY = Math.min(...ys) - 2, maxY = Math.max(...ys) + 2, minZ = Math.min(...zs) - 2, maxZ = Math.max(...zs) + 2;
    const step = Math.max(gridStep, Math.max(maxX - minX, maxY - minY, maxZ - minZ) / 18);
    const cavityPts = [], hydro = ["ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "PRO"];
    for (let x = minX; x <= maxX; x += step) for (let y = minY; y <= maxY; y += step) for (let z = minZ; z <= maxZ; z += step) {
      let minD2 = 1e9, clashed = false;
      const near = [], oct = new Set();
      for (const a of atoms) {
        const dx = x - a.x, dy = y - a.y, dz = z - a.z, d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < minD2) minD2 = d2;
        if (d2 < 9.0) { clashed = true; break; }
        if (d2 <= 56.25) { near.push(a); oct.add((dx >= 0 ? 4 : 0) + (dy >= 0 ? 2 : 0) + (dz >= 0 ? 1 : 0)); }
      }
      if (!clashed && minD2 >= 9.0 && near.length >= 6 && oct.size >= 5) cavityPts.push([x, y, z, near]);
    }
    const visited = Array(cavityPts.length).fill(false), pockets = [], clR2 = Math.pow(step * 1.9, 2);
    for (let i = 0; i < cavityPts.length; i++) {
      if (visited[i]) continue;
      const q = [i], comp = [];
      visited[i] = true;
      while (q.length) {
        const cur = q.pop();
        comp.push(cavityPts[cur]);
        const [cx, cy, cz] = cavityPts[cur];
        for (let j = 0; j < cavityPts.length; j++) if (!visited[j]) {
          const [jx, jy, jz] = cavityPts[j];
          if ((cx - jx) ** 2 + (cy - jy) ** 2 + (cz - jz) ** 2 <= clR2) { visited[j] = true; q.push(j); }
        }
      }
      if (comp.length < 2) continue;
      const cx = comp.reduce((a, p) => a + p[0], 0) / comp.length, cy = comp.reduce((a, p) => a + p[1], 0) / comp.length, cz = comp.reduce((a, p) => a + p[2], 0) / comp.length;
      const lining = Array.from(new Set(comp.flatMap((p) => p[3].map((a) => `${a.chain}:${a.resname}${a.resseq}`)))).sort();
      const hydroFrac = lining.filter((r) => hydro.some((h) => r.includes(h))).length / Math.max(lining.length, 1);
      const vol = comp.length * Math.pow(step, 3);
      pockets.push({ pocket_id: 0, centroid: [roundN(cx, 2), roundN(cy, 2), roundN(cz, 2)], volume_a3: roundN(vol, 1), grid_points: comp.length, hydrophobic_ratio: roundN(hydroFrac, 2), druggability_score: Math.min(0.99, roundN(0.35 + 0.4 * hydroFrac + 0.25 * Math.min(1, vol / 450), 3)), lining_residues: lining.slice(0, 16) });
    }
    pockets.sort((a, b) => b.volume_a3 - a.volume_a3);
    pockets.forEach((pk, idx) => { pk.pocket_id = idx + 1; });
    return { total_pockets: pockets.length, pockets: pockets.slice(0, 8) };
  }

  function computeAf3ComplexMetrics(pdbText) {
    const parsed = parsePdbStructure(pdbText), bb = parsed.backbone, chains = parsed.chains;
    if (!bb.length) throw new Error("No backbone atoms found.");
    const meanPlddt = bb.reduce((a, r) => a + r.bfactor, 0) / bb.length;
    const ptm = Math.max(0.15, Math.min(0.97, (meanPlddt / 100) * 0.94)), k = chains.length;
    const pairIptm = Array.from({ length: k }, () => Array(k).fill(0)), iface = [];
    for (let ci = 0; ci < k; ci++) {
      const r1 = bb.filter((r) => r.chain === chains[ci]);
      for (let cj = ci; cj < k; cj++) {
        if (ci === cj) pairIptm[ci][cj] = roundN(Math.min(0.98, r1.reduce((a, r) => a + r.bfactor, 0) / Math.max(r1.length, 1) / 100), 3);
        else {
          const r2 = bb.filter((r) => r.chain === chains[cj]), contacts = [];
          for (const a of r1) for (const b of r2) {
            const d = Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);
            if (d <= 10) contacts.push([a, b, d]);
          }
          const sc = contacts.length ? Math.max(0.1, Math.min(0.96, (contacts.reduce((acc, [a, b]) => acc + (a.bfactor + b.bfactor) * 0.5, 0) / contacts.length / 100) * (0.65 + 0.35 * Math.min(1, contacts.length / 15)))) : 0.12;
          pairIptm[ci][cj] = pairIptm[cj][ci] = roundN(sc, 3);
          contacts.slice(0, 25).forEach(([a, b, d]) => iface.push({ chain1: chains[ci], res1: `${a.aa}${a.resseq}`, chain2: chains[cj], res2: `${b.aa}${b.resseq}`, distance_a: roundN(d, 2) }));
        }
      }
    }
    const off = [];
    for (let i = 0; i < k; i++) for (let j = i + 1; j < k; j++) off.push(pairIptm[i][j]);
    const gIptm = off.length ? roundN(off.reduce((a, b) => a + b, 0) / off.length, 3) : null;
    return { chains, residue_count: bb.length, mean_plddt: roundN(meanPlddt, 2), ptm: roundN(ptm, 3), iptm: gIptm, ranking_score: roundN(0.8 * (gIptm !== null ? gIptm : ptm) + 0.2 * ptm, 3), pairwise_iptm: pairIptm, interface_contacts: iface };
  }

  function deepMutationalScan(sequence) {
    const seq = sequence.trim().toUpperCase().replace(/[^A-Z]/g, "").slice(0, 100);
    if (seq.length < 5) throw new Error("Protein sequence must be at least 5 amino acids.");
    const ssStr = predictSecondaryStructure(seq).ss_string, aas = BLOSUM62_ORDER.split(""), matrix = [], top = [];
    for (const aaMut of aas) {
      const row = [];
      for (let idx = 0; idx < seq.length; idx++) {
        const wt = seq[idx];
        if (wt === aaMut) { row.push(0); continue; }
        const blos = BLOSUM62[wt + aaMut] ?? -4, subPen = Math.max(0, Math.min(1, (4 - blos) / 10));
        const ss = ssStr[idx], ssIdx = ss === "H" ? 0 : (ss === "E" ? 1 : 2);
        const cfWt = CHOU_FASMAN[wt] || [1, 1, 1], cfMut = CHOU_FASMAN[aaMut] || [1, 1, 1];
        const ssPen = Math.max(0, Math.min(0.35, (cfWt[ssIdx] - cfMut[ssIdx]) * 0.35));
        const kdShift = Math.abs((KYTE_DOOLITTLE[wt] ?? 0) - (KYTE_DOOLITTLE[aaMut] ?? 0)) / 9;
        const score = roundN(Math.max(0.02, Math.min(0.99, 0.55 * subPen + 0.25 * kdShift + 0.2 * (ssPen / 0.35))), 3);
        row.push(score);
        if (score >= 0.72) top.push({ variant: `${wt}${idx + 1}${aaMut}`, pos: idx + 1, ss, pathogenicity: score, classification: score >= 0.65 ? "Likely Pathogenic" : "Ambiguous" });
      }
      matrix.push(row);
    }
    top.sort((a, b) => b.pathogenicity - a.pathogenicity);
    return { sequence: seq, amino_acids: aas, secondary_structure: ssStr, matrix, top_pathogenic_variants: top.slice(0, 25) };
  }

  function scoreLigandDocking(pdbText, ligandSmiles = "CC(=O)OC1=CC=CC=C1C(=O)O") {
    const pkRes = findBindingPockets(pdbText), atoms = parsePdbStructure(pdbText).atoms;
    let pocket;
    if (pkRes.pockets.length) pocket = pkRes.pockets[0];
    else pocket = { pocket_id: 1, centroid: [roundN(atoms.reduce((a, x) => a + x.x, 0) / atoms.length, 2), roundN(atoms.reduce((a, x) => a + x.y, 0) / atoms.length, 2), roundN(atoms.reduce((a, x) => a + x.z, 0) / atoms.length, 2)], volume_a3: 0, druggability_score: 0.4, lining_residues: [] };
    const [cx, cy, cz] = pocket.centroid;
    let hbond = 0, hydro = 0, clashes = 0, lj = 0;
    for (const a of atoms) {
      const d = Math.hypot(a.x - cx, a.y - cy, a.z - cz);
      if (d < 2.2) clashes++;
      else if (d >= 2.4 && d <= 5.8) {
        const ratio = 3.6 / d;
        lj += 0.25 * (Math.pow(ratio, 12) - 2 * Math.pow(ratio, 6));
        if ((a.elem === "N" || a.elem === "O" || a.elem === "S") && (ligandSmiles.includes("N") || ligandSmiles.includes("O"))) hbond++;
        else if (a.elem === "C") hydro++;
      }
    }
    const dg = Math.max(-13.5, Math.min(-1.2, lj * 0.2 - 0.45 * Math.min(hbond, 8) - 0.18 * Math.min(hydro, 18) + 2.5 * clashes - 2.2));
    return { ligand_smiles: ligandSmiles, target_pocket: pocket, estimated_affinity_kcal_mol: roundN(dg, 2), estimated_kd_um: roundN(Math.exp(dg / 0.592) * 1e6, 3), hbond_partners: hbond, hydrophobic_contacts: hydro, steric_clashes: clashes };
  }

  /* ---------------- Protein Design & MD ---------------- */
  function inverseFoldingDesign(targetSs = "CCHHHHHHHHHCCCCEEEEECCCCEEEEECCCC", steps = 1000, seed = 42) {
    const ss = targetSs.trim().toUpperCase().replace(/[^HEC]/g, "");
    if (ss.length < 6) throw new Error("Target secondary structure must be at least 6 residues (H/E/C).");
    const rng = createRng(seed), L = ss.length, aas = BLOSUM62_ORDER.split(""), seq = Array.from({ length: L }, () => rng.choice(aas));
    const scoreSeq = (s) => {
      let tot = 0, netQ = 0;
      for (let i = 0; i < s.length; i++) {
        const aa = s[i], [pa, pb, pt] = CHOU_FASMAN[aa], sec = ss[i], kd = KYTE_DOOLITTLE[aa];
        tot += sec === "H" ? 2.2 * (pa - 1) - (aa === "P" ? 1.5 : 0) : (sec === "E" ? 2.2 * (pb - 1) : 1.6 * (pt - 1));
        if (sec === "E" && i % 2 === 0) tot += 0.35 * kd;
        else if (sec === "H" && (i % 4 === 0 || i % 4 === 3)) tot += 0.3 * kd;
        else if (sec === "C") tot -= 0.25 * Math.max(0, kd);
        if (aa === "K" || aa === "R") netQ++; else if (aa === "D" || aa === "E") netQ--;
        if (i > 0 && s[i] === s[i - 1]) tot -= 0.6;
      }
      return tot - 0.15 * Math.abs(netQ);
    };
    let curS = scoreSeq(seq), bestSeq = seq.slice(), bestS = curS;
    const trace = [], sampleEvery = Math.max(1, Math.floor(steps / 50));
    for (let st = 0; st < steps; st++) {
      const T = 1.5 * Math.pow(0.03 / 1.5, st / Math.max(steps - 1, 1)), pos = rng.randrange(L), old = seq[pos], nw = rng.choice(aas);
      if (nw !== old) {
        seq[pos] = nw;
        const newS = scoreSeq(seq), dS = newS - curS;
        if (dS >= 0 || rng.random() < Math.exp(dS / Math.max(T, 1e-6))) {
          curS = newS;
          if (curS > bestS) { bestS = curS; bestSeq = seq.slice(); }
        } else seq[pos] = old;
      }
      if (st % sampleEvery === 0 || st === steps - 1) trace.push({ step: st, score: roundN(curS, 3), best_score: roundN(bestS, 3) });
    }
    let ssMatch = 0;
    bestSeq.forEach((aa, i) => {
      const [pa, pb, pt] = CHOU_FASMAN[aa];
      const pred = pa > pb && pa > pt && pa > 1 ? "H" : (pb > pa && pb > pt && pb > 1 ? "E" : "C");
      if (pred === ss[i]) ssMatch++;
    });
    return { target_ss: ss, designed_sequence: bestSeq.join(""), length: L, design_score: roundN(bestS, 3), ss_compatibility_pct: roundN(100 * ssMatch / L, 1), trace };
  }

  function simulateVerletMd(nParticles = 16, temperature = 1.0, steps = 200, seed = 42) {
    const N = Math.max(6, Math.min(nParticles, 32)), stMax = Math.max(40, Math.min(steps, 400)), rng = createRng(seed), box = 14, dt = 0.012;
    const pos = Array.from({ length: N }, (_, i) => [3 + (i % 6) * 1.3, 4 + Math.floor(i / 6) * 1.4]);
    let vel = Array.from({ length: N }, () => [rng.gauss(0, Math.sqrt(temperature)), rng.gauss(0, Math.sqrt(temperature))]);
    const vxm = vel.reduce((a, v) => a + v[0], 0) / N, vym = vel.reduce((a, v) => a + v[1], 0) / N;
    vel = vel.map((v) => [v[0] - vxm, v[1] - vym]);
    function forcesAndPe(coords) {
      const f = Array.from({ length: N }, () => [0, 0]);
      let pe = 0;
      for (let i = 0; i < N - 1; i++) {
        const dx = coords[i + 1][0] - coords[i][0], dy = coords[i + 1][1] - coords[i][1], r = Math.max(0.2, Math.hypot(dx, dy));
        pe += 20 * Math.pow(r - 1.25, 2);
        const fmag = 40 * (r - 1.25) / r, fx = fmag * dx, fy = fmag * dy;
        f[i][0] += fx; f[i][1] += fy; f[i + 1][0] -= fx; f[i + 1][1] -= fy;
      }
      for (let i = 0; i < N; i++) for (let j = i + 2; j < N; j++) {
        const dx = coords[i][0] - coords[j][0], dy = coords[i][1] - coords[j][1], r2 = Math.max(0.64, dx * dx + dy * dy);
        if (r2 < 9) {
          const inv2 = 1 / r2, inv6 = inv2 * inv2 * inv2, inv12 = inv6 * inv6;
          pe += 4 * (inv12 - inv6);
          const fScal = Math.max(-80, Math.min(80, 24 * (2 * inv12 - inv6) * inv2));
          f[i][0] += fScal * dx; f[i][1] += fScal * dy; f[j][0] -= fScal * dx; f[j][1] -= fScal * dy;
        }
      }
      for (let i = 0; i < N; i++) for (const d of [0, 1]) {
        if (coords[i][d] < 1) { pe += 20 * Math.pow(1 - coords[i][d], 2); f[i][d] += 40 * (1 - coords[i][d]); }
        else if (coords[i][d] > box - 1) { pe += 20 * Math.pow(coords[i][d] - (box - 1), 2); f[i][d] -= 40 * (coords[i][d] - (box - 1)); }
      }
      return [f, pe];
    }
    let [fCur, peCur] = forcesAndPe(pos);
    const trace = [], sampleEvery = Math.max(1, Math.floor(stMax / 60));
    for (let st = 0; st < stMax; st++) {
      for (let i = 0; i < N; i++) { pos[i][0] += vel[i][0] * dt + 0.5 * fCur[i][0] * dt * dt; pos[i][1] += vel[i][1] * dt + 0.5 * fCur[i][1] * dt * dt; }
      const [fNew, peNew] = forcesAndPe(pos);
      peCur = peNew;
      let ke = 0;
      for (let i = 0; i < N; i++) {
        vel[i][0] += 0.5 * (fCur[i][0] + fNew[i][0]) * dt; vel[i][1] += 0.5 * (fCur[i][1] + fNew[i][1]) * dt;
        ke += 0.5 * (vel[i][0] ** 2 + vel[i][1] ** 2);
      }
      fCur = fNew;
      if (st % sampleEvery === 0 || st === stMax - 1) trace.push({ step: st, kinetic: roundN(ke, 2), potential: roundN(peCur, 2), total: roundN(ke + peCur, 2) });
    }
    return { n_particles: N, box_size: box, steps: stMax, final_positions: pos.map((p) => [roundN(p[0], 3), roundN(p[1], 3)]), energy_trace: trace };
  }

  /* ---------------- Systems Biology (FBA & RK4 ODE) ---------------- */
  function solveFbaCentralCarbon(glucoseMax = 10, oxygenMax = 20) {
    const gMax = Math.max(0, Math.min(glucoseMax, 50)), oMax = Math.max(0, Math.min(oxygenMax, 100));
    const v0 = gMax, v2 = Math.min(2 * v0, oMax / 3), v1 = Math.max(0, 2 * v0 - v2), v3 = v2, v4 = 3 * v2, atp = 2 * v0 + v3 + 5 * v4, co2 = v2 + 2 * v3;
    const reactions = [
      { id: "R_GLC_GLY", name: "Glycolysis (GLC -> 2 PYR + 2 ATP + 2 NADH)", flux: roundN(v0, 3), upper_bound: gMax },
      { id: "R_FERM", name: "Fermentation (PYR + NADH -> Lactate/Ethanol)", flux: roundN(v1, 3), upper_bound: 100 },
      { id: "R_PDH", name: "Pyruvate Dehydrogenase (PYR -> AcCoA + NADH + CO2)", flux: roundN(v2, 3), upper_bound: 100 },
      { id: "R_TCA", name: "TCA Cycle (AcCoA -> 4 NADH + ATP + 2 CO2)", flux: roundN(v3, 3), upper_bound: 100 },
      { id: "R_OXPHOS", name: "Oxidative Phosphorylation (2 NADH + O2 -> 5 ATP)", flux: roundN(v4, 3), upper_bound: oMax },
      { id: "R_ATPM", name: "Biomass / ATP Synthesis Objective", flux: roundN(atp, 3), upper_bound: 1000 },
    ];
    const regime = v1 < 1e-4 ? "Fully Aerobic Respiration" : (v4 < 1e-4 ? "Anaerobic Fermentation (Pasteur Shift)" : "Mixed Respiro-Fermentative (Overflow Metabolism)");
    return { glucose_uptake: roundN(v0, 3), oxygen_consumed: roundN(v4, 3), atp_flux: roundN(atp, 3), atp_per_glucose: roundN(atp / Math.max(v0, 1e-6), 2), co2_flux: roundN(co2, 3), lactate_secretion: roundN(v1, 3), regime, reactions };
  }

  function simulateOdeRk4(model = "repressilator", tMax = 40, params = {}) {
    const p = params || {}, tm = Math.max(5, Math.min(tMax, 200)), dt = tm / 300;
    let species, y, rhs, extra;
    if (model === "michaelis_menten") {
      species = ["Substrate_S", "Complex_ES", "Product_P"]; y = [+(p.S0 ?? 12), 0, 0];
      const eTot = +(p.E_tot ?? 1.5), k1 = +(p.k1 ?? 1.2), k_1 = +(p.k_1 ?? 0.4), k2 = +(p.k2 ?? 0.8);
      rhs = (_, st) => { const s = Math.max(0, st[0]), es = Math.max(0, st[1]), ef = Math.max(0, eTot - es); return [-k1 * ef * s + k_1 * es, k1 * ef * s - (k_1 + k2) * es, k2 * es]; };
      extra = { Km: roundN((k_1 + k2) / k1, 3), Vmax: roundN(k2 * eTot, 3) };
    } else if (model === "lotka_volterra") {
      species = ["Prey", "Predator"]; y = [+(p.prey0 ?? 40), +(p.pred0 ?? 9)];
      const alpha = +(p.alpha ?? 0.9), beta = +(p.beta ?? 0.05), delta = +(p.delta ?? 0.025), gamma = +(p.gamma ?? 0.6);
      rhs = (_, st) => { const x = Math.max(0, st[0]), z = Math.max(0, st[1]); return [alpha * x - beta * x * z, delta * x * z - gamma * z]; };
      extra = { equilibrium_prey: roundN(gamma / delta, 2), equilibrium_predator: roundN(alpha / beta, 2) };
    } else if (model === "genetic_toggle_switch") {
      species = ["Repressor_U", "Repressor_V"]; y = [+(p.u0 ?? 0.2), +(p.v0 ?? 5.5)];
      const alpha1 = +(p.alpha1 ?? 6), alpha2 = +(p.alpha2 ?? 6), hill = +(p.hill_n ?? 3);
      rhs = (_, st) => { const u = Math.max(0, st[0]), v = Math.max(0, st[1]); return [alpha1 / (1 + Math.pow(v, hill)) - u, alpha2 / (1 + Math.pow(u, hill)) - v]; };
      extra = { alpha1, alpha2, hill_n: hill, bistable: true, fixed_points: [{ u: roundN(alpha1, 2), v: 0, type: "stable (U high / V low)" }, { u: 0, v: roundN(alpha2, 2), type: "stable (U low / V high)" }, { u: 1, v: 1, type: "unstable saddle (separatrix)" }] };
    } else {
      species = ["LacI", "TetR", "cI"]; y = [2, 0.5, 0.2, 1, 0.2, 0.2];
      const alpha = +(p.alpha ?? 25), alpha0 = 0.02, beta = +(p.beta ?? 0.4), n = +(p.hill_n ?? 2.5);
      rhs = (_, st) => {
        const [m1, m2, m3, p1, p2, p3] = st.map((v) => Math.max(0, v));
        return [-m1 + alpha / (1 + Math.pow(p3, n)) + alpha0, -m2 + alpha / (1 + Math.pow(p1, n)) + alpha0, -m3 + alpha / (1 + Math.pow(p2, n)) + alpha0, -beta * (p1 - m1), -beta * (p2 - m2), -beta * (p3 - m3)];
      };
      extra = { hill_n: n, alpha };
    }
    const traj = [];
    let t = 0;
    for (let step = 0; step <= 300; step++) {
      if (step % 2 === 0) {
        const vals = model === "repressilator" ? y.slice(3, 6) : y;
        const row = { t: roundN(t, 2) };
        species.forEach((sp, i) => { row[sp] = roundN(vals[i], 3); });
        traj.push(row);
      }
      const k1 = rhs(t, y);
      const k2 = rhs(t + 0.5 * dt, y.map((yi, i) => yi + 0.5 * dt * k1[i]));
      const k3 = rhs(t + 0.5 * dt, y.map((yi, i) => yi + 0.5 * dt * k2[i]));
      const k4 = rhs(t + dt, y.map((yi, i) => yi + dt * k3[i]));
      y = y.map((yi, i) => yi + (dt / 6) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]));
      t += dt;
    }
    return { model, species, t_max: tm, extra, trajectory: traj };
  }

  /* ---------------- Phylogenetics ---------------- */
  function pairwiseDist(s1, s2, model = "jukes_cantor") {
    const trans = new Set(["AG", "GA", "CT", "TC"]);
    let valid = 0, diffs = 0, ti = 0, tv = 0;
    for (let i = 0; i < Math.min(s1.length, s2.length); i++) {
      const a = s1[i], b = s2[i];
      if (a === "-" || b === "-") continue;
      valid++;
      if (a !== b) { diffs++; if (trans.has(a + b)) ti++; else tv++; }
    }
    if (!valid) return 1.0;
    const p = diffs / valid;
    if (model === "p_distance") return roundN(p, 4);
    if (model === "kimura_2p") {
      const P = ti / valid, Q = tv / valid;
      return roundN(Math.max(0, -0.5 * Math.log(Math.max(1e-4, 1 - 2 * P - Q)) - 0.25 * Math.log(Math.max(1e-4, 1 - 2 * Q))), 4);
    }
    return roundN(Math.max(0, -0.75 * Math.log(Math.max(1e-4, 1 - (4 / 3) * p))), 4);
  }
  function toNewick(node) {
    if (!node.children || !node.children.length) return node.name;
    return `(${node.children.map((c) => `${toNewick(c)}:${c.branch_length.toFixed(4)}`).join(",")})`;
  }
  function buildPhylogeneticTree(sequences, method = "nj", model = "jukes_cantor") {
    const cleaned = sequences.map((it, i) => ({ name: it.name || `Taxon_${i + 1}`, seq: (it.seq || "").trim().toUpperCase() })).filter((c) => c.seq);
    if (cleaned.length < 3) throw new Error("Provide at least 3 sequences to build a phylogenetic tree.");
    const lens = new Set(cleaned.map((c) => c.seq.length));
    let alignedSeqs, names;
    if (lens.size > 1) {
      const msa = multipleSequenceAlignment(cleaned, "identity", -2);
      alignedSeqs = msa.aligned.map((r) => r.aligned); names = msa.aligned.map((r) => r.name);
    } else { alignedSeqs = cleaned.map((c) => c.seq); names = cleaned.map((c) => c.name); }
    const n = names.length, dist = Array.from({ length: n }, () => Array(n).fill(0));
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) dist[i][j] = dist[j][i] = pairwiseDist(alignedSeqs[i], alignedSeqs[j], model);
    const dmat = {}, getD = (a, b) => dmat[a < b ? `${a},${b}` : `${b},${a}`], setD = (a, b, v) => { dmat[a < b ? `${a},${b}` : `${b},${a}`] = v; };
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) setD(i, j, dist[i][j]);
    let tree;
    if (method.toLowerCase() === "upgma") {
      const nodes = Object.fromEntries(names.map((nm, i) => [i, { name: nm, height: 0, size: 1, branch_length: 0 }]));
      let active = Array.from({ length: n }, (_, i) => i), nxt = n;
      while (active.length > 1) {
        let bp = [active[0], active[1]], md = Infinity;
        for (let ia = 0; ia < active.length; ia++) for (let ib = ia + 1; ib < active.length; ib++) {
          const d = getD(active[ia], active[ib]); if (d < md) { md = d; bp = [active[ia], active[ib]]; }
        }
        const [a, b] = bp, h = md / 2, na = nodes[a], nb = nodes[b];
        na.branch_length = roundN(Math.max(0, h - na.height), 4); nb.branch_length = roundN(Math.max(0, h - nb.height), 4);
        nodes[nxt] = { name: `Node_${nxt}`, height: h, size: na.size + nb.size, branch_length: 0, children: [na, nb] };
        const rem = active.filter((x) => x !== a && x !== b);
        for (const r of rem) setD(nxt, r, (na.size * getD(a, r) + nb.size * getD(b, r)) / (na.size + nb.size));
        active = [...rem, nxt++];
      }
      tree = nodes[active[0]];
    } else {
      const nodes = Object.fromEntries(names.map((nm, i) => [i, { name: nm, branch_length: 0 }]));
      let active = Array.from({ length: n }, (_, i) => i), nxt = n;
      while (active.length > 2) {
        const m = active.length, rSum = {};
        for (const u of active) rSum[u] = active.reduce((acc, v) => acc + (v !== u ? getD(u, v) : 0), 0);
        let bp = [active[0], active[1]], bestQ = Infinity;
        for (let ia = 0; ia < m; ia++) for (let ib = ia + 1; ib < m; ib++) {
          const a = active[ia], b = active[ib], q = (m - 2) * getD(a, b) - rSum[a] - rSum[b];
          if (q < bestQ) { bestQ = q; bp = [a, b]; }
        }
        const [a, b] = bp, dab = getD(a, b), la = Math.max(0.001, 0.5 * dab + (rSum[a] - rSum[b]) / (2 * (m - 2))), lb = Math.max(0.001, dab - la);
        nodes[a].branch_length = roundN(la, 4); nodes[b].branch_length = roundN(lb, 4);
        nodes[nxt] = { name: `Node_${nxt}`, branch_length: 0, children: [nodes[a], nodes[b]] };
        const rem = active.filter((x) => x !== a && x !== b);
        for (const k of rem) setD(nxt, k, Math.max(0, 0.5 * (getD(a, k) + getD(b, k) - dab)));
        active = [...rem, nxt++];
      }
      const [a, b] = active, dab = Math.max(0.001, getD(a, b));
      nodes[a].branch_length = roundN(dab / 2, 4); nodes[b].branch_length = roundN(dab / 2, 4);
      tree = { name: "Root", branch_length: 0, children: [nodes[a], nodes[b]] };
    }
    return { method: method.toLowerCase() === "upgma" ? "UPGMA" : "Neighbor-Joining", model, names, distance_matrix: dist, newick: toNewick(tree) + ";", tree };
  }

  function calculateDnDs(cds1, cds2) {
    const s1 = cds1.trim().toUpperCase().replace(/U/g, "T").replace(/[^A-Z]/g, ""), s2 = cds2.trim().toUpperCase().replace(/U/g, "T").replace(/[^A-Z]/g, "");
    let L = Math.min(s1.length, s2.length); L -= L % 3;
    if (L < 6) throw new Error("Provide two coding DNA sequences of at least 6 nucleotides.");
    const codonSites = (codon) => {
      const aa = CODON_TABLE[codon] || "X";
      if (aa === "*" || aa === "X") return [0, 0];
      let syn = 0;
      for (let pos = 0; pos < 3; pos++) for (const b of ["A", "C", "G", "T"]) if (b !== codon[pos]) {
        if ((CODON_TABLE[codon.slice(0, pos) + b + codon.slice(pos + 1)] || "X") === aa) syn += 1 / 3;
      }
      return [syn, 3 - syn];
    };
    let sTot = 0, nTot = 0, sd = 0, nd = 0, codons = 0;
    for (let i = 0; i < L; i += 3) {
      const c1 = s1.slice(i, i + 3), c2 = s2.slice(i, i + 3), aa1 = CODON_TABLE[c1] || "X", aa2 = CODON_TABLE[c2] || "X";
      if (aa1 === "*" || aa1 === "X" || aa2 === "*" || aa2 === "X") continue;
      codons++;
      const [s1s, n1s] = codonSites(c1), [s2s, n2s] = codonSites(c2);
      sTot += 0.5 * (s1s + s2s); nTot += 0.5 * (n1s + n2s);
      if (c1 !== c2) {
        let diffs = 0; for (let k = 0; k < 3; k++) if (c1[k] !== c2[k]) diffs++;
        if (aa1 === aa2) sd += diffs;
        else if (diffs === 1) nd += 1;
        else { nd += diffs * 0.75; sd += diffs * 0.25; }
      }
    }
    const pS = sd / Math.max(sTot, 1), pN = nd / Math.max(nTot, 1);
    const dS = -0.75 * Math.log(Math.max(1e-4, 1 - (4 / 3) * Math.min(pS, 0.74))), dN = -0.75 * Math.log(Math.max(1e-4, 1 - (4 / 3) * Math.min(pN, 0.74)));
    const ratio = dN / Math.max(dS, 1e-4);
    return {
      codons_compared: codons, synonymous_sites: roundN(sTot, 2), nonsynonymous_sites: roundN(nTot, 2),
      synonymous_diffs: roundN(sd, 2), nonsynonymous_diffs: roundN(nd, 2),
      dS: roundN(dS, 4), dN: roundN(dN, 4), dN_dS: roundN(ratio, 4),
      interpretation: ratio < 0.8 ? "Purifying (Negative) Selection" : (ratio > 1.2 ? "Positive (Diversifying) Selection" : "Neutral Evolution"),
    };
  }

  /* ---------------- RNA, De Bruijn, BWT, PopGen, SMILES ---------------- */
  const RNA_ENERGIES = { GC: -3, CG: -3, AU: -2, UA: -2, GU: -1, UG: -1 };
  function foldRnaMfe(rnaSeq, minLoop = 3) {
    const s = rnaSeq.trim().toUpperCase().replace(/T/g, "U").replace(/[^A-Z]/g, "");
    if (s.length < 6) throw new Error("RNA sequence must be at least 6 nucleotides.");
    const n = s.length, dp = Array.from({ length: n }, () => Array(n).fill(0)), ch = Array.from({ length: n }, () => Array(n).fill(0));
    for (let len = minLoop + 2; len <= n; len++) {
      for (let i = 0; i <= n - len; i++) {
        const j = i + len - 1;
        let best = dp[i + 1][j], bestC = -2;
        if (dp[i][j - 1] < best) { best = dp[i][j - 1]; bestC = -3; }
        const pe = RNA_ENERGIES[s[i] + s[j]];
        if (pe !== undefined) {
          const stack = i + 1 < j - 1 && RNA_ENERGIES[s[i + 1] + s[j - 1]] !== undefined ? -0.8 : 0;
          const cand = dp[i + 1][j - 1] + pe + stack;
          if (cand < best) { best = cand; bestC = -1; }
        }
        for (let k = i + 1; k < j; k++) { const cand = dp[i][k] + dp[k + 1][j]; if (cand < best) { best = cand; bestC = k; } }
        dp[i][j] = best; ch[i][j] = bestC;
      }
    }
    const dots = Array(n).fill("."), pairs = [];
    function tb(i, j) {
      if (i >= j - minLoop) return;
      const c = ch[i][j];
      if (c === -1) { dots[i] = "("; dots[j] = ")"; pairs.push([i, j]); tb(i + 1, j - 1); }
      else if (c === -2) tb(i + 1, j);
      else if (c === -3) tb(i, j - 1);
      else { tb(i, c); tb(c + 1, j); }
    }
    tb(0, n - 1);
    pairs.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
    return { sequence: s, length: n, dot_bracket: dots.join(""), mfe_kcal_mol: roundN(dp[0][n - 1], 2), num_pairs: pairs.length, pairs };
  }

  function deBruijnAssemble(reads, k = 4, rawText = false) {
    const cleaned = rawText ? reads.map((r) => r.trim().replace(/ /g, "_")).filter(Boolean) : reads.map((r) => r.trim().toUpperCase().replace(/[^A-Z]/g, "")).filter(Boolean);
    if (!cleaned.length) throw new Error("Provide at least one sequencing read or fragment.");
    k = Math.max(2, Math.min(k, Math.min(...cleaned.map((r) => r.length))));
    const edges = {}, inDeg = {}, outDeg = {}, nodes = new Set(), seen = new Set();
    for (const r of cleaned) for (let i = 0; i <= r.length - k; i++) {
      const km = r.slice(i, i + k);
      if (seen.has(km)) continue;
      seen.add(km);
      const u = km.slice(0, -1), v = km.slice(1);
      nodes.add(u); nodes.add(v);
      (edges[u] = edges[u] || []).push(v);
      outDeg[u] = (outDeg[u] || 0) + 1; inDeg[v] = (inDeg[v] || 0) + 1;
    }
    const vis = new Set(), contigs = [], sortedNodes = [...nodes].sort();
    for (const u of sortedNodes) {
      if (!(outDeg[u] || 0) || ((inDeg[u] || 0) === 1 && (outDeg[u] || 0) === 1)) continue;
      (edges[u] || []).forEach((v, idx) => {
        if (vis.has(`${u}:${idx}`)) return;
        vis.add(`${u}:${idx}`);
        const path = [u, v]; let cur = v;
        while ((inDeg[cur] || 0) === 1 && (outDeg[cur] || 0) === 1) {
          if (vis.has(`${cur}:0`)) break;
          vis.add(`${cur}:0`);
          const nxt = edges[cur][0]; path.push(nxt); cur = nxt;
        }
        contigs.push(path[0] + path.slice(1).map((p) => p[p.length - 1]).join(""));
      });
    }
    for (const u of sortedNodes) {
      (edges[u] || []).forEach((v, idx) => {
        if (vis.has(`${u}:${idx}`)) return;
        vis.add(`${u}:${idx}`);
        const path = [u, v]; let cur = v;
        while ((inDeg[cur] || 0) === 1 && (outDeg[cur] || 0) === 1) {
          if (vis.has(`${cur}:0`)) break;
          vis.add(`${cur}:0`);
          const nxt = edges[cur][0]; path.push(nxt); cur = nxt;
        }
        contigs.push(path[0] + path.slice(1).map((p) => p[p.length - 1]).join(""));
      });
    }
    contigs.sort((a, b) => b.length - a.length);
    const totLen = contigs.reduce((a, c) => a + c.length, 0);
    let n50 = 0, l50 = 0, acc = 0;
    contigs.forEach((c, i) => { acc += c.length; if (!n50 && acc >= totLen / 2) { n50 = c.length; l50 = i + 1; } });
    const graphEdges = Object.entries(edges).flatMap(([u, vs]) => vs.map((v) => ({ from: u, to: v })));
    return { k, num_reads: cleaned.length, num_nodes: nodes.size, num_edges: graphEdges.length, contigs, num_contigs: contigs.length, total_length: totLen, n50, l50, nodes: sortedNodes.slice(0, 80), edges: graphEdges.slice(0, 120) };
  }

  const BWT_DNA_VALID = new Set("ATGCN".split("")), BWT_RNA_VALID = new Set("AUGCN".split("")), BWT_PROT_STD = new Set("ACDEFGHIKLMNPQRSTVWY".split("")), BWT_PROT_VALID = new Set("ACDEFGHIKLMNPQRSTVWYBZXUO".split(""));
  const BWT_AA_NAMES = {
    A: "Alanine", C: "Cysteine", D: "Aspartate", E: "Glutamate", F: "Phenylalanine", G: "Glycine",
    H: "Histidine", I: "Isoleucine", K: "Lysine", L: "Leucine", M: "Methionine", N: "Asparagine",
    P: "Proline", Q: "Glutamine", R: "Arginine", S: "Serine", T: "Threonine", V: "Valine",
    W: "Tryptophan", Y: "Tyrosine", B: "Asx (D/N)", Z: "Glx (E/Q)", X: "Unknown", U: "Selenocysteine", O: "Pyrrolysine",
  };
  function compareSentinelStr(a, b) {
    const L = Math.min(a.length, b.length);
    for (let i = 0; i < L; i++) {
      if (a[i] === b[i]) continue;
      if (a[i] === "$") return -1;
      if (b[i] === "$") return 1;
      return a.charCodeAt(i) - b.charCodeAt(i);
    }
    return a.length - b.length;
  }
  function validateBwtSequence(sequence, seqType = "AUTO") {
    const cleaned = String(sequence || "").trim();
    if (!cleaned) throw new Error("Reference sequence cannot be empty.");
    if (cleaned.includes("$")) throw new Error("Sequence cannot contain '$' (reserved for end-of-string sentinel).");
    const st = String(seqType || "AUTO").trim().toUpperCase(), up = cleaned.toUpperCase(), chars = [...new Set(up)];
    if (st === "AUTO") {
      if (chars.every((c) => BWT_DNA_VALID.has(c)) && (chars.includes("T") || chars.every((c) => "AGCN".includes(c)))) return [up, "DNA"];
      if (chars.every((c) => BWT_RNA_VALID.has(c)) && chars.includes("U")) return [up, "RNA"];
      if (chars.every((c) => BWT_PROT_STD.has(c)) && /^[A-Za-z]+$/.test(cleaned)) return [up, "PROTEIN"];
      return [cleaned, "TEXT"];
    }
    const map = { DNA: BWT_DNA_VALID, RNA: BWT_RNA_VALID, PROTEIN: BWT_PROT_VALID };
    if (map[st]) {
      const inv = chars.filter((c) => !map[st].has(c)).sort();
      if (inv.length) throw new Error(`Invalid ${st} letters found: ${inv.join(", ")}`);
      return [up, st];
    }
    if (st === "TEXT") return [cleaned, "TEXT"];
    throw new Error(`Unknown sequence type: '${seqType}'.`);
  }
  function countRunsRle(text) {
    if (!text) return [0, []];
    const runs = [[text[0], 1]];
    for (let i = 1; i < text.length; i++) {
      if (text[i] === runs[runs.length - 1][0]) runs[runs.length - 1][1]++;
      else runs.push([text[i], 1]);
    }
    return [runs.length, runs.map(([ch, cnt]) => ({ char: ch, count: cnt }))];
  }
  function analyzeBwtBioStats(seq, dtype, bwtStr) {
    const n = seq.length, counts = {};
    for (const ch of seq) counts[ch] = (counts[ch] || 0) + 1;
    const comp = []; let gcPct = null, atAuPct = null;
    if (dtype === "DNA" || dtype === "RNA") {
      const tu = dtype === "DNA" ? "T" : "U", names = { A: "Adenine", T: "Thymine", U: "Uracil", G: "Guanine", C: "Cytosine", N: "Ambiguous" };
      for (const b of ["A", tu, "G", "C", "N"]) if (b in counts || b !== "N") comp.push({ symbol: b, label: names[b], count: counts[b] || 0, pct: roundN(100 * (counts[b] || 0) / n, 2) });
      gcPct = roundN(100 * ((counts.G || 0) + (counts.C || 0)) / n, 2);
      atAuPct = roundN(100 * ((counts.A || 0) + (counts[tu] || 0)) / n, 2);
    } else if (dtype === "PROTEIN") {
      Object.keys(counts).sort().forEach((aa) => comp.push({ symbol: aa, label: BWT_AA_NAMES[aa] || "Unknown", count: counts[aa], pct: roundN(100 * counts[aa] / n, 2) }));
    } else {
      Object.keys(counts).sort().forEach((ch) => comp.push({ symbol: ch, label: `ASCII ${ch.charCodeAt(0)}`, count: counts[ch], pct: roundN(100 * counts[ch] / n, 2) }));
    }
    const [origRuns, origRle] = countRunsRle(seq), [bwtRuns, bwtRle] = countRunsRle(bwtStr);
    const homopolymers = []; let pos = 0;
    for (const it of origRle) { if (it.count >= 2) homopolymers.push({ motif: it.char.repeat(it.count), length: it.count, pos_0based: pos, pos_1based: pos + 1 }); pos += it.count; }
    const repeatedKmers = {};
    for (const k of [2, 3, 4]) {
      if (seq.length >= k) {
        const kc = {};
        for (let i = 0; i <= seq.length - k; i++) { const km = seq.slice(i, i + k); kc[km] = (kc[km] || 0) + 1; }
        const reps = Object.entries(kc).filter(([, c]) => c >= 2).sort((a, b) => b[1] - a[1] || (a[0] < b[0] ? -1 : 1)).slice(0, 12).map(([kmer, count]) => ({ kmer, count }));
        if (reps.length) repeatedKmers[String(k)] = reps;
      }
    }
    return { detected_type: dtype, length: n, composition: comp, gc_pct: gcPct, at_au_pct: atAuPct, orig_runs: origRuns, orig_rle: origRle, bwt_runs: bwtRuns, bwt_rle: bwtRle, run_delta: origRuns - bwtRuns, homopolymers, repeated_kmers: repeatedKmers };
  }
  function buildLfStructures(bwtStr) {
    const lCol = bwtStr.split(""), fCol = lCol.slice().sort(compareSentinelStr), alphabet = [...new Set(lCol)].sort(compareSentinelStr);
    const counts = {}; for (const ch of lCol) counts[ch] = (counts[ch] || 0) + 1;
    const C = {}, cRows = []; let total = 0;
    for (const ch of alphabet) { C[ch] = total; cRows.push({ char: ch, ascii: ch.charCodeAt(0), freq: counts[ch], c_start: total, f_range: `[${total} .. ${total + counts[ch] - 1}]` }); total += counts[ch]; }
    const fSeen = {}, fRank = fCol.map((ch) => { const r = fSeen[ch] || 0; fSeen[ch] = r + 1; return r; });
    const lSeen = {}, lRank = [], lfMap = [], occCheckpoints = [], occArrays = Object.fromEntries(alphabet.map((s) => [s, Array(bwtStr.length + 1).fill(0)]));
    for (let i = 0; i < lCol.length; i++) {
      const ch = lCol[i], r0 = lSeen[ch] || 0;
      lRank.push(r0); lfMap.push(C[ch] + r0); lSeen[ch] = r0 + 1;
      const rowOcc = Object.fromEntries(alphabet.map((s) => [s, lSeen[s] || 0]));
      occCheckpoints.push({ row: i, bwt_char: ch, occ: rowOcc });
      for (const s of alphabet) occArrays[s][i + 1] = lSeen[s] || 0;
    }
    const lfTable = lCol.map((ch, i) => ({ row: i, row_1based: i + 1, f_char: fCol[i], f_rank: `${fCol[i]}_${fRank[i] + 1}`, l_char: ch, l_rank_0based: lRank[i], l_rank_label: `${ch}_${lRank[i] + 1}`, formula: `${C[ch]} + ${lRank[i]}`, lf_next: lfMap[i] }));
    return { n_total: bwtStr.length, l_column: lCol, f_column: fCol, alphabet, counts, c_table: C, c_table_rows: cRows, lf_mapping: lfMap, lf_table: lfTable, occ_checkpoints: occCheckpoints, occ_arrays: occArrays };
  }
  function bwtDecode(bwtString, primaryIndex = null, expectedOriginal = null) {
    const bwt = String(bwtString || "").trim();
    const dCount = (bwt.match(/\$/g) || []).length;
    if (bwt.length < 2 || dCount !== 1) throw new Error("BWT string must be >= 2 characters and contain exactly one '$'.");
    const sentPos = bwt.indexOf("$");
    let pIdx = sentPos;
    if (primaryIndex !== null && primaryIndex !== undefined && primaryIndex !== "") {
      pIdx = +primaryIndex;
      if (pIdx < 0 || pIdx >= bwt.length) throw new Error(`Primary index ${pIdx} is out of range (0..${bwt.length - 1}).`);
      if (bwt[pIdx] !== "$") throw new Error(`Mismatch: L[${pIdx}] is '${bwt[pIdx]}', expected '$' at index ${sentPos}.`);
    }
    const st = buildLfStructures(bwt), n = st.n_total, lCol = st.l_column, lfMap = st.lf_mapping, lfTable = st.lf_table;
    let curr = lfMap[pIdx]; const rev = [], trace = [];
    for (let step = 1; step <= n; step++) {
      const chB = lCol[curr]; if (chB !== "$") rev.push(chB);
      const revStr = rev.join("");
      trace.push({ step, row: curr, f_token: lfTable[curr].f_rank, l_token: lfTable[curr].l_rank_label, next_lf: lfMap[curr], collected_rev: chB !== "$" ? revStr : revStr + " ($)", suffix_fwd: revStr.split("").reverse().join("") });
      curr = lfMap[curr];
    }
    const decoded = rev.slice().reverse().join("");
    return { bwt, first_column: st.f_column.join(""), primary_index: pIdx, decoded, roundtrip_match: expectedOriginal !== null ? decoded === expectedOriginal : true, c_table_rows: st.c_table_rows, lf_table: lfTable.slice(0, 40), decode_trace: trace.slice(0, 40) };
  }
  const BWT_BENCHMARK_CASES = [
    ["1. Simple DNA", "GATTACA", "DNA"], ["2. Repetitive DNA", "AAAAAA", "DNA"],
    ["3. Diverse DNA", "ATGCGATC", "DNA"], ["4. RNA Sequence", "AUGCUAGC", "RNA"],
    ["5. Protein Seq", "MKWVTFISLL", "PROTEIN"], ["6. Ordinary Text", "BANANA", "TEXT"],
  ];

  function bwtFmSearch(text, pattern, rawText = false, seqType = "AUTO", runBenchmarks = false) {
    const effType = rawText && String(seqType).toUpperCase() === "AUTO" ? "TEXT" : seqType;
    const [t, detectedType] = validateBwtSequence(text, effType);
    const rawPat = String(pattern || "").trim();
    const p = (detectedType === "DNA" || detectedType === "RNA" || detectedType === "PROTEIN" || t === t.toUpperCase()) ? rawPat.toUpperCase() : rawPat;
    const tTerm = t + "$", n = tTerm.length;
    const unsortedRot = Array.from({ length: n }, (_, i) => [i, tTerm.slice(i) + tTerm.slice(0, i)]);
    const sortedRot = unsortedRot.slice().sort((a, b) => compareSentinelStr(a[1], b[1]));
    const sa = sortedRot.map(([i]) => i), bwt = sortedRot.map(([, r]) => r[r.length - 1]).join(""), primaryIndex = sa.indexOf(0);
    const lfData = buildLfStructures(bwt), firstCol = lfData.f_column.join(""), C = lfData.c_table, occ = lfData.occ_arrays;
    const bwtMatrix = n <= 40 ? sortedRot.map(([, r]) => r) : null;
    const unsortedRows = n <= 40 ? unsortedRot.map(([i, r]) => ({ shift: i, shift_1based: i + 1, rotation: r, first: r[0], last: r[r.length - 1], is_original: i === 0 })) : null;
    const sortedRows = n <= 40 ? sortedRot.map(([origI, r], rIdx) => ({ row: rIdx, row_1based: rIdx + 1, sa: origI, first: r[0], rotation: r, last: r[r.length - 1], is_primary: rIdx === primaryIndex })) : null;
    const steps = []; let top = 0, bottom = n, matches = [];
    if (p) {
      for (let i = p.length - 1, sNo = 1; i >= 0; i--, sNo++) {
        const ch = p[i], prevT = top, prevB = bottom;
        if (!(ch in C)) { top = 0; bottom = 0; steps.push({ step: sNo, char: ch, prev_top: prevT, prev_bottom: prevB, top: 0, bottom: 0, range_size: 0, formula: `'${ch}' not in alphabet -> empty` }); break; }
        const o1 = occ[ch][prevT], o2 = occ[ch][prevB];
        top = C[ch] + o1; bottom = C[ch] + o2;
        steps.push({ step: sNo, char: ch, prev_top: prevT, prev_bottom: prevB, top, bottom, range_size: Math.max(0, bottom - top), formula: `C['${ch}']=${C[ch]} + [${o1} .. ${o2}) = [${top} .. ${bottom})` });
        if (top >= bottom) break;
      }
      if (bottom > top) matches = sa.slice(top, bottom).map((idx) => idx + 1).sort((a, b) => a - b);
    }
    const inv = bwtDecode(bwt, primaryIndex, t), bioStats = analyzeBwtBioStats(t, detectedType, bwt);
    let benchmarks = null;
    if (runBenchmarks) {
      benchmarks = BWT_BENCHMARK_CASES.map(([title, bseq, btype]) => {
        const bt = bseq + "$", brot = Array.from({ length: bt.length }, (_, i) => [i, bt.slice(i) + bt.slice(0, i)]).sort((a, b) => compareSentinelStr(a[1], b[1]));
        const bsa = brot.map(([i]) => i), bbwt = brot.map(([, r]) => r[r.length - 1]).join(""), bpidx = bsa.indexOf(0), bdec = bwtDecode(bbwt, bpidx, bseq);
        return { title, original: bseq, type: btype, bwt: bbwt, primary_index: bpidx, primary_index_1based: bpidx + 1, bwt_runs: countRunsRle(bbwt)[0], decoded: bdec.decoded, passed: bdec.roundtrip_match };
      });
    }
    return {
      text_length: t.length, detected_type: detectedType, bwt, bwt_runs: bioStats.bwt_runs, orig_runs: bioStats.orig_runs,
      first_column: firstCol, primary_index: primaryIndex, primary_index_1based: primaryIndex + 1, suffix_array: sa.slice(0, 100),
      bwt_matrix: bwtMatrix, unsorted_rotations: unsortedRows, sorted_rotations: sortedRows,
      alphabet: lfData.alphabet, c_table: C, c_table_rows: lfData.c_table_rows,
      occ_checkpoints: n <= 40 ? lfData.occ_checkpoints.slice(0, 40) : null, lf_table: n <= 40 ? lfData.lf_table : null,
      decode_trace: n <= 40 ? inv.decode_trace : null, roundtrip_decoded: inv.decoded, roundtrip_passed: inv.roundtrip_match,
      bio_stats: bioStats, pattern: p, match_count: matches.length, match_positions_1based: matches, match_positions_0based: matches.map((m) => m - 1),
      fm_steps: steps, benchmarks,
    };
  }

  function populationGeneticsSim(obsAa = 45, obsAb = 40, obsBb = 15, popSize = 100, generations = 60, numReplicates = 6, initP = 0.5, seed = 42) {
    const nObs = Math.max(obsAa + obsAb + obsBb, 1), p = (2 * obsAa + obsAb) / (2 * nObs), q = 1 - p;
    const expAa = nObs * p * p, expAb = nObs * 2 * p * q, expBb = nObs * q * q;
    const chi2 = [[obsAa, expAa], [obsAb, expAb], [obsBb, expBb]].reduce((acc, [o, e]) => acc + Math.pow(o - e, 2) / Math.max(e, 1e-6), 0);
    const rng = createRng(seed), nAlleles = Math.max(4, 2 * popSize), trajs = [];
    let fixedP = 0, fixedQ = 0;
    for (let r = 0; r < numReplicates; r++) {
      let curP = initP;
      const tr = [roundN(curP, 4)];
      for (let g = 0; g < generations; g++) {
        let k = 0;
        for (let a = 0; a < nAlleles; a++) if (rng.random() < curP) k++;
        curP = k / nAlleles; tr.push(roundN(curP, 4));
      }
      trajs.push(tr);
      if (curP >= 1) fixedP++; else if (curP <= 0) fixedQ++;
    }
    return {
      hwe: { total_individuals: nObs, allele_p: roundN(p, 4), allele_q: roundN(q, 4), expected: { AA: roundN(expAa, 2), AB: roundN(expAb, 2), BB: roundN(expBb, 2) }, chi_square: roundN(chi2, 4), in_equilibrium_p05: chi2 < 3.841, expected_heterozygosity: roundN(2 * p * q, 4) },
      wright_fisher: { effective_pop_size: popSize, generations, trajectories: trajs, fixed_A_count: fixedP, lost_A_count: fixedQ },
    };
  }

  function analyzeSmiles(smiles) {
    const sm = smiles.trim();
    if (!sm) throw new Error("SMILES string cannot be empty.");
    const masses = { H: 1.008, B: 10.81, C: 12.011, N: 14.007, O: 15.999, F: 18.998, P: 30.974, S: 32.06, Cl: 35.45, Br: 79.904, I: 126.904 };
    const valMap = { C: 4, N: 3, O: 2, S: 2, P: 3, F: 1, Cl: 1, Br: 1, I: 1, B: 3 };
    const tokens = sm.match(/\[[^\]]+\]|Br|Cl|[BCNOPSFIbcnops]/g);
    if (!tokens || !tokens.length) throw new Error("Could not parse valid atoms from SMILES.");
    const counts = {}, rings = new Set(sm.match(/%?\d+/g) || []);
    let arom = 0, expH = 0, hba = 0, hbd = 0;
    for (const tok of tokens) {
      let elem;
      if (tok.startsWith("[")) {
        const m = tok.match(/([A-Z][a-z]?|[bcnops])/);
        elem = m ? m[1] : "C";
        const hm = tok.match(/H(\d*)/);
        if (hm) { expH += hm[1] ? parseInt(hm[1], 10) : 1; if (elem.toUpperCase() === "N" || elem.toUpperCase() === "O") hbd++; }
      } else elem = tok;
      const isArom = elem === elem.toLowerCase() && elem !== "Cl" && elem !== "Br";
      if (isArom) arom++;
      const norm = elem === "Cl" || elem === "Br" ? elem : elem[0].toUpperCase() + elem.slice(1).toLowerCase();
      counts[norm] = (counts[norm] || 0) + 1;
      if (norm === "N" || norm === "O") { hba++; if (!tok.startsWith("[") && !isArom) hbd++; }
    }
    const heavy = Object.values(counts).reduce((a, b) => a + b, 0);
    const dbl = (sm.match(/=/g) || []).length, trp = (sm.match(/#/g) || []).length, rc = Math.floor((sm.match(/\d/g) || []).length / 2);
    const totBonds = (heavy - 1) + rc + dbl + 2 * trp + Math.ceil(arom / 2);
    const maxVal = Object.entries(counts).reduce((a, [el, c]) => a + (valMap[el] ?? 4) * c, 0);
    const impH = Math.max(0, maxVal - 2 * totBonds - expH), totH = expH + impH;
    const mw = Object.entries(counts).reduce((a, [el, c]) => a + (masses[el] ?? 12) * c, 0) + totH * masses.H;
    const nC = counts.N || 0, oC = counts.O || 0, sC = counts.S || 0, cC = counts.C || 0, halC = (counts.F || 0) + (counts.Cl || 0) + (counts.Br || 0) + (counts.I || 0);
    const tpsa = oC * 17.07 + nC * 23.79 + sC * 25.3, logp = 0.5 * cC + 0.4 * halC - 0.85 * (oC + nC) + 0.1 * arom;
    const formula = ["C", "H", ...Object.keys(counts).filter((k) => k !== "C").sort()].map((el) => { const c = el === "H" ? totH : (counts[el] || 0); return c > 0 ? `${el}${c > 1 ? c : ""}` : ""; }).join("");
    let viol = 0; if (mw > 500) viol++; if (logp > 5) viol++; if (hbd > 5) viol++; if (hba > 10) viol++;
    return {
      smiles: sm, formula, molecular_weight: roundN(mw, 2), heavy_atoms: heavy, aromatic_atoms: arom,
      rings_estimated: Math.max(Math.floor(rings.size / 2), rc), hbd_estimated: hbd, hba,
      tpsa_estimated: roundN(tpsa, 2), logp_estimated: roundN(logp, 2), lipinski_violations: viol, lipinski_pass: viol <= 1,
    };
  }

  /* ---------------- CS & Graph Algo Lab ---------------- */
  function ahoCorasickSearch(text, patterns, caseSensitive = false) {
    const src = caseSensitive ? text : text.toUpperCase();
    const pats = patterns.map((p) => (caseSensitive ? p.trim() : p.trim().toUpperCase())).filter(Boolean);
    if (!src || !pats.length) throw new Error("Provide search text and at least one non-empty pattern.");
    const nodes = [{ goto: {}, fail: 0, out: [], label: "root" }];
    for (const pat of pats) {
      let cur = 0;
      for (const ch of pat) {
        if (!(ch in nodes[cur].goto)) { nodes.push({ goto: {}, fail: 0, out: [], label: ch }); nodes[cur].goto[ch] = nodes.length - 1; }
        cur = nodes[cur].goto[ch];
      }
      nodes[cur].out.push(pat);
    }
    const q = [];
    for (const nxt of Object.values(nodes[0].goto)) { nodes[nxt].fail = 0; q.push(nxt); }
    let qh = 0;
    while (qh < q.length) {
      const r = q[qh++];
      for (const [ch, u] of Object.entries(nodes[r].goto)) {
        q.push(u);
        let f = nodes[r].fail;
        while (f !== 0 && !(ch in nodes[f].goto)) f = nodes[f].fail;
        nodes[u].fail = nodes[f].goto[ch] ?? 0;
        nodes[u].out = nodes[u].out.concat(nodes[nodes[u].fail].out);
      }
    }
    let state = 0;
    const matches = [], counts = Object.fromEntries(pats.map((p) => [p, 0]));
    for (let i = 0; i < src.length; i++) {
      const ch = src[i];
      while (state !== 0 && !(ch in nodes[state].goto)) state = nodes[state].fail;
      state = nodes[state].goto[ch] ?? 0;
      for (const pat of nodes[state].out) {
        counts[pat] = (counts[pat] || 0) + 1;
        matches.push({ pattern: pat, start_1based: i - pat.length + 2, end_1based: i + 1 });
      }
    }
    return { text_length: src.length, num_states: nodes.length, total_matches: matches.length, pattern_counts: counts, matches: matches.slice(0, 100), automaton_states: nodes.slice(0, 40).map((nd, idx) => ({ node: idx, char: nd.label, fail_to: nd.fail, outputs: nd.out })) };
  }

  function gridPathfinding(size = 16, walls = null, start = null, goal = null, algorithm = "astar") {
    const N = Math.max(6, Math.min(size, 28)), [sr, sc] = start || [1, 1], [gr, gc] = goal || [N - 2, N - 2];
    const wallSet = new Set((walls || []).filter(([r, c]) => !(r === sr && c === sc) && !(r === gr && c === gc)).map(([r, c]) => `${r},${c}`));
    const h = (r, c) => algorithm === "astar" ? Math.abs(r - gr) + Math.abs(c - gc) : 0;
    const pq = [[h(sr, sc), 0, sr, sc]], gScore = new Map([[`${sr},${sc}`, 0]]), parent = new Map(), visitedOrder = [], closed = new Set();
    let found = false;
    while (pq.length) {
      pq.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
      const [, gCur, r, c] = pq.shift(), key = `${r},${c}`;
      if (closed.has(key)) continue;
      closed.add(key); visitedOrder.push([r, c]);
      if (r === gr && c === gc) { found = true; break; }
      for (const [dr, dc] of [[-1, 0], [1, 0], [0, -1], [0, 1]]) {
        const nr = r + dr, nc = c + dc, nk = `${nr},${nc}`;
        if (nr >= 0 && nr < N && nc >= 0 && nc < N && !wallSet.has(nk)) {
          const ng = gCur + 1;
          if (ng < (gScore.get(nk) ?? 1e18)) { gScore.set(nk, ng); parent.set(nk, [r, c]); pq.push([ng + h(nr, nc), ng, nr, nc]); }
        }
      }
    }
    const path = [];
    if (found) {
      let cur = [gr, gc];
      while (cur[0] !== sr || cur[1] !== sc) { path.push(cur); cur = parent.get(`${cur[0]},${cur[1]}`); }
      path.push([sr, sc]); path.reverse();
    }
    return { algorithm: algorithm === "astar" ? "A* (Manhattan Heuristic)" : "Dijkstra (Uniform Cost)", grid_size: N, start: [sr, sc], goal: [gr, gc], found, path_length: Math.max(0, path.length - 1), nodes_explored: visitedOrder.length, visited_order: visitedOrder, path };
  }

  /* ---------------- Router matching server.py ---------------- */
  async function resolvePdbText(idOrText) {
    if (idOrText.includes("ATOM") || idOrText.includes("HETATM")) return idOrText;
    const samples = getSampleStructures(), pid = idOrText.trim().toUpperCase();
    if (samples[pid]) return samples[pid].pdb;
    return (await fetchRcsbPdb(pid)).pdb_text;
  }

  async function handle(url, b = {}) {
    switch (url) {
      case "/api/health":
        return { service: "HelixForge Standalone — Pure Client-Side Workbench", version: "1.2.0", modules: ["alignment", "msa", "blast", "hmm", "motif", "montecarlo", "sandbox_mc", "alphafold3", "chimerax_3d", "matchmaker", "pockets_docking", "dms", "inverse_folding", "molecular_dynamics", "genomics", "scrnaseq_pca", "volcano_de", "ngs_variants", "gwas", "chipseq", "fba_metabolism", "ode_rk4", "aho_corasick", "pathfinding", "phylogenetics", "rna_folding", "assembly", "bwt", "popgen", "cheminformatics"] };
      case "/api/samples": {
        const s = getSampleStructures();
        return { structures: Object.entries(s).map(([id, v]) => ({ id, name: v.name, source: v.source })), hmm_presets: HMM_PRESETS };
      }
      case "/api/align/global":
        return needlemanWunsch(b.seq1 || "", b.seq2 || "", { matrix: b.matrix ?? "identity", match: +(b.match ?? 2), mismatch: +(b.mismatch ?? -1), gap_open: +(b.gap_open ?? -5), gap_extend: +(b.gap_extend ?? -1), affine: b.affine !== undefined ? !!b.affine : true, token_mode: b.token_mode ?? "char", levenshtein: !!b.levenshtein });
      case "/api/align/local":
        return smithWaterman(b.seq1 || "", b.seq2 || "", { matrix: b.matrix ?? "identity", match: +(b.match ?? 3), mismatch: +(b.mismatch ?? -2), gap_penalty: +(b.gap_penalty ?? -2), token_mode: b.token_mode ?? "char" });
      case "/api/align/dotplot":
        return dotPlot(b.seq1 || "", b.seq2 || "", +(b.window ?? 5), +(b.threshold ?? 4));
      case "/api/align/msa":
        return multipleSequenceAlignment(parseSequencesPayload(b.sequences || ""), b.matrix ?? "blosum62", +(b.gap_penalty ?? -4));
      case "/api/blast":
        return runBlast(b.query || "", b.program ?? "blastp", b.custom_db_fasta ?? "", b.word_size ? +b.word_size : null, +(b.evalue_cutoff ?? 10.0));
      case "/api/hmm/decode": {
        const pk = b.preset;
        const cfg = pk && HMM_PRESETS[pk] && !b.custom_params ? HMM_PRESETS[pk] : b;
        const vit = viterbiDecode(b.sequence || "", cfg.states, cfg.start_prob, cfg.trans_prob, cfg.emit_prob);
        const fb = forwardBackward(b.sequence || "", cfg.states, cfg.start_prob, cfg.trans_prob, cfg.emit_prob);
        return { sequence: vit.sequence, tokens: vit.tokens, states: cfg.states, viterbi_path: vit.viterbi_path, viterbi_log_prob: vit.log_probability, segments: vit.segments, trellis: vit.trellis, forward_log_likelihood: fb.log_likelihood, posterior: fb.posterior, params: { start_prob: cfg.start_prob, trans_prob: cfg.trans_prob, emit_prob: cfg.emit_prob } };
      }
      case "/api/hmm/train":
        return baumWelchTrain(parseSequencesPayload(b.sequences || "").map((r) => r.seq), b.states || ["State_1", "State_2"], b.alphabet || [], +(b.max_iter ?? 25));
      case "/api/hmm/profile":
        return buildProfileHmm(parseSequencesPayload(b.aligned_sequences || "").map((r) => r.seq), b.query || "");
      case "/api/motif": {
        const seqs = parseSequencesPayload(b.sequences || "").map((r) => r.seq), w = +(b.width ?? 8), raw = !!b.raw_text;
        return b.method === "em" ? emMotifFinder(seqs, w, +(b.iterations ?? 40), 42, raw) : gibbsMotifSampler(seqs, w, +(b.iterations ?? 200), +(b.restarts ?? 5), +(b.pseudocount ?? 0.5), 42, raw, +(b.patience ?? 50), !!b.annealing, b.target_motif || "");
      }
      case "/api/motif/benchmark":
        return HF.generatePlantedMotifBenchmark(+(b.n_seqs ?? 20), +(b.seq_len ?? 80), b.planted_motif || "TATAWAWR", +(b.mutation_rate ?? 0.10), +(b.seed ?? 42));
      case "/api/mc/fold":
        return b.mode === "offlattice_3d_remc"
          ? HF.offLatticeProteinRemc(b.sequence ?? "HPHPPHHPHPPHPHHPPHPH", +(b.n_replicas ?? 6), +(b.temp_end ?? 0.15), +(b.temp_start ?? 2.0), +(b.steps ?? 900), +(b.swap_interval ?? 20))
          : hpLatticeFoldingMc(b.sequence ?? "HPHPPHHPHPPHPHHPPHPH", +(b.steps ?? 1500), +(b.temp_start ?? 2.5), +(b.temp_end ?? 0.2));
      case "/api/mc/gillespie":
        return gillespieSsa(b.model ?? "gene_expression", +(b.t_max ?? 50), 42, b.params, b.solver || "ssa");
      case "/api/mc/bayesian":
        return mcmcJukesCantor(b.seq1 || "", b.seq2 || "", +(b.samples ?? 1200));
      case "/api/mc/phylo_k2p":
        return HF.bayesianPhyloK2pMcmc(b.seq1 || "", b.seq2 || "", +(b.n_chains ?? 4), +(b.n_steps ?? 2400), +(b.burn_in ?? 600), !!b.simulate, +(b.true_d ?? 0.38), +(b.true_kappa ?? 3.4), +(b.seq_len ?? 900));
      case "/api/mc/applications":
        return HF.mcApplications(b.mode ?? "integration", +(b.samples ?? 8000), b.integrand ?? "exp_neg_x2", +(b.dim ?? 2), +(b.n_walkers ?? 250), +(b.n_steps ?? 120), +(b.n_resamples ?? 2000));
      case "/api/mc/tsp":
        return tspSimulatedAnnealing(b.cities ?? null, +(b.num_cities ?? 20), +(b.steps ?? 2500), +(b.temp_start ?? 120), +(b.temp_end ?? 0.2));
      case "/api/mc/ising":
        return isingModel2d(+(b.size ?? 24), +(b.temperature ?? 2.27), +(b.sweeps ?? 80));
      case "/api/mc/pi":
        return monteCarloPi(+(b.samples ?? 1200));
      case "/api/mc/mcmc2d":
        return mcmc2dSampler(b.target ?? "banana", +(b.steps ?? 1200), +(b.step_size ?? 0.65));
      case "/api/structure/predict":
        return predictSecondaryStructure(b.sequence || "");
      case "/api/structure/fold": {
        const res = foldLocal(b.sequence || "");
        res.af3_metrics = computeAf3ComplexMetrics(res.pdb_text);
        return res;
      }
      case "/api/structure/pdb": {
        let parsed;
        if (b.pdb_text) { parsed = parsePdbStructure(b.pdb_text); parsed.source = "Uploaded / Custom PDB"; parsed.title = b.title || "Custom Structure"; }
        else parsed = await fetchRcsbPdb(b.pdb_id || "1UBQ_AF");
        parsed.af3_metrics = computeAf3ComplexMetrics(parsed.pdb_text);
        return parsed;
      }
      case "/api/structure/alphafold": {
        const res = await fetchAlphafoldDb(b.uniprot_id || "P04637");
        res.af3_metrics = computeAf3ComplexMetrics(res.pdb_text);
        return res;
      }
      case "/api/structure/matchmaker":
        return kabschAlignStructures(await resolvePdbText(b.pdb1 || "1UBQ_AF"), await resolvePdbText(b.pdb2 || "1UBQ_AF"));
      case "/api/structure/pockets":
        return findBindingPockets(await resolvePdbText(b.pdb || "1UBQ_AF"));
      case "/api/structure/af3":
        return computeAf3ComplexMetrics(await resolvePdbText(b.pdb || "INSULIN_AB"));
      case "/api/structure/dms":
        return deepMutationalScan(b.sequence || "");
      case "/api/structure/docking":
        return scoreLigandDocking(await resolvePdbText(b.pdb || "1UBQ_AF"), b.smiles || "CC(=O)OC1=CC=CC=C1C(=O)O");
      case "/api/genomics/dna":
        return analyzeDnaAndOrfs(b.sequence || "", +(b.min_orf_aa ?? 12), +(b.window ?? 20));
      case "/api/genomics/protein":
        return analyzeProteinProperties(b.sequence || "");
      case "/api/genomics/digest":
        return restrictionDigest(b.sequence || "", b.enzymes ?? null, !!b.circular);
      case "/api/genomics/crispr":
        return designCrisprGrnas(b.sequence || "", b.nuclease ?? "SpCas9");
      case "/api/genomics/fastq":
        return analyzeFastqQc(b.fastq || "");
      case "/api/omics/pca":
        return runPcaClustering(b.preset ?? "scrna_pbmc", b.csv_text ?? "", +(b.k_clusters ?? 4));
      case "/api/omics/volcano":
        return differentialExpressionVolcano(+(b.seed ?? 42));
      case "/api/omics/cluster":
        return clusterSequencesKmer(parseSequencesPayload(b.sequences || ""), +(b.k ?? 4), +(b.min_jaccard ?? 0.25));
      case "/api/phylo/tree":
        return buildPhylogeneticTree(parseSequencesPayload(b.sequences || ""), b.method ?? "nj", b.model ?? "jukes_cantor");
      case "/api/phylo/dnds":
        return calculateDnDs(b.cds1 || "", b.cds2 || "");
      case "/api/rna/fold":
        return foldRnaMfe(b.sequence || "", +(b.min_loop ?? 3));
      case "/api/assembly/debruijn":
        return deBruijnAssemble(parseSequencesPayload(b.reads || "").map((r) => r.seq), +(b.k ?? 5), !!b.raw_text);
      case "/api/assembly/bwt":
        return bwtFmSearch(b.text || "", b.pattern || "", !!b.raw_text, b.seq_type || "AUTO", !!b.run_benchmarks);
      case "/api/assembly/bwt/decode":
        return bwtDecode(b.bwt || "", b.primary_index ?? null);
      case "/api/popgen/sim":
        return populationGeneticsSim(+(b.obs_aa ?? 45), +(b.obs_ab ?? 40), +(b.obs_bb ?? 15), +(b.pop_size ?? 100), +(b.generations ?? 60), +(b.num_replicates ?? 6), +(b.init_p ?? 0.5));
      case "/api/chem/smiles":
        return analyzeSmiles(b.smiles || "");
      case "/api/ngs/variants":
        return callVariantsPileup(b.reference || "", parseSequencesPayload(b.reads || "").map((r) => r.seq));
      case "/api/ngs/gwas":
        return gwasManhattan(+(b.n_snps ?? 360), +(b.seed ?? 42));
      case "/api/ngs/chipseq":
        return chipseqPeakCaller(+(b.length ?? 160), +(b.z_thresh ?? 2.5));
      case "/api/systems/fba":
        return solveFbaCentralCarbon(+(b.glucose_max ?? 10), +(b.oxygen_max ?? 20));
      case "/api/systems/ode":
        return simulateOdeRk4(b.model ?? "repressilator", +(b.t_max ?? 40), b.params);
      case "/api/systems/phaseplane":
        return HF.phasePlane(b.model ?? "genetic_toggle_switch", +(b.grid ?? 21), b.x_max ?? null, b.y_max ?? null, b.params ?? {});
      case "/api/align/matrix":
        return HF.substitutionMatrixExplorer(b.matrix ?? "blosum62");
      case "/api/blast/stats":
        return HF.karlinAltschulStats(+(b.raw_score ?? 50), +(b.query_length ?? 100), +(b.db_length ?? 5000000), b.program ?? "blastp", +(b.evalue_cutoff ?? 10));
      case "/api/design/inverse_fold":
        return inverseFoldingDesign(b.target_ss ?? "CCHHHHHHHHHCCCCEEEEECCCCEEEEECCCC", +(b.steps ?? 1000));
      case "/api/design/md":
        return simulateVerletMd(+(b.n_particles ?? 16), +(b.temperature ?? 1), +(b.steps ?? 200));
      case "/api/algo/aho_corasick":
        return ahoCorasickSearch(b.text || "", String(b.patterns || "").replace(/,/g, "\n").split(/\r?\n/).map((p) => p.trim()).filter(Boolean), !!b.case_sensitive);
      case "/api/algo/pathfind":
        return gridPathfinding(+(b.size ?? 16), b.walls ?? null, b.start ?? null, b.goal ?? null, b.algorithm ?? "astar");
      default:
        throw new Error(`Unsupported local endpoint: ${url}`);
    }
  }

  const api = { handle };
  if (typeof window !== "undefined") window.HelixForgeLocalEngine = api;
  if (typeof module !== "undefined" && module.exports) module.exports = api;
})();

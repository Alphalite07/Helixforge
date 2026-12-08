/* HelixForge Frontend Controller */

(() => {
  const $ = (id) => document.getElementById(id);
  let lastFoldedStructure = null;
  let viewer3d = null;
  let motifRawText = false;
  let customTspCities = null;
  let lastGibbsSteps = [];

  const MOD_META = {
    "mod-align": ["Dynamic Programming & Alignment", "Needleman-Wunsch, Smith-Waterman, Levenshtein Edit Distance, Word Diff & MSA"],
    "mod-blast": ["BLAST & K-mer Clustering", "HSP Seed Extension, Bit Score, E-value & MMseqs2-style Greedy Clustering"],
    "mod-genomics": ["Genomics, scRNA-seq & Volcano DE", "ORFs, GC Skew, Virtual Gel, CRISPR gRNA, FASTQ QC, PCA & Volcano Plot"],
    "mod-hmm": ["Hidden Markov Models", "Viterbi Trellis, Forward-Backward Posteriors, Baum-Welch EM & Non-Bio Regimes"],
    "mod-motif": ["Gibbs Sampling & EM Motif Finder", "Step-by-Step Predictive Update Inspector, PWM & Sequence Logo"],
    "mod-mc": ["Monte Carlo & MCMC Sandbox", "HP Folding, Gillespie SSA, TSP Annealing, 2D Ising, Monte Carlo Pi & 2D MCMC"],
    "mod-alphafold": ["AlphaFold 3 & Variant DMS", "pLDDT, pTM, ipTM Interface Matrix, Clickable PAE & 20xL Mutational Scanning"],
    "mod-chimerax": ["ChimeraX 3D Studio & Docking", "WebGL 3Dmol Viewport, MatchMaker Kabsch RMSD, KVFinder Pockets & Ligand Docking"],
    "mod-phylo": ["Phylogenetics & Selection", "UPGMA / Neighbor-Joining Trees, Language Cognate Sandbox & Nei-Gojobori dN/dS"],
    "mod-rna-asm": ["RNA Folding, De Bruijn & BWT", "Zuker/Nussinov MFE Arcs, De Bruijn Contigs & BWT Cyclic Matrix"],
    "mod-pop-chem": ["PopGen & Cheminformatics", "Hardy-Weinberg Equilibrium, Wright-Fisher Drift & SMILES Lipinski Rules"],
    "mod-ngs": ["NGS Variants, GWAS & Epigenomics", "Read Pileup VCF Caller, Manhattan/Q-Q Plot & ChIP-seq Peak Calling"],
    "mod-systems": ["Systems Biology: FBA & ODEs", "Central Carbon Flux Balance Analysis & RK4 Dynamical Systems"],
    "mod-algolab": ["CS & Graph Algorithms Lab", "Aho-Corasick Multi-Pattern Automaton & A* vs Dijkstra Pathfinding"],
    "mod-docs": ["Documentation & Example Cookbook", "Interactive Algorithm Explanations, Equations & 1-Click Worked Examples"],
  };

  function showErr(msg) {
    const el = $("global-err");
    if (!msg) { el.style.display = "none"; el.textContent = ""; return; }
    el.style.display = "block";
    el.textContent = msg;
  }

  async function apiPost(url, payload) {
    showErr("");
    const resp = await fetch(url, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload),
    });
    const json = await resp.json();
    if (!resp.ok || !json.ok) throw new Error(json.error || `Request failed (${resp.status})`);
    return json.data;
  }

  function renderStats(el, items) {
    el.innerHTML = items.map(([k, v]) => `<div class="stat-box"><div class="stat-label">${k}</div><div class="stat-val">${v}</div></div>`).join("");
  }

  function switchModule(modId) {
    document.querySelectorAll(".nav-btn").forEach((b) => b.classList.toggle("active", b.dataset.mod === modId));
    document.querySelectorAll(".module-view").forEach((v) => v.classList.toggle("active", v.id === modId));
    const [t, s] = MOD_META[modId] || [modId, ""];
    $("topbar-title").textContent = t;
    $("topbar-sub").textContent = s;
    showErr("");
    if (modId === "mod-chimerax" && viewer3d && !viewer3d.structure) {
      loadSampleStructure("1UBQ_AF");
    }
  }

  document.querySelectorAll(".nav-btn").forEach((btn) => btn.addEventListener("click", () => switchModule(btn.dataset.mod)));

  document.querySelectorAll(".subtabs").forEach((grp) => {
    const parent = grp.parentElement;
    grp.querySelectorAll(".subtab").forEach((tab) => {
      tab.addEventListener("click", () => {
        grp.querySelectorAll(".subtab").forEach((t) => t.classList.remove("active"));
        tab.classList.add("active");
        const target = tab.dataset.tab;
        parent.querySelectorAll(":scope > .tab-pane").forEach((p) => { p.style.display = p.id === target ? "block" : "none"; });
      });
    });
  });

  // 1. ALIGNMENT & DP INSPECTOR
  $("aln-mode-bio").addEventListener("click", () => {
    $("aln-mode-bio").classList.add("active"); $("aln-mode-word").classList.remove("active");
    $("aln-s1").value = "HEAGAWGHEE"; $("aln-s2").value = "PAWHEAE";
    $("aln-matrix").value = "blosum62"; $("aln-token-mode").value = "char";
  });
  $("aln-mode-word").addEventListener("click", () => {
    $("aln-mode-word").classList.add("active"); $("aln-mode-bio").classList.remove("active");
    $("aln-s1").value = "INTENTION"; $("aln-s2").value = "EXECUTION";
    $("aln-matrix").value = "identity"; $("aln-token-mode").value = "char";
  });
  $("btn-aln-word-preset").addEventListener("click", () => {
    $("aln-mode-word").classList.add("active"); $("aln-mode-bio").classList.remove("active");
    $("aln-s1").value = "the quick brown fox jumps over the lazy dog";
    $("aln-s2").value = "the fast brown fox leaps over a very lazy dog";
    $("aln-matrix").value = "identity"; $("aln-token-mode").value = "word";
  });

  async function runPairwise(mode) {
    try {
      const payload = {
        seq1: $("aln-s1").value,
        seq2: $("aln-s2").value,
        matrix: $("aln-matrix").value,
        token_mode: $("aln-token-mode").value,
        gap_open: parseInt($("aln-gap-open").value, 10),
        gap_extend: parseInt($("aln-gap-ext").value, 10),
        gap_penalty: parseInt($("aln-gap-open").value, 10),
        affine: mode === "affine",
        levenshtein: mode === "lev",
      };
      const url = mode === "local" ? "/api/align/local" : "/api/align/global";
      const d = await apiPost(url, payload);
      renderStats($("aln-stats"), [
        [mode === "lev" ? "Edit Distance" : "Score", d.score],
        ["Identity", `${d.identity_pct}%`],
        ["Gaps / Len", `${d.gaps} / ${d.length}`],
      ]);
      $("aln-output").textContent = `${d.algorithm}\n\nA: ${d.aligned_seq1}\n   ${d.midline}\nB: ${d.aligned_seq2}`;
      $("aln-cell-formula").innerHTML = "Click any cell in the DP matrix below to inspect <code>Diag</code>, <code>Up</code>, and <code>Left</code> arithmetic.";
      BioViz.renderDPMatrix($("aln-viz"), d.dp_matrix, d.tokens1, d.tokens2, d.traceback, d.cell_details, (r, c, det) => {
        $("aln-cell-formula").innerHTML = `<b>Cell (${r}, ${c})</b> = <code>${d.dp_matrix[r][c]}</code> &mdash; ${det ? det.formula : ""}`;
      });
    } catch (e) { showErr(e.message); }
  }

  $("btn-nw").addEventListener("click", () => runPairwise("linear"));
  $("btn-nw-affine").addEventListener("click", () => runPairwise("affine"));
  $("btn-sw").addEventListener("click", () => runPairwise("local"));
  $("btn-lev").addEventListener("click", () => runPairwise("lev"));

  $("btn-dot").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/align/dotplot", { seq1: $("aln-s1").value, seq2: $("aln-s2").value, window: 3, threshold: 2 });
      renderStats($("aln-stats"), [["Forward Hits", d.forward_points.length], ["Reverse Hits", d.reverse_points.length], ["Window", d.window]]);
      $("aln-output").textContent = `Dot Plot (${d.seq1.length} x ${d.seq2.length})`;
      BioViz.renderScatterPlot($("aln-viz"), [
        ...d.forward_points.map(([x, y]) => ({ x, y, color: "#10b981", r: 2.4 })),
        ...d.reverse_points.map(([x, y]) => ({ x, y, color: "#f43f5e", r: 2.0, opacity: 0.65 })),
      ], { minX: 0, maxX: d.seq1.length, minY: 0, maxY: d.seq2.length, xLabel: "Seq A", yLabel: "Seq B" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-msa").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/align/msa", { sequences: $("msa-input").value, matrix: "blosum62" });
      $("msa-out").textContent = d.aligned.map((r) => `${r.name.padEnd(14).slice(0, 14)}  ${r.aligned}`).join("\n") + `\n${"Consensus".padEnd(14)}  ${d.consensus}`;
      BioViz.renderLineChart($("msa-cons-viz"), [{ label: "Conservation", color: "#3b82f6", points: d.conservation.map((v, i) => [i + 1, v]) }], { minY: 0, maxY: 1.05, xLabel: "Alignment Column" });
    } catch (e) { showErr(e.message); }
  });

  // 2. BLAST & K-MER CLUSTERING
  $("btn-blast-dna").addEventListener("click", () => {
    $("blast-prog").value = "blastn";
    $("blast-query").value = "AGAGTCCAACCAACAGAATCTATTGTTAGATTTCCTAATATTACAAACTTGTGCCCTTTTGGTGAAGTTTTTAACGCCACCAGATTTGCATCTGTTTATGCTTGGAACAGGAAGAGAATCAGCAACTGTGTTGCTGATTATTCTGTCCTATATAATTCCGCATCATTTTCCACTTTTAAGTGTTATGGAGTGTCTCCTAC";
  });

  $("btn-blast").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/blast", { query: $("blast-query").value, program: $("blast-prog").value, custom_db_fasta: $("blast-db").value, evalue_cutoff: parseFloat($("blast-eval").value || "10") });
      if (!d.hits.length) { $("blast-table-wrap").innerHTML = "No hits below E-value cutoff."; $("blast-aln-detail").textContent = ""; return; }
      let tbl = `<table class="data-table"><thead><tr><th>Subject</th><th>Description</th><th>Bit Score</th><th>E-Value</th><th>Identity</th><th>Query Span</th></tr></thead><tbody>`;
      d.hits.forEach((h, i) => { tbl += `<tr style="cursor:pointer" data-hit="${i}"><td><b>${h.id}</b></td><td>${h.title}</td><td>${h.bit_score}</td><td>${h.e_value}</td><td>${h.identity_pct}%</td><td>${h.query_start}..${h.query_end}</td></tr>`; });
      tbl += `</tbody></table>`;
      $("blast-table-wrap").innerHTML = tbl;
      const showHit = (h) => {
        $("blast-aln-detail").textContent = `>${h.id} ${h.title} (len=${h.subject_length})\nBit Score: ${h.bit_score} | E-value: ${h.e_value} | Identity: ${h.identity_pct}% | Seeds: ${h.seed_hits}\n\nQuery (${h.query_start}-${h.query_end}): ${h.aligned_query}\n${" ".repeat(14 + String(h.query_start).length + String(h.query_end).length)}${h.midline}\nSbjct (${h.subject_start}-${h.subject_end}): ${h.aligned_subject}`;
      };
      showHit(d.hits[0]);
      $("blast-table-wrap").querySelectorAll("tr[data-hit]").forEach((tr) => tr.addEventListener("click", () => showHit(d.hits[parseInt(tr.dataset.hit, 10)])));
    } catch (e) { showErr(e.message); }
  });

  $("btn-kclust").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/omics/cluster", { sequences: $("kclust-seqs").value, k: parseInt($("kclust-k").value, 10), min_jaccard: parseFloat($("kclust-jac").value) });
      $("kclust-out").textContent = `Clusters: ${d.num_clusters} (k=${d.k}, min_jaccard=${d.min_jaccard})\n\n` +
        d.clusters.map((c, i) => `Cluster ${i + 1} [Rep: ${c.representative}, size=${c.size}]:\n  ` + c.members.map((m) => `${m.name} (len=${m.length}, sim=${m.jaccard})`).join(", ")).join("\n\n");
    } catch (e) { showErr(e.message); }
  });

  // 3. HMM
  let hmmPresetsCache = null;
  $("hmm-preset").addEventListener("change", async () => {
    if (!hmmPresetsCache) hmmPresetsCache = (await (await fetch("/api/samples")).json()).data.hmm_presets;
    const p = hmmPresetsCache[$("hmm-preset").value];
    if (p) $("hmm-seq").value = p.sample_seq;
  });

  $("btn-hmm-decode").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/hmm/decode", { preset: $("hmm-preset").value, sequence: $("hmm-seq").value });
      renderStats($("hmm-stats"), [["Viterbi LogP", d.viterbi_log_prob], ["Forward LogL", d.forward_log_likelihood], ["Segments", d.segments.length]]);
      $("hmm-segments").textContent = d.segments.map((s) => `[${s.start}..${s.end}] ${s.state.padEnd(11)} (${s.length}): ${s.subsequence}`).join("\n");
      $("hmm-trellis").textContent = "Viterbi Trellis (Step | Obs | Chosen | Log-Scores):\n" +
        d.trellis.map((tr) => `t=${String(tr.t).padStart(2)} ${tr.obs.padEnd(5)} -> ${tr.chosen_state.padEnd(10)} ${JSON.stringify(tr.scores)}`).join("\n");
      const series = d.states.map((st, idx) => ({ label: `P(${st})`, points: d.posterior.map((p, i) => [i + 1, p[st]]), color: ["#3b82f6", "#f43f5e", "#10b981"][idx % 3] }));
      BioViz.renderLineChart($("hmm-posterior-viz"), series, { minY: 0, maxY: 1.05, xLabel: "Observation Step t" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-hmm-casino-train").addEventListener("click", () => {
    $("hmm-train-seqs").value = "1 2 4 5 3 6 6 6 6 2 6 6 6 1 3 4 2\n5 1 3 2 4 6 6 6 5 6 6 6 6 2 1 3 4";
    $("hmm-train-states").value = "Fair,Loaded";
  });

  $("btn-hmm-train").addEventListener("click", async () => {
    try {
      const states = $("hmm-train-states").value.split(",").map((s) => s.trim()).filter(Boolean);
      const d = await apiPost("/api/hmm/train", { sequences: $("hmm-train-seqs").value, states, max_iter: parseInt($("hmm-train-iter").value, 10) });
      BioViz.renderLineChart($("hmm-train-viz"), [{ label: "Total Log-Likelihood", color: "#10b981", points: d.log_likelihood_history.map((v, i) => [i + 1, v]) }], { xLabel: "EM Iteration" });
      $("hmm-train-out").textContent = JSON.stringify({ start: d.learned_start, transitions: d.learned_trans, emissions: d.learned_emit }, null, 2);
    } catch (e) { showErr(e.message); }
  });

  $("btn-hmm-prof").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/hmm/profile", { aligned_sequences: $("hmm-prof-msa").value, query: $("hmm-prof-q").value });
      $("hmm-prof-out").textContent = `Match States: ${d.num_match_states} (Columns: ${d.match_columns.join(", ")})\nQuery Log-Odds Score: ${d.query_log_odds_score ?? "N/A"}\n\n${JSON.stringify(d.match_emissions, null, 2)}`;
    } catch (e) { showErr(e.message); }
  });

  // 4. MOTIF & GIBBS STEPPER
  $("motif-mode-bio").addEventListener("click", () => {
    motifRawText = false;
    $("motif-mode-bio").classList.add("active"); $("motif-mode-text").classList.remove("active");
    $("motif-seqs").value = "ATGCTATAAAAGCTTAGCTAGCTAG\nCGATCGATCATATAAAAGGCTAGCA\nTTTTGGGGCTATAAAATCCCGATCG\nACGTACGTACGTTATAAAAGACTGA\nGGGAAATTTCCCCTATAAAAGAGAT";
    $("motif-width").value = "8";
  });
  $("motif-mode-text").addEventListener("click", () => {
    motifRawText = true;
    $("motif-mode-text").classList.add("active"); $("motif-mode-bio").classList.remove("active");
    $("motif-seqs").value = "xyzERROR_404abcde\nqqqERROR_404zzzzz\nmmmERR0R_404ppppp\nkkkERROR_404mnopq";
    $("motif-width").value = "9";
  });

  function renderGibbsStep(idx) {
    const st = lastGibbsSteps[idx];
    if (!st) return;
    $("gibbs-step-lbl").textContent = `${st.iteration}/${lastGibbsSteps.length}`;
    $("gibbs-step-detail").innerHTML = `<b>Iteration ${st.iteration}</b>: Held out <code>Seq ${st.held_out_seq}</code>, scored all windows against (N-1) PWM, sampled pos <code>${st.chosen_start_1based}</code> (<code>${st.chosen_window}</code>) | IC = <code>${st.ic_bits} bits</code>`;
  }
  $("gibbs-step-slider").addEventListener("input", (e) => renderGibbsStep(parseInt(e.target.value, 10)));

  $("btn-motif").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/motif", { sequences: $("motif-seqs").value, method: $("motif-method").value, width: parseInt($("motif-width").value, 10), iterations: parseInt($("motif-iter").value, 10), raw_text: motifRawText });
      renderStats($("motif-stats"), [["Consensus", d.consensus], ["Info Content", `${d.total_information_bits} bits`], ["Method", d.algorithm.split(" ")[0]]]);
      BioViz.renderSequenceLogo($("motif-logo-viz"), d.logo);
      $("motif-sites").textContent = d.sites.map((s) => `Seq ${s.sequence_index} [${s.start}..${s.end}]  ${s.site}  (${s.llr_bits} bits)`).join("\n");
      BioViz.renderLineChart($("motif-conv-viz"), [{ label: "Information Content (bits)", color: "#8b5cf6", points: d.ic_history.map((v, i) => [i + 1, v]) }], { xLabel: "Sample Step" });
      if (d.step_trace && d.step_trace.length) {
        lastGibbsSteps = d.step_trace;
        $("gibbs-step-controls").style.display = "flex";
        $("gibbs-step-slider").max = String(lastGibbsSteps.length - 1);
        $("gibbs-step-slider").value = "0";
        renderGibbsStep(0);
      } else {
        $("gibbs-step-controls").style.display = "none";
      }
    } catch (e) { showErr(e.message); }
  });

  // 5. MONTE CARLO & NON-BIO SANDBOX
  $("btn-mc-fold").addEventListener("click", async () => {
    try {
      const [ts, te] = $("mc-hp-temps").value.split(",").map((x) => parseFloat(x.trim()));
      const d = await apiPost("/api/mc/fold", { sequence: $("mc-hp-seq").value, steps: parseInt($("mc-hp-steps").value, 10), temp_start: ts || 2.5, temp_end: te || 0.2 });
      renderStats($("mc-hp-stats"), [["Best Energy", d.best_energy], ["H-H Contacts", d.hh_contacts], ["Accept Rate", `${(d.acceptance_rate * 100).toFixed(1)}%`]]);
      BioViz.renderLatticeFold($("mc-hp-viz"), d);
      BioViz.renderLineChart($("mc-hp-trace"), [
        { label: "Current E", color: "#3b82f6", points: d.energy_trace.map((p) => [p.step, p.energy]) },
        { label: "Best E", color: "#f43f5e", points: d.energy_trace.map((p) => [p.step, p.best_energy]) },
      ], { xLabel: "MC Step" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-mc-ssa").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/mc/gillespie", { model: $("mc-ssa-model").value, t_max: parseFloat($("mc-ssa-tmax").value || "50") });
      BioViz.renderLineChart($("mc-ssa-viz"), d.species.map((sp) => ({ label: sp, points: d.trajectory.map((pt) => [pt.t, pt[sp]]) })), { xLabel: `Time (Events: ${d.total_events})`, height: 270 });
    } catch (e) { showErr(e.message); }
  });

  async function runTSP() {
    try {
      const [ts, te] = $("tsp-temps").value.split(",").map((x) => parseFloat(x.trim()));
      const d = await apiPost("/api/mc/tsp", { cities: customTspCities, num_cities: parseInt($("tsp-n").value, 10), steps: parseInt($("tsp-steps").value, 10), temp_start: ts || 120, temp_end: te || 0.2 });
      customTspCities = d.cities;
      renderStats($("tsp-stats"), [["Initial Len", d.initial_length], ["Best Len", d.best_length], ["Reduction", `${d.improvement_pct}%`]]);
      BioViz.renderTSPTour($("tsp-viz"), d.cities, d.best_tour, (pt) => { customTspCities.push(pt); BioViz.renderTSPTour($("tsp-viz"), customTspCities, null, null); });
      BioViz.renderLineChart($("tsp-trace"), [{ label: "Best Tour Length", color: "#10b981", points: d.trace.map((t) => [t.step, t.best_length]) }], { xLabel: "Annealing Step" });
    } catch (e) { showErr(e.message); }
  }
  $("btn-tsp-run").addEventListener("click", runTSP);
  $("btn-tsp-clear").addEventListener("click", () => { customTspCities = null; runTSP(); });

  $("btn-ising-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/mc/ising", { temperature: parseFloat($("ising-temp").value), size: parseInt($("ising-size").value, 10), sweeps: parseInt($("ising-sweeps").value, 10) });
      renderStats($("ising-stats"), [["|Magnetization|", d.final_magnetization], ["Energy/Spin", d.final_energy], ["Phase", d.temperature < 2.269 ? "Ordered" : "Disordered"]]);
      BioViz.renderIsingGrid($("ising-grid"), d.grid);
      BioViz.renderLineChart($("ising-trace"), [
        { label: "|Magnetization|", color: "#3b82f6", points: d.trace.map((p) => [p.sweep, p.abs_magnetization]) },
        { label: "Energy/Spin", color: "#f43f5e", points: d.trace.map((p) => [p.sweep, p.energy_per_spin]) },
      ], { xLabel: "MC Sweep" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-pi-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/mc/pi", { samples: parseInt($("pi-samples").value, 10) });
      renderStats($("pi-stats"), [["Pi Estimate", d.pi_estimate], ["Abs Error", d.abs_error], ["Inside / Total", `${d.inside_circle}/${d.samples}`]]);
      BioViz.renderScatterPlot($("pi-darts"), d.points.map(([x, y, hit]) => ({ x, y, color: hit ? "#10b981" : "#f43f5e", r: 2.2 })), { minX: -1, maxX: 1, minY: -1, maxY: 1, circleUnit: true, width: 320, height: 300 });
      BioViz.renderLineChart($("pi-trace"), [{ label: "Pi Estimate", color: "#8b5cf6", points: d.trace.map((t) => [t.n, t.pi_est]) }], { minY: 2.6, maxY: 3.6, refY: 3.14159, xLabel: "Samples (N)" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-mcmc2d-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/mc/mcmc2d", { target: $("mcmc2d-target").value, step_size: parseFloat($("mcmc2d-step").value), steps: parseInt($("mcmc2d-n").value, 10) });
      renderStats($("mcmc2d-stats"), [["Target", d.target], ["Accept Rate", `${(d.acceptance_rate * 100).toFixed(1)}%`], ["Samples", d.samples.length]]);
      BioViz.renderScatterPlot($("mcmc2d-viz"), [
        ...d.rejected.map(([x, y]) => ({ x, y, color: "#475569", r: 1.8, opacity: 0.45 })),
        ...d.samples.map(([x, y]) => ({ x, y, color: "#3b82f6", r: 2.4, opacity: 0.8 })),
      ], { xLabel: "x", yLabel: "y", height: 310 });
    } catch (e) { showErr(e.message); }
  });

  // 6. ALPHAFOLD 3 & VARIANT DMS
  function displayAF3(d) {
    lastFoldedStructure = d;
    const af3 = d.af3_metrics || {};
    renderStats($("af-stats"), [
      ["Mean pLDDT", d.plddt_mean],
      ["pTM", af3.ptm ?? "N/A"],
      ["ipTM (Interface)", af3.iptm ?? "Single Chain"],
    ]);
    const series = [{ label: "pLDDT", color: "#3b82f6", points: (d.backbone || []).map((b, i) => [i + 1, b.bfactor]) }];
    if (d.secondary_structure && d.secondary_structure.hydropathy) {
      series.push({ label: "Hydropathy (scaled)", color: "#f59e0b", points: d.secondary_structure.hydropathy.map((h, i) => [i + 1, 50 + h * 8]) });
      $("af-ss-out").textContent = `${d.prediction_mode}\nSS: ${d.secondary_structure.ss_string}\nH=${d.secondary_structure.helix_pct}% E=${d.secondary_structure.sheet_pct}% C=${d.secondary_structure.coil_pct}%`;
    } else {
      $("af-ss-out").textContent = `${d.source || d.title}\nChains: ${(d.chains || []).join(", ")} | Residues: ${d.residue_count}`;
    }
    BioViz.renderLineChart($("af-plddt-viz"), series, { minY: 0, maxY: 100, xLabel: "Residue Index" });
    const mat = d.pae_matrix || d.contact_map;
    BioViz.renderHeatmap($("af-pae-viz"), mat, d.pae_matrix ? "PAE (Å)" : "CA Distance (Å)", Boolean(d.pae_matrix), (r, c, val) => {
      $("af-pae-click-info").textContent = `Token (${r + 1}, ${c + 1}) -> ${val} Å`;
    });
    if (af3.interface_contacts && af3.interface_contacts.length) {
      $("af-iface-out").textContent = `Chain Pairwise ipTM: ${JSON.stringify(af3.pairwise_iptm)}\nInterface Contacts (${af3.interface_contacts.length}):\n` +
        af3.interface_contacts.slice(0, 10).map((c) => `${c.chain1}:${c.res1} <-> ${c.chain2}:${c.res2} (${c.distance_a} Å)`).join("\n");
    } else {
      $("af-iface-out").textContent = `pTM: ${af3.ptm ?? "N/A"} | Ranking Score: ${af3.ranking_score ?? "N/A"}`;
    }
  }

  $("btn-af-fold").addEventListener("click", async () => {
    try { displayAF3(await apiPost("/api/structure/fold", { sequence: $("af-seq").value })); } catch (e) { showErr(e.message); }
  });
  $("btn-af-fetch").addEventListener("click", async () => {
    try { displayAF3(await apiPost("/api/structure/alphafold", { uniprot_id: $("af-uniprot").value })); } catch (e) { showErr(e.message); }
  });
  $("btn-af3-complex").addEventListener("click", async () => {
    try { displayAF3(await apiPost("/api/structure/pdb", { pdb_id: "INSULIN_AB" })); } catch (e) { showErr(e.message); }
  });
  $("btn-af-send3d").addEventListener("click", () => {
    if (!lastFoldedStructure) { showErr("Predict or fetch a structure first."); return; }
    switchModule("mod-chimerax");
    loadParsedStructure(lastFoldedStructure);
  });

  $("btn-dms-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/structure/dms", { sequence: $("dms-seq").value });
      BioViz.renderHeatmap($("dms-viz"), d.matrix, "Pathogenicity (0=Benign, 1=Pathogenic)", true);
      $("dms-out").textContent = d.top_pathogenic_variants.map((v) => `${v.variant.padEnd(7)} [SS=${v.ss}]  Score=${v.pathogenicity}  (${v.classification})`).join("\n");
    } catch (e) { showErr(e.message); }
  });

  $("btn-inv-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/design/inverse_fold", { target_ss: $("inv-ss").value, steps: parseInt($("inv-steps").value, 10) });
      renderStats($("inv-stats"), [["Length", `${d.length} aa`], ["Score", d.design_score], ["SS Match", `${d.ss_compatibility_pct}%`]]);
      $("inv-out").textContent = `Target SS : ${d.target_ss}\nDesigned  : ${d.designed_sequence}`;
      BioViz.renderLineChart($("inv-viz"), [{ label: "Best Design Score", color: "#10b981", points: d.trace.map((p) => [p.step, p.best_score]) }], { xLabel: "Annealing Step" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-md-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/design/md", { n_particles: parseInt($("md-n").value, 10), temperature: parseFloat($("md-temp").value), steps: parseInt($("md-steps").value, 10) });
      BioViz.renderPolymerMD($("md-pos-viz"), d.final_positions, d.box_size);
      BioViz.renderLineChart($("md-en-viz"), [
        { label: "Kinetic", color: "#3b82f6", points: d.energy_trace.map((p) => [p.step, p.kinetic]) },
        { label: "Potential", color: "#f59e0b", points: d.energy_trace.map((p) => [p.step, p.potential]) },
        { label: "Total E", color: "#10b981", points: d.energy_trace.map((p) => [p.step, p.total]) },
      ], { xLabel: "Verlet MD Step" });
    } catch (e) { showErr(e.message); }
  });

  // 7. CHIMERAX 3D & DOCKING
  function initViewer() {
    viewer3d = new BioViz.Bio3DViewer($("cx-viewport"));
    $("viewer-backend-pill").textContent = viewer3d.use3Dmol ? "3D: WebGL (3Dmol)" : "3D: Local Engine";
  }

  function logCx(msg) {
    const el = $("cx-log");
    el.textContent += `\n> ${msg}`;
    el.scrollTop = el.scrollHeight;
  }

  function loadParsedStructure(d) {
    viewer3d.style = $("cx-style").value;
    viewer3d.colorMode = $("cx-color").value;
    viewer3d.setStructure(d);
    $("cx-struct-meta").textContent = `${d.title || "Structure"} | ${d.residue_count} res | ${d.atom_count} atoms`;
    BioViz.renderRamachandran($("cx-rama-viz"), d.ramachandran || []);
    BioViz.renderHeatmap($("cx-cmap-viz"), d.contact_map || [], "CA Contact Map (Å)", true);
    const chips = (d.backbone || []).slice(0, 140).map((b) => `<span class="aa-chip ss-${b.ss}" title="${b.chain}:${b.resname}${b.resseq} pLDDT=${b.bfactor}">${b.aa}</span>`).join("");
    $("cx-seq-strip").innerHTML = `<b>Sequence-Structure Sync</b> (click residue to select in 3D):<br/>${chips}`;
    $("cx-seq-strip").querySelectorAll(".aa-chip").forEach((chip, idx) => {
      chip.style.cursor = "pointer";
      chip.addEventListener("click", () => logCx(viewer3d.runCommand(`select :${d.backbone[idx].resseq}`)));
    });
  }

  async function loadSampleStructure(id) {
    try {
      const d = await apiPost("/api/structure/pdb", { pdb_id: id });
      loadParsedStructure(d);
      logCx(`Opened ${id} (${d.residue_count} residues)`);
    } catch (e) { showErr(e.message); }
  }

  async function detectPockets() {
    if (!viewer3d.structure) return;
    try {
      const d = await apiPost("/api/structure/pockets", { pdb: viewer3d.structure.pdb_text });
      viewer3d.showPockets(d.pockets);
      $("cx-pockets-out").textContent = d.pockets.length
        ? d.pockets.map((pk) => `Pocket #${pk.pocket_id}: Vol=${pk.volume_a3} Å³ | Druggability=${pk.druggability_score} | Center=${pk.centroid.join(",")} | Lining: ${pk.lining_residues.slice(0, 6).join(", ")}`).join("\n")
        : "No buried cavities detected at current probe resolution.";
      logCx(`KVFinder detected ${d.total_pockets} cavity/pockets.`);
    } catch (e) { showErr(e.message); }
  }

  $("btn-cx-load-sample").addEventListener("click", () => loadSampleStructure($("cx-sample").value));
  $("btn-cx-fetch-rcsb").addEventListener("click", () => { if ($("cx-rcsb").value.trim()) loadSampleStructure($("cx-rcsb").value.trim()); });
  $("btn-cx-pockets").addEventListener("click", detectPockets);
  $("cx-style").addEventListener("change", () => logCx(viewer3d.runCommand(`style ${$("cx-style").value}`)));
  $("cx-color").addEventListener("change", () => logCx(viewer3d.runCommand(`color ${$("cx-color").value}`)));
  $("btn-cx-spin").addEventListener("click", () => logCx(viewer3d.runCommand(viewer3d.spinning ? "spin off" : "spin on")));
  $("btn-cx-surface").addEventListener("click", () => logCx(viewer3d.runCommand(viewer3d.showSurface ? "surface off" : "surface on")));
  $("btn-cx-png").addEventListener("click", () => {
    const uri = viewer3d.exportPNG();
    if (!uri) return;
    const a = document.createElement("a"); a.href = uri; a.download = "helixforge-structure.png"; a.click();
  });

  $("cx-upload").addEventListener("change", (ev) => {
    const file = ev.target.files[0];
    if (!file) return;
    const reader = new FileReader();
    reader.onload = async () => {
      try { loadParsedStructure(await apiPost("/api/structure/pdb", { pdb_text: reader.result, title: file.name })); logCx(`Uploaded ${file.name}`); }
      catch (e) { showErr(e.message); }
    };
    reader.readAsText(file);
  });

  function execCxCmd() {
    const cmd = $("cx-cmd").value.trim();
    if (!cmd) return;
    if (cmd.toLowerCase().startsWith("open ")) loadSampleStructure(cmd.slice(5).trim());
    else if (cmd.toLowerCase().startsWith("kvfinder")) detectPockets();
    else logCx(viewer3d.runCommand(cmd));
    $("cx-cmd").value = "";
  }
  $("btn-cx-cmd").addEventListener("click", execCxCmd);
  $("cx-cmd").addEventListener("keydown", (e) => { if (e.key === "Enter") execCxCmd(); });

  $("btn-mm-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/structure/matchmaker", { pdb1: $("mm-pdb1").value, pdb2: $("mm-pdb2").value });
      renderStats($("mm-stats"), [["RMSD", `${d.rmsd_angstrom} Å`], ["TM-Score", d.tm_score], ["Aligned Res", d.aligned_residues]]);
      $("mm-out").textContent = `Optimal 3D Rotation Matrix (Horn Quaternion Kabsch):\n${d.rotation_matrix.map((r) => r.join("  ")).join("\n")}`;
      BioViz.renderLineChart($("mm-viz"), [{ label: "CA Displacement (Å)", color: "#f59e0b", points: d.per_residue_displacement.map((p) => [p.pos, p.ca_distance]) }], { xLabel: "Aligned Residue Index" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-dock-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/structure/docking", { pdb: $("dock-pdb").value, smiles: $("dock-smiles").value });
      renderStats($("dock-stats"), [
        ["Est. ΔG", `${d.estimated_affinity_kcal_mol} kcal/mol`],
        ["Est. Kd", `${d.estimated_kd_um} µM`],
        ["H-Bonds", d.hbond_partners],
        ["Hydrophobic", d.hydrophobic_contacts],
      ]);
      $("dock-out").textContent = JSON.stringify(d, null, 2);
    } catch (e) { showErr(e.message); }
  });

  // 8. GENOMICS, scRNA-seq PCA & VOLCANO
  $("btn-gen-dna").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/genomics/dna", { sequence: $("gen-dna-seq").value });
      renderStats($("gen-dna-stats"), [["Length", `${d.length} bp`], ["GC %", `${d.gc_pct}%`], ["Tm", `${d.tm_celsius} °C`], ["ORFs", d.orfs.length]]);
      $("gen-dna-orfs").textContent = (d.orfs.map((o) => `[${o.frame}] ${o.nt_start}..${o.nt_end} (${o.aa_length} aa): ${o.protein}`).join("\n") || "No ORFs found.") + `\n\nmRNA: ${d.mrna.slice(0, 80)}...`;
      BioViz.renderLineChart($("gen-dna-viz"), [
        { label: "GC %", color: "#3b82f6", points: d.gc_profile.map((p) => [p.pos, p.gc_pct]) },
        { label: "GC Skew (x50+50)", color: "#10b981", points: d.gc_profile.map((p) => [p.pos, 50 + p.gc_skew * 50]) },
      ], { minY: 0, maxY: 100, xLabel: "Position" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-gen-prot").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/genomics/protein", { sequence: $("gen-prot-seq").value });
      renderStats($("gen-prot-stats"), [["Length", `${d.length} aa`], ["Mw", `${d.molecular_weight_da} Da`], ["pI", d.isoelectric_point], ["GRAVY", d.gravy]]);
      $("gen-prot-out").textContent = `Charge pH 7: ${d.charge_at_ph7} | Ext Coeff: ${d.extinction_coeff_reduced}/${d.extinction_coeff_cystines}\n${JSON.stringify(d.composition)}`;
    } catch (e) { showErr(e.message); }
  });

  $("btn-gen-gel").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/genomics/digest", { sequence: $("gen-gel-seq").value });
      BioViz.renderAgaroseGel($("gen-gel-viz"), d.fragments_bp);
      $("gen-gel-out").textContent = `Fragments (bp): ${d.fragments_bp.join(", ")}\n\n` + d.cuts.map((c) => `${c.enzyme.padEnd(8)} (${c.recognition}) @ ${c.cut_position}`).join("\n");
    } catch (e) { showErr(e.message); }
  });

  $("btn-gen-crispr").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/genomics/crispr", { sequence: $("gen-crispr-seq").value, nuclease: $("gen-crispr-nuc").value });
      let tbl = `<table class="data-table"><thead><tr><th>Rank</th><th>Strand</th><th>Start</th><th>Spacer</th><th>PAM</th><th>GC%</th><th>Score</th></tr></thead><tbody>`;
      d.guides.forEach((g, i) => { tbl += `<tr><td>${i + 1}</td><td>${g.strand}</td><td>${g.start}</td><td style="font-family:monospace">${g.spacer}</td><td><b>${g.pam}</b></td><td>${g.gc_pct}%</td><td><b style="color:#10b981">${g.efficiency_score}</b></td></tr>`; });
      tbl += `</tbody></table>`;
      $("gen-crispr-out").innerHTML = tbl;
    } catch (e) { showErr(e.message); }
  });

  $("btn-gen-fastq").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/genomics/fastq", { fastq: $("gen-fastq-in").value });
      renderStats($("gen-fastq-stats"), [["Reads", d.num_reads], ["Max Len", d.max_length], ["Mean Phred", d.overall_mean_q], ["Mean GC%", `${d.overall_gc_pct}%`]]);
      BioViz.renderLineChart($("gen-fastq-viz"), [
        { label: "Mean Q", color: "#10b981", points: d.per_base_quality.map((p) => [p.pos, p.mean]) },
        { label: "Q25", color: "#f59e0b", points: d.per_base_quality.map((p) => [p.pos, p.q25]) },
      ], { minY: 0, maxY: 42, xLabel: "Base Position" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-pca-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/omics/pca", { preset: $("pca-preset").value, csv_text: $("pca-csv").value, k_clusters: parseInt($("pca-k").value, 10) });
      BioViz.renderScatterPlot($("pca-viz"), d.points.map((p) => ({
        x: p.pc1, y: p.pc2, group: p.cluster - 1, r: 4.0, tip: `${p.label} (Cluster ${p.cluster})`,
      })), { xLabel: `PC1 (${d.variance_explained_pct[0] || 0}% var)`, yLabel: `PC2 (${d.variance_explained_pct[1] || 0}% var)` });
      $("pca-out").textContent = `Samples: ${d.n_samples} | Features: ${d.n_features} | Variance Explained: ${d.variance_explained_pct.join("%, ")}%\n\n` +
        d.cluster_profiles.map((c) => `Cluster ${c.cluster} (n=${c.count}, Top=${c.top_marker}): ${JSON.stringify(c.means)}`).join("\n");
    } catch (e) { showErr(e.message); }
  });

  $("btn-volcano-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/omics/volcano", {});
      BioViz.renderScatterPlot($("volcano-viz"), d.genes.map((g) => ({
        x: g.log2_fc, y: g.neg_log10_p,
        color: g.status === "UP" ? "#f43f5e" : (g.status === "DOWN" ? "#3b82f6" : "#64748b"),
        r: 4, textLabel: g.status !== "NS" ? g.gene : "",
        tip: `${g.gene} (${g.pathway}): log2FC=${g.log2_fc}, FDR=${g.fdr}`,
      })), { vLines: [-1, 1], hLines: [1.3], xLabel: "log2 Fold Change", yLabel: "-log10(p-value)" });
      $("volcano-out").textContent = "Pathway Enrichment:\n" +
        d.pathways.map((p) => `${p.pathway.padEnd(22)} ${p.sig_genes}/${p.total_genes} sig (${Math.round(p.ratio * 100)}%)`).join("\n") +
        "\n\nTop Differentially Expressed Genes:\n" +
        d.genes.slice(0, 12).map((g) => `${g.gene.padEnd(8)} log2FC=${String(g.log2_fc).padStart(6)}  FDR=${g.fdr}  [${g.status}]`).join("\n");
    } catch (e) { showErr(e.message); }
  });

  // 9. PHYLOGENETICS
  $("btn-phylo-lang").addEventListener("click", () => {
    $("phylo-seqs").value = ">English\nFATHERMOTHERWATERONE\n>German\nVATTERMOTHERWASSERONE\n>Latin\nPATER_MATER_AQUA_UNUS\n>Spanish\nPADRE_MADRE_AGUA_UNO_\n>French\nPERE__MERE__EAU__UN__";
    $("phylo-model").value = "p_distance";
  });

  $("btn-phylo").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/phylo/tree", { sequences: $("phylo-seqs").value, method: $("phylo-method").value, model: $("phylo-model").value });
      BioViz.renderPhyloTree($("phylo-tree-viz"), d.tree);
      $("phylo-newick").textContent = `${d.method} (${d.model})\nNewick: ${d.newick}`;
    } catch (e) { showErr(e.message); }
  });

  $("btn-dnds").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/phylo/dnds", { cds1: $("dnds-s1").value, cds2: $("dnds-s2").value });
      $("dnds-out").textContent = `Codons: ${d.codons_compared} | dN=${d.dN} | dS=${d.dS} | dN/dS=${d.dN_dS}\nInterpretation: ${d.interpretation}`;
    } catch (e) { showErr(e.message); }
  });

  // 10. RNA FOLD, DE BRUIJN, BWT
  $("btn-rna-fold").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/rna/fold", { sequence: $("rna-seq").value });
      $("rna-out").textContent = `Seq: ${d.sequence}\nMFE: ${d.dot_bracket}  (${d.mfe_kcal_mol} kcal/mol, ${d.num_pairs} pairs)`;
      BioViz.renderRnaArcs($("rna-arc-viz"), d.sequence, d.pairs);
    } catch (e) { showErr(e.message); }
  });

  $("btn-dbg-text-preset").addEventListener("click", () => {
    $("dbg-raw").value = "true";
    $("dbg-k").value = "6";
    $("dbg-reads").value = "to_be_\no_be_o\nbe_or_\n_or_no\nr_not_\nnot_to\nt_to_b";
  });

  $("btn-dbg").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/assembly/debruijn", { reads: $("dbg-reads").value, k: parseInt($("dbg-k").value, 10), raw_text: $("dbg-raw").value === "true" });
      $("dbg-out").textContent = `k=${d.k} | Nodes=${d.num_nodes} | Edges=${d.num_edges} | N50=${d.n50}\n\nContigs:\n` + d.contigs.map((c, i) => `>Contig_${i + 1} (len=${c.length})\n${c}`).join("\n");
      BioViz.renderDeBruijnGraph($("dbg-viz"), d.nodes, d.edges);
    } catch (e) { showErr(e.message); }
  });

  $("btn-bwt").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/assembly/bwt", { text: $("bwt-text").value, pattern: $("bwt-pat").value, raw_text: $("bwt-raw").value === "true" });
      $("bwt-out").textContent = `BWT(L): ${d.bwt} (Runs: ${d.bwt_runs} vs Len: ${d.text_length})\nFirst(F): ${d.first_column}\nMatches: ${d.match_count} @ 1-based [${d.match_positions_1based.join(", ")}]\n\nBackward Search:\n` +
        d.fm_steps.map((s) => `char='${s.char}' -> [${s.top}, ${s.bottom}) (count=${s.range_size})`).join("\n");
      $("bwt-mat-out").textContent = d.bwt_matrix
        ? d.bwt_matrix.map((row, idx) => `${String(idx).padStart(2)} [SA=${String(d.suffix_array[idx]).padStart(2)}]  ${row[0]} | ${row.slice(1, -1)} | ${row[row.length - 1]}`).join("\n")
        : "Rotation matrix shown for strings <= 29 chars.";
    } catch (e) { showErr(e.message); }
  });

  // 11. POPGEN & CHEM
  $("btn-popgen").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/popgen/sim", { obs_aa: parseInt($("pop-aa").value, 10), obs_ab: parseInt($("pop-ab").value, 10), obs_bb: parseInt($("pop-bb").value, 10), pop_size: parseInt($("pop-n").value, 10), generations: parseInt($("pop-gen").value, 10), init_p: parseFloat($("pop-p").value) });
      $("pop-out").textContent = `HWE: p=${d.hwe.allele_p}, q=${d.hwe.allele_q}, chi2=${d.hwe.chi_square} (${d.hwe.in_equilibrium_p05 ? "In Equilibrium" : "Deviates p<0.05"})`;
      BioViz.renderLineChart($("pop-viz"), d.wright_fisher.trajectories.map((tr, i) => ({ label: `Rep ${i + 1}`, points: tr.map((v, g) => [g, v]) })), { minY: 0, maxY: 1, xLabel: "Generation" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-chem-caf").addEventListener("click", () => { $("chem-smiles").value = "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"; });
  $("btn-chem-pen").addEventListener("click", () => { $("chem-smiles").value = "CC1(C(N2C(S1)C(C2=O)NC(=O)CC3=CC=CC=C3)C(=O)O)C"; });
  $("btn-chem").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/chem/smiles", { smiles: $("chem-smiles").value });
      renderStats($("chem-stats"), [["Formula", d.formula], ["Mw", `${d.molecular_weight} Da`], ["Lipinski Ro5", d.lipinski_pass ? "PASS" : "FAIL"]]);
      $("chem-out").textContent = JSON.stringify(d, null, 2);
    } catch (e) { showErr(e.message); }
  });

  // 12. NGS, GWAS & EPIGENOMICS
  $("btn-ngs-vcf").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/ngs/variants", { reference: $("ngs-ref").value, reads: $("ngs-reads").value });
      renderStats($("ngs-vcf-stats"), [["Mapped Reads", `${d.mapped_reads}/${d.total_reads}`], ["Mean Depth", `${d.mean_depth}x`], ["Variants", d.variants_count]]);
      $("ngs-vcf-out").textContent = d.vcf_text;
      BioViz.renderLineChart($("ngs-cov-viz"), [{ label: "Read Depth", color: "#3b82f6", points: d.coverage_track.map((c) => [c.pos, c.depth]) }], { xLabel: "Reference Position" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-gwas-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/ngs/gwas", { n_snps: parseInt($("gwas-n").value, 10) });
      renderStats($("gwas-stats"), [["SNPs", d.total_snps], ["Lambda GC", d.lambda_gc], ["GW Sig (-log10p)", d.gw_significance_neglog10p]]);
      BioViz.renderManhattanPlot($("gwas-manhattan-viz"), d.snps, d.gw_significance_neglog10p);
      BioViz.renderScatterPlot($("gwas-qq-viz"), d.qq_plot.map((q) => ({ x: q.expected, y: q.observed, color: "#3b82f6", r: 2.8 })), { xLabel: "Expected -log10(p)", yLabel: "Observed -log10(p)", height: 220 });
      $("gwas-hits-out").textContent = "Top Associated Loci:\n" + d.top_hits.map((h) => `${h.rsid.padEnd(22)} chr${h.chr}  p=${h.p_value}  (-log10p=${h.neg_log10_p})`).join("\n");
    } catch (e) { showErr(e.message); }
  });

  $("btn-chip-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/ngs/chipseq", { length: parseInt($("chip-len").value, 10), z_thresh: parseFloat($("chip-z").value) });
      BioViz.renderLineChart($("chip-viz"), [{ label: "ChIP Coverage", color: "#10b981", points: d.signal.map((s) => [s.pos, s.coverage]) }], { xLabel: "Genomic Bin" });
      $("chip-out").textContent = `Background Mean: ${d.background_mean} | Peaks Called: ${d.peaks.length}\n\n` +
        d.peaks.map((pk) => `Peak #${pk.peak_id}: [${pk.start}..${pk.end}] Summit=${pk.summit} Max=${pk.max_signal} Z=${pk.z_score}`).join("\n");
    } catch (e) { showErr(e.message); }
  });

  // 13. SYSTEMS BIOLOGY: FBA & ODEs
  $("btn-fba-anaerobic").addEventListener("click", () => { $("fba-o2").value = "0"; $("btn-fba-run").click(); });
  $("btn-fba-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/systems/fba", { glucose_max: parseFloat($("fba-glc").value), oxygen_max: parseFloat($("fba-o2").value) });
      renderStats($("fba-stats"), [["ATP Flux", d.atp_flux], ["ATP / Glucose", d.atp_per_glucose], ["Lactate Secr.", d.lactate_secretion], ["O2 Consumed", d.oxygen_consumed]]);
      $("fba-out").textContent = `Metabolic Regime: ${d.regime}\n\nReaction Fluxes (mmol/gDW/h):\n` +
        d.reactions.map((r) => `${r.id.padEnd(10)} ${String(r.flux).padStart(7)}  | ${r.name}`).join("\n");
    } catch (e) { showErr(e.message); }
  });

  $("btn-ode-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/systems/ode", { model: $("ode-model").value, t_max: parseFloat($("ode-tmax").value) });
      BioViz.renderLineChart($("ode-viz"), d.species.map((sp) => ({ label: sp, points: d.trajectory.map((pt) => [pt.t, pt[sp]]) })), { xLabel: "Time t", height: 270 });
      $("ode-out").textContent = `RK4 Parameters: ${JSON.stringify(d.extra)}`;
    } catch (e) { showErr(e.message); }
  });

  // 14. CS & GRAPH ALGORITHMS LAB
  $("btn-ac-nonbio").addEventListener("click", () => {
    $("ac-text").value = "2026-12-08 WARN auth failed user=admin; ERROR SQL_INJECTION blocked; INFO ok; CRITICAL TOKEN_LEAK detected";
    $("ac-pats").value = "ERROR\nSQL_INJECTION\nTOKEN_LEAK\nWARN";
  });

  $("btn-ac-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/algo/aho_corasick", { text: $("ac-text").value, patterns: $("ac-pats").value });
      renderStats($("ac-stats"), [["Trie States", d.num_states], ["Total Matches", d.total_matches], ["Text Len", d.text_length]]);
      $("ac-out").textContent = `Pattern Counts: ${JSON.stringify(d.pattern_counts)}\n\nMatches:\n` +
        d.matches.map((m) => `[${m.start_1based}..${m.end_1based}] ${m.pattern}`).join("\n");
      $("ac-states-out").textContent = d.automaton_states.map((s) => `Node ${String(s.node).padStart(2)} ('${s.char}') -> fail:${s.fail_to}  out:${JSON.stringify(s.outputs)}`).join("\n");
    } catch (e) { showErr(e.message); }
  });

  let pfWalls = [[3, 5], [4, 5], [5, 5], [6, 5], [7, 5], [8, 5], [8, 6], [8, 7], [8, 8], [8, 9], [10, 10], [11, 10], [12, 10]];
  async function runPathfind() {
    try {
      const d = await apiPost("/api/algo/pathfind", { size: 16, walls: pfWalls, start: [1, 1], goal: [14, 14], algorithm: $("pf-algo").value });
      renderStats($("pf-stats"), [["Algorithm", d.algorithm.split(" ")[0]], ["Path Steps", d.path_length], ["Nodes Explored", d.nodes_explored]]);
      BioViz.renderGridPathfinding($("pf-viz"), 16, pfWalls, [1, 1], [14, 14], d.visited_order, d.path, (r, c) => {
        const idx = pfWalls.findIndex((w) => w[0] === r && w[1] === c);
        if (idx >= 0) pfWalls.splice(idx, 1); else pfWalls.push([r, c]);
        runPathfind();
      });
    } catch (e) { showErr(e.message); }
  }
  $("btn-pf-run").addEventListener("click", runPathfind);
  $("btn-pf-clear").addEventListener("click", () => { pfWalls = []; runPathfind(); });

  // 15. INTERACTIVE DOCS & EXAMPLES COOKBOOK
  const DOC_GUIDES = [
    {
      title: "Needleman-Wunsch, Smith-Waterman & Levenshtein",
      tags: "dp alignment bio word diff edit distance",
      summary: "Dynamic programming fills an (n+1)x(m+1) table where each cell picks max(Diag+sub, Up+gap, Left+gap). Click any DP cell to inspect the exact math.",
      bioAction: () => { switchModule("mod-align"); $("aln-mode-bio").click(); $("btn-nw").click(); },
      sandboxLabel: "Run Word-Level Text Diff",
      sandboxAction: () => { switchModule("mod-align"); $("btn-aln-word-preset").click(); $("btn-nw").click(); },
    },
    {
      title: "Hidden Markov Models (Viterbi, Forward-Backward, Baum-Welch)",
      tags: "hmm viterbi posterior baum-welch casino weather finance",
      summary: "Infers hidden states from noisy observations via Viterbi (argmax path) and Forward-Backward (marginal state posteriors). Baum-Welch learns parameters via EM.",
      bioAction: () => { switchModule("mod-hmm"); $("hmm-preset").value = "cpg_island"; $("hmm-preset").dispatchEvent(new Event("change")); setTimeout(() => $("btn-hmm-decode").click(), 120); },
      sandboxLabel: "Run Dishonest Casino Die",
      sandboxAction: () => { switchModule("mod-hmm"); $("hmm-preset").value = "dishonest_casino"; $("hmm-preset").dispatchEvent(new Event("change")); setTimeout(() => $("btn-hmm-decode").click(), 120); },
    },
    {
      title: "Gibbs Sampling & EM Motif Discovery",
      tags: "gibbs motif pwm logo sequence step",
      summary: "Iteratively holds out one sequence, builds a (N-1) PWM + background ratio, and samples a new motif position. Use the Step slider to inspect each draw.",
      bioAction: () => { switchModule("mod-motif"); $("motif-mode-bio").click(); $("btn-motif").click(); },
      sandboxLabel: "Run Noisy Log Pattern Discovery",
      sandboxAction: () => { switchModule("mod-motif"); $("motif-mode-text").click(); $("btn-motif").click(); },
    },
    {
      title: "Monte Carlo, Simulated Annealing & MCMC",
      tags: "monte carlo tsp ising pi mcmc folding gillespie",
      summary: "Metropolis-Hastings accepts uphill moves with probability exp(-dE/T). Includes HP protein folding, Gillespie SSA, TSP 2-opt, 2D Ising phase transitions (Tc=2.269), and Pi estimation.",
      bioAction: () => { switchModule("mod-mc"); $("btn-mc-fold").click(); },
      sandboxLabel: "Run TSP Simulated Annealing",
      sandboxAction: () => { switchModule("mod-mc"); document.querySelector('#mod-mc .subtab[data-tab="mc-tsp"]').click(); $("btn-tsp-run").click(); },
    },
    {
      title: "AlphaFold 3, Deep Mutational Scanning & Inverse Folding",
      tags: "alphafold iptm ptm plddt pae dms design md",
      summary: "Evaluates pLDDT confidence, pTM fold score, multi-chain ipTM interfaces, 20xL saturation mutagenesis pathogenicity, ProteinMPNN-style inverse folding, and Verlet MD.",
      bioAction: () => { switchModule("mod-alphafold"); $("btn-af-fold").click(); },
      sandboxLabel: "Run Inverse Folding Design",
      sandboxAction: () => { switchModule("mod-alphafold"); document.querySelector('#mod-alphafold .subtab[data-tab="af3-design-tab"]').click(); $("btn-inv-run").click(); },
    },
    {
      title: "ChimeraX 3D Studio, MatchMaker & Docking",
      tags: "chimerax 3d pdb rmsd kabsch kvfinder pocket docking",
      summary: "Interactive WebGL 3Dmol viewport + ChimeraX CLI, Kabsch quaternion RMSD/TM-score structural alignment, KVFinder 3D cavity detection, and ligand affinity scoring.",
      bioAction: () => { switchModule("mod-chimerax"); loadSampleStructure("1UBQ_AF"); },
      sandboxLabel: "Run Kabsch 3D MatchMaker",
      sandboxAction: () => { switchModule("mod-chimerax"); document.querySelector('#mod-chimerax .subtab[data-tab="cx-matchmaker-tab"]').click(); $("btn-mm-run").click(); },
    },
    {
      title: "NGS Variant Calling, GWAS Manhattan & ChIP-seq",
      tags: "ngs vcf pileup gwas manhattan qq chipseq peak",
      summary: "Calls SNPs with VAF & Phred quality in VCFv4.2 format, computes multi-chromosome GWAS Manhattan & Q-Q plots (lambda_GC), and calls MACS-style ChIP-seq peaks.",
      bioAction: () => { switchModule("mod-ngs"); $("btn-ngs-vcf").click(); },
      sandboxLabel: "Run GWAS Manhattan Plot",
      sandboxAction: () => { switchModule("mod-ngs"); document.querySelector('#mod-ngs .subtab[data-tab="ngs-gwas-tab"]').click(); $("btn-gwas-run").click(); },
    },
    {
      title: "Systems Biology (FBA) & RK4 Dynamical Systems",
      tags: "fba metabolism glycolysis ode rk4 repressilator lotka volterra",
      summary: "Solves steady-state metabolic flux balance (S*v=0) under glucose/oxygen bounds and integrates coupled ODEs with 4th-order Runge-Kutta (Repressilator, Kinetics, Predator-Prey).",
      bioAction: () => { switchModule("mod-systems"); $("btn-fba-run").click(); },
      sandboxLabel: "Run Lotka-Volterra Predator-Prey",
      sandboxAction: () => { switchModule("mod-systems"); document.querySelector('#mod-systems .subtab[data-tab="sys-ode-tab"]').click(); $("ode-model").value = "lotka_volterra"; $("btn-ode-run").click(); },
    },
    {
      title: "scRNA-seq PCA, Volcano DE, Aho-Corasick & A* Pathfinding",
      tags: "pca clustering volcano aho corasick astar dijkstra bwt debruijn",
      summary: "Exact covariance PCA + k-Means on scRNA-seq or Iris CSVs, Volcano DE plots, O(n+z) Aho-Corasick multi-pattern automata, and A* vs Dijkstra shortest-path mazes.",
      bioAction: () => { switchModule("mod-genomics"); document.querySelector('#mod-genomics .subtab[data-tab="gen-pca"]').click(); $("btn-pca-run").click(); },
      sandboxLabel: "Run A* Pathfinding Grid",
      sandboxAction: () => { switchModule("mod-algolab"); document.querySelector('#mod-algolab .subtab[data-tab="algo-pf-tab"]').click(); runPathfind(); },
    },
  ];

  function renderDocs(filter = "") {
    const q = filter.trim().toLowerCase();
    const list = DOC_GUIDES.filter((g) => !q || g.title.toLowerCase().includes(q) || g.tags.includes(q) || g.summary.toLowerCase().includes(q));
    const wrap = $("docs-cards");
    wrap.innerHTML = "";
    list.forEach((g) => {
      const card = document.createElement("div");
      card.className = "card";
      card.innerHTML = `<div class="card-title" style="margin-bottom:6px">${g.title}</div><div style="color:#9aa5b8;font-size:12.5px;margin-bottom:10px">${g.summary}</div><div class="btn-row"><button class="btn btn-sm doc-bio">Run Bio Example</button><button class="btn btn-violet btn-sm doc-sbx">${g.sandboxLabel}</button></div>`;
      card.querySelector(".doc-bio").addEventListener("click", g.bioAction);
      card.querySelector(".doc-sbx").addEventListener("click", g.sandboxAction);
      wrap.appendChild(card);
    });
  }
  $("docs-search").addEventListener("input", (e) => renderDocs(e.target.value));

  window.addEventListener("DOMContentLoaded", () => {
    initViewer();
    renderDocs();
    fetch("/api/health").then((r) => r.json()).then((j) => {
      if (j.ok) $("server-status").textContent = `Ready (${j.data.modules.length} Modules)`;
    }).catch(() => { $("server-status").textContent = "Offline"; });
  });
})();

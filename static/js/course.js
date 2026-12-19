/* HelixForge Courseware Layer
 * Course Tracks, Practice Challenges, Step Playback, Deep Links,
 * Lab Report Export, Command Palette Index & Shortcuts.
 * Works in both server mode and the zero-install standalone build.
 */
(() => {
  "use strict";

  const $ = (id) => document.getElementById(id);
  const esc = (s) => String(s ?? "").replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");

  const LS_DONE = "helixforge-course-done";
  const LS_CHAL = "helixforge-challenge-best";
  const LS_SPEED = "helixforge-playback-speed";

  const isStandalone = () => Boolean(window.HelixForgeLocalEngine);

  async function post(url, payload) {
    if (window.HelixForgeLocalEngine) return await window.HelixForgeLocalEngine.handle(url, payload || {});
    const resp = await fetch(url, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload || {}),
    });
    const json = await resp.json();
    if (!resp.ok || !json.ok) throw new Error(json.error || `Request failed (${resp.status})`);
    return json.data;
  }

  function val(id) {
    const el = $(id);
    return el ? el.value : "";
  }
  function num(id, fallback) {
    const v = parseFloat(val(id));
    return Number.isFinite(v) ? v : fallback;
  }

  /* ------------------------------------------------------------------ *
   * 1. COURSE TRACKS
   * ------------------------------------------------------------------ */
  const TRACK_ACCENTS = ["#1F6B67", "#B45A28", "#6B4E8E", "#2A5E8C"];

  const TRACKS = [
    {
      id: "track-1",
      title: "Track 1 — Sequence Alignment, Search & String Indexing",
      blurb:
        "Dynamic programming, substitution statistics, heuristic search and compressed indexes. The core of every read mapper and homology search pipeline.",
      units: [
        {
          mod: "mod-align",
          title: "Pairwise Alignment & Dynamic Programming",
          minutes: 90,
          preset: "Bio preset: HEAGAWGHEE vs PAWHEAE with BLOSUM62, then switch to Text / Edit Distance.",
          objectives: [
            "Write the Needleman–Wunsch recurrence and explain each of its three moves.",
            "Trace a Gotoh affine-gap alignment through the M, X and Y state tables.",
            "Explain why Smith–Waterman floors the matrix at zero.",
          ],
          action: () => {
            $("aln-mode-bio")?.click();
            $("btn-nw")?.click();
          },
        },
        {
          mod: "mod-blast",
          title: "BLAST, Bit Scores & Karlin–Altschul E-values",
          minutes: 75,
          preset: "Ubiquitin query against the built-in protein database, then the Karlin–Altschul calculator.",
          objectives: [
            "Describe seed, extend and refine in the BLAST heuristic.",
            "Convert a raw score to a bit score and an E-value.",
            "Predict how database size changes statistical significance.",
          ],
          action: () => {
            $("btn-blast")?.click();
          },
        },
        {
          mod: "mod-rna-asm",
          title: "Burrows–Wheeler Transform & FM-Index",
          minutes: 90,
          preset: "BANANA with pattern ANA, then the Inverse BWT decoder.",
          objectives: [
            "Build cyclic rotations and the sorted BWT matrix by hand.",
            "Apply LF-mapping to invert the transform in O(N).",
            "Run backward search with the C-table and Occ checkpoints.",
          ],
          action: () => {
            document.querySelector('#mod-rna-asm .subtab[data-tab="asm-bwt-tab"]')?.click();
            $("btn-bwt")?.click();
          },
        },
        {
          mod: "mod-algolab",
          title: "Aho–Corasick Automaton & A* vs Dijkstra",
          minutes: 60,
          preset: "DNA adapter patterns, then the 16×16 pathfinding grid.",
          objectives: [
            "Explain BFS failure links and the O(n + z) scan.",
            "Compare A* and Dijkstra on the same obstacle grid.",
            "State the conditions for an admissible heuristic.",
          ],
          action: () => {
            $("btn-ac-run")?.click();
          },
        },
      ],
    },
    {
      id: "track-2",
      title: "Track 2 — Probabilistic Models, Sampling & Statistical Physics",
      blurb:
        "Hidden state inference, stochastic search and Markov chain Monte Carlo. Includes convergence diagnostics that real analyses depend on.",
      units: [
        {
          mod: "mod-hmm",
          title: "Hidden Markov Models",
          minutes: 120,
          preset: "CpG island detector, then the By-Hand Arithmetic & Trellis workbench.",
          objectives: [
            "Decode a state path with Viterbi in log space.",
            "Compute Forward–Backward posterior state probabilities.",
            "Train transition and emission matrices with Baum–Welch EM.",
          ],
          action: () => {
            document.querySelector('#mod-hmm .subtab[data-tab="hmm-byhand"]')?.click();
          },
        },
        {
          mod: "mod-motif",
          title: "Gibbs Sampling & Motif Discovery",
          minutes: 90,
          preset: "4-Seq Lecture Demo, then Planted TATAWAWR with annealing.",
          objectives: [
            "Explain the held-out predictive update and why it avoids data leakage.",
            "Compute a log-odds PWM and interpret information content in bits.",
            "Justify Laplace pseudocounts and patience early stopping.",
          ],
          action: () => {
            $("btn-motif-lecture")?.click();
            $("btn-motif")?.click();
          },
        },
        {
          mod: "mod-mc",
          title: "Monte Carlo, MCMC & Statistical Physics",
          minutes: 150,
          preset: "Telegraph tau-leaping vs SSA, then 2D Ising at T ≈ 2.1.",
          objectives: [
            "Implement Metropolis acceptance and measure mixing.",
            "Compare exact SSA with Poisson tau-leaping.",
            "Read R-hat, ESS and HPD intervals as convergence evidence.",
          ],
          action: () => {
            document.querySelector('#mod-mc .subtab[data-tab="mc-ising"]')?.click();
            $("btn-ising-run")?.click();
          },
        },
        {
          mod: "mod-pop-chem",
          title: "Population Genetics & Wright–Fisher Drift",
          minutes: 60,
          preset: "Exact 1:2:1 Hardy–Weinberg, then the N=15 bottleneck.",
          objectives: [
            "Test genotype counts against Hardy–Weinberg equilibrium.",
            "Relate effective population size to fixation time.",
            "Explain why drift dominates in small populations.",
          ],
          action: () => {
            $("btn-pop-hwe-preset")?.click();
            $("btn-popgen")?.click();
          },
        },
      ],
    },
    {
      id: "track-3",
      title: "Track 3 — Structural Biology, Folding & Protein Engineering",
      blurb:
        "From torsion angles and contact maps to predicted confidence, cavity detection and sequence design.",
      units: [
        {
          mod: "mod-alphafold",
          title: "AlphaFold Confidence, DMS & Design",
          minutes: 120,
          preset: "Insulin A/B complex for ipTM and PAE, then a 20×L mutational scan.",
          objectives: [
            "Separate pLDDT (local) from PAE (pairwise) confidence.",
            "Interpret inter-domain PAE as an orientation uncertainty.",
            "Score a saturation mutagenesis matrix and rank variants.",
          ],
          action: () => {
            $("btn-af3-complex")?.click();
          },
        },
        {
          mod: "mod-chimerax",
          title: "Ramachandran, Contact Map & 3D Superposition",
          minutes: 90,
          preset: "1UBQ_AF sample, then MatchMaker against TIM_BARREL.",
          objectives: [
            "Read phi/psi clusters as secondary-structure evidence.",
            "Relate contact-map off-diagonal density to tertiary contacts.",
            "Interpret RMSD and TM-score after Kabsch superposition.",
          ],
          action: () => {
            $("btn-cx-load-sample")?.click();
          },
        },
        {
          mod: "mod-systems",
          title: "Phase Planes, Nullclines & Bistability",
          minutes: 90,
          preset: "Genetic toggle switch phase plane, then the Repressilator time course.",
          objectives: [
            "Locate nullclines and fixed points on a phase plane.",
            "Classify stable nodes against saddle points.",
            "Explain bistability and hysteresis in a toggle switch.",
          ],
          action: () => {
            document.querySelector('#mod-systems .subtab[data-tab="sys-ode-tab"]')?.click();
            if ($("ode-model")) $("ode-model").value = "genetic_toggle_switch";
            $("btn-phase-run")?.click();
          },
        },
        {
          mod: "mod-chimerax",
          title: "Pockets, Docking & Druggability",
          minutes: 60,
          preset: "Detect cavities on 1UBQ_AF, then score aspirin docking.",
          objectives: [
            "Describe voxel-probe cavity detection.",
            "Read an estimated ΔG and Kd as a relative ranking only.",
            "List the interactions that drive a docking score.",
          ],
          action: () => {
            document.querySelector('#mod-chimerax .subtab[data-tab="cx-docking-tab"]')?.click();
            $("btn-dock-run")?.click();
          },
        },
      ],
    },
    {
      id: "track-4",
      title: "Track 4 — Omics, NGS, Phylogenetics & Systems Biology",
      blurb:
        "Variant calling, association testing, dimensionality reduction, tree building and constraint-based metabolism.",
      units: [
        {
          mod: "mod-genomics",
          title: "Genomics, PCA & Differential Expression",
          minutes: 90,
          preset: "scRNA PBMC PCA with k=4, then the Volcano DE cohort.",
          objectives: [
            "Explain covariance PCA and Jacobi eigendecomposition.",
            "Interpret Benjamini–Hochberg FDR control.",
            "Read a volcano plot with fold-change and significance thresholds.",
          ],
          action: () => {
            document.querySelector('#mod-genomics .subtab[data-tab="gen-pca"]')?.click();
            $("btn-pca-run")?.click();
          },
        },
        {
          mod: "mod-ngs",
          title: "NGS Variant Calling & GWAS",
          minutes: 90,
          preset: "BRCA1 exon preset, then a 360-SNP Manhattan plot.",
          objectives: [
            "Compute VAF and genotype quality from a pileup.",
            "Use λ_GC to diagnose test-statistic inflation.",
            "Explain the genome-wide significance threshold 5×10⁻⁸.",
          ],
          action: () => {
            $("btn-ngs-brca-preset")?.click();
            $("btn-ngs-vcf")?.click();
          },
        },
        {
          mod: "mod-phylo",
          title: "Phylogenetics, dN/dS & Bayesian K2P",
          minutes: 120,
          preset: "NJ tree on the five taxa, then the 4-chain K2P MCMC.",
          objectives: [
            "Describe how UPGMA and NJ differ on unequal rates.",
            "Classify selection from an ω = dN/dS ratio.",
            "Read a joint posterior with R-hat and HPD intervals.",
          ],
          action: () => {
            $("btn-phylo")?.click();
          },
        },
        {
          mod: "mod-systems",
          title: "Metabolic Flux Balance Analysis",
          minutes: 60,
          preset: "Aerobic (O₂ = 20) against anaerobic (O₂ = 0).",
          objectives: [
            "State the steady-state constraint S·v = 0.",
            "Explain why aerobic yield exceeds fermentation yield.",
            "Identify the flux that limits ATP production.",
          ],
          action: () => {
            document.querySelector('#mod-systems .subtab[data-tab="sys-fba-tab"]')?.click();
            $("btn-fba-run")?.click();
          },
        },
      ],
    },
  ];

  function loadJSON(key, fallback) {
    try {
      return JSON.parse(localStorage.getItem(key) || "null") ?? fallback;
    } catch (_) {
      return fallback;
    }
  }
  function saveJSON(key, value) {
    try {
      localStorage.setItem(key, JSON.stringify(value));
    } catch (_) {}
  }

  function renderCourseTracks() {
    const host = $("course-tracks");
    if (!host) return;
    const done = loadJSON(LS_DONE, {});
    const total = TRACKS.reduce((n, t) => n + t.units.length, 0);
    const complete = Object.values(done).filter(Boolean).length;
    const pct = total ? (complete / total) * 100 : 0;

    host.innerHTML =
      `<div class="course-progress">
        <div class="course-progress-head">
          <span><b>Overall progress</b> · ${complete} of ${total} units complete</span>
          <span class="badge badge-neutral">${pct.toFixed(0)}%</span>
        </div>
        <div class="progress-track"><div class="progress-fill" style="width:${pct.toFixed(1)}%"></div></div>
        <div class="course-progress-note">
          Progress is stored locally in this browser.
          <button class="link-btn" id="course-export-md">Export Portfolio (MD)</button> ·
          <button class="link-btn" id="course-export-json">Export Progress (JSON)</button> ·
          <button class="link-btn" id="course-import-json">Import Progress (JSON)</button> ·
          <button class="link-btn" id="course-reset">Reset progress</button>
          <input type="file" id="course-import-file" accept=".json,application/json" style="display:none" />
        </div>
      </div>` +
      TRACKS.map((track, ti) => {
        const tDone = track.units.filter((_, ui) => done[`${track.id}:${ui}`]).length;
        const accent = TRACK_ACCENTS[ti % TRACK_ACCENTS.length];
        const minutes = track.units.reduce((n, u) => n + u.minutes, 0);
        const nextIdx = track.units.findIndex((_, ui) => !done[`${track.id}:${ui}`]);
        const nextUnit = nextIdx >= 0 ? track.units[nextIdx] : null;
        return `<div class="track-card" data-track="${track.id}" style="--track-accent:${accent}">
          <div class="track-head">
            <div>
              <div class="mod-eyebrow">University-style study track ${ti + 1}</div>
              <h3>${esc(track.title)}</h3>
              <p>${esc(track.blurb)}</p>
              <div class="track-chip-row">
                <span class="track-chip accent">${track.units.length} units</span>
                <span class="track-chip">≈ ${Math.round(minutes / 60)} h total</span>
                <span class="track-chip">${tDone === track.units.length ? "Track complete" : `${minutes - track.units.filter((_, ui) => done[`${track.id}:${ui}`]).reduce((n, u) => n + u.minutes, 0)} min left`}</span>
              </div>
            </div>
            <span class="badge ${tDone === track.units.length ? "badge-ok" : "badge-neutral"}">${tDone}/${track.units.length}</span>
          </div>
          ${nextUnit ? `<div class="continue-cue"><strong>Continue learning →</strong><span class="card-hint">Next: ${esc(nextUnit.title)} · ${nextUnit.minutes} min</span><span class="continue-row"><button class="btn btn-sm" data-open-next="${ti}:${nextIdx}">Open next unit</button></span></div>` : `<div class="continue-cue"><strong>Track complete ✓</strong><span class="card-hint">All ${track.units.length} units are marked complete.</span></div>`}
          <div class="unit-list">
            ${track.units
              .map((u, ui) => {
                const key = `${track.id}:${ui}`;
                const checked = Boolean(done[key]);
                return `<div class="unit-card ${checked ? "unit-done" : ""}">
                  <label class="unit-check">
                    <input type="checkbox" data-unit="${key}" ${checked ? "checked" : ""} />
                    <span>Complete</span>
                  </label>
                  <div class="unit-body">
                    <div class="unit-title">${esc(u.title)}</div>
                    <div class="unit-meta">Module: <code>${esc(u.mod)}</code> · <span class="track-chip">≈ ${u.minutes} min</span></div>
                    <div class="unit-obj"><b>Learning objectives</b><ul>${u.objectives.map((o) => `<li>${esc(o)}</li>`).join("")}</ul></div>
                    <div class="unit-preset"><b>Recommended preset:</b> ${esc(u.preset)}</div>
                    <div class="btn-row">
                      <button class="btn btn-sm" data-open="${esc(u.mod)}">Open module</button>
                      <button class="btn btn-secondary btn-sm" data-run="${ti}:${ui}">Run preset</button>
                    </div>
                  </div>
                </div>`;
              })
              .join("")}
          </div>
        </div>`;
      }).join("");

    host.querySelectorAll('input[data-unit]').forEach((cb) => {
      cb.addEventListener("change", () => {
        const state = loadJSON(LS_DONE, {});
        state[cb.dataset.unit] = cb.checked;
        saveJSON(LS_DONE, state);
        renderCourseTracks();
      });
    });
    host.querySelectorAll("button[data-open]").forEach((btn) => {
      btn.addEventListener("click", () => openModule(btn.dataset.open));
    });
    host.querySelectorAll("button[data-open-next]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const [ti, ui] = btn.dataset.openNext.split(":").map(Number);
        const unit = TRACKS[ti]?.units[ui];
        if (!unit) return;
        openModule(unit.mod);
        setTimeout(() => {
          try {
            unit.action();
          } catch (_) {}
        }, 180);
      });
    });
    host.querySelectorAll("button[data-run]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const [ti, ui] = btn.dataset.run.split(":").map(Number);
        const unit = TRACKS[ti]?.units[ui];
        if (!unit) return;
        openModule(unit.mod);
        setTimeout(() => {
          try {
            unit.action();
          } catch (_) {}
        }, 180);
      });
    });
    $("course-export-md")?.addEventListener("click", exportCoursePortfolioMarkdown);
    $("course-export-json")?.addEventListener("click", exportCourseProgressJson);
    $("course-import-json")?.addEventListener("click", () => $("course-import-file")?.click());
    $("course-import-file")?.addEventListener("change", (ev) => {
      const f = ev.target.files?.[0];
      if (f) importCourseProgressJson(f);
      ev.target.value = "";
    });
    $("course-reset")?.addEventListener("click", () => {
      saveJSON(LS_DONE, {});
      renderCourseTracks();
    });
  }

  function exportCoursePortfolioMarkdown() {
    const done = loadJSON(LS_DONE, {});
    const chal = loadJSON(LS_CHAL, {});
    const totalUnits = TRACKS.reduce((n, t) => n + t.units.length, 0);
    const completedUnits = Object.values(done).filter(Boolean).length;
    const chalKeys = Object.keys(CHALLENGES);
    const passedChals = chalKeys.filter((k) => chal[k]?.pass).length;
    const lines = [
      "# HelixForge v1.2 — Student Course Portfolio",
      "",
      `- **Generated (UTC):** ${new Date().toISOString()}`,
      `- **Engine Mode:** ${isStandalone() ? "Standalone Offline JS" : "Python / Tornado Server"}`,
      `- **Course Units Completed:** ${completedUnits} / ${totalUnits} (${totalUnits ? Math.round((completedUnits / totalUnits) * 100) : 0}%)`,
      `- **Practice Challenges Passed:** ${passedChals} / ${chalKeys.length}`,
      "",
      "## 1. Study Track Completion",
      "",
    ];
    TRACKS.forEach((track) => {
      lines.push(`### ${track.title}`);
      track.units.forEach((u, ui) => {
        const mark = done[`${track.id}:${ui}`] ? "x" : " ";
        lines.push(`- [${mark}] **${u.title}** (\`${u.mod}\`, ~${u.minutes} min)`);
      });
      lines.push("");
    });
    lines.push("## 2. Practice Challenge Scores", "", "| Module | Challenge | Best Score | Status |", "|---|---|---|---|");
    chalKeys.forEach((k) => {
      const c = CHALLENGES[k];
      const rec = chal[k];
      const scoreStr = rec ? `${rec.points}/${rec.max}` : "Not attempted";
      const statusStr = rec ? (rec.pass ? "Passed" : "In progress") : "—";
      lines.push(`| \`${k}\` | ${c.title} | ${scoreStr} | ${statusStr} |`);
    });
    lines.push("");
    const blob = new Blob([lines.join("\n")], { type: "text/markdown;charset=utf-8" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = "helixforge-course-portfolio.md";
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 4000);
    toast("Course Portfolio exported as Markdown.");
  }

  function exportCourseProgressJson() {
    const payload = {
      schema: "helixforge.course.v1.2",
      version: "1.2.0",
      engine_mode: isStandalone() ? "standalone_js" : "python_tornado",
      exported_at_utc: new Date().toISOString(),
      done: loadJSON(LS_DONE, {}),
      challenges: loadJSON(LS_CHAL, {}),
    };
    const blob = new Blob([JSON.stringify(payload, null, 2)], { type: "application/json;charset=utf-8" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = "helixforge-course-progress.json";
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 4000);
    toast("Course progress exported as JSON.");
  }

  function importCourseProgressJson(file) {
    const reader = new FileReader();
    reader.onload = () => {
      try {
        const data = JSON.parse(String(reader.result || "{}"));
        if (!data || typeof data !== "object" || (!data.done && !data.challenges)) {
          throw new Error("Invalid HelixForge progress JSON.");
        }
        if (data.done && typeof data.done === "object") saveJSON(LS_DONE, data.done);
        if (data.challenges && typeof data.challenges === "object") saveJSON(LS_CHAL, data.challenges);
        renderCourseTracks();
        toast("Course progress restored from JSON.");
      } catch (e) {
        toast(`Import failed: ${e.message}`);
      }
    };
    reader.readAsText(file);
  }

  function openModule(modId) {
    document.querySelector(`.nav-btn[data-mod="${modId}"]`)?.click();
  }

  /* ------------------------------------------------------------------ *
   * 2. PRACTICE CHALLENGES
   * ------------------------------------------------------------------ */
  function norm(s) {
    return String(s ?? "").trim().toUpperCase().replace(/\s+/g, " ");
  }
  function same(a, b) {
    return norm(a) === norm(b);
  }

  const CHALLENGES = {
    "mod-align": {
      title: "Challenge 1 — DP cell score and traceback move",
      brief:
        "Use the sequences and the substitution matrix in the left panel. Predict one cell of the global Needleman–Wunsch matrix before you run it, then check your arithmetic.",
      fields: [
        { key: "row", label: "Row i (1-based, first residue = 1)", placeholder: "3" },
        { key: "col", label: "Column j (1-based)", placeholder: "4" },
        { key: "score", label: "DP[i][j] score", placeholder: "0" },
        { key: "move", label: "Chosen move: D (diag), U (up) or L (left)", placeholder: "D" },
      ],
      hints: [
        "The recurrence is DP[i][j] = max(diag, up, left). Diag adds the BLOSUM62 score of the two residues.",
        "Row 0 and Column 0 are gap penalties: i × gap_open and j × gap_open.",
        "Count residues from 1, not from the matrix border. DP[i][j] uses A[i-1] and B[j-1].",
      ],
      explain:
        "equation at the module guide: DP[i][j] = max(DP[i-1][j-1] + s(Aᵢ,Bⱼ), DP[i-1][j] + g, DP[i][j-1] + g). Ties resolve to diag, then up, then left.",
      async check(v) {
        const r = parseInt(v.row, 10);
        const c = parseInt(v.col, 10);
        if (!Number.isFinite(r) || !Number.isFinite(c)) throw new Error("Enter a row and a column.");
        const d = await post("/api/align/global", {
          seq1: val("aln-s1"),
          seq2: val("aln-s2"),
          matrix: val("aln-matrix") || "blosum62",
          token_mode: val("aln-token-mode") || "char",
          gap_open: num("aln-gap-open", -5),
          gap_extend: num("aln-gap-ext", -1),
          affine: false,
        });
        const dp = d.dp_matrix;
        const details = d.cell_details || [];
        if (!dp || r < 0 || c < 0 || r >= dp.length || c >= dp[0].length) {
          throw new Error(`Cell (${r}, ${c}) is outside the ${dp ? dp.length : 0} × ${dp ? dp[0].length : 0} matrix.`);
        }
        const dirMap = { diag: "D", up: "U", left: "L", init: "START" };
        const truthDir = dirMap[details[r]?.[c]?.dir] || "?";
        const scoreOk = Number(v.score) === dp[r][c];
        const moveOk = norm(v.move).startsWith(truthDir);
        const points = (scoreOk ? 1 : 0) + (moveOk ? 1 : 0);
        return {
          points,
          max: 2,
          pass: points === 2,
          detail:
            `DP[${r}][${c}] = <b>${dp[r][c]}</b> and the chosen move is <b>${truthDir}</b>. ` +
            (scoreOk ? "Score correct. " : "Score differs. ") +
            (moveOk ? "Move correct." : "Move differs.") +
            `<br/><code>${esc(details[r]?.[c]?.formula || "")}</code>`,
        };
      },
    },
    "mod-hmm": {
      title: "Challenge 2 — Masked Viterbi arithmetic",
      brief:
        "Take the CpG island model and the observation sequence GCGC. Without running the decoder, decide the hidden state at observation 3 and the Viterbi log-probability.",
      fields: [
        { key: "state", label: "Most probable state at t = 3 (CpG_Island or AT_Rich)", placeholder: "CpG_Island" },
        { key: "logp", label: "Viterbi log-probability, rounded to 2 decimals", placeholder: "-4.20" },
      ],
      hints: [
        "Viterbi uses max, not sum: δ_t(i) = max_j[δ_{t-1}(j) · A(j,i)] · B(i,o_t).",
        "In log space this becomes a sum of log transitions and log emissions. Compare the two predecessors at every step.",
        "Round only at the end, then round to 2 decimals for the answer.",
      ],
      explain:
        "The trellis equation in the module guide is δ_t(i) = max_j[δ_{t-1}(j)·A(j,i)]·B(i,o_t). The reported value is the log of the best final δ.",
      async check(v) {
        const d = await post("/api/hmm/decode", { preset: "cpg_island", sequence: "GCGC" });
        const truthState = d.viterbi_path[2];
        const truthLogp = Number(d.viterbi_log_prob);
        const stateOk = same(v.state, truthState);
        const logpOk = Math.abs(num("__none__", Number(v.logp)) - truthLogp) <= 0.06;
        const points = (stateOk ? 1 : 0) + (logpOk ? 1 : 0);
        return {
          points,
          max: 2,
          pass: points === 2,
          detail:
            `Viterbi path: <code>${esc(d.viterbi_path.join(" → "))}</code>. State at t=3 is <b>${esc(truthState)}</b>; log-probability is <b>${truthLogp.toFixed(2)}</b>. ` +
            (stateOk ? "State correct. " : "State differs. ") +
            (logpOk ? "Log-probability correct." : "Log-probability differs."),
        };
      },
    },
    "mod-motif": {
      title: "Challenge 3 — Planted motif recovery",
      brief:
        "The lecture dataset (ACCATGACAG / GAGTATACCT / CATGCTTACT / CGGAATGCAT) is sampled with width 7, 20 restarts and pseudocount 1.0. Predict the consensus 7-mer that the sampler converges on, then let the grader rescore it.",
      fields: [{ key: "consensus", label: "Predicted consensus 7-mer", placeholder: "CATGCCT" }],
      hints: [
        "Consensus is the highest-probability base at every PWM position, after Laplace smoothing.",
        "With only four sequences and alpha = 1.0, the smoothed matrix is nearly uniform. Look for the base that appears in most windows.",
        "The graded score is positional agreement against the recovered consensus, so a near miss still earns partial credit. The acceptance line is 70%.",
      ],
      explain:
        "Consensus_j = argmax_c Q_j(c), where Q_j(c) = (count_j(c) + α) / (N + |Σ|·α). The grader compares your string to the recovered consensus position by position.",
      async check(v) {
        const seqs = "ACCATGACAG\nGAGTATACCT\nCATGCTTACT\nCGGAATGCAT";
        const d = await post("/api/motif", {
          sequences: seqs,
          method: "gibbs",
          width: 7,
          iterations: 240,
          restarts: 20,
          pseudocount: 1.0,
          patience: 60,
          raw_text: false,
        });
        const truth = norm(d.consensus);
        const guess = norm(v.consensus);
        let hits = 0;
        for (let i = 0; i < Math.min(truth.length, guess.length); i++) if (truth[i] === guess[i]) hits++;
        const score = truth.length ? Math.round((hits / truth.length) * 100) : 0;
        const pass = score >= 70;
        return {
          points: score,
          max: 100,
          pass,
          detail:
            `Recovered consensus: <code>${esc(d.consensus)}</code> (IC ${d.total_information_bits} bits). ` +
            `Your match score is <b>${score}%</b> (${hits}/${truth.length} positions). ` +
            (pass ? "Recovery accepted." : "Below the 70% acceptance line. Re-run with more restarts and check the site table."),
        };
      },
    },
    "mod-rna-asm": {
      title: "Challenge 4 — LF-mapping and backward search",
      brief:
        "For the string GATTACA with sentinel $ and pattern AC, predict the BWT string, the primary index and the final backward-search interval size.",
      fields: [
        { key: "bwt", label: "BWT string, including $", placeholder: "A$ATTAC..." },
        { key: "idx", label: "Primary index (0-based)", placeholder: "0" },
        { key: "hits", label: "Number of pattern matches found by backward search", placeholder: "1" },
      ],
      hints: [
        "The sentinel $ sorts before every letter. Row 0 of the sorted matrix is $GATTACA, so L[0] = A.",
        "The primary index is the row whose rotation is the original string with $ at the end.",
        "Backward search reads the pattern from right to left and updates [top, bottom) with C[c] + Occ(c, ·).",
      ],
      explain:
        "LF[i] = C[L[i]] + rank₀(L[i]) and [top, bottom) = [C[c]+Occ(c,top-1), C[c]+Occ(c,bottom)). The interval width equals the number of occurrences.",
      async check(v) {
        const d = await post("/api/assembly/bwt", { text: "GATTACA", pattern: "AC", seq_type: "DNA" });
        const bwtOk = same(v.bwt, d.bwt);
        const idxOk = Number(v.idx) === Number(d.primary_index);
        const hitsOk = Number(v.hits) === Number(d.match_count);
        const points = (bwtOk ? 1 : 0) + (idxOk ? 1 : 0) + (hitsOk ? 1 : 0);
        return {
          points,
          max: 3,
          pass: points === 3,
          detail:
            `BWT(L) = <code>${esc(d.bwt)}</code>, primary index = <b>${d.primary_index}</b>, matches = <b>${d.match_count}</b> at 1-based positions ${JSON.stringify(d.match_positions_1based)}. ` +
            `${bwtOk ? "BWT correct. " : "BWT differs. "}${idxOk ? "Index correct. " : "Index differs. "}${hitsOk ? "Match count correct." : "Match count differs."}`,
        };
      },
    },
    "mod-phylo": {
      title: "Challenge 5 — UPGMA merge step",
      brief:
        "Use this distance matrix (p-distances): A–B 0.10, A–C 0.40, A–D 0.50, B–C 0.42, B–D 0.52, C–D 0.20. Decide the first UPGMA merge and the height of that merge node.",
      fields: [
        { key: "pair", label: "First merged pair", placeholder: "C-D" },
        { key: "height", label: "Merge height (branch length from each leaf)", placeholder: "0.10" },
      ],
      hints: [
        "UPGMA merges the pair with the smallest distance in the current matrix.",
        "The merge height is half of that smallest distance.",
        "Break ties by alphabetical order of the pair label.",
      ],
      explain:
        "UPGMA height h = d(i,j)/2 for the closest pair, then the new cluster distance is the size-weighted average d((ij),k) = (n_i·d(i,k) + n_j·d(j,k)) / (n_i + n_j).",
      check(v) {
        const pair = norm(v.pair).replace(/[\s,;]+/g, "-").replace(/-+/g, "-");
        const pairOk = pair === "C-D" || pair === "D-C";
        const h = parseFloat(v.height);
        const heightOk = Math.abs(h - 0.10) <= 0.005;
        const points = (pairOk ? 1 : 0) + (heightOk ? 1 : 0);
        return {
          points,
          max: 2,
          pass: points === 2,
          detail:
            "The smallest entry is C–D = 0.20, so UPGMA merges C and D first at height 0.20/2 = <b>0.10</b>. " +
            `${pairOk ? "Pair correct. " : "Pair differs. "}${heightOk ? "Height correct." : "Height differs."}`,
        };
      },
    },
    "mod-alphafold": {
      title: "Challenge 6 — Read the PAE and pLDDT confidence",
      brief:
        "A predicted complex has pLDDT 92 inside each chain, a PAE of 2.1 Å within each chain, and a PAE of 24.6 Å between the two chains. Choose the correct interpretation of each statement.",
      fields: [
        {
          key: "local",
          label: "What does pLDDT 92 tell you about each chain?",
          type: "choice",
          choices: [
            "The local backbone geometry is predicted with high confidence",
            "The two chains are oriented correctly relative to each other",
            "The binding affinity is high",
          ],
        },
        {
          key: "domain",
          label: "What does PAE 2.1 Å inside a chain mean?",
          type: "choice",
          choices: [
            "Residues in that domain are positioned consistently relative to each other",
            "Every residue is experimentally resolved",
            "The domain is disordered",
          ],
        },
        {
          key: "interface",
          label: "What does inter-chain PAE 24.6 Å mean?",
          type: "choice",
          choices: [
            "The relative orientation of the two chains is uncertain",
            "The chains certainly do not interact",
            "The interface residues are mispredicted in sequence",
          ],
        },
      ],
      hints: [
        "pLDDT is a per-residue local score. It says nothing about how two domains sit together.",
        "PAE is a pairwise expected positional error after alignment. Small values mean the two positions move together.",
        "A large inter-chain PAE means the rigid-body placement of the chains is unreliable, not that contact is impossible.",
      ],
      explain:
        "pTM and ipTM summarise global and interface confidence, pLDDT is local, and PAE is pairwise. A high intra-domain pLDDT with a high inter-domain PAE is the classic signature of confident domains with an uncertain orientation.",
      check(v) {
        const answers = {
          local: "The local backbone geometry is predicted with high confidence",
          domain: "Residues in that domain are positioned consistently relative to each other",
          interface: "The relative orientation of the two chains is uncertain",
        };
        let points = 0;
        Object.entries(answers).forEach(([k, truth]) => {
          if (same(v[k], truth)) points++;
        });
        return {
          points,
          max: 3,
          pass: points === 3,
          detail:
            "Correct reading: high pLDDT = confident local geometry; low intra-domain PAE = confident domain; high inter-chain PAE = uncertain chain orientation. " +
            `Score ${points}/3.`,
        };
      },
    },
    "mod-mc": {
      title: "Challenge 7 — MCMC diagnostics and stochastic bursting",
      brief:
        "A researcher runs 4 parallel MCMC chains and an exact Gillespie Telegraph gene-expression simulation. Interpret the convergence and bursting diagnostics accurately.",
      fields: [
        {
          key: "rhat",
          label: "Split-chain Gelman–Rubin R-hat = 1.24 across 4 chains means:",
          type: "choice",
          choices: [
            "The chains have converged cleanly to the stationary posterior",
            "The chains have NOT converged; between-chain variance still exceeds within-chain variance",
            "The effective sample size is guaranteed to exceed 1000",
          ],
        },
        {
          key: "ess",
          label: "High lag-k autocorrelation ρ(k) in an MCMC trace causes Geyer's ESS to:",
          type: "choice",
          choices: [
            "Increase above the raw sample count N",
            "Decrease below the raw sample count N because consecutive draws are redundant",
            "Stay fixed at N / 2 regardless of mixing",
          ],
        },
        {
          key: "fano",
          label: "An mRNA Fano factor (σ² / μ) of 4.5 in the Telegraph circuit indicates:",
          type: "choice",
          choices: [
            "Super-Poissonian transcriptional bursting driven by promoter ON/OFF switching",
            "Sub-Poissonian noise suppression below a pure birth–death process",
            "Exact deterministic steady-state kinetics",
          ],
        },
      ],
      hints: [
        "Split-chain R-hat compares between-chain variance B against within-chain variance W; convergence requires R-hat < 1.05.",
        "Geyer's ESS divides M·N by τ_int = 1 + 2·Σρ_k; strong autocorrelation inflates τ_int.",
        "A pure Poisson birth–death process has Fano factor σ²/μ = 1; promoter telegraph switching adds variance so σ²/μ > 1.",
      ],
      explain:
        "R-hat < 1.05 verifies multi-chain stationarity, ESS = MN / (1 + 2Σρ_k) discounts autocorrelated draws, and Fano = σ²/μ > 1 quantifies transcriptional bursting.",
      check(v) {
        const answers = {
          rhat: "The chains have NOT converged; between-chain variance still exceeds within-chain variance",
          ess: "Decrease below the raw sample count N because consecutive draws are redundant",
          fano: "Super-Poissonian transcriptional bursting driven by promoter ON/OFF switching",
        };
        let points = 0;
        Object.entries(answers).forEach(([k, truth]) => {
          if (same(v[k], truth)) points++;
        });
        return {
          points,
          max: 3,
          pass: points === 3,
          detail:
            "R-hat = 1.24 (> 1.05) flags non-convergence; high autocorrelation reduces ESS; Fano = 4.5 (> 1) indicates super-Poissonian bursting. " +
            `Score ${points}/3.`,
        };
      },
    },
    "mod-systems": {
      title: "Challenge 8 — Flux Balance Analysis (FBA) stoichiometry",
      brief:
        "Under steady-state stoichiometry S·v = 0 with Max Glucose Uptake = 10 mmol/gDW/h, predict the ATP yield per glucose in anaerobic fermentation (O₂ = 0) and the total ATP flux when O₂ = 20.",
      fields: [
        { key: "anaerobic_atp_per_glc", label: "Anaerobic ATP yield per glucose (O₂ = 0)", placeholder: "2" },
        { key: "aerobic_atp_flux", label: "Total ATP flux at Glucose = 10, O₂ = 20 (within ±2)", placeholder: "126.7" },
      ],
      hints: [
        "Without oxygen, oxidative phosphorylation cannot run; glycolysis yields 2 net ATP per glucose and secretes lactate.",
        "With Glucose = 10 and O₂ = 20, oxygen limits respiration to 20/6 = 3.333 mmol/gDW/h glucose aerobically, while the remaining glucose ferments anaerobically.",
        "Run FBA with O₂ = 0 and O₂ = 20 in the left panel to verify both regimes.",
      ],
      explain:
        "Aerobic respiration yields ~34 ATP/glucose (6 O₂ per glucose) whereas anaerobic glycolysis yields 2 ATP/glucose. When O₂ = 20 and Glucose = 10, 3.333 glucose respire (~113.3 ATP) and 6.667 ferment (~13.3 ATP) for ~126.7 total ATP flux.",
      async check(v) {
        const ana = await post("/api/systems/fba", { glucose_max: 10, oxygen_max: 0 });
        const aer = await post("/api/systems/fba", { glucose_max: 10, oxygen_max: 20 });
        const ok1 = Math.abs(Number(v.anaerobic_atp_per_glc) - Number(ana.atp_per_glucose)) <= 0.15;
        const ok2 = Math.abs(Number(v.aerobic_atp_flux) - Number(aer.atp_flux)) <= 2.0;
        const points = (ok1 ? 1 : 0) + (ok2 ? 1 : 0);
        return {
          points,
          max: 2,
          pass: points === 2,
          detail:
            `Anaerobic ATP/glucose = <b>${ana.atp_per_glucose}</b> (${ok1 ? "correct" : "differs"}); ` +
            `Total ATP flux at Glc=10, O₂=20 = <b>${aer.atp_flux}</b> (${ok2 ? "correct" : "differs"}).`,
        };
      },
    },
  };

  function challengeScoreStore() {
    return loadJSON(LS_CHAL, {});
  }
  function saveChallengeScore(modId, points, max) {
    const store = challengeScoreStore();
    const best = store[modId] || { points: 0, max };
    if (points > best.points || best.max !== max) store[modId] = { points, max };
    saveJSON(LS_CHAL, store);
  }

  function mountChallenge(modId) {
    const def = CHALLENGES[modId];
    const section = $(modId);
    if (!def || !section || section.querySelector(".challenge-card")) return;
    const intro = section.querySelector(".mod-intro");
    if (!intro) return;

    const best = challengeScoreStore()[modId];
    const card = document.createElement("details");
    card.className = "challenge-card";
    card.innerHTML = `
      <summary>
        <span class="challenge-badge">Practice</span>
        <span class="challenge-summary-title">${esc(def.title)}</span>
        <span class="challenge-best">${best ? `best ${best.points}/${best.max}` : "not attempted"}</span>
      </summary>
      <div class="challenge-body">
        <p class="challenge-brief">${esc(def.brief)}</p>
        <form class="challenge-form">
          ${def.fields
            .map((f) =>
              f.type === "choice"
                ? `<div class="field"><label>${esc(f.label)}</label><select data-ch="${esc(f.key)}">
                    <option value="">Choose one…</option>
                    ${f.choices.map((c) => `<option value="${esc(c)}">${esc(c)}</option>`).join("")}
                  </select></div>`
                : `<div class="field"><label>${esc(f.label)}</label><input type="text" data-ch="${esc(f.key)}" placeholder="${esc(f.placeholder || "")}" /></div>`
            )
            .join("")}
          <div class="btn-row">
            <button class="btn btn-sm" type="submit">Grade my answer</button>
            <button class="btn btn-secondary btn-sm" type="button" data-hint>Show a hint</button>
          </div>
        </form>
        <div class="challenge-hint" style="display:none"></div>
        <div class="challenge-result" style="display:none"></div>
        <div class="challenge-explain"><b>Links back to the module equations.</b> ${esc(def.explain)}</div>
      </div>`;
    intro.insertAdjacentElement("afterend", card);

    let hintIndex = 0;
    const hintBox = card.querySelector(".challenge-hint");
    const resultBox = card.querySelector(".challenge-result");
    card.querySelector("[data-hint]").addEventListener("click", () => {
      hintBox.style.display = "block";
      hintBox.innerHTML = `<b>Hint ${Math.min(hintIndex + 1, def.hints.length)} of ${def.hints.length}:</b> ${esc(def.hints[hintIndex % def.hints.length])}`;
      hintIndex++;
    });

    card.querySelector(".challenge-form").addEventListener("submit", async (ev) => {
      ev.preventDefault();
      const values = {};
      card.querySelectorAll("[data-ch]").forEach((el) => {
        values[el.dataset.ch] = el.value;
      });
      resultBox.style.display = "block";
      resultBox.innerHTML = `<span class="card-hint">Grading…</span>`;
      try {
        const res = await def.check(values);
        saveChallengeScore(modId, res.points, res.max);
        resultBox.className = `challenge-result ${res.pass ? "challenge-pass" : "challenge-fail"}`;
        resultBox.innerHTML =
          `<div class="challenge-verdict"><span class="challenge-icon" aria-hidden="true">${res.pass ? "✓" : "!"}</span>
             <span>${res.pass ? "Correct" : "Not yet"} · ${res.points}/${res.max} points</span></div>
           <div>${res.detail}</div>
           <div class="challenge-explain"><b>Why this works.</b> ${esc(def.explain)}</div>`;
        card.classList.toggle("challenge-solved", Boolean(res.pass));
        if (res.pass) {
          card.classList.remove("challenge-celebrate");
          void card.offsetWidth;
          card.classList.add("challenge-celebrate");
          setTimeout(() => card.classList.remove("challenge-celebrate"), 600);
        }
        card.querySelector(".challenge-best").textContent = `best ${res.points}/${res.max}`;
        toast(res.pass ? `Challenge solved — ${res.points}/${res.max} points.` : `Scored ${res.points}/${res.max}. Use a hint and try again.`, res.pass ? "ok" : "warn");
      } catch (e) {
        resultBox.className = "challenge-result challenge-fail";
        resultBox.textContent = e.message;
      }
    });
  }

  /* ------------------------------------------------------------------ *
   * 3. STEP-BY-STEP PLAYBACK
   * ------------------------------------------------------------------ */
  const PlaybackDefs = {
    "mod-align": {
      mount: "#align-pair",
      title: "DP table fill playback",
      note: "Fills the global alignment matrix cell by cell in row-major order.",
      async load() {
        const d = await post("/api/align/global", {
          seq1: val("aln-s1"),
          seq2: val("aln-s2"),
          matrix: val("aln-matrix") || "blosum62",
          token_mode: val("aln-token-mode") || "char",
          gap_open: num("aln-gap-open", -5),
          gap_extend: num("aln-gap-ext", -1),
          affine: false,
        });
        const dp = d.dp_matrix;
        if (!dp) throw new Error("Enable sequences with at least 2 residues.");
        return { rows: dp.length, cols: dp[0].length, dp, t1: d.tokens1, t2: d.tokens2 };
      },
      frameCount(data) {
        return Math.min(data.rows * data.cols, 400);
      },
      labels(data, i) {
        const total = data.rows * data.cols;
        const stride = Math.max(1, Math.ceil(total / 400));
        const k = Math.min(i * stride, total - 1);
        return { row: Math.floor(k / data.cols), col: k % data.cols, k: k + 1, total };
      },
      render(host, data, i) {
        const total = data.rows * data.cols;
        const stride = Math.max(1, Math.ceil(total / 400));
        const filled = Math.min(i * stride, total);
        let svg = `<svg viewBox="0 0 ${data.cols * 34 + 40} ${data.rows * 26 + 34}" width="100%" style="max-height:340px">`;
        for (let r = 0; r < data.rows; r++) {
          for (let c = 0; c < data.cols; c++) {
            const idx = r * data.cols + c;
            const on = idx < filled;
            const x = 38 + c * 34;
            const y = 30 + r * 26;
            svg += `<rect x="${x}" y="${y}" width="32" height="24" rx="3" fill="${on ? "rgba(42,111,111,0.20)" : "transparent"}" stroke="var(--line)"/>`;
            if (on) {
              svg += `<text x="${x + 16}" y="${y + 16}" text-anchor="middle" font-family="var(--mono)" font-size="10" fill="var(--ink)">${data.dp[r][c]}</text>`;
            }
          }
          svg += `<text x="30" y="${30 + r * 26 + 16}" text-anchor="end" font-family="var(--mono)" font-size="10" fill="var(--muted)">${r === 0 ? "·" : esc((data.t1[r - 1] || "").slice(0, 2))}</text>`;
        }
        for (let c = 0; c < data.cols; c++) {
          svg += `<text x="${38 + c * 34 + 16}" y="22" text-anchor="middle" font-family="var(--mono)" font-size="10" fill="var(--muted)">${c === 0 ? "·" : esc((data.t2[c - 1] || "").slice(0, 2))}</text>`;
        }
        svg += `</svg>`;
        host.innerHTML = svg;
      },
    },
    "mod-hmm": {
      mount: "#hmm-decode",
      title: "Viterbi trellis walkthrough",
      note: "Steps through the trellis one observation at a time.",
      async load() {
        const d = await post("/api/hmm/decode", { preset: val("hmm-preset") || "cpg_island", sequence: val("hmm-seq") });
        return d;
      },
      frameCount(data) {
        return data.trellis.length;
      },
      labels(data, i) {
        const tr = data.trellis[i];
        return { left: `t = ${tr.t}`, right: `${tr.obs} → ${tr.chosen_state}` };
      },
      render(host, data, i) {
        const states = data.states;
        let html = `<div style="overflow-x:auto"><table class="data-table"><thead><tr><th>t</th><th>obs</th>${states.map((s) => `<th>δ ${esc(s)}</th>`).join("")}<th>chosen</th></tr></thead><tbody>`;
        data.trellis.slice(0, i + 1).forEach((tr, k) => {
          html += `<tr ${k === i ? 'style="background:rgba(42,111,111,0.12)"' : ""}><td>${tr.t}</td><td><code>${esc(tr.obs)}</code></td>${states
            .map((s) => `<td>${typeof tr.scores[s] === "number" ? tr.scores[s].toFixed(3) : esc(tr.scores[s])}</td>`)
            .join("")}<td><b>${esc(tr.chosen_state)}</b></td></tr>`;
        });
        html += `</tbody></table></div>`;
        host.innerHTML = html;
      },
    },
    "mod-motif": {
      mount: "#motif-pane-steps",
      title: "Gibbs sampling iterations",
      note: "Plays the information-content trajectory sample by sample.",
      async load() {
        const d = await post("/api/motif", {
          sequences: val("motif-seqs"),
          method: "gibbs",
          width: parseInt(val("motif-width") || "8", 10),
          iterations: parseInt(val("motif-iter") || "200", 10),
          restarts: parseInt(val("motif-restarts") || "5", 10),
          pseudocount: num("motif-alpha", 0.5),
          patience: parseInt(val("motif-patience") || "50", 10),
          raw_text: $("motif-mode-text")?.classList.contains("active") || false,
        });
        return d;
      },
      frameCount(data) {
        return data.ic_history.length;
      },
      labels(data, i) {
        return { left: `sample ${i + 1}/${data.ic_history.length}`, right: `${data.ic_history[i].toFixed(2)} bits` };
      },
      render(host, data, i) {
        if (!window.BioViz) return;
        window.BioViz.renderLineChart(
          host,
          [{ label: "Information content (bits)", color: "#7D5BA6", points: data.ic_history.slice(0, i + 1).map((v, k) => [k + 1, v]) }],
          { xLabel: "Gibbs sample step", height: 240 }
        );
      },
    },
    "mod-mc-ssa": {
      mount: "#mc-ssa",
      title: "Gillespie / tau-leaping trajectory playback",
      note: "Draws the stochastic trajectory point by point.",
      async load() {
        return await post("/api/mc/gillespie", {
          model: val("mc-ssa-model") || "telegraph_autoreg",
          solver: val("mc-ssa-solver") || "compare",
          t_max: num("mc-ssa-tmax", 80),
        });
      },
      frameCount(data) {
        return data.trajectory.length;
      },
      labels(data, i) {
        const pt = data.trajectory[i];
        return { left: `t = ${pt.t}`, right: data.species.map((s) => `${s}=${pt[s]}`).join(" · ") };
      },
      render(host, data, i) {
        if (!window.BioViz) return;
        const palette = ["#2A6F6F", "#C1652F", "#7D5BA6", "#D99B26"];
        window.BioViz.renderLineChart(
          host,
          data.species.map((sp, k) => ({
            label: sp,
            color: palette[k % palette.length],
            points: data.trajectory.slice(0, i + 1).map((pt) => [pt.t, pt[sp]]),
          })),
          { xLabel: "Time t", height: 260 }
        );
      },
    },
    "mod-mc-ising": {
      mount: "#mc-ising",
      title: "2D Ising thermalization playback",
      note: "Plays the magnetization and energy trace of the lattice.",
      async load() {
        return await post("/api/mc/ising", {
          temperature: num("ising-temp", 2.1),
          size: parseInt(val("ising-size") || "24", 10),
          sweeps: parseInt(val("ising-sweeps") || "80", 10),
        });
      },
      frameCount(data) {
        return data.trace.length;
      },
      labels(data, i) {
        return { left: `sweep ${data.trace[i].sweep}`, right: `|M| = ${data.trace[i].abs_magnetization}` };
      },
      render(host, data, i) {
        if (!window.BioViz) return;
        host.innerHTML = "";
        const grid = document.createElement("div");
        const chart = document.createElement("div");
        host.appendChild(grid);
        host.appendChild(chart);
        window.BioViz.renderIsingGrid(grid, data.grid);
        window.BioViz.renderLineChart(
          chart,
          [
            { label: "|Magnetization|", color: "#2A6F6F", points: data.trace.slice(0, i + 1).map((p) => [p.sweep, p.abs_magnetization]) },
            { label: "Energy/spin", color: "#C1652F", points: data.trace.slice(0, i + 1).map((p) => [p.sweep, p.energy_per_spin]) },
          ],
          { xLabel: "MC sweep", height: 220 }
        );
      },
    },
    "mod-algolab": {
      mount: "#algo-pf-tab",
      title: "A* vs Dijkstra frontier playback",
      note: "Adds explored nodes one by one and then draws the final path.",
      async load() {
        const d = await post("/api/algo/pathfind", {
          size: 16,
          algorithm: val("pf-algo") || "astar",
          start: [1, 1],
          goal: [14, 14],
        });
        return d;
      },
      frameCount(data) {
        return data.visited_order.length;
      },
      labels(data, i) {
        return { left: `explored ${i + 1}/${data.visited_order.length}`, right: data.algorithm };
      },
      render(host, data, i) {
        if (!window.BioViz) return;
        window.BioViz.renderGridPathfinding(host, 16, [], [1, 1], [14, 14], data.visited_order.slice(0, i + 1), null, null);
      },
    },
  };

  function mountPlayback(key) {
    const def = PlaybackDefs[key];
    if (!def) return;
    const mountEl = document.querySelector(def.mount);
    if (!mountEl || mountEl.querySelector(`.pb-card[data-pb="${key}"]`)) return;

    const card = document.createElement("details");
    card.className = "pb-card";
    card.dataset.pb = key;
    card.innerHTML = `
      <summary><span class="challenge-badge">Playback</span> ${esc(def.title)}</summary>
      <div class="pb-body">
        <div class="card-hint">${esc(def.note)}</div>
        <div class="btn-row"><button class="btn btn-sm" data-pb-load>Load animation</button></div>
        <div class="pb-controls pb-bar" style="display:none">
          <div class="pb-bar-row">
            <div class="pb-transport" role="group" aria-label="Playback transport">
              <button class="btn btn-secondary btn-sm" data-pb-back title="Step back (Left arrow)" aria-label="Step back">◀</button>
              <button class="btn btn-sm" data-pb-play aria-label="Play or pause">▶ Play</button>
              <button class="btn btn-secondary btn-sm" data-pb-next title="Step forward (Right arrow)" aria-label="Step forward">▶</button>
            </div>
            <span class="pb-counter" data-pb-counter>Frame 1 / 1</span>
          </div>
          <input type="range" class="pb-scrub" data-pb-scrub min="0" max="0" value="0" aria-label="Animation timeline" />
          <div class="pb-bar-row">
            <div class="pb-hints"><span class="kbd">Space</span> play/pause <span class="kbd">←</span> <span class="kbd">→</span> step</div>
            <label class="pb-speed">Speed <input type="range" min="0.25" max="4" step="0.25" value="${parseFloat(localStorage.getItem(LS_SPEED) || "1")}" data-pb-speed aria-label="Playback speed" /></label>
          </div>
        </div>
        <div class="pb-labels"><span data-pb-left></span><span data-pb-right></span></div>
        <div class="pb-stage viz-wrap"></div>
      </div>`;
    mountEl.appendChild(card);

    const stage = card.querySelector(".pb-stage");
    const controls = card.querySelector(".pb-controls");
    const counter = card.querySelector("[data-pb-counter]");
    const scrub = card.querySelector("[data-pb-scrub]");
    const left = card.querySelector("[data-pb-left]");
    const right = card.querySelector("[data-pb-right]");
    const playBtn = card.querySelector("[data-pb-play]");
    const speed = card.querySelector("[data-pb-speed]");

    let data = null;
    let frame = 0;
    let count = 0;
    let timer = null;

    const draw = () => {
      if (!data) return;
      def.render(stage, data, frame);
      const lbl = def.labels(data, frame);
      left.textContent = lbl.left || "";
      right.textContent = lbl.right || "";
      counter.textContent = `Frame ${frame + 1} / ${count}`;
      scrub.max = String(Math.max(0, count - 1));
      scrub.value = String(frame);
      scrub.style.setProperty("--pb-progress", `${count > 1 ? (frame / (count - 1)) * 100 : 100}%`);
    };
    const stop = () => {
      if (timer) clearInterval(timer);
      timer = null;
      playBtn.textContent = "▶ Play";
    };
    const advance = () => {
      frame = Math.min(count - 1, frame + 1);
      draw();
      if (frame >= count - 1) stop();
    };

    playBtn.addEventListener("click", () => {
      if (!data) return;
      if (timer) return stop();
      if (frame >= count - 1) frame = 0;
      playBtn.textContent = "❚❚ Pause";
      const delay = Math.max(24, 160 / (parseFloat(speed.value) || 1));
      timer = setInterval(advance, delay);
    });
    card.querySelector("[data-pb-next]").addEventListener("click", () => {
      if (!data) return;
      stop();
      frame = Math.min(count - 1, frame + 1);
      draw();
    });
    card.querySelector("[data-pb-back]").addEventListener("click", () => {
      if (!data) return;
      stop();
      frame = Math.max(0, frame - 1);
      draw();
    });
    speed.addEventListener("input", () => {
      localStorage.setItem(LS_SPEED, speed.value);
      if (timer) {
        stop();
        playBtn.click();
      }
    });
    scrub.addEventListener("input", () => {
      if (!data) return;
      stop();
      frame = Math.max(0, Math.min(count - 1, parseInt(scrub.value, 10) || 0));
      draw();
    });
    card.querySelector("[data-pb-load]").addEventListener("click", async () => {
      stop();
      stage.innerHTML = `<div class="viz-empty">Computing frames…</div>`;
      try {
        data = await def.load();
        count = Math.max(1, def.frameCount(data));
        frame = 0;
        controls.style.display = "flex";
        draw();
        card.open = true;
      } catch (e) {
        stage.innerHTML = `<div class="viz-empty">${esc(e.message)}</div>`;
      }
    });
  }

  /* ------------------------------------------------------------------ *
   * 4. DEEP LINKS
   * ------------------------------------------------------------------ */
  const DEEP_FIELDS = {
    "mod-align": ["aln-s1", "aln-s2", "aln-matrix", "aln-token-mode", "aln-gap-open", "aln-gap-ext"],
    "mod-blast": ["blast-query", "blast-prog", "blast-eval"],
    "mod-hmm": ["hmm-preset", "hmm-seq"],
    "mod-motif": ["motif-method", "motif-width", "motif-iter", "motif-seqs", "motif-target", "motif-alpha"],
    "mod-mc": ["mc-hp-mode", "mc-hp-seq", "mc-hp-steps", "mc-ssa-model", "mc-ssa-solver", "mc-ssa-tmax", "mc-app-mode", "ising-temp", "ising-size", "mcmc2d-target"],
    "mod-alphafold": ["af-seq", "af-uniprot", "dms-seq", "inv-ss"],
    "mod-chimerax": ["cx-sample", "cx-rcsb", "cx-style", "cx-color", "dock-smiles"],
    "mod-genomics": ["gen-dna-seq", "gen-prot-seq", "pca-preset", "pca-k", "gen-crispr-nuc"],
    "mod-ngs": ["ngs-ref", "ngs-reads", "gwas-n", "chip-z"],
    "mod-systems": ["fba-glc", "fba-o2", "ode-model", "ode-tmax", "phase-model"],
    "mod-phylo": ["phylo-method", "phylo-model", "k2p-mode", "k2p-true-d", "k2p-true-k"],
    "mod-rna-asm": ["bwt-text", "bwt-pat", "bwt-raw", "dbg-k", "rna-seq"],
    "mod-algolab": ["ac-text", "ac-pats", "pf-algo"],
    "mod-pop-chem": ["pop-aa", "pop-n", "pop-gen", "pop-p", "chem-smiles"],
  };

  function activeModule() {
    return document.querySelector(".module-view.active")?.id || "mod-align";
  }
  function activeTab(modId) {
    const section = $(modId);
    return section?.querySelector(".subtab.active")?.dataset.tab || "";
  }

  function buildHash() {
    const mod = activeModule();
    const parts = [`m=${encodeURIComponent(mod)}`];
    const tab = activeTab(mod);
    if (tab) parts.push(`tab=${encodeURIComponent(tab)}`);
    (DEEP_FIELDS[mod] || []).forEach((id) => {
      const el = $(id);
      if (!el) return;
      const v = String(el.value ?? "");
      if (v && v.length <= 400) parts.push(`${encodeURIComponent(id)}=${encodeURIComponent(v)}`);
    });
    return "#" + parts.join("&");
  }

  function syncHash() {
    const hash = buildHash();
    if (location.hash !== hash) history.replaceState(null, "", hash);
  }

  function applyHash() {
    const raw = location.hash.replace(/^#/, "");
    if (!raw) return;
    const params = new URLSearchParams(raw);
    const mod = params.get("m");
    if (mod && $(mod)) openModule(mod);
    const tab = params.get("tab");
    if (tab) {
      setTimeout(() => {
        const sub = document.querySelector(`.subtab[data-tab="${tab}"]`);
        if (sub) sub.click();
        const inner = document.querySelector(`.inner-tab[data-pane="${tab}"]`);
        if (inner) inner.click();
      }, 80);
    }
    // Selects first: a change handler may load a preset and overwrite text fields,
    // so restore the text and number inputs after those handlers settle.
    const deferred = [];
    (DEEP_FIELDS[mod] || []).forEach((id) => {
      const v = params.get(id);
      const el = $(id);
      if (!el || v === null) return;
      if (el.tagName === "SELECT") {
        el.value = v;
        el.dispatchEvent(new Event("change"));
      } else {
        deferred.push([el, v]);
      }
    });
    setTimeout(() => deferred.forEach(([el, v]) => { el.value = v; }), 420);
    if (mod) setTimeout(() => openModule(mod), 0);
  }

  async function copyShareLink() {
    const url = location.origin === "null" ? location.href.split("#")[0] + buildHash() : location.origin + location.pathname + buildHash();
    try {
      await navigator.clipboard.writeText(url);
      toast("Shareable link copied. It restores the module, tab, preset and inputs.");
    } catch (_) {
      toast("Copy failed. The link is in the address bar and can be copied manually.");
    }
    syncHash();
  }

  /* ------------------------------------------------------------------ *
   * 5. LAB REPORT EXPORT
   * ------------------------------------------------------------------ */
  const EQUATIONS = {
    "mod-align": "DP[i][j] = max(DP[i−1][j−1] + s(Aᵢ,Bⱼ), DP[i−1][j] + g, DP[i][j−1] + g)",
    "mod-blast": "S' = (λS − ln K)/ln 2 ; E = m·n·e^(−λS)",
    "mod-hmm": "δₜ(i) = maxⱼ[δₜ₋₁(j)·A(j,i)]·B(i,oₜ) ; γₜ(i) = αₜ(i)βₜ(i)/P(O)",
    "mod-motif": "R(w) = Π Qⱼ(wⱼ)/P_bg(wⱼ) ; L = Σ log₂ R(wᵢ)",
    "mod-mc": "P_swap = min(1, e^((βᵢ−βⱼ)(Eᵢ−Eⱼ))) ; R̂ < 1.05",
    "mod-alphafold": "pTM = maxᵢ (1/L) Σⱼ [1 + (d_ij/d₀)²]⁻¹ ; PAE(i,j) in Å",
    "mod-chimerax": "RMSD = √[(1/N) Σ ‖R·xᵢ + t − yᵢ‖²]",
    "mod-genomics": "GC skew = (G−C)/(G+C) ; FDRᵢ = min_{k≥i}(m·p_k/k)",
    "mod-ngs": "VAF = alt/depth ; λ_GC = median(χ²)/0.4549",
    "mod-systems": "max cᵀv s.t. S·v = 0 ; yₙ₊₁ = yₙ + (h/6)(k₁+2k₂+2k₃+k₄)",
    "mod-phylo": "ω = dN/dS ; d_JC = −¾ ln(1 − ⁴⁄₃p)",
    "mod-rna-asm": "LF[i] = C[L[i]] + rank₀(L[i])",
    "mod-algolab": "f(n) = g(n) + h(n) ; AC time O(n + z)",
    "mod-pop-chem": "p² + 2pq + q² = 1 ; Lipinski MW ≤ 500, LogP ≤ 5",
  };

  function collectReport() {
    const mod = activeModule();
    const title = $("topbar-title")?.textContent || mod;
    const sub = $("topbar-sub")?.textContent || "";
    const section = $(mod);
    const rows = [];
    (DEEP_FIELDS[mod] || []).forEach((id) => {
      const el = $(id);
      if (!el) return;
      const label = section.querySelector(`label[for="${id}"]`)?.textContent?.trim() || id;
      let v = String(el.value ?? "").replace(/\s+/g, " ").trim();
      if (v.length > 220) v = v.slice(0, 220) + "…";
      if (v) rows.push([label, v]);
    });
    const stats = [];
    section.querySelectorAll(".stat-box").forEach((box) => {
      const k = box.querySelector(".stat-label")?.textContent?.trim();
      const v = box.querySelector(".stat-val")?.textContent?.trim();
      if (k && v) stats.push([k, v]);
    });
    const challenge = challengeScoreStore()[mod];
    return { mod, title, sub, rows, stats, challenge, equation: EQUATIONS[mod] || "" };
  }

  function reportMarkdown(rep) {
    const lines = [];
    lines.push(`# HelixForge Lab Report`);
    lines.push("");
    lines.push(`- **Module:** ${rep.title} (${rep.mod})`);
    lines.push(`- **Scope:** ${rep.sub}`);
    lines.push(`- **Generated:** ${new Date().toISOString()}`);
    lines.push(`- **Mode:** ${isStandalone() ? "Standalone / Live Demo (no server)" : "Local Python server"}`);
    lines.push("");
    lines.push(`## Inputs and parameters`);
    lines.push("");
    if (rep.rows.length) {
      lines.push("| Parameter | Value |");
      lines.push("|---|---|");
      rep.rows.forEach(([k, v]) => lines.push(`| ${k.replace(/\|/g, "/")} | ${v.replace(/\|/g, "/")} |`));
    } else lines.push("_No serialisable inputs in this module._");
    lines.push("");
    lines.push(`## Computed metrics`);
    lines.push("");
    if (rep.stats.length) {
      lines.push("| Metric | Value |");
      lines.push("|---|---|");
      rep.stats.forEach(([k, v]) => lines.push(`| ${k} | ${v} |`));
    } else lines.push("_Run the module to populate metrics._");
    lines.push("");
    if (rep.equation) {
      lines.push(`## Key equation`);
      lines.push("");
      lines.push("```");
      lines.push(rep.equation);
      lines.push("```");
      lines.push("");
    }
    lines.push(`## Practice challenge`);
    lines.push("");
    lines.push(rep.challenge ? `Best recorded score: **${rep.challenge.points}/${rep.challenge.max}**.` : "_No challenge attempted for this module._");
    lines.push("");
    lines.push(`## Reflection`);
    lines.push("");
    lines.push("1. What did the computed metrics show that you did not expect?");
    lines.push("2. Which parameter changed the result most, and why?");
    lines.push("3. Write the recurrence or score formula from memory and check it against the module.");
    lines.push("");
    return lines.join("\n");
  }

  function downloadReport() {
    const rep = collectReport();
    const md = reportMarkdown(rep);
    const blob = new Blob([md], { type: "text/markdown;charset=utf-8" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = `helixforge-lab-report-${rep.mod.replace("mod-", "")}.md`;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 4000);
    toast("Lab report downloaded as Markdown.");
  }

  function downloadJsonReport() {
    const rep = collectReport();
    const payload = {
      schema: "helixforge.run.v1.2",
      version: "1.2.0",
      engine_mode: window.HelixForgeLocalEngine ? "standalone_js" : "python_tornado",
      exported_at_utc: new Date().toISOString(),
      ...rep,
    };
    const blob = new Blob([JSON.stringify(payload, null, 2)], { type: "application/json;charset=utf-8" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = `helixforge-run-${rep.mod.replace("mod-", "")}.json`;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 4000);
    toast("Reproducible run bundle downloaded as JSON.");
  }

  function resolveSvgForExport(svgEl) {
    const clone = svgEl.cloneNode(true);
    const rootStyle = getComputedStyle(document.documentElement);
    const bgColor = rootStyle.getPropertyValue("--bg-plot").trim() || rootStyle.getPropertyValue("--panel").trim() || "#FFFFFF";
    const resolveVars = (str) =>
      String(str || "").replace(/var\((--[a-zA-Z0-9-]+)\)/g, (_, name) => rootStyle.getPropertyValue(name).trim() || "#1C2321");

    clone.setAttribute("xmlns", "http://www.w3.org/2000/svg");
    const vb = (clone.getAttribute("viewBox") || "").trim().split(/\s+/).map(Number);
    const rect = svgEl.getBoundingClientRect();
    const w = (vb.length === 4 && vb[2] > 0) ? vb[2] : Math.max(320, Math.round(rect.width || 600));
    const h = (vb.length === 4 && vb[3] > 0) ? vb[3] : Math.max(220, Math.round(rect.height || 320));
    clone.setAttribute("width", String(w));
    clone.setAttribute("height", String(h));

    const bgRect = document.createElementNS("http://www.w3.org/2000/svg", "rect");
    bgRect.setAttribute("x", "0");
    bgRect.setAttribute("y", "0");
    bgRect.setAttribute("width", String(w));
    bgRect.setAttribute("height", String(h));
    bgRect.setAttribute("fill", bgColor);
    clone.insertBefore(bgRect, clone.firstChild);

    clone.querySelectorAll("*").forEach((node) => {
      ["fill", "stroke", "color", "style"].forEach((attr) => {
        const val = node.getAttribute(attr);
        if (val && val.includes("var(")) node.setAttribute(attr, resolveVars(val));
      });
    });
    const xml = new XMLSerializer().serializeToString(clone);
    return { xml, w, h, bgColor };
  }

  function exportVizFigure(wrap, fmt) {
    const svgEl = wrap.querySelector("svg");
    if (!svgEl) {
      toast("Run the analysis first to generate a figure.");
      return;
    }
    const baseName = `helixforge-${wrap.id || "figure"}`;
    const { xml, w, h, bgColor } = resolveSvgForExport(svgEl);
    if (fmt === "svg") {
      const blob = new Blob([xml], { type: "image/svg+xml;charset=utf-8" });
      const a = document.createElement("a");
      a.href = URL.createObjectURL(blob);
      a.download = `${baseName}.svg`;
      a.click();
      setTimeout(() => URL.revokeObjectURL(a.href), 4000);
      toast(`Exported vector figure ${baseName}.svg`);
      return;
    }
    const scale = 2;
    const canvas = document.createElement("canvas");
    canvas.width = Math.round(w * scale);
    canvas.height = Math.round(h * scale);
    const ctx = canvas.getContext("2d");
    const img = new Image();
    const svgBlob = new Blob([xml], { type: "image/svg+xml;charset=utf-8" });
    const url = URL.createObjectURL(svgBlob);
    img.onload = () => {
      ctx.fillStyle = bgColor;
      ctx.fillRect(0, 0, canvas.width, canvas.height);
      ctx.scale(scale, scale);
      ctx.drawImage(img, 0, 0, w, h);
      URL.revokeObjectURL(url);
      const a = document.createElement("a");
      a.href = canvas.toDataURL("image/png");
      a.download = `${baseName}.png`;
      a.click();
      toast(`Exported 2× retina PNG ${baseName}.png`);
    };
    img.onerror = () => {
      URL.revokeObjectURL(url);
      toast("PNG render failed; exported SVG instead.");
      exportVizFigure(wrap, "svg");
    };
    img.src = url;
  }

  function attachVizExportBar(wrap) {
    if (!wrap || !wrap.querySelector("svg") || wrap.querySelector(".viz-export-bar")) return;
    const bar = document.createElement("div");
    bar.className = "viz-export-bar";
    bar.innerHTML = `<button type="button" class="viz-exp-btn" data-fmt="svg" title="Download publication-ready vector SVG">SVG</button><button type="button" class="viz-exp-btn" data-fmt="png" title="Download 2× high-DPI PNG">PNG</button>`;
    bar.addEventListener("click", (e) => {
      const btn = e.target.closest(".viz-exp-btn");
      if (!btn) return;
      e.stopPropagation();
      exportVizFigure(wrap, btn.dataset.fmt);
    });
    wrap.appendChild(bar);
  }

  function mountVizExporters() {
    document.querySelectorAll(".viz-wrap").forEach(attachVizExportBar);
    const ws = document.querySelector(".workspace");
    if (!ws || typeof MutationObserver === "undefined") return;
    const obs = new MutationObserver((mutations) => {
      for (const m of mutations) {
        const target = m.target && m.target.closest ? m.target.closest(".viz-wrap") : null;
        if (target) attachVizExportBar(target);
      }
    });
    obs.observe(ws, { childList: true, subtree: true });
  }

  function printReport() {
    const rep = collectReport();
    const md = reportMarkdown(rep);
    let overlay = $("lab-report-print");
    if (!overlay) {
      overlay = document.createElement("div");
      overlay.id = "lab-report-print";
      document.body.appendChild(overlay);
    }
    overlay.innerHTML = `<pre class="lab-report-pre">${esc(md)}</pre>`;
    document.body.classList.add("printing-report");
    const cleanup = () => document.body.classList.remove("printing-report");
    window.addEventListener("afterprint", cleanup, { once: true });
    window.print();
    setTimeout(cleanup, 1500);
  }

  /* ------------------------------------------------------------------ *
   * 6. COMMAND PALETTE INDEX & SHORTCUTS
   * ------------------------------------------------------------------ */
  const ALGORITHMS = [
    ["Needleman–Wunsch alignment", "mod-align", "align-pair", "dynamic programming"],
    ["Smith–Waterman local alignment", "mod-align", "align-pair", "local alignment"],
    ["Gotoh affine gaps", "mod-align", "align-pair", "affine gap"],
    ["Levenshtein edit distance", "mod-align", "align-pair", "string distance"],
    ["Progressive MSA", "mod-align", "align-msa", "multiple alignment"],
    ["BLOSUM62 matrix explorer", "mod-align", "align-pair", "substitution matrix"],
    ["BLAST search", "mod-blast", "blast-search-tab", "heuristic search"],
    ["k-mer clustering", "mod-blast", "blast-cluster-tab", "MMseqs2"],
    ["Karlin–Altschul E-value", "mod-blast", "blast-search-tab", "statistics"],
    ["Viterbi decoding", "mod-hmm", "hmm-decode", "HMM"],
    ["Forward–Backward posteriors", "mod-hmm", "hmm-decode", "HMM"],
    ["Baum–Welch EM", "mod-hmm", "hmm-train", "EM"],
    ["Profile HMM", "mod-hmm", "hmm-profile", "profile"],
    ["Gibbs motif sampler", "mod-motif", "motif-pane-steps", "sampling"],
    ["EM motif finder", "mod-motif", "motif-pane-logo", "MEME"],
    ["HP lattice folding", "mod-mc", "mc-hp", "Monte Carlo"],
    ["Off-lattice REMC", "mod-mc", "mc-hp", "parallel tempering"],
    ["Gillespie SSA", "mod-mc", "mc-ssa", "stochastic simulation"],
    ["Tau-leaping", "mod-mc", "mc-ssa", "stochastic simulation"],
    ["TSP annealing", "mod-mc", "mc-tsp", "simulated annealing"],
    ["2D Ising model", "mod-mc", "mc-ising", "statistical physics"],
    ["Monte Carlo integration", "mod-mc", "mc-pi", "variance reduction"],
    ["2D MCMC diagnostics", "mod-mc", "mc-mcmc2d", "Metropolis-Hastings"],
    ["AlphaFold pLDDT / pTM / PAE", "mod-alphafold", "af3-fold-tab", "structure prediction"],
    ["Deep mutational scanning", "mod-alphafold", "af3-dms-tab", "variant effect"],
    ["Inverse folding design", "mod-alphafold", "af3-design-tab", "ProteinMPNN"],
    ["Verlet molecular dynamics", "mod-alphafold", "af3-md-tab", "MD"],
    ["ChimeraX 3D viewport", "mod-chimerax", "cx-viewport-tab", "3Dmol"],
    ["Ramachandran plot", "mod-chimerax", "cx-viewport-tab", "torsion angles"],
    ["Contact map", "mod-chimerax", "cx-viewport-tab", "contacts"],
    ["Kabsch MatchMaker", "mod-chimerax", "cx-matchmaker-tab", "RMSD"],
    ["Ligand docking", "mod-chimerax", "cx-docking-tab", "affinity"],
    ["DNA ORF finder", "mod-genomics", "gen-dna", "genomics"],
    ["Restriction digest", "mod-genomics", "gen-gel", "gel"],
    ["CRISPR gRNA design", "mod-genomics", "gen-crispr", "Cas9"],
    ["FASTQ quality control", "mod-genomics", "gen-fastq", "Phred"],
    ["PCA + k-Means", "mod-genomics", "gen-pca", "dimensionality reduction"],
    ["Volcano differential expression", "mod-genomics", "gen-volcano", "FDR"],
    ["Variant caller", "mod-ngs", "ngs-vcf-tab", "VCF"],
    ["GWAS Manhattan plot", "mod-ngs", "ngs-gwas-tab", "association"],
    ["ChIP-seq peaks", "mod-ngs", "ngs-chip-tab", "peak calling"],
    ["Flux balance analysis", "mod-systems", "sys-fba-tab", "metabolism"],
    ["RK4 ODE integrator", "mod-systems", "sys-ode-tab", "dynamics"],
    ["Phase plane and nullclines", "mod-systems", "sys-ode-tab", "bistability"],
    ["UPGMA / Neighbor-Joining", "mod-phylo", "phylo-tree-tab", "phylogenetics"],
    ["dN/dS selection", "mod-phylo", "phylo-dnds-tab", "Ka/Ks"],
    ["Bayesian K2P MCMC", "mod-phylo", "phylo-k2p-tab", "posterior"],
    ["RNA MFE folding", "mod-rna-asm", "rna-fold-tab", "Zuker"],
    ["De Bruijn assembly", "mod-rna-asm", "asm-debruijn-tab", "Eulerian path"],
    ["BWT and FM-Index", "mod-rna-asm", "asm-bwt-tab", "suffix array"],
    ["Inverse BWT", "mod-rna-asm", "asm-bwt-tab", "LF-mapping"],
    ["Aho–Corasick automaton", "mod-algolab", "algo-ac-tab", "string matching"],
    ["A* vs Dijkstra", "mod-algolab", "algo-pf-tab", "pathfinding"],
    ["Hardy–Weinberg test", "mod-pop-chem", "pc-pop-tab", "population genetics"],
    ["Wright–Fisher drift", "mod-pop-chem", "pc-pop-tab", "drift"],
    ["SMILES Lipinski rules", "mod-pop-chem", "pc-chem-tab", "cheminformatics"],
  ];

  const GLOSSARY = [
    ["Half-bit score", "Substitution matrix unit. BLOSUM62 entry 4 means odds 2² = 4."],
    ["E-value", "Expected number of equally good hits by chance in a search space of size m·n."],
    ["pLDDT", "Per-residue predicted local distance difference test score, 0–100."],
    ["PAE", "Predicted aligned error: expected positional error in Å after alignment."],
    ["LF-mapping", "Maps row i of the BWT last column to row LF[i] in the first column."],
    ["Nullcline", "Curve where one derivative of a two-variable ODE equals zero."],
    ["R-hat", "Gelman–Rubin convergence diagnostic. Values below 1.05 are acceptable."],
    ["ESS", "Effective sample size after correcting for autocorrelation."],
    ["Fano factor", "Variance divided by mean. Above 1 indicates bursting."],
    ["Information content", "Bits of conservation: log₂|Σ| minus the position entropy."],
  ];

  function openTab(modId, tabId) {
    openModule(modId);
    if (!tabId) return;
    setTimeout(() => {
      const inner = document.querySelector(`.inner-tab[data-pane="${tabId}"]`);
      if (inner) return inner.click();
      const sub = document.querySelector(`.subtab[data-tab="${tabId}"]`);
      if (sub) sub.click();
    }, 120);
  }

  function buildPaletteIndex() {
    const items = [];
    document.querySelectorAll(".nav-btn[data-mod]").forEach((btn) => {
      const meta = btn.textContent.trim().replace(/\s+/g, " ");
      items.push({ title: meta, sub: "Module", action: () => btn.click() });
    });
    TRACKS.forEach((t) => {
      items.push({
        title: t.title,
        sub: "Course track",
        action: () => {
          openModule("mod-course");
          setTimeout(() => document.querySelector(`[data-track="${t.id}"]`)?.scrollIntoView({ behavior: "smooth" }), 200);
        },
      });
      t.units.forEach((u) => {
        items.push({ title: u.title, sub: `Track unit · ${u.mod}`, action: () => openTab(u.mod, "") });
      });
    });
    ALGORITHMS.forEach(([name, mod, tab, tag]) => {
      items.push({ title: name, sub: `Algorithm · ${tag}`, action: () => openTab(mod, tab) });
    });
    GLOSSARY.forEach(([term, def]) => {
      items.push({ title: term, sub: `Glossary · ${def}`, action: () => toast(`${term}: ${def}`) });
    });
    items.push({ title: "Copy shareable link", sub: "Workspace", action: copyShareLink });
    items.push({ title: "Export lab report (Markdown)", sub: "Workspace", action: downloadReport });
    items.push({ title: "Export reproducible run bundle (JSON)", sub: "Workspace", action: downloadJsonReport });
    items.push({ title: "Print lab report", sub: "Workspace", action: printReport });
    items.push({ title: "Course Tracks hub", sub: "Course mode", action: () => openModule("mod-course") });
    items.push({ title: "Keyboard shortcuts", sub: "Help", action: openShortcuts });
    return items;
  }

  window.HelixCourseIndex = [];

  function openShortcuts() {
    let modal = $("shortcuts-modal");
    if (!modal) {
      modal = document.createElement("div");
      modal.id = "shortcuts-modal";
      modal.className = "modal-backdrop";
      modal.innerHTML = `<div class="info-modal">
        <div class="info-modal-head"><h3>Keyboard shortcuts</h3><button class="btn btn-secondary btn-sm" data-close>Close</button></div>
        <div class="info-modal-body">
          <table class="data-table">
            <thead><tr><th>Keys</th><th>Action</th></tr></thead>
            <tbody>
              <tr><td><span class="kbd">Ctrl</span> + <span class="kbd">K</span></td><td>Command palette: modules, algorithms, tracks, glossary</td></tr>
              <tr><td><span class="kbd">?</span></td><td>Open this shortcuts list</td></tr>
              <tr><td><span class="kbd">Ctrl</span> + <span class="kbd">B</span></td><td>Collapse or expand the sidebar</td></tr>
              <tr><td><span class="kbd">Esc</span></td><td>Close any dialog</td></tr>
              <tr><td>Space</td><td>Play or pause the visible playback animation</td></tr>
              <tr><td>← / →</td><td>Step the visible playback animation</td></tr>
            </tbody>
          </table>
        </div>
      </div>`;
      document.body.appendChild(modal);
      modal.addEventListener("click", (e) => {
        if (e.target === modal || e.target.hasAttribute("data-close")) modal.classList.remove("open");
      });
    }
    modal.classList.add("open");
  }

  /* ------------------------------------------------------------------ *
   * 7. TOASTS, MODE PILL & DOWNLOAD
   * ------------------------------------------------------------------ */
  function toast(message, tone) {
    let el = $("hf-toast");
    if (!el) {
      el = document.createElement("div");
      el.id = "hf-toast";
      el.className = "hf-toast";
      el.setAttribute("role", "status");
      el.setAttribute("aria-live", "polite");
      document.body.appendChild(el);
    }
    if (tone) el.dataset.tone = tone;
    else delete el.dataset.tone;
    el.textContent = message;
    el.classList.add("show");
    clearTimeout(el._t);
    el._t = setTimeout(() => el.classList.remove("show"), 3200);
  }

  function setupModeChrome() {
    const pill = $("mode-pill");
    if (pill) {
      pill.textContent = isStandalone() ? "Live Demo · Standalone" : "Local server";
      pill.classList.toggle("mode-standalone", isStandalone());
      pill.title = isStandalone()
        ? "You are running the zero-install build. All computation happens in this browser tab."
        : "You are running the Python/Tornado server locally.";
    }
    const dl = $("btn-download-standalone");
    if (dl) {
      dl.addEventListener("click", () => {
        const html = "<!DOCTYPE html>\n" + document.documentElement.outerHTML;
        const blob = new Blob([html], { type: "text/html;charset=utf-8" });
        const a = document.createElement("a");
        a.href = URL.createObjectURL(blob);
        a.download = "helixforge-standalone.html";
        a.click();
        setTimeout(() => URL.revokeObjectURL(a.href), 4000);
        toast("Standalone HTML downloaded. Open it in any browser for offline study.");
      });
    }
    const offline = () => {
      let banner = $("offline-banner");
      if (!navigator.onLine) {
        if (!banner) {
          banner = document.createElement("div");
          banner.id = "offline-banner";
          banner.className = "offline-banner";
          banner.textContent =
            "Offline mode: live PDB and AlphaFold DB fetches are unavailable. Use the built-in sample structures and local folding instead.";
          document.querySelector(".workspace-inner")?.prepend(banner);
        }
      } else if (banner) banner.remove();
    };
    window.addEventListener("online", offline);
    window.addEventListener("offline", offline);
    offline();
  }

  /* ------------------------------------------------------------------ *
   * 8. NEW SCIENTIFIC PANELS
   * ------------------------------------------------------------------ */
  function mountMatrixExplorer() {
    const host = $("aln-matrix-explorer");
    if (!host) return;
    host.innerHTML = `
      <div class="card-header">
        <span class="card-title">Substitution Matrix Explorer</span>
        <select id="mx-name" class="mx-select"><option value="blosum62">BLOSUM62</option><option value="pam250">PAM250</option></select>
      </div>
      <div class="card-hint" id="mx-meta">Loading matrix…</div>
      <div class="mx-grid-wrap">
        <div id="mx-heatmap" class="viz-wrap"></div>
        <div id="mx-inspect" class="algo-explain">Click any cell to inspect its derivation.</div>
      </div>`;
    const heat = $("mx-heatmap");
    const meta = $("mx-meta");
    const inspect = $("mx-inspect");

    async function load() {
      try {
        const name = $("mx-name").value;
        const d = await post("/api/align/matrix", { matrix: name });
        meta.innerHTML = `${esc(d.label)} · expected score <code>${d.expected_score}</code> · relative entropy <code>${d.information_bits}</code> bits · range <code>${d.min_score}</code> to <code>${d.max_score}</code>`;
        const n = d.matrix.length;
        const cell = 22;
        let svg = `<svg viewBox="0 0 ${n * cell + 42} ${n * cell + 42}" width="100%" style="max-height:420px">`;
        d.order.forEach((a, i) => {
          svg += `<text x="${38 + i * cell + cell / 2}" y="16" text-anchor="middle" font-family="var(--mono)" font-size="9" fill="var(--muted)">${a}</text>`;
          svg += `<text x="30" y="${38 + i * cell + cell / 2 + 3}" text-anchor="end" font-family="var(--mono)" font-size="9" fill="var(--muted)">${a}</text>`;
        });
        d.matrix.forEach((row, i) => {
          row.forEach((v, j) => {
            const t = Math.max(0, Math.min(1, (v + 8) / 20));
            // Live theme tokens so the ramp stays legible in Archival Paper and Obsidian Lab.
            const fill = v >= 0 ? "var(--teal)" : "var(--rust)";
            const opacity = (v >= 0 ? 0.12 + t * 0.72 : 0.12 + (1 - t) * 0.5).toFixed(2);
            svg += `<rect x="${38 + j * cell}" y="${38 + i * cell}" width="${cell - 2}" height="${cell - 2}" rx="3" fill="${fill}" fill-opacity="${opacity}" stroke="var(--line)" data-mx="${i}:${j}"/>`;
            svg += `<text x="${38 + j * cell + cell / 2 - 1}" y="${38 + i * cell + cell / 2 + 3}" text-anchor="middle" font-family="var(--mono)" font-size="8.5" fill="var(--ink)">${v}</text>`;
          });
        });
        svg += `</svg>`;
        heat.innerHTML = svg;
        heat.querySelectorAll("rect[data-mx]").forEach((rect) => {
          rect.style.cursor = "pointer";
          rect.addEventListener("click", () => {
            const [i, j] = rect.dataset.mx.split(":").map(Number);
            const c = d.cells.find((x) => x.row === d.order[i] && x.col === d.order[j]);
            if (!c) return;
            inspect.innerHTML = `<b>${esc(c.row)} ↔ ${esc(c.col)}</b><br/>
              raw score = <code>${c.score}</code> half-bits → bits = <code>${c.bits}</code><br/>
              odds q<sub>ij</sub>/(p<sub>i</sub>p<sub>j</sub>) = 2<sup>${c.bits}</sup> = <code>${c.odds}</code><br/>
              background p<sub>${esc(c.row)}</sub> = ${d.background_freq[c.row]}, p<sub>${esc(c.col)}</sub> = ${d.background_freq[c.col]}<br/>
              expected pair frequency q<sub>ij</sub> = <code>${c.expected_pair_freq}</code><br/>
              <span class="card-hint">${esc(d.formula)}</span>`;
          });
        });
        inspect.innerHTML = `Click a cell. <span class="card-hint">${esc(d.formula)}</span>`;
      } catch (e) {
        meta.textContent = e.message;
      }
    }
    $("mx-name").addEventListener("change", load);
    load();
  }

  function mountKarlinAltschul() {
    const host = $("blast-stats");
    if (!host) return;
    host.innerHTML = `
      <div class="card-header"><span class="card-title">Karlin–Altschul E-Value &amp; Bit-Score Calculator</span></div>
      <div class="grid-3">
        <div class="field"><label for="ks-score">Raw score S</label><input type="number" id="ks-score" value="45" /></div>
        <div class="field"><label for="ks-query">Query length m</label><input type="number" id="ks-query" value="100" /></div>
        <div class="field"><label for="ks-db">Database residues n</label><input type="number" id="ks-db" value="50000000" /></div>
      </div>
      <div class="grid-2">
        <div class="field"><label for="ks-program">Program</label><select id="ks-program"><option value="blastp">blastp (BLOSUM62)</option><option value="blastn">blastn</option></select></div>
        <div class="field"><label for="ks-cut">E-value cutoff</label><input type="number" id="ks-cut" value="0.001" step="0.001" /></div>
      </div>
      <div class="btn-row"><button class="btn" id="btn-ks-run">Compute significance</button><button class="btn btn-secondary btn-sm" id="btn-ks-db">Scale database ×10</button></div>
      <div id="ks-stats" class="grid-3" style="margin-top:12px"></div>
      <div id="ks-verdict" class="algo-explain"></div>
      <div class="grid-2" style="margin-top:12px">
        <div class="card"><div class="card-header"><span class="card-title">E-value vs raw score</span></div><div id="ks-score-viz" class="viz-wrap"></div></div>
        <div class="card"><div class="card-header"><span class="card-title">E-value vs database size</span></div><div id="ks-db-viz" class="viz-wrap"></div></div>
      </div>`;

    async function run() {
      try {
        const d = await post("/api/blast/stats", {
          raw_score: num("ks-score", 45),
          query_length: parseInt(val("ks-query") || "100", 10),
          db_length: parseInt(val("ks-db") || "50000000", 10),
          program: val("ks-program"),
          evalue_cutoff: num("ks-cut", 0.001),
        });
        $("ks-stats").innerHTML = [
          ["Bit score S'", d.bit_score],
          ["E-value", d.e_value],
          ["p-value", d.p_value],
        ]
          .map(([k, v]) => `<div class="stat-box"><div class="stat-label">${k}</div><div class="stat-val">${v}</div></div>`)
          .join("");
        $("ks-verdict").innerHTML = `<b>${esc(d.verdict)}</b>. For this cutoff you need at least <code>${d.required_raw_score}</code> raw score (bit score <code>${d.required_bit_score}</code>). Search space m·n = ${d.search_space.toLocaleString()}. λ = ${d.lambda}, K = ${d.k}. <span class="card-hint">${esc(d.formula)}</span>`;
        if (window.BioViz) {
          window.BioViz.renderLineChart(
            $("ks-score-viz"),
            [{ label: "−log10 E", color: "#2A6F6F", points: d.score_curve.map((p) => [p.raw_score, p.neg_log10_e]) }],
            { xLabel: "Raw score S", height: 220 }
          );
          window.BioViz.renderLineChart(
            $("ks-db-viz"),
            [{ label: "E-value", color: "#C1652F", points: d.db_curve.map((p) => [Math.log10(p.db_length), p.e_value]) }],
            { xLabel: "log10 database residues", height: 220 }
          );
        }
      } catch (e) {
        $("ks-verdict").textContent = e.message;
      }
    }
    $("btn-ks-run").addEventListener("click", run);
    $("btn-ks-db").addEventListener("click", () => {
      $("ks-db").value = String(parseInt(val("ks-db") || "50000000", 10) * 10);
      run();
    });
    run();
  }

  function mountPhasePlane() {
    const host = $("sys-phase");
    if (!host) return;
    host.innerHTML = `
      <div class="card-header"><span class="card-title">Phase Plane, Nullclines &amp; Bistability</span></div>
      <div class="grid-2">
        <div class="field"><label for="phase-model">Two-variable system</label>
          <select id="phase-model">
            <option value="genetic_toggle_switch">Genetic Toggle Switch (bistable)</option>
            <option value="lotka_volterra">Lotka–Volterra predator–prey</option>
          </select>
        </div>
        <div class="field"><label for="phase-grid">Grid resolution</label><input type="number" id="phase-grid" value="21" min="9" max="37" /></div>
      </div>
      <div class="btn-row"><button class="btn" id="btn-phase-run">Plot phase plane</button></div>
      <div id="phase-viz" class="viz-wrap" style="margin-top:12px"><div class="viz-empty">Vector field, nullclines and fixed points appear here.</div></div>
      <div id="phase-out" class="algo-explain">A fixed point is stable when nearby trajectories converge to it.</div>`;

    function draw(d) {
      const w = 520, h = 380, pad = 46;
      const sx = (x) => pad + (x / d.x_max) * (w - pad - 16);
      const sy = (y) => h - pad - (y / d.y_max) * (h - pad - 20);
      const mag = Math.sqrt(d.x_max * d.y_max) || 1;
      let svg = `<svg viewBox="0 0 ${w} ${h}" width="100%" style="max-height:400px">`;
      svg += `<rect x="${pad}" y="20" width="${w - pad - 16}" height="${h - pad - 20}" fill="var(--plot-surface)" stroke="var(--line)"/>`;
      d.field.forEach((p) => {
        const len = Math.sqrt(p.dx * p.dx + p.dy * p.dy);
        const scale = 9 / (mag / 6 || 1);
        const nx = (p.dx / (len || 1)) * Math.min(scale, 9);
        const ny = (p.dy / (len || 1)) * Math.min(scale, 9);
        const x1 = sx(p.x), y1 = sy(p.y);
        svg += `<line x1="${(x1 - nx).toFixed(1)}" y1="${(y1 + ny).toFixed(1)}" x2="${(x1 + nx).toFixed(1)}" y2="${(y1 - ny).toFixed(1)}" stroke="var(--teal)" stroke-opacity="0.35" stroke-width="0.8"/>`;
      });
      const poly = (pts, color, width) =>
        `<polyline fill="none" stroke="${color}" stroke-width="${width}" points="${pts.map(([x, y]) => `${sx(x).toFixed(1)},${sy(y).toFixed(1)}`).join(" ")}"/>`;
      svg += poly(d.x_nullcline, "var(--rust)", 2.2);
      svg += poly(d.y_nullcline, "var(--info)", 2.2);
      d.equilibria.forEach((eq) => {
        const x = eq.u ?? eq.x ?? 0;
        const y = eq.v ?? eq.y ?? 0;
        const stab = String(eq.stability || "").toLowerCase();
        const isStable = stab.includes("stable") && !stab.includes("unstable");
        svg += `<circle cx="${sx(x).toFixed(1)}" cy="${sy(y).toFixed(1)}" r="4.8" fill="${isStable ? "var(--teal)" : "var(--panel)"}" stroke="${isStable ? "var(--panel)" : "var(--rust)"}" stroke-width="${isStable ? "1.5" : "2.0"}"/>`;
      });
      svg += `<text x="${w / 2}" y="${h - 8}" text-anchor="middle" font-size="10" fill="var(--plot-text)">${esc(d.axes.x)}</text>`;
      svg += `<text x="12" y="${h / 2}" text-anchor="middle" font-size="10" fill="var(--plot-text)" transform="rotate(-90 12 ${h / 2})">${esc(d.axes.y)}</text>`;
      svg += `<text x="${pad + 8}" y="34" font-size="9.5" fill="var(--plot-text)">orange = dx/dt = 0 · blue = dy/dt = 0 · filled = stable · hollow = unstable/neutral</text>`;
      svg += `</svg>`;
      $("phase-viz").innerHTML = svg;
      $("phase-out").innerHTML =
        `<b>${esc(d.model === "genetic_toggle_switch" ? "Bistable toggle switch" : "Neutral predator–prey cycles")}</b>: ` +
        d.equilibria.map((e) => `(${e.u ?? e.x}, ${e.v ?? e.y}) ${esc(e.stability)}`).join(" · ") +
        `<br/><span class="card-hint">Toggle switch ODEs: du/dt = α₁/(1+vⁿ) − u and dv/dt = α₂/(1+uⁿ) − v. The separatrix through the saddle decides which state wins.</span>`;
    }

    async function run() {
      try {
        const d = await post("/api/systems/phaseplane", {
          model: val("phase-model"),
          grid: parseInt(val("phase-grid") || "21", 10),
        });
        draw(d);
      } catch (e) {
        $("phase-viz").innerHTML = `<div class="viz-empty">${esc(e.message)}</div>`;
      }
    }
    $("btn-phase-run").addEventListener("click", run);
    $("phase-model").addEventListener("change", run);
    $("btn-phase-run").click();
  }

  /* ------------------------------------------------------------------ *
   * 9. WIRE EVERYTHING
   * ------------------------------------------------------------------ */
  function hookHashSync() {
    document.addEventListener("click", (e) => {
      if (e.target.closest(".nav-btn") || e.target.closest(".subtab") || e.target.closest(".inner-tab")) {
        setTimeout(syncHash, 120);
      }
    });
    document.addEventListener("change", (e) => {
      if (e.target.closest(".module-view")) setTimeout(syncHash, 60);
    });
    window.addEventListener("hashchange", applyHash);
  }

  function hookPlaybackHotkeys() {
    window.addEventListener("keydown", (e) => {
      const tag = (e.target.tagName || "").toLowerCase();
      if (tag === "input" || tag === "textarea" || tag === "select") return;
      const card = document.querySelector(".pb-card[open]");
      if (!card) return;
      if (e.code === "Space") {
        e.preventDefault();
        card.querySelector("[data-pb-play]")?.click();
      } else if (e.key === "ArrowRight") {
        card.querySelector("[data-pb-next]")?.click();
      } else if (e.key === "ArrowLeft") {
        card.querySelector("[data-pb-back]")?.click();
      }
    });
    window.addEventListener("keydown", (e) => {
      const tag = (e.target.tagName || "").toLowerCase();
      if (tag === "input" || tag === "textarea" || tag === "select") return;
      if (e.key === "?") {
        e.preventDefault();
        openShortcuts();
      }
    });
  }

  function boot() {
    renderCourseTracks();
    Object.keys(CHALLENGES).forEach(mountChallenge);
    Object.keys(PlaybackDefs).forEach(mountPlayback);
    mountMatrixExplorer();
    mountKarlinAltschul();
    mountPhasePlane();
    mountVizExporters();
    setupModeChrome();
    window.HelixCourseIndex = buildPaletteIndex();

    $("btn-share-link")?.addEventListener("click", copyShareLink);
    $("btn-export-report")?.addEventListener("click", downloadReport);
    $("btn-print-report")?.addEventListener("click", printReport);

    hookHashSync();
    hookPlaybackHotkeys();
    setTimeout(applyHash, 260);
    setTimeout(syncHash, 400);
  }

  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", boot);
  else boot();

  window.HelixCourse = {
    toast,
    openModule,
    openTab,
    downloadReport,
    downloadJsonReport,
    exportCoursePortfolioMarkdown,
    exportCourseProgressJson,
    printReport,
    copyShareLink,
  };
})();

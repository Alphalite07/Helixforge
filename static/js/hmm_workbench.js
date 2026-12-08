/* HelixForge — By-Hand HMM Arithmetic & Trellis Workbench (Markov Bench Edition) */

(() => {
  "use strict";

  const PROTEIN_ALPHABET = "ARNDBCEQZGHILKMFPSTWYV";
  const DNA_ALPHABET = "ACGT";
  const STEP_LABELS = [
    "States & sequence",
    "Fill the matrices",
    "Choose algorithms",
    "Results",
  ];

  const TEXTBOOK_EXAMPLES = {
    cpg_mini: {
      label: "CpG Mini (DNA)",
      seqType: "dna",
      customAlphabetRaw: "",
      sequence: "CGCG",
      hiddenStates: ["Plus", "Minus"],
      priors: [0.5, 0.5],
      transition: [
        [0.7, 0.3],
        [0.2, 0.8],
      ],
      emission: [
        [0.1, 0.4, 0.4, 0.1],
        [0.3, 0.2, 0.2, 0.3],
      ],
      algos: { forward: true, viterbi: true, backward: true },
      backwardState: "Plus",
      backwardPos: 2,
    },
    coin_fair_biased: {
      label: "Loaded Coin (HT)",
      seqType: "custom",
      customAlphabetRaw: "HT",
      sequence: "HHTTHHH",
      hiddenStates: ["Fair", "Biased"],
      priors: [0.6, 0.4],
      transition: [
        [0.85, 0.15],
        [0.2, 0.8],
      ],
      emission: [
        [0.5, 0.5],
        [0.85, 0.15],
      ],
      algos: { forward: true, viterbi: true, backward: true },
      backwardState: "Biased",
      backwardPos: 6,
    },
  };

  let state = createDefaultState();

  function createDefaultState() {
    return {
      step: 1,
      seqType: "dna",
      customAlphabetRaw: "",
      sequence: "",
      hiddenStates: ["S1", "S2"],
      priors: [null, null],
      transition: [
        [null, null],
        [null, null],
      ],
      emission: [
        [null, null, null, null],
        [null, null, null, null],
      ],
      algos: { forward: true, viterbi: true, backward: false },
      backwardState: "",
      backwardPos: 1,
      results: null,
      errors: [],
      resultView: { forward: "diagram", viterbi: "diagram", backward: "diagram" },
    };
  }

  function alphabet() {
    if (state.seqType === "dna") return DNA_ALPHABET.split("");
    if (state.seqType === "protein") return PROTEIN_ALPHABET.split("");
    return Array.from(
      new Set(state.customAlphabetRaw.toUpperCase().replace(/[^A-Z0-9]/g, "").split(""))
    );
  }

  function resetAll() {
    state = createDefaultState();
    render();
  }

  function loadExample(key) {
    const ex = TEXTBOOK_EXAMPLES[key];
    if (!ex) return;
    state = {
      step: 2,
      seqType: ex.seqType,
      customAlphabetRaw: ex.customAlphabetRaw,
      sequence: ex.sequence,
      hiddenStates: ex.hiddenStates.slice(),
      priors: ex.priors.slice(),
      transition: ex.transition.map((r) => r.slice()),
      emission: ex.emission.map((r) => r.slice()),
      algos: { ...ex.algos },
      backwardState: ex.backwardState,
      backwardPos: ex.backwardPos,
      results: null,
      errors: [],
      resultView: { forward: "diagram", viterbi: "diagram", backward: "diagram" },
    };
    render();
  }

  function resizeMatricesToStates() {
    const N = state.hiddenStates.length;
    while (state.priors.length < N) state.priors.push(null);
    state.priors = state.priors.slice(0, N);

    while (state.transition.length < N) {
      state.transition.push(Array(N).fill(null));
    }
    state.transition = state.transition.slice(0, N).map((row) => {
      const r = row.slice(0, N);
      while (r.length < N) r.push(null);
      return r;
    });

    const M = alphabet().length;
    while (state.emission.length < N) state.emission.push(Array(M).fill(null));
    state.emission = state.emission.slice(0, N).map((row) => {
      const r = row.slice(0, M);
      while (r.length < M) r.push(null);
      return r;
    });
  }

  /* ---------------- HMM Math ---------------- */
  function computeForward(pi, A, B, obsIdx, N, T, log) {
    const alpha = Array.from({ length: T }, () => Array(N).fill(0));
    for (let i = 0; i < N; i++) {
      alpha[0][i] = pi[i] * B[i][obsIdx[0]];
      if (log) {
        log.push(
          `α₁(${state.hiddenStates[i]}) = π(${state.hiddenStates[i]}) × B(${state.hiddenStates[i]}, ${state.sequence[0]}) = ${fmt(pi[i])} × ${fmt(B[i][obsIdx[0]])} = ${fmt(alpha[0][i])}`
        );
      }
    }
    for (let t = 1; t < T; t++) {
      if (log) log.push(`--t${t + 1}--`);
      for (let i = 0; i < N; i++) {
        let sum = 0;
        const terms = [];
        for (let j = 0; j < N; j++) {
          sum += alpha[t - 1][j] * A[j][i];
          terms.push(`α${t}(${state.hiddenStates[j]})×A(${state.hiddenStates[j]},${state.hiddenStates[i]})`);
        }
        alpha[t][i] = sum * B[i][obsIdx[t]];
        if (log) {
          log.push(
            `α${t + 1}(${state.hiddenStates[i]}) = [${terms.join(" + ")}] × B(${state.hiddenStates[i]}, ${state.sequence[t]}) = ${fmt(sum)} × ${fmt(B[i][obsIdx[t]])} = ${fmt(alpha[t][i])}`
          );
        }
      }
    }
    let P = 0;
    const finalTerms = [];
    for (let i = 0; i < N; i++) {
      P += alpha[T - 1][i];
      finalTerms.push(`α${T}(${state.hiddenStates[i]})`);
    }
    if (log) log.push(`--result--`, `P(O | model) = ${finalTerms.join(" + ")} = ${fmt(P)}`);
    return { alpha, P };
  }

  function computeBackward(A, B, obsIdx, N, T, log) {
    const beta = Array.from({ length: T }, () => Array(N).fill(0));
    for (let i = 0; i < N; i++) {
      beta[T - 1][i] = 1;
      if (log) log.push(`β${T}(${state.hiddenStates[i]}) = 1  (base case)`);
    }
    for (let t = T - 2; t >= 0; t--) {
      if (log) log.push(`--t${t + 1}--`);
      for (let i = 0; i < N; i++) {
        let sum = 0;
        const terms = [];
        for (let j = 0; j < N; j++) {
          sum += A[i][j] * B[j][obsIdx[t + 1]] * beta[t + 1][j];
          terms.push(
            `A(${state.hiddenStates[i]},${state.hiddenStates[j]})×B(${state.hiddenStates[j]},${state.sequence[t + 1]})×β${t + 2}(${state.hiddenStates[j]})`
          );
        }
        beta[t][i] = sum;
        if (log) {
          log.push(`β${t + 1}(${state.hiddenStates[i]}) = ${terms.join(" + ")} = ${fmt(beta[t][i])}`);
        }
      }
    }
    return beta;
  }

  function scoreHiddenPath(path, pi, A, B, obsIdx) {
    if (!path.length) return 0;
    let p = pi[path[0]] * B[path[0]][obsIdx[0]];
    for (let t = 1; t < path.length; t++) p *= A[path[t - 1]][path[t]] * B[path[t]][obsIdx[t]];
    return p;
  }

  function computeViterbi(pi, A, B, obsIdx, N, T, log) {
    const delta = Array.from({ length: T }, () => Array(N).fill(0));
    const psi = Array.from({ length: T }, () => Array(N).fill(-1));
    for (let i = 0; i < N; i++) {
      delta[0][i] = pi[i] * B[i][obsIdx[0]];
      if (log) {
        log.push(
          `δ₁(${state.hiddenStates[i]}) = π(${state.hiddenStates[i]}) × B(${state.hiddenStates[i]}, ${state.sequence[0]}) = ${fmt(delta[0][i])}`
        );
      }
    }
    for (let t = 1; t < T; t++) {
      if (log) log.push(`--t${t + 1}--`);
      for (let i = 0; i < N; i++) {
        let best = -Infinity;
        let bestJ = -1;
        for (let j = 0; j < N; j++) {
          const v = delta[t - 1][j] * A[j][i];
          if (v > best) {
            best = v;
            bestJ = j;
          }
        }
        delta[t][i] = best * B[i][obsIdx[t]];
        psi[t][i] = bestJ;
        if (log) {
          log.push(
            `δ${t + 1}(${state.hiddenStates[i]}) = max_j[δ${t}(j)×A(j,${state.hiddenStates[i]})] × B(${state.hiddenStates[i]},${state.sequence[t]}) = ${fmt(best)} × ${fmt(B[i][obsIdx[t]])} = ${fmt(delta[t][i])}  (best prev: ${state.hiddenStates[bestJ]})`
          );
        }
      }
    }
    let bestFinal = -Infinity;
    let bestI = -1;
    for (let i = 0; i < N; i++) {
      if (delta[T - 1][i] > bestFinal) {
        bestFinal = delta[T - 1][i];
        bestI = i;
      }
    }
    const path = Array(T).fill(0);
    path[T - 1] = bestI;
    for (let t = T - 2; t >= 0; t--) path[t] = psi[t + 1][path[t + 1]];
    const tracedProb = scoreHiddenPath(path, pi, A, B, obsIdx);
    const tol = Math.max(1e-15, Math.abs(bestFinal) * 1e-10);
    const auditOk = Math.abs(tracedProb - bestFinal) <= tol;
    if (log) {
      log.push(
        `--result--`,
        `Best final state: ${state.hiddenStates[bestI]} with δ${T}=${fmt(bestFinal)}`,
        `Traceback path: ${path.map((p) => state.hiddenStates[p]).join(" -> ")}`,
        `Traceback probability audit: ${fmt(tracedProb)} (${auditOk ? "matches" : "DOES NOT MATCH"} dynamic-programming optimum)`
      );
    }
    return { delta, psi, path, prob: bestFinal, tracedProb, auditOk };
  }

  function fmt(n) {
    if (n === null || n === undefined || isNaN(n)) return "—";
    if (Math.abs(n) < 0.0001 && n !== 0) return n.toExponential(3);
    return (Math.round(n * 1e6) / 1e6).toString();
  }

  /* ---------------- Rendering ---------------- */
  function render() {
    const rail = document.getElementById("hmm-wb-rail");
    const panel = document.getElementById("hmm-wb-panel");
    if (!rail || !panel) return;
    renderRail(rail);
    renderPanel(panel);
  }

  function renderRail(rail) {
    rail.innerHTML = STEP_LABELS.map((label, idx) => {
      const n = idx + 1;
      const cls = ["step-tab"];
      if (n === state.step) cls.push("active");
      if (n < state.step) cls.push("done");
      return `<div class="${cls.join(" ")}" data-wb-step="${n}"><span class="num">Step ${n}</span><span class="label">${label}</span></div>`;
    }).join("");
    rail.querySelectorAll("[data-wb-step]").forEach((tab) => {
      tab.addEventListener("click", () => {
        const target = +tab.dataset.wbStep;
        if (target < state.step) {
          state.errors = [];
          state.step = target;
          render();
        }
      });
    });
  }

  function renderPanel(panel) {
    let html = "";
    if (state.errors.length) {
      html += `<div class="err-banner">${state.errors.map((e) => `&bull; ${escapeHtml(e)}`).join("<br>")}</div>`;
    }
    html += navRow(state.step > 1, state.step === 4, "top");
    if (state.step === 1) html += renderStep1();
    else if (state.step === 2) html += renderStep2();
    else if (state.step === 3) html += renderStep3();
    else html += renderStep4();
    panel.innerHTML = html;
    attachHandlers();
  }

  function renderStep1() {
    const M = alphabet();
    return `
    <div style="display:flex;justify-content:space-between;align-items:baseline;gap:12px;flex-wrap:wrap;margin-bottom:6px">
      <h3 style="margin:0">Define the alphabet, sequence and hidden states</h3>
      <div style="display:flex;gap:8px;flex-wrap:wrap">
        <button class="chip-btn wb-example-btn" data-ex="cpg_mini">Load CpG Mini (CGCG)</button>
        <button class="chip-btn wb-example-btn" data-ex="coin_fair_biased">Load Coin Flip (HHTTHHH)</button>
      </div>
    </div>
    <p class="sub">Pick what kind of sequence you're modeling, type in what was observed, and name the hidden states you think produced it.</p>

    <fieldset>
      <legend>Alphabet of observed states</legend>
      <div class="radio-row">
        ${radioCard("dna", "DNA sequence", DNA_ALPHABET)}
        ${radioCard("protein", "Protein sequence", PROTEIN_ALPHABET)}
        ${radioCard("custom", "Custom sequence", state.seqType === "custom" ? state.customAlphabetRaw.toUpperCase() || "define below" : "define your own")}
      </div>
      ${
        state.seqType === "custom"
          ? `
        <label for="wb-custom-alpha" style="margin-top:14px">Custom alphabet</label>
        <input type="text" id="wb-custom-alpha" value="${escapeAttr(state.customAlphabetRaw)}" placeholder="e.g. HT for a coin (Heads/Tails)">
        <div class="help">One character per symbol, no separators. Example: <code>HT</code> for a coin flip.</div>
      `
          : ""
      }
    </fieldset>

    <fieldset>
      <legend>Observed sequence</legend>
      <input type="text" id="wb-seq-input" class="seq-input ${state.sequence && !sequenceValid() ? "invalid" : ""}" maxlength="100" value="${escapeAttr(state.sequence)}" placeholder="Type the observed sequence, e.g. ${M.slice(0, 6).join("")}">
      <div class="char-count">${state.sequence.length} / 100 characters &middot; alphabet: <span style="color:var(--ink-soft)">${escapeHtml(M.join(""))}</span></div>
      ${state.sequence && !sequenceValid() ? `<div class="help" style="color:var(--error)">Every character must be one of: ${escapeHtml(M.join(", "))}</div>` : ""}
    </fieldset>

    <fieldset>
      <legend>Hidden states</legend>
      <div class="states-list">
        ${state.hiddenStates
          .map(
            (s, idx) => `
          <div class="state-row">
            <input type="text" data-idx="${idx}" class="wb-state-name-input" value="${escapeAttr(s)}" maxlength="12">
            <button class="wb-icon-btn wb-remove-state-btn" data-idx="${idx}" title="Remove state" ${state.hiddenStates.length <= 2 ? 'disabled style="opacity:.35;cursor:not-allowed;"' : ""}>&minus;</button>
          </div>
        `
          )
          .join("")}
      </div>
      <button class="text-btn" id="wb-add-state-btn" style="margin-top:8px;">+ Add hidden state</button>
      <div class="help">At least 2 hidden states are required. Names must be unique.</div>
    </fieldset>

    ${navRow(false)}
    `;
  }

  function radioCard(value, title, sub) {
    const selected = state.seqType === value;
    return `<label class="radio-card wb-seqtype-card ${selected ? "selected" : ""}" data-value="${value}">
      <div class="rc-title"><input type="radio" name="wb-seqtype" value="${value}" ${selected ? "checked" : ""}> ${title}</div>
      <div class="rc-alpha">${escapeHtml(sub)}</div>
    </label>`;
  }

  function sequenceValid() {
    const M = new Set(alphabet());
    if (!state.sequence.length) return false;
    for (const ch of state.sequence.toUpperCase()) if (!M.has(ch)) return false;
    return true;
  }

  function renderStep2() {
    resizeMatricesToStates();
    const M = alphabet();
    return `
    <h3>Fill in the model's probabilities</h3>
    <p class="sub">Any HMM needs three things: prior probabilities, a transition matrix, and an emission matrix. Leave cells blank and press Random to fill them consistently — each row (and the prior vector) needs to sum to 1.</p>

    <div class="matrix-block">
      <div class="matrix-head">
        <h4>Priors vector &pi;</h4>
        <div class="matrix-actions">
          ${chipBtn("priors", "random", "Random")}
          ${chipBtn("priors", "clear", "Clear")}
          ${chipBtn("priors", "check", "Check sum")}
        </div>
      </div>
      <div class="matrix-wrap">
        <table class="matrix">
          <tr>${state.hiddenStates.map((s) => `<th>${escapeHtml(s)}</th>`).join("")}</tr>
          <tr class="priors-row">${state.hiddenStates.map((s, i) => `<td><input type="number" step="any" min="0" max="1" data-wb-mat="priors" data-i="${i}" value="${state.priors[i] === null ? "" : state.priors[i]}"></td>`).join("")}</tr>
        </table>
        <div class="matrix-foot" id="wb-priors-sum-foot"></div>
      </div>
    </div>

    <div class="matrix-block">
      <div class="matrix-head">
        <h4>Transition matrix A</h4>
        <div class="matrix-actions">
          ${chipBtn("transition", "random", "Random")}
          ${chipBtn("transition", "clear", "Clear")}
          ${chipBtn("transition", "check", "Check sums")}
        </div>
      </div>
      <div class="matrix-wrap">
        <table class="matrix">
          <tr><th class="corner">from \\ to</th>${state.hiddenStates.map((s) => `<th>${escapeHtml(s)}</th>`).join("")}</tr>
          ${state.hiddenStates
            .map(
              (rs, i) => `
            <tr>
              <td class="rowhead">${escapeHtml(rs)}</td>
              ${state.hiddenStates.map((cs, j) => `<td><input type="number" step="any" min="0" max="1" data-wb-mat="transition" data-i="${i}" data-j="${j}" value="${state.transition[i][j] === null ? "" : state.transition[i][j]}"></td>`).join("")}
            </tr>
          `
            )
            .join("")}
        </table>
        <div class="matrix-foot" id="wb-transition-sum-foot"></div>
      </div>
    </div>

    <div class="matrix-block">
      <div class="matrix-head">
        <h4>Emission matrix B</h4>
        <div class="matrix-actions">
          ${chipBtn("emission", "random", "Random")}
          ${chipBtn("emission", "clear", "Clear")}
          ${chipBtn("emission", "check", "Check sums")}
        </div>
      </div>
      <div class="matrix-wrap">
        <table class="matrix">
          <tr><th class="corner">state \\ symbol</th>${M.map((sym) => `<th>${escapeHtml(sym)}</th>`).join("")}</tr>
          ${state.hiddenStates
            .map(
              (rs, i) => `
            <tr>
              <td class="rowhead">${escapeHtml(rs)}</td>
              ${M.map((sym, k) => `<td><input type="number" step="any" min="0" max="1" data-wb-mat="emission" data-i="${i}" data-j="${k}" value="${state.emission[i][k] === null ? "" : state.emission[i][k]}"></td>`).join("")}
            </tr>
          `
            )
            .join("")}
        </table>
        <div class="matrix-foot" id="wb-emission-sum-foot"></div>
      </div>
    </div>

    ${navRow(true)}
    `;
  }

  function chipBtn(mat, action, label) {
    return `<button class="chip-btn wb-chip-btn" data-mat="${mat}" data-action="${action}">${label}</button>`;
  }

  function renderStep3() {
    return `
    <h3>Choose which questions to answer</h3>
    <p class="sub">HMMs answer three kinds of questions. Pick one or more algorithms to run against your model.</p>

    <label class="algo-card ${state.algos.forward ? "checked" : ""}">
      <input type="checkbox" id="wb-algo-forward" ${state.algos.forward ? "checked" : ""} ${state.algos.backward ? "disabled" : ""}>
      <div>
        <div class="at">Forward</div>
        <div class="aq">How probable is this exact observed sequence, given the model?</div>
      </div>
    </label>

    <label class="algo-card ${state.algos.viterbi ? "checked" : ""}">
      <input type="checkbox" id="wb-algo-viterbi" ${state.algos.viterbi ? "checked" : ""}>
      <div>
        <div class="at">Viterbi</div>
        <div class="aq">What's the single most probable sequence of hidden states behind the observations?</div>
      </div>
    </label>

    <label class="algo-card ${state.algos.backward ? "checked" : ""}">
      <input type="checkbox" id="wb-algo-backward" ${state.algos.backward ? "checked" : ""}>
      <div>
        <div class="at">Backward</div>
        <div class="aq">What's the probability that a specific hidden state produced the observation at a specific position?</div>
        <div class="adep">Runs Forward automatically — Backward needs Forward's total probability to normalize its answer.</div>
      </div>
    </label>

    ${
      state.algos.backward
        ? `
      <div class="backward-extra">
        <div class="bf">
          <label for="wb-bw-state">Hidden state to query</label>
          <select id="wb-bw-state">
            ${state.hiddenStates.map((s) => `<option value="${escapeAttr(s)}" ${state.backwardState === s ? "selected" : ""}>${escapeHtml(s)}</option>`).join("")}
          </select>
        </div>
        <div class="bf">
          <label for="wb-bw-pos">Position in the sequence</label>
          <input type="number" id="wb-bw-pos" min="1" max="${state.sequence.length}" value="${state.backwardPos}">
          <div class="help">1 to ${state.sequence.length} (length of your observed sequence)</div>
        </div>
      </div>
    `
        : ""
    }

    ${navRow(true)}
    `;
  }

  function runAlgorithms() {
    const N = state.hiddenStates.length;
    const T = state.sequence.length;
    const M = alphabet();
    const pi = state.priors.map((v) => (v === null ? 0 : v));
    const A = state.transition.map((row) => row.map((v) => (v === null ? 0 : v)));
    const B = state.emission.map((row) => row.map((v) => (v === null ? 0 : v)));
    const obsIdx = state.sequence
      .toUpperCase()
      .split("")
      .map((ch) => M.indexOf(ch));

    const results = { forwardCtx: { A, B, obsIdx } };
    let fwd = null;
    if (state.algos.forward || state.algos.backward) {
      const fwdLog = [];
      fwd = computeForward(pi, A, B, obsIdx, N, T, fwdLog);
      results.forward = { alpha: fwd.alpha, P: fwd.P, log: fwdLog };
    }
    if (state.algos.viterbi) {
      const vLog = [];
      const vit = computeViterbi(pi, A, B, obsIdx, N, T, vLog);
      results.viterbi = { ...vit, log: vLog };
    }
    if (state.algos.backward) {
      const bLog = [];
      const beta = computeBackward(A, B, obsIdx, N, T, bLog);
      const stateIdx = Math.max(0, state.hiddenStates.indexOf(state.backwardState));
      const pos = Math.min(Math.max(1, state.backwardPos), T) - 1;
      const gamma = fwd.P > 0 ? (fwd.alpha[pos][stateIdx] * beta[pos][stateIdx]) / fwd.P : 0;
      bLog.push(
        "--result--",
        `P(state at position ${pos + 1} = ${state.backwardState} | O) = [α${pos + 1}(${state.backwardState}) × β${pos + 1}(${state.backwardState})] / P(O) = [${fmt(fwd.alpha[pos][stateIdx])} × ${fmt(beta[pos][stateIdx])}] / ${fmt(fwd.P)} = ${fmt(gamma)}`
      );
      results.backward = { beta, gamma, stateIdx, pos, log: bLog };
    }
    state.results = results;
  }

  function seqTypeLabel() {
    if (state.seqType === "dna") return "DNA sequence";
    if (state.seqType === "protein") return "Protein sequence";
    return "Custom sequence";
  }

  function readonlyMatrixTable(headRow, bodyRows) {
    return `<div class="matrix-wrap"><table class="matrix">${headRow}${bodyRows}</table></div>`;
  }

  function renderModelDefinitionSection() {
    const M = alphabet();
    const priorsHead = `<tr>${state.hiddenStates.map((s) => `<th>${escapeHtml(s)}</th>`).join("")}</tr>`;
    const priorsBody = `<tr>${state.priors.map((v) => `<td style="text-align:center; padding:9px 8px; font-family:var(--mono);">${fmt(v)}</td>`).join("")}</tr>`;

    const transHead = `<tr><th class="corner">from \\ to</th>${state.hiddenStates.map((s) => `<th>${escapeHtml(s)}</th>`).join("")}</tr>`;
    const transBody = state.hiddenStates
      .map(
        (rs, i) =>
          `<tr><td class="rowhead">${escapeHtml(rs)}</td>${state.transition[i]
            .map((v) => `<td style="text-align:center; padding:9px 8px; font-family:var(--mono);">${fmt(v)}</td>`)
            .join("")}</tr>`
      )
      .join("");

    const emisHead = `<tr><th class="corner">state \\ symbol</th>${M.map((sym) => `<th>${escapeHtml(sym)}</th>`).join("")}</tr>`;
    const emisBody = state.hiddenStates
      .map(
        (rs, i) =>
          `<tr><td class="rowhead">${escapeHtml(rs)}</td>${state.emission[i]
            .map((v) => `<td style="text-align:center; padding:9px 8px; font-family:var(--mono);">${fmt(v)}</td>`)
            .join("")}</tr>`
      )
      .join("");

    return `
    <div class="algo-result" style="margin-bottom:28px;">
      <h4>Model definition</h4>
      <div class="formula">The inputs used to produce the results below.</div>
      <div style="font-size:13.5px; color:var(--ink-soft); margin-bottom:16px; display:flex; flex-direction:column; gap:4px;">
        <div><strong style="color:var(--ink);">Sequence type:</strong> ${escapeHtml(seqTypeLabel())} &nbsp;&middot;&nbsp; <strong style="color:var(--ink);">Alphabet:</strong> <span style="font-family:var(--mono)">${escapeHtml(M.join(""))}</span></div>
        <div><strong style="color:var(--ink);">Observed sequence:</strong> <span style="font-family:var(--mono)">${escapeHtml(state.sequence)}</span></div>
        <div><strong style="color:var(--ink);">Hidden states:</strong> ${state.hiddenStates.map(escapeHtml).join(", ")}</div>
      </div>

      <div class="matrix-block">
        <div class="matrix-head"><h4>Priors vector &pi;</h4></div>
        ${readonlyMatrixTable(priorsHead, priorsBody)}
      </div>
      <div class="matrix-block">
        <div class="matrix-head"><h4>Transition matrix A</h4></div>
        ${readonlyMatrixTable(transHead, transBody)}
      </div>
      <div class="matrix-block">
        <div class="matrix-head"><h4>Emission matrix B</h4></div>
        ${readonlyMatrixTable(emisHead, emisBody)}
      </div>
    </div>`;
  }

  function renderStep4() {
    if (!state.results) runAlgorithms();
    const r = state.results;
    const N = state.hiddenStates.length;
    const T = state.sequence.length;

    const modelDefinition = renderModelDefinitionSection();

    let summary = '<div class="result-summary">';
    if (r.forward) {
      summary += `<div class="result-card"><div class="rc-label">FORWARD &middot; P(O | model)</div><div class="rc-value">${fmt(r.forward.P)}</div><div class="rc-note">Probability of observing "${escapeHtml(state.sequence)}" under this model.</div></div>`;
    }
    if (r.viterbi) {
      summary += `<div class="result-card"><div class="rc-label">VITERBI &middot; best path probability</div><div class="rc-value">${fmt(r.viterbi.prob)}</div><div class="rc-note">Joint probability of the most likely hidden-state path.</div></div>`;
    }
    if (r.backward) {
      summary += `<div class="result-card"><div class="rc-label">BACKWARD &middot; P(state | O)</div><div class="rc-value">${fmt(r.backward.gamma)}</div><div class="rc-note">P(position ${r.backward.pos + 1} = ${escapeHtml(state.backwardState)} | observed sequence)</div></div>`;
    }
    summary += "</div>";

    let sections = "";

    if (r.forward) {
      const view = state.resultView.forward;
      sections += `
      <div class="algo-result">
        <h4>Forward algorithm</h4>
        <div class="formula">&alpha;<sub>t</sub>(i) = [&Sigma;<sub>j</sub> &alpha;<sub>t-1</sub>(j)&middot;A(j,i)] &middot; B(i, o<sub>t</sub>)</div>
        ${viewToggle("forward", view)}
        ${
          view === "diagram"
            ? `${buildForwardTrellis(r.forward.alpha, r.forwardCtx.A, r.forwardCtx.B, r.forwardCtx.obsIdx, N, T)}
               ${trellisLegend([
                 { type: "node", label: "Darker node = higher probability at that time step" },
                 { type: "line", color: "#2A6F6F", label: "Line weight = how much that previous state contributes" },
               ])}`
            : matrixTable("&alpha;", r.forward.alpha, N, T)
        }
        ${logToggle("forward", r.forward.log)}
      </div>`;
    }

    if (r.viterbi) {
      const view = state.resultView.viterbi;
      sections += `
      <div class="algo-result">
        <h4>Viterbi algorithm</h4>
        <div class="formula">&delta;<sub>t</sub>(i) = max<sub>j</sub>[&delta;<sub>t-1</sub>(j)&middot;A(j,i)] &middot; B(i, o<sub>t</sub>)</div>
        ${viewToggle("viterbi", view)}
        ${
          view === "diagram"
            ? `${buildViterbiTrellis(r.viterbi.delta, r.viterbi.psi, r.viterbi.path, N, T)}
               ${trellisLegend([
                 { type: "node", label: "Darker node = higher probability at that time step" },
                 { type: "line", color: "#C1652F", label: "Bold path = the single most probable route" },
                 { type: "line", color: "#8B8D89", label: "Faint lines = each state\u2019s best predecessor" },
               ])}`
            : matrixTable("&delta;", r.viterbi.delta, N, T)
        }
        <div style="margin-top:14px; font-size:13px; font-weight:600;">Most probable hidden-state path</div>
        <div class="path-strip">
          ${r.viterbi.path.map((p, t) => `<div class="path-chip">${escapeHtml(state.hiddenStates[p])}<span class="sym">${escapeHtml(state.sequence[t])}</span></div>`).join("")}
        </div>
        <div class="help" style="margin-top:8px;">Traceback audit: ${
          r.viterbi.auditOk
            ? '<span class="sum-ok">&#10003; path probability matches the Viterbi optimum</span>'
            : '<span class="sum-bad">! internal mismatch detected</span>'
        }. Note: the largest &delta; at t=1 is the best one-step prefix; the globally optimal full path can still begin in another state if later transitions/emissions make that route more probable.</div>
        ${logToggle("viterbi", r.viterbi.log)}
      </div>`;
    }

    if (r.backward) {
      const view = state.resultView.backward;
      sections += `
      <div class="algo-result">
        <h4>Backward algorithm</h4>
        <div class="formula">&beta;<sub>t</sub>(i) = &Sigma;<sub>j</sub> A(i,j)&middot;B(j,o<sub>t+1</sub>)&middot;&beta;<sub>t+1</sub>(j)</div>
        ${viewToggle("backward", view)}
        ${
          view === "diagram"
            ? `${buildBackwardTrellis(r.backward.beta, r.forwardCtx.A, r.forwardCtx.B, r.forwardCtx.obsIdx, N, T)}
               ${trellisLegend([
                 { type: "node", label: "Darker node = higher probability at that time step" },
                 { type: "line", color: "#C1652F", label: "Line weight = how much that later state contributes" },
               ])}`
            : matrixTable("&beta;", r.backward.beta, N, T)
        }
        ${logToggle("backward", r.backward.log)}
      </div>`;
    }

    return `
    <h3>Results</h3>
    <p class="sub">Full arithmetic for every algorithm you selected. Expand a log to see each cell's formula with your numbers plugged in.</p>
    ${modelDefinition}
    ${summary}
    ${sections}
    <div class="result-actions">
      <button class="ghost" id="wb-print-btn">Print / save as PDF</button>
      <button class="ghost" id="wb-edit-model-btn">Edit the model</button>
      <button class="reset-link" id="wb-reset-btn-bottom">Start a new model</button>
    </div>
    ${navRow(true, true)}
    `;
  }

  function matrixTable(symbol, mat, N, T) {
    const colMax = [];
    for (let t = 0; t < T; t++) {
      let m = 0;
      for (let i = 0; i < N; i++) m = Math.max(m, mat[t][i]);
      colMax.push(m);
    }
    let html = '<div class="matrix-wrap"><table class="matrix"><tr><th class="corner">state \\ t</th>';
    for (let t = 0; t < T; t++) {
      html += `<th>${t + 1}<br><span style="font-weight:400;color:var(--muted)">${escapeHtml(state.sequence[t])}</span></th>`;
    }
    html += "</tr>";
    for (let i = 0; i < N; i++) {
      html += `<tr><td class="rowhead">${escapeHtml(state.hiddenStates[i])}</td>`;
      for (let t = 0; t < T; t++) {
        const ratio = colMax[t] > 0 ? mat[t][i] / colMax[t] : 0;
        const bg = lerpColor(ratio * 0.85);
        const fg = textColorFor(ratio * 0.85);
        html += `<td style="text-align:center; padding:8px 10px; font-family:var(--mono); background:${bg}; color:${fg};">${fmt(mat[t][i])}</td>`;
      }
      html += "</tr>";
    }
    html += "</table></div>";
    return `<div class="help" style="margin-bottom:8px;">Shading shows relative size within each time column — darker means more probable at that step.</div>${html}`;
  }

  function lerpColor(t) {
    t = Math.max(0, Math.min(1, t));
    const c1 = [231, 240, 239];
    const c2 = [29, 78, 78];
    const r = Math.round(c1[0] + (c2[0] - c1[0]) * t);
    const g = Math.round(c1[1] + (c2[1] - c1[1]) * t);
    const b = Math.round(c1[2] + (c2[2] - c1[2]) * t);
    return `rgb(${r},${g},${b})`;
  }
  function textColorFor(t) {
    return t > 0.55 ? "#FAF9F4" : "#1C2321";
  }
  function fmtNode(n) {
    if (n === 0) return "0";
    if (n === null || n === undefined || isNaN(n)) return "—";
    if (Math.abs(n) < 0.001) return n.toExponential(1);
    return (Math.round(n * 1000) / 1000).toString();
  }

  function trellisLayout(N, T) {
    const colGap = 76;
    const leftMargin = 104,
      topMargin = 78,
      rowGap = 70,
      r = 21;
    const rightMargin = 48,
      bottomMargin = 42;
    const width = leftMargin + Math.max(0, T - 1) * colGap + rightMargin;
    const height = topMargin + Math.max(0, N - 1) * rowGap + bottomMargin;
    return {
      leftMargin,
      topMargin,
      colGap,
      rowGap,
      r,
      width,
      height,
      nodeX: (t) => leftMargin + t * colGap,
      nodeY: (i) => topMargin + i * rowGap,
    };
  }
  function trellisAxes(L, N, T) {
    let s = "";
    for (let i = 0; i < N; i++) {
      s += `<text x="${L.leftMargin - 34}" y="${L.nodeY(i) + 4}" font-size="12" fill="var(--ink-soft)" text-anchor="end" font-family="var(--sans)" font-weight="600">${escapeHtml(state.hiddenStates[i])}</text>`;
    }
    for (let t = 0; t < T; t++) {
      s += `<text x="${L.nodeX(t)}" y="20" font-size="10" fill="var(--muted)" text-anchor="middle" font-family="var(--mono)">t=${t + 1}</text>`;
      s += `<text x="${L.nodeX(t)}" y="36" font-size="13" fill="var(--ink)" text-anchor="middle" font-family="var(--mono)" font-weight="600">${escapeHtml(state.sequence[t])}</text>`;
    }
    return s;
  }
  function trellisWrap(L, N, T, inner) {
    return `<div class="trellis-wrap"><svg width="${L.width}" height="${L.height}" viewBox="0 0 ${L.width} ${L.height}" xmlns="http://www.w3.org/2000/svg">${trellisAxes(L, N, T)}${inner}</svg></div>`;
  }
  function nodeCircle(L, t, i, ratio, strokeColor, strokeWidth) {
    const fill = lerpColor(ratio);
    return `<circle cx="${L.nodeX(t)}" cy="${L.nodeY(i)}" r="${L.r}" fill="${fill}" stroke="${strokeColor || "var(--line)"}" stroke-width="${strokeWidth || 1}"/>`;
  }
  function nodeLabel(L, t, i, value, color) {
    return `<text x="${L.nodeX(t)}" y="${L.nodeY(i) + 3.5}" font-size="9.5" text-anchor="middle" font-family="var(--mono)" fill="${color}">${fmtNode(value)}</text>`;
  }
  function edgeCoords(L, t1, i1, t2, i2) {
    const x1 = L.nodeX(t1),
      y1 = L.nodeY(i1),
      x2 = L.nodeX(t2),
      y2 = L.nodeY(i2);
    const dx = x2 - x1,
      dy = y2 - y1,
      d = Math.hypot(dx, dy) || 1;
    const pad = L.r + 3;
    return { x1: x1 + (dx / d) * pad, y1: y1 + (dy / d) * pad, x2: x2 - (dx / d) * pad, y2: y2 - (dy / d) * pad };
  }

  function buildForwardTrellis(alpha, A, B, obsIdx, N, T) {
    const L = trellisLayout(N, T);
    let edges = "",
      nodes = "";
    for (let t = 1; t < T; t++) {
      for (let i = 0; i < N; i++) {
        const contribs = [];
        let total = 0;
        for (let j = 0; j < N; j++) {
          const c = alpha[t - 1][j] * A[j][i];
          contribs.push(c);
          total += c;
        }
        for (let j = 0; j < N; j++) {
          const w = total > 0 ? contribs[j] / total : 0;
          if (w < 0.03) continue;
          const e = edgeCoords(L, t - 1, j, t, i);
          edges += `<line x1="${e.x1}" y1="${e.y1}" x2="${e.x2}" y2="${e.y2}" stroke="#2A6F6F" stroke-width="${(1 + 3 * w).toFixed(2)}" stroke-opacity="${(0.12 + 0.65 * w).toFixed(2)}"/>`;
        }
      }
    }
    for (let t = 0; t < T; t++) {
      let colMax = 0;
      for (let i = 0; i < N; i++) colMax = Math.max(colMax, alpha[t][i]);
      for (let i = 0; i < N; i++) {
        const ratio = colMax > 0 ? alpha[t][i] / colMax : 0;
        nodes += nodeCircle(L, t, i, ratio) + nodeLabel(L, t, i, alpha[t][i], textColorFor(ratio));
      }
    }
    return trellisWrap(L, N, T, edges + nodes);
  }

  function buildBackwardTrellis(beta, A, B, obsIdx, N, T) {
    const L = trellisLayout(N, T);
    let edges = "",
      nodes = "";
    for (let t = 0; t < T - 1; t++) {
      for (let i = 0; i < N; i++) {
        const contribs = [];
        let total = 0;
        for (let j = 0; j < N; j++) {
          const c = A[i][j] * B[j][obsIdx[t + 1]] * beta[t + 1][j];
          contribs.push(c);
          total += c;
        }
        for (let j = 0; j < N; j++) {
          const w = total > 0 ? contribs[j] / total : 0;
          if (w < 0.03) continue;
          const e = edgeCoords(L, t, i, t + 1, j);
          edges += `<line x1="${e.x1}" y1="${e.y1}" x2="${e.x2}" y2="${e.y2}" stroke="#C1652F" stroke-width="${(1 + 3 * w).toFixed(2)}" stroke-opacity="${(0.12 + 0.65 * w).toFixed(2)}"/>`;
        }
      }
    }
    for (let t = 0; t < T; t++) {
      let colMax = 0;
      for (let i = 0; i < N; i++) colMax = Math.max(colMax, beta[t][i]);
      for (let i = 0; i < N; i++) {
        const ratio = colMax > 0 ? beta[t][i] / colMax : 0;
        nodes += nodeCircle(L, t, i, ratio) + nodeLabel(L, t, i, beta[t][i], textColorFor(ratio));
      }
    }
    return trellisWrap(L, N, T, edges + nodes);
  }

  function buildViterbiTrellis(delta, psi, path, N, T) {
    const L = trellisLayout(N, T);
    let ghostEdges = "",
      pathEdges = "",
      nodes = "";
    for (let t = 1; t < T; t++) {
      for (let i = 0; i < N; i++) {
        const j = psi[t][i];
        if (j < 0) continue;
        const e = edgeCoords(L, t - 1, j, t, i);
        ghostEdges += `<line x1="${e.x1}" y1="${e.y1}" x2="${e.x2}" y2="${e.y2}" stroke="#8B8D89" stroke-width="1.2" stroke-opacity="0.3"/>`;
      }
    }
    for (let t = 1; t < T; t++) {
      const e = edgeCoords(L, t - 1, path[t - 1], t, path[t]);
      pathEdges += `<line x1="${e.x1}" y1="${e.y1}" x2="${e.x2}" y2="${e.y2}" stroke="#C1652F" stroke-width="3.5" stroke-linecap="round"/>`;
    }
    for (let t = 0; t < T; t++) {
      let colMax = 0;
      for (let i = 0; i < N; i++) colMax = Math.max(colMax, delta[t][i]);
      for (let i = 0; i < N; i++) {
        const ratio = colMax > 0 ? delta[t][i] / colMax : 0;
        const onPath = path[t] === i;
        nodes += nodeCircle(L, t, i, ratio, onPath ? "#C1652F" : "var(--line)", onPath ? 3 : 1) + nodeLabel(L, t, i, delta[t][i], textColorFor(ratio));
      }
    }
    return trellisWrap(L, N, T, ghostEdges + pathEdges + nodes);
  }

  function viewToggle(id, current) {
    return `<div class="viz-toggle">
      <button data-wb-viewtoggle="${id}" data-view="diagram" class="${current === "diagram" ? "active" : ""}">Diagram</button>
      <button data-wb-viewtoggle="${id}" data-view="table" class="${current === "table" ? "active" : ""}">Table</button>
    </div>`;
  }

  function trellisLegend(items) {
    return `<div class="trellis-legend">${items
      .map((it) => {
        if (it.type === "node") {
          return `<span><span class="legend-swatch" style="background:linear-gradient(135deg,#E7F0EF,#1D4E4E);"></span>${escapeHtml(it.label)}</span>`;
        }
        return `<span><span class="legend-line" style="border-color:${it.color};"></span>${escapeHtml(it.label)}</span>`;
      })
      .join("")}</div>`;
  }

  function logToggle(id, log) {
    return `
    <button class="text-btn wb-toggle-log-btn" data-log="${id}">Show step-by-step arithmetic &darr;</button>
    <div class="log-box" id="wb-log-${id}" style="display:none;">${log
      .map((line) => {
        if (line.startsWith("--")) return `<span class="t-marker">${escapeHtml(line.replace(/--/g, "").trim())}</span>`;
        return escapeHtml(line);
      })
      .join("\n")}</div>`;
  }

  function navRow(showPrev, isLast, position) {
    const marginStyle = position === "top" ? "margin:0 0 22px;" : "margin-top:24px;";
    return `
    <div class="nav-row" style="${marginStyle}">
      <div class="nav-left">
        ${showPrev ? `<button class="ghost wb-nav-prev-btn">Previous</button>` : `<span></span>`}
      </div>
      <div class="nav-right">
        <button class="reset-link wb-nav-reset-btn">Reset</button>
        ${isLast ? "" : `<button class="primary wb-nav-next-btn">${state.step === 3 ? "View results" : "Next"}</button>`}
      </div>
    </div>`;
  }

  function escapeHtml(s) {
    return String(s).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
  }
  function escapeAttr(s) {
    return escapeHtml(s);
  }
  function rowSum(arr) {
    return arr.reduce((a, v) => a + (v === null ? 0 : v), 0);
  }

  function updateSumFoot(matType) {
    if (matType === "priors") {
      const foot = document.getElementById("wb-priors-sum-foot");
      if (!foot) return;
      const complete = state.priors.every((v) => v !== null);
      const sum = rowSum(state.priors);
      foot.innerHTML = complete
        ? `sum = ${fmt(sum)} ${Math.abs(sum - 1) <= 1e-9 ? '<span class="sum-ok">&check; close to 1</span>' : '<span class="sum-bad">&#33; not 1</span>'}`
        : `sum so far = ${fmt(sum)} (incomplete)`;
    } else if (matType === "transition") {
      const foot = document.getElementById("wb-transition-sum-foot");
      if (!foot) return;
      foot.innerHTML = state.transition
        .map((row, i) => {
          const complete = row.every((v) => v !== null);
          const sum = rowSum(row);
          return `${escapeHtml(state.hiddenStates[i])}: ${fmt(sum)}${complete ? (Math.abs(sum - 1) <= 1e-9 ? ' <span class="sum-ok">&check;</span>' : ' <span class="sum-bad">&#33;</span>') : " (incomplete)"}`;
        })
        .join(" &nbsp;&middot;&nbsp; ");
    } else if (matType === "emission") {
      const foot = document.getElementById("wb-emission-sum-foot");
      if (!foot) return;
      foot.innerHTML = state.emission
        .map((row, i) => {
          const complete = row.every((v) => v !== null);
          const sum = rowSum(row);
          return `${escapeHtml(state.hiddenStates[i])}: ${fmt(sum)}${complete ? (Math.abs(sum - 1) <= 1e-9 ? ' <span class="sum-ok">&check;</span>' : ' <span class="sum-bad">&#33;</span>') : " (incomplete)"}`;
        })
        .join(" &nbsp;&middot;&nbsp; ");
    }
  }

  function randomFillRow(row) {
    const filled = row.filter((v) => v !== null);
    const filledSum = filled.reduce((a, b) => a + b, 0);
    const blanks = row.map((v, idx) => (v === null ? idx : -1)).filter((idx) => idx >= 0);
    if (!blanks.length) return row;
    let remaining = Math.max(0, 1 - filledSum);
    const raw = blanks.map(() => Math.random() + 0.1);
    const rawSum = raw.reduce((a, b) => a + b, 0);
    const newRow = row.slice();
    let acc = 0;
    blanks.forEach((idx, k) => {
      if (k === blanks.length - 1) {
        newRow[idx] = Math.max(0, Math.round((remaining - acc) * 10000) / 10000);
      } else {
        const val = Math.round(((remaining * raw[k]) / rawSum) * 10000) / 10000;
        newRow[idx] = val;
        acc += val;
      }
    });
    return newRow;
  }

  function attachHandlers() {
    document.querySelectorAll(".wb-example-btn").forEach((btn) => {
      btn.addEventListener("click", () => loadExample(btn.dataset.ex));
    });
    document.querySelectorAll(".wb-seqtype-card").forEach((card) => {
      card.addEventListener("click", () => {
        state.seqType = card.dataset.value;
        render();
      });
    });
    const customAlpha = document.getElementById("wb-custom-alpha");
    if (customAlpha) {
      customAlpha.addEventListener("input", (e) => {
        state.customAlphabetRaw = e.target.value;
        render();
        const el = document.getElementById("wb-custom-alpha");
        if (el) {
          el.focus();
          el.setSelectionRange(state.customAlphabetRaw.length, state.customAlphabetRaw.length);
        }
      });
    }
    const seqInput = document.getElementById("wb-seq-input");
    if (seqInput) {
      seqInput.addEventListener("input", (e) => {
        state.sequence = e.target.value.toUpperCase().slice(0, 100);
        render();
        const el = document.getElementById("wb-seq-input");
        if (el) {
          el.focus();
          el.setSelectionRange(state.sequence.length, state.sequence.length);
        }
      });
    }
    document.querySelectorAll(".wb-state-name-input").forEach((inp) => {
      inp.addEventListener("input", (e) => {
        state.hiddenStates[+e.target.dataset.idx] = e.target.value;
      });
    });
    document.querySelectorAll(".wb-remove-state-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        if (state.hiddenStates.length <= 2) return;
        const idx = +btn.dataset.idx;
        state.hiddenStates.splice(idx, 1);
        state.priors.splice(idx, 1);
        state.transition.splice(idx, 1);
        state.transition.forEach((row) => row.splice(idx, 1));
        state.emission.splice(idx, 1);
        render();
      });
    });
    const addStateBtn = document.getElementById("wb-add-state-btn");
    if (addStateBtn) {
      addStateBtn.addEventListener("click", () => {
        const n = state.hiddenStates.length + 1;
        let name = "S" + n;
        while (state.hiddenStates.includes(name)) name += "'";
        state.hiddenStates.push(name);
        render();
      });
    }

    document.querySelectorAll("table.matrix input[data-wb-mat]").forEach((inp) => {
      inp.addEventListener("input", (e) => {
        const mat = e.target.dataset.wbMat;
        const i = +e.target.dataset.i;
        let val = e.target.value === "" ? null : parseFloat(e.target.value);
        if (val !== null && !isNaN(val)) val = Math.round(val * 10000) / 10000;
        if (mat === "priors") state.priors[i] = isNaN(val) ? null : val;
        else if (mat === "transition") state.transition[i][+e.target.dataset.j] = isNaN(val) ? null : val;
        else if (mat === "emission") state.emission[i][+e.target.dataset.j] = isNaN(val) ? null : val;
        updateSumFoot(mat);
      });
      inp.addEventListener("blur", (e) => {
        const mat = e.target.dataset.wbMat;
        const i = +e.target.dataset.i;
        let stored;
        if (mat === "priors") stored = state.priors[i];
        else if (mat === "transition") stored = state.transition[i][+e.target.dataset.j];
        else stored = state.emission[i][+e.target.dataset.j];
        e.target.value = stored === null || stored === undefined ? "" : stored;
      });
    });

    document.querySelectorAll(".wb-chip-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        const mat = btn.dataset.mat;
        const action = btn.dataset.action;
        if (mat === "priors") {
          if (action === "clear") state.priors = state.priors.map(() => null);
          if (action === "random") state.priors = randomFillRow(state.priors);
        } else if (mat === "transition") {
          if (action === "clear") state.transition = state.transition.map((row) => row.map(() => null));
          if (action === "random") state.transition = state.transition.map((row) => randomFillRow(row));
        } else if (mat === "emission") {
          if (action === "clear") state.emission = state.emission.map((row) => row.map(() => null));
          if (action === "random") state.emission = state.emission.map((row) => randomFillRow(row));
        }
        render();
        updateSumFoot("priors");
        updateSumFoot("transition");
        updateSumFoot("emission");
      });
    });
    updateSumFoot("priors");
    updateSumFoot("transition");
    updateSumFoot("emission");

    const af = document.getElementById("wb-algo-forward");
    if (af) af.addEventListener("change", (e) => { state.algos.forward = e.target.checked; render(); });
    const av = document.getElementById("wb-algo-viterbi");
    if (av) av.addEventListener("change", (e) => { state.algos.viterbi = e.target.checked; render(); });
    const ab = document.getElementById("wb-algo-backward");
    if (ab) {
      ab.addEventListener("change", (e) => {
        state.algos.backward = e.target.checked;
        if (e.target.checked) {
          state.algos.forward = true;
          if (!state.backwardState) state.backwardState = state.hiddenStates[0];
        }
        render();
      });
    }
    const bwState = document.getElementById("wb-bw-state");
    if (bwState) bwState.addEventListener("change", (e) => { state.backwardState = e.target.value; });
    const bwPos = document.getElementById("wb-bw-pos");
    if (bwPos) bwPos.addEventListener("input", (e) => { state.backwardPos = +e.target.value || 1; });

    document.querySelectorAll("[data-wb-viewtoggle]").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.resultView[btn.dataset.wbViewtoggle] = btn.dataset.view;
        render();
      });
    });
    document.querySelectorAll(".wb-toggle-log-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        const box = document.getElementById("wb-log-" + btn.dataset.log);
        const showing = box.style.display !== "none";
        box.style.display = showing ? "none" : "block";
        btn.innerHTML = showing ? "Show step-by-step arithmetic &darr;" : "Hide step-by-step arithmetic &uarr;";
      });
    });
    const printBtn = document.getElementById("wb-print-btn");
    if (printBtn) printBtn.addEventListener("click", () => window.print());
    const editBtn = document.getElementById("wb-edit-model-btn");
    if (editBtn) editBtn.addEventListener("click", () => { state.step = 2; state.results = null; render(); });
    const resetBottom = document.getElementById("wb-reset-btn-bottom");
    if (resetBottom) resetBottom.addEventListener("click", resetAll);

    document.querySelectorAll(".wb-nav-prev-btn").forEach((btn) => {
      btn.addEventListener("click", () => { state.errors = []; state.step--; render(); });
    });
    document.querySelectorAll(".wb-nav-next-btn").forEach((btn) => {
      btn.addEventListener("click", onNext);
    });
    document.querySelectorAll(".wb-nav-reset-btn").forEach((btn) => {
      btn.addEventListener("click", resetAll);
    });
  }

  function validProbability(v) {
    return Number.isFinite(v) && v >= 0 && v <= 1;
  }
  function sumsToOne(row) {
    return Math.abs(row.reduce((a, b) => a + b, 0) - 1) <= 1e-6;
  }
  function validateModelProbabilities() {
    const errs = [];
    if (state.priors.some((v) => !validProbability(v))) errs.push("Every prior probability must be a number between 0 and 1.");
    if (!sumsToOne(state.priors)) errs.push("Prior probabilities must sum to 1.");
    state.transition.forEach((row, i) => {
      if (row.some((v) => !validProbability(v))) errs.push(`Transition row ${state.hiddenStates[i]} contains a value outside 0–1.`);
      else if (!sumsToOne(row)) errs.push(`Transition row ${state.hiddenStates[i]} must sum to 1.`);
    });
    state.emission.forEach((row, i) => {
      if (row.some((v) => !validProbability(v))) errs.push(`Emission row ${state.hiddenStates[i]} contains a value outside 0–1.`);
      else if (!sumsToOne(row)) errs.push(`Emission row ${state.hiddenStates[i]} must sum to 1.`);
    });
    return errs;
  }

  function onNext() {
    state.errors = [];
    if (state.step === 1) {
      const names = state.hiddenStates.map((s) => s.trim());
      if (names.some((n) => !n)) state.errors.push("Every hidden state needs a name.");
      if (new Set(names).size !== names.length) state.errors.push("Hidden state names must be unique.");
      if (!state.sequence.length) state.errors.push("Enter an observed sequence.");
      else if (!sequenceValid()) state.errors.push("The observed sequence contains characters outside the selected alphabet.");
      if (state.seqType === "custom" && alphabet().length < 2) state.errors.push("Define a custom alphabet with at least 2 characters.");
      if (state.errors.length) {
        render();
        return;
      }
      state.step = 2;
    } else if (state.step === 2) {
      resizeMatricesToStates();
      if (state.priors.some((v) => v === null)) state.errors.push("Fill every cell in the priors vector, or use Random to complete it.");
      if (state.transition.some((row) => row.some((v) => v === null))) state.errors.push("Fill every cell in the transition matrix, or use Random.");
      if (state.emission.some((row) => row.some((v) => v === null))) state.errors.push("Fill every cell in the emission matrix, or use Random.");
      if (!state.errors.length) state.errors.push(...validateModelProbabilities());
      if (state.errors.length) {
        render();
        return;
      }
      state.step = 3;
    } else if (state.step === 3) {
      if (!state.algos.forward && !state.algos.viterbi && !state.algos.backward) state.errors.push("Choose at least one algorithm.");
      if (state.algos.backward) {
        if (!state.backwardState) state.errors.push("Choose a hidden state to query for the Backward algorithm.");
        if (!state.backwardPos || state.backwardPos < 1 || state.backwardPos > state.sequence.length) {
          state.errors.push("Queried position must fall within the observed sequence.");
        }
      }
      if (state.errors.length) {
        render();
        return;
      }
      state.results = null;
      state.step = 4;
    }
    render();
  }

  window.addEventListener("DOMContentLoaded", render);
})();

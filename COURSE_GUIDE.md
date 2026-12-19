# HelixForge Course Guide (`v1.2`)

This guide turns HelixForge into a one-semester course, a workshop series or a self-study plan. Every activity runs in the browser with no installation.

- **Live Demo:** <https://alphalite07.github.io/Helixforge/>
- **Offline copy:** download `helixforge-standalone.html` from the Live Demo header button *Download Offline*.
- **Worksheets & Answer Key:** [`labs/`](labs/) holds four ready-to-assign labs, an engine-verified [`INSTRUCTOR_KEY.md`](labs/INSTRUCTOR_KEY.md), and a runnable Python companion notebook ([`helixforge_python_companion.ipynb`](labs/helixforge_python_companion.ipynb)).
- **Benchmark Datasets:** [`data/`](data/) provides curated FASTA, FASTQ, and CSV files ready to paste into the workbench or load from Python.

---

## 1. How the course mode works

Open **Course Tracks** in the sidebar. All 15 modules are grouped into four tracks. Each unit shows:

- learning objectives,
- an estimated duration,
- a recommended preset,
- a **Complete** checkbox, saved in this browser,
- an overall progress bar above the tracks.

Presets are suggestions, not locks. Students may change any input. The **Run preset** button restores the recommended configuration for a live demonstration.

---

## 2. Learning outcomes by track

### Track 1 — Sequence Alignment, Search & String Indexing
Students can write the Needleman–Wunsch recurrence, explain affine gaps, convert a raw score to a bit score and E-value, run a backward FM-index search, and compare A* with Dijkstra.

### Track 2 — Probabilistic Models, Sampling & Statistical Physics
Students can decode a Viterbi path in log space, compute Forward–Backward posteriors, justify the held-out Gibbs update, read R-hat and ESS, and explain bursting with the Fano factor.

### Track 3 — Structural Biology, Folding & Protein Engineering
Students can separate pLDDT from PAE, read a Ramachandran plot, relate contact-map density to tertiary contacts, interpret RMSD and TM-score, and locate nullclines and stable fixed points.

### Track 4 — Omics, NGS, Phylogenetics & Systems Biology
Students can compute variant allele frequency, diagnose genomic inflation, interpret a volcano plot with FDR, classify selection from dN/dS, and solve a small flux balance problem by hand before checking it in the model.

---

## 3. Suggested 14-week plan

| Week | Track | Module | Lab |
|---|---|---|---|
| 1 | 1 | Alignment & DP | Lab 1, tasks 1–3 |
| 2 | 1 | BLAST, bit scores, Karlin–Altschul | Lab 1, tasks 4–5 |
| 3 | 1 | BWT and FM-index | Lab 1, tasks 6–8 |
| 4 | 1 | Aho–Corasick and A* | — |
| 5 | 2 | HMM decoding | Lab 2, tasks 1–3 |
| 6 | 2 | HMM training and profiles | Lab 2, tasks 4–5 |
| 7 | 2 | Gibbs motif sampling | Lab 2, tasks 6–8 |
| 8 | 2 | Monte Carlo and MCMC diagnostics | Lab 2, tasks 9–10 |
| 9 | 3 | AlphaFold confidence metrics | Lab 3, tasks 1–3 |
| 10 | 3 | Ramachandran, contact map, superposition | Lab 3, tasks 4–6 |
| 11 | 3 | Docking and cavities | Lab 3, tasks 7–8 |
| 12 | 4 | PCA, volcano plot, variant calling | Lab 4, tasks 1–3 |
| 13 | 4 | Phylogenetics and dN/dS | Lab 4, tasks 4–6 |
| 14 | 4 | Systems biology: FBA and phase plane | Lab 4, tasks 7–9 |

A short workshop can use Track 1 plus one lab in a single 90-minute session.

---

## 4. Assessment ideas

1. **Challenge scores.** Eight modules (two per track) have graded practice panels. Each records the best score in the browser. Ask students to export the lab report, which includes the challenge score.
2. **Prediction first.** Require a written prediction before the run: a DP cell value, a Viterbi state, a merge height, an E-value direction. Then compare with the tool.
3. **Parameter sweeps & publication figures.** Ask for one figure per sweep (exported directly as vector **SVG** or 2× **PNG** from any visualization card), for example E-value against database size, or magnetization against temperature.
4. **Error analysis.** Give a deliberately wrong statement, such as "pLDDT 90 proves the complex orientation", and ask for the correction with the module equation.
5. **Lab report & JSON export.** Students press **Export Lab Report** (Markdown) or **Export run bundle (JSON)** via `Ctrl+K` and submit with their reflection answers.

### Marking guidance for the challenges

| Challenge | Points | Full credit needs |
|---|---|---|
| DP cell and traceback (`mod-align`) | 2 | correct score and correct move |
| Masked Viterbi (`mod-hmm`) | 2 | correct state at t = 3 and log-probability within 0.06 |
| Planted motif recovery (`mod-motif`) | 100 | at least 70% positional agreement with the recovered consensus |
| LF-mapping and backward search (`mod-rna-asm`) | 3 | correct BWT, primary index and match count |
| UPGMA merge step (`mod-phylo`) | 2 | correct pair and merge height |
| PAE and pLDDT interpretation (`mod-alphafold`) | 3 | all three multiple-choice answers correct |
| MCMC diagnostics and bursting (`mod-mc`) | 3 | correct reading of Split R-hat, Geyer ESS and Fano factor |
| FBA stoichiometry (`mod-systems`) | 2 | correct anaerobic ATP/glucose (2.0) and aerobic ATP flux (~126.7) |

---

## 5. Classroom workflow

1. Share the deep link for the exact demonstration. The header **Share Link** button copies a URL that restores the module, tab, preset and inputs.
2. Project the module, then use **Playback** to step through the algorithm at a controlled speed.
3. Ask students to predict the next step before you press *Step forward*.
4. Open *How it works & math* to show the equation, then the **Practice** panel for a quick check.
5. End with **Export Lab Report** as the exit ticket.

## 6. Offline and lab-room notes

- The standalone HTML file needs no network. Live PDB and AlphaFold DB fetches are the only network features, and they degrade to built-in samples with a clear banner.
- Progress and challenge scores are stored in `localStorage`. They are per browser and per device.
- Nothing is uploaded. All computation happens in the browser or in the local server process.

## 7. Extending the course

Add a unit to `TRACKS` in `static/js/course.js`, or add a challenge to `CHALLENGES` in the same file. Then rebuild the bundle:

```bash
python scripts/build_standalone.py
```

Keep the Python engine and the standalone engine in parity when you add a new algorithm: update `engine/` and `server.py`, then `standalone/engine_core.js` or `standalone/engine_bio2.js`.

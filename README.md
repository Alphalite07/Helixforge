# HelixForge `v1.2`

**An interactive, classroom-ready course platform and dual-engine research workbench for bioinformatics, structural biology, systems biology and computational algorithms.**

[![Live Demo](https://img.shields.io/badge/Live%20Demo-open%20in%20browser-2A6F6F)](https://alphalite07.github.io/Helixforge/)
[![CI](https://github.com/Alphalite07/Helixforge/actions/workflows/ci.yml/badge.svg)](https://github.com/Alphalite07/Helixforge/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-C1652F)](LICENSE)
[![Version](https://img.shields.io/badge/version-v1.2-1D4E4E)](https://github.com/Alphalite07/Helixforge/releases)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25418955.svg)](https://doi.org/10.5281/zenodo.25418955)
[![Zero Install](https://img.shields.io/badge/Zero--Install-Standalone%20HTML-D99B26)](helixforge-standalone.html)
[![JOSS Draft](https://img.shields.io/badge/JOSS-paper%20ready-2A6F6F)](paper/paper.md)

**[Try the Live Demo →](https://alphalite07.github.io/Helixforge/)** — nothing to install, everything runs in your browser.

HelixForge is an editorial workbench in a warm **Paper / Dark** style. Every module has interactive visualizers, step-by-step arithmetic inspectors, the governing equations, primary literature references and both **biological and non-biological playgrounds**.

For the full manual, equations, worked examples and the REST API, read **[DOCS.md](DOCS.md)**. For university course delivery, read **[SYLLABUS.md](SYLLABUS.md)**, **[COURSE_GUIDE.md](COURSE_GUIDE.md)**, and the four ready-to-assign worksheets in **[`labs/`](labs/)**. For the software manuscript prepared for the Journal of Open Source Software, see **[`paper/paper.md`](paper/paper.md)**.

---

## Run HelixForge

**Option A — Live Demo (no install).** Open <https://alphalite07.github.io/Helixforge/>. All 15 modules and 50+ algorithms run client-side in pure JavaScript.

**Option B — Offline standalone file.** Download [`helixforge-standalone.html`](helixforge-standalone.html) and double-click it. It works from `file://` with no network. Rebuild it after editing `static/` or `standalone/`:

```bash
python scripts/build_standalone.py
```

**Option C — Installable CLI or local Python server.**

```bash
git clone https://github.com/Alphalite07/Helixforge.git
cd Helixforge
pip install -e .
helixforge --port 8765
# Or run directly without installing: python server.py --port 8765
```

Open `http://127.0.0.1:8765`. Use `helixforge --version` to verify your installed version (`HelixForge v1.2 (1.2.0)`), or set `HELIXFORGE_PORT`.

---

## For Students & Self-Learners

1. Open **Course Tracks** in the sidebar. Four tracks organise all 15 modules into a university-style syllabus.
2. Each unit lists learning objectives, an estimated duration and a recommended preset. Tick **Complete** to save progress in your browser.
3. Open a module and try its **Practice** panel. Eight modules (two per track) have graded challenges with hints and worked explanations.
4. Use the **Playback** panel to play, pause and step through dynamic programming fills, Viterbi trellis rows, Gibbs iterations, stochastic trajectories, Ising sweeps and A* exploration.
5. Hover any chart, tree, matrix or sequence logo and click **SVG** or **PNG** to export a publication-ready figure.
6. Press <kbd>Ctrl</kbd>+<kbd>K</kbd> (or <kbd>Cmd</kbd>+<kbd>K</kbd>) to jump to any module, algorithm, track or glossary term, or to export a reproducible **JSON run bundle**. Press <kbd>?</kbd> for all shortcuts.
7. Click **Export Lab Report** to download a Markdown report of the current module, or open **Course Tracks** to **Export Portfolio (MD)** / **Export & Import Progress (JSON)** across devices.

Ready-to-run worksheets & datasets: [`SYLLABUS.md`](SYLLABUS.md), [`labs/lab01_sequence_alignment_bwt.md`](labs/lab01_sequence_alignment_bwt.md), [`lab02_hmm_gibbs_monte_carlo.md`](labs/lab02_hmm_gibbs_monte_carlo.md), [`lab03_structure_alphafold_ramachandran.md`](labs/lab03_structure_alphafold_ramachandran.md), [`lab04_omics_phylogenetics_systems.md`](labs/lab04_omics_phylogenetics_systems.md), [`labs/helixforge_python_companion.ipynb`](labs/helixforge_python_companion.ipynb), and [`data/`](data/).

## For Instructors

- **[SYLLABUS.md](SYLLABUS.md)** provides a turnkey 14-week university syllabus (learning outcomes, grading rubric, LMS access policy, and reproducibility guidelines).
- **[COURSE_GUIDE.md](COURSE_GUIDE.md)** gives track breakdowns, assessment ideas and marking guidance.
- **[`labs/INSTRUCTOR_KEY.md`](labs/INSTRUCTOR_KEY.md)** provides engine-verified numerical solutions for all four labs (checked automatically in CI via `scripts/verify_labs.py`).
- **[`labs/`](labs/)** holds four assignable lab worksheets and a runnable Python companion notebook; **[`data/`](data/)** provides curated FASTA, FASTQ and CSV benchmark datasets.
- **Share Link** in the header copies a deep link that restores the module, tab, preset and inputs. Paste it into slides, a syllabus or an LMS so students land on the exact demonstration.
- **Print lab report** gives a clean white-paper view for submission or grading.
- Every module has *How it works & math*, *Help & tips* and *References* drawers, so the equations and citations are in the same place as the tool.

---

## Course Tracks and Modules

| Track | Modules | Focus |
|---|---|---|
| **1. Sequence Alignment, Search & String Indexing** | Alignment & DP, BLAST & Clustering, RNA / De Bruijn / BWT, CS & Graph Lab | Dynamic programming, Karlin–Altschul statistics, suffix arrays, pattern automata |
| **2. Probabilistic Models, Sampling & Statistical Physics** | HMM, Gibbs & Motif Finder, Monte Carlo & MCMC, PopGen | Viterbi, Forward–Backward, EM, Gibbs sampling, MCMC diagnostics |
| **3. Structural Biology, Folding & Protein Engineering** | AlphaFold 3 / DMS / MD, ChimeraX 3D & Docking, Systems Bio (phase plane) | pLDDT, pTM, PAE, Ramachandran, contact maps, docking, bistability |
| **4. Omics, NGS, Phylogenetics & Systems Biology** | Genomics & scRNA, NGS / GWAS / ChIP, Phylogenetics, Systems Bio (FBA) | PCA, FDR, VAF, λ_GC, dN/dS, flux balance analysis |

| Module | Highlights |
|---|---|
| Alignment & DP | Needleman–Wunsch, Gotoh affine, Smith–Waterman, edit distance, word diff, MSA, substitution matrix explorer |
| BLAST & Clustering | Seed–extend–refine, bit score, E-value, Karlin–Altschul calculator, k-mer clustering |
| HMM | Viterbi trellis, Forward–Backward, By-Hand arithmetic workbench, Baum–Welch, profile HMM |
| Gibbs & Motif | Predictive update, log-odds PWM, annealing, planted-motif benchmark, sequence logo |
| Monte Carlo & MCMC | 2D/3D protein folding (REMC), Gillespie SSA vs tau-leaping, TSP, Ising, classical MC, diagnostics |
| AlphaFold 3 | pLDDT, pTM, ipTM, PAE, deep mutational scanning, inverse folding, Verlet MD |
| ChimeraX 3D | WebGL viewer with offline fallback, CLI, Ramachandran, contact map, Kabsch RMSD, pockets, docking |
| Genomics & scRNA | ORFs, GC skew, protein properties, gels, CRISPR, FASTQ QC, PCA, volcano plots |
| NGS & GWAS | VCF variant calling, Manhattan and Q-Q plots, ChIP-seq peaks |
| Systems Bio | FBA of central carbon metabolism, RK4 ODEs, phase plane and nullclines, genetic toggle switch |
| Phylogenetics | UPGMA, neighbor joining, dN/dS, 4-chain Bayesian K2P MCMC |
| RNA / De Bruijn / BWT | Zuker MFE folding, Eulerian assembly, forward and inverse BWT, FM-index |
| CS & Graph Lab | Aho–Corasick automaton, A* vs Dijkstra |
| PopGen & SMILES | Hardy–Weinberg, Wright–Fisher drift, Lipinski Rule of 5 |

---

## Tests & Verification

```bash
python -u -m unittest tests.test_helixforge.TestBioEngines -v
python -u -m unittest tests.test_helixforge.TestHelixForgeAPI -v
python -u -m unittest tests.test_parity -v
python -u -m unittest tests.test_scientific_validation -v
python scripts/verify_labs.py
python scripts/audit_links.py --offline
```

CI runs all Python engine tests, live API tests, **30-endpoint Python ↔ Standalone JS numerical parity tests**, **analytical scientific validation tests** (metric axioms, HMM probability conservation, BWT lossless bijection, Karlin–Altschul scaling, Kabsch rigid-body invariance, FBA stoichiometry, Monte Carlo variance reduction/diffusion, and A* optimality), lab answer-key verification, deep-link audits, JavaScript syntax checks, and standalone-bundle freshness checks on every push and pull request. See [`CONTRIBUTING.md`](CONTRIBUTING.md), [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md), and [`CHANGELOG.md`](CHANGELOG.md).

---

## Citation

```bibtex
@software{helixforge2026,
  title   = {HelixForge: An Interactive Dual-Engine Computational Biology Workbench and Research Course},
  author  = {{Alphalite07}},
  year    = {2026},
  version = {1.2.0},
  doi     = {10.5281/zenodo.25418955},
  license = {MIT},
  url     = {https://doi.org/10.5281/zenodo.25418955}
}
```

Machine-readable citation and archive metadata: [`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json). JOSS manuscript: [`paper/paper.md`](paper/paper.md). Released under the [MIT License](LICENSE).

---
title: 'HelixForge: A Dual-Engine, Zero-Install Workbench and Courseware Platform for Bioinformatics and Computational Biology'
tags:
  - Python
  - JavaScript
  - bioinformatics
  - computational biology
  - structural biology
  - systems biology
  - education
  - open courseware
authors:
  - name: Alphalite07
    orcid: 0009-0009-1770-7700
    corresponding: true
    affiliation: 1
affiliations:
  - name: Independent Researcher / Course Author (Update with Institution before JOSS submission)
    index: 1
date: 19 December 2026
bibliography: paper.bib
---

# Summary

**HelixForge** is an open-source, browser-based computational workbench and turnkey university course platform spanning **15 scientific workspaces** and **more than 50 algorithms** across sequence analysis, probabilistic modeling, stochastic simulation, structural biology, omics, phylogenetics, systems biology, and graph algorithms. Uniquely, HelixForge implements every computational engine in **dual-engine parity**: a zero-native-dependency Python/Tornado server (`engine/` + `server.py`) and an equivalent pure client-side JavaScript engine (`standalone/`) compiled into a single offline-capable HTML file (`helixforge-standalone.html`). Every workspace integrates interactive visualizers, step-by-step arithmetic inspectors, governing equations, primary literature citations, graded practice challenges, deep-link state sharing, publication-ready vector/raster figure export (SVG/PNG), and reproducible Markdown/JSON lab report generation.

# Statement of Need

Teaching and prototyping computational biology algorithms poses a persistent tooling divide. Research-grade libraries and platforms such as **Biopython** [@Cock2009], **Galaxy** [@Galaxy2022], **UCSF ChimeraX** [@Pettersen2021], and **BWA** [@Li2009] excel at production data processing but abstract away the underlying recurrences, state-space arithmetic, and convergence diagnostics that students and researchers must master. Conversely, educational problem platforms such as **Rosalind** or single-topic demonstrators like **HMMTeacher** [@FuentesBeals2022] cover isolated topics without offering a unified, reproducible environment spanning sequence alignment, stochastic kinetics, 3D structural superposition, and metabolic flux balance. Furthermore, classroom deployment frequently fails due to heterogeneous student laptops, restricted lab-room networks, and fragile Python/C++ dependency installations.

**HelixForge** bridges this gap by combining transparent, mathematically inspectable algorithm implementations with zero-install browser execution and automated cross-engine verification:

1. **Zero-barrier classroom and workshop access**: Instructors can share a single URL (hosted on GitHub Pages) or distribute `helixforge-standalone.html` for completely offline `file://` execution, while researchers can install the Python package (`pip install -e .`) and invoke the identical `engine/` modules programmatically in scripts or Jupyter notebooks.
2. **Glass-box mathematical transparency**: Rather than returning only final scores, HelixForge exposes clickable Needleman–Wunsch/Smith–Waterman recurrence cells [@Needleman1970; @Smith1981; @Gotoh1982], Karlin–Altschul E-value scaling [@Altschul1990], a 4-step By-Hand Hidden Markov Model (HMM) arithmetic and trellis workbench [@Rabiner1989], Iteration-1 Gibbs sampler pseudocount and odds-ratio proofs [@Lawrence1993], full Burrows–Wheeler cyclic rotation matrices with $O(N)$ Last-to-First (LF) mapping inversion [@Burrows1994; @Ferragina2000], multi-chain MCMC convergence diagnostics (split-chain Gelman–Rubin $\hat{R}$, Geyer Effective Sample Size, autocorrelation decay, and 95% Highest Posterior Density intervals) [@Gelman1992], Kabsch quaternion 3D superposition [@Kabsch1976], and steady-state metabolic Flux Balance Analysis [@Orth2010].
3. **Bio and non-bio pedagogical parallels**: Core algorithms include both biological datasets and general-domain sandboxes (e.g., Levenshtein word diff, Dishonest Casino HMM, Traveling Salesperson annealing, 2D Ising ferromagnet, language cognate phylogenetics, and Aho–Corasick log scanning) so learners build intuition across domains.

# Software Architecture and Dual-Engine Verification

HelixForge is structured around four decoupled layers (\autoref{fig:architecture}):

- **Pure-stdlib Python Backend (`engine/`, `server.py`)**: 17 modular scientific engines implementing exact dynamic programming, heuristic BLAST, HMMs, Gibbs/EM motif discovery, 2D HP lattice and 3D off-lattice Replica Exchange Monte Carlo (REMC) with Shrake–Rupley solvent-accessible surface area [@Shrake1973], exact Gillespie stochastic simulation [@Gillespie1977] and hybrid Poisson $\tau$-leaping, Bayesian Kimura 2-Parameter phylogenetic MCMC [@Kimura1980], AlphaFold 3 confidence metrics (`pLDDT`, `pTM`, `ipTM`, `PAE`) [@Jumper2021; @Abramson2024], NGS pileup/GWAS/ChIP-seq, RK4 ODE phase planes, RNA minimum free energy folding [@Zuker1981], De Bruijn assembly, and BWT/FM-indexing. Only `tornado` is required to serve the REST API.
- **Pure Client-Side Engine (`standalone/engine_core.js`, `standalone/engine_bio2.js`)**: Mirrors the Python API router asynchronously in-browser, compiled alongside the UI by `scripts/build_standalone.py` into `helixforge-standalone.html`.
- **Editorial UI, Visualizers, and Courseware (`static/`)**: Theme-aware SVG/Canvas visualizers (`viz.js`), 3D WebGL `3Dmol.js` integration [@Rego2015] with automatic local 3D fallback, step-by-step playback, automatic SVG/2× PNG figure exporters, and course progress/challenge persistence (`course.js`).
- **Continuous Verification (`tests/`, `scripts/`, `.github/workflows/ci.yml`)**: Every push runs Python engine unit tests (`TestBioEngines`), live REST API integration tests (`TestHelixForgeAPI`), analytical theorem validation (`TestScientificValidation`, verifying triangle inequalities, HMM probability conservation, BWT lossless bijection, Kabsch rigid-body invariance, Karlin–Altschul scaling, FBA mass balance, and A\* optimality), **30-endpoint Python ↔ Standalone JS numerical parity tests** (`TestPythonJSParity`), automated lab answer-key verification (`scripts/verify_labs.py`), and deep-link auditing (`scripts/audit_links.py`).

![HelixForge dual-engine architecture, courseware layer, and continuous verification pipeline.\label{fig:architecture}](architecture.svg)

# Pedagogical Design and Course Deployment

HelixForge ships as a complete 14-week university course package (`SYLLABUS.md`, `COURSE_GUIDE.md`) organized into **four structured tracks**: (1) Sequence Alignment, Search & String Indexing; (2) Probabilistic Models, Sampling & Statistical Physics; (3) Structural Biology, Folding & Protein Engineering; and (4) Omics, NGS, Phylogenetics & Systems Biology. The repository includes:

- **Four assignable lab worksheets** (`labs/lab01..04.md`) with deep links that pre-load exact modules, tabs, and parameters.
- **Eight graded practice challenges** (two per track) with progressive hints, instant automated grading, and browser-saved best scores.
- **Curated benchmark datasets** (`data/`), an **engine-verified instructor answer key** (`labs/INSTRUCTOR_KEY.md`), and a **runnable Python companion notebook** (`labs/helixforge_python_companion.ipynb`) guiding students from browser exploration to scripted research workflows.
- **LMS-ready deliverables**: One-click Markdown lab reports, reproducible JSON run bundles (`schema: helixforge.run.v1.2`), full course completion portfolios (exportable/importable across devices), and publication-grade SVG/PNG figures.

HelixForge `v1.2` is archived on Zenodo under DOI `10.5281/zenodo.25418955` and distributed under the MIT License.

# Acknowledgements

HelixForge builds upon foundational algorithms and open educational resources from the computational biology community, including primary literature and teaching materials from the Rosalind problem track and Johns Hopkins Computational Genomics lectures.

# References

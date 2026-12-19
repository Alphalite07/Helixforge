# Changelog

All notable changes to **HelixForge** are documented here.

## `v1.2.0` (`v1.2`, 2026-12) — JOSS-Ready Research Course & Dual-Engine Release

### JOSS Publication, Zenodo DOI & Community Governance
- **JOSS Manuscript Package (`paper/`)**: Added `paper/paper.md` (OpenJournals-compliant YAML frontmatter, Summary, Statement of Need, Architecture & Dual-Engine Verification, Pedagogical Design, Acknowledgements), `paper/paper.bib` (verified DOIs), and vector architecture diagram `paper/architecture.svg`.
- **Analytical Scientific Validation Suite (`tests/test_scientific_validation.py`)**: Added 8 automated mathematical-law tests (Levenshtein metric axioms & textbook benchmark, HMM posterior conservation & Forward $\ge$ Viterbi bound, BWT lossless bijection across alphabets, Karlin–Altschul bit-score invariance & E-value scaling, Kabsch 3D rigid-body invariance, FBA stoichiometry & O2 monotonicity, Monte Carlo antithetic VRF / Brownian diffusion / polar area, and A* optimality vs. Dijkstra), enforced in CI.
- **Turnkey University Course Delivery**: Added 14-week `SYLLABUS.md` and in-app **Course Portfolio Export (Markdown)** + **Progress Export/Import (JSON)** in `Course Tracks`.
- **Community & DOI Standards**: Archived on Zenodo with DOI [`10.5281/zenodo.25418955`](https://doi.org/10.5281/zenodo.25418955); added `CODE_OF_CONDUCT.md` (Contributor Covenant v2.1), `.zenodo.json`, GitHub issue/PR templates (`.github/ISSUE_TEMPLATE/`, `PULL_REQUEST_TEMPLATE.md`), and installable CLI packaging (`pip install -e .` -> `helixforge --host --port --version`).

### Courseware, Reproducibility & Research Standards
- **Python ↔ Standalone JS Numerical Parity Suite (`tests/test_parity.py`)**: Automated cross-engine verification across 30 deterministic endpoints, enforced in GitHub Actions CI.
- **Publication-Grade Figure Export (SVG & 2× PNG)**: Hover/focus export bar on every rendered `.viz-wrap` SVG visualization across all 15 modules, resolving CSS theme variables inline for vector editors and manuscripts.
- **Reproducible JSON Run Export**: Export structured JSON run bundles (`schema: helixforge.run.v1.2`) alongside Markdown lab reports via Command Palette (`Ctrl+K`) or `window.HelixCourse.downloadJsonReport()`.
- **8 Balanced Graded Practice Challenges**: Expanded to 2 graded challenges per track across all 4 tracks (added **Challenge 7: MCMC Diagnostics & Bursting** in `mod-mc` and **Challenge 8: Metabolic FBA Stoichiometry** in `mod-systems`).
- **Curated Benchmark Dataset Kit (`data/`)**: Added `globins.fasta`, `tp53_cds_pair.fasta`, `promoters_tata.fasta`, `sample_reads.fastq`, `pbmc_expression.csv`, `lipinski_drugs.csv`, and `data/README.md`.
- **Verified Instructor Key & Python Companion**: Added `labs/INSTRUCTOR_KEY.md`, executable `scripts/verify_labs.py` (enforced in CI), and `labs/helixforge_python_companion.ipynb`.
- **Governance & Standards**: Added `CONTRIBUTING.md`, `CHANGELOG.md`, `CITATION.cff`, MIT `LICENSE`, and CI workflows (`.github/workflows/ci.yml`, `deploy-pages.yml`).

### Core Platform & Algorithms
- **15 Scientific Workspaces & 50+ Algorithms** running identically in Python/Tornado and zero-install offline `helixforge-standalone.html`.
- **Course Mode**: 4 structured tracks, 14-week syllabus (`COURSE_GUIDE.md`), 4 assignable lab worksheets (`labs/lab01..04.md`), deep-link sharing, step playback, Substitution Matrix Explorer, Karlin–Altschul calculator, and 2D Phase-Plane / Nullcline explorer.
- **Editorial Paper / Studio Dark Theme**: Collapsible sidebar (`Ctrl+B`), tabbed de-clustered layouts, print-ready white-paper reports, and verified literature DOIs in every module.

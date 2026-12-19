# Changelog

All notable changes to **HelixForge** are documented here.

## `v1.0.0` (2026-12) — Research-Course Gold Standard Release

### Courseware, Reproducibility & Research Standards
- **Python ↔ Standalone JS Numerical Parity Suite (`tests/test_parity.py`)**: Automated cross-engine verification across 30 deterministic endpoints, enforced in GitHub Actions CI.
- **Publication-Grade Figure Export (SVG & 2× PNG)**: Hover/focus export bar on every rendered `.viz-wrap` SVG visualization across all 15 modules, resolving CSS theme variables inline for vector editors and manuscripts.
- **Reproducible JSON Run Export**: Export structured JSON run bundles (`schema: helixforge.run.v1`) alongside Markdown lab reports via Command Palette (`Ctrl+K`) or `window.HelixCourse.downloadJsonReport()`.
- **8 Balanced Graded Practice Challenges**: Expanded to 2 graded challenges per track across all 4 tracks (added **Challenge 7: MCMC Diagnostics & Bursting** in `mod-mc` and **Challenge 8: Metabolic FBA Stoichiometry** in `mod-systems`).
- **Curated Benchmark Dataset Kit (`data/`)**: Added `globins.fasta`, `tp53_cds_pair.fasta`, `promoters_tata.fasta`, `sample_reads.fastq`, `pbmc_expression.csv`, `lipinski_drugs.csv`, and `data/README.md`.
- **Verified Instructor Key & Python Companion**: Added `labs/INSTRUCTOR_KEY.md`, executable `scripts/verify_labs.py` (enforced in CI), and `labs/helixforge_python_companion.ipynb`.
- **Governance & Standards**: Added `CONTRIBUTING.md`, `CHANGELOG.md`, `CITATION.cff`, MIT `LICENSE`, and CI workflows (`.github/workflows/ci.yml`, `deploy-pages.yml`).

### Core Platform & Algorithms
- **15 Scientific Workspaces & 50+ Algorithms** running identically in Python/Tornado and zero-install offline `helixforge-standalone.html`.
- **Course Mode**: 4 structured tracks, 14-week syllabus (`COURSE_GUIDE.md`), 4 assignable lab worksheets (`labs/lab01..04.md`), deep-link sharing, step playback, Substitution Matrix Explorer, Karlin–Altschul calculator, and 2D Phase-Plane / Nullcline explorer.
- **Editorial Paper / Studio Dark Theme**: Collapsible sidebar (`Ctrl+B`), tabbed de-clustered layouts, print-ready white-paper reports, and verified literature DOIs in every module.

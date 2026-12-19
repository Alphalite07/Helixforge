# Computational Biology & Bioinformatics — 14-Week Course Syllabus

**Course Platform:** HelixForge v1.2 (`https://github.com/Alphalite07/Helixforge` · DOI: [10.5281/zenodo.25418955](https://doi.org/10.5281/zenodo.25418955))  
**Level:** Upper-Division Undergraduate / First-Year Graduate  
**Format:** Lecture + Interactive Workbench Lab (Zero-Install Offline HTML or Python CLI)  
**Prerequisites:** Introductory Python (or basic scripting), Introductory Molecular Biology, and Probability / Linear Algebra fundamentals.

---

## 1. Course Overview

This 14-week course teaches the mathematical foundations and practical algorithms of modern computational biology—from dynamic programming and compressed suffix indexing to probabilistic sequence modeling, stochastic biomolecular simulation, 3D structural bioinformatics, single-cell omics, phylogenetics, and metabolic systems biology.

Every lecture connects directly to an interactive, inspectable implementation inside **HelixForge v1.2**. Students never treat algorithms as black boxes: they inspect live DP cell recurrences, verify Burrows–Wheeler LF-mapping step-by-step, monitor 4-chain MCMC Split-$\hat{R}$ diagnostics, and export reproducible JSON Run Bundles and vector SVG/PNG figures for lab submissions.

## 2. Learning Outcomes

By the end of the semester, students will be able to:

1. **Derive and verify sequence algorithms**: Compute global/local/affine alignments (Needleman–Wunsch, Smith–Waterman), interpret Karlin–Altschul E-values, and construct/invert Burrows–Wheeler Transforms and FM-Indexes.
2. **Build probabilistic sequence models**: Decode hidden states via Viterbi and Forward–Backward, train HMMs with Baum–Welch, and discover regulatory motifs via EM and Gibbs Sampling with convergence diagnostics.
3. **Analyze stochastic physical & evolutionary processes**: Simulate stochastic gene expression (Gillespie SSA vs. Tau-Leaping), protein folding (HP lattice & 3D Off-Lattice REMC), and Bayesian phylogenetic MCMC with Split-$\hat{R}$ / ESS / HPD checks.
4. **Evaluate 3D biomolecular structure**: Interpret Ramachandran $(\phi,\psi)$ plots, Kabsch RMSD & TM-scores, AlphaFold pLDDT/PAE/ipTM confidence maps, binding pockets, and deep mutational scanning landscapes.
5. **Execute modern omics & systems analyses**: Perform FASTQ QC, PCA/t-SNE clustering, differential expression volcano plots, variant calling, GWAS, molecular phylogenetics ($dN/dS$), Flux Balance Analysis (FBA), and nonlinear ODE phase-plane analysis.
6. **Produce reproducible computational reports**: Package exact parameters, outputs, and figures using HelixForge's JSON Run Bundles, SVG/PNG figure exports, and Course Portfolio Markdown reports.

## 3. Weekly Schedule (14 Weeks)

| Week | Module / Topic | HelixForge Module(s) | Reading / Dataset | Assessment |
|---|---|---|---|---|
| **1** | Foundations of Sequence Alignment & Edit Distance | Alignment Workbench | `data/globins.fasta` | Track 1, Lesson 1 |
| **2** | Substitution Matrices (BLOSUM/PAM), Affine Gaps & MSA | Alignment + Matrix Explorer | `data/globins.fasta` | Lab 1 Part A |
| **3** | Heuristic Search (BLAST), Karlin–Altschul Statistics & Dot Plots | BLAST & K-mer Search | `data/tp53_cds_pair.fasta` | Challenge 1A |
| **4** | Genome Assembly (De Bruijn), BWT, LF-Mapping & FM-Index | RNA, Assembly & BWT | Built-in 6-Case BWT Suite | **Lab 1 Due** + Challenge 1B |
| **5** | Hidden Markov Models: Viterbi, Forward–Backward & Baum–Welch | HMM Workbench | Dishonest Casino & CpG | Track 2, Lesson 1 |
| **6** | Profile HMMs & Regulatory Motif Discovery (EM + Gibbs Sampling) | HMM + Motif Discovery | `data/promoters_tata.fasta` | Challenge 2A |
| **7** | Monte Carlo Integration, Variance Reduction & Metropolis–Hastings | Monte Carlo & Sandbox | Classical MC Apps | **Lab 2 Part A** |
| **8** | Gillespie SSA vs. Tau-Leaping, 3D REMC & 4-Chain Bayesian MCMC | Monte Carlo & Sandbox | Built-in K2P & Telegraph | **Lab 2 Due** + Challenge 2B |
| **9** | Protein 3D Geometry, Ramachandran Dihedrals & Kabsch Alignment | Structure & AlphaFold | Built-in PDB Presets | Track 3, Lesson 1 |
| **10** | AlphaFold pLDDT/PAE/ipTM, Binding Pockets & Docking | Structure + Structural Pro | Built-in Complex Presets | Challenge 3A |
| **11** | RNA MFE Folding, Inverse Folding, MD & Cheminformatics (ADMET) | RNA + Design + Chem | `data/lipinski_drugs.csv` | **Lab 3 Due** + Challenge 3B |
| **12** | NGS Quality Control, Variant Calling, GWAS & ChIP-seq Peaks | Genomics + NGS/GWAS | `data/sample_reads.fastq` | Track 4, Lesson 1 |
| **13** | Single-Cell Omics (PCA/Volcano), Phylogenetics & $dN/dS$ | Omics ML + Phylogenetics | `data/pbmc_expression.csv` | Challenge 4A |
| **14** | Systems Biology (FBA, RK4 ODEs, Phase Planes) & Final Capstone | Systems Bio + Algo Lab | Central Carbon + Toggle | **Lab 4 Due** + Challenge 4B + Portfolio |

## 4. Grading & Assessment Structure

| Component | Weight | Submission Format |
|---|---|---|
| **4 Guided Computational Labs** (`labs/lab01..04.md`) | 40% | Written answers + exported JSON Run Bundles + SVG/PNG figures |
| **4 Course Tracks & 8 Interactive Challenges** | 20% | Exported **Course Portfolio (Markdown)** + Progress JSON |
| **Python Companion Notebook** (`labs/helixforge_python_companion.ipynb`) | 15% | Executed `.ipynb` replicating workbench runs programmatically |
| **Midterm Exam (Weeks 1–7 Concepts)** | 10% | Closed-note derivations + open-HelixForge verification |
| **Final Reproducible Capstone Project** | 15% | Independent dataset analysis using HelixForge + Python API |

*Instructors*: Use [INSTRUCTOR_KEY.md](file:///x:/Git_Work/helixforge/labs/INSTRUCTOR_KEY.md) and run `python scripts/verify_labs.py` to verify all numerical reference answers against the active engine before each term.

## 5. Software Access & Equity Policy (Zero-Install Offline Mode)

No student is required to install compilers, Docker, conda, or paid software:

- **Option A (Zero-Install Offline HTML)**: Download `helixforge-standalone.html` from the course LMS or GitHub Release `v1.2` and open it directly in any modern browser (Chrome, Edge, Firefox, Safari). Works 100% offline with identical numerical results.
- **Option B (Local Python Server / CLI)**: Install with `pip install -e .` and run `helixforge` (or `python server.py --port 8765`).
- **Option C (Programmatic Python Companion)**: Run `labs/helixforge_python_companion.ipynb` in Jupyter or VS Code to call `engine.*` functions directly.

## 6. Academic Integrity & Reproducibility Policy

Students are encouraged to discuss biological interpretations with peers, but all lab write-ups and exported Course Portfolios must reflect individual work. Every quantitative claim in a lab submission must cite the exact algorithm parameters (or attach the HelixForge JSON Run Bundle) so results are 100% reproducible by the teaching staff.

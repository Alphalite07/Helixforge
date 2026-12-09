# HelixForge (`v1.2`)

**HelixForge** is an all-in-one bioinformatics, structural biology, systems biology, and computational algorithms workbench designed in a clean editorial format. Every core algorithm includes interactive visualizers, step-by-step arithmetic inspectors, equations, primary literature references, inline help, and **both biological and non-biological playgrounds**.

For full explanations, equations, ChimeraX CLI commands, worked examples, and API reference, see **[DOCS.md](DOCS.md)** or open **Docs & Cookbook** inside the web app.

## Quick Start (Web Server OR Double-Click Standalone HTML)

**Option A — Zero-Install Standalone Edition (No Server Required):**
Double-click [`helixforge-standalone.html`](helixforge-standalone.html) directly in any modern browser (`file://`) — all 15 modules and 50+ algorithms run locally in pure client-side JavaScript (rebuild anytime via `python scripts/build_standalone.py`).

**Option B — Local Python / Tornado Server:**

```bash
git clone https://github.com/Alphalite07/Helixforge.git
cd Helixforge
pip install -r requirements.txt
python server.py
```

Open `http://127.0.0.1:8765` in your browser. To run on a custom port, set `HELIXFORGE_PORT` (e.g. `HELIXFORGE_PORT=8766 python server.py`).

## Run Automated Tests

```bash
python -u -m unittest tests.test_helixforge.TestBioEngines -v
python -u -m unittest tests.test_helixforge.TestHelixForgeAPI -v
```

## What's New in `v1.2`
- **Zero-Install Standalone HTML Edition**: Pure client-side engine (`standalone/engine_core.js` + `standalone/engine_bio2.js`) compiled into [`helixforge-standalone.html`](helixforge-standalone.html) via `scripts/build_standalone.py`.
- **Editorial Workbench UI & Collapsible Sidebar**: Warm archival paper theme by default (with **Paper / Dark** toggle), `Source Serif 4` / `Inter` / `IBM Plex Mono` typography, `Ctrl+B` collapsible sidebar for wide views, print-ready white-paper reports, and rich **How it works & math / Why This Design / Tradeoffs / Help / References** drawers across all 15 modules.
- **By-Hand HMM Arithmetic & Trellis Workbench**: 4-step interactive tab inside **Hidden Markov Models** with DNA/Protein/custom alphabets, live row-sum matrix validation ($\pi, A, B$), weighted SVG trellis graphs, probability heatmaps, and expandable step-by-step arithmetic logs.
- **Deep Gibbs Motif Math & Early Stopping**: Configurable patience early-stopping, Laplace pseudocounts ($\alpha$), base-2 log-odds PWM & convergence score $L$, $\beta$-annealing with $\pm 1$ phase-shift moves, optional Target Motif % match, IUPAC planted-motif benchmark (`TATAWAWR`), and full **Iteration 1 Step-by-Step Derivation** tables (raw counts, $+\alpha$ formulas, and window $Q(w)/P(w)$ roulette weights).
- **Complete BWT, Inverse BWT & Bio RLE Suite**: Custom priority-0 sentinel `$` sort key, `AUTO`/`DNA`/`RNA`/`PROTEIN`/`TEXT` type auto-detection, **Inverse BWT (`IBWT`)** decoder from `(BWT, Primary Index)`, complete **C-table & `LF[i] = C[L[i]] + rank` mapping tables**, `Occ(c, row)` checkpoint tables, DNA/Protein/Text RLE run-length clustering & homopolymer / repeated $k$-mer diagnostics, and a 6-case verification suite.
- **Multi-Scale Monte Carlo, REMC, Tau-Leaping & K2P MCMC**: Added **3D Off-Lattice Protein REMC** (Parallel Tempering + Rodrigues pivot + Heat Capacity $C_v(T)$ + Shrake-Rupley SASA & MC Volume), **Telegraph Autoregulatory Promoter** + **Hybrid Poisson $\tau$-Leaping vs Exact SSA** with Fano factors, **Classical/Statistical MC** (Polar cardioid area, Antithetic Variates Integration with VRF, Brownian MSD diffusion, Permutation & Bootstrap tests), **4-Chain Bayesian K2P Phylogenetic MCMC** estimating joint $(d, \kappa)$, and **MC Convergence Diagnostics** (Split-Chain Gelman–Rubin $\hat{R}$, Geyer ESS, Lag Autocorrelation $\rho(k)$ curves, 95% HPD intervals).

## Capabilities Overview
- **Sequences & Algorithms**: Needleman–Wunsch (linear & Gotoh affine), Smith–Waterman, Levenshtein Edit Distance, Word-Level Text Diff, Clickable DP Cell Inspector, Progressive MSA, BLAST (`blastp`/`blastn`), MMseqs2-style k-mer clustering, Aho–Corasick multi-pattern automaton, A\* vs Dijkstra pathfinding.
- **Probabilistic & Stochastic**: HMM (Viterbi Trellis, Forward–Backward, By-Hand Arithmetic & Trellis wizard, Baum–Welch EM, Profile HMM + Casino/Weather/Finance presets), Gibbs Sampler (Log-Odds PWM, Patience, $\beta$-Annealing + Phase-Shift, Step-1 Math Derivation, Sequence Logo), Monte Carlo (2D HP Lattice & 3D Off-Lattice REMC + SASA/Volume, Telegraph Tau-Leaping vs Gillespie SSA, TSP 2-opt Annealing, 2D Ising Phase Transitions, Polar Area / Antithetic Integration / Brownian MSD / Permutation-Bootstrap, Multi-Chain 2D MCMC with Split $\hat{R}$, Geyer ESS & HPD).
- **3D Structure & AlphaFold 3**: WebGL `3Dmol.js` + local 3D engine, ChimeraX CLI, MatchMaker Kabsch 3D superposition (RMSD & TM-score), KVFinder 3D cavity detection, Ligand Docking affinity scorer, AlphaFold DB + ESMFold + `pLDDT`/`pTM`/`ipTM`/PAE, 20xL Deep Mutational Scanning, Inverse Folding Sequence Design, Verlet Polymer MD.
- **Omics, NGS & Systems Biology**: DNA/ORFs/GC Skew, Restriction Gel, CRISPR gRNA, FASTQ QC, scRNA-seq/Tabular PCA + k-Means, Volcano DE + Pathways, NGS Pileup VCF Variant Caller, GWAS Manhattan/Q-Q Plot, ChIP-seq Peak Caller, Metabolic Flux Balance Analysis (FBA), RK4 ODE Integrator (Repressilator, Michaelis–Menten, Lotka–Volterra), Phylogenetics (`NJ`/`UPGMA`, `dN/dS`, 4-Chain Bayesian K2P MCMC), RNA MFE Folding, De Bruijn Graph Assembly, Forward & Inverse BWT/FM-Index + RLE Stats, PopGen, SMILES Cheminformatics.

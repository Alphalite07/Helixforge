# HelixForge User Manual & Algorithm Cookbook

Welcome to **HelixForge (`v1.2`)** — an interactive bioinformatics, computational biology, and general algorithms workbench designed so you can both **run real scientific analyses** and **understand & experiment with the underlying algorithms** in biological and non-biological domains.

You can also browse an interactive version of this cookbook directly inside the app under **Docs & Cookbook** (`1-click` example launchers included), or inspect per-module equations, help, and verified citations via **How it works & math**, **Help & tips**, and **References**.

---

## Table of Contents

1. [Getting Started](#1-getting-started)
2. [Dynamic Programming & Sequence Alignment](#2-dynamic-programming--sequence-alignment)
3. [BLAST & K-mer Clustering](#3-blast--k-mer-clustering)
4. [Hidden Markov Models (HMM)](#4-hidden-markov-models-hmm)
5. [Gibbs Sampling & EM Motif Discovery](#5-gibbs-sampling--em-motif-discovery)
6. [Monte Carlo, Simulated Annealing & MCMC Lab](#6-monte-carlo-simulated-annealing--mcmc-lab)
7. [AlphaFold 3, Variant DMS, Inverse Folding & MD](#7-alphafold-3-variant-dms-inverse-folding--md)
8. [ChimeraX 3D Studio, MatchMaker & Docking](#8-chimerax-3d-studio-matchmaker--docking)
9. [Genomics, scRNA-seq PCA & Volcano DE](#9-genomics-scrna-seq-pca--volcano-de)
10. [NGS Variant Calling, GWAS & ChIP-seq](#10-ngs-variant-calling-gwas--chip-seq)
11. [Systems Biology: Metabolic FBA & RK4 ODEs](#11-systems-biology-metabolic-fba--rk4-odes)
12. [Phylogenetics & Selection (`dN/dS`)](#12-phylogenetics--selection-dnds)
13. [RNA Folding, De Bruijn Assembly & BWT/FM-Index](#13-rna-folding-de-bruijn-assembly--bwtfm-index)
14. [CS & Graph Algorithms Lab (`Aho–Corasick`, `A*` vs `Dijkstra`)](#14-cs--graph-algorithms-lab-ahocorasick-a-vs-dijkstra)
15. [Population Genetics & SMILES Cheminformatics](#15-population-genetics--smiles-cheminformatics)
16. [Course Mode & Teaching Tools](#16-course-mode--teaching-tools)
17. [REST API Reference](#17-rest-api-reference)

---

## 1. Getting Started

**Standalone Mode (Zero Installation):** Open [`helixforge-standalone.html`](helixforge-standalone.html) directly in Chrome, Edge, or Firefox via `file://`. Rebuild it after modifying `static/` or `standalone/` via:

```bash
python scripts/build_standalone.py
```

**Local Python Server Mode:**

```bash
git clone https://github.com/Alphalite07/Helixforge.git
cd Helixforge
pip install -r requirements.txt
python server.py
```

Open `http://127.0.0.1:8765` in your browser. Press `Ctrl+B` (or click the top-left sidebar button) to hide/show the navigation sidebar for extra horizontal room, press `Ctrl+K` (or `Cmd+K`) anywhere for **Jump to tool**, inspect **Why This Design?** & **Considerations & Tradeoffs** inside every module's **How it works & math** drawer, toggle **Editorial Paper / Studio Dark**, or use **Print view** for clean white-paper reports.

**Live Demo Mode:** <https://alphalite07.github.io/Helixforge/> serves the same standalone bundle from GitHub Pages. The top bar shows a **Live Demo · Standalone** pill, and **Download Offline** saves the current page as `helixforge-standalone.html`. When the browser is offline, a banner states that live PDB and AlphaFold DB fetches are unavailable and that the built-in samples and local folding still work.

If port `8765` is in use, override it:

```powershell
# PowerShell
$env:HELIXFORGE_PORT = "8766"
python server.py
```
```bash
# macOS / Linux
HELIXFORGE_PORT=8766 python server.py
```

---

## 2. Dynamic Programming & Sequence Alignment

### How the Algorithm Works
Dynamic programming fills an $(n+1) \times (m+1)$ table $DP[i][j]$ representing the best alignment score of prefixes $A[1..i]$ and $B[1..j]$:

$$DP[i][j] = \max \begin{cases} DP[i-1][j-1] + s(A_i, B_j) & \text{(Diagonal: match/substitution)} \\ DP[i-1][j] + g & \text{(Up: gap in B)} \\ DP[i][j-1] + g & \text{(Left: gap in A)} \end{cases}$$

- **Needleman–Wunsch (Linear & Gotoh Affine)**: Global end-to-end alignment; Gotoh affine uses separate gap-open and gap-extend penalties via 3 state matrices ($M, X, Y$).
- **Smith–Waterman**: Adds a `0` floor at every cell and traces back from the global maximum to find the highest-scoring local match.
- **Interactive Cell Inspector**: Click **any cell** in the rendered DP matrix to view the exact numerical `Diag`, `Up`, and `Left` arithmetic.
- **Substitution Matrix Explorer**: Shows BLOSUM62 or PAM250 as a colour-coded heatmap. Click any cell to read its derivation: raw score in half-bits, `bits = score/2`, the odds `q_ij/(p_i p_j) = 2^bits`, the background frequencies and the expected pair frequency. Summary statistics are the expected score under the background model and the relative entropy in bits.

### Worked Examples
- **Bio Example**: Align `HEAGAWGHEE` vs `PAWHEAE` using `BLOSUM62` (`Global NW` or `Local SW`).
- **Non-Bio Example (Levenshtein Edit Distance)**: Switch to `Text / Edit Distance`, enter `INTENTION` vs `EXECUTION`, and click **Edit Distance** (outputs exact minimum edit distance `5`).
- **Non-Bio Example (Word Diff)**: Click **Word-Diff Preset** (`Tokenization = Words (diff)`) to align two English sentences token-by-token like `git diff`.

---

## 3. BLAST & K-mer Clustering

### How It Works
- **BLAST (`blastp` / `blastn`)**:
  1. Indexes query $k$-mers ($k=3$ for protein with BLOSUM62 neighborhood words $\ge 11$; $k=7$ for DNA).
  2. Finds seed hits in the database and extends ungapped High-Scoring Segment Pairs (HSPs) until score drops by more than $X$.
  3. Refines the top region with gapped Smith–Waterman and computes Bit Score $S' = \frac{\lambda S - \ln K}{\ln 2}$ and E-value $E = m n e^{-\lambda S}$.
- **MMseqs2-Style K-mer Clustering**: Extracts $k$-mer sets per sequence, sorts by length, and greedily clusters sequences exceeding a Jaccard similarity threshold.

### Karlin–Altschul E-Value & Bit-Score Calculator

Inside the BLAST module, enter a raw score $S$, query length $m$, database residues $n$ and an E-value cutoff. The calculator reports the bit score $S' = (\lambda S - \ln K)/\ln 2$, the E-value $E = mn e^{-\lambda S}$, the p-value $1 - e^{-E}$, and the raw score you would need to reach the cutoff. Two plots show E-value against raw score and E-value against database size (from $10^2$ to $10^{10}$ residues). Use **Scale database ×10** to watch significance erode as the search space grows. The engine uses the NCBI gapped parameters: blastp $\lambda = 0.318$, $K = 0.134$; blastn $\lambda = 1.33$, $K = 0.621$.

---

## 4. Hidden Markov Models (HMM)

### How It Works
An HMM models a sequence of observations $O_1 \dots O_T$ generated by hidden discrete states $S_1 \dots S_K$:
- **Viterbi Algorithm**: Finds the single most probable hidden state path $\arg\max_Q P(Q, O \mid \lambda)$ in log-space. Inspect every step in the **Viterbi Trellis Log-Scores** box.
- **Forward–Backward**: Computes the exact marginal posterior probability $P(q_t = s \mid O_1 \dots O_T)$ at every time step $t$.
- **By-Hand Arithmetic & Trellis**: 4-step interactive workbench for defining DNA, Protein, or custom alphabets (e.g., `HT`), filling $\pi / A / B$ matrices with `Random` / `Clear` and live row-sum checks, visualizing weighted SVG trellis diagrams or shaded tables, auditing the Viterbi traceback, and expanding full step-by-step arithmetic logs.
- **Baum–Welch (EM)**: Learns unknown transition and emission matrices from unlabeled sequences by iteratively maximizing log-likelihood.
- **Profile HMM**: Builds match/insert/delete state emissions from aligned family sequences and scores query sequences by log-odds.

### Worked Examples
- **Bio**: Select `Bio: CpG Island Detector (DNA)` or `Bio: Transmembrane Helix Topology` and click **Decode (Viterbi + Posterior)**, or open **By-Hand Arithmetic & Trellis** and click **Load CpG Mini (CGCG)**.
- **Non-Bio (Dishonest Casino)**: Select `Sandbox: Dishonest Casino (Fair vs Loaded Die)` with rolls `1 3 5 2 4 1 6 6 6 ...` to detect runs where the dealer swapped in the loaded die (`P(6)=0.5`).
- **Non-Bio (Weather / Finance / Coin)**: Try `Sandbox: Weather Inference (Sunny/Rainy)`, `Sandbox: Bull / Bear Market Regime`, or **Load Coin Flip (HHTTHHH)** in the By-Hand tab.

---

## 5. Gibbs Sampling & EM Motif Discovery

### How It Works
Given $N$ unaligned sequences containing an unknown motif of width $W$:
1. Initialize random start offsets $a_1 \dots a_N$ across `num_restarts` restarts (analogous to random weight initializations in SGD).
2. **Predictive Update (Zero Leakage)**: Hold out sequence $z$, build a Position Weight Matrix $Q$ with Laplace pseudocounts ($+\alpha$) from the remaining $N-1$ windows so sequence $z$ does not bias its own score.
3. **Odds-Ratio Roulette Sampling**: Compute zero-order background $P(b)$ across all sequences, score every window $w$ by $R(w) = \prod_{j=1}^W \frac{Q_j(w_j)}{P(w_j)}$ (normalizing GC/AT bias), and draw probabilistically via roulette wheel (preventing greedy local traps). Optionally ramp inverse temperature $\beta \in [0.5, 1.5]$ and run $\pm 1$ phase-shift moves.
4. **Log-Odds & Early Stopping**: Evaluate base-2 Log-Odds Matrix $\log_2(Q/P)$ and convergence score $L = \sum \log_2 R(w_i)$ (preventing probability underflow) with configurable `patience` early stopping.

### Worked Examples & Step-by-Step Math Proof
- **4-Seq Lecture Demo (`GATTACA`)**: Click **4-Seq Lecture Demo** to inspect the exact **Step-by-Step Math Derivation (Iteration 1 Proof)** — held-out sequence exclusion, raw count matrix (`bg0` + `Pos 1..W`) before pseudocounts, `(count+alpha)/(total+4*alpha)` derivations, and window-by-window $Q(w)$, $P(w)$, and $R(w)=Q/P$ roulette probabilities.
- **Planted `TATAWAWR` Benchmark**: Click **Planted `TATAWAWR`** to synthesize 16 promoters carrying mutated IUPAC motifs and benchmark % site recovery with annealing + phase shifts.
- **Non-Bio**: Switch to `Noisy Text / Logs` to extract a recurring `ERROR_404` / `ERR0R_404` fuzzy signature from noisy strings.

---

## 6. Monte Carlo, Simulated Annealing & MCMC Lab

- **Protein Folding (2D HP Lattice & 3D Off-Lattice REMC + SASA/Volume)**:
  - *2D HP Lattice*: Self-avoiding walk with Metropolis pivot moves to maximize `H–H` contacts.
  - *3D Off-Lattice REMC (Parallel Tempering)*: Coarse-grained $C_\alpha$ harmonic bond + sequence-dependent 12-6 Lennard-Jones potential with 70% local Gaussian / 30% **3D Rodrigues' Pivot** moves across geometric temperature replicas, swap acceptance rate, Heat Capacity $C_v(T) = \text{Var}(E)/T^2$, drag-to-rotate 3D backbone viewer, plus **Hit-or-Miss Molecular Volume** and **Shrake–Rupley Monte Carlo SASA**.
- **Stochastic Gene Kinetics (Gillespie SSA & Hybrid Poisson $\tau$-Leaping)**: Supports `Telegraph Autoregulatory Promoter` (`G_off`, `G_on`, `mRNA`, `Protein` negative feedback), `Gene Expression`, `Toggle Switch`, and `SIR`; compare Exact SSA vs Hybrid $\tau$-Leaping side by side with steady-state **Fano Factors ($\sigma^2/\mu$)** to quantify transcriptional bursting.
- **Classical, Geometric & Statistical Monte Carlo**:
  - *Hit-or-Miss Area ($\pi$ & Polar Cardioid Lens)*: Estimate area and standard error $\text{SE} = V_{\mathcal{B}}\sqrt{\hat{p}(1-\hat{p})/N}$.
  - *1D Definite Integration & Antithetic Variance Reduction*: Compare Crude MC against Antithetic pairs $(u, 1-u)$ on $e^{-x^2}$, $\sin(x)$, or $x^2 e^x$, measuring Variance Reduction Factor ($\text{VRF}$).
  - *Brownian Random-Walk Diffusion*: Recover empirical diffusion coefficient $\hat{D}$ from $\text{MSD}(t) = 2dDt$.
  - *Permutation Test & Bootstrap CI*: Non-parametric two-sample exchangeability null distribution, $p$-value, and 95% bootstrap confidence interval.
- **TSP Annealing & 2D Ising Ferromagnet**: Interactive clickable 2-opt tour optimizer and $T_c = 2.269$ spin-lattice phase transition explorer.
- **Multi-Chain 2D MCMC & Convergence Diagnostics**: 4-chain Metropolis-Hastings on `banana`, `bimodal`, and `ring` targets with **Split Gelman–Rubin ($\hat{R} < 1.05$)**, **Geyer Initial Positive Sequence ESS**, **95% HPD Intervals**, and **Lag Autocorrelation $\rho(k)$** plots.

---

## 7. AlphaFold 3, Variant DMS, Inverse Folding & MD

- **AlphaFold 3 Metrics**: Evaluates per-residue `pLDDT`, global fold confidence `pTM`, multi-chain interface confidence `ipTM`, pairwise chain `ipTM`, and interactive clickable **PAE Matrix**.
  - *Example*: Click **Insulin A/B Complex** or fetch UniProt `P01308` / `P04637` live from AlphaFold DB.
- **Deep Mutational Scanning (DMS)**: Computes a $20 \times L$ saturation mutagenesis pathogenicity matrix combining BLOSUM62 penalties, secondary-structure propensity disruption, and hydropathy shifts.
- **Inverse Folding Sequence Design**: Simulated annealing optimizer (ProteinMPNN-style) designing an amino acid sequence tailored to a target secondary-structure string (`H/E/C`).
- **Verlet Molecular Dynamics (MD)**: 2D Velocity-Verlet integrator for a bonded polymer under harmonic + Lennard–Jones forces, plotting Kinetic, Potential, and Total Energy conservation.

---

## 8. ChimeraX 3D Studio, MatchMaker & Docking

- **3D Viewport**: Uses hardware-accelerated WebGL (`3Dmol.js`) when online and automatically falls back to the built-in 3D engine offline.
- **ChimeraX Command Console**:
  - `open 1UBQ_AF` / `open 1BNA_DNA` / `open 1UBQ` (live RCSB fetch)
  - `style cartoon` | `style ballstick` | `style spacefill` | `style wireframe`
  - `color plddt` | `color ss` | `color rainbow` | `color chain` | `color element`
  - `spin on` / `spin off`, `surface on` / `surface off`, `bg black|navy|white`
  - `select :A` (chain), `select :10,15,20` (residues), `select all`
  - `kvfinder` (detects 3D cavities and renders pocket spheres)
  - `reset`, `help`
- **Ramachandran & Contact Map (synchronised)**: The diagnostics card shows a $(\phi, \psi)$ plot and a Cα contact map for the loaded structure. Click any point in the Ramachandran plot to select that residue in the 3D viewport and read the selection in the ChimeraX console. Sequence chips below the diagnostics also select the matching residue.
- **MatchMaker 3D Superposition**: Exact Horn quaternion Kabsch alignment computing optimal 3D rotation, **RMSD ($\text{\AA}$)**, **TM-score**, and per-residue displacement.
- **Ligand Docking Scorer**: Detects the top druggable pocket and estimates binding free energy $\Delta G$ (kcal/mol) and $K_d$ ($\mu\text{M}$).

---

## 9. Genomics, scRNA-seq PCA & Volcano DE

- **DNA / Protein / Restriction Gel / CRISPR / FASTQ QC**: 6-frame ORFs, GC skew, $M_w$ & $pI$, virtual agarose gel bands, SpCas9/Cas12a gRNA scoring, and Phred+33 per-base QC.
- **scRNA-seq & Tabular PCA + k-Means**: Exact covariance PCA (via Jacobi eigendecomposition) + k-Means clustering on built-in PBMC single-cell expression (`72` cells, `8` markers), multivariate Iris data (Non-Bio), or custom CSV.
- **Volcano Differential Expression**: Welch $t$-test $\log_2\text{FC}$, $-\log_{10}(p)$, Benjamini–Hochberg FDR, and pathway overrepresentation.

---

## 10. NGS Variant Calling, GWAS & ChIP-seq

- **Variant Caller**: Maps short reads to a reference, builds per-base pileup, computes Variant Allele Frequency (VAF) & Phred GQ, and outputs **VCFv4.2** calls.
- **GWAS Manhattan & Q-Q Plot**: Multi-chromosome $-\log_{10}(p)$ Manhattan plot with genome-wide significance line ($5\times 10^{-8}$), Q-Q plot, and genomic inflation factor $\lambda_{GC}$.
- **ChIP-seq Peak Caller**: Z-score / Poisson sliding-window peak calling reporting summit coordinates and peak enrichment.

---

## 11. Systems Biology: Metabolic FBA & RK4 ODEs

- **Metabolic Flux Balance Analysis (FBA)**: Solves steady-state stoichiometry $S \cdot v = 0$ on Central Carbon Metabolism maximizing ATP yield. Compare `O2 = 20` (Aerobic respiration: `34 ATP/glucose`) vs `O2 = 0` (Anaerobic fermentation: `2 ATP/glucose`).
- **RK4 ODE Integrator**: 4th-order Runge–Kutta solver for the 3-gene **Repressilator** oscillator, **Michaelis–Menten** enzyme kinetics, **Lotka–Volterra** predator–prey cycles (Non-Bio), and the **Genetic Toggle Switch**.
- **Genetic Toggle Switch (bistability)**: $\dot u = \alpha_1/(1+v^n) - u$ and $\dot v = \alpha_2/(1+u^n) - v$. Two stable states exist with an unstable saddle between them. The ODE tab integrates the switch, and the extra info reports the fixed points.
- **Phase Plane & Nullclines**: Pick the toggle switch or Lotka–Volterra. The panel draws the vector field, both nullclines ($\dot x = 0$ in orange, $\dot y = 0$ in blue) and the fixed points, filled when stable. Students can see why the middle toggle-switch state is a saddle and how the separatrix decides the winner.

---

## 12. Phylogenetics, Selection (`dN/dS`) & Bayesian K2P MCMC

- Build **Neighbor-Joining** or **UPGMA** trees under p-distance, Jukes–Cantor, or Kimura 2-Parameter models with Newick export, including the **Non-Bio Language Cognate Evolution** preset (`English`, `German`, `Latin`, `Spanish`, `French`).
- **Nei–Gojobori `dN/dS`**: Classifies coding sequence pairs under Purifying ($<0.8$), Neutral, or Positive ($>1.2$) selection.
- **Bayesian K2P Phylogenetic MCMC**: Runs 4 independent log-scale Random-Walk Metropolis–Hastings chains with exact Hastings Jacobian $\ln(\theta^*/\theta)$ under the closed-form Kimura 2-Parameter CTMC likelihood to estimate joint posterior $(d, \kappa)$, plotting the 2D posterior scatter, Split $\hat{R}$, Geyer ESS, 95% HPD credible intervals, and multi-chain autocorrelation $\rho(k)$ curves.

---

## 13. RNA Folding, De Bruijn Assembly & BWT/FM-Index

- **RNA MFE Folding**: Zuker/Nussinov dynamic programming yielding dot-bracket notation, MFE (kcal/mol), and interactive arc diagram.
- **De Bruijn Assembler**: Builds $k$-mer overlap graphs and extracts Eulerian unitig contigs with `N50`/`L50` stats (works on DNA reads or English phrase fragments).
- **Forward BWT, Inverse BWT (`IBWT`), LF-Mapping & FM-Index**:
  - Auto-detects/validates `DNA`, `RNA`, `PROTEIN`, and `TEXT` inputs using a priority-0 sentinel `'$'` sort comparator so `'$'` always precedes spaces and ASCII symbols.
  - Displays unsorted shifts (Step 1), sorted cyclic rotation matrix & Suffix Array `SA` (Step 2), Primary Index, complete **C-Table**, **LF-Mapping vector** ($\text{LF}[i] = C[L[i]] + \text{rank}_0(L[i])$), **`Occ(c, row)` checkpoints**, and step-by-step arithmetic backward search intervals.
  - **Inverse BWT Decoder**: Paste any BWT string with `'$'` (e.g. `ANNB$AA`, Primary Index `4`) to reconstruct the original sequence in $O(N)$ without storing the $N \times N$ matrix.
  - **Bioinformatics Composition & RLE Clustering**: Computes GC/AT% or amino acid frequencies, detects homopolymers & repeated $k$-mers ($k=2,3,4$), compares Original vs BWT Run-Length Encoding (`RLE`) compression, and runs a 6-case verification suite (`GATTACA`, `AAAAAA`, `ATGCGATC`, `AUGCUAGC`, `MKWVTFISLL`, `BANANA`).

---

## 14. CS & Graph Algorithms Lab (`Aho–Corasick`, `A*` vs `Dijkstra`)

- **Aho–Corasick Automaton**: Builds a trie with BFS failure links to match multiple DNA adapters/motifs—or security log keywords—simultaneously in $O(n + z)$ time.
- **A\* vs Dijkstra Pathfinding Grid**: Click any grid cell to place/remove obstacle walls and directly compare how many nodes A\* explores vs Dijkstra.

---

## 15. Population Genetics & SMILES Cheminformatics

- **Hardy–Weinberg & Wright–Fisher Drift**: $\chi^2$ equilibrium test + multi-replicate finite-population allele frequency drift trajectories.
- **SMILES Drug-Likeness**: Parses molecular formula, MW, HBD, HBA, TPSA, LogP estimate, and Lipinski Rule of 5 (`Aspirin`, `Caffeine`, `Penicillin G`, or custom SMILES).

---

## 16. Course Mode & Teaching Tools

### Course Tracks

The **Course Tracks** view groups all 15 modules into four university-style tracks (Sequences & Indexing; Probabilistic Models & Sampling; Structure & Design; Omics, Phylogenetics & Systems). Each unit lists learning objectives, an estimated duration, a recommended preset, and a **Complete** checkbox. Completion is stored in `localStorage` under `helixforge-course-done` and drives the overall progress bar. **Run preset** opens the module and applies the recommended configuration.

### Practice Challenges

Six flagship modules have a **Practice** panel with instant grading, progressive hints and an explanation that links back to the module equation:

| Module | Challenge | Grading |
|---|---|---|
| Alignment & DP | DP cell score and traceback move | exact score and move, 2 points |
| HMM | Masked Viterbi state and log-probability | exact state, log-probability within 0.06, 2 points |
| Gibbs & Motif | Planted motif consensus recovery | positional agreement, 70% to pass |
| BWT & FM-Index | BWT string, primary index, match count | 3 points, all exact |
| Phylogenetics | UPGMA first merge and height | pair and height, 2 points |
| AlphaFold | PAE and pLDDT interpretation | three multiple-choice questions |

Best scores are stored in `localStorage` under `helixforge-challenge-best` and appear in the exported lab report.

### Step-by-Step Playback

A **Playback** card is available in Alignment (DP fill), HMM (trellis walk), Gibbs (information-content trajectory), Monte Carlo (Gillespie trajectory and Ising thermalisation) and the graph lab (A* frontier). Controls: **Play/Pause**, **Step back**, **Step forward**, and a speed slider from 0.25× to 4×. With the card open, <kbd>Space</kbd> plays or pauses and the arrow keys step.

### Shareable Deep Links

The header **Share Link** button copies a URL such as `#m=mod-hmm&tab=hmm-decode&hmm-preset=cpg_island&hmm-seq=GCGC`. The hash stores the module, the active tab, and the whitelisted inputs for that module. On load the app restores all of them, so an instructor can paste one link into a slide or a syllabus.

### Exportable Lab Report

**Export Lab Report** downloads a Markdown file with the module, its scope, every serialised input, the computed metrics, the key equation, the challenge score and reflection prompts. **Print lab report** renders the same content as a clean white-paper page for printing or PDF export.

### Command Palette and Shortcuts

<kbd>Ctrl</kbd>+<kbd>K</kbd> (or <kbd>Cmd</kbd>+<kbd>K</kbd>) opens a fuzzy search across all modules, 50+ algorithms, course tracks, presets and glossary terms. <kbd>?</kbd> opens the shortcuts list.

---

## 17. REST API Reference

All endpoints accept `POST` JSON (except `/api/health` and `/api/samples` which use `GET`) and return `{"ok": true, "data": ...}`:

- `/api/align/global`, `/api/align/local`, `/api/align/dotplot`, `/api/align/msa`, `/api/align/matrix`
- `/api/blast`, `/api/blast/stats`, `/api/omics/cluster`
- `/api/hmm/decode`, `/api/hmm/train`, `/api/hmm/profile`
- `/api/motif`, `/api/motif/benchmark`
- `/api/mc/fold`, `/api/mc/gillespie`, `/api/mc/bayesian`, `/api/mc/phylo_k2p`, `/api/mc/applications`, `/api/mc/tsp`, `/api/mc/ising`, `/api/mc/pi`, `/api/mc/mcmc2d`
- `/api/structure/predict`, `/api/structure/fold`, `/api/structure/pdb`, `/api/structure/alphafold`, `/api/structure/matchmaker`, `/api/structure/pockets`, `/api/structure/af3`, `/api/structure/dms`, `/api/structure/docking`
- `/api/design/inverse_fold`, `/api/design/md`
- `/api/genomics/dna`, `/api/genomics/protein`, `/api/genomics/digest`, `/api/genomics/crispr`, `/api/genomics/fastq`
- `/api/omics/pca`, `/api/omics/volcano`
- `/api/ngs/variants`, `/api/ngs/gwas`, `/api/ngs/chipseq`
- `/api/systems/fba`, `/api/systems/ode`, `/api/systems/phaseplane`
- `/api/phylo/tree`, `/api/phylo/dnds`
- `/api/rna/fold`, `/api/assembly/debruijn`, `/api/assembly/bwt`, `/api/assembly/bwt/decode`
- `/api/algo/aho_corasick`, `/api/algo/pathfind`
- `/api/popgen/sim`, `/api/chem/smiles`

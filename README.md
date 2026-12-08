# HelixForge (`v3.0.0`)

**HelixForge** is an all-in-one bioinformatics, structural biology, systems biology, and computational algorithms workbench. Every core algorithm includes interactive visualizers, step-by-step inspectors, and **both biological and non-biological playgrounds**.

For full explanations, equations, ChimeraX CLI commands, worked examples, and API reference, see **[DOCS.md](DOCS.md)** or open **Docs & Examples Guide** inside the web app.

## Quick Start

```bash
pip install -r requirements.txt
python server.py
```

Open `http://127.0.0.1:8765` in your browser. To run on a custom port, set `HELIXFORGE_PORT` (e.g. `HELIXFORGE_PORT=8766 python server.py`).

## Run Automated Tests

```bash
python -u -m unittest tests.test_helixforge.TestBioEngines -v
python -u -m unittest tests.test_helixforge.TestHelixForgeAPI -v
```

## Capabilities Overview
- **Sequences & Algorithms**: Needleman–Wunsch (linear & Gotoh affine), Smith–Waterman, Levenshtein Edit Distance, Word-Level Text Diff, Clickable DP Cell Inspector, Progressive MSA, BLAST (`blastp`/`blastn`), MMseqs2-style k-mer clustering, Aho–Corasick multi-pattern automaton, A\* vs Dijkstra pathfinding.
- **Probabilistic & Stochastic**: HMM (Viterbi Trellis, Forward–Backward, Baum–Welch EM, Profile HMM + Casino/Weather/Finance presets), Gibbs Sampler with step-by-step slider & Sequence Logo, Monte Carlo (HP Protein Folding, Gillespie SSA, TSP Simulated Annealing, 2D Ising Phase Transitions, Monte Carlo $\pi$, 2D MCMC).
- **3D Structure & AlphaFold 3**: WebGL `3Dmol.js` + local 3D engine, ChimeraX CLI, MatchMaker Kabsch 3D superposition (RMSD & TM-score), KVFinder 3D cavity detection, Ligand Docking affinity scorer, AlphaFold DB + ESMFold + `pLDDT`/`pTM`/`ipTM`/PAE, 20xL Deep Mutational Scanning, Inverse Folding Sequence Design, Verlet Polymer MD.
- **Omics, NGS & Systems Biology**: DNA/ORFs/GC Skew, Restriction Gel, CRISPR gRNA, FASTQ QC, scRNA-seq/Tabular PCA + k-Means, Volcano DE + Pathways, NGS Pileup VCF Variant Caller, GWAS Manhattan/Q-Q Plot, ChIP-seq Peak Caller, Metabolic Flux Balance Analysis (FBA), RK4 ODE Integrator (Repressilator, Michaelis–Menten, Lotka–Volterra), Phylogenetics (`dN/dS`), RNA MFE Folding, De Bruijn Graph Assembly, BWT/FM-Index, PopGen, SMILES Cheminformatics.

/* HelixForge Workstation Frontend Controller */

(() => {
  const $ = (id) => document.getElementById(id);
  let lastFoldedStructure = null;
  let viewer3d = null;
  let motifRawText = false;
  let customTspCities = null;
  let lastGibbsSteps = [];

  const MOD_META = {
    "mod-align": ["Alignment & DP Inspector", "Needleman-Wunsch, Smith-Waterman, Levenshtein Edit Distance, Word Diff & MSA"],
    "mod-blast": ["BLAST & K-mer Clustering", "HSP Seed Extension, Bit Score, E-value & Greedy K-mer Clustering"],
    "mod-genomics": ["Genomics, scRNA-seq & Volcano", "ORFs, GC Skew, Virtual Gel, CRISPR gRNA, FASTQ QC, PCA & Volcano Plot"],
    "mod-ngs": ["NGS Variants, GWAS & ChIP-seq", "Read Pileup VCF Caller, Manhattan/Q-Q Plot & Peak Calling"],
    "mod-hmm": ["Hidden Markov Models", "Viterbi Trellis, By-Hand Arithmetic, Forward-Backward, Baum-Welch EM & Profile HMM"],
    "mod-motif": ["Gibbs & EM Motif Finder", "Step-by-Step Predictive Update Inspector, PWM & Sequence Logo"],
    "mod-mc": ["Monte Carlo & MCMC Sandbox", "HP Folding, Gillespie SSA, TSP Annealing, 2D Ising, Monte Carlo Pi & 2D MCMC"],
    "mod-alphafold": ["AlphaFold 3, DMS, Design & MD", "pLDDT, pTM, ipTM, 20xL Mutational Scanning, Inverse Folding & Verlet MD"],
    "mod-chimerax": ["ChimeraX 3D & Docking", "WebGL 3Dmol Viewport, MatchMaker Kabsch RMSD, KVFinder Pockets & Ligand Docking"],
    "mod-systems": ["Systems Biology (FBA & ODE)", "Central Carbon Flux Balance Analysis & RK4 Dynamical Systems"],
    "mod-phylo": ["Phylogenetics & dN/dS", "UPGMA / Neighbor-Joining Trees, Language Cognates & Nei-Gojobori dN/dS"],
    "mod-rna-asm": ["RNA Folding, De Bruijn & BWT", "Zuker/Nussinov MFE Arcs, De Bruijn Contigs & BWT Cyclic Matrix"],
    "mod-algolab": ["CS & Graph Algo Lab", "Aho-Corasick Multi-Pattern Automaton & A* vs Dijkstra Pathfinding"],
    "mod-pop-chem": ["PopGen & Cheminformatics", "Hardy-Weinberg Equilibrium, Wright-Fisher Drift & SMILES Lipinski Rules"],
    "mod-course": ["Course Tracks", "Four study tracks, learning objectives, recommended presets & saved progress"],
    "mod-docs": ["Docs & Cookbook", "Algorithm Reference, Equations & 1-Click Worked Examples"],
  };

  const MOD_GUIDES = {
    "mod-align": {
      eyebrow: "Sequences & Dynamic Programming",
      title: "Alignment & Dynamic Programming",
      desc: "Compare biological sequences or general text token-by-token using Needleman-Wunsch, Gotoh affine gaps, Smith-Waterman local alignment, Levenshtein edit distance, dot plots, and progressive MSA.",
      howItWorks: "Fills an (n+1) × (m+1) matrix DP[i][j] representing the optimal alignment of prefixes A[1..i] and B[1..j]. Gotoh affine gap mode maintains three state tables (M, X, Y) to charge separate gap-open and gap-extend penalties.",
      formula: "DP[i][j] = max( DP[i-1][j-1] + s(Aᵢ, Bⱼ),  DP[i-1][j] + g,  DP[i][j-1] + g )   [floored at 0 for Smith-Waterman]",
      whyDesign: "Gotoh affine gap states (M, X, Y) avoid linearly over-penalizing single biological insertion/deletion events, while Smith-Waterman's zero floor isolates conserved motifs inside divergent flanks.",
      tradeoffs: "Exact O(N·M) time and space guarantees global optimality, unlike seeded heuristics, but scales quadratically on chromosome-length inputs.",
      help: [
        "Click any cell in the rendered Interactive DP Matrix to inspect its exact Diag, Up, and Left arithmetic.",
        "Switch between Bio Sequence (BLOSUM62 / PAM250) and Text / Edit Distance or load the Word-Diff Preset for git-style word alignment.",
        "In Progressive MSA, enter 2 or more FASTA entries to compute a UPGMA guide tree and per-column Shannon conservation.",
      ],
      refs: [
        { cite: "Needleman, S. B. & Wunsch, C. D. (1970). A general method applicable to the search for similarities in the amino acid sequence of two proteins. J. Mol. Biol., 48(3), 443–453.", doi: "https://doi.org/10.1016/0022-2836(70)90057-4" },
        { cite: "Smith, T. F. & Waterman, M. S. (1981). Identification of common molecular subsequences. J. Mol. Biol., 147(1), 195–197.", doi: "https://doi.org/10.1016/0022-2836(81)90087-5" },
        { cite: "Gotoh, O. (1982). An improved algorithm for matching biological sequences. J. Mol. Biol., 162(3), 705–708.", doi: "https://doi.org/10.1016/0022-2836(82)90398-9" },
      ],
    },
    "mod-blast": {
      eyebrow: "Sequence Search & Clustering",
      title: "BLAST Heuristic Search & K-mer Clustering",
      desc: "Find local high-scoring segment pairs (HSPs) using seeded k-mer neighborhood indexing and Karlin-Altschul statistics, or cluster large FASTA sets by k-mer Jaccard similarity.",
      howItWorks: "BLAST indexes query words (k=3 protein, k=7 DNA), locates seed hits in subject sequences, extends ungapped HSPs until score drops by X, and refines top hits with gapped Smith-Waterman. K-mer clustering groups sequences greedily from longest representative down.",
      formula: "Bit Score S' = (λS − ln K) / ln 2      E-value E = m · n · e^(−λS)",
      whyDesign: "Seed-and-extend skips unpromising sequence regions using a pre-indexed k-mer hash table, and Karlin-Altschul scaling converts raw substitution scores into database-size normalized E-values.",
      tradeoffs: "Sub-linear query latency in practice; however, ultra-distant homologs lacking an exact k-mer seed hit may be missed unless Sensitivity / Word Size is lowered.",
      help: [
        "Leave Custom Subject FASTA empty to search the built-in curated database (including human p53, ubiquitin, hemoglobin, and viral sequences).",
        "Click any row in the HSP table to view the gapped alignment, midline identity markers, and seed hit count.",
        "Use K-mer Clustering with k=4 and Min Jaccard=0.25 to separate paralogs/families rapidly.",
      ],
      refs: [
        { cite: "Altschul, S. F., Gish, W., Miller, W., Myers, E. W., & Lipman, D. J. (1990). Basic local alignment search tool. J. Mol. Biol., 215(3), 403–410.", doi: "https://doi.org/10.1016/S0022-2836(05)80360-2" },
        { cite: "Steinegger, M. & Söding, J. (2018). Clustering huge protein sequence sets in linear time (Linclust). Nat. Commun., 9, 2542.", doi: "https://doi.org/10.1038/s41467-018-04964-5" },
      ],
    },
    "mod-hmm": {
      eyebrow: "Probabilistic Sequence Modeling",
      title: "Hidden Markov Models",
      desc: "Decode hidden state paths with Viterbi, inspect exact state posteriors with Forward-Backward, work through step-by-step arithmetic by hand, train parameters with Baum-Welch EM, or score Profile HMMs.",
      howItWorks: "Forward sums over all hidden paths to compute P(O | model); Viterbi takes max over predecessors to find the single best state path; Backward pairs with Forward to compute the exact marginal posterior P(q_t = s | O). Use the 'By-Hand Arithmetic & Trellis' tab for a step-by-step interactive workbook.",
      formula: "α_t(i) = [Σ_j α_{t-1}(j)·A(j,i)] · B(i, o_t)     δ_t(i) = max_j[δ_{t-1}(j)·A(j,i)] · B(i, o_t)     γ_t(i) = α_t(i)·β_t(i) / P(O)",
      whyDesign: "Operating in log-space (log δ_t) prevents severe floating-point underflow on long sequences, while Forward-Backward marginal posteriors capture multi-path uncertainty lost by single Viterbi argmax paths.",
      tradeoffs: "Baum-Welch EM monotonically increases P(O | λ) but only guarantees convergence to a local maximum, making sensible initial emission/transition priors important.",
      help: [
        "Use 'Viterbi, Trellis & Posterior' for built-in biological (CpG island, Splice, Transmembrane) and sandbox (Casino, Weather, Market) presets.",
        "Open 'By-Hand Arithmetic & Trellis' to define custom alphabets/states, edit π/A/B matrices, view weighted SVG trellis diagrams, and expand full arithmetic logs.",
        "Use 'Baum-Welch EM' to learn unknown transition and emission matrices directly from unlabeled sequences.",
      ],
      refs: [
        { cite: "Rabiner, L. R. (1989). A tutorial on hidden Markov models and selected applications in speech recognition. Proc. IEEE, 77(2), 257–286.", doi: "https://doi.org/10.1109/5.18626" },
        { cite: "Durbin, R., Eddy, S., Krogh, A., & Mitchison, G. (1998). Biological Sequence Analysis: Probabilistic Models of Proteins and Nucleic Acids. Cambridge University Press.", doi: "https://doi.org/10.1017/CBO9780511790492" },
        { cite: "Fuentes-Beals, C., Valdés-Jiménez, A., & Riadi, G. (2022). Hidden Markov Modeling with HMMTeacher. PLOS Comput. Biol., 18(2), e1009703.", doi: "https://doi.org/10.1371/journal.pcbi.1009703" },
      ],
    },
    "mod-motif": {
      eyebrow: "Stochastic Pattern Discovery",
      title: "Gibbs Sampling & EM Motif Finder",
      desc: "Discover recurring regulatory DNA motifs or noisy log signatures across unaligned sequences, visualize conservation as a Shannon Sequence Logo, and scrub through individual Gibbs sampling steps.",
      howItWorks: "Gibbs sampling iteratively masks one held-out sequence (preventing self-bias / data leakage), computes a Dirichlet/Laplace-smoothed PWM from the remaining N−1 windows, scores every l-mer by odds ratio R(w) = Q(w)/P(w) against the zero-order background Markov model, and draws a new window via softmax roulette-wheel sampling with patience early stopping and optional β-annealing + ±1 phase-shift moves.",
      formula: "IC_pos = log₂(|Σ|) − (−Σ_c f_c log₂ f_c) bits       R(w) = Π_{j=1..W} Q_j(w_j) / P_bg(w_j)       L = Σ log₂ R(w_i)",
      whyDesign: "Laplace (+α) pseudocounts prevent zero-probability product collapse; dividing by background P(w) prevents GC/AT composition bias from mimicking motifs; roulette-wheel sampling (soft temperature) avoids greedy argmax local traps; log₂(Q/P) eliminates probability underflow.",
      tradeoffs: "Runs in linear O(N) time per sweep without requiring gapped alignments, though motif width W must be specified upfront and multi-restart exploration helps escape local optima.",
      help: [
        "Click '4-Seq Lecture Demo' to run the classic 7-mer GATTACA classroom dataset with full Step-by-Step Math Derivation.",
        "Click 'Planted TATAWAWR' to benchmark recovery on 20 synthetic promoter sequences carrying mutated TATAWAWR sites.",
        "Toggle 'Annealed β + ±1 Phase-Shift' to escape single-base register shifts, or enter a Target Motif to score % site recovery.",
      ],
      refs: [
        { cite: "Lawrence, C. E. et al. (1993). Detecting subtle sequence signals: a Gibbs sampling strategy for multiple alignment. Science, 262(5131), 208–214.", doi: "https://doi.org/10.1126/science.8211139" },
        { cite: "Rouchka, E. C. (2008). A Brief Overview of Gibbs Sampling. University of Louisville Bioinformatics Technical Report.", doi: "https://www.researchgate.net/publication/2336786_A_Brief_Overview_of_Gibbs_Sampling" },
        { cite: "Bailey, T. L. & Elkan, C. (1994). Fitting a mixture model by expectation maximization to discover motifs in biopolymers (MEME). Proc. ISMB, 2, 28–36.", doi: "https://pubmed.ncbi.nlm.nih.gov/7584402/" },
      ],
    },
    "mod-mc": {
      eyebrow: "Stochastic Simulation & Physics",
      title: "Monte Carlo, Simulated Annealing & MCMC",
      desc: "Simulate 2D HP lattice folding, 3D Off-Lattice REMC (Parallel Tempering) with Shrake-Rupley SASA & Volume, exact Gillespie SSA vs Hybrid Tau-Leaping (Telegraph Autoregulatory bursts), TSP 2-opt, 2D Ising phase transitions, Classical MC (Polar area, Antithetic Integration, Brownian Diffusion, Permutation/Bootstrap), and Multi-Chain 2D MCMC with Split R-hat, Geyer ESS & HPD.",
      howItWorks: "Parallel Tempering (REMC) swaps conformations between cold and hot temperature replicas with Boltzmann probability while 3D Rodrigues pivot moves prevent kinetic trapping. Hybrid Tau-Leaping fires exact waiting times for binary promoter switches (G_off ↔ G_on) and Poisson leaps for high-copy mRNA/Protein. Multi-chain MCMC checks Split Gelman-Rubin R-hat (<1.05), FFT-equivalent autocorrelation decay ρ(k), Geyer Initial Positive Sequence ESS, and 95% HPD intervals.",
      formula: "P_swap = min(1, exp((βᵢ−βⱼ)(Eᵢ−Eⱼ)))   |   I_anti = ½(b−a)[f(u)+f(1−u)]   |   MSD(t) = 2·d·D·t   |   R̂ = √[((n−1)W/n + B/n)/W]",
      whyDesign: "Antithetic variates induce negative covariance across monotonic integrand segments; Geyer's truncation prevents noisy tail autocorrelations from destabilizing ESS; Fano factor σ²/μ > 1 cleanly detects transcriptional bursting vs Poisson baselines.",
      tradeoffs: "Replica exchange and multi-chain MCMC multiply compute per sweep by M chains, so rapid convergence verification via R-hat and ESS lets you stop as soon as stationarity is proven.",
      help: [
        "Under Protein Folding, switch Engine to '3D Off-Lattice REMC' to drag-rotate a 3D folded chain and compute MC Molecular Volume, Shrake-Rupley SASA, and Heat Capacity C_v(T).",
        "Under Stochastic Gene Kinetics, select 'Telegraph Autoregulatory Promoter' + 'Compare Exact SSA vs Hybrid Tau-Leaping' to see promoter bursts and Fano factors.",
        "Under Classical & Statistical MC, switch between Hit-or-Miss Pi, Polar Lens Area, 1D Antithetic Integration (Variance Reduction), Brownian MSD Diffusion, and Permutation/Bootstrap Tests.",
      ],
      refs: [
        { cite: "Metropolis, N. et al. (1953). Equation of state calculations by fast computing machines. J. Chem. Phys., 21(6), 1087–1092.", doi: "https://doi.org/10.1063/1.1699114" },
        { cite: "Gillespie, D. T. (1977). Exact stochastic simulation of coupled chemical reactions. J. Phys. Chem., 81(25), 2340–2361.", doi: "https://doi.org/10.1021/j100540a008" },
        { cite: "Gelman, A. & Rubin, D. B. (1992). Inference from iterative simulation using multiple sequences (R-hat). Stat. Sci., 7(4), 457–472.", doi: "https://doi.org/10.1214/ss/1177011136" },
        { cite: "Shrake, A. & Rupley, J. A. (1973). Environment and exposure to solvent of protein atoms. J. Mol. Biol., 79(2), 351–371.", doi: "https://doi.org/10.1016/0022-2836(73)90011-9" },
        { cite: "Lau, K. F. & Dill, K. A. (1989). HP lattice statistical mechanics model. Macromolecules, 22(10), 3986–3997.", doi: "https://doi.org/10.1021/ma00200a030" },
      ],
    },
    "mod-alphafold": {
      eyebrow: "Structural Prediction & Protein Design",
      title: "AlphaFold 3 Metrics, DMS, Inverse Folding & MD",
      desc: "Predict 3D backbones and pLDDT/pTM/ipTM/PAE confidence, fetch live AlphaFold DB entries, run 20×L deep mutational scans, design sequences for target secondary structures, and integrate polymer Verlet MD.",
      howItWorks: "Computes per-residue pLDDT confidence, TM-score approximations (pTM, interface ipTM), and clickable PAE matrices. DMS evaluates 20×L substitutions combining BLOSUM62, secondary-structure disruption, and hydropathy shifts.",
      formula: "pTM = max_i (1/L) Σ_j 1 / (1 + (E[d_ij] / d₀(L))²)       v(t+Δt) = v(t) + ½[a(t)+a(t+Δt)]Δt",
      whyDesign: "Combining residue-level pLDDT with pairwise Predicted Aligned Error (PAE) and interface pTM separates confident local domains from uncertain inter-domain orientations; velocity Verlet preserves symplectic energy stability over time.",
      tradeoffs: "Pure-JS/Python physics fold approximates 3D geometry offline when AlphaFold DB or external structure servers are unreachable; live UniProt fetch pulls experimental AlphaFold DB structures when online.",
      help: [
        "Click 'Insulin A/B Complex' to inspect multi-chain interface ipTM and inter-chain contact distances.",
        "Click any cell in the PAE heatmap to read the exact expected positional error in Ångströms.",
        "Use 'Open in 3D Studio' to transfer the folded or fetched structure directly into ChimeraX 3D.",
      ],
      refs: [
        { cite: "Jumper, J. et al. (2021). Highly accurate protein structure prediction with AlphaFold. Nature, 596, 583–589.", doi: "https://doi.org/10.1038/s41586-021-03819-2" },
        { cite: "Abramson, J. et al. (2024). Accurate structure prediction of biomolecular interactions with AlphaFold 3. Nature, 630, 493–500.", doi: "https://doi.org/10.1038/s41586-024-07487-w" },
        { cite: "Dauparas, J. et al. (2022). Robust deep learning–based protein sequence design using ProteinMPNN. Science, 378(6615), 49–56.", doi: "https://doi.org/10.1126/science.add2187" },
      ],
    },
    "mod-chimerax": {
      eyebrow: "Interactive 3D Molecular Studio",
      title: "ChimeraX 3D Studio, MatchMaker & Docking",
      desc: "Render biomolecules in WebGL 3Dmol.js (with automatic local 3D fallback), run ChimeraX-style CLI commands, detect druggable pockets, superpose structures via Kabsch RMSD, and score ligand binding.",
      howItWorks: "Parses PDB coordinates into backbone torsion angles (Ramachandran φ/ψ), Cα contact maps, and 3D grid cavity clusters (KVFinder-style). MatchMaker computes optimal 3D superposition using Horn's unit quaternion method.",
      formula: "RMSD = √[(1/N) Σ ||R·xᵢ + t − yᵢ||²]       ΔG_est ≈ ΔG_hbond + ΔG_hydrophobic + ΔG_clash",
      whyDesign: "Horn's unit quaternion eigenvector solver finds the exact closed-form 3D rotation without gimbal lock; voxel-probe KVFinder geometry maps buried cavities without grid artifacts.",
      tradeoffs: "Empirical H-bond and hydrophobic contact docking scores rank relative ligand poses rapidly, but omit full receptor side-chain flexibility.",
      help: [
        "Click any amino acid chip in 'Sequence-Structure Sync' to highlight that residue directly in the 3D viewport.",
        "CLI commands: style [cartoon|ballstick|spacefill|wireframe], color [plddt|ss|rainbow|chain|element], spin on, surface on, kvfinder, select :A, open 1UBQ, reset.",
      ],
      refs: [
        { cite: "Pettersen, E. F. et al. (2021). UCSF ChimeraX: Structure visualization for researchers, educators, and developers. Protein Sci., 30(1), 70–82.", doi: "https://doi.org/10.1002/pro.3943" },
        { cite: "Kabsch, W. (1976). A solution for the best rotation to relate two sets of vectors. Acta Cryst. A32, 922–923.", doi: "https://doi.org/10.1107/S0567739476001873" },
        { cite: "Rego, N. & Koes, D. (2015). 3Dmol.js: molecular visualization with WebGL. Bioinformatics, 31(8), 1322–1324.", doi: "https://doi.org/10.1093/bioinformatics/btu829" },
      ],
    },
    "mod-genomics": {
      eyebrow: "Sequence Specs, QC & Single-Cell Omics",
      title: "Genomics, scRNA-seq PCA & Differential Expression",
      desc: "Analyze DNA ORFs and GC skew, protein biophysical properties, virtual agarose restriction digests, CRISPR Cas9/Cas12a gRNAs, FASTQ Phred QC, Jacobi PCA + k-Means, and Volcano plots.",
      howItWorks: "Extracts 6-frame open reading frames, computes Henderson-Hasselbalch protein pI, simulates log-scale gel band migration, decomposes covariance matrices via Jacobi rotations for PCA, and evaluates Welch t-tests with Benjamini-Hochberg FDR.",
      formula: "GC Skew = (G − C) / (G + C)       Phred Q = −10 · log₁₀(P_err)       FDR_i = min_{k≥i}(m · p_k / k)",
      whyDesign: "Jacobi eigenvalue iteration guarantees orthogonal PC axes without external linear algebra dependencies; Benjamini-Hochberg step-up guards false positives across thousands of tested genes.",
      tradeoffs: "Linear PCA assumes variance aligns along orthogonal axes and Welch's t-test assumes approximate normality per group after log transform.",
      help: [
        "In scRNA / CSV PCA, switch between the built-in 72-cell PBMC dataset, multivariate Iris CSV, or paste your own numeric CSV with a trailing label column.",
        "Hover over points in PCA and Volcano scatter plots to inspect sample IDs, genes, pathways, and statistics.",
      ],
      refs: [
        { cite: "Benjamini, Y. & Hochberg, Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. J. R. Stat. Soc. B, 57(1), 289–300.", doi: "https://doi.org/10.1111/j.2517-6161.1995.tb02031.x" },
        { cite: "Doench, J. G. et al. (2016). Optimized sgRNA design to maximize activity and minimize off-target effects of CRISPR-Cas9. Nat. Biotechnol., 34, 184–191.", doi: "https://doi.org/10.1038/nbt.3437" },
      ],
    },
    "mod-ngs": {
      eyebrow: "High-Throughput Sequencing & Genetics",
      title: "NGS Variant Calling, GWAS & ChIP-seq",
      desc: "Map short reads to a reference for VCFv4.2 variant calling, inspect multi-chromosome GWAS Manhattan & Q-Q plots, and identify protein-DNA binding summits via ChIP-seq peak calling.",
      howItWorks: "Builds per-base pileup counts to compute Variant Allele Frequency (VAF) and Phred genotype quality (GQ); evaluates genome-wide SNP associations with λ_GC genomic inflation control; detects enriched ChIP regions above Z-score thresholds.",
      formula: "VAF = alt_count / depth       λ_GC = median(χ²) / 0.4549       Z_bin = (c_bin − μ_bg) / σ_bg",
      whyDesign: "Genomic inflation λ_GC diagnoses systematic test-statistic inflation (e.g. cryptic population stratification) directly from the Q-Q median χ² ratio.",
      tradeoffs: "Seeded pileup matching and Poisson Z-score peak calling are fast and transparent; full BAM pipelines additionally calibrate duplicate PCR reads and mappability.",
      help: [
        "Genome-wide significance dashed line in the Manhattan plot is set at p = 5 × 10⁻⁸ (−log₁₀ p ≈ 7.30).",
        "Adjust the ChIP-seq Z Threshold to inspect peak sensitivity vs specificity.",
      ],
      refs: [
        { cite: "Danecek, P. et al. (2011). The variant call format and VCFtools. Bioinformatics, 27(15), 2156–2158.", doi: "https://doi.org/10.1093/bioinformatics/btr330" },
        { cite: "Zhang, Y. et al. (2008). Model-based analysis of ChIP-Seq (MACS). Genome Biol., 9, R137.", doi: "https://doi.org/10.1186/gb-2008-9-9-r137" },
      ],
    },
    "mod-systems": {
      eyebrow: "Constraint-Based & Dynamical Modeling",
      title: "Systems Biology: Metabolic FBA & RK4 ODEs",
      desc: "Maximize ATP synthesis in central carbon metabolism under steady-state stoichiometry S·v = 0, and integrate coupled nonlinear ODEs with 4th-order Runge-Kutta.",
      howItWorks: "Flux Balance Analysis optimizes ATP yield across glycolysis, pyruvate dehydrogenase, TCA cycle, oxidative phosphorylation, and lactate fermentation subject to glucose and oxygen uptake bounds. RK4 integrates synthetic oscillators and kinetic pathways with O(h⁴) accuracy.",
      formula: "max cᵀv   s.t.  S·v = 0,  l ≤ v ≤ u       y_{n+1} = y_n + (h/6)(k₁ + 2k₂ + 2k₃ + k₄)",
      whyDesign: "FBA replaces unknown enzyme kinetic constants with mass-balance linear programming (S·v = 0), while RK4 achieves fourth-order global error O(h⁴) per step on nonlinear Hill loops.",
      tradeoffs: "FBA predicts optimal steady-state flux capacities but not transient metabolite accumulation; RK4 solves transients deterministically when copy numbers are large.",
      help: [
        "Click 'Anaerobic (O2=0)' in FBA to contrast aerobic respiration (~34 ATP/glucose) against anaerobic fermentation (2 ATP/glucose + lactate secretion).",
        "Switch ODE System between Synthetic Repressilator, Michaelis-Menten Kinetics, and Lotka-Volterra predator-prey cycles.",
      ],
      refs: [
        { cite: "Orth, J. D., Thiele, I., & Palsson, B. Ø. (2010). What is flux balance analysis? Nat. Biotechnol., 28, 245–248.", doi: "https://doi.org/10.1038/nbt.1614" },
        { cite: "Elowitz, M. B. & Leibler, S. (2000). A synthetic oscillatory network of transcriptional regulators (Repressilator). Nature, 403, 335–338.", doi: "https://doi.org/10.1038/35002125" },
      ],
    },
    "mod-phylo": {
      eyebrow: "Evolutionary Trees & Selection",
      title: "Phylogenetics & Nei-Gojobori dN/dS",
      desc: "Reconstruct UPGMA or Neighbor-Joining trees with JC69/K2P/p-distance, compute Nei-Gojobori dN/dS, and run 4-Chain Bayesian K2P MCMC estimating joint posterior (d, κ) with Split R-hat, Geyer ESS & HPD.",
      howItWorks: "Neighbor-Joining allows unequal lineage evolutionary rates; Nei-Gojobori classifies purifying (ω<0.8), neutral, or positive selection. Multi-chain Bayesian MCMC uses log-scale random walks (θ* = θ·exp(ε)) with exact asymmetric Hastings Jacobian ln(θ*/θ) under the closed-form Kimura 2-Parameter CTMC likelihood.",
      formula: "d_JC = −¾ ln(1 − ⁴⁄₃ p)   |   P_ts(d,κ) = ¼ + ¼e^(−4d/(κ+2)) − ½e^(−2(κ+1)d/(κ+2))   |   ω = dN/dS",
      whyDesign: "Log-scale proposals keep distance d > 0 and transition/transversion ratio κ > 0 strictly positive, while adding ln(θ*/θ) to the Metropolis-Hastings acceptance ratio preserves exact detailed balance.",
      tradeoffs: "Four independent chains with Split R-hat (<1.05) detect non-stationarity reliably, at 4× single-chain compute cost.",
      help: [
        "Click 'Language Cognates' to test Neighbor-Joining on Indo-European word cognates instead of DNA.",
        "Use 'Bayesian K2P Phylogenetic MCMC' at the bottom of the module to simulate homologous pairs (d, κ) or analyze your aligned CDS pair with joint posterior contours and ACF decay plots.",
      ],
      refs: [
        { cite: "Saitou, N. & Nei, M. (1987). The neighbor-joining method: a new method for reconstructing phylogenetic trees. Mol. Biol. Evol., 4(4), 406–425.", doi: "https://doi.org/10.1093/oxfordjournals.molbev.a040454" },
        { cite: "Nei, M. & Gojobori, T. (1986). Simple methods for estimating the numbers of synonymous and nonsynonymous nucleotide substitutions. Mol. Biol. Evol., 3(5), 418–426.", doi: "https://doi.org/10.1093/oxfordjournals.molbev.a040410" },
        { cite: "Kimura, M. (1980). A simple method for estimating evolutionary rates of base substitutions through comparative studies. J. Mol. Evol., 16, 111–120.", doi: "https://doi.org/10.1007/BF01731581" },
      ],
    },
    "mod-rna-asm": {
      eyebrow: "Structure, Graphs & String Indexing",
      title: "RNA MFE Folding, De Bruijn Assembly & BWT",
      desc: "Predict MFE RNA secondary structure arcs, assemble overlapping k-mer reads into Eulerian unitigs, and perform full Forward BWT, Inverse BWT (LF-Mapping), Run-Length Clustering & O(|P|) FM-Index Backward Search.",
      howItWorks: "BWT appends sentinel '$' (explicitly given priority 0 so it always sorts before spaces and ASCII symbols!), sorts all cyclic rotations into Suffix Array order, and extracts Last column L so identical right-contexts cluster runs for compression. LF-mapping LF[i] = C[L[i]] + rank(L[i]) inverts BWT in O(N) without storing the N×N matrix, while FM-Index updates [start, end) backward step-by-step using C[c] + Occ(c, row).",
      formula: "LF[i] = C[L[i]] + rank₀(L[i])   |   [s', e') = [C[c]+Occ(c, s−1), C[c]+Occ(c, e))   |   E(i,j) = min(...)",
      whyDesign: "Custom sentinel sort priority fixes the classic ASCII bug where space (32) precedes '$' (36); grouping repeated k-mers reduces RLE run counts dramatically (e.g. ANNB$AA), enabling tools like BWA and Bowtie2 to fit gigabase genomes in RAM.",
      tradeoffs: "Full cyclic rotation tables illustrate exact SA/F/L steps cleanly up to 40 chars; production FM-indexes store sampled SA + checkpointed Occ arrays to keep memory sub-linear while answering exact counts in O(|P|).",
      help: [
        "In BWT & FM-Index, paste ANY BWT string containing '$' (e.g. ANNB$AA, Primary Index 4) into the Inverse BWT Decoder to step through C-table, LF[i] jumps, and backward reconstruction.",
        "Click 'Run 6-Case Suite' to verify round-trip PASS across Simple DNA, Repetitive DNA, Diverse DNA, RNA, Protein, and Text.",
        "Inspect the Bio Composition & RLE Clustering panel to view GC/AT%, homopolymers, repeated 2/3/4-mers, and Original vs BWT RLE compression.",
      ],
      refs: [
        { cite: "Burrows, M. & Wheeler, D. J. (1994). A block-sorting lossless data compression algorithm. DEC SRC Research Report 124.", doi: "https://www.hpl.hp.com/techreports/Compaq-DEC/SRC-RR-124.pdf" },
        { cite: "Ferragina, P. & Manzini, G. (2000). Opportunistic data structures with applications (FM-Index). Proc. FOCS, 390–398.", doi: "https://doi.org/10.1109/SFCS.2000.892127" },
        { cite: "Li, H. & Durbin, R. (2009). Fast and accurate short read alignment with Burrows-Wheeler transform (BWA). Bioinformatics, 25(14), 1754–1760.", doi: "https://doi.org/10.1093/bioinformatics/btp324" },
        { cite: "Pevzner, P. A., Tang, H., & Waterman, M. S. (2001). An Eulerian path approach to DNA fragment assembly. PNAS, 98(17), 9748–9753.", doi: "https://doi.org/10.1073/pnas.171285098" },
        { cite: "Zuker, M. & Stiegler, P. (1981). Optimal computer folding of large RNA sequences. Nucleic Acids Res., 9(1), 133–148.", doi: "https://doi.org/10.1093/nar/9.1.133" },
      ],
    },
    "mod-algolab": {
      eyebrow: "Computer Science & Graph Foundations",
      title: "Aho-Corasick Automaton & A* Pathfinding",
      desc: "Match dictionaries of DNA adapters or security log keywords in linear O(n + z) time using BFS failure links, and interactively compare A* vs Dijkstra exploration on obstacle grids.",
      howItWorks: "Aho-Corasick constructs a keyword trie augmented with suffix failure links via breadth-first search so a single scan finds all overlapping occurrences. A* orders its priority queue by f(n) = g(n) + h(n) with admissible Manhattan heuristic h(n).",
      formula: "f(n) = g(n) + |x_n − x_goal| + |y_n − y_goal|       Time(AC) = O(n + Σ|Pᵢ| + z)",
      whyDesign: "BFS failure links reuse longest proper suffix matches so the automaton never backtracks in text; an admissible Manhattan heuristic keeps A* 100% optimal while pruning non-goal search quadrants.",
      tradeoffs: "Aho-Corasick builds an O(|Σ|·states) automaton upfront (best when scanning large texts against many fixed patterns); heuristic A* can degenerate to Dijkstra if obstacles form deep concave traps.",
      help: [
        "Click 'Log Scanner' in Aho-Corasick to test multi-pattern matching on system audit log lines.",
        "In the 16×16 grid, click any cell to add or remove walls—the pathfinder updates immediately so you can compare explored node counts between A* and Dijkstra.",
      ],
      refs: [
        { cite: "Aho, A. V. & Corasick, M. J. (1975). Efficient string matching: an aid to bibliographic search. Commun. ACM, 18(6), 333–340.", doi: "https://doi.org/10.1145/360825.360855" },
        { cite: "Hart, P. E., Nilsson, N. J., & Raphael, B. (1968). A formal basis for the heuristic determination of minimum cost paths (A*). IEEE Trans. Syst. Sci. Cybern., 4(2), 100–107.", doi: "https://doi.org/10.1109/TSSC.1968.300136" },
      ],
    },
    "mod-pop-chem": {
      eyebrow: "Evolutionary Genetics & Drug-Likeness",
      title: "Population Genetics & SMILES Cheminformatics",
      desc: "Test diploid genotype counts against Hardy-Weinberg equilibrium, simulate multi-replicate Wright-Fisher genetic drift, and evaluate small-molecule SMILES strings against Lipinski's Rule of 5.",
      howItWorks: "Computes allele frequencies p and q, compares observed AA/AB/BB counts against expected Np², 2Npq, Nq² via χ² (1 df), and runs binomial sampling across finite populations of size 2N. SMILES parsing computes heavy atoms, aromaticity, HBD/HBA, TPSA, and LogP.",
      formula: "p² + 2pq + q² = 1       Var(Δp) = p(1−p) / (2N)       Lipinski: MW ≤ 500, LogP ≤ 5, HBD ≤ 5, HBA ≤ 10",
      whyDesign: "Wright-Fisher binomial sampling directly illustrates how effective population size N controls random allele fixation time and heterozygosity decay H_t = H₀(1 − 1/2N)^t.",
      tradeoffs: "Ideal Wright-Fisher assumes non-overlapping generations and neutral selection; topological SMILES descriptor rules approximate oral bioavailability rapidly without 3D conformer sampling.",
      help: [
        "Try smaller Pop N (e.g. N=20) to observe rapid allele fixation or loss across Wright-Fisher replicates.",
        "Use the Caffeine and Penicillin G presets to compare CNS-permeable vs beta-lactam physicochemical profiles.",
      ],
      refs: [
        { cite: "Wright, S. (1931). Evolution in Mendelian populations. Genetics, 16(2), 97–159.", doi: "https://doi.org/10.1093/genetics/16.2.97" },
        { cite: "Lipinski, C. A., Lombardo, F., Dominy, B. W., & Feeney, P. J. (1997). Experimental and computational approaches to estimate solubility and permeability in drug discovery. Adv. Drug Deliv. Rev., 23(1–3), 3–25.", doi: "https://doi.org/10.1016/S0169-409X(96)00423-1" },
      ],
    },
    "mod-docs": {
      eyebrow: "Documentation & Worked Walkthroughs",
      title: "HelixForge Documentation & Cookbook",
      desc: "Browse algorithm summaries, mathematical formulations, primary citations, and 1-click Bio & Non-Bio examples that jump straight into any module and execute.",
      howItWorks: "Filter cards by keyword (e.g., Viterbi, AlphaFold, TSP, FBA, A*) and launch curated biological or sandbox workflows with one click.",
      formula: "15 Modules  ·  45+ REST Endpoints  ·  Bio & Non-Bio Interactive Sandboxes",
      help: [
        "Press Ctrl+K (or Cmd+K on macOS) anywhere in HelixForge to jump between workspaces instantly.",
        "Use the top 'References' link for the full bibliography or 'Help' for keyboard shortcuts and interactive tips.",
      ],
      refs: [
        { cite: "HelixForge Technical Manual & REST API Reference (DOCS.md & README.md).", doi: "https://github.com/Alphalite07/Helixforge" },
      ],
    },
  };

  function esc(s) {
    return String(s ?? "").replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
  }

  function renderModuleIntros() {
    document.querySelectorAll(".mod-intro[data-guide]").forEach((container) => {
      const modId = container.dataset.guide;
      const g = MOD_GUIDES[modId];
      if (!g) return;
      const refCount = (g.refs || []).length;
      container.innerHTML = `
        <div class="mod-intro-head">
          <div>
            <div class="mod-eyebrow">${esc(g.eyebrow)}</div>
            <h2>${esc(g.title)}</h2>
            <p class="mod-desc">${esc(g.desc)}</p>
          </div>
        </div>
        <div class="mod-guide-actions">
          <button class="guide-pill" data-drawer-target="how">How it works &amp; math</button>
          <button class="guide-pill" data-drawer-target="help">Help &amp; tips</button>
          <button class="guide-pill" data-drawer-target="refs">References (${refCount})</button>
          <button class="guide-pill mod-print-pill">Print view</button>
        </div>
        <div class="mod-drawer" data-drawer-panel></div>
      `;

      const drawer = container.querySelector("[data-drawer-panel]");
      let activeKey = null;

      container.querySelectorAll(".guide-pill[data-drawer-target]").forEach((btn) => {
        btn.addEventListener("click", () => {
          const key = btn.dataset.drawerTarget;
          if (activeKey === key) {
            activeKey = null;
            drawer.classList.remove("open");
            container.querySelectorAll(".guide-pill").forEach((b) => b.classList.remove("active"));
            return;
          }
          activeKey = key;
          container.querySelectorAll(".guide-pill").forEach((b) => b.classList.toggle("active", b === btn));
          if (key === "how") {
            drawer.innerHTML = `
              <h4>Algorithm &amp; Formulation</h4>
              <div>${esc(g.howItWorks)}</div>
              <div class="formula-line">${esc(g.formula)}</div>
              ${g.whyDesign ? `<h4 style="margin-top:10px">Why This Design? (Implementation Rationale)</h4><div>${esc(g.whyDesign)}</div>` : ""}
              ${g.tradeoffs ? `<h4 style="margin-top:10px">Considerations &amp; Tradeoffs</h4><div>${esc(g.tradeoffs)}</div>` : ""}
            `;
          } else if (key === "help") {
            drawer.innerHTML = `
              <h4>Usage &amp; Interactive Tips</h4>
              <ul>${g.help.map((item) => `<li>${esc(item)}</li>`).join("")}</ul>
            `;
          } else if (key === "refs") {
            drawer.innerHTML = `
              <h4>Primary Literature References</h4>
              ${g.refs
                .map(
                  (r) => `<div class="ref-item">
                    <div class="ref-cite">${esc(r.cite)}</div>
                    <a class="ref-doi" href="${esc(r.doi)}" target="_blank" rel="noopener">${esc(r.doi)}</a>
                  </div>`
                )
                .join("")}
            `;
          }
          drawer.classList.add("open");
        });
      });

      const printBtn = container.querySelector(".mod-print-pill");
      if (printBtn) printBtn.addEventListener("click", () => window.print());
    });
  }

  function renderModalsContent() {
    const refsBody = $("refs-modal-body");
    if (refsBody) {
      refsBody.innerHTML = Object.entries(MOD_GUIDES)
        .filter(([id]) => id !== "mod-docs")
        .map(
          ([, g]) => `
          <h4>${esc(g.title)}</h4>
          ${g.refs
            .map(
              (r) => `<div class="ref-item">
                <div class="ref-cite">${esc(r.cite)}</div>
                <a class="ref-doi" href="${esc(r.doi)}" target="_blank" rel="noopener">${esc(r.doi)}</a>
              </div>`
            )
            .join("")}
        `
        )
        .join("");
    }

    const helpBody = $("help-modal-body");
    if (helpBody) {
      helpBody.innerHTML = `
        <h4>Navigating HelixForge</h4>
        <ul>
          <li><b>Hide / Show Sidebar (Ctrl+B / Cmd+B):</b> Collapse the left navigation panel via the top-left sidebar button to expand matrices, trellis graphs, heatmaps, and 3D viewports.</li>
          <li><b>Quick Jump (Ctrl+K / Cmd+K):</b> Open the command palette from anywhere to jump to any of the 15 scientific workspaces.</li>
          <li><b>Module Guide Bar:</b> Every workspace header includes <em>How it works &amp; math</em>, <em>Help &amp; tips</em>, <em>References</em>, and <em>Print view</em> pills.</li>
          <li><b>Theme Toggle:</b> Switch between warm <b>Editorial Paper</b> (default) and <b>Studio Dark</b> in the top bar.</li>
        </ul>
        <h4>Interactive Visualizations &amp; Inspectors</h4>
        <ul>
          <li><b>DP Alignment Table:</b> Click any cell to inspect exact <code>Diag</code>, <code>Up</code>, and <code>Left</code> arithmetic.</li>
          <li><b>HMM By-Hand Workbench:</b> Under <em>Hidden Markov Models &rarr; By-Hand Arithmetic &amp; Trellis</em>, enter your own transition/emission tables, verify row sums, view weighted SVG trellis graphs, and expand full step-by-step arithmetic logs.</li>
          <li><b>AlphaFold PAE &amp; ChimeraX 3D:</b> Click any PAE cell for Ångström error; click residue chips in ChimeraX to highlight residues in 3D, or run CLI commands like <code>kvfinder</code>, <code>style ballstick</code>, and <code>color ss</code>.</li>
          <li><b>Interactive Playgrounds:</b> Click on the TSP city canvas to place custom cities, drag the Gibbs Step slider to inspect hold-out draws, and click grid cells in A* vs Dijkstra to toggle obstacle walls.</li>
        </ul>
        <h4>Printing &amp; Exporting</h4>
        <ul>
          <li>Use <b>Print view</b> (or browser <code>Ctrl+P</code>) for clean, clutter-free white-paper reports with navigation chrome hidden.</li>
          <li>Use <b>Copy</b> buttons on sequence/alignment outputs or <b>Export PNG</b> in the 3D Viewport.</li>
        </ul>
      `;
    }
  }

  function renderTable(headers, rows, rowAttrsFn = null) {
    if (!rows.length) return `<div class="card-hint">No records.</div>`;
    let h = `<div style="overflow-x:auto"><table class="data-table"><thead><tr>${headers.map((x) => `<th>${x}</th>`).join("")}</tr></thead><tbody>`;
    rows.forEach((r, idx) => {
      const attr = rowAttrsFn ? rowAttrsFn(idx) : "";
      h += `<tr ${attr}>${r.map((c) => `<td>${c}</td>`).join("")}</tr>`;
    });
    return h + `</tbody></table></div>`;
  }

  function barCell(val, max = 1, label = null) {
    const pct = Math.max(0, Math.min(100, (val / Math.max(max, 1e-6)) * 100));
    return `<span class="bar-track"><span class="bar-fill" style="width:${pct.toFixed(1)}%"></span></span><span style="font-family:var(--font-mono)">${label ?? val}</span>`;
  }

  function showErr(msg) {
    const el = $("global-err");
    if (!msg) { el.style.display = "none"; el.textContent = ""; return; }
    el.style.display = "block";
    el.textContent = msg;
  }

  async function apiPost(url, payload) {
    showErr("");
    if (window.HelixForgeLocalEngine) {
      return await window.HelixForgeLocalEngine.handle(url, payload);
    }
    const resp = await fetch(url, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload),
    });
    const json = await resp.json();
    if (!resp.ok || !json.ok) throw new Error(json.error || `Request failed (${resp.status})`);
    return json.data;
  }

  function renderStats(el, items) {
    el.innerHTML = items.map(([k, v]) => `<div class="stat-box"><div class="stat-label">${k}</div><div class="stat-val">${v}</div></div>`).join("");
  }

  function switchModule(modId) {
    document.querySelectorAll(".nav-btn").forEach((b) => b.classList.toggle("active", b.dataset.mod === modId));
    document.querySelectorAll(".module-view").forEach((v) => v.classList.toggle("active", v.id === modId));
    const [t, s] = MOD_META[modId] || [modId, ""];
    $("topbar-title").textContent = t;
    $("topbar-sub").textContent = s;
    showErr("");
    const sb = $("sidebar");
    if (sb) sb.classList.remove("mobile-open");
    if ($("sidebar-backdrop")) $("sidebar-backdrop").classList.remove("open");
    if (modId === "mod-chimerax" && viewer3d && !viewer3d.structure) {
      loadSampleStructure("1UBQ_AF");
    }
  }

  // Theme Switcher (Editorial Light / Studio Dark)
  function applyTheme(theme) {
    document.documentElement.setAttribute("data-theme", theme);
    $("theme-label").textContent = theme === "light" ? "Dark" : "Paper";
    localStorage.setItem("helixforge-theme", theme);
    // Canvas-based charts cannot follow CSS variables; repaint them now.
    // (Not inside rAF: background tabs throttle frames and the charts would stay stale.)
    window.dispatchEvent(new CustomEvent("hf:theme", { detail: { theme } }));
  }
  $("btn-theme-toggle").addEventListener("click", () => {
    const cur = document.documentElement.getAttribute("data-theme") === "light" ? "light" : "dark";
    applyTheme(cur === "light" ? "dark" : "light");
  });

  // Collapsible Sidebar (Desktop & Mobile, Ctrl+B)
  function setSidebarCollapsed(collapsed) {
    const shell = $("app-shell");
    const btn = $("btn-sidebar-toggle");
    if (!shell) return;
    shell.classList.toggle("sidebar-collapsed", collapsed);
    if (btn) {
      btn.setAttribute("aria-expanded", String(!collapsed));
      btn.title = collapsed ? "Show sidebar (Ctrl+B)" : "Hide sidebar (Ctrl+B)";
    }
    localStorage.setItem("helixforge-sidebar-collapsed", collapsed ? "1" : "0");
    if (viewer3d && viewer3d.use3Dmol && viewer3d.glViewer) {
      setTimeout(() => viewer3d.glViewer.resize(), 220);
    }
  }
  function toggleSidebar() {
    if (window.innerWidth <= 900) {
      const open = $("sidebar").classList.toggle("mobile-open");
      if ($("sidebar-backdrop")) $("sidebar-backdrop").classList.toggle("open", open);
    } else {
      const shell = $("app-shell");
      setSidebarCollapsed(!shell.classList.contains("sidebar-collapsed"));
    }
  }
  if ($("btn-sidebar-toggle")) {
    $("btn-sidebar-toggle").addEventListener("click", toggleSidebar);
  }
  if ($("sidebar-backdrop")) {
    $("sidebar-backdrop").addEventListener("click", () => {
      $("sidebar").classList.remove("mobile-open");
      $("sidebar-backdrop").classList.remove("open");
    });
  }

  // Modals (Command Palette, References, Help)
  function openCmdPalette() {
    $("cmd-backdrop").classList.add("open");
    $("cmd-input").value = "";
    renderCmdList("");
    $("cmd-input").focus();
  }
  function closeCmdPalette() { $("cmd-backdrop").classList.remove("open"); }
  function closeAllModals() {
    closeCmdPalette();
    if ($("ref-backdrop")) $("ref-backdrop").classList.remove("open");
    if ($("help-backdrop")) $("help-backdrop").classList.remove("open");
  }
  let cmdActiveIdx = 0;
  let cmdEntries = [];

  function cmdHighlight(text, query) {
    if (!query) return esc(text);
    const i = text.toLowerCase().indexOf(query);
    if (i < 0) return esc(text);
    return esc(text.slice(0, i)) + "<mark>" + esc(text.slice(i, i + query.length)) + "</mark>" + esc(text.slice(i + query.length));
  }

  function setCmdActive(idx) {
    if (!cmdEntries.length) return;
    cmdActiveIdx = Math.max(0, Math.min(cmdEntries.length - 1, idx));
    document.querySelectorAll("#cmd-list .cmd-item").forEach((b) => {
      b.classList.toggle("active", Number(b.dataset.idx) === cmdActiveIdx);
    });
    const active = document.querySelector("#cmd-list .cmd-item.active");
    if (active) active.scrollIntoView({ block: "nearest" });
  }

  function renderCmdList(q) {
    const query = q.trim().toLowerCase();
    const list = $("cmd-list");
    list.innerHTML = "";
    cmdEntries = [];
    const push = (category, title, sub, action) => {
      if (query && !title.toLowerCase().includes(query) && !String(sub).toLowerCase().includes(query)) return;
      cmdEntries.push({ category, title, sub, action });
    };
    Object.entries(MOD_META).forEach(([id, [title, sub]]) => {
      push("Workspace", title, sub, () => { switchModule(id); closeCmdPalette(); });
    });
    // Courseware entries: algorithms, tracks, glossary terms and actions.
    (window.HelixCourseIndex || []).forEach((entry) => {
      const sub = String(entry.sub || "");
      const category = sub.startsWith("Course") || sub.startsWith("Track unit")
        ? "Course"
        : sub.startsWith("Algorithm")
          ? "Algorithms"
          : sub.startsWith("Glossary")
            ? "Glossary"
            : "Actions";
      push(category, entry.title, sub, () => { entry.action(); closeCmdPalette(); });
    });
    cmdEntries = cmdEntries.slice(0, 60);
    if (!cmdEntries.length) {
      list.innerHTML = `<div class="cmd-empty">No match for “${esc(q)}”. Try “Viterbi”, “BWT”, “track” or “PAE”.</div>`;
      return;
    }
    cmdActiveIdx = 0;
    let lastCat = "";
    cmdEntries.forEach((entry, idx) => {
      if (entry.category !== lastCat) {
        lastCat = entry.category;
        const head = document.createElement("div");
        head.className = "cmd-group-label";
        head.textContent = entry.category;
        list.appendChild(head);
      }
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "cmd-item" + (idx === 0 ? " active" : "");
      btn.dataset.idx = String(idx);
      btn.innerHTML = `<span><b>${cmdHighlight(entry.title, query)}</b></span><span class="cmd-item-sub">${esc(String(entry.sub || "").slice(0, 52))}</span>`;
      btn.addEventListener("click", entry.action);
      btn.addEventListener("mousemove", () => setCmdActive(idx));
      list.appendChild(btn);
    });
  }
  $("btn-open-cmd").addEventListener("click", openCmdPalette);
  $("cmd-backdrop").addEventListener("click", (e) => { if (e.target === $("cmd-backdrop")) closeCmdPalette(); });
  $("cmd-input").addEventListener("input", (e) => renderCmdList(e.target.value));
  $("cmd-input").addEventListener("keydown", (e) => {
    if (e.key === "ArrowDown") { e.preventDefault(); setCmdActive(cmdActiveIdx + 1); }
    else if (e.key === "ArrowUp") { e.preventDefault(); setCmdActive(cmdActiveIdx - 1); }
    else if (e.key === "Enter") { e.preventDefault(); const entry = cmdEntries[cmdActiveIdx]; if (entry) entry.action(); }
  });

  if ($("btn-open-refs")) $("btn-open-refs").addEventListener("click", () => $("ref-backdrop").classList.add("open"));
  if ($("btn-close-refs")) $("btn-close-refs").addEventListener("click", () => $("ref-backdrop").classList.remove("open"));
  if ($("ref-backdrop")) $("ref-backdrop").addEventListener("click", (e) => { if (e.target === $("ref-backdrop")) $("ref-backdrop").classList.remove("open"); });

  if ($("btn-open-help")) $("btn-open-help").addEventListener("click", () => $("help-backdrop").classList.add("open"));
  if ($("btn-close-help")) $("btn-close-help").addEventListener("click", () => $("help-backdrop").classList.remove("open"));
  if ($("help-backdrop")) $("help-backdrop").addEventListener("click", (e) => { if (e.target === $("help-backdrop")) $("help-backdrop").classList.remove("open"); });

  window.addEventListener("keydown", (e) => {
    if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === "k") { e.preventDefault(); openCmdPalette(); }
    if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === "b") { e.preventDefault(); toggleSidebar(); }
    if (e.key === "Escape") closeAllModals();
  });

  // Copy helper buttons
  document.querySelectorAll(".copy-btn[data-copy]").forEach((btn) => {
    btn.addEventListener("click", async () => {
      const target = $(btn.dataset.copy);
      if (!target) return;
      try {
        await navigator.clipboard.writeText(target.textContent || "");
        const prev = btn.textContent;
        btn.textContent = "Copied";
        setTimeout(() => { btn.textContent = prev; }, 1200);
      } catch (_) {}
    });
  });

  document.querySelectorAll(".nav-btn").forEach((btn) => btn.addEventListener("click", () => switchModule(btn.dataset.mod)));

  document.querySelectorAll(".subtabs").forEach((grp) => {
    const parent = grp.closest("section");
    grp.querySelectorAll(".subtab").forEach((tab) => {
      tab.addEventListener("click", () => {
        grp.querySelectorAll(".subtab").forEach((t) => t.classList.remove("active"));
        tab.classList.add("active");
        const target = tab.dataset.tab;
        parent.querySelectorAll(":scope > .tab-pane").forEach((p) => { p.style.display = p.id === target ? "block" : "none"; });
      });
    });
  });

  function switchInnerTab(tabBtn) {
    if (!tabBtn) return;
    const scope = tabBtn.closest(".inner-scope");
    if (!scope) return;
    scope.querySelectorAll(":scope > .inner-tabs .inner-tab").forEach((t) => t.classList.toggle("active", t === tabBtn));
    const paneId = tabBtn.dataset.pane;
    scope.querySelectorAll(":scope > .inner-pane").forEach((p) => { p.style.display = p.id === paneId ? "block" : "none"; });
  }
  document.querySelectorAll(".inner-tabs .inner-tab").forEach((tab) => {
    tab.addEventListener("click", () => switchInnerTab(tab));
  });

  // 1. ALIGNMENT & DP INSPECTOR
  $("aln-mode-bio").addEventListener("click", () => {
    $("aln-mode-bio").classList.add("active"); $("aln-mode-word").classList.remove("active");
    $("aln-s1").value = "HEAGAWGHEE"; $("aln-s2").value = "PAWHEAE";
    $("aln-matrix").value = "blosum62"; $("aln-token-mode").value = "char";
  });
  $("aln-mode-word").addEventListener("click", () => {
    $("aln-mode-word").classList.add("active"); $("aln-mode-bio").classList.remove("active");
    $("aln-s1").value = "INTENTION"; $("aln-s2").value = "EXECUTION";
    $("aln-matrix").value = "identity"; $("aln-token-mode").value = "char";
  });
  $("btn-aln-word-preset").addEventListener("click", () => {
    $("aln-mode-word").classList.add("active"); $("aln-mode-bio").classList.remove("active");
    $("aln-s1").value = "the quick brown fox jumps over the lazy dog";
    $("aln-s2").value = "the fast brown fox leaps over a very lazy dog";
    $("aln-matrix").value = "identity"; $("aln-token-mode").value = "word";
  });

  async function runPairwise(mode) {
    try {
      const d = await apiPost(mode === "local" ? "/api/align/local" : "/api/align/global", {
        seq1: $("aln-s1").value, seq2: $("aln-s2").value,
        matrix: $("aln-matrix").value, token_mode: $("aln-token-mode").value,
        gap_open: parseInt($("aln-gap-open").value, 10), gap_extend: parseInt($("aln-gap-ext").value, 10),
        gap_penalty: parseInt($("aln-gap-open").value, 10), affine: mode === "affine", levenshtein: mode === "lev",
      });
      renderStats($("aln-stats"), [[mode === "lev" ? "Edit Distance" : "Score", d.score], ["Identity", `${d.identity_pct}%`], ["Gaps / Len", `${d.gaps} / ${d.length}`]]);
      $("aln-output").textContent = `${d.algorithm}\n\nA: ${d.aligned_seq1}\n   ${d.midline}\nB: ${d.aligned_seq2}`;
      $("aln-cell-formula").innerHTML = "Click any cell in the DP table to inspect <code>Diag</code>, <code>Up</code>, and <code>Left</code> arithmetic.";
      BioViz.renderDPMatrix($("aln-viz"), d.dp_matrix, d.tokens1, d.tokens2, d.traceback, d.cell_details, (r, c, det) => {
        $("aln-cell-formula").innerHTML = `<b>Cell (${r}, ${c})</b> = <code>${d.dp_matrix[r][c]}</code> &mdash; ${det ? det.formula : ""}`;
      });
    } catch (e) { showErr(e.message); }
  }
  $("btn-nw").addEventListener("click", () => runPairwise("linear"));
  $("btn-nw-affine").addEventListener("click", () => runPairwise("affine"));
  $("btn-sw").addEventListener("click", () => runPairwise("local"));
  $("btn-lev").addEventListener("click", () => runPairwise("lev"));

  $("btn-dot").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/align/dotplot", { seq1: $("aln-s1").value, seq2: $("aln-s2").value, window: 3, threshold: 2 });
      renderStats($("aln-stats"), [["Forward Hits", d.forward_points.length], ["Reverse Hits", d.reverse_points.length], ["Window", d.window]]);
      $("aln-output").textContent = `Dot Plot (${d.seq1.length} x ${d.seq2.length})`;
      BioViz.renderScatterPlot($("aln-viz"), [
        ...d.forward_points.map(([x, y]) => ({ x, y, color: "#2A6F6F", r: 2.5 })),
        ...d.reverse_points.map(([x, y]) => ({ x, y, color: "#C1652F", r: 2.1, opacity: 0.7 })),
      ], { minX: 0, maxX: d.seq1.length, minY: 0, maxY: d.seq2.length, xLabel: "Seq A", yLabel: "Seq B" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-msa").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/align/msa", { sequences: $("msa-input").value, matrix: "blosum62" });
      $("msa-out").textContent = d.aligned.map((r) => `${r.name.padEnd(14).slice(0, 14)}  ${r.aligned}`).join("\n") + `\n${"Consensus".padEnd(14)}  ${d.consensus}`;
      BioViz.renderLineChart($("msa-cons-viz"), [{ label: "Conservation", color: "#2A6F6F", points: d.conservation.map((v, i) => [i + 1, v]) }], { minY: 0, maxY: 1.05, xLabel: "Alignment Column" });
    } catch (e) { showErr(e.message); }
  });

  // 2. BLAST & K-MER CLUSTERING
  $("btn-blast-dna").addEventListener("click", () => {
    $("blast-prog").value = "blastn";
    $("blast-query").value = "AGAGTCCAACCAACAGAATCTATTGTTAGATTTCCTAATATTACAAACTTGTGCCCTTTTGGTGAAGTTTTTAACGCCACCAGATTTGCATCTGTTTATGCTTGGAACAGGAAGAGAATCAGCAACTGTGTTGCTGATTATTCTGTCCTATATAATTCCGCATCATTTTCCACTTTTAAGTGTTATGGAGTGTCTCCTAC";
  });

  $("btn-blast").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/blast", { query: $("blast-query").value, program: $("blast-prog").value, custom_db_fasta: $("blast-db").value, evalue_cutoff: parseFloat($("blast-eval").value || "10") });
      if (!d.hits.length) { $("blast-table-wrap").innerHTML = `<div class="card-hint">No hits below E-value cutoff.</div>`; $("blast-aln-detail").textContent = ""; return; }
      $("blast-table-wrap").innerHTML = renderTable(
        ["Subject", "Description", "Bit Score", "E-Value", "Identity", "Query Span"],
        d.hits.map((h) => [`<b>${esc(h.id)}</b>`, esc(h.title), h.bit_score, h.e_value, barCell(h.identity_pct, 100, `${h.identity_pct}%`), `${h.query_start}..${h.query_end}`]),
        (i) => `style="cursor:pointer" data-hit="${i}"`
      );
      const showHit = (h) => {
        $("blast-aln-detail").textContent = `>${h.id} ${h.title} (len=${h.subject_length})\nBit Score: ${h.bit_score} | E-value: ${h.e_value} | Identity: ${h.identity_pct}% | Seeds: ${h.seed_hits}\n\nQuery (${h.query_start}-${h.query_end}): ${h.aligned_query}\n${" ".repeat(14 + String(h.query_start).length + String(h.query_end).length)}${h.midline}\nSbjct (${h.subject_start}-${h.subject_end}): ${h.aligned_subject}`;
      };
      showHit(d.hits[0]);
      $("blast-table-wrap").querySelectorAll("tr[data-hit]").forEach((tr) => tr.addEventListener("click", () => showHit(d.hits[parseInt(tr.dataset.hit, 10)])));
    } catch (e) { showErr(e.message); }
  });

  $("btn-kclust").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/omics/cluster", { sequences: $("kclust-seqs").value, k: parseInt($("kclust-k").value, 10), min_jaccard: parseFloat($("kclust-jac").value) });
      const rows = [];
      d.clusters.forEach((c, ci) => c.members.forEach((m) => rows.push([`<span class="badge badge-neutral">Cluster ${ci + 1}</span>`, esc(c.representative), `<b>${esc(m.name)}</b>`, `${m.length}`, barCell(m.jaccard, 1)])));
      $("kclust-out").innerHTML = renderTable(["Cluster", "Representative", "Member", "Length", "Jaccard Sim"], rows);
    } catch (e) { showErr(e.message); }
  });

  // 3. HMM
  let hmmPresetsCache = null;
  $("hmm-preset").addEventListener("change", async () => {
    if (!hmmPresetsCache) {
      const sData = window.HelixForgeLocalEngine
        ? await window.HelixForgeLocalEngine.handle("/api/samples", {})
        : (await (await fetch("/api/samples")).json()).data;
      hmmPresetsCache = sData.hmm_presets;
    }
    const p = hmmPresetsCache[$("hmm-preset").value];
    if (p) $("hmm-seq").value = p.sample_seq;
  });

  $("btn-hmm-decode").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/hmm/decode", { preset: $("hmm-preset").value, sequence: $("hmm-seq").value });
      renderStats($("hmm-stats"), [["Viterbi LogP", d.viterbi_log_prob], ["Forward LogL", d.forward_log_likelihood], ["Segments", d.segments.length]]);
      $("hmm-segments").innerHTML = renderTable(
        ["Span", "Hidden State", "Len", "Observations"],
        d.segments.map((s) => [`${s.start}..${s.end}`, `<span class="badge badge-ok">${esc(s.state)}</span>`, s.length, `<span style="font-family:var(--font-mono)">${esc(s.subsequence.slice(0, 32))}</span>`])
      );
      $("hmm-trellis").textContent = d.trellis.map((tr) => `t=${String(tr.t).padStart(2)} ${tr.obs.padEnd(5)} -> ${tr.chosen_state.padEnd(10)} ${JSON.stringify(tr.scores)}`).join("\n");
      const series = d.states.map((st, idx) => ({ label: `P(${st})`, points: d.posterior.map((p, i) => [i + 1, p[st]]), color: ["#2A6F6F", "#C1652F", "#326B96"][idx % 3] }));
      BioViz.renderLineChart($("hmm-posterior-viz"), series, { minY: 0, maxY: 1.05, xLabel: "Observation Step t" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-hmm-casino-train").addEventListener("click", () => {
    $("hmm-train-seqs").value = "1 2 4 5 3 6 6 6 6 2 6 6 6 1 3 4 2\n5 1 3 2 4 6 6 6 5 6 6 6 6 2 1 3 4";
    $("hmm-train-states").value = "Fair,Loaded";
  });

  $("btn-hmm-train").addEventListener("click", async () => {
    try {
      const states = $("hmm-train-states").value.split(",").map((s) => s.trim()).filter(Boolean);
      const d = await apiPost("/api/hmm/train", { sequences: $("hmm-train-seqs").value, states, max_iter: parseInt($("hmm-train-iter").value, 10) });
      BioViz.renderLineChart($("hmm-train-viz"), [{ label: "Total Log-Likelihood", color: "#2A6F6F", points: d.log_likelihood_history.map((v, i) => [i + 1, v]) }], { xLabel: "EM Iteration" });
      const transTbl = renderTable(["From \\ To", ...d.states], d.states.map((s) => [`<b>${esc(s)}</b>`, ...d.states.map((ns) => d.learned_trans[s][ns])]));
      const emitTbl = renderTable(["State", ...d.alphabet], d.states.map((s) => [`<b>${esc(s)}</b>`, ...d.alphabet.map((a) => d.learned_emit[s][a])]));
      $("hmm-train-out").innerHTML = `<div class="card-hint" style="margin-bottom:6px">Learned Transition Matrix</div>${transTbl}<div class="card-hint" style="margin:12px 0 6px">Learned Emission Matrix</div>${emitTbl}`;
    } catch (e) { showErr(e.message); }
  });

  $("btn-hmm-prof").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/hmm/profile", { aligned_sequences: $("hmm-prof-msa").value, query: $("hmm-prof-q").value });
      $("hmm-prof-out").textContent = `Match States: ${d.num_match_states} (Columns: ${d.match_columns.join(", ")})\nQuery Log-Odds Score: ${d.query_log_odds_score ?? "N/A"}\n\n${JSON.stringify(d.match_emissions, null, 2)}`;
    } catch (e) { showErr(e.message); }
  });

  // 4. MOTIF & GIBBS STEPPER
  $("motif-mode-bio").addEventListener("click", () => {
    motifRawText = false; $("motif-mode-bio").classList.add("active"); $("motif-mode-text").classList.remove("active");
    $("motif-seqs").value = "ATGCTATAAAAGCTTAGCTAGCTAG\nCGATCGATCATATAAAAGGCTAGCA\nTTTTGGGGCTATAAAATCCCGATCG\nACGTACGTACGTTATAAAAGACTGA\nGGGAAATTTCCCCTATAAAAGAGAT";
    $("motif-width").value = "8";
  });
  $("motif-mode-text").addEventListener("click", () => {
    motifRawText = true; $("motif-mode-text").classList.add("active"); $("motif-mode-bio").classList.remove("active");
    $("motif-seqs").value = "xyzERROR_404abcde\nqqqERROR_404zzzzz\nmmmERR0R_404ppppp\nkkkERROR_404mnopq";
    $("motif-width").value = "9";
  });

  function renderGibbsStep(idx) {
    const st = lastGibbsSteps[idx];
    if (!st) return;
    $("gibbs-step-lbl").textContent = `${st.iteration}/${lastGibbsSteps.length}`;
    $("gibbs-step-detail").innerHTML = `<b>Iteration ${st.iteration}</b>: Held out <code>Seq ${st.held_out_seq}</code>, scored windows against (N-1) PWM, sampled pos <code>${st.chosen_start_1based}</code> (<code>${esc(st.chosen_window)}</code>) &middot; IC = <code>${st.ic_bits} bits</code>`;
  }
  $("gibbs-step-slider").addEventListener("input", (e) => renderGibbsStep(parseInt(e.target.value, 10)));

  $("btn-motif-lecture").addEventListener("click", () => {
    motifRawText = false;
    $("motif-mode-bio").classList.add("active");
    $("motif-mode-text").classList.remove("active");
    $("motif-seqs").value = "ACCATGACAG\nGAGTATACCT\nCATGCTTACT\nCGGAATGCAT";
    $("motif-target").value = "GATTACA";
    $("motif-width").value = "7";
    $("motif-alpha").value = "1.0";
    $("motif-restarts").value = "20";
    $("motif-patience").value = "50";
  });

  $("btn-motif-planted").addEventListener("click", async () => {
    try {
      motifRawText = false;
      $("motif-mode-bio").classList.add("active");
      $("motif-mode-text").classList.remove("active");
      const bm = await apiPost("/api/motif/benchmark", { n_seqs: 16, seq_len: 70, planted_motif: "TATAWAWR", mutation_rate: 0.10 });
      $("motif-seqs").value = bm.sequences.map((s, i) => `>Promoter_${i + 1}\n${s}`).join("\n");
      $("motif-target").value = "TATAAAAG";
      $("motif-width").value = "8";
      $("motif-alpha").value = "0.5";
      $("motif-restarts").value = "5";
      $("motif-anneal").value = "true";
    } catch (e) { showErr(e.message); }
  });

  $("btn-motif").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/motif", {
        sequences: $("motif-seqs").value,
        method: $("motif-method").value,
        width: parseInt($("motif-width").value, 10),
        iterations: parseInt($("motif-iter").value, 10),
        restarts: parseInt($("motif-restarts").value || "5", 10),
        patience: parseInt($("motif-patience").value || "50", 10),
        pseudocount: parseFloat($("motif-alpha").value || "0.5"),
        target_motif: $("motif-target").value,
        annealing: $("motif-anneal").value === "true",
        raw_text: motifRawText,
      });
      const statCards = [
        ["Consensus", d.consensus],
        ["IC (Bits)", `${d.total_information_bits} bits`],
        ["Score L (log₂ Q/P)", d.convergence_score_l ?? "N/A"],
      ];
      if (d.target_comparison) {
        statCards.push(["Target Match", `${d.target_comparison.mean_site_match_pct}% (Cons: ${d.target_comparison.consensus_match_pct}%)`]);
      }
      renderStats($("motif-stats"), statCards);
      BioViz.renderSequenceLogo($("motif-logo-viz"), d.logo);
      const siteCols = d.target_comparison ? ["Seq", "Span", "Motif Site", "LLR (bits)", "Target %"] : ["Seq", "Span", "Motif Site", "LLR (bits)"];
      $("motif-sites").innerHTML = renderTable(
        siteCols,
        d.sites.map((s) => {
          const row = [`#${s.sequence_index}`, `${s.start}..${s.end}`, `<span style="font-family:var(--font-mono);font-weight:700">${esc(s.site)}</span>`, s.llr_bits];
          if (d.target_comparison) row.push(`${s.target_match_pct ?? 0}%`);
          return row;
        })
      );

      if (d.log_odds_matrix && d.background_probs) {
        const alphaKeys = (d.alphabet || Object.keys(d.background_probs)).slice(0, 8);
        const loHeaders = ["Symbol", "Bg P(b)", ...d.log_odds_matrix.map((_, idx) => `Pos ${idx + 1}`)];
        const loRows = alphaKeys.map((sym) => [
          `<b>${esc(sym)}</b>`,
          (d.background_probs[sym] ?? 0).toFixed(4),
          ...d.log_odds_matrix.map((col) => {
            const v = col[sym] ?? 0;
            return `<span style="font-family:var(--font-mono);color:${v > 0 ? "var(--ok)" : "var(--muted)"}">${v >= 0 ? "+" : ""}${v.toFixed(2)}</span>`;
          }),
        ]);
        $("motif-logodds-out").innerHTML = `<div class="card-title" style="margin-bottom:6px">Background Model P(b) &amp; Base-2 Log-Odds PWM Matrix log₂(Q / P)</div>` + renderTable(loHeaders, loRows);
      }

      BioViz.renderLineChart($("motif-conv-viz"), [{ label: "Information Content (bits)", color: "#7D5BA6", points: d.ic_history.map((v, i) => [i + 1, v]) }], { xLabel: "Sample Step" });
      if (d.step_trace && d.step_trace.length) {
        lastGibbsSteps = d.step_trace; $("gibbs-step-controls").style.display = "flex";
        $("gibbs-step-slider").max = String(lastGibbsSteps.length - 1); $("gibbs-step-slider").value = "0"; renderGibbsStep(0);
      } else { $("gibbs-step-controls").style.display = "none"; }

      if (d.first_iter_breakdown) {
        const fb = d.first_iter_breakdown;
        const alphaList = (d.alphabet || []).slice(0, 8);
        let html = `<div style="margin-bottom:8px"><b>Held-Out Target:</b> <code>Seq ${fb.held_out_seq_index}</code> (excluded from PWM to prevent data leakage). <b>Early-Stopped Restarts:</b> <code>${d.early_stopped_restarts}</code> · <b>Phase-Shifts Accepted:</b> <code>${d.phase_shifts_accepted}</code></div>`;
        html += `<div style="font-family:var(--font-mono);font-size:11.5px;margin-bottom:10px;line-height:1.55">`;
        fb.alignments.slice(0, 8).forEach((al) => {
          html += al.excluded
            ? `<div>• Seq ${al.seq_index}: <span style="color:var(--warn)">[EXCLUDED TARGET FOR SAMPLING]</span> ${esc(al.sequence.slice(0, 48))}</div>`
            : `<div>• Seq ${al.seq_index}: ${esc(al.prefix)}<b style="color:var(--accent);text-decoration:underline">[${esc(al.motif)}]</b>${esc(al.suffix)}</div>`;
        });
        html += `</div>`;
        const rcHeaders = ["Nt", "bg0", ...fb.raw_count_matrix.positions.map((_, i) => `Pos ${i + 1}`)];
        const rcRows = alphaList.map((sym) => [
          `<b>${esc(sym)}</b>`,
          fb.raw_count_matrix.bg0[sym] ?? 0,
          ...fb.raw_count_matrix.positions.map((posObj) => posObj[sym] ?? 0),
        ]);
        html += `<div><b>1. Raw Count Matrix (before +${d.pseudocount} Laplace pseudocount):</b></div>` + renderTable(rcHeaders, rcRows);
        html += `<div style="margin-top:8px"><b>2. Smoothed PWM Probabilities Q(w):</b></div><div style="font-family:var(--font-mono);font-size:11px;margin-bottom:8px">` +
          fb.prob_derivations.map((p) => `<div><b>Pos ${p.pos}:</b> ${esc(p.formula)}</div>`).join("") + `</div>`;
        html += `<div><b>3. Candidate Window Q(w)/P(w) Substitutions (Roulette Weights):</b></div>` + renderTable(
          ["Win", "l-mer", "Q(w)", "P(w)", "R(w)=Q/P", "Prob", "CDF"],
          fb.window_math.slice(0, 12).map((w) => [
            `[${w.pos_0based}]`,
            `<code>${esc(w.segment)}</code>`,
            w.q_val.toExponential(2),
            w.p_val.toExponential(2),
            `<b>${w.weight_qp}</b>`,
            w.norm_prob,
            w.cum_prob,
          ])
        );
        $("motif-math-out").innerHTML = html;
      } else {
        $("motif-math-out").textContent = "Step-by-step Bayesian predictive update math is shown in Gibbs Sampling mode.";
      }
    } catch (e) { showErr(e.message); }
  });

  // 5. MONTE CARLO & SANDBOX
  $("btn-mc-fold").addEventListener("click", async () => {
    try {
      const mode = $("mc-hp-mode").value;
      const [ts, te] = $("mc-hp-temps").value.split(",").map((x) => parseFloat(x.trim()));
      const d = await apiPost("/api/mc/fold", {
        mode,
        sequence: $("mc-hp-seq").value,
        steps: parseInt($("mc-hp-steps").value, 10),
        temp_start: ts || 2.5,
        temp_end: te || 0.2,
        n_replicas: parseInt($("mc-hp-replicas").value || "6", 10),
      });
      if (d.mode === "offlattice_3d_remc") {
        $("mc-hp-viz-title").textContent = "3D Off-Lattice REMC Conformation";
        $("mc-hp-trace-title").textContent = "Cold vs Hot Replica Energy Mixing";
        renderStats($("mc-hp-stats"), [
          ["Lowest E*", d.lowest_energy],
          ["Native Rg", d.final_rg],
          ["Swap Rate", `${(d.swap_acceptance_rate * 100).toFixed(1)}%`],
          ["MC Volume", `${d.molecular_volume} A³`],
          ["MC SASA", `${d.molecular_sasa} A²`],
          ["Replicas", d.n_replicas],
        ]);
        BioViz.render3dRemcFold($("mc-hp-viz"), d.coordinates_3d, d.hp_sequence);
        BioViz.renderLineChart($("mc-hp-trace"), [
          { label: "Cold Replica", color: "#2A6F6F", points: d.cold_hot_trace.map((p) => [p.step, p.cold_energy]) },
          { label: "Hot Replica", color: "#8B8D89", points: d.cold_hot_trace.map((p) => [p.step, p.hot_energy]) },
          { label: "Best E*", color: "#C1652F", points: d.cold_hot_trace.map((p) => [p.step, p.best_energy]) },
        ], { xLabel: "REMC Sweep" });
        BioViz.renderLineChart($("mc-hp-cv-viz"), [
          { label: "Heat Capacity C_v(T)", color: "#7D5BA6", points: d.heat_capacity.map((c) => [c.temp, c.cv]) },
        ], { xLabel: "Temperature T (log-spaced replicas)", height: 220 });
      } else {
        $("mc-hp-viz-title").textContent = "2D Lattice Conformation";
        $("mc-hp-trace-title").textContent = "Energy Trajectory";
        renderStats($("mc-hp-stats"), [["Best Energy", d.best_energy], ["H-H Contacts", d.hh_contacts], ["Accept Rate", `${(d.acceptance_rate * 100).toFixed(1)}%`]]);
        BioViz.renderLatticeFold($("mc-hp-viz"), d);
        BioViz.renderLineChart($("mc-hp-trace"), [
          { label: "Current E", color: "#2A6F6F", points: d.energy_trace.map((p) => [p.step, p.energy]) },
          { label: "Best E", color: "#C1652F", points: d.energy_trace.map((p) => [p.step, p.best_energy]) },
        ], { xLabel: "MC Step" });
        $("mc-hp-cv-viz").innerHTML = `<div class="viz-empty">Heat Capacity C_v(T), SASA &amp; MC Volume are computed when Folding Engine is set to 3D Off-Lattice REMC.</div>`;
      }
    } catch (e) { showErr(e.message); }
  });

  $("btn-mc-ssa").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/mc/gillespie", {
        model: $("mc-ssa-model").value,
        solver: $("mc-ssa-solver").value,
        t_max: parseFloat($("mc-ssa-tmax").value || "80"),
      });
      const palette = ["#2A6F6F", "#C1652F", "#7D5BA6", "#D99B26"];
      const series = d.species.map((sp, i) => ({ label: sp, color: palette[i % palette.length], points: d.trajectory.map((pt) => [pt.t, pt[sp]]) }));
      if (d.tau_trajectory && d.tau_trajectory.length) {
        const lastSp = d.species[d.species.length - 1];
        series.push({ label: `${lastSp} (Tau-Leap)`, color: "#44546A", points: d.tau_trajectory.map((pt) => [pt.t, pt[lastSp]]) });
      }
      const fanoEntries = Object.entries(d.fano_factors || {}).slice(0, 3).map(([sp, f]) => [`Fano (${sp})`, f]);
      renderStats($("mc-ssa-stats"), [["Solver", d.solver], ["Events/Leaps", d.total_events], ...fanoEntries.slice(0, 2)]);
      BioViz.renderLineChart($("mc-ssa-viz"), series, { xLabel: `Time (Fano > 1 = Super-Poissonian Bursting)`, height: 270 });
    } catch (e) { showErr(e.message); }
  });

  async function runTSP() {
    try {
      const [ts, te] = $("tsp-temps").value.split(",").map((x) => parseFloat(x.trim()));
      const d = await apiPost("/api/mc/tsp", { cities: customTspCities, num_cities: parseInt($("tsp-n").value, 10), steps: parseInt($("tsp-steps").value, 10), temp_start: ts || 120, temp_end: te || 0.2 });
      customTspCities = d.cities;
      renderStats($("tsp-stats"), [["Initial Len", d.initial_length], ["Best Len", d.best_length], ["Reduction", `${d.improvement_pct}%`]]);
      BioViz.renderTSPTour($("tsp-viz"), d.cities, d.best_tour, (pt) => { customTspCities.push(pt); BioViz.renderTSPTour($("tsp-viz"), customTspCities, null, null); });
      BioViz.renderLineChart($("tsp-trace"), [{ label: "Best Tour Length", color: "#2A6F6F", points: d.trace.map((t) => [t.step, t.best_length]) }], { xLabel: "Annealing Step" });
    } catch (e) { showErr(e.message); }
  }
  $("btn-tsp-run").addEventListener("click", runTSP);
  $("btn-tsp-clear").addEventListener("click", () => { customTspCities = null; runTSP(); });

  $("btn-ising-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/mc/ising", { temperature: parseFloat($("ising-temp").value), size: parseInt($("ising-size").value, 10), sweeps: parseInt($("ising-sweeps").value, 10) });
      renderStats($("ising-stats"), [["|Magnetization|", d.final_magnetization], ["Energy/Spin", d.final_energy], ["Phase", d.temperature < 2.269 ? "Ordered" : "Disordered"]]);
      BioViz.renderIsingGrid($("ising-grid"), d.grid);
      BioViz.renderLineChart($("ising-trace"), [
        { label: "|Magnetization|", color: "#2A6F6F", points: d.trace.map((p) => [p.sweep, p.abs_magnetization]) },
        { label: "Energy/Spin", color: "#C1652F", points: d.trace.map((p) => [p.sweep, p.energy_per_spin]) },
      ], { xLabel: "MC Sweep" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-pi-run").addEventListener("click", async () => {
    try {
      const mode = $("mc-app-mode").value;
      const samples = parseInt($("pi-samples").value, 10);
      if (mode === "pi") {
        $("pi-darts-title").textContent = "Unit Circle Darts";
        $("pi-trace-title").textContent = "Convergence to π";
        const d = await apiPost("/api/mc/pi", { samples: Math.min(samples, 5000) });
        renderStats($("pi-stats"), [["Pi Estimate", d.pi_estimate], ["Abs Error", d.abs_error], ["Inside / Total", `${d.inside_circle}/${d.samples}`]]);
        BioViz.renderScatterPlot($("pi-darts"), d.points.map(([x, y, hit]) => ({ x, y, color: hit ? "#2A6F6F" : "#C1652F", r: 2.2 })), { minX: -1, maxX: 1, minY: -1, maxY: 1, circleUnit: true, width: 320, height: 300 });
        BioViz.renderLineChart($("pi-trace"), [{ label: "Pi Estimate", color: "#7D5BA6", points: d.trace.map((t) => [t.n, t.pi_est]) }], { minY: 2.6, maxY: 3.6, refY: 3.14159, xLabel: "Samples (N)" });
        return;
      }
      const d = await apiPost("/api/mc/applications", { mode, samples, integrand: $("mc-app-integrand").value, n_walkers: Math.min(samples, 500), n_resamples: Math.min(samples, 5000) });
      if (mode === "region") {
        $("pi-darts-title").textContent = "Polar Lens Hit-or-Miss";
        $("pi-trace-title").textContent = "Area Running Convergence";
        renderStats($("pi-stats"), [["Area Est.", d.area_estimate], ["Exact Area", d.exact_area], ["Std Error", d.std_error]]);
        BioViz.renderScatterPlot($("pi-darts"), d.points.map(([x, y, hit]) => ({ x, y, color: hit ? "#2A6F6F" : "#C1652F", r: 2.2 })), { minX: -1.2, maxX: 1.2, minY: -1.2, maxY: 1.2, width: 320, height: 300 });
        BioViz.renderLineChart($("pi-trace"), [{ label: "Polar Region Area", color: "#2A6F6F", points: d.trace.map((t) => [t.n, t.area_est]) }], { refY: d.exact_area, xLabel: "Samples (N)" });
      } else if (mode === "integration") {
        $("pi-darts-title").textContent = "Antithetic vs Crude Estimates";
        $("pi-trace-title").textContent = `Variance Reduction (${d.variance_reduction_factor}x)`;
        renderStats($("pi-stats"), [["Antithetic", `${d.antithetic_estimate} ± ${d.antithetic_se}`], ["Crude MC", `${d.crude_estimate} ± ${d.crude_se}`], ["Var Reduction", `${d.variance_reduction_factor}×`]]);
        $("pi-darts").innerHTML = renderTable(["Method", "Estimate", "Std Error", "Exact"], [
          ["Antithetic Variates", `<b>${d.antithetic_estimate}</b>`, d.antithetic_se, d.exact_value],
          ["Crude Monte Carlo", d.crude_estimate, d.crude_se, d.exact_value],
        ]);
        BioViz.renderLineChart($("pi-trace"), [
          { label: "Crude MC", color: "#C1652F", points: d.trace.map((t) => [t.evals, t.crude]) },
          { label: "Antithetic", color: "#2A6F6F", points: d.trace.map((t) => [t.evals, t.antithetic]) },
        ], { refY: d.exact_value, xLabel: `Function Evaluations (${d.integrand})` });
      } else if (mode === "diffusion") {
        $("pi-darts-title").textContent = "2D Brownian Walker Paths";
        $("pi-trace-title").textContent = "Mean Squared Displacement MSD(t) = 2dDt";
        renderStats($("pi-stats"), [["Est. Diffusion D", d.estimated_d], ["Theory D", d.theoretical_d], ["Walkers × Steps", `${d.n_walkers} × ${d.n_steps}`]]);
        const wPts = [];
        const cols = ["#2A6F6F", "#C1652F", "#7D5BA6", "#D99B26", "#44546A", "#3F7857"];
        d.sample_paths.forEach((path, wi) => path.forEach(([x, y]) => wPts.push({ x, y, color: cols[wi % cols.length], r: 2.0 })));
        BioViz.renderScatterPlot($("pi-darts"), wPts, { xLabel: "X", yLabel: "Y", width: 320, height: 300 });
        BioViz.renderLineChart($("pi-trace"), [
          { label: "Simulated MSD", color: "#2A6F6F", points: d.times.map((t, i) => [t, d.msd[i]]) },
          { label: "Theory 4Dt", color: "#C1652F", points: d.times.map((t, i) => [t, d.theory_msd[i]]) },
        ], { xLabel: "Time t" });
      } else if (mode === "permutation") {
        $("pi-darts-title").textContent = "Exchangeability Null Distribution";
        $("pi-trace-title").textContent = "Permutation Summary & 95% Bootstrap CI";
        renderStats($("pi-stats"), [["Observed Δμ", d.observed_diff], ["Empirical p-val", d.p_value], ["95% Boot CI", `[${d.bootstrap_ci_95[0]}, ${d.bootstrap_ci_95[1]}]`]]);
        BioViz.renderBarHistogram($("pi-darts"), d.histogram, { refX: d.observed_diff, xLabel: "Permuted Difference (Mean B − Mean A)" });
        $("pi-trace").innerHTML = `<div class="algo-explain"><b>Non-Parametric Hypothesis Result:</b> Tested ${d.n_resamples} pooled label permutations under exchangeability alongside paired bootstrap resamples. Observed Δμ = <code>${d.observed_diff}</code> yields two-sided empirical p = <code>${d.p_value}</code> and 95% bootstrap CI <code>[${d.bootstrap_ci_95[0]}, ${d.bootstrap_ci_95[1]}]</code>.</div>`;
      }
    } catch (e) { showErr(e.message); }
  });

  $("btn-mcmc2d-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/mc/mcmc2d", { target: $("mcmc2d-target").value, step_size: parseFloat($("mcmc2d-step").value), steps: parseInt($("mcmc2d-n").value, 10) });
      const dg = d.diagnostics || {};
      renderStats($("mcmc2d-stats"), [
        ["Split R-hat(x,y)", `${dg.rhat_x ?? "?"} / ${dg.rhat_y ?? "?"}`],
        ["Geyer ESS(x)", dg.ess_x ?? "?"],
        ["Accept Rate", `${(d.acceptance_rate * 100).toFixed(1)}%`],
      ]);
      BioViz.renderScatterPlot($("mcmc2d-viz"), [
        ...d.rejected.map(([x, y]) => ({ x, y, color: "#8B8D89", r: 1.8, opacity: 0.4 })),
        ...d.samples.map(([x, y]) => ({ x, y, color: "#2A6F6F", r: 2.5, opacity: 0.85 })),
      ], { xLabel: "x", yLabel: "y", height: 290 });
      if (dg.acf_x_chains && dg.acf_x_chains.length) {
        const cols = ["#2A6F6F", "#C1652F", "#7D5BA6", "#D99B26"];
        BioViz.renderLineChart($("mcmc2d-acf-viz"), dg.acf_x_chains.map((curve, idx) => ({
          label: `Chain ${idx + 1}`, color: cols[idx % cols.length], points: curve.map((v, k) => [k, v]),
        })), { xLabel: `Lag k (95% HPD x=${JSON.stringify(dg.hpd_x)})`, refY: 0, height: 290 });
      }
    } catch (e) { showErr(e.message); }
  });

  // 6. ALPHAFOLD 3, DMS, INVERSE FOLDING & MD
  function displayAF3(d) {
    lastFoldedStructure = d;
    const af3 = d.af3_metrics || {};
    renderStats($("af-stats"), [["Mean pLDDT", d.plddt_mean], ["pTM", af3.ptm ?? "N/A"], ["ipTM (Interface)", af3.iptm ?? "Single Chain"]]);
    const series = [{ label: "pLDDT", color: "#2A6F6F", points: (d.backbone || []).map((b, i) => [i + 1, b.bfactor]) }];
    if (d.secondary_structure && d.secondary_structure.hydropathy) {
      series.push({ label: "Hydropathy (scaled)", color: "#C1652F", points: d.secondary_structure.hydropathy.map((h, i) => [i + 1, 50 + h * 8]) });
      $("af-ss-out").textContent = `${d.prediction_mode}\nSS: ${d.secondary_structure.ss_string}\nH=${d.secondary_structure.helix_pct}% E=${d.secondary_structure.sheet_pct}% C=${d.secondary_structure.coil_pct}%`;
    } else {
      $("af-ss-out").textContent = `${d.source || d.title} | Chains: ${(d.chains || []).join(", ")} | Residues: ${d.residue_count}`;
    }
    BioViz.renderLineChart($("af-plddt-viz"), series, { minY: 0, maxY: 100, xLabel: "Residue Index" });
    const mat = d.pae_matrix || d.contact_map;
    BioViz.renderHeatmap($("af-pae-viz"), mat, d.pae_matrix ? "PAE (Å)" : "CA Distance (Å)", Boolean(d.pae_matrix), (r, c, val) => {
      $("af-pae-click-info").textContent = `Token (${r + 1}, ${c + 1}) -> ${val} Å`;
    });
    if (af3.interface_contacts && af3.interface_contacts.length) {
      $("af-iface-out").innerHTML = renderTable(
        ["Chain 1", "Chain 2", "Distance (Å)"],
        af3.interface_contacts.slice(0, 10).map((c) => [`${c.chain1}:${c.res1}`, `${c.chain2}:${c.res2}`, c.distance_a])
      );
    } else {
      $("af-iface-out").innerHTML = `<div class="card-hint">pTM: <b>${af3.ptm ?? "N/A"}</b> &middot; Ranking Score: <b>${af3.ranking_score ?? "N/A"}</b></div>`;
    }
  }

  $("btn-af-fold").addEventListener("click", async () => { try { displayAF3(await apiPost("/api/structure/fold", { sequence: $("af-seq").value })); } catch (e) { showErr(e.message); } });
  $("btn-af-fetch").addEventListener("click", async () => { try { displayAF3(await apiPost("/api/structure/alphafold", { uniprot_id: $("af-uniprot").value })); } catch (e) { showErr(e.message); } });
  $("btn-af3-complex").addEventListener("click", async () => { try { displayAF3(await apiPost("/api/structure/pdb", { pdb_id: "INSULIN_AB" })); } catch (e) { showErr(e.message); } });
  $("btn-af-send3d").addEventListener("click", () => {
    if (!lastFoldedStructure) { showErr("Predict or fetch a structure first."); return; }
    switchModule("mod-chimerax"); loadParsedStructure(lastFoldedStructure);
  });

  $("btn-dms-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/structure/dms", { sequence: $("dms-seq").value });
      BioViz.renderHeatmap($("dms-viz"), d.matrix, "Pathogenicity (0=Benign, 1=Pathogenic)", true);
      $("dms-out").innerHTML = renderTable(
        ["Variant", "SS", "Score", "Class"],
        d.top_pathogenic_variants.map((v) => [
          `<b>${esc(v.variant)}</b>`,
          `<span class="badge badge-neutral">${v.ss}</span>`,
          barCell(v.pathogenicity, 1),
          `<span class="badge ${v.pathogenicity >= 0.75 ? "badge-bad" : "badge-warn"}">${esc(v.classification)}</span>`,
        ])
      );
    } catch (e) { showErr(e.message); }
  });

  $("btn-inv-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/design/inverse_fold", { target_ss: $("inv-ss").value, steps: parseInt($("inv-steps").value, 10) });
      renderStats($("inv-stats"), [["Length", `${d.length} aa`], ["Score", d.design_score], ["SS Match", `${d.ss_compatibility_pct}%`]]);
      $("inv-out").textContent = `Target SS : ${d.target_ss}\nDesigned  : ${d.designed_sequence}`;
      BioViz.renderLineChart($("inv-viz"), [{ label: "Best Design Score", color: "#2A6F6F", points: d.trace.map((p) => [p.step, p.best_score]) }], { xLabel: "Annealing Step" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-md-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/design/md", { n_particles: parseInt($("md-n").value, 10), temperature: parseFloat($("md-temp").value), steps: parseInt($("md-steps").value, 10) });
      BioViz.renderPolymerMD($("md-pos-viz"), d.final_positions, d.box_size);
      BioViz.renderLineChart($("md-en-viz"), [
        { label: "Kinetic", color: "#326B96", points: d.energy_trace.map((p) => [p.step, p.kinetic]) },
        { label: "Potential", color: "#C1652F", points: d.energy_trace.map((p) => [p.step, p.potential]) },
        { label: "Total E", color: "#2A6F6F", points: d.energy_trace.map((p) => [p.step, p.total]) },
      ], { xLabel: "Verlet MD Step" });
    } catch (e) { showErr(e.message); }
  });

  // 7. CHIMERAX 3D & DOCKING
  function initViewer() {
    viewer3d = new BioViz.Bio3DViewer($("cx-viewport"));
    $("viewer-backend-pill").innerHTML = `<span class="status-dot"></span>${viewer3d.use3Dmol ? "WebGL" : "3D Local"}`;
  }
  function logCx(msg) { const el = $("cx-log"); el.textContent += `\n> ${msg}`; el.scrollTop = el.scrollHeight; }

  function loadParsedStructure(d) {
    viewer3d.style = $("cx-style").value; viewer3d.colorMode = $("cx-color").value;
    viewer3d.setStructure(d);
    $("cx-struct-meta").textContent = `${d.title || "Structure"} | ${d.residue_count} res | ${d.atom_count} atoms`;
    window.__hfSelectResidue = (resseq, chain) => logCx(viewer3d.runCommand(`select :${chain && chain !== "A" ? chain + "/" : ""}${resseq}`));
    BioViz.renderRamachandran($("cx-rama-viz"), d.ramachandran || []);
    BioViz.renderHeatmap($("cx-cmap-viz"), d.contact_map || [], "CA Contact Map (Å)", true);
    const chips = (d.backbone || []).slice(0, 140).map((b) => `<span class="aa-chip ss-${b.ss}" title="${b.chain}:${b.resname}${b.resseq} pLDDT=${b.bfactor}">${b.aa}</span>`).join("");
    $("cx-seq-strip").innerHTML = `<b>Sequence-Structure Sync</b>:<br/>${chips}`;
    $("cx-seq-strip").querySelectorAll(".aa-chip").forEach((chip, idx) => {
      chip.style.cursor = "pointer";
      chip.addEventListener("click", () => logCx(viewer3d.runCommand(`select :${d.backbone[idx].resseq}`)));
    });
  }

  async function loadSampleStructure(id) {
    try { const d = await apiPost("/api/structure/pdb", { pdb_id: id }); loadParsedStructure(d); logCx(`Opened ${id}`); }
    catch (e) { showErr(e.message); }
  }

  async function detectPockets() {
    if (!viewer3d.structure) return;
    try {
      const d = await apiPost("/api/structure/pockets", { pdb: viewer3d.structure.pdb_text });
      viewer3d.showPockets(d.pockets);
      $("cx-pockets-out").innerHTML = d.pockets.length
        ? renderTable(["#", "Volume (Å³)", "Druggability", "Centroid", "Lining"], d.pockets.map((pk) => [pk.pocket_id, pk.volume_a3, barCell(pk.druggability_score, 1), pk.centroid.join(", "), esc(pk.lining_residues.slice(0, 4).join(", "))]))
        : `<div class="card-hint">No buried cavities detected.</div>`;
      logCx(`KVFinder detected ${d.total_pockets} pockets.`);
    } catch (e) { showErr(e.message); }
  }

  $("btn-cx-load-sample").addEventListener("click", () => loadSampleStructure($("cx-sample").value));
  $("btn-cx-fetch-rcsb").addEventListener("click", () => { if ($("cx-rcsb").value.trim()) loadSampleStructure($("cx-rcsb").value.trim()); });
  $("btn-cx-pockets").addEventListener("click", detectPockets);
  $("cx-style").addEventListener("change", () => logCx(viewer3d.runCommand(`style ${$("cx-style").value}`)));
  $("cx-color").addEventListener("change", () => logCx(viewer3d.runCommand(`color ${$("cx-color").value}`)));
  $("btn-cx-spin").addEventListener("click", () => logCx(viewer3d.runCommand(viewer3d.spinning ? "spin off" : "spin on")));
  $("btn-cx-surface").addEventListener("click", () => logCx(viewer3d.runCommand(viewer3d.showSurface ? "surface off" : "surface on")));
  $("btn-cx-png").addEventListener("click", () => {
    const uri = viewer3d.exportPNG(); if (!uri) return;
    const a = document.createElement("a"); a.href = uri; a.download = "helixforge-structure.png"; a.click();
  });
  $("cx-upload").addEventListener("change", (ev) => {
    const file = ev.target.files[0]; if (!file) return;
    const reader = new FileReader();
    reader.onload = async () => { try { loadParsedStructure(await apiPost("/api/structure/pdb", { pdb_text: reader.result, title: file.name })); logCx(`Uploaded ${file.name}`); } catch (e) { showErr(e.message); } };
    reader.readAsText(file);
  });
  function execCxCmd() {
    const cmd = $("cx-cmd").value.trim(); if (!cmd) return;
    if (cmd.toLowerCase().startsWith("open ")) loadSampleStructure(cmd.slice(5).trim());
    else if (cmd.toLowerCase().startsWith("kvfinder")) detectPockets();
    else logCx(viewer3d.runCommand(cmd));
    $("cx-cmd").value = "";
  }
  $("btn-cx-cmd").addEventListener("click", execCxCmd);
  $("cx-cmd").addEventListener("keydown", (e) => { if (e.key === "Enter") execCxCmd(); });

  $("btn-mm-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/structure/matchmaker", { pdb1: $("mm-pdb1").value, pdb2: $("mm-pdb2").value });
      renderStats($("mm-stats"), [["RMSD", `${d.rmsd_angstrom} Å`], ["TM-Score", d.tm_score], ["Aligned Res", d.aligned_residues]]);
      $("mm-out").textContent = `Horn Quaternion Kabsch Rotation:\n${d.rotation_matrix.map((r) => r.join("  ")).join("\n")}`;
      BioViz.renderLineChart($("mm-viz"), [{ label: "CA Displacement (Å)", color: "#C1652F", points: d.per_residue_displacement.map((p) => [p.pos, p.ca_distance]) }], { xLabel: "Aligned Residue Index" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-dock-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/structure/docking", { pdb: $("dock-pdb").value, smiles: $("dock-smiles").value });
      renderStats($("dock-stats"), [["Est. ΔG", `${d.estimated_affinity_kcal_mol} kcal/mol`], ["Est. Kd", `${d.estimated_kd_um} µM`], ["H-Bonds", d.hbond_partners], ["Hydrophobic", d.hydrophobic_contacts]]);
      $("dock-out").innerHTML = renderTable(
        ["Property", "Value"],
        [
          ["Ligand SMILES", `<code>${esc(d.ligand_smiles)}</code>`],
          ["Target Pocket", `#${d.target_pocket.pocket_id} (Vol=${d.target_pocket.volume_a3} Å³, Druggability=${d.target_pocket.druggability_score})`],
          ["Pocket Centroid", d.target_pocket.centroid.join(", ")],
          ["Steric Clashes", `<span class="badge ${d.steric_clashes === 0 ? "badge-ok" : "badge-warn"}">${d.steric_clashes}</span>`],
          ["Lining Residues", esc((d.target_pocket.lining_residues || []).slice(0, 8).join(", "))],
        ]
      );
    } catch (e) { showErr(e.message); }
  });

  // 8. GENOMICS, scRNA-seq PCA & VOLCANO
  $("btn-gen-dna").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/genomics/dna", { sequence: $("gen-dna-seq").value });
      renderStats($("gen-dna-stats"), [["Length", `${d.length} bp`], ["GC %", `${d.gc_pct}%`], ["Tm", `${d.tm_celsius} °C`], ["ORFs", d.orfs.length]]);
      BioViz.renderLineChart($("gen-dna-viz"), [
        { label: "GC %", color: "#2A6F6F", points: d.gc_profile.map((p) => [p.pos, p.gc_pct]) },
        { label: "GC Skew (x50+50)", color: "#C1652F", points: d.gc_profile.map((p) => [p.pos, 50 + p.gc_skew * 50]) },
      ], { minY: 0, maxY: 100, xLabel: "Position" });
      $("gen-dna-orfs").innerHTML = renderTable(
        ["Frame", "Span", "AA Len", "Translated Protein"],
        d.orfs.map((o) => [`<span class="badge badge-neutral">${o.frame}</span>`, `${o.nt_start}..${o.nt_end}`, o.aa_length, `<span style="font-family:var(--font-mono)">${esc(o.protein.slice(0, 48))}</span>`])
      );
    } catch (e) { showErr(e.message); }
  });

  $("btn-gen-prot").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/genomics/protein", { sequence: $("gen-prot-seq").value });
      renderStats($("gen-prot-stats"), [["Length", `${d.length} aa`], ["Mw", `${d.molecular_weight_da} Da`], ["pI", d.isoelectric_point], ["GRAVY", d.gravy]]);
      $("gen-prot-out").innerHTML = renderTable(
        ["Biophysical Metric", "Value"],
        [
          ["Net Charge (pH 7.0)", d.charge_at_ph7],
          ["Extinction Coeff (Reduced / Cystines)", `${d.extinction_coeff_reduced} / ${d.extinction_coeff_cystines} M⁻¹cm⁻¹`],
          ["Aromaticity (F+W+Y)", d.aromaticity],
          ["Composition", Object.entries(d.composition).map(([k, v]) => `${k}:${v}`).join(" ")],
        ]
      );
    } catch (e) { showErr(e.message); }
  });

  $("btn-gen-gel").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/genomics/digest", { sequence: $("gen-gel-seq").value });
      BioViz.renderAgaroseGel($("gen-gel-viz"), d.fragments_bp);
      $("gen-gel-out").innerHTML = renderTable(
        ["Enzyme", "Recognition", "Cut Pos"],
        d.cuts.map((c) => [`<b>${esc(c.enzyme)}</b>`, `<code>${esc(c.recognition)}</code>`, c.cut_position])
      ) + `<div class="card-hint" style="margin-top:10px">Fragments (bp): <b>${d.fragments_bp.join(", ")}</b></div>`;
    } catch (e) { showErr(e.message); }
  });

  $("btn-gen-crispr").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/genomics/crispr", { sequence: $("gen-crispr-seq").value, nuclease: $("gen-crispr-nuc").value });
      $("gen-crispr-out").innerHTML = renderTable(
        ["#", "Strand", "Start", "Spacer", "PAM", "GC%", "Efficiency"],
        d.guides.map((g, i) => [i + 1, g.strand, g.start, `<code>${esc(g.spacer)}</code>`, `<b>${esc(g.pam)}</b>`, `${g.gc_pct}%`, barCell(g.efficiency_score, 100)])
      );
    } catch (e) { showErr(e.message); }
  });

  $("btn-gen-fastq").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/genomics/fastq", { fastq: $("gen-fastq-in").value });
      renderStats($("gen-fastq-stats"), [["Reads", d.num_reads], ["Max Len", d.max_length], ["Mean Phred", d.overall_mean_q], ["Mean GC%", `${d.overall_gc_pct}%`]]);
      BioViz.renderLineChart($("gen-fastq-viz"), [
        { label: "Mean Q", color: "#2A6F6F", points: d.per_base_quality.map((p) => [p.pos, p.mean]) },
        { label: "Q25", color: "#C1652F", points: d.per_base_quality.map((p) => [p.pos, p.q25]) },
      ], { minY: 0, maxY: 42, xLabel: "Base Position" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-pca-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/omics/pca", { preset: $("pca-preset").value, csv_text: $("pca-csv").value, k_clusters: parseInt($("pca-k").value, 10) });
      BioViz.renderScatterPlot($("pca-viz"), d.points.map((p) => ({ x: p.pc1, y: p.pc2, group: p.cluster - 1, r: 4.2, tip: `${p.label} (Cluster ${p.cluster})` })), { xLabel: `PC1 (${d.variance_explained_pct[0] || 0}%)`, yLabel: `PC2 (${d.variance_explained_pct[1] || 0}%)` });
      $("pca-out").innerHTML = renderTable(
        ["Cluster", "Count", "Top Marker", "Mean Profile"],
        d.cluster_profiles.map((c) => [`<span class="badge badge-neutral">C${c.cluster}</span>`, c.count, `<b>${esc(c.top_marker)}</b>`, Object.entries(c.means).slice(0, 4).map(([k, v]) => `${k}:${v}`).join(" ")])
      );
    } catch (e) { showErr(e.message); }
  });

  $("btn-volcano-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/omics/volcano", {});
      BioViz.renderScatterPlot($("volcano-viz"), d.genes.map((g) => ({
        x: g.log2_fc, y: g.neg_log10_p,
        color: g.status === "UP" ? "#C1652F" : (g.status === "DOWN" ? "#2A6F6F" : "#8B8D89"),
        r: 4.2, textLabel: g.status !== "NS" ? g.gene : "", tip: `${g.gene} (${g.pathway}): log2FC=${g.log2_fc}, FDR=${g.fdr}`,
      })), { vLines: [-1, 1], hLines: [1.3], xLabel: "log2 Fold Change", yLabel: "-log10(p-value)" });
      $("volcano-out").innerHTML = renderTable(
        ["Gene", "Pathway", "log2FC", "FDR", "State"],
        d.genes.slice(0, 14).map((g) => [`<b>${esc(g.gene)}</b>`, esc(g.pathway), g.log2_fc, g.fdr, `<span class="badge ${g.status === "UP" ? "badge-bad" : (g.status === "DOWN" ? "badge-ok" : "badge-neutral")}">${g.status}</span>`])
      );
    } catch (e) { showErr(e.message); }
  });

  // 9. NGS, GWAS & CHIP
  $("btn-ngs-brca-preset").addEventListener("click", () => {
    $("ngs-ref").value = "ATGGAAGTTGTCATTTTGTGTTTCCCTGATTTTGGTGTTTCATGATTGAAGGAA";
    $("ngs-reads").value = "ATGGAAGTTGTCATCTTGTGTTTCCCT\nGAAGTTGTCATCTTGTGTTTCCCTGAT\nGTGTTTCCCTGATTTTGGTGTTTCA\nCCTGATTTTGGTGCTTCAATGATTG";
  });
  $("btn-ngs-vcf").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/ngs/variants", { reference: $("ngs-ref").value, reads: $("ngs-reads").value });
      renderStats($("ngs-vcf-stats"), [["Mapped Reads", `${d.mapped_reads}/${d.total_reads}`], ["Mean Depth", `${d.mean_depth}x`], ["Variants", d.variants_count]]);
      $("ngs-vcf-out").innerHTML = renderTable(
        ["Pos", "Ref→Alt", "Depth", "VAF", "GT", "QUAL"],
        d.variants.map((v) => [v.pos, `<b>${v.ref} &rarr; ${v.alt}</b>`, v.depth, barCell(v.vaf, 1), `<span class="badge badge-warn">${v.genotype}</span>`, v.qual])
      );
      BioViz.renderLineChart($("ngs-cov-viz"), [{ label: "Read Depth", color: "#2A6F6F", points: d.coverage_track.map((c) => [c.pos, c.depth]) }], { xLabel: "Reference Position" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-gwas-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/ngs/gwas", { n_snps: parseInt($("gwas-n").value, 10) });
      renderStats($("gwas-stats"), [["SNPs", d.total_snps], ["Lambda GC", d.lambda_gc], ["GW Sig (-log10p)", d.gw_significance_neglog10p]]);
      BioViz.renderManhattanPlot($("gwas-manhattan-viz"), d.snps, d.gw_significance_neglog10p);
      BioViz.renderScatterPlot($("gwas-qq-viz"), d.qq_plot.map((q) => ({ x: q.expected, y: q.observed, color: "#2A6F6F", r: 2.8 })), { xLabel: "Expected -log10(p)", yLabel: "Observed -log10(p)", height: 220 });
      $("gwas-hits-out").innerHTML = renderTable(["SNP", "Chr", "p-value", "-log10(p)"], d.top_hits.slice(0, 8).map((h) => [`<b>${esc(h.rsid)}</b>`, `chr${h.chr}`, h.p_value, h.neg_log10_p]));
    } catch (e) { showErr(e.message); }
  });

  $("btn-chip-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/ngs/chipseq", { length: parseInt($("chip-len").value, 10), z_thresh: parseFloat($("chip-z").value) });
      const maxZ = d.peaks.length ? Math.max(...d.peaks.map((p) => p.z_score)) : 0;
      renderStats($("chip-stats"), [["Peaks Called", d.peaks.length], ["Bg Mean", d.background_mean], ["Max Z-Score", maxZ]]);
      BioViz.renderLineChart($("chip-viz"), [{ label: "ChIP Coverage", color: "#2A6F6F", points: d.signal.map((s) => [s.pos, s.coverage]) }], { xLabel: "Genomic Bin" });
      $("chip-out").innerHTML = renderTable(["Peak #", "Span", "Summit", "Max Signal", "Z-Score"], d.peaks.map((pk) => [pk.peak_id, `${pk.start}..${pk.end}`, pk.summit, pk.max_signal, `<span class="badge badge-ok">${pk.z_score}</span>`]));
    } catch (e) { showErr(e.message); }
  });

  // 10. SYSTEMS BIO
  $("btn-fba-anaerobic").addEventListener("click", () => { $("fba-o2").value = "0"; $("btn-fba-run").click(); });
  $("btn-fba-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/systems/fba", { glucose_max: parseFloat($("fba-glc").value), oxygen_max: parseFloat($("fba-o2").value) });
      renderStats($("fba-stats"), [["ATP Flux", d.atp_flux], ["ATP / Glucose", d.atp_per_glucose], ["Lactate Secr.", d.lactate_secretion], ["O2 Consumed", d.oxygen_consumed]]);
      const maxFlux = Math.max(...d.reactions.map((r) => r.flux), 1);
      $("fba-out").innerHTML = `<div class="algo-explain">Metabolic Regime: <b>${esc(d.regime)}</b></div>` +
        renderTable(["Reaction", "Pathway", "Flux (mmol/gDW/h)"], d.reactions.map((r) => [`<code>${r.id}</code>`, esc(r.name), barCell(r.flux, maxFlux)]));
    } catch (e) { showErr(e.message); }
  });

  $("btn-ode-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/systems/ode", { model: $("ode-model").value, t_max: parseFloat($("ode-tmax").value) });
      const last = d.trajectory[d.trajectory.length - 1] || {};
      renderStats($("ode-stats"), [
        ["System", $("ode-model").options[$("ode-model").selectedIndex].text.replace(/^[^:]+:\s*/, "")],
        ["Horizon", `t = ${d.t_max}`],
        [d.species[0], last[d.species[0]] ?? "?"],
      ]);
      BioViz.renderLineChart($("ode-viz"), d.species.map((sp) => ({ label: sp, points: d.trajectory.map((pt) => [pt.t, pt[sp]]) })), { xLabel: "Time t", height: 270 });
      $("ode-out").textContent = `RK4 Parameters: ${JSON.stringify(d.extra)}`;
    } catch (e) { showErr(e.message); }
  });

  // 11. PHYLO
  $("btn-phylo-lang").addEventListener("click", () => {
    $("phylo-seqs").value = ">English\nFATHERMOTHERWATERONE\n>German\nVATTERMOTHERWASSERONE\n>Latin\nPATER_MATER_AQUA_UNUS\n>Spanish\nPADRE_MADRE_AGUA_UNO_\n>French\nPERE__MERE__EAU__UN__";
    $("phylo-model").value = "p_distance";
  });
  $("btn-dnds-purifying").addEventListener("click", () => {
    $("dnds-s1").value = "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCA";
    $("dnds-s2").value = "ATGGAAGAGCCGCAATCAGACCCCAGCGTCGAACCCCCTCTAAGTCAGGAAACCTTTTCA";
  });
  $("btn-dnds-positive").addEventListener("click", () => {
    $("dnds-s1").value = "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCA";
    $("dnds-s2").value = "ATGTGGAGGCCGGCGTTTCGTTCTAACGCGAAGACCGCGAATGAGTCATCACACTTTGCA";
  });
  $("btn-phylo").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/phylo/tree", { sequences: $("phylo-seqs").value, method: $("phylo-method").value, model: $("phylo-model").value });
      BioViz.renderPhyloTree($("phylo-tree-viz"), d.tree);
      $("phylo-newick").textContent = `${d.method} (${d.model})\nNewick: ${d.newick}`;
    } catch (e) { showErr(e.message); }
  });
  $("btn-dnds").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/phylo/dnds", { cds1: $("dnds-s1").value, cds2: $("dnds-s2").value });
      $("dnds-out").innerHTML = renderTable(["Metric", "Value"], [
        ["Codons Compared", d.codons_compared], ["dN (Ka)", d.dN], ["dS (Ks)", d.dS],
        ["dN / dS Ratio", `<b>${d.dN_dS}</b>`],
        ["Selection", `<span class="badge ${d.dN_dS > 1.2 ? "badge-bad" : (d.dN_dS < 0.8 ? "badge-ok" : "badge-neutral")}">${esc(d.interpretation)}</span>`],
      ]);
    } catch (e) { showErr(e.message); }
  });

  $("btn-k2p-mcmc").addEventListener("click", async () => {
    try {
      const sim = $("k2p-mode").value === "simulate";
      const d = await apiPost("/api/mc/phylo_k2p", {
        simulate: sim,
        seq1: $("dnds-s1").value,
        seq2: $("dnds-s2").value,
        true_d: parseFloat($("k2p-true-d").value || "0.38"),
        true_kappa: parseFloat($("k2p-true-k").value || "3.40"),
      });
      renderStats($("k2p-stats"), [
        ["Posterior d (95% HPD)", `${d.d_mean} [${d.d_hpd[0]}..${d.d_hpd[1]}]`],
        ["Posterior κ (95% HPD)", `${d.kappa_mean} [${d.kappa_hpd[0]}..${d.kappa_hpd[1]}]`],
        ["Split R-hat(d,κ) / ESS", `${d.rhat_d}, ${d.rhat_kappa} · ESS=${Math.round(d.ess_d)}`],
      ]);
      const pts = d.joint_samples.map(([dv, kv]) => ({ x: dv, y: kv, color: "#7D5BA6", r: 2.6, opacity: 0.55 }));
      const opts = { xLabel: "Evolutionary Distance (d)", yLabel: "Ts/Tv Ratio (κ)", height: 270 };
      if (d.true_params) {
        pts.push({ x: d.true_params.d, y: d.true_params.kappa, color: "#C1652F", r: 6.0, textLabel: "True(d,κ)" });
      }
      BioViz.renderScatterPlot($("k2p-joint-viz"), pts, opts);
      const cols = ["#2A6F6F", "#C1652F", "#7D5BA6", "#D99B26"];
      BioViz.renderLineChart($("k2p-acf-viz"), d.acf_d_chains.map((curve, idx) => ({
        label: `Chain ${idx + 1}`, color: cols[idx % cols.length], points: curve.map((v, k) => [k, v]),
      })), { xLabel: `Lag k (Sites: ${d.length}bp, Ts=${d.transitions}, Tv=${d.transversions})`, refY: 0, height: 270 });
    } catch (e) { showErr(e.message); }
  });
  $("btn-rna-fold").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/rna/fold", { sequence: $("rna-seq").value });
      $("rna-out").textContent = `Seq: ${d.sequence}\nMFE: ${d.dot_bracket}  (${d.mfe_kcal_mol} kcal/mol, ${d.num_pairs} pairs)`;
      BioViz.renderRnaArcs($("rna-arc-viz"), d.sequence, d.pairs);
    } catch (e) { showErr(e.message); }
  });
  $("btn-dbg-text-preset").addEventListener("click", () => {
    $("dbg-raw").value = "true"; $("dbg-k").value = "6"; $("dbg-reads").value = "to_be_\no_be_o\nbe_or_\n_or_no\nr_not_\nnot_to\nt_to_b";
  });
  $("btn-dbg").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/assembly/debruijn", { reads: $("dbg-reads").value, k: parseInt($("dbg-k").value, 10), raw_text: $("dbg-raw").value === "true" });
      $("dbg-out").textContent = `k=${d.k} | Nodes=${d.num_nodes} | Edges=${d.num_edges} | N50=${d.n50}\n\n` + d.contigs.map((c, i) => `>Contig_${i + 1} (len=${c.length})\n${c}`).join("\n");
      BioViz.renderDeBruijnGraph($("dbg-viz"), d.nodes, d.edges);
    } catch (e) { showErr(e.message); }
  });
  function renderBwtFullResult(d) {
    renderStats($("bwt-stats"), [
      ["Type & BWT(L)", `${d.detected_type}: ${d.bwt.slice(0, 18)}${d.bwt.length > 18 ? "…" : ""}`],
      ["Primary Idx (0/1-b)", `${d.primary_index} / ${d.primary_index_1based} (${d.roundtrip_passed ? "PASS" : "FAIL"})`],
      ["RLE Runs (Orig → BWT)", `${d.orig_runs} → ${d.bwt_runs}`],
    ]);
    $("bwt-out").textContent =
      `Ref Type: ${d.detected_type} | Len: ${d.text_length} | Primary Index: ${d.primary_index}\n` +
      `BWT (L): ${d.bwt} (Runs: ${d.bwt_runs} vs Orig: ${d.orig_runs})\n` +
      `First (F): ${d.first_column}\n` +
      `Matches: ${d.match_count} @ 1-based [${d.match_positions_1based.join(", ")}] (0-based: [${(d.match_positions_0based || []).join(", ")}])\n\n` +
      `FM-Index Backward Search:\n` +
      (d.fm_steps || []).map((s) => `Step ${s.step || ""} char='${s.char}' -> ${s.formula || `[${s.top}, ${s.bottom})`} (hits=${s.range_size})`).join("\n") +
      (d.occ_checkpoints ? `\n\nOcc(c, row) Checkpoints (Alphabet: ${d.alphabet.join(" ")}):\n` +
        d.occ_checkpoints.slice(0, 20).map((r) => `r=${String(r.row).padStart(2)} L=${r.bwt_char} | ${d.alphabet.map((a) => `${a}:${r.occ[a]}`).join(" ")}`).join("\n") : "");

    if (d.sorted_rotations) {
      $("bwt-mat-out").textContent =
        `[STEP 2] Sorted Cyclic Matrix (Priority '$' = 0):\nRow | SA | F | Rotation | L\n` +
        d.sorted_rotations.map((r) => `${String(r.row).padStart(2)}/${String(r.row_1based).padStart(2)} | ${String(r.sa).padStart(2)} | ${r.first} | ${r.rotation} | ${r.last}${r.is_primary ? "  <-- Primary" : ""}`).join("\n") +
        `\n\n[STEP 1] Unsorted Shifts:\n` +
        (d.unsorted_rotations || []).slice(0, 20).map((r) => `s=${String(r.shift).padStart(2)}  ${r.rotation}${r.is_original ? "  <-- Original" : ""}`).join("\n");
    } else {
      $("bwt-mat-out").textContent = "Full rotation matrix displayed for strings <= 39 chars.";
    }

    if (d.lf_table && d.decode_trace) {
      $("bwt-lf-out").innerHTML =
        `<div style="margin-bottom:8px"><b>C-Table (Start in F)</b> &middot; Formula: <code>LF[i] = C[L[i]] + rank₀(L[i])</code></div>` +
        renderTable(["Char", "ASCII", "Freq", "C[c]", "F Range"], d.c_table_rows.map((r) => [`<code>${esc(r.char)}</code>`, r.ascii, r.freq, r.c_start, r.f_range])) +
        `<div style="margin:10px 0 4px"><b>LF-Mapping Vector &amp; O(N) Backward Walk</b> &middot; Decoded: <code>${esc(d.roundtrip_decoded)}</code> (${d.roundtrip_passed ? "PASS" : "FAIL"})</div>` +
        renderTable(["Row", "F_Rank", "L_Rank", "C[L]+r", "LF[i]"], d.lf_table.slice(0, 18).map((r) => [r.row, r.f_rank, r.l_rank_label, `<code>${r.formula}</code>`, `<b>${r.lf_next}</b>`])) +
        `<div style="margin:10px 0 4px"><b>Backward Reconstruction Trace:</b></div>` +
        renderTable(["Step", "Row", "F", "L", "Next LF", "Suffix Recovered"], d.decode_trace.slice(0, 18).map((t) => [t.step, t.row, t.f_token, t.l_token, t.next_lf, `<code>${esc(t.suffix_fwd)}</code>`]));
    } else {
      $("bwt-lf-out").textContent = `C-Table: ${JSON.stringify(d.c_table)} | Round-trip Decoded: ${d.roundtrip_decoded} (${d.roundtrip_passed ? "PASS" : "FAIL"})`;
    }

    const bs = d.bio_stats;
    if (bs) {
      let bioHtml = `<div style="margin-bottom:6px"><b>Type:</b> <code>${bs.detected_type}</code> · <b>Orig Runs:</b> ${bs.orig_runs} (<code>${bs.orig_rle.map((x) => x.char + x.count).join(" ")}</code>) · <b>BWT Runs:</b> ${bs.bwt_runs} (<code>${bs.bwt_rle.map((x) => x.char + x.count).join(" ")}</code>)</div>`;
      if (bs.gc_pct !== null) bioHtml += `<div style="margin-bottom:6px"><b>GC Content:</b> <code>${bs.gc_pct}%</code> · <b>AT/AU Content:</b> <code>${bs.at_au_pct}%</code></div>`;
      const hpStr = bs.homopolymers.length ? bs.homopolymers.map((h) => `'${h.motif}'@${h.pos_0based}`).join(", ") : "None";
      const kStr = Object.entries(bs.repeated_kmers || {}).map(([k, arr]) => `${k}-mers: ${arr.slice(0, 5).map((x) => `${x.kmer}(×${x.count})`).join(", ")}`).join(" | ") || "None";
      bioHtml += `<div style="margin-bottom:8px"><b>Homopolymers:</b> ${esc(hpStr)}<br/><b>Repeated k-mers:</b> ${esc(kStr)}</div>`;
      bioHtml += renderTable(["Symbol", "Name / Code", "Count", "%"], bs.composition.map((c) => [`<code>${esc(c.symbol)}</code>`, esc(c.label), c.count, `${c.pct}%`]));
      if (d.benchmarks) {
        bioHtml += `<div style="margin:10px 0 4px"><b>6 Predefined Biological &amp; Text Benchmark Cases:</b></div>` +
          renderTable(["Case", "Original", "Type", "BWT(L)", "Idx", "Runs", "Status"], d.benchmarks.map((b) => [
            esc(b.title), `<code>${esc(b.original)}</code>`, b.type, `<code>${esc(b.bwt)}</code>`, b.primary_index, b.bwt_runs,
            `<span class="badge ${b.passed ? "badge-ok" : "badge-bad"}">${b.passed ? "PASS" : "FAIL"}</span>`,
          ]));
      }
      $("bwt-bio-out").innerHTML = bioHtml;
    }
  }

  $("btn-bwt").addEventListener("click", async () => {
    try {
      const seqType = $("bwt-raw").value;
      const d = await apiPost("/api/assembly/bwt", { text: $("bwt-text").value, pattern: $("bwt-pat").value, seq_type: seqType, raw_text: seqType === "TEXT" });
      $("bwt-dec-str").value = d.bwt;
      $("bwt-dec-pidx").value = d.primary_index;
      renderBwtFullResult(d);
    } catch (e) { showErr(e.message); }
  });

  $("btn-bwt-bench").addEventListener("click", async () => {
    try {
      const seqType = $("bwt-raw").value;
      const d = await apiPost("/api/assembly/bwt", { text: $("bwt-text").value, pattern: $("bwt-pat").value, seq_type: seqType, raw_text: seqType === "TEXT", run_benchmarks: true });
      renderBwtFullResult(d);
      switchInnerTab(document.querySelector('.inner-tab[data-pane="bwt-pane-bio"]'));
    } catch (e) { showErr(e.message); }
  });

  $("btn-bwt-decode").addEventListener("click", async () => {
    try {
      const pidxRaw = $("bwt-dec-pidx").value.trim();
      const d = await apiPost("/api/assembly/bwt/decode", { bwt: $("bwt-dec-str").value, primary_index: pidxRaw === "" ? null : parseInt(pidxRaw, 10) });
      $("bwt-dec-out").innerHTML =
        `<div><b>Reconstructed Sequence:</b> <code style="font-size:13px">${esc(d.decoded)}</code> · <b>F:</b> <code>${esc(d.first_column)}</code> · <b>Primary Idx:</b> ${d.primary_index}</div>` +
        `<div style="margin-top:8px">` + renderTable(["Step", "Row", "F_Rank", "L_Rank", "Next LF", "Suffix Recovered"], d.decode_trace.slice(0, 16).map((t) => [
          t.step, t.row, t.f_token, t.l_token, t.next_lf, `<code>${esc(t.suffix_fwd)}</code>`,
        ])) + `</div>`;
      switchInnerTab(document.querySelector('.inner-tab[data-pane="bwt-pane-lf"]'));
    } catch (e) { showErr(e.message); }
  });

  // 13. CS ALGO LAB
  $("btn-ac-nonbio").addEventListener("click", () => {
    $("ac-text").value = "2026-12-08 WARN auth failed user=admin; ERROR SQL_INJECTION blocked; INFO ok; CRITICAL TOKEN_LEAK detected";
    $("ac-pats").value = "ERROR\nSQL_INJECTION\nTOKEN_LEAK\nWARN";
  });
  $("btn-ac-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/algo/aho_corasick", { text: $("ac-text").value, patterns: $("ac-pats").value });
      renderStats($("ac-stats"), [["Trie States", d.num_states], ["Matches", d.total_matches], ["Text Len", d.text_length]]);
      $("ac-out").innerHTML = renderTable(["Pattern", "Start", "End"], d.matches.map((m) => [`<code>${esc(m.pattern)}</code>`, m.start_1based, m.end_1based]));
      $("ac-states-out").textContent = d.automaton_states.map((s) => `Node ${String(s.node).padStart(2)} ('${s.char}') -> fail:${s.fail_to}  out:${JSON.stringify(s.outputs)}`).join("\n");
    } catch (e) { showErr(e.message); }
  });

  let pfWalls = [[3, 5], [4, 5], [5, 5], [6, 5], [7, 5], [8, 5], [8, 6], [8, 7], [8, 8], [8, 9], [10, 10], [11, 10], [12, 10]];
  async function runPathfind() {
    try {
      const d = await apiPost("/api/algo/pathfind", { size: 16, walls: pfWalls, start: [1, 1], goal: [14, 14], algorithm: $("pf-algo").value });
      renderStats($("pf-stats"), [["Algorithm", d.algorithm.split(" ")[0]], ["Path Steps", d.path_length], ["Explored", d.nodes_explored]]);
      BioViz.renderGridPathfinding($("pf-viz"), 16, pfWalls, [1, 1], [14, 14], d.visited_order, d.path, (r, c) => {
        const idx = pfWalls.findIndex((w) => w[0] === r && w[1] === c);
        if (idx >= 0) pfWalls.splice(idx, 1); else pfWalls.push([r, c]);
        runPathfind();
      });
    } catch (e) { showErr(e.message); }
  }
  $("btn-pf-run").addEventListener("click", runPathfind);
  $("btn-pf-clear").addEventListener("click", () => { pfWalls = []; runPathfind(); });

  // 14. POPGEN & CHEM
  $("btn-popgen").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/popgen/sim", { obs_aa: parseInt($("pop-aa").value, 10), obs_ab: parseInt($("pop-ab").value, 10), obs_bb: parseInt($("pop-bb").value, 10), pop_size: parseInt($("pop-n").value, 10), generations: parseInt($("pop-gen").value, 10), init_p: parseFloat($("pop-p").value) });
      $("pop-out").innerHTML = renderTable(["HWE Metric", "Value"], [
        ["Allele Frequencies", `p = ${d.hwe.allele_p}, q = ${d.hwe.allele_q}`],
        ["Expected (AA / AB / BB)", `${d.hwe.expected.AA} / ${d.hwe.expected.AB} / ${d.hwe.expected.BB}`],
        ["Chi-Square", `${d.hwe.chi_square} <span class="badge ${d.hwe.in_equilibrium_p05 ? "badge-ok" : "badge-warn"}">${d.hwe.in_equilibrium_p05 ? "In Equilibrium" : "Deviates p<0.05"}</span>`],
      ]);
      BioViz.renderLineChart($("pop-viz"), d.wright_fisher.trajectories.map((tr, i) => ({ label: `Rep ${i + 1}`, points: tr.map((v, g) => [g, v]) })), { minY: 0, maxY: 1, xLabel: "Generation" });
    } catch (e) { showErr(e.message); }
  });
  $("btn-pop-hwe-preset").addEventListener("click", () => {
    $("pop-aa").value = "25"; $("pop-ab").value = "50"; $("pop-bb").value = "25"; $("pop-n").value = "150"; $("pop-gen").value = "60"; $("pop-p").value = "0.5";
  });
  $("btn-pop-bottleneck").addEventListener("click", () => {
    $("pop-aa").value = "10"; $("pop-ab").value = "4"; $("pop-bb").value = "16"; $("pop-n").value = "15"; $("pop-gen").value = "80"; $("pop-p").value = "0.4";
  });
  $("btn-chem-caf").addEventListener("click", () => { $("chem-smiles").value = "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"; });
  $("btn-chem-ibu").addEventListener("click", () => { $("chem-smiles").value = "CC(C)CC1=CC=C(C=C1)C(C)C(=O)O"; });
  $("btn-chem-pen").addEventListener("click", () => { $("chem-smiles").value = "CC1(C(N2C(S1)C(C2=O)NC(=O)CC3=CC=CC=C3)C(=O)O)C"; });
  $("btn-chem").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/chem/smiles", { smiles: $("chem-smiles").value });
      renderStats($("chem-stats"), [["Formula", d.formula], ["Mw", `${d.molecular_weight} Da`], ["Lipinski Ro5", d.lipinski_pass ? "PASS" : "FAIL"]]);
      $("chem-out").innerHTML = renderTable(["Descriptor", "Value"], [
        ["Heavy / Aromatic Atoms", `${d.heavy_atoms} / ${d.aromatic_atoms}`],
        ["H-Bond Donors / Acceptors", `${d.hbd_estimated} / ${d.hba}`],
        ["Estimated TPSA", `${d.tpsa_estimated} Å²`],
        ["Estimated LogP", d.logp_estimated],
        ["Lipinski Violations", `<span class="badge ${d.lipinski_pass ? "badge-ok" : "badge-bad"}">${d.lipinski_violations} (${d.lipinski_pass ? "PASS" : "FAIL"})</span>`],
      ]);
    } catch (e) { showErr(e.message); }
  });

  // 15. DOCS & COOKBOOK
  const DOC_GUIDES = [
    {
      title: "Needleman-Wunsch, Smith-Waterman & Levenshtein",
      tags: "dp alignment bio word diff edit distance",
      formula: "DP[i][j] = max(DP[i-1][j-1]+s, DP[i-1][j]+g, DP[i][j-1]+g)",
      ref: "Needleman & Wunsch (1970); Smith & Waterman (1981)",
      summary: "Dynamic programming fills an (n+1)x(m+1) table where each cell picks max(Diag+sub, Up+gap, Left+gap). Click any cell to inspect exact arithmetic.",
      bioAction: () => { switchModule("mod-align"); $("aln-mode-bio").click(); $("btn-nw").click(); },
      sandboxLabel: "Word-Level Text Diff",
      sandboxAction: () => { switchModule("mod-align"); $("btn-aln-word-preset").click(); $("btn-nw").click(); },
    },
    {
      title: "Hidden Markov Models (Viterbi, Forward-Backward, Baum-Welch)",
      tags: "hmm viterbi posterior baum-welch casino weather finance by hand",
      formula: "α_t(i) = [Σ_j α_{t-1}(j)·A(j,i)]·B(i,o_t)  |  γ_t(i) = α_t(i)·β_t(i) / P(O)",
      ref: "Rabiner (1989); PLOS Comp. Biol. HMMTeacher (2022)",
      summary: "Infers hidden states from noisy observations via Viterbi (argmax path) and Forward-Backward (state posteriors), plus an interactive By-Hand Arithmetic & Trellis workbench.",
      bioAction: () => { switchModule("mod-hmm"); $("hmm-preset").value = "cpg_island"; $("hmm-preset").dispatchEvent(new Event("change")); setTimeout(() => $("btn-hmm-decode").click(), 120); },
      sandboxLabel: "Dishonest Casino Die",
      sandboxAction: () => { switchModule("mod-hmm"); $("hmm-preset").value = "dishonest_casino"; $("hmm-preset").dispatchEvent(new Event("change")); setTimeout(() => $("btn-hmm-decode").click(), 120); },
    },
    {
      title: "Gibbs Sampling & EM Motif Discovery",
      tags: "gibbs motif pwm logo sequence step log-odds derivation",
      formula: "R(w) = Π Q_j(w_j) / P_bg(w_j)   |   L = Σ log₂ R(w_i)",
      ref: "Lawrence et al. (1993); Rouchka (2008); Bailey & Elkan (1994)",
      summary: "Holds out one sequence, builds a Laplace-smoothed PWM with background odds, samples with patience early-stopping / β-annealing, and dumps the full Step-1 arithmetic derivation.",
      bioAction: () => { switchModule("mod-motif"); $("btn-motif-lecture").click(); $("btn-motif").click(); },
      sandboxLabel: "Noisy Log Pattern",
      sandboxAction: () => { switchModule("mod-motif"); $("motif-mode-text").click(); $("btn-motif").click(); },
    },
    {
      title: "Monte Carlo Suite: 3D REMC, Tau-Leaping & Classical MC",
      tags: "monte carlo remc sasa tau leaping telegraph antithetic diffusion permutation",
      formula: "P_swap = min(1, e^((βᵢ−βⱼ)(Eᵢ−Eⱼ)))  |  MSD = 2dDt  |  R̂ < 1.05",
      ref: "Metropolis et al. (1953); Gillespie (1977); Shrake & Rupley (1973); Gelman & Rubin (1992)",
      summary: "2D Lattice & 3D Off-Lattice REMC (with Rodrigues pivots, C_v, Volume & SASA), Telegraph Tau-Leaping vs SSA, Antithetic Integration, Brownian MSD, Permutation tests & R-hat/ESS.",
      bioAction: () => { switchModule("mod-mc"); $("mc-hp-mode").value = "offlattice_3d_remc"; $("btn-mc-fold").click(); },
      sandboxLabel: "Antithetic Integration",
      sandboxAction: () => { switchModule("mod-mc"); document.querySelector('#mod-mc .subtab[data-tab="mc-pi"]').click(); $("mc-app-mode").value = "integration"; $("btn-pi-run").click(); },
    },
    {
      title: "AlphaFold 3, Variant DMS & Inverse Folding",
      tags: "alphafold iptm ptm plddt pae dms design md",
      formula: "pTM = max_i (1/L) Σ_j [1 + (d_ij / d₀)²]⁻¹",
      ref: "Jumper et al. (2021); Abramson et al. (2024)",
      summary: "Evaluates pLDDT, pTM, multi-chain ipTM interfaces, 20xL saturation mutagenesis pathogenicity, ProteinMPNN-style inverse folding, and Verlet MD.",
      bioAction: () => { switchModule("mod-alphafold"); $("btn-af-fold").click(); },
      sandboxLabel: "Inverse Folding Design",
      sandboxAction: () => { switchModule("mod-alphafold"); document.querySelector('#mod-alphafold .subtab[data-tab="af3-design-tab"]').click(); $("btn-inv-run").click(); },
    },
    {
      title: "ChimeraX 3D Studio, MatchMaker & Docking",
      tags: "chimerax 3d pdb rmsd kabsch kvfinder pocket docking",
      formula: "RMSD = √[(1/N) Σ ||R·xᵢ + t − yᵢ||²]",
      ref: "Pettersen et al. (2021); Kabsch (1976)",
      summary: "WebGL 3Dmol viewport + ChimeraX CLI, Kabsch quaternion RMSD/TM-score structural alignment, KVFinder 3D cavity detection, and ligand affinity scoring.",
      bioAction: () => { switchModule("mod-chimerax"); loadSampleStructure("1UBQ_AF"); },
      sandboxLabel: "Kabsch 3D MatchMaker",
      sandboxAction: () => { switchModule("mod-chimerax"); document.querySelector('#mod-chimerax .subtab[data-tab="cx-matchmaker-tab"]').click(); $("btn-mm-run").click(); },
    },
    {
      title: "NGS Variant Calling, GWAS & ChIP-seq",
      tags: "ngs vcf pileup gwas manhattan qq chipseq peak",
      formula: "VAF = alt / depth  |  λ_GC = median(χ²) / 0.4549",
      ref: "Danecek et al. (2011); Zhang et al. (2008)",
      summary: "Calls SNPs with VAF & Phred quality in VCFv4.2 format, computes multi-chromosome GWAS Manhattan & Q-Q plots, and calls MACS-style ChIP-seq peaks.",
      bioAction: () => { switchModule("mod-ngs"); $("btn-ngs-vcf").click(); },
      sandboxLabel: "GWAS Manhattan Plot",
      sandboxAction: () => { switchModule("mod-ngs"); document.querySelector('#mod-ngs .subtab[data-tab="ngs-gwas-tab"]').click(); $("btn-gwas-run").click(); },
    },
    {
      title: "Systems Biology (FBA) & RK4 Dynamical Systems",
      tags: "fba metabolism glycolysis ode rk4 repressilator lotka volterra",
      formula: "max cᵀv  s.t.  S·v = 0,  l ≤ v ≤ u",
      ref: "Orth, Thiele & Palsson (2010); Elowitz & Leibler (2000)",
      summary: "Solves steady-state metabolic flux balance (S*v=0) under glucose/oxygen bounds and integrates coupled ODEs with RK4 (Repressilator, Kinetics, Predator-Prey).",
      bioAction: () => { switchModule("mod-systems"); $("btn-fba-run").click(); },
      sandboxLabel: "Lotka-Volterra ODE",
      sandboxAction: () => { switchModule("mod-systems"); document.querySelector('#mod-systems .subtab[data-tab="sys-ode-tab"]').click(); $("ode-model").value = "lotka_volterra"; $("btn-ode-run").click(); },
    },
    {
      title: "scRNA-seq PCA, Aho-Corasick & A* Pathfinding",
      tags: "pca clustering volcano aho corasick astar dijkstra bwt debruijn",
      formula: "f(n) = g(n) + h(n)  |  O(n + z) Trie Automaton",
      ref: "Aho & Corasick (1975); Hart, Nilsson & Raphael (1968)",
      summary: "Exact covariance PCA + k-Means on scRNA-seq or Iris CSVs, Volcano DE plots, O(n+z) Aho-Corasick multi-pattern automata, and A* vs Dijkstra mazes.",
      bioAction: () => { switchModule("mod-genomics"); document.querySelector('#mod-genomics .subtab[data-tab="gen-pca"]').click(); $("btn-pca-run").click(); },
      sandboxLabel: "A* Pathfinding Grid",
      sandboxAction: () => { switchModule("mod-algolab"); document.querySelector('#mod-algolab .subtab[data-tab="algo-pf-tab"]').click(); runPathfind(); },
    },
    {
      title: "Burrows-Wheeler Transform, Inverse BWT & FM-Index",
      tags: "bwt ibwt lf-mapping fm-index rle suffix array occ c-table banana dna",
      formula: "LF[i] = C[L[i]] + rank₀(L[i])   |   [s', e') = [C[c]+Occ(c,s−1), C[c]+Occ(c,e))",
      ref: "Burrows & Wheeler (1994); Ferragina & Manzini (2000); Li & Durbin (2009)",
      summary: "Sentinel-sorted cyclic rotations, C-table, O(N) LF-Mapping backward reconstruction, Occ checkpoints, RLE compression stats, and 6 benchmark round-trip checks.",
      bioAction: () => { switchModule("mod-rna-asm"); document.querySelector('#mod-rna-asm .subtab[data-tab="asm-bwt-tab"]').click(); $("btn-bwt-bench").click(); },
      sandboxLabel: "Inverse BWT Decode",
      sandboxAction: () => { switchModule("mod-rna-asm"); document.querySelector('#mod-rna-asm .subtab[data-tab="asm-bwt-tab"]').click(); $("btn-bwt-decode").click(); },
    },
    {
      title: "Bayesian K2P Phylogenetic MCMC & Convergence",
      tags: "phylo nj upgma dnds kimura k2p bayesian mcmc rhat ess hpd acf",
      formula: "d_JC = −¾ ln(1 − ⁴⁄₃ p)  |  log-scale θ* = θe^ε  |  R̂ < 1.05",
      ref: "Saitou & Nei (1987); Kimura (1980); Gelman & Rubin (1992)",
      summary: "NJ/UPGMA trees, Nei-Gojobori dN/dS, and 4-chain Bayesian K2P MCMC estimating joint posterior (d, κ) with Split R-hat, Geyer ESS, 95% HPD & ACF decay.",
      bioAction: () => { switchModule("mod-phylo"); document.querySelector('#mod-phylo .subtab[data-tab="phylo-k2p-tab"]').click(); $("btn-k2p-mcmc").click(); },
      sandboxLabel: "Language Cognate NJ",
      sandboxAction: () => { switchModule("mod-phylo"); document.querySelector('#mod-phylo .subtab[data-tab="phylo-tree-tab"]').click(); $("btn-phylo-lang").click(); $("btn-phylo").click(); },
    },
  ];

  function renderDocs(filter = "") {
    const q = filter.trim().toLowerCase();
    const list = DOC_GUIDES.filter((g) => !q || g.title.toLowerCase().includes(q) || g.tags.includes(q) || g.summary.toLowerCase().includes(q));
    const wrap = $("docs-cards");
    wrap.innerHTML = "";
    list.forEach((g) => {
      const card = document.createElement("div");
      card.className = "card";
      card.innerHTML = `
        <div class="card-title" style="margin-bottom:8px">${esc(g.title)}</div>
        <div style="color:var(--ink-soft);font-size:13.5px;margin-bottom:10px;line-height:1.5">${esc(g.summary)}</div>
        <div style="font-family:var(--mono);font-size:12px;background:var(--paper);border:1px solid var(--line);border-radius:6px;padding:7px 10px;margin-bottom:8px;color:var(--teal-deep)">${esc(g.formula)}</div>
        <div style="font-size:12px;color:var(--muted);margin-bottom:12px"><b>Ref:</b> ${esc(g.ref)}</div>
        <div class="btn-row"><button class="btn btn-sm doc-bio">Run Bio Example</button><button class="btn btn-secondary btn-sm doc-sbx">${esc(g.sandboxLabel)}</button></div>`;
      card.querySelector(".doc-bio").addEventListener("click", g.bioAction);
      card.querySelector(".doc-sbx").addEventListener("click", g.sandboxAction);
      wrap.appendChild(card);
    });
  }
  $("docs-search").addEventListener("input", (e) => renderDocs(e.target.value));

  window.addEventListener("DOMContentLoaded", () => {
    const savedTheme = localStorage.getItem("helixforge-theme") || "light";
    applyTheme(savedTheme);
    if (localStorage.getItem("helixforge-sidebar-collapsed") === "1" && window.innerWidth > 900) {
      setSidebarCollapsed(true);
    }
    renderModuleIntros();
    renderModalsContent();
    initViewer();
    renderDocs();
    if (window.HelixForgeLocalEngine) {
      window.HelixForgeLocalEngine.handle("/api/health", {}).then((d) => {
        $("server-status").innerHTML = `<span class="status-dot"></span>${d.modules.length} Modules (Standalone)`;
      });
    } else {
      fetch("/api/health").then((r) => r.json()).then((j) => {
        if (j.ok) $("server-status").innerHTML = `<span class="status-dot"></span>${j.data.modules.length} Modules`;
      }).catch(() => { $("server-status").innerHTML = `<span class="status-dot" style="background:var(--bad)"></span>Offline`; });
    }
  });
})();

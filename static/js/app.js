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
    "mod-docs": ["Docs & Cookbook", "Algorithm Reference, Equations & 1-Click Worked Examples"],
  };

  const MOD_GUIDES = {
    "mod-align": {
      eyebrow: "Sequences & Dynamic Programming",
      title: "Alignment & Dynamic Programming",
      desc: "Compare biological sequences or general text token-by-token using Needleman-Wunsch, Gotoh affine gaps, Smith-Waterman local alignment, Levenshtein edit distance, dot plots, and progressive MSA.",
      howItWorks: "Fills an (n+1) × (m+1) matrix DP[i][j] representing the optimal alignment of prefixes A[1..i] and B[1..j]. Gotoh affine gap mode maintains three state tables (M, X, Y) to charge separate gap-open and gap-extend penalties.",
      formula: "DP[i][j] = max( DP[i-1][j-1] + s(Aᵢ, Bⱼ),  DP[i-1][j] + g,  DP[i][j-1] + g )   [floored at 0 for Smith-Waterman]",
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
      howItWorks: "Gibbs sampling iteratively masks one held-out sequence, builds a Position Weight Matrix (PWM) from the remaining N−1 windows, scores all candidate windows by likelihood ratio against background frequencies, and samples a new offset probabilistically.",
      formula: "IC_pos = log₂(|Σ|) − (−Σ_c f_c log₂ f_c) bits       Weight(w) = Π_{j=1..W} P_motif(w_j) / P_bg(w_j)",
      help: [
        "Toggle between 'Bio Regulatory Motifs' (DNA TATA-box example) and 'Noisy Text / Logs' to extract fuzzy text signatures.",
        "After running Gibbs Sampling, drag the Step slider to inspect the held-out sequence and sampled window at each iteration.",
      ],
      refs: [
        { cite: "Lawrence, C. E. et al. (1993). Detecting subtle sequence signals: a Gibbs sampling strategy for multiple alignment. Science, 262(5131), 208–214.", doi: "https://doi.org/10.1126/science.8211139" },
        { cite: "Bailey, T. L. & Elkan, C. (1994). Fitting a mixture model by expectation maximization to discover motifs in biopolymers (MEME). Proc. ISMB, 2, 28–36.", doi: "https://pubmed.ncbi.nlm.nih.gov/7584402/" },
      ],
    },
    "mod-mc": {
      eyebrow: "Stochastic Simulation & Physics",
      title: "Monte Carlo, Simulated Annealing & MCMC",
      desc: "Simulate 2D HP lattice protein folding, exact continuous-time Gillespie reaction networks, 2-opt Traveling Salesperson annealing, 2D Ising phase transitions, Monte Carlo π, and 2D Metropolis-Hastings.",
      howItWorks: "Metropolis-Hastings accepts energy-lowering moves unconditionally and uphill moves ΔE > 0 with Boltzmann probability exp(−ΔE / T). Gillespie SSA samples exact reaction waiting times τ ~ Exp(Σ a_j) without time-step discretization.",
      formula: "P_accept = min(1, exp(−ΔE / T))       τ = (1 / Σ a_j) · ln(1 / r₁)",
      help: [
        "In TSP Annealing, click anywhere on the 2D city canvas after solving to add custom cities, then re-run.",
        "In 2D Ising, compare T < 2.269 (ordered ferromagnetic domains) vs T > 2.269 (thermal disorder).",
      ],
      refs: [
        { cite: "Metropolis, N., Rosenbluth, A. W., Rosenbluth, M. N., Teller, A. H., & Teller, E. (1953). Equation of state calculations by fast computing machines. J. Chem. Phys., 21(6), 1087–1092.", doi: "https://doi.org/10.1063/1.1699114" },
        { cite: "Gillespie, D. T. (1977). Exact stochastic simulation of coupled chemical reactions. J. Phys. Chem., 81(25), 2340–2361.", doi: "https://doi.org/10.1021/j100540a008" },
        { cite: "Lau, K. F. & Dill, K. A. (1989). A lattice statistical mechanics model of the conformational and sequence spaces of proteins (HP model). Macromolecules, 22(10), 3986–3997.", doi: "https://doi.org/10.1021/ma00200a030" },
      ],
    },
    "mod-alphafold": {
      eyebrow: "Structural Prediction & Protein Design",
      title: "AlphaFold 3 Metrics, DMS, Inverse Folding & MD",
      desc: "Predict 3D backbones and pLDDT/pTM/ipTM/PAE confidence, fetch live AlphaFold DB entries, run 20×L deep mutational scans, design sequences for target secondary structures, and integrate polymer Verlet MD.",
      howItWorks: "Computes per-residue pLDDT confidence, TM-score approximations (pTM, interface ipTM), and clickable PAE matrices. DMS evaluates 20×L substitutions combining BLOSUM62, secondary-structure disruption, and hydropathy shifts.",
      formula: "pTM = max_i (1/L) Σ_j 1 / (1 + (E[d_ij] / d₀(L))²)       v(t+Δt) = v(t) + ½[a(t)+a(t+Δt)]Δt",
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
      desc: "Reconstruct UPGMA or Neighbor-Joining trees with Jukes-Cantor, Kimura 2-Parameter, or p-distance corrections (including a language cognate preset), and measure coding selection pressure.",
      howItWorks: "Computes corrected pairwise evolutionary distances, clusters taxa iteratively into a Newick tree, and partitions coding sequence substitutions into synonymous (dS) vs non-synonymous (dN) rates to classify purifying (<0.8), neutral, or positive (>1.2) selection.",
      formula: "d_JC = −¾ ln(1 − ⁴⁄₃ p)       ω = dN / dS",
      help: [
        "Click 'Language Cognates' to test Neighbor-Joining on Indo-European word cognates instead of DNA.",
        "Make sure CDS 1 and CDS 2 in Nei-Gojobori dN/dS are aligned coding sequences in reading frame.",
      ],
      refs: [
        { cite: "Saitou, N. & Nei, M. (1987). The neighbor-joining method: a new method for reconstructing phylogenetic trees. Mol. Biol. Evol., 4(4), 406–425.", doi: "https://doi.org/10.1093/oxfordjournals.molbev.a040454" },
        { cite: "Nei, M. & Gojobori, T. (1986). Simple methods for estimating the numbers of synonymous and nonsynonymous nucleotide substitutions. Mol. Biol. Evol., 3(5), 418–426.", doi: "https://doi.org/10.1093/oxfordjournals.molbev.a040410" },
      ],
    },
    "mod-rna-asm": {
      eyebrow: "Structure, Graphs & String Indexing",
      title: "RNA MFE Folding, De Bruijn Assembly & BWT",
      desc: "Predict minimum free energy RNA secondary structure arcs, assemble overlapping k-mer reads into Eulerian unitigs, and inspect Burrows-Wheeler cyclic rotations with FM-Index backward search.",
      howItWorks: "RNA folding solves dynamic programming over interval [i, j] maximizing Watson-Crick & wobble base-pair stacking stability. De Bruijn assembly builds a directed graph of (k−1)-mers and extracts non-branching unitig contigs. BWT permutes the reference into sortable cyclic shifts for O(|P|) backward search.",
      formula: "E(i,j) = min( E(i+1,j), E(i,j−1), E(i+1,j−1)+ε(i,j), min_k[E(i,k)+E(k+1,j)] )",
      help: [
        "In De Bruijn Assembler, click 'Phrase Preset' and set Mode = Text to see Eulerian assembly reconstruct English prose.",
        "In BWT & FM-Index, strings ≤ 29 characters display the complete sorted cyclic rotation matrix (F | ... | L=BWT).",
      ],
      refs: [
        { cite: "Zuker, M. & Stiegler, P. (1981). Optimal computer folding of large RNA sequences using thermodynamics and auxiliary information. Nucleic Acids Res., 9(1), 133–148.", doi: "https://doi.org/10.1093/nar/9.1.133" },
        { cite: "Pevzner, P. A., Tang, H., & Waterman, M. S. (2001). An Eulerian path approach to DNA fragment assembly. PNAS, 98(17), 9748–9753.", doi: "https://doi.org/10.1073/pnas.171285098" },
        { cite: "Ferragina, P. & Manzini, G. (2000). Opportunistic data structures with applications (FM-Index). Proc. FOCS, 390–398.", doi: "https://doi.org/10.1109/SFCS.2000.892127" },
      ],
    },
    "mod-algolab": {
      eyebrow: "Computer Science & Graph Foundations",
      title: "Aho-Corasick Automaton & A* Pathfinding",
      desc: "Match dictionaries of DNA adapters or security log keywords in linear O(n + z) time using BFS failure links, and interactively compare A* vs Dijkstra exploration on obstacle grids.",
      howItWorks: "Aho-Corasick constructs a keyword trie augmented with suffix failure links via breadth-first search so a single scan finds all overlapping occurrences. A* orders its priority queue by f(n) = g(n) + h(n) with admissible Manhattan heuristic h(n).",
      formula: "f(n) = g(n) + |x_n − x_goal| + |y_n − y_goal|       Time(AC) = O(n + Σ|Pᵢ| + z)",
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
    if (modId === "mod-chimerax" && viewer3d && !viewer3d.structure) {
      loadSampleStructure("1UBQ_AF");
    }
  }

  // Theme Switcher (Editorial Light / Studio Dark)
  function applyTheme(theme) {
    document.documentElement.setAttribute("data-theme", theme);
    $("theme-label").textContent = theme === "light" ? "Dark" : "Paper";
    localStorage.setItem("helixforge-theme", theme);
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
      $("sidebar").classList.toggle("mobile-open");
    } else {
      const shell = $("app-shell");
      setSidebarCollapsed(!shell.classList.contains("sidebar-collapsed"));
    }
  }
  if ($("btn-sidebar-toggle")) {
    $("btn-sidebar-toggle").addEventListener("click", toggleSidebar);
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
  function renderCmdList(q) {
    const query = q.trim().toLowerCase();
    const list = $("cmd-list");
    list.innerHTML = "";
    Object.entries(MOD_META).forEach(([id, [title, sub]]) => {
      if (query && !title.toLowerCase().includes(query) && !sub.toLowerCase().includes(query)) return;
      const btn = document.createElement("button");
      btn.className = "cmd-item";
      btn.innerHTML = `<span><b>${esc(title)}</b></span><span class="cmd-item-sub">${esc(sub.slice(0, 48))}</span>`;
      btn.addEventListener("click", () => { switchModule(id); closeCmdPalette(); });
      list.appendChild(btn);
    });
  }
  $("btn-open-cmd").addEventListener("click", openCmdPalette);
  $("cmd-backdrop").addEventListener("click", (e) => { if (e.target === $("cmd-backdrop")) closeCmdPalette(); });
  $("cmd-input").addEventListener("input", (e) => renderCmdList(e.target.value));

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
    if (!hmmPresetsCache) hmmPresetsCache = (await (await fetch("/api/samples")).json()).data.hmm_presets;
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

  $("btn-motif").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/motif", { sequences: $("motif-seqs").value, method: $("motif-method").value, width: parseInt($("motif-width").value, 10), iterations: parseInt($("motif-iter").value, 10), raw_text: motifRawText });
      renderStats($("motif-stats"), [["Consensus", d.consensus], ["Info Content", `${d.total_information_bits} bits`], ["Method", d.algorithm.split(" ")[0]]]);
      BioViz.renderSequenceLogo($("motif-logo-viz"), d.logo);
      $("motif-sites").innerHTML = renderTable(["Seq", "Span", "Motif Site", "LLR (bits)"], d.sites.map((s) => [`#${s.sequence_index}`, `${s.start}..${s.end}`, `<span style="font-family:var(--font-mono);font-weight:700">${esc(s.site)}</span>`, s.llr_bits]));
      BioViz.renderLineChart($("motif-conv-viz"), [{ label: "Information Content (bits)", color: "#7D5BA6", points: d.ic_history.map((v, i) => [i + 1, v]) }], { xLabel: "Sample Step" });
      if (d.step_trace && d.step_trace.length) {
        lastGibbsSteps = d.step_trace; $("gibbs-step-controls").style.display = "flex";
        $("gibbs-step-slider").max = String(lastGibbsSteps.length - 1); $("gibbs-step-slider").value = "0"; renderGibbsStep(0);
      } else { $("gibbs-step-controls").style.display = "none"; }
    } catch (e) { showErr(e.message); }
  });

  // 5. MONTE CARLO & SANDBOX
  $("btn-mc-fold").addEventListener("click", async () => {
    try {
      const [ts, te] = $("mc-hp-temps").value.split(",").map((x) => parseFloat(x.trim()));
      const d = await apiPost("/api/mc/fold", { sequence: $("mc-hp-seq").value, steps: parseInt($("mc-hp-steps").value, 10), temp_start: ts || 2.5, temp_end: te || 0.2 });
      renderStats($("mc-hp-stats"), [["Best Energy", d.best_energy], ["H-H Contacts", d.hh_contacts], ["Accept Rate", `${(d.acceptance_rate * 100).toFixed(1)}%`]]);
      BioViz.renderLatticeFold($("mc-hp-viz"), d);
      BioViz.renderLineChart($("mc-hp-trace"), [
        { label: "Current E", color: "#2A6F6F", points: d.energy_trace.map((p) => [p.step, p.energy]) },
        { label: "Best E", color: "#C1652F", points: d.energy_trace.map((p) => [p.step, p.best_energy]) },
      ], { xLabel: "MC Step" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-mc-ssa").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/mc/gillespie", { model: $("mc-ssa-model").value, t_max: parseFloat($("mc-ssa-tmax").value || "50") });
      BioViz.renderLineChart($("mc-ssa-viz"), d.species.map((sp) => ({ label: sp, points: d.trajectory.map((pt) => [pt.t, pt[sp]]) })), { xLabel: `Time (Events: ${d.total_events})`, height: 270 });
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
      const d = await apiPost("/api/mc/pi", { samples: parseInt($("pi-samples").value, 10) });
      renderStats($("pi-stats"), [["Pi Estimate", d.pi_estimate], ["Abs Error", d.abs_error], ["Inside / Total", `${d.inside_circle}/${d.samples}`]]);
      BioViz.renderScatterPlot($("pi-darts"), d.points.map(([x, y, hit]) => ({ x, y, color: hit ? "#2A6F6F" : "#C1652F", r: 2.2 })), { minX: -1, maxX: 1, minY: -1, maxY: 1, circleUnit: true, width: 320, height: 300 });
      BioViz.renderLineChart($("pi-trace"), [{ label: "Pi Estimate", color: "#7D5BA6", points: d.trace.map((t) => [t.n, t.pi_est]) }], { minY: 2.6, maxY: 3.6, refY: 3.14159, xLabel: "Samples (N)" });
    } catch (e) { showErr(e.message); }
  });

  $("btn-mcmc2d-run").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/mc/mcmc2d", { target: $("mcmc2d-target").value, step_size: parseFloat($("mcmc2d-step").value), steps: parseInt($("mcmc2d-n").value, 10) });
      renderStats($("mcmc2d-stats"), [["Target", d.target], ["Accept Rate", `${(d.acceptance_rate * 100).toFixed(1)}%`], ["Samples", d.samples.length]]);
      BioViz.renderScatterPlot($("mcmc2d-viz"), [
        ...d.rejected.map(([x, y]) => ({ x, y, color: "#8B8D89", r: 1.8, opacity: 0.4 })),
        ...d.samples.map(([x, y]) => ({ x, y, color: "#2A6F6F", r: 2.5, opacity: 0.85 })),
      ], { xLabel: "x", yLabel: "y", height: 310 });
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
      BioViz.renderLineChart($("ode-viz"), d.species.map((sp) => ({ label: sp, points: d.trajectory.map((pt) => [pt.t, pt[sp]]) })), { xLabel: "Time t", height: 270 });
      $("ode-out").textContent = `RK4 Parameters: ${JSON.stringify(d.extra)}`;
    } catch (e) { showErr(e.message); }
  });

  // 11. PHYLO
  $("btn-phylo-lang").addEventListener("click", () => {
    $("phylo-seqs").value = ">English\nFATHERMOTHERWATERONE\n>German\nVATTERMOTHERWASSERONE\n>Latin\nPATER_MATER_AQUA_UNUS\n>Spanish\nPADRE_MADRE_AGUA_UNO_\n>French\nPERE__MERE__EAU__UN__";
    $("phylo-model").value = "p_distance";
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

  // 12. RNA, DE BRUIJN, BWT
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
  $("btn-bwt").addEventListener("click", async () => {
    try {
      const d = await apiPost("/api/assembly/bwt", { text: $("bwt-text").value, pattern: $("bwt-pat").value, raw_text: $("bwt-raw").value === "true" });
      $("bwt-out").textContent = `BWT(L): ${d.bwt} (Runs: ${d.bwt_runs} vs Len: ${d.text_length})\nFirst(F): ${d.first_column}\nMatches: ${d.match_count} @ [${d.match_positions_1based.join(", ")}]\n\nBackward Search:\n` +
        d.fm_steps.map((s) => `char='${s.char}' -> [${s.top}, ${s.bottom}) (count=${s.range_size})`).join("\n");
      $("bwt-mat-out").textContent = d.bwt_matrix
        ? d.bwt_matrix.map((row, idx) => `${String(idx).padStart(2)} [SA=${String(d.suffix_array[idx]).padStart(2)}]  ${row[0]} | ${row.slice(1, -1)} | ${row[row.length - 1]}`).join("\n")
        : "Rotation matrix shown for strings <= 29 chars.";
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
  $("btn-chem-caf").addEventListener("click", () => { $("chem-smiles").value = "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"; });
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
      tags: "gibbs motif pwm logo sequence step",
      formula: "Weight(w) = Π P_motif(w_j) / P_bg(w_j)",
      ref: "Lawrence et al. (1993); Bailey & Elkan (1994)",
      summary: "Iteratively holds out one sequence, builds a (N-1) PWM + background ratio, and samples a new motif window. Scrub the Step slider to inspect each draw.",
      bioAction: () => { switchModule("mod-motif"); $("motif-mode-bio").click(); $("btn-motif").click(); },
      sandboxLabel: "Noisy Log Pattern",
      sandboxAction: () => { switchModule("mod-motif"); $("motif-mode-text").click(); $("btn-motif").click(); },
    },
    {
      title: "Monte Carlo, Simulated Annealing & MCMC",
      tags: "monte carlo tsp ising pi mcmc folding gillespie",
      formula: "P_accept = min(1, exp(−ΔE / T))",
      ref: "Metropolis et al. (1953); Gillespie (1977)",
      summary: "Metropolis-Hastings accepts uphill moves with probability exp(-dE/T). Covers HP protein folding, Gillespie SSA, TSP 2-opt, 2D Ising (Tc=2.269), and Pi.",
      bioAction: () => { switchModule("mod-mc"); $("btn-mc-fold").click(); },
      sandboxLabel: "TSP Annealing",
      sandboxAction: () => { switchModule("mod-mc"); document.querySelector('#mod-mc .subtab[data-tab="mc-tsp"]').click(); $("btn-tsp-run").click(); },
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
    fetch("/api/health").then((r) => r.json()).then((j) => {
      if (j.ok) $("server-status").innerHTML = `<span class="status-dot"></span>${j.data.modules.length} Modules`;
    }).catch(() => { $("server-status").innerHTML = `<span class="status-dot" style="background:var(--bad)"></span>Offline`; });
  });
})();

# Lab 4 — Omics, Phylogenetics & Systems Biology

**Course:** HelixForge `v1.2` · **Track 4** · **Estimated time:** 120 minutes
**Live Demo:** <https://alphalite07.github.io/Helixforge/>

## Learning objectives

- Interpret PCA projections and cluster profiles for single-cell data.
- Read a volcano plot with Benjamini–Hochberg FDR control.
- Compute variant allele frequency and genotype quality from a pileup.
- Diagnose genomic inflation with λ_GC.
- Classify selection from dN/dS and compare UPGMA with neighbor joining.
- Solve a small flux balance problem and read a phase plane.

## Setup

scRNA-seq PCA demo:

<https://alphalite07.github.io/Helixforge/#m=mod-genomics&tab=gen-pca&pca-preset=scrna_pbmc&pca-k=4>

GWAS demo:

<https://alphalite07.github.io/Helixforge/#m=mod-ngs&tab=ngs-gwas-tab&gwas-n=360>

Phylogenetics demo:

<https://alphalite07.github.io/Helixforge/#m=mod-phylo&tab=phylo-tree-tab&phylo-method=nj&phylo-model=jukes_cantor>

Systems biology phase-plane demo:

<https://alphalite07.github.io/Helixforge/#m=mod-systems&tab=sys-ode-tab&ode-model=genetic_toggle_switch&ode-tmax=40>

---

## Tasks

### Task 1 — PCA and clustering
1. Run PCA + k-Means with k = 4 on the PBMC dataset.
2. Record the variance explained by PC1 and PC2.
3. Change k to 2 and to 6 and compare the cluster profiles.

Answer: how do you decide whether k = 4 is reasonable? Use the marker profiles as evidence.

### Task 2 — Volcano plot
1. Open **Volcano DE** and run the tumor vs control comparison.
2. Record the number of up-regulated and down-regulated genes at FDR < 0.05 and |log2FC| > 1.
3. Pick the top gene and its pathway.

Answer: explain why raw p-values alone would over-call genes in a genome-wide test.

### Task 3 — Variant calling
1. Open **NGS Variants, GWAS & ChIP-seq** and load the BRCA1 exon preset.
2. Run **Call Variants**.
3. Record position, VAF, genotype and quality for each call.

Answer: at what VAF would you suspect a sequencing error rather than a heterozygous variant?

### Task 4 — GWAS and inflation
1. Run GWAS with 360 SNPs.
2. Record λ_GC, the number of significant loci and the top hit.

Answer: λ_GC is close to 1.0. What would λ_GC = 1.6 suggest about the cohort?

### Task 5 — UPGMA merge (challenge)
1. Open the **Practice** panel in the phylogenetics module.
2. Use the given distance matrix: A–B 0.10, A–C 0.40, A–D 0.50, B–C 0.42, B–D 0.52, C–D 0.20.
3. Enter the first merged pair and the merge height, then grade.

Record the verdict and the arithmetic for the height.

### Task 6 — Tree building and dN/dS
1. Build a neighbor-joining tree on the default five taxa and export the Newick string.
2. Switch to UPGMA and compare the topology.
3. Run dN/dS on the purifying preset, then the positive-selection preset.

Answer: give ω for both pairs and classify the selection regime.

### Task 7 — Flux balance analysis
1. Open **Systems Bio → Metabolic Flux Balance**.
2. Solve with O₂ = 20, then with O₂ = 0.
3. Record ATP flux and ATP per glucose in both runs.

Answer: explain the Pasteur effect using the two flux distributions and the constraint S·v = 0.

### Task 8 — Phase plane
1. Open **Phase Plane, Nullclines & Bistability** with the genetic toggle switch.
2. Identify both nullclines and the fixed points.
3. Switch the system to Lotka–Volterra and describe the difference.

Answer: why is the middle fixed point of a toggle switch called a saddle?

### Task 9 — Toggle switch dynamics
1. In the ODE tab set the model to **Genetic Toggle Switch** and integrate.
2. Run again with the opposite initial condition if your build allows it, or explain the expected result.

Answer: describe hysteresis. What does it mean for a cell that must commit to one fate?

---

## Reflection questions

1. PCA is linear. Name one structure in single-cell data that PCA may fail to separate.
2. FDR control changes which genes you report. Why is that a scientific decision and not just a statistical one?
3. Neighbor joining and UPGMA disagree when rates are unequal. Which assumption does each make?
4. FBA predicts steady-state capacities. Name one question it cannot answer.

## Submission

Attach the exported lab reports for the genomics, NGS, phylogenetics and systems modules, plus your written answers and the challenge verdict from Task 5.

# Lab 2 — Hidden Markov Models, Gibbs Sampling & Monte Carlo

**Course:** HelixForge `v1.2` · **Track 2** · **Estimated time:** 120–150 minutes
**Live Demo:** <https://alphalite07.github.io/Helixforge/>

## Learning objectives

- Decode a hidden state path with Viterbi and compute posteriors with Forward–Backward.
- Explain the held-out predictive update in Gibbs motif sampling.
- Interpret information content, log-odds and Laplace pseudocounts.
- Read convergence diagnostics: R-hat, ESS and HPD.
- Compare exact stochastic simulation with tau-leaping.

## Setup

HMM demo (CpG island model, By-Hand arithmetic tab):

<https://alphalite07.github.io/Helixforge/#m=mod-hmm&tab=hmm-byhand&hmm-preset=cpg_island&hmm-seq=AATTATTATATATAAATCGCGCGCGCGCGCCGCGGCCGCGCGCGTATATAAATTATTGCGCGCGGCGCGCGC>

Gibbs motif demo:

<https://alphalite07.github.io/Helixforge/#m=mod-motif&tab=motif-pane-steps&motif-method=gibbs&motif-width=7&motif-iter=200>

Stochastic kinetics demo:

<https://alphalite07.github.io/Helixforge/#m=mod-mc&tab=mc-ssa&mc-ssa-model=telegraph_autoreg&mc-ssa-solver=compare&mc-ssa-tmax=80>

---

## Tasks

### Task 1 — Viterbi by hand
1. Open **Hidden Markov Models → Viterbi, Trellis & Posterior**.
2. Read the π, A and B matrices in the By-Hand tab.
3. For observation `GCGC`, compute δ₁ and δ₂ for both states on paper.

Answer: show your arithmetic for δ₂ and state which state wins at t = 2.

### Task 2 — Masked challenge
1. Open the **Practice** panel in the HMM module.
2. Enter the most probable state at t = 3 and the Viterbi log-probability.
3. Press **Grade my answer**.

Record: your answer, the graded result, and the true path.

### Task 3 — Forward vs Viterbi
1. Decode the CpG sequence and compare `viterbi_log_prob` with `forward_log_likelihood`.
2. Look at the posterior plot.

Answer: why is the Forward log-likelihood larger than the Viterbi log-probability?

### Task 4 — Baum–Welch
1. Open **Baum–Welch EM Training** and load the Casino Rolls preset.
2. Train with 25 iterations and describe the convergence curve.

Answer: does the log-likelihood ever decrease? What does a local maximum mean for the learned parameters?

### Task 5 — Profile HMM
1. Build a profile from the four aligned sequences and score the query.
2. Change one column in the alignment and score again.

Answer: how does one conserved column change the log-odds score?

### Task 6 — Motif discovery
1. Open the motif module and click **4-Seq Lecture Demo**, then **Discover Motif**.
2. Open the **Iteration 1 Math Proof** inner tab.
3. Read the raw count matrix, the smoothed PWM and the candidate window weights.

Answer: explain in one paragraph why sequence z is excluded from its own PWM.

### Task 7 — Planted benchmark
1. Click **Planted TATAWAWR** and run with annealing enabled.
2. Record consensus, information content and target match percentage.

Answer: what changes when you set pseudocount α from 0.5 to 2.0?

### Task 8 — Motif challenge
1. Open the **Practice** panel in the motif module.
2. Enter the consensus you expect from the lecture dataset with width 7 and α = 1.0.
3. Grade it. Report the positional match percentage.

### Task 9 — Stochastic kinetics
1. Open **Monte Carlo → Stochastic Gene Kinetics**.
2. Select the Telegraph Autoregulatory Promoter and **Compare Exact SSA vs Hybrid Tau-Leaping**.
3. Record the Fano factor for mRNA and for protein.

Answer: a Fano factor above 1 means what? Which solver is faster, and what accuracy do you trade?

### Task 10 — MCMC diagnostics
1. Open **Sandbox: 2D MCMC & Diagnostics** and run four chains on the banana target.
2. Record Split R-hat, Geyer ESS and the acceptance rate.
3. Increase step sigma until the acceptance rate drops below 0.15.

Answer: explain the tradeoff between step size, acceptance and ESS.

---

## Reflection questions

1. Viterbi gives one path. Forward–Backward gives a distribution over paths. When does the difference change a biological conclusion?
2. Why do pseudocounts matter more when the number of sequences is small?
3. MCMC diagnostics cannot prove convergence. What do they actually detect?
4. Tau-leaping approximates many reactions per step. Name a regime where it fails badly.

## Submission

Attach the exported Markdown lab report for the HMM, motif and Monte Carlo modules, with your written answers and the challenge score for Task 2.

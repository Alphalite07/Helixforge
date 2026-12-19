# HelixForge Instructor Solutions & Grading Key (`v1.2`)

This reference key accompanies the four assignable lab worksheets in [`labs/`](.) and [`COURSE_GUIDE.md`](../COURSE_GUIDE.md). Every numerical value below is automatically verified against the Python engine on every push via [`scripts/verify_labs.py`](../scripts/verify_labs.py).

---

## Lab 1 — Sequence Alignment, Search Statistics & String Indexing

| Task | Reference Output (Verified by `engine/`) | Key Concept / Grading Check |
|---|---|---|
| **Task 1** (`HEAGAWGHEE` vs `PAWHEAE`, BLOSUM62, linear gap `-5`) | `DP[3][4] = -10`, move = **`diag`** (`Diag = -8 + (-2) = -10`, `Up = -17`, `Left = -11`); Global NW final score = **`7`** | Student writes recurrence cleanly and resolves `max(diag, up, left)` without off-by-one indexing errors. |
| **Task 2** (Global NW vs Local SW) | Local SW score = **`29`**, aligned substring `AWGHE-E` / `AW-HEAE` | Smith–Waterman floors negative cells at `0` and traces back from the global matrix maximum rather than `(n, m)`. |
| **Task 3** (Affine NW, open `-5`, extend `-1`) | Affine NW score = **`14`** (vs `7` linear) | Gotoh maintains 3 state matrices `(M, X, Y)` so extending a contiguous biological indel costs less than opening multiple separate gaps. |
| **Task 4** (BLOSUM62 cells) | `A/A = +4`, `W/W = +11`, `D/W = -4` | Rare conserved tryptophan (`W`) carries a higher log-odds self-score than abundant alanine (`A`); PAM250 is more permissive of distant conservative substitutions. |
| **Task 5** (Karlin–Altschul, `m = 100`, `n = 50,000,000`, `blastp`) | `S=30`: `S' = 16.66`, `E = 3.596e5`; `S=45`: `S' = 23.54`, `E = 3049`; `S=60`: `S' = 30.43`, `E = 25.86` | Scaling `n` by `×10` leaves bit score `S'` **unchanged** and scales `E` by `×10` because `E = m·n·e^(−λS)`. |
| **Task 6** (BWT of `GATTACA`, pattern `AC`) | BWT(`L`) = **`ACTGA$TA`**, Primary Index = **`5`** (0-based), 1-based match = **`[5]`** | Priority-0 sentinel `$` sorts first; suffix array gives exact coordinates. |
| **Task 7 & 8** (LF-Mapping & IBWT of `ANNB$AA`, idx `4`) | Decoded string = **`BANANA`** via `LF[i] = C[L[i]] + rank₀(L[i])` | Sentinel `$` anchors the unique end-of-string row so backward LF jumps terminate after exactly `N` steps. |

---

## Lab 2 — Hidden Markov Models, Gibbs Motif Discovery & Monte Carlo

| Task | Reference Output (Verified by `engine/`) | Key Concept / Grading Check |
|---|---|---|
| **HMM Masked Viterbi** (`cpg_island`, `GCGC`) | Path = `['CpG_Island', 'CpG_Island', 'CpG_Island', 'CpG_Island']`, Viterbi `logP = -5.7193`, Forward `logL = -5.1922` | Forward `logL >` Viterbi `logP` because Forward sums probability mass over all `2⁴ = 16` paths while Viterbi maximizes over one path. |
| **Gibbs Motif Discovery** (`data/promoters_tata.fasta`, `W = 8`, `seed = 42`) | Consensus = **`TATAAAAG`**, Information Content = **`6.945 bits`** | Excluding sequence `z` prevents self-bias; dividing `Q(w)/P(w)` normalizes background GC/AT composition; Laplace pseudocounts prevent zero-probability collapse. |
| **Stochastic Gene Kinetics** (`telegraph_autoreg`, `t_max = 100`, `seed = 42`) | Steady-state Fano factors (`σ²/μ`): `mRNA = 2.908`, `Protein = 5.539` | Fano `> 1` diagnoses super-Poissonian transcriptional bursting driven by discrete `G_off ↔ G_on` promoter switching. |
| **MCMC Convergence Diagnostics** | Convergence criterion: Split-chain `R̂ < 1.05`; high autocorrelation lowers Geyer's `ESS` below raw sample count `M·N` | Students distinguish stationarity (`R̂`) from mixing efficiency (`ESS`). |

---

## Lab 3 — Structural Biology, AlphaFold 3 & Superposition

| Task | Reference Output (Verified by `engine/`) | Key Concept / Grading Check |
|---|---|---|
| **AlphaFold 3 Complex Metrics** (`INSULIN_AB`) | `pTM = 0.722`, `ipTM = 0.12` | High per-residue `pLDDT` indicates confident local backbone geometry, whereas low `ipTM` / high inter-chain PAE flags uncertain relative chain orientation. |
| **MatchMaker Kabsch Self-Alignment** (`1UBQ_AF` vs `1UBQ_AF`) | `RMSD = 0.000 Å`, `TM-score = 1.000` | Horn quaternion Kabsch alignment finds exact rigid-body superposition (`RMSD = 0`, `TM = 1` for identical structures). |
| **Ramachandran & Contact Maps** | α-helices cluster near `(φ ≈ -60°, ψ ≈ -45°)`; β-sheets near `(φ ≈ -135°, ψ ≈ +135°)` | Off-diagonal Cα contact clusters (`< 8 Å`) identify tertiary folds and antiparallel/parallel β-sheet hydrogen-bonding geometry. |

---

## Lab 4 — Omics, Phylogenetics & Systems Biology

| Task | Reference Output (Verified by `engine/`) | Key Concept / Grading Check |
|---|---|---|
| **Nei–Gojobori Selection (`dN/dS`)** (`data/tp53_cds_pair.fasta`) | `dN = 0.0`, `dS = 0.2846`, `ω = 0.0` (**Purifying / Negative Selection**) | Synonymous substitutions outpace non-synonymous changes (`ω < 0.8`), reflecting evolutionary conservation of protein function. |
| **Bayesian K2P Phylogenetic MCMC** (`true_d = 0.38`, `true_kappa = 3.4`, `seed = 42`) | Posterior means: `d ≈ 0.3689` (`R̂ = 1.0208`), `κ ≈ 3.104` (`R̂ = 1.0058`) | Log-scale proposals require the Hastings Jacobian `ln(θ*/θ)` to maintain detailed balance; `R̂ < 1.05` confirms 4-chain convergence. |
| **Metabolic FBA** (Central Carbon, `Glc = 10`) | Aerobic (`O₂ = 20`): ATP flux = **`126.667`**, `12.67 ATP/Glc`, Lactate = `13.333`; Anaerobic (`O₂ = 0`): ATP flux = **`20.0`**, **`2.0 ATP/Glc`**, Lactate = `20.0` | Oxygen limitation forces overflow fermentation: `20/6 = 3.333` glucose respire (~34 ATP each) while `6.667` ferment (2 ATP each). |
| **Genetic Toggle Switch Phase Plane** | **`3` equilibria** (2 stable bistable nodes + 1 unstable saddle point) | Mutual Hill repression creates intersecting S-shaped nullclines and bistable cellular memory. |

---

## Automated Verification Command

Run this command anytime after modifying `engine/` or `labs/` to confirm zero answer-key drift:

```bash
python scripts/verify_labs.py --print
```

# Lab 1 — Sequence Alignment, Search Statistics & String Indexing

**Course:** HelixForge `v1.2` · **Track 1** · **Estimated time:** 90–120 minutes
**Live Demo:** <https://alphalite07.github.io/Helixforge/>

## Learning objectives

- Fill a Needleman–Wunsch matrix and explain each recurrence term.
- Distinguish global, local and affine-gap alignment.
- Convert a raw score to a bit score and an E-value, and predict the effect of database size.
- Build a Burrows–Wheeler transform and invert it with LF-mapping.

## Setup

Open the pairwise alignment demo:

<https://alphalite07.github.io/Helixforge/#m=mod-align&tab=align-pair&aln-s1=HEAGAWGHEE&aln-s2=PAWHEAE&aln-matrix=blosum62&aln-gap-open=-5&aln-gap-ext=-1>

Open the BWT demo:

<https://alphalite07.github.io/Helixforge/#m=mod-rna-asm&tab=asm-bwt-tab&bwt-text=BANANA&bwt-pat=ANA&bwt-raw=AUTO>

---

## Tasks

### Task 1 — Predict one DP cell
1. With `HEAGAWGHEE` vs `PAWHEAE`, open the alignment demo.
2. Open the **Practice** panel and enter row 3, column 4, your predicted score and your predicted move.
3. Press **Grade my answer**, then run **Global NW** and click the same cell to confirm.

Record: predicted score, actual score, and the formula shown for the cell.

### Task 2 — Global vs local
1. Run **Global NW**, then **Local SW** on the same pair.
2. Compare the score, the aligned strings and the matrix end point.

Answer: why does Smith–Waterman produce a different alignment, and where does its traceback start?

### Task 3 — Affine gaps
1. Run **Affine NW** with gap open −5 and gap extend −1.
2. In *How it works & math*, read the M/X/Y state description.

Answer: describe a case in biology where one long gap should cost less than several short gaps.

### Task 4 — Substitution matrix explorer
1. Scroll to **Substitution Matrix Explorer**.
2. Click the A/A cell, then the W/W cell, then a strongly negative pair such as D/W.
3. Switch the matrix to PAM250 and repeat.

Answer: report the raw score, the bit value and the odds for each cell. Which matrix is more tolerant of conservative substitutions?

### Task 5 — Karlin–Altschul statistics
1. Open **BLAST & Clustering**.
2. In the Karlin–Altschul calculator, keep query length 100 and database residues 50,000,000.
3. Enter raw scores 30, 45 and 60 and record bit score and E-value for each.
4. Press **Scale database ×10** twice and record the E-value each time.

Answer: does the bit score change when the database grows? Explain using S′ = (λS − ln K)/ln 2 and E = m·n·e^(−λS).

### Task 6 — BWT by hand
1. In the BWT module, compute the transform for `GATTACA` with pattern `AC`.
2. Before running, write the cyclic rotations in sorted order and the last column.

Answer: give the BWT string, the primary index and the match count.

### Task 7 — LF-mapping
1. Open the **C-Table, LF-Map & IBWT** inner tab.
2. Find one row and verify `LF[i] = C[L[i]] + rank₀(L[i])` by hand.

Answer: show the arithmetic for one row and state the reconstructed string.

### Task 8 — Inverse BWT
1. Use the decoder with BWT `ANNB$AA` and primary index 4.
2. Step through the backward reconstruction.

Answer: why does the sentinel make the transform invertible?

---

## Reflection questions

1. DP is exact but quadratic. BLAST is heuristic but fast. State one scientific consequence of each choice.
2. The E-value depends on the search space. Why is that statistically correct rather than an artefact?
3. Why does the BWT improve compression, and what does the FM-index add on top of it?

## Submission

Export the lab report from the header (**Export Lab Report**) and attach it with your answers. Include the challenge score for the DP cell question.

# Lab 3 — Structure Prediction, AlphaFold Confidence & Ramachandran Analysis

**Course:** HelixForge `v1.2` · **Track 3** · **Estimated time:** 90–120 minutes
**Live Demo:** <https://alphalite07.github.io/Helixforge/>

## Learning objectives

- Separate local confidence (pLDDT) from pairwise confidence (PAE) and global confidence (pTM, ipTM).
- Interpret a Ramachandran plot and a Cα contact map.
- Superpose two structures and read RMSD and TM-score.
- Explain what a docking score can and cannot tell you.

## Setup

AlphaFold demo (Insulin A/B complex ready to fetch):

<https://alphalite07.github.io/Helixforge/#m=mod-alphafold&tab=af3-fold-tab&af-uniprot=P01308>

ChimeraX 3D demo (ubiquitin, cartoon, pLDDT colouring):

<https://alphalite07.github.io/Helixforge/#m=mod-chimerax&tab=cx-viewport-tab&cx-sample=1UBQ_AF&cx-style=cartoon&cx-color=plddt>

> Offline note: live AlphaFold DB and RCSB fetches need a network. If you are offline, use **Predict 3D + pLDDT**, **Insulin A/B Complex** and the built-in sample structures. A banner tells you when you are offline.

---

## Tasks

### Task 1 — Fold a sequence
1. Open **AlphaFold 3, DMS & MD**.
2. Predict 3D + pLDDT for the default ubiquitin sequence.
3. Record mean pLDDT, pTM and the number of segments in the confidence plot.

Answer: which regions are low confidence, and what does that suggest about the fold?

### Task 2 — Read the PAE matrix
1. Open the **Insulin A/B Complex**.
2. Click several PAE cells inside chain A, then several between chain A and chain B.
3. Record the values in Ångström.

Answer: what is the difference between intra-chain and inter-chain PAE, and why is ipTM the relevant interface number?

### Task 3 — Confidence challenge
1. Open the **Practice** panel in the AlphaFold module.
2. Answer the three interpretation questions about pLDDT 92, intra-domain PAE 2.1 Å and inter-chain PAE 24.6 Å.
3. Grade your answers.

Record the verdict and the correct reading for the inter-chain PAE.

### Task 4 — Deep mutational scan
1. Open **Deep Mutational Scan** and run it on the ubiquitin sequence.
2. Find the top five pathogenic variants.

Answer: do the worst substitutions cluster in secondary structure or in loops? Give the pLDDT of that region.

### Task 5 — Ramachandran plot
1. Open **ChimeraX 3D & Docking** and load the `1UBQ_AF` sample.
2. Inspect the Ramachandran plot next to the contact map.
3. Click a point in the favoured alpha-helix region, then a point in the beta-sheet region.

Answer: which residues did you select in the 3D view? Report the phi/psi values and the highlighted residue numbers.

### Task 6 — Contact map and superposition
1. In **MatchMaker 3D**, align `1UBQ_AF` against `TIM_BARREL`.
2. Record RMSD, TM-score and aligned residues.
3. Explain why a low RMSD on a small overlap can still mean a poor global match.

### Task 7 — Cavities
1. Run **Detect Cavities** on `1UBQ_AF`.
2. Record the number of pockets, the largest volume and its druggability score.

Answer: why is a large buried cavity interesting for drug design?

### Task 8 — Docking
1. Open **Ligand Docking Scorer** and score aspirin against `1UBQ_AF`.
2. Record estimated ΔG, estimated Kd, hydrogen bonds and hydrophobic contacts.

Answer: why must you not interpret an empirical docking score as a measured binding free energy?

---

## Reflection questions

1. A model has high pLDDT and high inter-chain PAE. What should you trust and what should you not trust?
2. Why can a Ramachandran plot flag a modelling error that a contact map cannot?
3. TM-score is length-normalised while RMSD is not. Give a case where they disagree and say which one to report.
4. List two reasons why a predicted cavity may not bind any real ligand.

## Submission

Attach the exported lab report for the AlphaFold and ChimeraX modules. Include the challenge verdict and one screenshot of the 3D viewport with a highlighted residue.

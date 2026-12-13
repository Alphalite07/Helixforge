"""Biological lookup tables, substitution matrices, genetic code, and biochemical constants."""

from __future__ import annotations

DNA_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
RNA_COMPLEMENT = str.maketrans("ACGUNacgun", "UGCANugcan")

CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

AA_1_TO_3: dict[str, str] = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
    "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
    "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
    "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}
AA_3_TO_1: dict[str, str] = {v: k for k, v in AA_1_TO_3.items()}

AA_WEIGHTS: dict[str, float] = {
    "A": 89.09, "R": 174.20, "N": 132.12, "D": 133.10, "C": 121.16,
    "Q": 146.15, "E": 147.13, "G": 75.07, "H": 155.16, "I": 131.18,
    "L": 131.18, "K": 146.19, "M": 149.21, "F": 165.19, "P": 115.13,
    "S": 105.09, "T": 119.12, "W": 204.23, "Y": 181.19, "V": 117.15,
}

# Kyte-Doolittle hydropathy index
KYTE_DOOLITTLE: dict[str, float] = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5,
    "M": 1.9, "A": 1.8, "G": -0.4, "T": -0.7, "S": -0.8,
    "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5,
    "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}

# Chou-Fasman propensities: (P_alpha, P_beta, P_turn)
CHOU_FASMAN: dict[str, tuple[float, float, float]] = {
    "A": (1.42, 0.83, 0.66), "R": (0.98, 0.93, 0.95), "N": (0.67, 0.89, 1.56),
    "D": (1.01, 0.54, 1.46), "C": (0.70, 1.19, 1.19), "Q": (1.11, 1.10, 0.98),
    "E": (1.51, 0.37, 0.74), "G": (0.57, 0.75, 1.56), "H": (1.00, 0.87, 0.95),
    "I": (1.08, 1.60, 0.47), "L": (1.21, 1.30, 0.59), "K": (1.16, 0.74, 1.01),
    "M": (1.45, 1.05, 0.60), "F": (1.13, 1.38, 0.60), "P": (0.57, 0.55, 1.52),
    "S": (0.77, 0.75, 1.43), "T": (0.83, 1.19, 0.96), "W": (1.08, 1.37, 0.96),
    "Y": (0.69, 1.47, 1.14), "V": (1.06, 1.70, 0.50),
}

# pKa values for pI calculation (EMBOSS / Lehninger standard)
PKA_N_TERM = 8.6
PKA_C_TERM = 3.6
PKA_POS = {"K": 10.8, "R": 12.5, "H": 6.5}
PKA_NEG = {"D": 3.9, "E": 4.1, "C": 8.5, "Y": 10.1}

# Standard BLOSUM62 20x20 matrix order
BLOSUM62_ORDER = "ARNDCQEGHILKMFPSTWYV"
_BLOSUM62_ROWS = [
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0], # A
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3], # R
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3], # N
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3], # D
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1], # C
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2], # Q
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2], # E
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3], # G
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3], # H
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3], # I
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1], # L
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2], # K
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1], # M
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1], # F
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2], # P
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2], # S
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0], # T
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3], # W
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1], # Y
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4], # V
]

BLOSUM62: dict[tuple[str, str], int] = {
    (a, b): _BLOSUM62_ROWS[i][j]
    for i, a in enumerate(BLOSUM62_ORDER)
    for j, b in enumerate(BLOSUM62_ORDER)
}

_PAM250_ROWS = [
    [ 2,-2, 0, 0,-2, 0, 0, 1,-1,-1,-2,-1,-1,-3, 1, 1, 1,-6,-3, 0], # A
    [-2, 6, 0,-1,-4, 1,-1,-3, 2,-2,-3, 3, 0,-4, 0, 0,-1, 2,-4,-2], # R
    [ 0, 0, 2, 2,-4, 1, 1, 0, 2,-2,-3, 1,-2,-3, 0, 1, 0,-4,-2,-2], # N
    [ 0,-1, 2, 4,-5, 2, 3, 1, 1,-2,-4, 0,-3,-6,-1, 0, 0,-7,-4,-2], # D
    [-2,-4,-4,-5,12,-5,-5,-3,-3,-2,-6,-5,-5,-4,-3, 0,-2,-8, 0,-2], # C
    [ 0, 1, 1, 2,-5, 4, 2,-1, 3,-2,-2, 1,-1,-5, 0,-1,-1,-5,-4,-2], # Q
    [ 0,-1, 1, 3,-5, 2, 4, 0, 1,-2,-3, 0,-2,-5,-1, 0, 0,-7,-4,-2], # E
    [ 1,-3, 0, 1,-3,-1, 0, 5,-2,-3,-4,-2,-3,-5, 0, 1, 0,-7,-5,-1], # G
    [-1, 2, 2, 1,-3, 3, 1,-2, 6,-2,-2, 0,-2,-2, 0,-1,-1,-3, 0,-2], # H
    [-1,-2,-2,-2,-2,-2,-2,-3,-2, 5, 2,-2, 2, 1,-2,-1, 0,-5,-1, 4], # I
    [-2,-3,-3,-4,-6,-2,-3,-4,-2, 2, 6,-3, 4, 2,-3,-3,-2,-2,-1, 2], # L
    [-1, 3, 1, 0,-5, 1, 0,-2, 0,-2,-3, 5, 0,-5,-1, 0, 0,-3,-4,-2], # K
    [-1, 0,-2,-3,-5,-1,-2,-3,-2, 2, 4, 0, 6, 0,-2,-2,-1,-4,-2, 2], # M
    [-3,-4,-3,-6,-4,-5,-5,-5,-2, 1, 2,-5, 0, 9,-5,-3,-3, 0, 7,-1], # F
    [ 1, 0, 0,-1,-3, 0,-1, 0, 0,-2,-3,-1,-2,-5, 6, 1, 0,-6,-5,-1], # P
    [ 1, 0, 1, 0, 0,-1, 0, 1,-1,-1,-3, 0,-2,-3, 1, 2, 1,-2,-3,-1], # S
    [ 1,-1, 0, 0,-2,-1, 0, 0,-1, 0,-2, 0,-1,-3, 0, 1, 3,-5,-3, 0], # T
    [-6, 2,-4,-7,-8,-5,-7,-7,-3,-5,-2,-3,-4, 0,-6,-2,-5,17, 0,-6], # W
    [-3,-4,-2,-4, 0,-4,-4,-5, 0,-1,-1,-4,-2, 7,-5,-3,-3, 0,10,-2], # Y
    [ 0,-2,-2,-2,-2,-2,-2,-1,-2, 4, 2,-2, 2,-1,-1,-1, 0,-6,-2, 4], # V
]

PAM250: dict[tuple[str, str], int] = {
    (a, b): _PAM250_ROWS[i][j]
    for i, a in enumerate(BLOSUM62_ORDER)
    for j, b in enumerate(BLOSUM62_ORDER)
}

RESTRICTION_ENZYMES: dict[str, tuple[str, int]] = {
    "EcoRI": ("GAATTC", 1),
    "BamHI": ("GGATCC", 1),
    "HindIII": ("AAGCTT", 1),
    "XhoI": ("CTCGAG", 1),
    "SalI": ("GTCGAC", 1),
    "PstI": ("CTGCAG", 5),
    "KpnI": ("GGTACC", 5),
    "SacI": ("GAGCTC", 5),
    "SmaI": ("CCCGGG", 3),
    "EcoRV": ("GATATC", 3),
    "NotI": ("GCGGCCGC", 2),
    "PacI": ("TTAATTAA", 5),
    "BglII": ("AGATCT", 1),
    "NcoI": ("CCATGG", 1),
    "NdeI": ("CATATG", 2),
    "XbaI": ("TCTAGA", 1),
}


# Background amino-acid frequencies used to convert half-bit scores back to odds
# (Robinson & Robinson 1991, PNAS 88:8880).
AA_BACKGROUND_FREQ: dict[str, float] = {
    "A": 0.074, "R": 0.052, "N": 0.045, "D": 0.054, "C": 0.025,
    "Q": 0.034, "E": 0.054, "G": 0.074, "H": 0.026, "I": 0.068,
    "L": 0.099, "K": 0.058, "M": 0.025, "F": 0.047, "P": 0.039,
    "S": 0.057, "T": 0.051, "W": 0.013, "Y": 0.032, "V": 0.073,
}


def substitution_matrix_explorer(name: str = "blosum62") -> dict:
    """Expose a substitution matrix as log-odds data for an interactive heatmap explorer.

    BLOSUM62 and PAM250 entries are half-bit log-odds scores, so
        bits_ij = score_ij / 2,   q_ij / (p_i p_j) = 2 ** bits_ij
    where q_ij is the target frequency of the aligned pair and p_i, p_j are the
    background frequencies of each residue.
    """
    key = (name or "blosum62").strip().lower()
    if key == "pam250":
        mat, label = PAM250, "PAM250 (percent accepted mutation, 250 MY)"
    else:
        key = "blosum62"
        mat, label = BLOSUM62, "BLOSUM62 (blocks, 62% identity clustering)"

    order = list(BLOSUM62_ORDER)
    p = AA_BACKGROUND_FREQ
    matrix: list[list[int]] = []
    cells: list[dict] = []
    for a in order:
        row = []
        for b in order:
            s = int(mat.get((a, b), 0))
            row.append(s)
            bits = s / 2.0
            p_i, p_j = p.get(a, 0.05), p.get(b, 0.05)
            pair_freq = min(1.0, p_i * p_j * (2.0 ** bits))
            cells.append({
                "row": a,
                "col": b,
                "score": s,
                "bits": round(bits, 2),
                "expected_pair_freq": round(pair_freq, 4),
                "odds": round(2.0 ** bits, 3),
            })
        matrix.append(row)

    diagonal = [int(mat.get((a, a), 0)) for a in order]
    flat = [v for row in matrix for v in row]
    expected_score = sum(
        p.get(a, 0.05) * p.get(b, 0.05) * matrix[i][j]
        for i, a in enumerate(order)
        for j, b in enumerate(order)
    )
    # Relative entropy (bits) of the matrix under the background model.
    information_bits = 0.0
    for i, a in enumerate(order):
        for j, b in enumerate(order):
            bits = matrix[i][j] / 2.0
            information_bits += p.get(a, 0.05) * p.get(b, 0.05) * (2.0 ** bits) * bits
    best = max(order, key=lambda a: p.get(a, 0.0))
    return {
        "name": key,
        "label": label,
        "order": order,
        "matrix": matrix,
        "diagonal": diagonal,
        "min_score": min(flat),
        "max_score": max(flat),
        "mean_score": round(sum(flat) / len(flat), 3),
        "expected_score": round(expected_score, 3),
        "information_bits": round(information_bits, 3),
        "most_frequent_residue": best,
        "background_freq": {a: p.get(a, 0.05) for a in order},
        "cells": cells,
        "formula": "score_ij = 2 * log2( q_ij / (p_i * p_j) )  [half-bit units]",
    }


def score_pair(a: str, b: str, matrix: str = "identity", match: int = 2, mismatch: int = -1) -> int:
    """Return substitution score between two residues/bases."""
    a_u, b_u = a.upper(), b.upper()
    if matrix == "blosum62":
        return BLOSUM62.get((a_u, b_u), -4 if a_u != b_u else 4)
    if matrix == "pam250":
        return PAM250.get((a_u, b_u), -4 if a_u != b_u else 4)
    return match if a_u == b_u else mismatch

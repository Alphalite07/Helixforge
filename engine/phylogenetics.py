"""Phylogenetics: Distance Matrices, UPGMA, Neighbor-Joining, Newick trees, and dN/dS."""

from __future__ import annotations

import math
from typing import Any

from .alignment import multiple_sequence_alignment
from .matrices import CODON_TABLE


def _pairwise_distance(s1: str, s2: str, model: str = "jukes_cantor") -> float:
    transitions = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
    valid = 0
    diffs = 0
    ti = 0
    tv = 0
    for a, b in zip(s1, s2):
        if a == "-" or b == "-":
            continue
        valid += 1
        if a != b:
            diffs += 1
            if (a, b) in transitions:
                ti += 1
            else:
                tv += 1
    if valid == 0:
        return 1.0
    p = diffs / valid
    if model == "p_distance":
        return round(p, 4)
    if model == "kimura_2p":
        P = ti / valid
        Q = tv / valid
        t1 = max(1e-4, 1.0 - 2.0 * P - Q)
        t2 = max(1e-4, 1.0 - 2.0 * Q)
        d = -0.5 * math.log(t1) - 0.25 * math.log(t2)
        return round(max(0.0, d), 4)
    # Jukes-Cantor
    arg = max(1e-4, 1.0 - (4.0 / 3.0) * p)
    return round(max(0.0, -0.75 * math.log(arg)), 4)


def _to_newick(node: dict[str, Any]) -> str:
    if "children" not in node or not node["children"]:
        return node["name"]
    inner = ",".join(f"{_to_newick(ch)}:{ch['branch_length']:.4f}" for ch in node["children"])
    return f"({inner})"


def build_phylogenetic_tree(
    sequences: list[dict[str, str]],
    method: str = "nj",
    model: str = "jukes_cantor",
) -> dict[str, Any]:
    """Align sequences if unequal length, compute distance matrix, and build UPGMA or NJ tree."""
    cleaned = [
        {"name": item.get("name", f"Taxon_{i+1}"), "seq": item["seq"].strip().upper()}
        for i, item in enumerate(sequences)
        if item.get("seq", "").strip()
    ]
    if len(cleaned) < 3:
        raise ValueError("Provide at least 3 sequences to build a phylogenetic tree.")

    lengths = {len(c["seq"]) for c in cleaned}
    if len(lengths) > 1:
        msa = multiple_sequence_alignment(cleaned, matrix="identity", gap_penalty=-2)
        aligned_seqs = [r["aligned"] for r in msa["aligned"]]
        names = [r["name"] for r in msa["aligned"]]
    else:
        aligned_seqs = [c["seq"] for c in cleaned]
        names = [c["name"] for c in cleaned]

    n = len(names)
    dist = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            d = _pairwise_distance(aligned_seqs[i], aligned_seqs[j], model=model)
            dist[i][j] = dist[j][i] = d

    if method.lower() == "upgma":
        nodes: dict[int, dict[str, Any]] = {
            i: {"name": names[i], "height": 0.0, "size": 1, "branch_length": 0.0}
            for i in range(n)
        }
        active = list(range(n))
        dmat: dict[tuple[int, int], float] = {
            (min(i, j), max(i, j)): dist[i][j] for i in range(n) for j in range(i + 1, n)
        }
        nxt = n
        while len(active) > 1:
            best_pair = min(
                ((active[a], active[b]) for a in range(len(active)) for b in range(a + 1, len(active))),
                key=lambda pr: dmat[(min(pr), max(pr))],
            )
            a, b = best_pair
            min_d = dmat[(min(a, b), max(a, b))]
            h = min_d / 2.0
            na, nb = nodes[a], nodes[b]
            na["branch_length"] = round(max(0.0, h - na["height"]), 4)
            nb["branch_length"] = round(max(0.0, h - nb["height"]), 4)
            nodes[nxt] = {
                "name": f"Node_{nxt}",
                "height": h,
                "size": na["size"] + nb["size"],
                "branch_length": 0.0,
                "children": [na, nb],
            }
            rem = [x for x in active if x not in (a, b)]
            for r in rem:
                d_ar = dmat[(min(a, r), max(a, r))]
                d_br = dmat[(min(b, r), max(b, r))]
                dmat[(min(nxt, r), max(nxt, r))] = (na["size"] * d_ar + nb["size"] * d_br) / (na["size"] + nb["size"])
            active = rem + [nxt]
            nxt += 1
        tree = nodes[active[0]]
    else:
        # Neighbor-Joining (Saitou & Nei 1987)
        nodes = {i: {"name": names[i], "branch_length": 0.0} for i in range(n)}
        active = list(range(n))
        dmat = {(min(i, j), max(i, j)): dist[i][j] for i in range(n) for j in range(i + 1, n)}
        nxt = n
        while len(active) > 2:
            m = len(active)
            r_sum = {
                u: sum(dmat[(min(u, v), max(u, v))] for v in active if v != u)
                for u in active
            }
            best_pair = None
            best_q = 1e18
            for ia in range(m):
                for ib in range(ia + 1, m):
                    a, b = active[ia], active[ib]
                    q_val = (m - 2) * dmat[(min(a, b), max(a, b))] - r_sum[a] - r_sum[b]
                    if q_val < best_q:
                        best_q = q_val
                        best_pair = (a, b)
            a, b = best_pair  # type: ignore[misc]
            dab = dmat[(min(a, b), max(a, b))]
            la = max(0.001, 0.5 * dab + (r_sum[a] - r_sum[b]) / (2.0 * (m - 2)))
            lb = max(0.001, dab - la)
            na, nb = nodes[a], nodes[b]
            na["branch_length"] = round(la, 4)
            nb["branch_length"] = round(lb, 4)
            nodes[nxt] = {"name": f"Node_{nxt}", "branch_length": 0.0, "children": [na, nb]}
            rem = [x for x in active if x not in (a, b)]
            for k in rem:
                dak = dmat[(min(a, k), max(a, k))]
                dbk = dmat[(min(b, k), max(b, k))]
                dmat[(min(nxt, k), max(nxt, k))] = max(0.0, 0.5 * (dak + dbk - dab))
            active = rem + [nxt]
            nxt += 1

        a, b = active[0], active[1]
        dab = max(0.001, dmat[(min(a, b), max(a, b))])
        nodes[a]["branch_length"] = round(dab / 2.0, 4)
        nodes[b]["branch_length"] = round(dab / 2.0, 4)
        tree = {"name": "Root", "branch_length": 0.0, "children": [nodes[a], nodes[b]]}

    return {
        "method": "UPGMA" if method.lower() == "upgma" else "Neighbor-Joining",
        "model": model,
        "names": names,
        "distance_matrix": dist,
        "newick": _to_newick(tree) + ";",
        "tree": tree,
    }


def calculate_dn_ds(cds1: str, cds2: str) -> dict[str, Any]:
    """Nei-Gojobori dN/dS (Ka/Ks) evolutionary selection ratio between two aligned coding sequences."""
    s1 = "".join(ch for ch in cds1.strip().upper().replace("U", "T") if ch.isalpha())
    s2 = "".join(ch for ch in cds2.strip().upper().replace("U", "T") if ch.isalpha())
    L = min(len(s1), len(s2))
    L -= L % 3
    if L < 6:
        raise ValueError("Provide two coding DNA sequences of at least 6 nucleotides.")

    def codon_sites(codon: str) -> tuple[float, float]:
        aa = CODON_TABLE.get(codon, "X")
        if aa in ("*", "X"):
            return 0.0, 0.0
        syn = 0.0
        for pos in range(3):
            for base in ("A", "C", "G", "T"):
                if base == codon[pos]:
                    continue
                mut = codon[:pos] + base + codon[pos + 1 :]
                mut_aa = CODON_TABLE.get(mut, "X")
                if mut_aa == aa:
                    syn += 1.0 / 3.0
        return syn, 3.0 - syn

    S_total, N_total = 0.0, 0.0
    Sd, Nd = 0.0, 0.0
    codons_compared = 0

    for i in range(0, L, 3):
        c1, c2 = s1[i : i + 3], s2[i : i + 3]
        aa1, aa2 = CODON_TABLE.get(c1, "X"), CODON_TABLE.get(c2, "X")
        if aa1 in ("*", "X") or aa2 in ("*", "X"):
            continue
        codons_compared += 1
        s1_s, n1_s = codon_sites(c1)
        s2_s, n2_s = codon_sites(c2)
        S_total += 0.5 * (s1_s + s2_s)
        N_total += 0.5 * (n1_s + n2_s)
        if c1 != c2:
            diffs = sum(1 for a, b in zip(c1, c2) if a != b)
            if aa1 == aa2:
                Sd += diffs
            else:
                if diffs == 1:
                    Nd += 1.0
                else:
                    # Approximate split across multi-nt differences
                    Nd += diffs * 0.75
                    Sd += diffs * 0.25

    pS = Sd / max(S_total, 1.0)
    pN = Nd / max(N_total, 1.0)
    dS = -0.75 * math.log(max(1e-4, 1.0 - (4.0 / 3.0) * min(pS, 0.74)))
    dN = -0.75 * math.log(max(1e-4, 1.0 - (4.0 / 3.0) * min(pN, 0.74)))
    ratio = dN / max(dS, 1e-4)

    if ratio < 0.8:
        selection = "Purifying (Negative) Selection"
    elif ratio > 1.2:
        selection = "Positive (Diversifying) Selection"
    else:
        selection = "Neutral Evolution"

    return {
        "codons_compared": codons_compared,
        "synonymous_sites": round(S_total, 2),
        "nonsynonymous_sites": round(N_total, 2),
        "synonymous_diffs": round(Sd, 2),
        "nonsynonymous_diffs": round(Nd, 2),
        "dS": round(dS, 4),
        "dN": round(dN, 4),
        "dN_dS": round(ratio, 4),
        "interpretation": selection,
    }

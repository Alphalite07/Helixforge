"""RNA folding, De Bruijn assembly, BWT/FM-Index, Population Genetics, and SMILES Cheminformatics."""

from __future__ import annotations

import math
import random
import re
from typing import Any

RNA_PAIR_ENERGIES = {
    ("G", "C"): -3.0,
    ("C", "G"): -3.0,
    ("A", "U"): -2.0,
    ("U", "A"): -2.0,
    ("G", "U"): -1.0,
    ("U", "G"): -1.0,
}


def fold_rna_mfe(rna_seq: str, min_loop: int = 3) -> dict[str, Any]:
    """Zuker-inspired Nussinov/MFE RNA secondary structure folding via dynamic programming."""
    s = "".join(ch for ch in rna_seq.strip().upper().replace("T", "U") if ch.isalpha())
    if len(s) < 6:
        raise ValueError("RNA sequence must be at least 6 nucleotides.")
    n = len(s)
    dp = [[0.0] * n for _ in range(n)]
    choice = [[0] * n for _ in range(n)]  # -1: pair (i,j), -2: unpaired i, -3: unpaired j, >=0: split k

    for length in range(min_loop + 2, n + 1):
        for i in range(n - length + 1):
            j = i + length - 1
            best = dp[i + 1][j]
            best_c = -2
            if dp[i][j - 1] < best:
                best = dp[i][j - 1]
                best_c = -3
            pair_e = RNA_PAIR_ENERGIES.get((s[i], s[j]))
            if pair_e is not None:
                # Stacking bonus if inner (i+1, j-1) is also paired
                stack_bonus = -0.8 if (i + 1 < j - 1 and (s[i + 1], s[j - 1]) in RNA_PAIR_ENERGIES) else 0.0
                cand = dp[i + 1][j - 1] + pair_e + stack_bonus
                if cand < best:
                    best = cand
                    best_c = -1
            for k in range(i + 1, j):
                cand = dp[i][k] + dp[k + 1][j]
                if cand < best:
                    best = cand
                    best_c = k
            dp[i][j] = best
            choice[i][j] = best_c

    dots = ["."] * n
    pairs: list[list[int]] = []

    def traceback(i: int, j: int) -> None:
        if i >= j - min_loop:
            return
        c = choice[i][j]
        if c == -1:
            dots[i] = "("
            dots[j] = ")"
            pairs.append([i, j])
            traceback(i + 1, j - 1)
        elif c == -2:
            traceback(i + 1, j)
        elif c == -3:
            traceback(i, j - 1)
        else:
            traceback(i, c)
            traceback(c + 1, j)

    traceback(0, n - 1)
    pairs.sort()

    return {
        "sequence": s,
        "length": n,
        "dot_bracket": "".join(dots),
        "mfe_kcal_mol": round(dp[0][n - 1], 2),
        "num_pairs": len(pairs),
        "pairs": pairs,
    }


def de_bruijn_assemble(reads: list[str], k: int = 4, raw_text: bool = False) -> dict[str, Any]:
    """Build De Bruijn graph from sequencing reads or text fragments and assemble unitig contigs."""
    if raw_text:
        cleaned = [r.strip().replace(" ", "_") for r in reads if r.strip()]
    else:
        cleaned = ["".join(ch for ch in r.strip().upper() if ch.isalpha()) for r in reads if r.strip()]
    if not cleaned:
        raise ValueError("Provide at least one sequencing read or fragment.")
    k = max(2, min(k, min(len(r) for r in cleaned)))

    edges: dict[str, list[str]] = {}
    in_deg: dict[str, int] = {}
    out_deg: dict[str, int] = {}
    nodes: set[str] = set()
    seen_kmers: set[str] = set()

    for r in cleaned:
        for i in range(len(r) - k + 1):
            kmer = r[i : i + k]
            if kmer in seen_kmers:
                continue
            seen_kmers.add(kmer)
            u, v = kmer[:-1], kmer[1:]
            nodes.add(u)
            nodes.add(v)
            edges.setdefault(u, []).append(v)
            out_deg[u] = out_deg.get(u, 0) + 1
            in_deg[v] = in_deg.get(v, 0) + 1

    # Extract maximal non-branching paths (unitigs) + Eulerian walk fallback for cycles
    visited_edges: set[tuple[str, int]] = set()
    contigs: list[str] = []

    for u in sorted(nodes):
        if out_deg.get(u, 0) == 0:
            continue
        if not (in_deg.get(u, 0) == 1 and out_deg.get(u, 0) == 1):
            for idx, v in enumerate(edges.get(u, [])):
                if (u, idx) in visited_edges:
                    continue
                visited_edges.add((u, idx))
                path = [u, v]
                cur = v
                while in_deg.get(cur, 0) == 1 and out_deg.get(cur, 0) == 1:
                    nxt = edges[cur][0]
                    if (cur, 0) in visited_edges:
                        break
                    visited_edges.add((cur, 0))
                    path.append(nxt)
                    cur = nxt
                contigs.append(path[0] + "".join(p[-1] for p in path[1:]))

    # Catch isolated simple cycles
    for u in sorted(nodes):
        for idx, v in enumerate(edges.get(u, [])):
            if (u, idx) in visited_edges:
                continue
            visited_edges.add((u, idx))
            path = [u, v]
            cur = v
            while out_deg.get(cur, 0) == 1 and in_deg.get(cur, 0) == 1:
                nxt = edges[cur][0]
                if (cur, 0) in visited_edges:
                    break
                visited_edges.add((cur, 0))
                path.append(nxt)
                cur = nxt
            contigs.append(path[0] + "".join(p[-1] for p in path[1:]))

    contigs.sort(key=len, reverse=True)
    lengths = [len(c) for c in contigs]
    tot_len = sum(lengths)
    n50 = 0
    l50 = 0
    acc = 0
    for idx, clen in enumerate(lengths, start=1):
        acc += clen
        if acc >= tot_len / 2.0:
            n50 = clen
            l50 = idx
            break

    graph_edges = [{"from": u, "to": v} for u, vs in edges.items() for v in vs]
    return {
        "k": k,
        "num_reads": len(cleaned),
        "num_nodes": len(nodes),
        "num_edges": len(graph_edges),
        "contigs": contigs,
        "num_contigs": len(contigs),
        "total_length": tot_len,
        "n50": n50,
        "l50": l50,
        "nodes": sorted(nodes)[:80],
        "edges": graph_edges[:120],
    }


def bwt_fm_search(text: str, pattern: str, raw_text: bool = False) -> dict[str, Any]:
    """Burrows-Wheeler Transform & FM-Index backward search with step trace & rotation matrix."""
    if raw_text:
        t = text.strip().replace("$", "_")
        p = pattern.strip()
    else:
        t = "".join(ch for ch in text.strip().upper() if ch.isalpha())
        p = "".join(ch for ch in pattern.strip().upper() if ch.isalpha())
    if not t:
        raise ValueError("Reference text cannot be empty.")
    t_term = t + "$"
    n = len(t_term)
    sa = sorted(range(n), key=lambda i: t_term[i:] + t_term[:i])
    bwt = "".join(t_term[(i - 1) % n] for i in sa)
    first_col = "".join(sorted(bwt))
    bwt_matrix = [t_term[i:] + t_term[:i] for i in sa] if n <= 30 else None

    # C table
    C: dict[str, int] = {}
    for idx, ch in enumerate(first_col):
        if ch not in C:
            C[ch] = idx

    # Occ table
    alphabet = sorted(set(bwt))
    occ: dict[str, list[int]] = {ch: [0] * (n + 1) for ch in alphabet}
    for i, ch in enumerate(bwt):
        for a in alphabet:
            occ[a][i + 1] = occ[a][i] + (1 if ch == a else 0)

    steps = []
    top, bottom = 0, n
    matches: list[int] = []
    if p:
        for ch in reversed(p):
            if ch not in C:
                top, bottom = 0, 0
                steps.append({"char": ch, "top": top, "bottom": bottom, "range_size": 0})
                break
            top = C[ch] + occ[ch][top]
            bottom = C[ch] + occ[ch][bottom]
            steps.append({"char": ch, "top": top, "bottom": bottom, "range_size": max(0, bottom - top)})
            if top >= bottom:
                break
        if bottom > top:
            matches = sorted(sa[idx] + 1 for idx in range(top, bottom))

    # Run-length count to show BWT compression benefit
    runs = 1 + sum(1 for i in range(1, len(bwt)) if bwt[i] != bwt[i - 1])

    return {
        "text_length": len(t),
        "bwt": bwt,
        "bwt_runs": runs,
        "first_column": first_col,
        "suffix_array": sa[:100],
        "bwt_matrix": bwt_matrix,
        "c_table": C,
        "pattern": p,
        "match_count": len(matches),
        "match_positions_1based": matches,
        "fm_steps": steps,
    }


def population_genetics_sim(
    obs_aa: int = 45,
    obs_ab: int = 40,
    obs_bb: int = 15,
    pop_size: int = 100,
    generations: int = 60,
    num_replicates: int = 6,
    init_p: float = 0.5,
    seed: int = 42,
) -> dict[str, Any]:
    """Hardy-Weinberg Equilibrium chi-square test + Wright-Fisher genetic drift simulation."""
    N_obs = max(obs_aa + obs_ab + obs_bb, 1)
    p = (2.0 * obs_aa + obs_ab) / (2.0 * N_obs)
    q = 1.0 - p
    exp_aa = N_obs * (p ** 2)
    exp_ab = N_obs * (2.0 * p * q)
    exp_bb = N_obs * (q ** 2)
    chi2 = sum(
        ((obs - exp) ** 2) / max(exp, 1e-6)
        for obs, exp in ((obs_aa, exp_aa), (obs_ab, exp_ab), (obs_bb, exp_bb))
    )
    in_hwe = chi2 < 3.841  # df=1, alpha=0.05

    rng = random.Random(seed)
    n_alleles = max(4, 2 * pop_size)
    trajectories: list[list[float]] = []
    fixed_p = 0
    fixed_q = 0
    for _ in range(num_replicates):
        cur_p = init_p
        traj = [round(cur_p, 4)]
        for _g in range(generations):
            k = sum(1 for _ in range(n_alleles) if rng.random() < cur_p)
            cur_p = k / n_alleles
            traj.append(round(cur_p, 4))
        trajectories.append(traj)
        if cur_p >= 1.0:
            fixed_p += 1
        elif cur_p <= 0.0:
            fixed_q += 1

    return {
        "hwe": {
            "total_individuals": N_obs,
            "allele_p": round(p, 4),
            "allele_q": round(q, 4),
            "expected": {"AA": round(exp_aa, 2), "AB": round(exp_ab, 2), "BB": round(exp_bb, 2)},
            "chi_square": round(chi2, 4),
            "in_equilibrium_p05": in_hwe,
            "expected_heterozygosity": round(2.0 * p * q, 4),
        },
        "wright_fisher": {
            "effective_pop_size": pop_size,
            "generations": generations,
            "trajectories": trajectories,
            "fixed_A_count": fixed_p,
            "lost_A_count": fixed_q,
        },
    }


def analyze_smiles(smiles: str) -> dict[str, Any]:
    """Parse SMILES string and compute molecular formula, MW, HBD/HBA, TPSA, LogP, and Lipinski Rule of 5."""
    sm = smiles.strip()
    if not sm:
        raise ValueError("SMILES string cannot be empty.")

    # Tokenize organic subset & bracket atoms
    atomic_masses = {
        "H": 1.008, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999,
        "F": 18.998, "P": 30.974, "S": 32.06, "Cl": 35.45, "Br": 79.904, "I": 126.904,
    }
    valence_map = {"C": 4, "N": 3, "O": 2, "S": 2, "P": 3, "F": 1, "Cl": 1, "Br": 1, "I": 1, "B": 3}

    tokens = re.findall(r"\[[^\]]+\]|Br|Cl|[BCNOPSFIbcnops]", sm)
    if not tokens:
        raise ValueError("Could not parse valid atoms from SMILES.")

    counts: dict[str, int] = {}
    aromatic_atoms = 0
    explicit_h = 0
    hba = 0
    hbd = 0
    rings = set(re.findall(r"%?\d+", sm))

    for tok in tokens:
        if tok.startswith("["):
            m = re.search(r"([A-Z][a-z]?|[bcnops])", tok)
            elem = m.group(1) if m else "C"
            hm = re.search(r"H(\d*)", tok)
            if hm:
                explicit_h += int(hm.group(1)) if hm.group(1) else 1
                if elem.upper() in ("N", "O"):
                    hbd += 1
        else:
            elem = tok
        is_arom = elem.islower()
        if is_arom:
            aromatic_atoms += 1
        norm = elem.capitalize() if elem not in ("Cl", "Br") else elem
        counts[norm] = counts.get(norm, 0) + 1
        if norm in ("N", "O"):
            hba += 1
            if not tok.startswith("[") and not is_arom:
                hbd += 1

    # Estimate implicit hydrogens from bond order sum
    heavy_atoms = sum(counts.values())
    double_bonds = sm.count("=")
    triple_bonds = sm.count("#")
    ring_closures = len(re.findall(r"\d", sm)) // 2
    total_bonds = (heavy_atoms - 1) + ring_closures + double_bonds + 2 * triple_bonds + math.ceil(aromatic_atoms / 2.0)
    max_val = sum(valence_map.get(el, 4) * cnt for el, cnt in counts.items())
    implicit_h = max(0, max_val - 2 * total_bonds - explicit_h)
    total_h = explicit_h + implicit_h

    mw = sum(atomic_masses.get(el, 12.0) * cnt for el, cnt in counts.items()) + total_h * atomic_masses["H"]
    n_cnt = counts.get("N", 0)
    o_cnt = counts.get("O", 0)
    s_cnt = counts.get("S", 0)
    c_cnt = counts.get("C", 0)
    hal_cnt = counts.get("F", 0) + counts.get("Cl", 0) + counts.get("Br", 0) + counts.get("I", 0)

    # Heuristic TPSA & LogP
    tpsa = o_cnt * 17.07 + n_cnt * 23.79 + s_cnt * 25.3
    logp = 0.5 * c_cnt + 0.4 * hal_cnt - 0.85 * (o_cnt + n_cnt) + 0.1 * aromatic_atoms

    formula_parts = []
    for el in ["C", "H"] + sorted(k for k in counts if k != "C"):
        cnt = total_h if el == "H" else counts.get(el, 0)
        if cnt > 0:
            formula_parts.append(f"{el}{cnt if cnt > 1 else ''}")

    violations = 0
    if mw > 500:
        violations += 1
    if logp > 5:
        violations += 1
    if hbd > 5:
        violations += 1
    if hba > 10:
        violations += 1

    return {
        "smiles": sm,
        "formula": "".join(formula_parts),
        "molecular_weight": round(mw, 2),
        "heavy_atoms": heavy_atoms,
        "aromatic_atoms": aromatic_atoms,
        "rings_estimated": max(len(rings) // 2, ring_closures),
        "hbd_estimated": hbd,
        "hba": hba,
        "tpsa_estimated": round(tpsa, 2),
        "logp_estimated": round(logp, 2),
        "lipinski_violations": violations,
        "lipinski_pass": violations <= 1,
    }

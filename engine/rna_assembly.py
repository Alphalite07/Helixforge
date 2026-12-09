"""RNA folding, De Bruijn assembly, BWT/FM-Index, Population Genetics, and SMILES Cheminformatics."""

from __future__ import annotations

import math
import random
import re
from collections import Counter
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


_SENTINEL = "$"
_DNA_VALID = set("ATGCN")
_RNA_VALID = set("AUGCN")
_PROTEIN_STANDARD = set("ACDEFGHIKLMNPQRSTVWY")
_PROTEIN_VALID = _PROTEIN_STANDARD | set("BZXUO")
_AA_NAMES = {
    "A": "Alanine", "C": "Cysteine", "D": "Aspartate", "E": "Glutamate",
    "F": "Phenylalanine", "G": "Glycine", "H": "Histidine", "I": "Isoleucine",
    "K": "Lysine", "L": "Leucine", "M": "Methionine", "N": "Asparagine",
    "P": "Proline", "Q": "Glutamine", "R": "Arginine", "S": "Serine",
    "T": "Threonine", "V": "Valine", "W": "Tryptophan", "Y": "Tyrosine",
    "B": "Asx (D/N)", "Z": "Glx (E/Q)", "X": "Unknown", "U": "Selenocysteine", "O": "Pyrrolysine",
}


def _sentinel_sort_key(text: str) -> tuple[tuple[int, str], ...]:
    """Force sentinel '$' to sort before every ASCII character (including space)."""
    return tuple((0, "") if ch == _SENTINEL else (1, ch) for ch in text)


def validate_bwt_sequence(sequence: str, seq_type: str = "AUTO") -> tuple[str, str]:
    """Clean input string and auto-detect or validate DNA, RNA, PROTEIN, or TEXT."""
    cleaned = (sequence or "").strip()
    if not cleaned:
        raise ValueError("Reference sequence cannot be empty.")
    if _SENTINEL in cleaned:
        raise ValueError(f"Sequence cannot contain '{_SENTINEL}' (reserved for end-of-string sentinel).")

    st = (seq_type or "AUTO").strip().upper()
    upper_seq = cleaned.upper()
    chars = set(upper_seq)

    if st == "AUTO":
        if chars.issubset(_DNA_VALID) and ("T" in chars or chars.issubset(set("AGCN"))):
            return upper_seq, "DNA"
        if chars.issubset(_RNA_VALID) and "U" in chars:
            return upper_seq, "RNA"
        if chars.issubset(_PROTEIN_STANDARD) and cleaned.isalpha():
            return upper_seq, "PROTEIN"
        return cleaned, "TEXT"

    valid_sets = {"DNA": _DNA_VALID, "RNA": _RNA_VALID, "PROTEIN": _PROTEIN_VALID}
    if st in valid_sets:
        invalid = sorted(chars - valid_sets[st])
        if invalid:
            raise ValueError(f"Invalid {st} letters found: {invalid}")
        return upper_seq, st
    if st == "TEXT":
        return cleaned, "TEXT"
    raise ValueError(f"Unknown sequence type: '{seq_type}'.")


def _count_runs_rle(text: str) -> tuple[int, list[dict[str, Any]]]:
    """Count consecutive identical character runs and return RLE tokens."""
    if not text:
        return 0, []
    runs: list[list[Any]] = [[text[0], 1]]
    for ch in text[1:]:
        if ch == runs[-1][0]:
            runs[-1][1] += 1
        else:
            runs.append([ch, 1])
    return len(runs), [{"char": c, "count": k} for c, k in runs]


def _analyze_bwt_bio_stats(seq: str, dtype: str, bwt_str: str) -> dict[str, Any]:
    """Compute nucleotide/AA/text composition, homopolymers, repeated k-mers (2..4), and RLE clustering."""
    n = len(seq)
    counts = Counter(seq)
    composition: list[dict[str, Any]] = []
    gc_pct = None
    at_au_pct = None

    if dtype in ("DNA", "RNA"):
        t_or_u = "T" if dtype == "DNA" else "U"
        names = {"A": "Adenine", "T": "Thymine", "U": "Uracil", "G": "Guanine", "C": "Cytosine", "N": "Ambiguous"}
        for b in ("A", t_or_u, "G", "C", "N"):
            if b in counts or b != "N":
                c = counts.get(b, 0)
                composition.append({"symbol": b, "label": names[b], "count": c, "pct": round(100.0 * c / n, 2)})
        gc_pct = round(100.0 * (counts.get("G", 0) + counts.get("C", 0)) / n, 2)
        at_au_pct = round(100.0 * (counts.get("A", 0) + counts.get(t_or_u, 0)) / n, 2)
    elif dtype == "PROTEIN":
        for aa, c in sorted(counts.items()):
            composition.append({"symbol": aa, "label": _AA_NAMES.get(aa, "Unknown"), "count": c, "pct": round(100.0 * c / n, 2)})
    else:
        for ch, c in sorted(counts.items()):
            composition.append({"symbol": ch, "label": f"ASCII {ord(ch)}", "count": c, "pct": round(100.0 * c / n, 2)})

    orig_run_count, orig_rle = _count_runs_rle(seq)
    bwt_run_count, bwt_rle = _count_runs_rle(bwt_str)

    homopolymers = []
    pos = 0
    for item in orig_rle:
        if item["count"] >= 2:
            homopolymers.append({"motif": item["char"] * item["count"], "length": item["count"], "pos_0based": pos, "pos_1based": pos + 1})
        pos += item["count"]

    repeated_kmers: dict[str, list[dict[str, Any]]] = {}
    for k in (2, 3, 4):
        if len(seq) >= k:
            kc = Counter(seq[i : i + k] for i in range(len(seq) - k + 1))
            reps = [{"kmer": km, "count": cnt} for km, cnt in sorted(kc.items(), key=lambda x: (-x[1], x[0])) if cnt >= 2]
            if reps:
                repeated_kmers[str(k)] = reps[:12]

    return {
        "detected_type": dtype,
        "length": n,
        "composition": composition,
        "gc_pct": gc_pct,
        "at_au_pct": at_au_pct,
        "orig_runs": orig_run_count,
        "orig_rle": orig_rle,
        "bwt_runs": bwt_run_count,
        "bwt_rle": bwt_rle,
        "run_delta": orig_run_count - bwt_run_count,
        "homopolymers": homopolymers,
        "repeated_kmers": repeated_kmers,
    }


def _build_lf_structures(bwt_string: str) -> dict[str, Any]:
    """Construct F column, C-table, 0/1-based F/L ranks, LF-mapping vector, and Occ checkpoints."""
    l_col = list(bwt_string)
    f_col = sorted(l_col, key=lambda ch: _sentinel_sort_key(ch))
    alphabet = sorted(set(l_col), key=lambda ch: _sentinel_sort_key(ch))
    counts = Counter(l_col)

    c_table: dict[str, int] = {}
    c_table_rows: list[dict[str, Any]] = []
    total = 0
    for ch in alphabet:
        c_table[ch] = total
        c_table_rows.append({
            "char": ch,
            "ascii": ord(ch),
            "freq": counts[ch],
            "c_start": total,
            "f_range": f"[{total} .. {total + counts[ch] - 1}]",
        })
        total += counts[ch]

    f_seen: Counter[str] = Counter()
    f_rank = []
    for ch in f_col:
        f_rank.append(f_seen[ch])
        f_seen[ch] += 1

    l_seen: Counter[str] = Counter()
    l_rank = []
    lf_map = []
    occ_checkpoints: list[dict[str, Any]] = []
    occ_arrays: dict[str, list[int]] = {sym: [0] * (len(bwt_string) + 1) for sym in alphabet}

    for i, ch in enumerate(l_col):
        r0 = l_seen[ch]
        l_rank.append(r0)
        nxt = c_table[ch] + r0
        lf_map.append(nxt)
        l_seen[ch] += 1
        row_occ = {sym: l_seen[sym] for sym in alphabet}
        occ_checkpoints.append({"row": i, "bwt_char": ch, "occ": row_occ})
        for sym in alphabet:
            occ_arrays[sym][i + 1] = l_seen[sym]

    lf_table = [
        {
            "row": i,
            "row_1based": i + 1,
            "f_char": f_col[i],
            "f_rank": f"{f_col[i]}_{f_rank[i] + 1}",
            "l_char": l_col[i],
            "l_rank_0based": l_rank[i],
            "l_rank_label": f"{l_col[i]}_{l_rank[i] + 1}",
            "formula": f"{c_table[l_col[i]]} + {l_rank[i]}",
            "lf_next": lf_map[i],
        }
        for i in range(len(bwt_string))
    ]

    return {
        "n_total": len(bwt_string),
        "l_column": l_col,
        "f_column": f_col,
        "alphabet": alphabet,
        "counts": counts,
        "c_table": c_table,
        "c_table_rows": c_table_rows,
        "lf_mapping": lf_map,
        "lf_table": lf_table,
        "occ_checkpoints": occ_checkpoints,
        "occ_arrays": occ_arrays,
    }


def bwt_decode(bwt_string: str, primary_index: int | None = None, expected_original: str | None = None) -> dict[str, Any]:
    """Invert a BWT string (with '$') via C-table & LF-mapping formula LF[i] = C[L[i]] + rank(L[i])."""
    bwt = (bwt_string or "").strip()
    if len(bwt) < 2 or bwt.count(_SENTINEL) != 1:
        raise ValueError(f"BWT string must be >= 2 characters and contain exactly one '{_SENTINEL}'.")
    sentinel_pos = bwt.index(_SENTINEL)
    if primary_index is None:
        p_idx = sentinel_pos
    else:
        if not (0 <= primary_index < len(bwt)):
            raise ValueError(f"Primary index {primary_index} is out of range (0..{len(bwt) - 1}).")
        if bwt[primary_index] != _SENTINEL:
            raise ValueError(f"Mismatch: L[{primary_index}] is '{bwt[primary_index]}', expected '{_SENTINEL}' at index {sentinel_pos}.")
        p_idx = primary_index

    st = _build_lf_structures(bwt)
    n = st["n_total"]
    l_col = st["l_column"]
    f_col = st["f_column"]
    lf_map = st["lf_mapping"]
    lf_table = st["lf_table"]

    curr = lf_map[p_idx]
    collected_rev: list[str] = []
    decode_trace: list[dict[str, Any]] = []
    for step in range(1, n + 1):
        ch_before = l_col[curr]
        if ch_before != _SENTINEL:
            collected_rev.append(ch_before)
        rev_str = "".join(collected_rev)
        decode_trace.append({
            "step": step,
            "row": curr,
            "f_token": lf_table[curr]["f_rank"],
            "l_token": lf_table[curr]["l_rank_label"],
            "next_lf": lf_map[curr],
            "collected_rev": rev_str if ch_before != _SENTINEL else rev_str + " ($)",
            "suffix_fwd": rev_str[::-1],
        })
        curr = lf_map[curr]

    decoded = "".join(reversed(collected_rev))
    return {
        "bwt": bwt,
        "first_column": "".join(f_col),
        "primary_index": p_idx,
        "decoded": decoded,
        "roundtrip_match": (decoded == expected_original) if expected_original is not None else True,
        "c_table_rows": st["c_table_rows"],
        "lf_table": lf_table[:40],
        "decode_trace": decode_trace[:40],
    }


BWT_BENCHMARK_CASES = [
    ("1. Simple DNA", "GATTACA", "DNA"),
    ("2. Repetitive DNA", "AAAAAA", "DNA"),
    ("3. Diverse DNA", "ATGCGATC", "DNA"),
    ("4. RNA Sequence", "AUGCUAGC", "RNA"),
    ("5. Protein Seq", "MKWVTFISLL", "PROTEIN"),
    ("6. Ordinary Text", "BANANA", "TEXT"),
]


def bwt_fm_search(
    text: str,
    pattern: str,
    raw_text: bool = False,
    seq_type: str = "AUTO",
    run_benchmarks: bool = False,
) -> dict[str, Any]:
    """Burrows-Wheeler Transform, LF-Mapping Inverse Verification, Bio RLE Stats & FM-Index Backward Search."""
    effective_type = "TEXT" if raw_text and seq_type.upper() == "AUTO" else seq_type
    t, detected_type = validate_bwt_sequence(text, effective_type)
    raw_pat = (pattern or "").strip()
    p = raw_pat.upper() if (detected_type in ("DNA", "RNA", "PROTEIN") or t.isupper()) else raw_pat

    t_term = t + _SENTINEL
    n = len(t_term)
    unsorted_rot = [(i, t_term[i:] + t_term[:i]) for i in range(n)]
    sorted_rot = sorted(unsorted_rot, key=lambda item: _sentinel_sort_key(item[1]))

    sa = [orig_i for orig_i, _ in sorted_rot]
    bwt = "".join(rot[-1] for _, rot in sorted_rot)
    primary_index = sa.index(0)

    lf_data = _build_lf_structures(bwt)
    first_col = "".join(lf_data["f_column"])
    C = lf_data["c_table"]
    occ = lf_data["occ_arrays"]
    alphabet = lf_data["alphabet"]

    bwt_matrix = [rot for _, rot in sorted_rot] if n <= 40 else None
    unsorted_rows = (
        [{"shift": i, "shift_1based": i + 1, "rotation": rot, "first": rot[0], "last": rot[-1], "is_original": i == 0} for i, rot in unsorted_rot]
        if n <= 40
        else None
    )
    sorted_rows = (
        [{"row": r_idx, "row_1based": r_idx + 1, "sa": orig_i, "first": rot[0], "rotation": rot, "last": rot[-1], "is_primary": r_idx == primary_index}
         for r_idx, (orig_i, rot) in enumerate(sorted_rot)]
        if n <= 40
        else None
    )

    steps = []
    top, bottom = 0, n
    matches: list[int] = []
    if p:
        for step_no, ch in enumerate(reversed(p), start=1):
            prev_top, prev_bottom = top, bottom
            if ch not in C:
                top, bottom = 0, 0
                steps.append({
                    "step": step_no, "char": ch, "prev_top": prev_top, "prev_bottom": prev_bottom,
                    "top": 0, "bottom": 0, "range_size": 0,
                    "formula": f"'{ch}' not in alphabet -> empty",
                })
                break
            occ_before_start = occ[ch][prev_top]
            occ_end = occ[ch][prev_bottom]
            new_top = C[ch] + occ_before_start
            new_bottom = C[ch] + occ_end
            steps.append({
                "step": step_no, "char": ch, "prev_top": prev_top, "prev_bottom": prev_bottom,
                "top": new_top, "bottom": new_bottom, "range_size": max(0, new_bottom - new_top),
                "formula": f"C['{ch}']={C[ch]} + [{occ_before_start} .. {occ_end}) = [{new_top} .. {new_bottom})",
            })
            top, bottom = new_top, new_bottom
            if top >= bottom:
                break
        if bottom > top:
            matches = sorted(sa[idx] + 1 for idx in range(top, bottom))

    inv_res = bwt_decode(bwt, primary_index=primary_index, expected_original=t)
    bio_stats = _analyze_bwt_bio_stats(t, detected_type, bwt)
    runs = bio_stats["bwt_runs"]

    benchmarks = None
    if run_benchmarks:
        benchmarks = []
        for title, bseq, btype in BWT_BENCHMARK_CASES:
            bt = bseq + _SENTINEL
            brot = sorted([(i, bt[i:] + bt[:i]) for i in range(len(bt))], key=lambda it: _sentinel_sort_key(it[1]))
            bsa = [x for x, _ in brot]
            bbwt = "".join(r[-1] for _, r in brot)
            bpidx = bsa.index(0)
            bdec = bwt_decode(bbwt, bpidx, expected_original=bseq)
            _, brle = _count_runs_rle(bbwt)
            benchmarks.append({
                "title": title, "original": bseq, "type": btype, "bwt": bbwt,
                "primary_index": bpidx, "primary_index_1based": bpidx + 1,
                "bwt_runs": len(brle), "decoded": bdec["decoded"],
                "passed": bdec["roundtrip_match"],
            })

    return {
        "text_length": len(t),
        "detected_type": detected_type,
        "bwt": bwt,
        "bwt_runs": runs,
        "orig_runs": bio_stats["orig_runs"],
        "first_column": first_col,
        "primary_index": primary_index,
        "primary_index_1based": primary_index + 1,
        "suffix_array": sa[:100],
        "bwt_matrix": bwt_matrix,
        "unsorted_rotations": unsorted_rows,
        "sorted_rotations": sorted_rows,
        "alphabet": alphabet,
        "c_table": C,
        "c_table_rows": lf_data["c_table_rows"],
        "occ_checkpoints": lf_data["occ_checkpoints"][:40] if n <= 40 else None,
        "lf_table": lf_data["lf_table"] if n <= 40 else None,
        "decode_trace": inv_res["decode_trace"] if n <= 40 else None,
        "roundtrip_decoded": inv_res["decoded"],
        "roundtrip_passed": inv_res["roundtrip_match"],
        "bio_stats": bio_stats,
        "pattern": p,
        "match_count": len(matches),
        "match_positions_1based": matches,
        "match_positions_0based": [m - 1 for m in matches],
        "fm_steps": steps,
        "benchmarks": benchmarks,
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

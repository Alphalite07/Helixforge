"""Sequence & general-purpose alignment algorithms: NW, SW, Levenshtein, Word Diff, Dot Plot, and Progressive MSA."""

from __future__ import annotations

import math
from typing import Any

from .matrices import score_pair

NEG_INF = -10**9


def _tokenize(seq: str, token_mode: str = "char") -> list[str]:
    if token_mode == "word":
        return [tok for tok in seq.strip().split() if tok]
    if token_mode == "raw_char":
        return list(seq.strip())
    return list(seq.strip().upper())


def _token_score(a: str, b: str, matrix: str, match: int, mismatch: int, token_mode: str) -> int:
    if token_mode in ("word", "raw_char"):
        return match if a == b else mismatch
    return score_pair(a, b, matrix, match, mismatch)


def _format_alignment(
    aln1: list[str],
    aln2: list[str],
    matrix: str,
    match: int,
    mismatch: int,
    token_mode: str,
) -> dict[str, Any]:
    mid: list[str] = []
    identities = 0
    positives = 0
    gaps = 0
    for a, b in zip(aln1, aln2):
        if a == "-" or b == "-":
            mid.append(" ")
            gaps += 1
        elif a == b:
            mid.append("|")
            identities += 1
            positives += 1
        elif _token_score(a, b, matrix, match, mismatch, token_mode) > 0:
            mid.append(":")
            positives += 1
        else:
            mid.append(".")
    length = max(len(aln1), 1)
    sep = " " if token_mode == "word" else ""
    return {
        "aligned_seq1": sep.join(aln1),
        "midline": sep.join(mid),
        "aligned_seq2": sep.join(aln2),
        "aligned_tokens1": aln1,
        "aligned_tokens2": aln2,
        "length": len(aln1),
        "identities": identities,
        "identity_pct": round(100.0 * identities / length, 2),
        "positives": positives,
        "similarity_pct": round(100.0 * positives / length, 2),
        "gaps": gaps,
    }


def needleman_wunsch(
    seq1: str,
    seq2: str,
    matrix: str = "identity",
    match: int = 2,
    mismatch: int = -1,
    gap_open: int = -5,
    gap_extend: int = -1,
    affine: bool = True,
    return_matrix: bool = True,
    token_mode: str = "char",
    levenshtein: bool = False,
) -> dict[str, Any]:
    """Global alignment (Needleman-Wunsch linear/Gotoh affine or Levenshtein Edit Distance) with cell inspector."""
    t1 = _tokenize(seq1, token_mode)
    t2 = _tokenize(seq2, token_mode)
    n, m = len(t1), len(t2)

    if levenshtein:
        match, mismatch, gap_open, affine = 0, -1, -1, False

    cell_details: list[list[dict[str, Any]]] | None = None

    if not affine:
        gap = gap_open
        dp = [[0] * (m + 1) for _ in range(n + 1)]
        ptr = [[0] * (m + 1) for _ in range(n + 1)]  # 1: diag, 2: up, 3: left
        details = [[{"dir": "init", "formula": "Base (0,0) = 0"} for _ in range(m + 1)] for _ in range(n + 1)] if n * m <= 2500 else None

        for i in range(1, n + 1):
            dp[i][0] = i * gap
            ptr[i][0] = 2
            if details:
                details[i][0] = {"dir": "up", "up": dp[i - 1][0] + gap, "formula": f"Up: {dp[i-1][0]} + ({gap}) = {dp[i][0]}"}
        for j in range(1, m + 1):
            dp[0][j] = j * gap
            ptr[0][j] = 3
            if details:
                details[0][j] = {"dir": "left", "left": dp[0][j - 1] + gap, "formula": f"Left: {dp[0][j-1]} + ({gap}) = {dp[0][j]}"}

        for i in range(1, n + 1):
            for j in range(1, m + 1):
                sub = _token_score(t1[i - 1], t2[j - 1], matrix, match, mismatch, token_mode)
                diag = dp[i - 1][j - 1] + sub
                up = dp[i - 1][j] + gap
                left = dp[i][j - 1] + gap
                best = max(diag, up, left)
                dp[i][j] = best
                ptr[i][j] = 1 if best == diag else (2 if best == up else 3)
                if details:
                    chosen = "diag" if best == diag else ("up" if best == up else "left")
                    details[i][j] = {
                        "dir": chosen,
                        "sub": sub,
                        "diag": diag,
                        "up": up,
                        "left": left,
                        "formula": (
                            f"Diag={dp[i-1][j-1]}+({sub})={diag} | "
                            f"Up={dp[i-1][j]}+({gap})={up} | "
                            f"Left={dp[i][j-1]}+({gap})={left} -> {best} ({chosen})"
                        ),
                    }

        aln1, aln2 = [], []
        path = [[n, m]]
        i, j = n, m
        while i > 0 or j > 0:
            if ptr[i][j] == 1:
                aln1.append(t1[i - 1])
                aln2.append(t2[j - 1])
                i -= 1
                j -= 1
            elif ptr[i][j] == 2:
                aln1.append(t1[i - 1])
                aln2.append("-")
                i -= 1
            else:
                aln1.append("-")
                aln2.append(t2[j - 1])
                j -= 1
            path.append([i, j])
        score = dp[n][m]
        matrix_out = dp if (return_matrix and n * m <= 2500) else None
        cell_details = details if return_matrix else None
    else:
        M = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
        X = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
        Y = [[NEG_INF] * (m + 1) for _ in range(n + 1)]
        M[0][0] = 0
        for i in range(1, n + 1):
            X[i][0] = gap_open + (i - 1) * gap_extend
        for j in range(1, m + 1):
            Y[0][j] = gap_open + (j - 1) * gap_extend

        for i in range(1, n + 1):
            for j in range(1, m + 1):
                sub = _token_score(t1[i - 1], t2[j - 1], matrix, match, mismatch, token_mode)
                M[i][j] = max(M[i - 1][j - 1], X[i - 1][j - 1], Y[i - 1][j - 1]) + sub
                X[i][j] = max(M[i - 1][j] + gap_open, X[i - 1][j] + gap_extend, Y[i - 1][j] + gap_open)
                Y[i][j] = max(M[i][j - 1] + gap_open, Y[i][j - 1] + gap_extend, X[i][j - 1] + gap_open)

        score = max(M[n][m], X[n][m], Y[n][m])
        state = "M" if score == M[n][m] else ("X" if score == X[n][m] else "Y")
        aln1, aln2 = [], []
        path = [[n, m]]
        i, j = n, m
        while i > 0 or j > 0:
            if state == "M":
                sub = _token_score(t1[i - 1], t2[j - 1], matrix, match, mismatch, token_mode)
                prev = M[i][j] - sub
                aln1.append(t1[i - 1])
                aln2.append(t2[j - 1])
                state = "M" if prev == M[i - 1][j - 1] else ("X" if prev == X[i - 1][j - 1] else "Y")
                i -= 1
                j -= 1
            elif state == "X":
                aln1.append(t1[i - 1])
                aln2.append("-")
                if i == 1 and j == 0:
                    state = "M"
                elif X[i][j] == X[i - 1][j] + gap_extend:
                    state = "X"
                elif X[i][j] == M[i - 1][j] + gap_open:
                    state = "M"
                else:
                    state = "Y"
                i -= 1
            else:
                aln1.append("-")
                aln2.append(t2[j - 1])
                if j == 1 and i == 0:
                    state = "M"
                elif Y[i][j] == Y[i][j - 1] + gap_extend:
                    state = "Y"
                elif Y[i][j] == M[i][j - 1] + gap_open:
                    state = "M"
                else:
                    state = "X"
                j -= 1
            path.append([i, j])

        dp = [[max(M[r][c], X[r][c], Y[r][c]) for c in range(m + 1)] for r in range(n + 1)]
        dp[0][0] = 0
        matrix_out = dp if (return_matrix and n * m <= 2500) else None
        if return_matrix and n * m <= 2500:
            cell_details = [
                [
                    {
                        "dir": "affine",
                        "formula": f"M={M[r][c] if M[r][c] > -1e8 else '-inf'}, X={X[r][c] if X[r][c] > -1e8 else '-inf'}, Y={Y[r][c] if Y[r][c] > -1e8 else '-inf'} -> {dp[r][c]}",
                    }
                    for c in range(m + 1)
                ]
                for r in range(n + 1)
            ]

    aln1.reverse()
    aln2.reverse()
    path.reverse()
    res = _format_alignment(aln1, aln2, matrix, match, mismatch, token_mode)
    algo_label = "Levenshtein Edit Distance" if levenshtein else (
        "Needleman-Wunsch (Gotoh Affine)" if affine else "Needleman-Wunsch (Linear)"
    )
    res.update({
        "algorithm": algo_label,
        "score": abs(score) if levenshtein else score,
        "edit_distance": abs(score) if levenshtein else None,
        "traceback": path if matrix_out is not None else [],
        "dp_matrix": matrix_out,
        "cell_details": cell_details,
        "tokens1": t1,
        "tokens2": t2,
        "seq1": "".join(t1) if token_mode != "word" else " ".join(t1),
        "seq2": "".join(t2) if token_mode != "word" else " ".join(t2),
    })
    return res


def smith_waterman(
    seq1: str,
    seq2: str,
    matrix: str = "identity",
    match: int = 3,
    mismatch: int = -2,
    gap_penalty: int = -2,
    return_matrix: bool = True,
    token_mode: str = "char",
) -> dict[str, Any]:
    """Local sequence alignment using Smith-Waterman with cell formula metadata."""
    t1 = _tokenize(seq1, token_mode)
    t2 = _tokenize(seq2, token_mode)
    n, m = len(t1), len(t2)
    dp = [[0] * (m + 1) for _ in range(n + 1)]
    ptr = [[0] * (m + 1) for _ in range(n + 1)]
    details = [[{"dir": "zero", "formula": "0 (Local floor)"} for _ in range(m + 1)] for _ in range(n + 1)] if n * m <= 2500 else None

    best_score = 0
    best_pos = (0, 0)
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            sub = _token_score(t1[i - 1], t2[j - 1], matrix, match, mismatch, token_mode)
            diag = dp[i - 1][j - 1] + sub
            up = dp[i - 1][j] + gap_penalty
            left = dp[i][j - 1] + gap_penalty
            val = max(0, diag, up, left)
            dp[i][j] = val
            if val == 0:
                ptr[i][j] = 0
                chosen = "zero"
            elif val == diag:
                ptr[i][j] = 1
                chosen = "diag"
            elif val == up:
                ptr[i][j] = 2
                chosen = "up"
            else:
                ptr[i][j] = 3
                chosen = "left"
            if details:
                details[i][j] = {
                    "dir": chosen,
                    "formula": f"max(0, Diag={diag}, Up={up}, Left={left}) = {val} ({chosen})",
                }
            if val > best_score:
                best_score = val
                best_pos = (i, j)

    i, j = best_pos
    end1, end2 = i, j
    aln1, aln2 = [], []
    path = [[i, j]]
    while i > 0 and j > 0 and dp[i][j] > 0:
        if ptr[i][j] == 1:
            aln1.append(t1[i - 1])
            aln2.append(t2[j - 1])
            i -= 1
            j -= 1
        elif ptr[i][j] == 2:
            aln1.append(t1[i - 1])
            aln2.append("-")
            i -= 1
        else:
            aln1.append("-")
            aln2.append(t2[j - 1])
            j -= 1
        path.append([i, j])
    start1, start2 = i + 1, j + 1
    path.reverse()
    aln1.reverse()
    aln2.reverse()

    res = _format_alignment(aln1, aln2, matrix, match, mismatch, token_mode)
    res.update({
        "algorithm": "Smith-Waterman (Local)",
        "score": best_score,
        "start1": start1,
        "end1": end1,
        "start2": start2,
        "end2": end2,
        "traceback": path if (return_matrix and n * m <= 2500) else [],
        "dp_matrix": dp if (return_matrix and n * m <= 2500) else None,
        "cell_details": details if return_matrix else None,
        "tokens1": t1,
        "tokens2": t2,
        "seq1": "".join(t1) if token_mode != "word" else " ".join(t1),
        "seq2": "".join(t2) if token_mode != "word" else " ".join(t2),
    })
    return res


def dot_plot(seq1: str, seq2: str, window: int = 5, threshold: int = 4) -> dict[str, Any]:
    """Compute sliding-window dot plot coordinates."""
    s1 = seq1.strip().upper()
    s2 = seq2.strip().upper()
    window = max(1, min(window, min(len(s1), len(s2)) or 1))
    threshold = max(1, min(threshold, window))
    points: list[list[int]] = []
    rev_points: list[list[int]] = []
    comp = {"A": "T", "T": "A", "C": "G", "G": "C", "U": "A"}
    s2_rc = "".join(comp.get(ch, ch) for ch in reversed(s2))

    for i in range(len(s1) - window + 1):
        w1 = s1[i : i + window]
        for j in range(len(s2) - window + 1):
            matches = sum(1 for a, b in zip(w1, s2[j : j + window]) if a == b)
            if matches >= threshold:
                points.append([i + window // 2, j + window // 2, matches])
            rmatches = sum(1 for a, b in zip(w1, s2_rc[j : j + window]) if a == b)
            if rmatches >= threshold:
                rev_points.append([i + window // 2, len(s2) - 1 - (j + window // 2), rmatches])

    return {
        "seq1": s1,
        "seq2": s2,
        "window": window,
        "threshold": threshold,
        "forward_points": points[:4000],
        "reverse_points": rev_points[:4000],
    }


def _align_profiles(
    prof1: list[str],
    prof2: list[str],
    matrix: str = "identity",
    match: int = 2,
    mismatch: int = -1,
    gap_penalty: int = -3,
) -> tuple[list[str], list[str]]:
    n = len(prof1[0])
    m = len(prof2[0])

    def col_score(c1: int, c2: int) -> float:
        total = 0.0
        cnt = 0
        for s_a in prof1:
            a = s_a[c1]
            for s_b in prof2:
                b = s_b[c2]
                if a == "-" and b == "-":
                    total += 0
                elif a == "-" or b == "-":
                    total += gap_penalty
                else:
                    total += score_pair(a, b, matrix, match, mismatch)
                cnt += 1
        return total / max(cnt, 1)

    dp = [[0.0] * (m + 1) for _ in range(n + 1)]
    ptr = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = i * gap_penalty
        ptr[i][0] = 2
    for j in range(1, m + 1):
        dp[0][j] = j * gap_penalty
        ptr[0][j] = 3

    for i in range(1, n + 1):
        for j in range(1, m + 1):
            d = dp[i - 1][j - 1] + col_score(i - 1, j - 1)
            u = dp[i - 1][j] + gap_penalty
            l = dp[i][j - 1] + gap_penalty
            best = max(d, u, l)
            dp[i][j] = best
            ptr[i][j] = 1 if best == d else (2 if best == u else 3)

    out1 = [[] for _ in prof1]
    out2 = [[] for _ in prof2]
    i, j = n, m
    while i > 0 or j > 0:
        if ptr[i][j] == 1:
            for idx, s in enumerate(prof1):
                out1[idx].append(s[i - 1])
            for idx, s in enumerate(prof2):
                out2[idx].append(s[j - 1])
            i -= 1
            j -= 1
        elif ptr[i][j] == 2:
            for idx, s in enumerate(prof1):
                out1[idx].append(s[i - 1])
            for idx in range(len(prof2)):
                out2[idx].append("-")
            i -= 1
        else:
            for idx in range(len(prof1)):
                out1[idx].append("-")
            for idx, s in enumerate(prof2):
                out2[idx].append(s[j - 1])
            j -= 1

    return ["".join(reversed(x)) for x in out1], ["".join(reversed(x)) for x in out2]


def multiple_sequence_alignment(
    sequences: list[dict[str, str]],
    matrix: str = "blosum62",
    gap_penalty: int = -4,
) -> dict[str, Any]:
    """Progressive Clustal-style MSA with UPGMA guide tree, consensus, and Shannon conservation."""
    cleaned = [
        {"name": item.get("name", f"Seq_{i+1}"), "seq": item["seq"].strip().upper()}
        for i, item in enumerate(sequences)
        if item.get("seq", "").strip()
    ]
    if len(cleaned) < 2:
        raise ValueError("Provide at least 2 sequences for Multiple Sequence Alignment.")

    k = len(cleaned)
    dist = [[0.0] * k for _ in range(k)]
    for i in range(k):
        for j in range(i + 1, k):
            aln = needleman_wunsch(
                cleaned[i]["seq"],
                cleaned[j]["seq"],
                matrix=matrix,
                gap_open=gap_penalty,
                gap_extend=-1,
                affine=True,
                return_matrix=False,
            )
            d = 1.0 - (aln["identity_pct"] / 100.0)
            dist[i][j] = dist[j][i] = round(d, 4)

    clusters: dict[int, dict[str, Any]] = {
        i: {"indices": [i], "profile": [cleaned[i]["seq"]], "size": 1}
        for i in range(k)
    }
    active = list(range(k))
    c_dist: dict[tuple[int, int], float] = {
        (min(i, j), max(i, j)): dist[i][j] for i in range(k) for j in range(i + 1, k)
    }
    next_id = k
    merge_steps = []

    while len(active) > 1:
        best_pair = min(
            ((active[a], active[b]) for a in range(len(active)) for b in range(a + 1, len(active))),
            key=lambda pr: c_dist[(min(pr), max(pr))],
        )
        a, b = best_pair
        best_d = c_dist[(min(a, b), max(a, b))]
        p1, p2 = _align_profiles(clusters[a]["profile"], clusters[b]["profile"], matrix=matrix, gap_penalty=gap_penalty)
        new_cluster = {
            "indices": clusters[a]["indices"] + clusters[b]["indices"],
            "profile": p1 + p2,
            "size": clusters[a]["size"] + clusters[b]["size"],
        }
        merge_steps.append({
            "left": [cleaned[i]["name"] for i in clusters[a]["indices"]],
            "right": [cleaned[i]["name"] for i in clusters[b]["indices"]],
            "distance": round(best_d, 4),
        })
        remaining = [x for x in active if x not in (a, b)]
        for r in remaining:
            d_ar = c_dist[(min(a, r), max(a, r))]
            d_br = c_dist[(min(b, r), max(b, r))]
            new_d = (clusters[a]["size"] * d_ar + clusters[b]["size"] * d_br) / (clusters[a]["size"] + clusters[b]["size"])
            c_dist[(min(next_id, r), max(next_id, r))] = new_d
        clusters[next_id] = new_cluster
        active = remaining + [next_id]
        next_id += 1

    final_cluster = clusters[active[0]]
    aligned_map = {idx: seq for idx, seq in zip(final_cluster["indices"], final_cluster["profile"])}
    aligned_records = [{"name": cleaned[i]["name"], "aligned": aligned_map[i]} for i in range(k)]

    aln_len = len(aligned_records[0]["aligned"])
    consensus = []
    conservation = []
    column_freqs = []
    for col in range(aln_len):
        counts: dict[str, int] = {}
        non_gap = 0
        for rec in aligned_records:
            ch = rec["aligned"][col]
            if ch != "-":
                counts[ch] = counts.get(ch, 0) + 1
                non_gap += 1
        if non_gap == 0:
            consensus.append("-")
            conservation.append(0.0)
            column_freqs.append({})
        else:
            top_ch = max(counts.items(), key=lambda x: x[1])[0]
            consensus.append(top_ch if counts[top_ch] / k >= 0.5 else top_ch.lower())
            entropy = -sum((c / non_gap) * math.log2(c / non_gap) for c in counts.values())
            max_ent = math.log2(min(20, max(len(counts), 2)))
            cons = max(0.0, 1.0 - (entropy / max_ent if max_ent > 0 else 0.0)) * (non_gap / k)
            conservation.append(round(cons, 3))
            column_freqs.append({ch: round(c / k, 3) for ch, c in counts.items()})

    return {
        "aligned": aligned_records,
        "alignment_length": aln_len,
        "consensus": "".join(consensus),
        "conservation": conservation,
        "column_frequencies": column_freqs,
        "pairwise_distances": dist,
        "names": [c["name"] for c in cleaned],
        "guide_tree_steps": merge_steps,
    }

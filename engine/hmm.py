"""Hidden Markov Model algorithms: Viterbi, Forward-Backward, Baum-Welch EM, Profile HMM + Non-Bio Presets."""

from __future__ import annotations

import math
import random
from typing import Any

EPS = 1e-12

HMM_PRESETS: dict[str, dict[str, Any]] = {
    "cpg_island": {
        "name": "Bio: CpG Island Detector (DNA)",
        "domain": "bio",
        "states": ["Background", "CpG_Island"],
        "alphabet": ["A", "C", "G", "T"],
        "start_prob": {"Background": 0.7, "CpG_Island": 0.3},
        "trans_prob": {
            "Background": {"Background": 0.94, "CpG_Island": 0.06},
            "CpG_Island": {"Background": 0.10, "CpG_Island": 0.90},
        },
        "emit_prob": {
            "Background": {"A": 0.29, "C": 0.21, "G": 0.21, "T": 0.29},
            "CpG_Island": {"A": 0.15, "C": 0.35, "G": 0.35, "T": 0.15},
        },
        "sample_seq": "AATTATTATATATAAATCGCGCGCGCGCGCCGCGGCCGCGCGCGTATATAAATTATTGCGCGCGGCGCGCGC",
    },
    "gene_exon_intron": {
        "name": "Bio: Eukaryotic Exon / 5'-Splice / Intron HMM",
        "domain": "bio",
        "states": ["Exon", "Splice5", "Intron"],
        "alphabet": ["A", "C", "G", "T"],
        "start_prob": {"Exon": 0.9, "Splice5": 0.05, "Intron": 0.05},
        "trans_prob": {
            "Exon": {"Exon": 0.90, "Splice5": 0.10, "Intron": 0.00},
            "Splice5": {"Exon": 0.00, "Splice5": 0.05, "Intron": 0.95},
            "Intron": {"Exon": 0.08, "Splice5": 0.02, "Intron": 0.90},
        },
        "emit_prob": {
            "Exon": {"A": 0.25, "C": 0.27, "G": 0.27, "T": 0.21},
            "Splice5": {"A": 0.05, "C": 0.05, "G": 0.65, "T": 0.25},
            "Intron": {"A": 0.32, "C": 0.18, "G": 0.18, "T": 0.32},
        },
        "sample_seq": "ATGCGCTGCCAGGTCGTACCTGAGGTAAGTTTATTATATTTTAAATTATTTATATACAGGCTGCCATGGCG",
    },
    "transmembrane": {
        "name": "Bio: Transmembrane Helix Topology HMM (Protein)",
        "domain": "bio",
        "states": ["Soluble", "TM_Helix"],
        "alphabet": list("ACDEFGHIKLMNPQRSTVWY"),
        "start_prob": {"Soluble": 0.8, "TM_Helix": 0.2},
        "trans_prob": {
            "Soluble": {"Soluble": 0.92, "TM_Helix": 0.08},
            "TM_Helix": {"Soluble": 0.08, "TM_Helix": 0.92},
        },
        "emit_prob": {
            "Soluble": {
                "A": 0.07, "C": 0.02, "D": 0.07, "E": 0.08, "F": 0.03,
                "G": 0.07, "H": 0.03, "I": 0.03, "K": 0.08, "L": 0.05,
                "M": 0.02, "N": 0.06, "P": 0.06, "Q": 0.06, "R": 0.07,
                "S": 0.08, "T": 0.06, "V": 0.04, "W": 0.01, "Y": 0.03,
            },
            "TM_Helix": {
                "A": 0.10, "C": 0.02, "D": 0.01, "E": 0.01, "F": 0.09,
                "G": 0.07, "H": 0.01, "I": 0.13, "K": 0.01, "L": 0.18,
                "M": 0.04, "N": 0.01, "P": 0.02, "Q": 0.01, "R": 0.01,
                "S": 0.04, "T": 0.05, "V": 0.13, "W": 0.03, "Y": 0.03,
            },
        },
        "sample_seq": "MKKDDEEKKNQRSVLILVLILVLLFAIVVLLIGILKKEEEDDRRKKNNQSTVLLAVILVGLIFVLLAIKKDRR",
    },
    "dishonest_casino": {
        "name": "Non-Bio: Dishonest Casino (Fair vs Loaded Die)",
        "domain": "sandbox",
        "states": ["Fair", "Loaded"],
        "alphabet": ["1", "2", "3", "4", "5", "6"],
        "start_prob": {"Fair": 0.85, "Loaded": 0.15},
        "trans_prob": {
            "Fair": {"Fair": 0.95, "Loaded": 0.05},
            "Loaded": {"Fair": 0.10, "Loaded": 0.90},
        },
        "emit_prob": {
            "Fair": {"1": 1/6, "2": 1/6, "3": 1/6, "4": 1/6, "5": 1/6, "6": 1/6},
            "Loaded": {"1": 0.10, "2": 0.10, "3": 0.10, "4": 0.10, "5": 0.10, "6": 0.50},
        },
        "sample_seq": "1 3 5 2 4 1 6 6 6 3 6 6 6 6 2 6 6 5 1 2 4 3 1 5 2 6 6 6 6 6 1 3",
    },
    "weather_mood": {
        "name": "Non-Bio: Weather Inference (Sunny/Rainy from Walk/Shop/Clean)",
        "domain": "sandbox",
        "states": ["Sunny", "Rainy"],
        "alphabet": ["WALK", "SHOP", "CLEAN"],
        "start_prob": {"Sunny": 0.6, "Rainy": 0.4},
        "trans_prob": {
            "Sunny": {"Sunny": 0.75, "Rainy": 0.25},
            "Rainy": {"Sunny": 0.30, "Rainy": 0.70},
        },
        "emit_prob": {
            "Sunny": {"WALK": 0.60, "SHOP": 0.30, "CLEAN": 0.10},
            "Rainy": {"WALK": 0.10, "SHOP": 0.35, "CLEAN": 0.55},
        },
        "sample_seq": "WALK WALK SHOP CLEAN CLEAN CLEAN SHOP WALK WALK WALK CLEAN CLEAN",
    },
    "market_regime": {
        "name": "Non-Bio: Quantitative Finance (Bull / Bear Market Regime)",
        "domain": "sandbox",
        "states": ["Bull", "Bear"],
        "alphabet": ["UP", "FLAT", "DOWN"],
        "start_prob": {"Bull": 0.7, "Bear": 0.3},
        "trans_prob": {
            "Bull": {"Bull": 0.88, "Bear": 0.12},
            "Bear": {"Bull": 0.15, "Bear": 0.85},
        },
        "emit_prob": {
            "Bull": {"UP": 0.60, "FLAT": 0.25, "DOWN": 0.15},
            "Bear": {"UP": 0.15, "FLAT": 0.25, "DOWN": 0.60},
        },
        "sample_seq": "UP UP FLAT UP UP DOWN DOWN DOWN FLAT DOWN DOWN UP UP FLAT UP UP",
    },
}


def _tokenize_obs(sequence: str) -> list[str]:
    s = sequence.strip().upper()
    if not s:
        return []
    if " " in s or "," in s:
        return [tok for tok in s.replace(",", " ").split() if tok]
    return [ch for ch in s if ch.isalnum()]


def _log(x: float) -> float:
    return math.log(max(x, EPS))


def _normalize_row(row: dict[str, float]) -> dict[str, float]:
    total = sum(max(0.0, v) for v in row.values())
    if total <= 0:
        u = 1.0 / max(len(row), 1)
        return {k: u for k in row}
    return {k: max(0.0, v) / total for k, v in row.items()}


def viterbi_decode(
    sequence: str,
    states: list[str],
    start_prob: dict[str, float],
    trans_prob: dict[str, dict[str, float]],
    emit_prob: dict[str, dict[str, float]],
) -> dict[str, Any]:
    """Viterbi algorithm in log-space returning most probable path and full trellis table."""
    seq = _tokenize_obs(sequence)
    if not seq:
        raise ValueError("Input observation sequence is empty.")

    T = len(seq)
    dp: list[dict[str, float]] = [{} for _ in range(T)]
    bp: list[dict[str, str]] = [{} for _ in range(T)]

    for s in states:
        em = emit_prob.get(s, {}).get(seq[0], EPS)
        dp[0][s] = _log(start_prob.get(s, EPS)) + _log(em)
        bp[0][s] = ""

    for t in range(1, T):
        obs = seq[t]
        for s in states:
            em = _log(emit_prob.get(s, {}).get(obs, EPS))
            best_val = -1e18
            best_prev = states[0]
            for ps in states:
                val = dp[t - 1][ps] + _log(trans_prob.get(ps, {}).get(s, EPS)) + em
                if val > best_val:
                    best_val = val
                    best_prev = ps
            dp[t][s] = best_val
            bp[t][s] = best_prev

    best_last = max(states, key=lambda s: dp[T - 1][s])
    best_log_prob = dp[T - 1][best_last]

    path = [""] * T
    path[T - 1] = best_last
    for t in range(T - 1, 0, -1):
        path[t - 1] = bp[t][path[t]]

    sep = " " if any(len(x) > 1 for x in seq) else ""
    segments = []
    if path:
        seg_start = 0
        for i in range(1, T + 1):
            if i == T or path[i] != path[seg_start]:
                segments.append({
                    "state": path[seg_start],
                    "start": seg_start + 1,
                    "end": i,
                    "length": i - seg_start,
                    "subsequence": sep.join(seq[seg_start:i]),
                })
                seg_start = i

    trellis = [
        {
            "t": t + 1,
            "obs": seq[t],
            "chosen_state": path[t],
            "scores": {s: round(dp[t][s], 3) for s in states},
            "backptr": {s: bp[t][s] for s in states},
        }
        for t in range(min(T, 80))
    ]

    return {
        "sequence": sep.join(seq),
        "tokens": seq,
        "viterbi_path": path,
        "log_probability": round(best_log_prob, 4),
        "segments": segments,
        "trellis": trellis,
    }


def forward_backward(
    sequence: str,
    states: list[str],
    start_prob: dict[str, float],
    trans_prob: dict[str, dict[str, float]],
    emit_prob: dict[str, dict[str, float]],
) -> dict[str, Any]:
    """Scaled Forward-Backward algorithm returning log-likelihood and posterior probabilities."""
    seq = _tokenize_obs(sequence)
    if not seq:
        raise ValueError("Input observation sequence is empty.")
    T = len(seq)

    alpha: list[dict[str, float]] = [{} for _ in range(T)]
    scales: list[float] = [0.0] * T

    c0 = 0.0
    for s in states:
        val = start_prob.get(s, EPS) * emit_prob.get(s, {}).get(seq[0], EPS)
        alpha[0][s] = val
        c0 += val
    c0 = max(c0, EPS)
    scales[0] = 1.0 / c0
    for s in states:
        alpha[0][s] *= scales[0]

    for t in range(1, T):
        obs = seq[t]
        ct = 0.0
        for s in states:
            acc = sum(alpha[t - 1][ps] * trans_prob.get(ps, {}).get(s, EPS) for ps in states)
            val = acc * emit_prob.get(s, {}).get(obs, EPS)
            alpha[t][s] = val
            ct += val
        ct = max(ct, EPS)
        scales[t] = 1.0 / ct
        for s in states:
            alpha[t][s] *= scales[t]

    log_likelihood = -sum(math.log(max(sc, EPS)) for sc in scales)

    beta: list[dict[str, float]] = [{} for _ in range(T)]
    for s in states:
        beta[T - 1][s] = scales[T - 1]
    for t in range(T - 2, -1, -1):
        obs_next = seq[t + 1]
        for s in states:
            acc = sum(
                trans_prob.get(s, {}).get(ns, EPS)
                * emit_prob.get(ns, {}).get(obs_next, EPS)
                * beta[t + 1][ns]
                for ns in states
            )
            beta[t][s] = acc * scales[t]

    posterior: list[dict[str, float]] = []
    for t in range(T):
        raw = {s: alpha[t][s] * beta[t][s] for s in states}
        tot = sum(raw.values()) or EPS
        posterior.append({s: round(raw[s] / tot, 4) for s in states})

    return {
        "tokens": seq,
        "states": states,
        "log_likelihood": round(log_likelihood, 4),
        "posterior": posterior,
        "alpha": alpha,
        "beta": beta,
        "scales": scales,
    }


def baum_welch_train(
    sequences: list[str],
    states: list[str],
    alphabet: list[str],
    max_iter: int = 30,
    seed: int = 42,
) -> dict[str, Any]:
    """Baum-Welch EM parameter learning for HMM from unlabeled sequences."""
    seqs_tok = [_tokenize_obs(s) for s in sequences if s.strip()]
    seqs_tok = [s for s in seqs_tok if s]
    if not seqs_tok:
        raise ValueError("Provide at least one training sequence.")
    if not alphabet:
        alphabet = sorted({tok for s in seqs_tok for tok in s})

    rng = random.Random(seed)
    start_prob = _normalize_row({s: 0.5 + rng.random() for s in states})
    trans_prob = {
        s: _normalize_row({ns: (2.0 if s == ns else 0.5) + rng.random() for ns in states})
        for s in states
    }
    emit_prob = {
        s: _normalize_row({sym: 0.5 + rng.random() for sym in alphabet})
        for s in states
    }

    ll_history: list[float] = []
    for _ in range(max_iter):
        start_acc = {s: 1e-4 for s in states}
        trans_num = {s: {ns: 1e-4 for ns in states} for s in states}
        trans_den = {s: 1e-4 * len(states) for s in states}
        emit_num = {s: {sym: 1e-4 for sym in alphabet} for s in states}
        emit_den = {s: 1e-4 * len(alphabet) for s in states}
        total_ll = 0.0

        for tok_seq in seqs_tok:
            seq_str = " ".join(tok_seq) if any(len(x) > 1 for x in tok_seq) else "".join(tok_seq)
            fb = forward_backward(seq_str, states, start_prob, trans_prob, emit_prob)
            total_ll += fb["log_likelihood"]
            alpha = fb["alpha"]
            beta = fb["beta"]
            gamma = fb["posterior"]
            T = len(tok_seq)

            for s in states:
                start_acc[s] += gamma[0][s]
                for t in range(T):
                    sym = tok_seq[t]
                    if sym in emit_num[s]:
                        emit_num[s][sym] += gamma[t][s]
                    emit_den[s] += gamma[t][s]

            for t in range(T - 1):
                obs_next = tok_seq[t + 1]
                xi_sum = 0.0
                xi_tmp = {}
                for s in states:
                    for ns in states:
                        val = (
                            alpha[t][s]
                            * trans_prob[s][ns]
                            * emit_prob[ns].get(obs_next, EPS)
                            * beta[t + 1][ns]
                        )
                        xi_tmp[(s, ns)] = val
                        xi_sum += val
                xi_sum = max(xi_sum, EPS)
                for s in states:
                    trans_den[s] += gamma[t][s]
                    for ns in states:
                        trans_num[s][ns] += xi_tmp[(s, ns)] / xi_sum

        start_prob = _normalize_row(start_acc)
        trans_prob = {s: _normalize_row({ns: trans_num[s][ns] / trans_den[s] for ns in states}) for s in states}
        emit_prob = {s: _normalize_row({sym: emit_num[s][sym] / emit_den[s] for sym in alphabet}) for s in states}

        ll_history.append(round(total_ll, 4))
        if len(ll_history) >= 2 and abs(ll_history[-1] - ll_history[-2]) < 1e-4:
            break

    return {
        "states": states,
        "alphabet": alphabet,
        "iterations": len(ll_history),
        "log_likelihood_history": ll_history,
        "learned_start": {k: round(v, 4) for k, v in start_prob.items()},
        "learned_trans": {s: {ns: round(v, 4) for ns, v in row.items()} for s, row in trans_prob.items()},
        "learned_emit": {s: {sym: round(v, 4) for sym, v in row.items()} for s, row in emit_prob.items()},
    }


def build_profile_hmm(aligned_sequences: list[str], query: str = "") -> dict[str, Any]:
    """Build a Match/Insert/Delete Profile HMM from an MSA and optionally score a query sequence."""
    seqs = [s.strip().upper() for s in aligned_sequences if s.strip()]
    if len(seqs) < 2:
        raise ValueError("Need at least 2 aligned sequences of equal length.")
    L = len(seqs[0])
    if any(len(s) != L for s in seqs):
        raise ValueError("All aligned sequences must have identical length.")

    n_seqs = len(seqs)
    match_cols = [
        col for col in range(L)
        if sum(1 for s in seqs if s[col] != "-") / n_seqs >= 0.5
    ]
    if not match_cols:
        match_cols = list(range(L))

    alphabet = sorted({ch for s in seqs for ch in s if ch != "-"}) or list("ACGT")
    match_emissions: list[dict[str, float]] = []
    for col in match_cols:
        counts = {sym: 0.5 for sym in alphabet}
        for s in seqs:
            ch = s[col]
            if ch in counts:
                counts[ch] += 1.0
        match_emissions.append({k: round(v, 4) for k, v in _normalize_row(counts).items()})

    result: dict[str, Any] = {
        "num_match_states": len(match_cols),
        "match_columns": [c + 1 for c in match_cols],
        "alphabet": alphabet,
        "match_emissions": match_emissions,
    }

    if query.strip():
        q = "".join(ch for ch in query.strip().upper() if ch.isalpha())
        M = len(match_cols)
        dp = [[-1e9] * (len(q) + 1) for _ in range(M + 1)]
        dp[0][0] = 0.0
        gap_pen = -2.0
        for i in range(1, M + 1):
            dp[i][0] = dp[i - 1][0] + gap_pen
        for j in range(1, len(q) + 1):
            dp[0][j] = dp[0][j - 1] + gap_pen
        bg = 1.0 / max(len(alphabet), 1)
        for i in range(1, M + 1):
            em = match_emissions[i - 1]
            for j in range(1, len(q) + 1):
                p = em.get(q[j - 1], EPS)
                lod = math.log2(max(p, EPS) / bg)
                dp[i][j] = max(
                    dp[i - 1][j - 1] + lod,
                    dp[i - 1][j] + gap_pen,
                    dp[i][j - 1] + gap_pen,
                )
        result["query_log_odds_score"] = round(dp[M][len(q)], 3)

    return result

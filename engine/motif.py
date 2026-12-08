"""De novo motif discovery: Gibbs Sampling (with step trace) and EM across Bio & general text."""

from __future__ import annotations

import math
import random
from typing import Any


def _detect_alphabet(seqs: list[str]) -> list[str]:
    chars = {ch for s in seqs for ch in s}
    if chars.issubset({"A", "C", "G", "T", "U", "N"}):
        return ["A", "C", "G", "T"]
    return sorted(chars) if len(chars) > 4 else ["A", "C", "G", "T"]


def _build_pwm_and_ic(
    instances: list[str],
    alphabet: list[str],
    bg: dict[str, float],
    pseudocount: float = 0.5,
) -> tuple[list[dict[str, float]], list[dict[str, float]], float, list[float]]:
    W = len(instances[0])
    N = len(instances)
    A = len(alphabet)
    pwm: list[dict[str, float]] = []
    logo: list[dict[str, float]] = []
    col_ic: list[float] = []
    total_ic = 0.0

    for j in range(W):
        counts = {sym: pseudocount for sym in alphabet}
        for inst in instances:
            ch = inst[j]
            if ch in counts:
                counts[ch] += 1.0
        denom = N + A * pseudocount
        probs = {sym: counts[sym] / denom for sym in alphabet}
        pwm.append({sym: round(p, 4) for sym, p in probs.items()})

        entropy = -sum(p * math.log2(p) for p in probs.values() if p > 0)
        ic = max(0.0, math.log2(max(A, 2)) - entropy)
        col_ic.append(round(ic, 3))
        total_ic += ic
        logo.append({sym: round(p * ic, 4) for sym, p in probs.items()})

    return pwm, logo, round(total_ic, 3), col_ic


def gibbs_motif_sampler(
    sequences: list[str],
    motif_width: int = 8,
    iterations: int = 200,
    restarts: int = 3,
    pseudocount: float = 0.5,
    seed: int = 42,
    raw_text: bool = False,
) -> dict[str, Any]:
    """Gibbs Sampler for de novo motif discovery with per-iteration predictive-update trace."""
    if raw_text:
        seqs = [s.strip().upper().replace(" ", "_") for s in sequences if s.strip()]
    else:
        seqs = ["".join(ch for ch in s.strip().upper().replace("U", "T") if ch.isalpha()) for s in sequences if s.strip()]
    if len(seqs) < 2:
        raise ValueError("Provide at least 2 sequences/strings for Gibbs motif sampling.")
    min_len = min(len(s) for s in seqs)
    W = max(3, min(motif_width, min_len))
    alphabet = _detect_alphabet(seqs)
    A = len(alphabet)

    bg_counts = {sym: 1.0 for sym in alphabet}
    total_chars = A * 1.0
    for s in seqs:
        for ch in s:
            if ch in bg_counts:
                bg_counts[ch] += 1.0
                total_chars += 1.0
    bg = {sym: bg_counts[sym] / total_chars for sym in alphabet}

    rng = random.Random(seed)
    N = len(seqs)

    best_overall_ic = -1.0
    best_starts: list[int] = []
    best_ic_trace: list[float] = []
    best_step_trace: list[dict[str, Any]] = []

    for _ in range(restarts):
        starts = [rng.randint(0, len(s) - W) for s in seqs]
        ic_trace: list[float] = []
        step_trace: list[dict[str, Any]] = []
        best_run_ic = -1.0
        best_run_starts = list(starts)

        for it in range(iterations):
            z = it % N
            other_inst = [seqs[i][starts[i] : starts[i] + W] for i in range(N) if i != z]

            profile: list[dict[str, float]] = []
            denom = (N - 1) + A * pseudocount
            for j in range(W):
                c = {sym: pseudocount for sym in alphabet}
                for inst in other_inst:
                    ch = inst[j]
                    if ch in c:
                        c[ch] += 1.0
                profile.append({sym: c[sym] / denom for sym in alphabet})

            seq_z = seqs[z]
            weights: list[float] = []
            for pos in range(len(seq_z) - W + 1):
                sub = seq_z[pos : pos + W]
                ratio = 1.0
                for j, ch in enumerate(sub):
                    p_m = profile[j].get(ch, 1e-4)
                    p_b = max(bg.get(ch, 1.0 / A), 1e-4)
                    ratio *= p_m / p_b
                weights.append(max(ratio, 1e-12))

            tot_w = sum(weights)
            probs = [w / tot_w for w in weights]
            r = rng.random() * tot_w
            cum = 0.0
            chosen = 0
            for pos, w in enumerate(weights):
                cum += w
                if cum >= r:
                    chosen = pos
                    break
            starts[z] = chosen

            if it < 24:
                cur_inst = [seqs[i][starts[i] : starts[i] + W] for i in range(N)]
                _, _, cur_ic, _ = _build_pwm_and_ic(cur_inst, alphabet, bg, pseudocount)
                step_trace.append({
                    "iteration": it + 1,
                    "held_out_seq": z + 1,
                    "chosen_start_1based": chosen + 1,
                    "chosen_window": seq_z[chosen : chosen + W],
                    "position_probs": [round(p, 4) for p in probs[:60]],
                    "ic_bits": cur_ic,
                })

            if it % max(1, iterations // 40) == 0 or it == iterations - 1:
                cur_inst = [seqs[i][starts[i] : starts[i] + W] for i in range(N)]
                _, _, cur_ic, _ = _build_pwm_and_ic(cur_inst, alphabet, bg, pseudocount)
                ic_trace.append(cur_ic)
                if cur_ic > best_run_ic:
                    best_run_ic = cur_ic
                    best_run_starts = list(starts)

        if best_run_ic > best_overall_ic:
            best_overall_ic = best_run_ic
            best_starts = best_run_starts
            best_ic_trace = ic_trace
            best_step_trace = step_trace

    instances = [seqs[i][best_starts[i] : best_starts[i] + W] for i in range(N)]
    pwm, logo, total_ic, col_ic = _build_pwm_and_ic(instances, alphabet, bg, pseudocount)
    consensus = "".join(max(col.items(), key=lambda x: x[1])[0] for col in pwm)

    sites = []
    for i, inst in enumerate(instances):
        llr = sum(
            math.log2(max(pwm[j].get(ch, 1e-4), 1e-4) / max(bg.get(ch, 1.0 / A), 1e-4))
            for j, ch in enumerate(inst)
        )
        sites.append({
            "sequence_index": i + 1,
            "start": best_starts[i] + 1,
            "end": best_starts[i] + W,
            "site": inst,
            "llr_bits": round(llr, 2),
        })

    return {
        "algorithm": "Gibbs Sampler",
        "motif_width": W,
        "consensus": consensus,
        "total_information_bits": total_ic,
        "column_ic": col_ic,
        "alphabet": alphabet,
        "pwm": pwm,
        "logo": logo,
        "sites": sites,
        "ic_history": best_ic_trace,
        "step_trace": best_step_trace,
    }


def em_motif_finder(
    sequences: list[str],
    motif_width: int = 8,
    iterations: int = 40,
    seed: int = 42,
    raw_text: bool = False,
) -> dict[str, Any]:
    """MEME-style Expectation-Maximization (OOPS) motif discovery."""
    if raw_text:
        seqs = [s.strip().upper().replace(" ", "_") for s in sequences if s.strip()]
    else:
        seqs = ["".join(ch for ch in s.strip().upper().replace("U", "T") if ch.isalpha()) for s in sequences if s.strip()]
    if len(seqs) < 2:
        raise ValueError("Provide at least 2 sequences for EM motif discovery.")
    W = max(3, min(motif_width, min(len(s) for s in seqs)))
    alphabet = _detect_alphabet(seqs)
    A = len(alphabet)

    rng = random.Random(seed)
    s0 = seqs[0]
    seed_pos = rng.randint(0, len(s0) - W)
    seed_sub = s0[seed_pos : seed_pos + W]
    pwm = [
        {sym: (0.7 if sym == ch else 0.3 / max(A - 1, 1)) for sym in alphabet}
        for ch in seed_sub
    ]

    bg = {sym: 1.0 / A for sym in alphabet}
    ic_history: list[float] = []

    for _ in range(iterations):
        Z: list[list[float]] = []
        for s in seqs:
            scores = []
            for j in range(len(s) - W + 1):
                sub = s[j : j + W]
                p = 1.0
                for k, ch in enumerate(sub):
                    p *= max(pwm[k].get(ch, 1e-4), 1e-4)
                scores.append(p)
            tot = sum(scores) or 1e-12
            Z.append([x / tot for x in scores])

        new_pwm = []
        for k in range(W):
            counts = {sym: 0.25 for sym in alphabet}
            for idx, s in enumerate(seqs):
                for j, z_ij in enumerate(Z[idx]):
                    ch = s[j + k]
                    if ch in counts:
                        counts[ch] += z_ij
            tot = sum(counts.values())
            new_pwm.append({sym: counts[sym] / tot for sym in alphabet})
        pwm = new_pwm

        best_starts = [max(range(len(z)), key=lambda j: z[j]) for z in Z]
        inst = [seqs[i][best_starts[i] : best_starts[i] + W] for i in range(len(seqs))]
        _, _, cur_ic, _ = _build_pwm_and_ic(inst, alphabet, bg)
        ic_history.append(cur_ic)

    best_starts = [
        max(
            range(len(s) - W + 1),
            key=lambda j: sum(math.log2(max(pwm[k].get(s[j + k], 1e-4), 1e-4)) for k in range(W)),
        )
        for s in seqs
    ]
    instances = [seqs[i][best_starts[i] : best_starts[i] + W] for i in range(len(seqs))]
    pwm_out, logo, total_ic, col_ic = _build_pwm_and_ic(instances, alphabet, bg)
    consensus = "".join(max(col.items(), key=lambda x: x[1])[0] for col in pwm_out)
    sites = [
        {
            "sequence_index": i + 1,
            "start": best_starts[i] + 1,
            "end": best_starts[i] + W,
            "site": instances[i],
            "llr_bits": round(sum(math.log2(max(pwm_out[k].get(instances[i][k], 1e-4), 1e-4) * A) for k in range(W)), 2),
        }
        for i in range(len(seqs))
    ]
    return {
        "algorithm": "Expectation Maximization (MEME-style)",
        "motif_width": W,
        "consensus": consensus,
        "total_information_bits": total_ic,
        "column_ic": col_ic,
        "alphabet": alphabet,
        "pwm": pwm_out,
        "logo": logo,
        "sites": sites,
        "ic_history": ic_history,
    }

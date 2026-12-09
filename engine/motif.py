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


def generate_planted_motif_benchmark(
    n_seqs: int = 24,
    seq_len: int = 80,
    planted_motif: str = "TATAWAWR",
    mutation_rate: float = 0.10,
    seed: int = 42,
) -> dict[str, Any]:
    """Generate synthetic DNA promoter sequences with a planted mutated IUPAC motif."""
    iupac = {"A": "A", "C": "C", "G": "G", "T": "T", "W": "AT", "R": "AG", "Y": "CT", "S": "GC", "M": "AC", "K": "GT"}
    bases = ["A", "C", "G", "T"]
    weights = [0.28, 0.22, 0.22, 0.28]
    rng = random.Random(seed)
    motif = "".join(ch for ch in planted_motif.strip().upper() if ch in iupac) or "TATAWAWR"
    w = len(motif)
    L = max(w + 10, seq_len)
    sequences: list[str] = []
    true_positions: list[int] = []
    for _ in range(max(2, n_seqs)):
        seq_arr = rng.choices(bases, weights=weights, k=L)
        pos = rng.randint(0, L - w)
        true_positions.append(pos + 1)
        for j, code in enumerate(motif):
            if rng.random() < mutation_rate:
                seq_arr[pos + j] = rng.choice(bases)
            else:
                seq_arr[pos + j] = rng.choice(list(iupac.get(code, code)))
        sequences.append("".join(seq_arr))
    return {"planted_motif": motif, "sequences": sequences, "true_positions_1based": true_positions}


def _compute_log_odds_and_l(
    instances: list[str],
    pwm: list[dict[str, float]],
    bg: dict[str, float],
    alphabet: list[str],
) -> tuple[list[dict[str, float]], float]:
    """Compute base-2 log-odds PWM log2(Q(w)/P(w)) and global score L(a1..an)."""
    W = len(pwm)
    A = len(alphabet)
    log_odds: list[dict[str, float]] = []
    for j in range(W):
        row = {}
        for sym in alphabet:
            q_val = max(pwm[j].get(sym, 1e-6), 1e-6)
            b_val = max(bg.get(sym, 1.0 / A), 1e-6)
            row[sym] = round(math.log2(q_val / b_val), 3)
        log_odds.append(row)

    total_l = 0.0
    for inst in instances:
        for j, ch in enumerate(inst):
            q_val = max(pwm[j].get(ch, 1e-6), 1e-6)
            b_val = max(bg.get(ch, 1.0 / A), 1e-6)
            total_l += math.log2(q_val / b_val)
    return log_odds, round(total_l, 4)


def _build_first_iter_breakdown(
    seqs: list[str],
    starts: list[int],
    held_idx: int,
    W: int,
    alphabet: list[str],
    bg: dict[str, float],
    pseudocount: float,
    profile: list[dict[str, float]],
    weights: list[float],
    probs: list[float],
) -> dict[str, Any]:
    """Build exact Step-1 manual-trace tables: raw counts, +pseudocount formulas, and window Q/P weights."""
    N = len(seqs)
    A = len(alphabet)
    alignments = []
    bg0 = {sym: 0 for sym in alphabet}
    raw_pos = [{sym: 0 for sym in alphabet} for _ in range(W)]

    for i, seq in enumerate(seqs):
        pos = starts[i]
        if i == held_idx:
            alignments.append({"seq_index": i + 1, "excluded": True, "sequence": seq})
            continue
        motif = seq[pos : pos + W]
        alignments.append({
            "seq_index": i + 1,
            "excluded": False,
            "prefix": seq[:pos],
            "motif": motif,
            "suffix": seq[pos + W :],
        })
        for j, ch in enumerate(motif):
            if ch in raw_pos[j]:
                raw_pos[j][ch] += 1
        for ch in seq[:pos] + seq[pos + W :]:
            if ch in bg0:
                bg0[ch] += 1

    prob_derivations = []
    alpha_str = f"{pseudocount:g}"
    alpha_tot_str = f"{A * pseudocount:g}"
    for j in range(W):
        col_tot = sum(raw_pos[j].values())
        terms = [
            f"P({sym})=({raw_pos[j][sym]}+{alpha_str})/({col_tot}+{alpha_tot_str})={profile[j].get(sym, 0.0):.4f}"
            for sym in alphabet[:8]
        ]
        prob_derivations.append({"pos": j + 1, "formula": ", ".join(terms)})

    seq_z = seqs[held_idx]
    window_math = []
    cum = 0.0
    max_win = min(len(weights), 36)
    for pos in range(max_win):
        seg = seq_z[pos : pos + W]
        q_terms, p_terms = [], []
        q_val, p_val = 1.0, 1.0
        for j, ch in enumerate(seg):
            qp = profile[j].get(ch, 1e-4)
            pp = max(bg.get(ch, 1.0 / A), 1e-4)
            q_terms.append(f"{qp:.3f}")
            p_terms.append(f"{pp:.3f}")
            q_val *= qp
            p_val *= pp
        cum += probs[pos]
        window_math.append({
            "pos_0based": pos,
            "pos_1based": pos + 1,
            "segment": seg,
            "q_formula": " * ".join(q_terms),
            "q_val": round(q_val, 8),
            "p_formula": " * ".join(p_terms),
            "p_val": round(p_val, 8),
            "weight_qp": round(weights[pos], 4),
            "norm_prob": round(probs[pos], 4),
            "cum_prob": round(cum, 4),
        })

    return {
        "held_out_seq_index": held_idx + 1,
        "alignments": alignments,
        "raw_count_matrix": {"bg0": bg0, "positions": raw_pos},
        "prob_derivations": prob_derivations,
        "window_math": window_math,
    }


def gibbs_motif_sampler(
    sequences: list[str],
    motif_width: int = 8,
    iterations: int = 200,
    restarts: int = 5,
    pseudocount: float = 0.5,
    seed: int = 42,
    raw_text: bool = False,
    patience: int = 50,
    annealing: bool = False,
    target_motif: str = "",
) -> dict[str, Any]:
    """Gibbs Sampler for de novo motif discovery with full math derivation, patience early-stopping, and phase-shift moves."""
    if raw_text:
        seqs = [s.strip().upper().replace(" ", "_") for s in sequences if s.strip()]
    else:
        seqs = ["".join(ch for ch in s.strip().upper().replace("U", "T") if ch.isalpha()) for s in sequences if s.strip()]
    if len(seqs) < 2:
        raise ValueError("Provide at least 2 sequences/strings for Gibbs motif sampling.")
    min_len = min(len(s) for s in seqs)
    clean_target = "".join(ch for ch in target_motif.strip().upper() if ch.isalpha())
    eff_width = len(clean_target) if clean_target else motif_width
    W = max(3, min(eff_width, min_len))
    alphabet = _detect_alphabet(seqs)
    A = len(alphabet)
    alpha = max(0.05, float(pseudocount))

    bg_counts = {sym: alpha for sym in alphabet}
    total_chars = A * alpha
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
    first_breakdown: dict[str, Any] | None = None
    early_stopped_restarts = 0
    phase_shifts_accepted = 0

    for _ in range(max(1, restarts)):
        starts = [rng.randint(0, len(s) - W) for s in seqs]
        ic_trace: list[float] = []
        step_trace: list[dict[str, Any]] = []
        best_run_ic = -1.0
        best_run_starts = list(starts)
        patience_counter = 0

        for it in range(iterations):
            beta = (0.5 + 1.0 * (it / max(iterations - 1, 1))) if annealing else 1.0
            z = it % N
            other_inst = [seqs[i][starts[i] : starts[i] + W] for i in range(N) if i != z]

            profile: list[dict[str, float]] = []
            denom = (N - 1) + A * alpha
            for j in range(W):
                c = {sym: alpha for sym in alphabet}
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
                if annealing:
                    ratio = max(ratio, 1e-12) ** beta
                weights.append(max(ratio, 1e-12))

            tot_w = sum(weights)
            probs = [w / tot_w for w in weights]

            if first_breakdown is None:
                first_breakdown = _build_first_iter_breakdown(
                    seqs, starts, z, W, alphabet, bg, alpha, profile, weights, probs
                )

            r = rng.random() * tot_w
            cum = 0.0
            chosen = 0
            for pos, w in enumerate(weights):
                cum += w
                if cum >= r:
                    chosen = pos
                    break
            starts[z] = chosen

            # Periodic +/-1 global phase-shift move when annealing is enabled to escape register local optima
            if annealing and (it + 1) % 20 == 0:
                cur_ic_pre = _build_pwm_and_ic([seqs[i][starts[i] : starts[i] + W] for i in range(N)], alphabet, bg, alpha)[2]
                for shift in (-1, 1):
                    cand = [max(0, min(len(seqs[i]) - W, starts[i] + shift)) for i in range(N)]
                    cand_ic = _build_pwm_and_ic([seqs[i][cand[i] : cand[i] + W] for i in range(N)], alphabet, bg, alpha)[2]
                    if cand_ic > cur_ic_pre + 1e-6:
                        starts = cand
                        cur_ic_pre = cand_ic
                        phase_shifts_accepted += 1

            cur_inst = [seqs[i][starts[i] : starts[i] + W] for i in range(N)]
            cur_pwm, _, cur_ic, _ = _build_pwm_and_ic(cur_inst, alphabet, bg, alpha)

            if it < 24:
                step_trace.append({
                    "iteration": it + 1,
                    "held_out_seq": z + 1,
                    "chosen_start_1based": chosen + 1,
                    "chosen_window": seq_z[chosen : chosen + W],
                    "position_probs": [round(p, 4) for p in probs[:60]],
                    "ic_bits": cur_ic,
                    "beta": round(beta, 2),
                })

            if cur_ic > best_run_ic + 1e-6:
                best_run_ic = cur_ic
                best_run_starts = list(starts)
                patience_counter = 0
            else:
                patience_counter += 1

            if it % max(1, iterations // 40) == 0 or it == iterations - 1:
                ic_trace.append(cur_ic)

            if it >= 24 and patience > 0 and patience_counter >= patience:
                early_stopped_restarts += 1
                if not ic_trace or ic_trace[-1] != cur_ic:
                    ic_trace.append(cur_ic)
                break

        if best_run_ic > best_overall_ic:
            best_overall_ic = best_run_ic
            best_starts = best_run_starts
            best_ic_trace = ic_trace
            best_step_trace = step_trace

    instances = [seqs[i][best_starts[i] : best_starts[i] + W] for i in range(N)]
    pwm, logo, total_ic, col_ic = _build_pwm_and_ic(instances, alphabet, bg, alpha)
    log_odds_matrix, convergence_score_l = _compute_log_odds_and_l(instances, pwm, bg, alphabet)
    consensus = "".join(max(col.items(), key=lambda x: x[1])[0] for col in pwm)

    sites = []
    match_pcts = []
    for i, inst in enumerate(instances):
        llr = sum(
            math.log2(max(pwm[j].get(ch, 1e-4), 1e-4) / max(bg.get(ch, 1.0 / A), 1e-4))
            for j, ch in enumerate(inst)
        )
        site_row: dict[str, Any] = {
            "sequence_index": i + 1,
            "start": best_starts[i] + 1,
            "end": best_starts[i] + W,
            "site": inst,
            "llr_bits": round(llr, 2),
        }
        if clean_target and len(clean_target) == W:
            pct = round(100.0 * sum(1 for a, b in zip(inst, clean_target) if a == b) / W, 1)
            site_row["target_match_pct"] = pct
            match_pcts.append(pct)
        sites.append(site_row)

    target_comparison = None
    if clean_target and len(clean_target) == W:
        cons_pct = round(100.0 * sum(1 for a, b in zip(consensus, clean_target) if a == b) / W, 1)
        target_comparison = {
            "target_motif": clean_target,
            "consensus_match_pct": cons_pct,
            "mean_site_match_pct": round(sum(match_pcts) / max(len(match_pcts), 1), 1),
        }

    return {
        "algorithm": "Gibbs Sampler" + (" (Annealed + Phase-Shift)" if annealing else ""),
        "motif_width": W,
        "pseudocount": alpha,
        "consensus": consensus,
        "total_information_bits": total_ic,
        "convergence_score_l": convergence_score_l,
        "column_ic": col_ic,
        "alphabet": alphabet,
        "background_probs": {sym: round(bg[sym], 4) for sym in alphabet},
        "pwm": pwm,
        "log_odds_matrix": log_odds_matrix,
        "logo": logo,
        "sites": sites,
        "ic_history": best_ic_trace,
        "step_trace": best_step_trace,
        "first_iter_breakdown": first_breakdown,
        "early_stopped_restarts": early_stopped_restarts,
        "phase_shifts_accepted": phase_shifts_accepted,
        "target_comparison": target_comparison,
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
    log_odds_matrix, convergence_score_l = _compute_log_odds_and_l(instances, pwm_out, bg, alphabet)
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
        "convergence_score_l": convergence_score_l,
        "column_ic": col_ic,
        "alphabet": alphabet,
        "background_probs": {sym: round(bg[sym], 4) for sym in alphabet},
        "pwm": pwm_out,
        "log_odds_matrix": log_odds_matrix,
        "logo": logo,
        "sites": sites,
        "ic_history": ic_history,
    }

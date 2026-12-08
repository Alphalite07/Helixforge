"""Protein Design (Inverse Folding Sequence Optimization) & Velocity-Verlet Molecular Dynamics (MD)."""

from __future__ import annotations

import math
import random
from typing import Any

from .matrices import BLOSUM62_ORDER, CHOU_FASMAN, KYTE_DOOLITTLE


def inverse_folding_design(
    target_ss: str = "CCHHHHHHHHHCCCCEEEEECCCCEEEEECCCC",
    steps: int = 1000,
    seed: int = 42,
) -> dict[str, Any]:
    """ProteinMPNN-inspired Simulated Annealing sequence design matching target secondary structure & core stability."""
    ss = "".join(ch for ch in target_ss.strip().upper() if ch in ("H", "E", "C"))
    if len(ss) < 6:
        raise ValueError("Target secondary structure must be at least 6 residues (H/E/C).")

    rng = random.Random(seed)
    L = len(ss)
    aas = list(BLOSUM62_ORDER)
    seq = [rng.choice(aas) for _ in range(L)]

    def score_seq(s: list[str]) -> float:
        total = 0.0
        net_q = 0
        for i, aa in enumerate(s):
            pa, pb, pt = CHOU_FASMAN[aa]
            sec = ss[i]
            if sec == "H":
                total += 2.2 * (pa - 1.0) - (1.5 if aa == "P" else 0.0)
            elif sec == "E":
                total += 2.2 * (pb - 1.0)
            else:
                total += 1.6 * (pt - 1.0)
            # Core vs surface patterning: alternating hydrophobicity in strands, amphipathic in helices
            kd = KYTE_DOOLITTLE[aa]
            if sec == "E" and i % 2 == 0:
                total += 0.35 * kd
            elif sec == "H" and (i % 4 in (0, 3)):
                total += 0.30 * kd
            elif sec == "C":
                total -= 0.25 * max(0.0, kd)  # keep loops polar/soluble
            if aa in ("K", "R"):
                net_q += 1
            elif aa in ("D", "E"):
                net_q -= 1
            if i > 0 and s[i] == s[i - 1]:
                total -= 0.6  # avoid homopolymer runs
        # Mild solubility penalty for extreme net charge
        total -= 0.15 * abs(net_q)
        return total

    cur_s = score_seq(seq)
    best_seq = list(seq)
    best_s = cur_s
    trace = []
    sample_every = max(1, steps // 50)

    for step in range(steps):
        T = 1.5 * ((0.03 / 1.5) ** (step / max(steps - 1, 1)))
        pos = rng.randrange(L)
        old_aa = seq[pos]
        new_aa = rng.choice(aas)
        if new_aa == old_aa:
            continue
        seq[pos] = new_aa
        new_s = score_seq(seq)
        dS = new_s - cur_s
        if dS >= 0 or rng.random() < math.exp(dS / max(T, 1e-6)):
            cur_s = new_s
            if cur_s > best_s:
                best_s = cur_s
                best_seq = list(seq)
        else:
            seq[pos] = old_aa
        if step % sample_every == 0 or step == steps - 1:
            trace.append({"step": step, "score": round(cur_s, 3), "best_score": round(best_s, 3)})

    designed = "".join(best_seq)
    ss_match = 0
    for i, aa in enumerate(best_seq):
        pa, pb, pt = CHOU_FASMAN[aa]
        pred = "H" if (pa > pb and pa > pt and pa > 1.0) else ("E" if (pb > pa and pb > pt and pb > 1.0) else "C")
        if pred == ss[i]:
            ss_match += 1

    return {
        "target_ss": ss,
        "designed_sequence": designed,
        "length": L,
        "design_score": round(best_s, 3),
        "ss_compatibility_pct": round(100.0 * ss_match / L, 1),
        "trace": trace,
    }


def simulate_verlet_md(
    n_particles: int = 16,
    temperature: float = 1.0,
    steps: int = 200,
    seed: int = 42,
) -> dict[str, Any]:
    """2D Velocity-Verlet Molecular Dynamics of a bonded polymer + solvent under Lennard-Jones forces."""
    N = max(6, min(n_particles, 32))
    steps = max(40, min(steps, 400))
    rng = random.Random(seed)
    box = 14.0
    dt = 0.012

    # Place bonded polymer chain in center
    pos = [[3.0 + (i % 6) * 1.3, 4.0 + (i // 6) * 1.4] for i in range(N)]
    vel = [[rng.gauss(0.0, math.sqrt(temperature)) for _ in range(2)] for _ in range(N)]
    # Remove center-of-mass drift
    vx_m = sum(v[0] for v in vel) / N
    vy_m = sum(v[1] for v in vel) / N
    vel = [[v[0] - vx_m, v[1] - vy_m] for v in vel]

    def forces_and_pe(coords: list[list[float]]) -> tuple[list[list[float]], float]:
        f = [[0.0, 0.0] for _ in range(N)]
        pe = 0.0
        # Harmonic backbone bonds between consecutive residues
        k_bond = 40.0
        r0 = 1.25
        for i in range(N - 1):
            dx = coords[i + 1][0] - coords[i][0]
            dy = coords[i + 1][1] - coords[i][1]
            r = max(0.2, math.hypot(dx, dy))
            pe += 0.5 * k_bond * (r - r0) ** 2
            fmag = k_bond * (r - r0) / r
            fx, fy = fmag * dx, fmag * dy
            f[i][0] += fx
            f[i][1] += fy
            f[i + 1][0] -= fx
            f[i + 1][1] -= fy

        # Non-bonded Lennard-Jones (softened core for numerical stability)
        for i in range(N):
            for j in range(i + 2, N):
                dx = coords[i][0] - coords[j][0]
                dy = coords[i][1] - coords[j][1]
                r2 = max(0.64, dx * dx + dy * dy)
                if r2 < 9.0:
                    inv2 = 1.0 / r2
                    inv6 = inv2 ** 3
                    inv12 = inv6 * inv6
                    pe += 4.0 * (inv12 - inv6)
                    f_scal = 24.0 * (2.0 * inv12 - inv6) * inv2
                    f_scal = max(-80.0, min(80.0, f_scal))
                    f[i][0] += f_scal * dx
                    f[i][1] += f_scal * dy
                    f[j][0] -= f_scal * dx
                    f[j][1] -= f_scal * dy

        # Reflective soft box wall
        for i in range(N):
            for d in (0, 1):
                if coords[i][d] < 1.0:
                    pe += 20.0 * (1.0 - coords[i][d]) ** 2
                    f[i][d] += 40.0 * (1.0 - coords[i][d])
                elif coords[i][d] > box - 1.0:
                    pe += 20.0 * (coords[i][d] - (box - 1.0)) ** 2
                    f[i][d] -= 40.0 * (coords[i][d] - (box - 1.0))
        return f, pe

    f_cur, pe_cur = forces_and_pe(pos)
    energy_trace = []
    sample_every = max(1, steps // 60)

    for st in range(steps):
        for i in range(N):
            pos[i][0] += vel[i][0] * dt + 0.5 * f_cur[i][0] * dt * dt
            pos[i][1] += vel[i][1] * dt + 0.5 * f_cur[i][1] * dt * dt
        f_new, pe_cur = forces_and_pe(pos)
        ke = 0.0
        for i in range(N):
            vel[i][0] += 0.5 * (f_cur[i][0] + f_new[i][0]) * dt
            vel[i][1] += 0.5 * (f_cur[i][1] + f_new[i][1]) * dt
            ke += 0.5 * (vel[i][0] ** 2 + vel[i][1] ** 2)
        f_cur = f_new

        if st % sample_every == 0 or st == steps - 1:
            energy_trace.append({
                "step": st,
                "kinetic": round(ke, 2),
                "potential": round(pe_cur, 2),
                "total": round(ke + pe_cur, 2),
            })

    return {
        "n_particles": N,
        "box_size": box,
        "steps": steps,
        "final_positions": [[round(p[0], 3), round(p[1], 3)] for p in pos],
        "energy_trace": energy_trace,
    }

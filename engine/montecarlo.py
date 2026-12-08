"""Monte Carlo simulations: HP Lattice Protein Folding, Gillespie SSA, and Bayesian MCMC."""

from __future__ import annotations

import math
import random
from typing import Any


def _hp_energy(coords: list[tuple[int, int]], hp_seq: str) -> tuple[int, list[list[int]]]:
    """Count non-adjacent H-H topological contacts (energy = -contacts)."""
    pos_to_idx = {c: i for i, c in enumerate(coords)}
    contacts = 0
    contact_pairs: list[list[int]] = []
    for i, (x, y) in enumerate(coords):
        if hp_seq[i] != "H":
            continue
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            j = pos_to_idx.get((x + dx, y + dy))
            if j is not None and j > i + 1 and hp_seq[j] == "H":
                contacts += 1
                contact_pairs.append([i, j])
    return -contacts, contact_pairs


def hp_lattice_folding_mc(
    hp_or_aa_seq: str,
    steps: int = 1500,
    temp_start: float = 2.5,
    temp_end: float = 0.25,
    seed: int = 42,
) -> dict[str, Any]:
    """2D HP Lattice Protein Folding using Metropolis-Hastings Monte Carlo with Simulated Annealing."""
    raw = "".join(ch for ch in hp_or_aa_seq.strip().upper() if ch.isalpha())
    if len(raw) < 4:
        raise ValueError("Sequence length must be at least 4.")

    # Convert amino acids to HP if not already strictly H/P
    hydrophobic = set("AVILMFYWCG")
    if set(raw).issubset({"H", "P"}):
        hp_seq = raw
    else:
        hp_seq = "".join("H" if ch in hydrophobic else "P" for ch in raw)

    N = len(hp_seq)
    rng = random.Random(seed)
    coords: list[tuple[int, int]] = [(i, 0) for i in range(N)]
    cur_e, cur_contacts = _hp_energy(coords, hp_seq)
    best_coords = list(coords)
    best_e = cur_e
    best_contacts = list(cur_contacts)

    energy_trace: list[dict[str, Any]] = []
    accepted = 0
    sample_every = max(1, steps // 60)

    for step in range(steps):
        frac = step / max(steps - 1, 1)
        T = temp_start * ((temp_end / max(temp_start, 1e-6)) ** frac)

        # Pivot move around residue k (rotate tail 90, -90, or 180 deg)
        k = rng.randint(1, N - 2)
        px, py = coords[k]
        rot = rng.choice((1, 2, 3))  # *90 deg
        new_coords = list(coords[: k + 1])
        occupied = set(new_coords)
        valid = True
        for i in range(k + 1, N):
            dx, dy = coords[i][0] - px, coords[i][1] - py
            if rot == 1:
                nx, ny = px - dy, py + dx
            elif rot == 2:
                nx, ny = px - dx, py - dy
            else:
                nx, ny = px + dy, py - dx
            if (nx, ny) in occupied:
                valid = False
                break
            occupied.add((nx, ny))
            new_coords.append((nx, ny))

        if not valid:
            if step % sample_every == 0:
                energy_trace.append({"step": step, "energy": cur_e, "best_energy": best_e, "temp": round(T, 3)})
            continue

        new_e, new_contacts = _hp_energy(new_coords, hp_seq)
        dE = new_e - cur_e
        if dE <= 0 or rng.random() < math.exp(-dE / max(T, 1e-6)):
            coords = new_coords
            cur_e = new_e
            cur_contacts = new_contacts
            accepted += 1
            if cur_e < best_e:
                best_e = cur_e
                best_coords = list(coords)
                best_contacts = list(new_contacts)

        if step % sample_every == 0 or step == steps - 1:
            energy_trace.append({"step": step, "energy": cur_e, "best_energy": best_e, "temp": round(T, 3)})

    # Center coordinates for clean display
    min_x = min(x for x, _ in best_coords)
    min_y = min(y for _, y in best_coords)
    norm_coords = [[x - min_x, y - min_y] for x, y in best_coords]

    return {
        "hp_sequence": hp_seq,
        "original_sequence": raw,
        "steps": steps,
        "acceptance_rate": round(accepted / max(steps, 1), 3),
        "best_energy": best_e,
        "hh_contacts": len(best_contacts),
        "contact_pairs": best_contacts,
        "coordinates": norm_coords,
        "energy_trace": energy_trace,
    }


def gillespie_ssa(
    model: str = "gene_expression",
    t_max: float = 50.0,
    seed: int = 42,
    params: dict[str, float] | None = None,
) -> dict[str, Any]:
    """Gillespie Stochastic Simulation Algorithm for biochemical/gene networks."""
    rng = random.Random(seed)
    p = params or {}

    if model == "gene_expression":
        # mRNA + Protein stochastic bursting
        species = ["mRNA", "Protein"]
        state = {"mRNA": int(p.get("mRNA0", 0)), "Protein": int(p.get("Protein0", 0))}
        k_tx = float(p.get("k_tx", 2.0))
        k_tl = float(p.get("k_tl", 5.0))
        d_m = float(p.get("d_m", 0.5))
        d_p = float(p.get("d_p", 0.1))

        def propensities(st: dict[str, int]) -> list[tuple[float, dict[str, int]]]:
            return [
                (k_tx, {"mRNA": 1}),
                (d_m * st["mRNA"], {"mRNA": -1}),
                (k_tl * st["mRNA"], {"Protein": 1}),
                (d_p * st["Protein"], {"Protein": -1}),
            ]
    elif model == "toggle_switch":
        # Mutual repression genetic toggle switch (Repressor A vs Repressor B)
        species = ["Repressor_A", "Repressor_B"]
        state = {"Repressor_A": int(p.get("A0", 15)), "Repressor_B": int(p.get("B0", 5))}
        alpha = float(p.get("alpha", 18.0))
        K = float(p.get("K", 12.0))
        n = float(p.get("hill_n", 2.5))
        deg = float(p.get("deg", 0.35))

        def propensities(st: dict[str, int]) -> list[tuple[float, dict[str, int]]]:
            a, b = st["Repressor_A"], st["Repressor_B"]
            prod_a = alpha / (1.0 + (b / K) ** n)
            prod_b = alpha / (1.0 + (a / K) ** n)
            return [
                (prod_a, {"Repressor_A": 1}),
                (deg * a, {"Repressor_A": -1}),
                (prod_b, {"Repressor_B": 1}),
                (deg * b, {"Repressor_B": -1}),
            ]
    else:
        # SIR stochastic epidemic / viral kinetics
        species = ["Susceptible", "Infected", "Recovered"]
        state = {
            "Susceptible": int(p.get("S0", 180)),
            "Infected": int(p.get("I0", 5)),
            "Recovered": int(p.get("R0", 0)),
        }
        beta = float(p.get("beta", 0.004))
        gamma = float(p.get("gamma", 0.2))

        def propensities(st: dict[str, int]) -> list[tuple[float, dict[str, int]]]:
            return [
                (beta * st["Susceptible"] * st["Infected"], {"Susceptible": -1, "Infected": 1}),
                (gamma * st["Infected"], {"Infected": -1, "Recovered": 1}),
            ]

    t = 0.0
    trajectory: list[dict[str, Any]] = [{"t": 0.0, **state}]
    max_events = 8000
    events = 0
    while t < t_max and events < max_events:
        props = propensities(state)
        a0 = sum(rate for rate, _ in props)
        if a0 <= 1e-12:
            break
        u1 = max(rng.random(), 1e-12)
        dt = -math.log(u1) / a0
        t += dt
        if t > t_max:
            break
        u2 = rng.random() * a0
        cum = 0.0
        for rate, delta in props:
            cum += rate
            if cum >= u2:
                for sp, dv in delta.items():
                    state[sp] = max(0, state[sp] + dv)
                break
        events += 1
        if events % max(1, 1) == 0:
            trajectory.append({"t": round(t, 3), **state})

    # Downsample trajectory cleanly if very long
    if len(trajectory) > 150:
        step = len(trajectory) // 150
        trajectory = trajectory[::step] + [trajectory[-1]]

    return {
        "model": model,
        "species": species,
        "t_max": t_max,
        "total_events": events,
        "final_state": state,
        "trajectory": trajectory,
    }


def mcmc_jukes_cantor(
    seq1: str,
    seq2: str,
    samples: int = 1200,
    burn_in: int = 250,
    seed: int = 42,
) -> dict[str, Any]:
    """Metropolis-Hastings Bayesian MCMC posterior estimation of Jukes-Cantor evolutionary distance d."""
    s1 = seq1.strip().upper()
    s2 = seq2.strip().upper()
    L = min(len(s1), len(s2))
    if L < 5:
        raise ValueError("Sequences must be at least 5 bp long.")
    s1, s2 = s1[:L], s2[:L]
    diffs = sum(1 for a, b in zip(s1, s2) if a != b)
    same = L - diffs

    def log_posterior(d: float) -> float:
        if d <= 1e-5 or d >= 3.0:
            return -1e18
        p_diff = 0.75 * (1.0 - math.exp(-4.0 * d / 3.0))
        p_same = 1.0 - p_diff
        # Exponential prior(rate=1) + binomial likelihood
        return same * math.log(max(p_same, 1e-12)) + diffs * math.log(max(p_diff, 1e-12)) - d

    rng = random.Random(seed)
    cur_d = max(0.02, min(1.5, diffs / L))
    cur_lp = log_posterior(cur_d)
    chain: list[float] = []
    accepted = 0

    for i in range(samples + burn_in):
        prop_d = cur_d + rng.gauss(0.0, 0.05)
        prop_lp = log_posterior(prop_d)
        if prop_lp - cur_lp >= math.log(max(rng.random(), 1e-12)):
            cur_d = prop_d
            cur_lp = prop_lp
            if i >= burn_in:
                accepted += 1
        if i >= burn_in:
            chain.append(round(cur_d, 4))

    mean_d = sum(chain) / len(chain)
    sorted_c = sorted(chain)
    ci_low = sorted_c[int(0.025 * len(sorted_c))]
    ci_high = sorted_c[int(0.975 * len(sorted_c))]

    # Histogram bins
    lo, hi = min(sorted_c), max(sorted_c)
    bins = 16
    width = max((hi - lo) / bins, 1e-4)
    hist = [0] * bins
    for val in chain:
        idx = min(bins - 1, int((val - lo) / width))
        hist[idx] += 1

    return {
        "length": L,
        "differences": diffs,
        "p_distance": round(diffs / L, 4),
        "posterior_mean_d": round(mean_d, 4),
        "credible_interval_95": [ci_low, ci_high],
        "acceptance_rate": round(accepted / samples, 3),
        "trace": chain[:: max(1, len(chain) // 120)],
        "histogram": [
            {"bin_center": round(lo + (b + 0.5) * width, 4), "count": hist[b]}
            for b in range(bins)
        ],
    }

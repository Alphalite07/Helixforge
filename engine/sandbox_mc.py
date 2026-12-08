"""Non-Bio & General Algorithm Monte Carlo / MCMC Sandboxes: TSP Annealing, 2D Ising, Pi Dartboard, 2D MCMC."""

from __future__ import annotations

import math
import random
from typing import Any


def tsp_simulated_annealing(
    cities: list[list[float]] | None = None,
    num_cities: int = 20,
    steps: int = 2500,
    temp_start: float = 120.0,
    temp_end: float = 0.2,
    seed: int = 42,
) -> dict[str, Any]:
    """Solve Travelling Salesman Problem using Simulated Annealing with 2-opt edge swaps."""
    rng = random.Random(seed)
    if not cities or len(cities) < 4:
        pts = [[round(rng.uniform(8, 92), 2), round(rng.uniform(8, 92), 2)] for _ in range(max(5, num_cities))]
    else:
        pts = [[float(c[0]), float(c[1])] for c in cities]

    n = len(pts)
    dist = [
        [math.hypot(pts[i][0] - pts[j][0], pts[i][1] - pts[j][1]) for j in range(n)]
        for i in range(n)
    ]

    def tour_len(t: list[int]) -> float:
        return sum(dist[t[i]][t[(i + 1) % n]] for i in range(n))

    tour = list(range(n))
    rng.shuffle(tour)
    initial_tour = list(tour)
    initial_length = tour_len(tour)

    cur_len = initial_length
    best_tour = list(tour)
    best_len = cur_len
    trace: list[dict[str, Any]] = []
    accepted = 0
    sample_every = max(1, steps // 60)

    for step in range(steps):
        frac = step / max(steps - 1, 1)
        T = temp_start * ((temp_end / max(temp_start, 1e-6)) ** frac)

        i = rng.randint(0, n - 2)
        j = rng.randint(i + 1, n - 1)
        if i == 0 and j == n - 1:
            continue

        # 2-opt delta evaluation
        a, b = tour[i - 1], tour[i]
        c, d = tour[j], tour[(j + 1) % n]
        delta = (dist[a][c] + dist[b][d]) - (dist[a][b] + dist[c][d])

        if delta <= 0 or rng.random() < math.exp(-delta / max(T, 1e-6)):
            tour[i : j + 1] = reversed(tour[i : j + 1])
            cur_len += delta
            accepted += 1
            if cur_len < best_len:
                best_len = cur_len
                best_tour = list(tour)

        if step % sample_every == 0 or step == steps - 1:
            trace.append({
                "step": step,
                "length": round(cur_len, 2),
                "best_length": round(best_len, 2),
                "temp": round(T, 2),
            })

    return {
        "cities": pts,
        "initial_tour": initial_tour,
        "initial_length": round(initial_length, 2),
        "best_tour": best_tour,
        "best_length": round(best_len, 2),
        "improvement_pct": round(100.0 * (initial_length - best_len) / max(initial_length, 1e-6), 1),
        "acceptance_rate": round(accepted / max(steps, 1), 3),
        "trace": trace,
    }


def ising_model_2d(
    size: int = 24,
    temperature: float = 2.27,
    sweeps: int = 80,
    seed: int = 42,
) -> dict[str, Any]:
    """2D Ising Ferromagnet Metropolis Monte Carlo simulation (Tc = 2 / ln(1+sqrt(2)) ~ 2.269)."""
    L = max(8, min(size, 40))
    T = max(0.2, min(temperature, 6.0))
    rng = random.Random(seed)
    grid = [[rng.choice((-1, 1)) for _ in range(L)] for _ in range(L)]

    # Precompute Boltzmann factors for positive dE in {4, 8}
    boltz = {4: math.exp(-4.0 / T), 8: math.exp(-8.0 / T)}
    mag_trace: list[dict[str, Any]] = []
    n_spins = L * L

    for sw in range(sweeps):
        for _ in range(n_spins):
            i = rng.randrange(L)
            j = rng.randrange(L)
            s = grid[i][j]
            nb = (
                grid[(i + 1) % L][j]
                + grid[(i - 1) % L][j]
                + grid[i][(j + 1) % L]
                + grid[i][(j - 1) % L]
            )
            dE = 2 * s * nb
            if dE <= 0 or rng.random() < boltz.get(dE, math.exp(-dE / T)):
                grid[i][j] = -s

        if sw % max(1, sweeps // 40) == 0 or sw == sweeps - 1:
            mag = abs(sum(sum(row) for row in grid)) / n_spins
            energy = 0.0
            for r in range(L):
                for c in range(L):
                    energy -= grid[r][c] * (grid[(r + 1) % L][c] + grid[r][(c + 1) % L])
            mag_trace.append({
                "sweep": sw + 1,
                "abs_magnetization": round(mag, 3),
                "energy_per_spin": round(energy / n_spins, 3),
            })

    return {
        "size": L,
        "temperature": T,
        "critical_temp": 2.269,
        "phase": "Ordered Ferromagnetic (T < Tc)" if T < 2.269 else "Disordered Paramagnetic (T > Tc)",
        "final_magnetization": mag_trace[-1]["abs_magnetization"],
        "final_energy": mag_trace[-1]["energy_per_spin"],
        "grid": grid,
        "trace": mag_trace,
    }


def monte_carlo_pi(samples: int = 1200, seed: int = 42) -> dict[str, Any]:
    """Monte Carlo Pi estimation on unit square [-1, 1]^2."""
    N = max(50, min(samples, 5000))
    rng = random.Random(seed)
    points: list[list[Any]] = []
    inside = 0
    trace: list[dict[str, Any]] = []
    step = max(1, N // 60)

    for i in range(1, N + 1):
        x = rng.uniform(-1.0, 1.0)
        y = rng.uniform(-1.0, 1.0)
        hit = (x * x + y * y) <= 1.0
        if hit:
            inside += 1
        if i <= 1500:
            points.append([round(x, 3), round(y, 3), 1 if hit else 0])
        if i % step == 0 or i == N:
            est = 4.0 * inside / i
            trace.append({"n": i, "pi_est": round(est, 4), "error": round(abs(est - math.pi), 4)})

    pi_hat = 4.0 * inside / N
    return {
        "samples": N,
        "inside_circle": inside,
        "pi_estimate": round(pi_hat, 5),
        "true_pi": round(math.pi, 5),
        "abs_error": round(abs(pi_hat - math.pi), 5),
        "points": points,
        "trace": trace,
    }


def mcmc_2d_sampler(
    target: str = "banana",
    steps: int = 1200,
    step_size: float = 0.65,
    seed: int = 42,
) -> dict[str, Any]:
    """Metropolis-Hastings 2D MCMC sampler on non-Gaussian target densities (banana, bimodal, ring)."""
    steps = max(100, min(steps, 4000))
    rng = random.Random(seed)

    def log_density(x: float, y: float) -> float:
        if target == "bimodal":
            p1 = math.exp(-0.5 * (((x + 1.8) / 0.7) ** 2 + ((y + 1.2) / 0.7) ** 2))
            p2 = math.exp(-0.5 * (((x - 1.8) / 0.7) ** 2 + ((y - 1.2) / 0.7) ** 2))
            return math.log(max(p1 + p2, 1e-18))
        if target == "ring":
            r = math.hypot(x, y)
            return -0.5 * ((r - 2.4) / 0.35) ** 2
        # Rosenbrock banana
        return -0.5 * ((x / 1.4) ** 2 + ((y - 0.35 * (x ** 2 - 1.5)) / 0.55) ** 2)

    x, y = 0.0, 0.0
    cur_lp = log_density(x, y)
    samples: list[list[float]] = []
    rejected_pts: list[list[float]] = []
    accepted = 0

    for i in range(steps):
        px = x + rng.gauss(0.0, step_size)
        py = y + rng.gauss(0.0, step_size)
        prop_lp = log_density(px, py)
        if prop_lp - cur_lp >= math.log(max(rng.random(), 1e-12)):
            x, y = px, py
            cur_lp = prop_lp
            accepted += 1
        elif len(rejected_pts) < 400:
            rejected_pts.append([round(px, 3), round(py, 3)])
        if i >= steps // 10:
            samples.append([round(x, 3), round(y, 3)])

    return {
        "target": target,
        "steps": steps,
        "step_size": step_size,
        "acceptance_rate": round(accepted / steps, 3),
        "samples": samples[-1200:],
        "rejected": rejected_pts,
    }

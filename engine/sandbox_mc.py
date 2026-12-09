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


from engine.montecarlo import compute_mc_diagnostics


def mcmc_2d_sampler(
    target: str = "banana",
    steps: int = 1200,
    step_size: float = 0.65,
    n_chains: int = 4,
    seed: int = 42,
) -> dict[str, Any]:
    """Multi-chain Metropolis-Hastings 2D MCMC sampler with Split R-hat, Geyer ESS, and HPD diagnostics."""
    steps = max(120, min(steps, 4000))
    chains_count = max(2, min(n_chains, 6))
    rng = random.Random(seed)

    def log_density(x: float, y: float) -> float:
        if target == "bimodal":
            p1 = math.exp(-0.5 * (((x + 1.8) / 0.7) ** 2 + ((y + 1.2) / 0.7) ** 2))
            p2 = math.exp(-0.5 * (((x - 1.8) / 0.7) ** 2 + ((y - 1.2) / 0.7) ** 2))
            return math.log(max(p1 + p2, 1e-18))
        if target == "ring":
            r = math.hypot(x, y)
            return -0.5 * ((r - 2.4) / 0.35) ** 2
        return -0.5 * ((x / 1.4) ** 2 + ((y - 0.35 * (x ** 2 - 1.5)) / 0.55) ** 2)

    all_samples: list[list[float]] = []
    rejected_pts: list[list[float]] = []
    x_chains: list[list[float]] = []
    y_chains: list[list[float]] = []
    accepted = 0
    burn = steps // 5

    for c in range(chains_count):
        x = rng.uniform(-1.5, 1.5) if c > 0 else 0.0
        y = rng.uniform(-1.5, 1.5) if c > 0 else 0.0
        cur_lp = log_density(x, y)
        xc: list[float] = []
        yc: list[float] = []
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
            if i >= burn:
                xc.append(x)
                yc.append(y)
                all_samples.append([round(x, 3), round(y, 3)])
        x_chains.append(xc)
        y_chains.append(yc)

    dx = compute_mc_diagnostics(x_chains)
    dy = compute_mc_diagnostics(y_chains)
    stride = max(1, len(all_samples) // 1200)
    return {
        "target": target,
        "steps": steps,
        "n_chains": chains_count,
        "step_size": step_size,
        "acceptance_rate": round(accepted / (steps * chains_count), 3),
        "samples": all_samples[::stride][:1200],
        "rejected": rejected_pts,
        "diagnostics": {
            "rhat_x": dx["r_hat"],
            "rhat_y": dy["r_hat"],
            "ess_x": dx["ess"],
            "ess_y": dy["ess"],
            "hpd_x": dx["hpd"],
            "hpd_y": dy["hpd"],
            "acf_x_chains": [c[:45] for c in dx["acf_chains"]],
        },
    }


def mc_applications(
    mode: str = "integration",
    samples: int = 8000,
    integrand: str = "exp_neg_x2",
    dim: int = 2,
    n_walkers: int = 250,
    n_steps: int = 120,
    n_resamples: int = 2000,
    seed: int = 42,
) -> dict[str, Any]:
    """Classical & Geometric MC: Polar Region Hit-or-Miss, Antithetic Integration, Brownian Diffusion, Permutation/Bootstrap."""
    rng = random.Random(seed)
    N = max(100, min(samples, 40000))

    if mode == "region":
        # Hit-or-miss estimation on an arbitrary 3-lobed polar cardioid/flower region in [-1.2, 1.2]^2
        lo, hi = -1.2, 1.2
        box_area = (hi - lo) ** 2
        inside = 0
        pts: list[list[Any]] = []
        trace: list[dict[str, Any]] = []
        step = max(1, N // 60)
        for i in range(1, N + 1):
            x = rng.uniform(lo, hi)
            y = rng.uniform(lo, hi)
            theta = math.atan2(y, x)
            r_bound = 0.8 + 0.3 * math.cos(3.0 * theta)
            hit = (x * x + y * y) <= (r_bound * r_bound)
            if hit:
                inside += 1
            if i <= 1500:
                pts.append([round(x, 3), round(y, 3), 1 if hit else 0])
            if i % step == 0 or i == N:
                p_hat = inside / i
                trace.append({"n": i, "area_est": round(box_area * p_hat, 4)})
        p_hat = inside / N
        area = box_area * p_hat
        se = box_area * math.sqrt(p_hat * (1.0 - p_hat) / N)
        # Exact analytical area of r(theta)=a+b cos(3 theta) is pi*(a^2 + 0.5*b^2)
        exact_area = math.pi * (0.8 ** 2 + 0.5 * (0.3 ** 2))
        return {
            "mode": "region",
            "samples": N,
            "inside_count": inside,
            "area_estimate": round(area, 5),
            "std_error": round(se, 5),
            "exact_area": round(exact_area, 5),
            "points": pts,
            "trace": trace,
        }

    if mode == "diffusion":
        D_dim = max(1, min(dim, 3))
        W_cnt = max(20, min(n_walkers, 600))
        S_cnt = max(20, min(n_steps, 300))
        sigma = 0.5
        dt = 1.0
        msd = [0.0] * (S_cnt + 1)
        sample_paths: list[list[list[float]]] = []
        for w in range(W_cnt):
            pos = [0.0] * D_dim
            path = [[0.0, 0.0]] if w < 6 else None
            for t in range(1, S_cnt + 1):
                for d in range(D_dim):
                    pos[d] += rng.gauss(0.0, sigma)
                msd[t] += sum(c * c for c in pos)
                if path is not None:
                    path.append([round(pos[0], 3), round(pos[1] if D_dim > 1 else t * dt, 3)])
            if path is not None:
                sample_paths.append(path)
        msd = [round(v / W_cnt, 4) for v in msd]
        times = [t * dt for t in range(S_cnt + 1)]
        num = sum(times[t] * msd[t] for t in range(1, S_cnt + 1))
        den = sum(times[t] * times[t] for t in range(1, S_cnt + 1))
        slope = num / max(den, 1e-12)
        est_d = slope / (2.0 * D_dim)
        theo_d = (sigma * sigma) / (2.0 * dt)
        return {
            "mode": "diffusion",
            "dim": D_dim,
            "n_walkers": W_cnt,
            "n_steps": S_cnt,
            "estimated_d": round(est_d, 4),
            "theoretical_d": round(theo_d, 4),
            "times": times,
            "msd": msd,
            "theory_msd": [round(2.0 * D_dim * theo_d * t, 4) for t in times],
            "sample_paths": sample_paths,
        }

    if mode == "permutation":
        R_cnt = max(200, min(n_resamples, 6000))
        grp_a = [rng.gauss(10.0, 2.0) for _ in range(30)]
        grp_b = [rng.gauss(11.6, 2.0) for _ in range(30)]
        obs_diff = (sum(grp_b) / len(grp_b)) - (sum(grp_a) / len(grp_a))
        pooled = grp_a + grp_b
        n_a = len(grp_a)
        n_b = len(grp_b)
        null_diffs: list[float] = []
        boot_diffs: list[float] = []
        for _ in range(R_cnt):
            perm = list(pooled)
            rng.shuffle(perm)
            null_diffs.append((sum(perm[n_a:]) / n_b) - (sum(perm[:n_a]) / n_a))
            ba = [rng.choice(grp_a) for _ in range(n_a)]
            bb = [rng.choice(grp_b) for _ in range(n_b)]
            boot_diffs.append((sum(bb) / n_b) - (sum(ba) / n_a))
        exceed = sum(1 for d in null_diffs if abs(d) >= abs(obs_diff))
        p_val = (exceed + 1.0) / (R_cnt + 1.0)
        boot_sorted = sorted(boot_diffs)
        ci_lo = boot_sorted[int(0.025 * R_cnt)]
        ci_hi = boot_sorted[int(0.975 * R_cnt)]

        lo_h, hi_h = min(null_diffs), max(null_diffs)
        bins = 18
        bw = max((hi_h - lo_h) / bins, 1e-4)
        hist = [0] * bins
        for d in null_diffs:
            hist[min(bins - 1, int((d - lo_h) / bw))] += 1
        return {
            "mode": "permutation",
            "n_resamples": R_cnt,
            "observed_diff": round(obs_diff, 4),
            "p_value": round(p_val, 5),
            "bootstrap_ci_95": [round(ci_lo, 4), round(ci_hi, 4)],
            "histogram": [{"bin_center": round(lo_h + (b + 0.5) * bw, 3), "count": hist[b]} for b in range(bins)],
        }

    # Default: 1D Definite Integration comparing Crude MC vs Antithetic Variates
    if integrand == "sin_x":
        a, b, exact_val, label = 0.0, math.pi, 2.0, "int_0^pi sin(x) dx"
        fn = math.sin
    elif integrand == "x2_exp_x":
        a, b, exact_val, label = 0.0, 1.0, math.e - 2.0, "int_0^1 x^2 exp(x) dx"
        fn = lambda x: (x * x) * math.exp(x)
    else:
        a, b, exact_val, label = 0.0, 1.0, 0.746824, "int_0^1 exp(-x^2) dx"
        fn = lambda x: math.exp(-(x * x))

    width = b - a
    y_crude = [width * fn(a + width * rng.random()) for _ in range(N)]
    mean_c = sum(y_crude) / N
    var_c = sum((v - mean_c) ** 2 for v in y_crude) / max(N - 1, 1)
    se_c = math.sqrt(var_c / N)

    n_pairs = max(50, N // 2)
    y_anti = []
    for _ in range(n_pairs):
        u = rng.random()
        y_anti.append(0.5 * width * (fn(a + width * u) + fn(a + width * (1.0 - u))))
    mean_a = sum(y_anti) / n_pairs
    var_a = sum((v - mean_a) ** 2 for v in y_anti) / max(n_pairs - 1, 1)
    se_a = math.sqrt(var_a / n_pairs)
    vrf = (se_c ** 2) / max(se_a ** 2, 1e-18)

    trace_pts = []
    step_c = max(1, N // 55)
    run_c = 0.0
    run_a = 0.0
    for idx in range(N):
        run_c += y_crude[idx]
        p_idx = min(idx // 2, n_pairs - 1)
        if idx % 2 == 0 and (idx // 2) < n_pairs:
            run_a += y_anti[idx // 2]
        if (idx + 1) % step_c == 0 or idx == N - 1:
            trace_pts.append({
                "evals": idx + 1,
                "crude": round(run_c / (idx + 1), 5),
                "antithetic": round(run_a / max((idx // 2) + 1, 1), 5),
            })

    return {
        "mode": "integration",
        "integrand": label,
        "exact_value": round(exact_val, 6),
        "samples": N,
        "crude_estimate": round(mean_c, 5),
        "crude_se": round(se_c, 5),
        "antithetic_estimate": round(mean_a, 5),
        "antithetic_se": round(se_a, 5),
        "variance_reduction_factor": round(vrf, 2),
        "trace": trace_pts,
    }

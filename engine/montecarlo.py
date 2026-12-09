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


def _knuth_poisson(lam: float, rng: random.Random) -> int:
    """Exact Poisson(lam) random variate using Knuth (small lam) or normal approx (large lam)."""
    if lam <= 0.0:
        return 0
    if lam > 30.0:
        return max(0, int(round(rng.gauss(lam, math.sqrt(lam)))))
    L = math.exp(-lam)
    k = 0
    p = 1.0
    while True:
        k += 1
        p *= max(rng.random(), 1e-12)
        if p <= L:
            return k - 1


def autocorrelation_exact(chain: list[float], max_lag: int = 60) -> list[float]:
    """Compute normalized autocorrelation function rho(k) for lags k = 0..max_lag-1."""
    n = len(chain)
    if n < 2:
        return [1.0]
    mean = sum(chain) / n
    centered = [x - mean for x in chain]
    var0 = sum(c * c for c in centered)
    if var0 < 1e-15:
        return [1.0] * min(max_lag, n)
    limit = min(max_lag, n)
    acf = [1.0]
    for k in range(1, limit):
        cov = sum(centered[i] * centered[i + k] for i in range(n - k))
        acf.append(cov / var0)
    return acf


def compute_mc_diagnostics(chains: list[list[float]], alpha: float = 0.05) -> dict[str, Any]:
    """Compute Split-Chain Gelman-Rubin R-hat, Geyer's Initial Positive ESS, and 95% HPD interval."""
    valid_chains = [list(c) for c in chains if len(c) >= 6]
    if not valid_chains:
        return {"r_hat": 1.0, "ess": 0.0, "hpd": [0.0, 0.0], "acf": [1.0]}

    # Split each chain in half to detect both non-stationarity and poor mixing
    split_chains: list[list[float]] = []
    for c in valid_chains:
        half = len(c) // 2
        split_chains.append(c[:half])
        split_chains.append(c[half : 2 * half])

    n_split = len(split_chains[0])
    m_split = len(split_chains)
    means = [sum(sc) / n_split for sc in split_chains]
    vars_list = [sum((x - mu) ** 2 for x in sc) / max(n_split - 1, 1) for sc, mu in zip(split_chains, means)]
    W = sum(vars_list) / m_split
    if W < 1e-15:
        r_hat = 1.0
    else:
        grand_mean = sum(means) / m_split
        B = n_split * sum((mu - grand_mean) ** 2 for mu in means) / max(m_split - 1, 1)
        var_hat_plus = ((n_split - 1.0) / n_split) * W + (1.0 / n_split) * B
        r_hat = math.sqrt(max(var_hat_plus / W, 1.0))

    # Geyer's Initial Positive Sequence ESS across unsplit chains
    total_ess = 0.0
    acf_curves: list[list[float]] = []
    for c in valid_chains:
        acf = autocorrelation_exact(c, max_lag=min(120, len(c) - 1))
        acf_curves.append([round(v, 4) for v in acf[:60]])
        rho_sum = 0.0
        for k in range(1, len(acf) - 1, 2):
            pair = acf[k] + acf[k + 1]
            if pair < 0:
                break
            rho_sum += pair
        tau_int = max(1.0, 1.0 + 2.0 * rho_sum)
        total_ess += len(c) / tau_int

    # Highest Posterior Density (narrowest interval containing 1 - alpha of pooled mass)
    pooled = sorted(x for c in valid_chains for x in c)
    n_tot = len(pooled)
    n_inc = max(1, min(n_tot - 1, int(math.floor((1.0 - alpha) * n_tot))))
    best_width = float("inf")
    hpd_lo, hpd_hi = pooled[0], pooled[-1]
    for i in range(n_tot - n_inc):
        w = pooled[i + n_inc] - pooled[i]
        if w < best_width:
            best_width = w
            hpd_lo, hpd_hi = pooled[i], pooled[i + n_inc]

    return {
        "r_hat": round(r_hat, 4),
        "converged": r_hat < 1.05,
        "ess": round(total_ess, 1),
        "hpd": [round(hpd_lo, 4), round(hpd_hi, 4)],
        "acf_chains": acf_curves,
    }


def estimate_3d_volume_and_sasa(
    coords: list[list[float]],
    vdw_radius: float = 0.55,
    probe_radius: float = 0.35,
    n_vol_samples: int = 8000,
    n_sphere_points: int = 120,
    seed: int = 42,
) -> tuple[float, float, float]:
    """Hit-or-miss 3D Van der Waals Molecular Volume and Shrake-Rupley Monte Carlo SASA."""
    rng = random.Random(seed)
    pad = vdw_radius + probe_radius
    xs = [c[0] for c in coords]
    ys = [c[1] for c in coords]
    zs = [c[2] for c in coords]
    min_x, max_x = min(xs) - pad, max(xs) + pad
    min_y, max_y = min(ys) - pad, max(ys) + pad
    min_z, max_z = min(zs) - pad, max(zs) + pad
    box_vol = (max_x - min_x) * (max_y - min_y) * (max_z - min_z)

    r2 = vdw_radius * vdw_radius
    inside = 0
    for _ in range(n_vol_samples):
        px = rng.uniform(min_x, max_x)
        py = rng.uniform(min_y, max_y)
        pz = rng.uniform(min_z, max_z)
        for cx, cy, cz in coords:
            dx, dy, dz = px - cx, py - cy, pz - cz
            if dx * dx + dy * dy + dz * dz <= r2:
                inside += 1
                break
    p_hat = inside / max(n_vol_samples, 1)
    vol = box_vol * p_hat
    vol_se = box_vol * math.sqrt(p_hat * (1.0 - p_hat) / max(n_vol_samples, 1))

    # Shrake-Rupley Monte Carlo spherical shell probe points
    r_acc = vdw_radius + probe_radius
    r_acc2 = r_acc * r_acc
    sphere_area = 4.0 * math.pi * r_acc2
    total_sasa = 0.0
    n_res = len(coords)
    for i, (cx, cy, cz) in enumerate(coords):
        exposed = 0
        for _ in range(n_sphere_points):
            gx, gy, gz = rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)
            norm = math.sqrt(gx * gx + gy * gy + gz * gz) or 1.0
            tx, ty, tz = cx + r_acc * gx / norm, cy + r_acc * gy / norm, cz + r_acc * gz / norm
            blocked = False
            for j, (ox, oy, oz) in enumerate(coords):
                if j == i:
                    continue
                dx, dy, dz = tx - ox, ty - oy, tz - oz
                if dx * dx + dy * dy + dz * dz <= r_acc2 - 1e-9:
                    blocked = True
                    break
            if not blocked:
                exposed += 1
        total_sasa += sphere_area * (exposed / n_sphere_points)

    return round(vol, 2), round(total_sasa, 2), round(vol_se, 3)


def off_lattice_protein_remc(
    hp_or_aa_seq: str,
    n_replicas: int = 6,
    t_min: float = 0.15,
    t_max: float = 2.0,
    steps: int = 900,
    swap_interval: int = 20,
    seed: int = 42,
) -> dict[str, Any]:
    """3D Off-Lattice AB/HP Protein Folding via Replica Exchange MC (Parallel Tempering + Rodrigues Pivot + SASA)."""
    raw = "".join(ch for ch in hp_or_aa_seq.strip().upper() if ch.isalpha())
    if len(raw) < 4:
        raise ValueError("Sequence length must be at least 4.")
    hydrophobic = set("AVILMFYWCG")
    hp_seq = raw if set(raw).issubset({"H", "P"}) else "".join("H" if ch in hydrophobic else "P" for ch in raw)
    N = len(hp_seq)
    if N > 36:
        hp_seq = hp_seq[:36]
        N = 36

    rng = random.Random(seed)
    R = max(3, min(n_replicas, 10))
    n_steps = max(150, min(steps, 3000))
    k_bond = 30.0
    eps = 1.5
    ratio = (max(t_max, t_min + 0.05) / max(t_min, 0.05)) ** (1.0 / max(R - 1, 1))
    temperatures = [round(t_min * (ratio ** r), 4) for r in range(R)]
    betas = [1.0 / T for T in temperatures]

    def init_chain() -> list[list[float]]:
        coords = [[0.0, 0.0, 0.0]]
        ang = math.radians(35.0)
        ca, sa = math.cos(ang), math.sin(ang)
        for i in range(1, N):
            prev = coords[-1]
            coords.append([prev[0] + ca, prev[1] + sa * (1.0 if i % 2 == 0 else -1.0), prev[2] + 0.05 * rng.gauss(0.0, 1.0)])
        return coords

    def energy_of(coords: list[list[float]]) -> float:
        e_bond = 0.0
        for i in range(N - 1):
            dx = coords[i + 1][0] - coords[i][0]
            dy = coords[i + 1][1] - coords[i][1]
            dz = coords[i + 1][2] - coords[i][2]
            bl = math.sqrt(dx * dx + dy * dy + dz * dz)
            e_bond += 0.5 * k_bond * (bl - 1.0) ** 2
        e_lj = 0.0
        for i in range(N):
            hi = hp_seq[i] == "H"
            xi, yi, zi = coords[i]
            for j in range(i + 2, N):
                dx, dy, dz = xi - coords[j][0], yi - coords[j][1], zi - coords[j][2]
                d2 = max(dx * dx + dy * dy + dz * dz, 0.25)
                inv2 = 1.0 / d2
                inv6 = inv2 * inv2 * inv2
                c_ij = 1.0 if (hi and hp_seq[j] == "H") else -0.2
                e_lj += 4.0 * eps * (inv6 * inv6 - c_ij * inv6)
        return e_bond + e_lj

    def radius_gyr(coords: list[list[float]]) -> float:
        mx = sum(c[0] for c in coords) / N
        my = sum(c[1] for c in coords) / N
        mz = sum(c[2] for c in coords) / N
        return math.sqrt(sum((c[0] - mx) ** 2 + (c[1] - my) ** 2 + (c[2] - mz) ** 2 for c in coords) / N)

    def propose(coords: list[list[float]], step_scale: float) -> list[list[float]]:
        nc = [list(pt) for pt in coords]
        if rng.random() < 0.70 or N < 4:
            idx = rng.randrange(N)
            nc[idx][0] += rng.gauss(0.0, step_scale)
            nc[idx][1] += rng.gauss(0.0, step_scale)
            nc[idx][2] += rng.gauss(0.0, step_scale)
        else:
            piv = rng.randint(1, N - 2)
            ax, ay, az = rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)
            nrm = math.sqrt(ax * ax + ay * ay + az * az) or 1.0
            ax, ay, az = ax / nrm, ay / nrm, az / nrm
            th = rng.uniform(-0.35, 0.35) * step_scale / 0.18
            ct, st = math.cos(th), math.sin(th)
            ox, oy, oz = nc[piv]
            for i in range(piv + 1, N):
                vx, vy, vz = nc[i][0] - ox, nc[i][1] - oy, nc[i][2] - oz
                # Rodrigues' rotation formula: v_rot = v cos(t) + (k x v) sin(t) + k(k.v)(1-cos(t))
                kxv_x = ay * vz - az * vy
                kxv_y = az * vx - ax * vz
                kxv_z = ax * vy - ay * vx
                kdv = ax * vx + ay * vy + az * vz
                nc[i][0] = ox + vx * ct + kxv_x * st + ax * kdv * (1.0 - ct)
                nc[i][1] = oy + vy * ct + kxv_y * st + ay * kdv * (1.0 - ct)
                nc[i][2] = oz + vz * ct + kxv_z * st + az * kdv * (1.0 - ct)
        return nc

    replicas = [init_chain() for _ in range(R)]
    energies = [energy_of(c) for c in replicas]
    best_e = min(energies)
    best_coords = [list(pt) for pt in replicas[energies.index(best_e)]]

    e_hist = [[] for _ in range(R)]
    cold_hot_trace = []
    rg_trace = []
    sample_every = max(1, n_steps // 60)
    swap_attempts = 0
    swap_accepts = 0

    for step in range(n_steps):
        for r in range(R):
            scale = min(0.35, 0.12 * math.sqrt(temperatures[r] / temperatures[0]))
            prop = propose(replicas[r], scale)
            pe = energy_of(prop)
            dE = pe - energies[r]
            if dE <= 0.0 or rng.random() < math.exp(-betas[r] * dE):
                replicas[r] = prop
                energies[r] = pe
                if pe < best_e:
                    best_e = pe
                    best_coords = [list(pt) for pt in prop]
            if step >= n_steps // 2:
                e_hist[r].append(energies[r])

        if (step + 1) % swap_interval == 0:
            parity = ((step + 1) // swap_interval) % 2
            for r in range(parity, R - 1, 2):
                swap_attempts += 1
                delta = (betas[r] - betas[r + 1]) * (energies[r + 1] - energies[r])
                if delta >= 0.0 or rng.random() < math.exp(min(delta, 50.0)):
                    replicas[r], replicas[r + 1] = replicas[r + 1], replicas[r]
                    energies[r], energies[r + 1] = energies[r + 1], energies[r]
                    swap_accepts += 1

        if step % sample_every == 0 or step == n_steps - 1:
            cold_hot_trace.append({
                "step": step + 1,
                "cold_energy": round(energies[0], 3),
                "hot_energy": round(energies[-1], 3),
                "best_energy": round(best_e, 3),
            })
            rg_trace.append({"step": step + 1, "rg": round(radius_gyr(replicas[0]), 3)})

    heat_capacity = []
    for r in range(R):
        vals = e_hist[r] or [energies[r]]
        mu = sum(vals) / len(vals)
        var = sum((x - mu) ** 2 for x in vals) / max(len(vals), 1)
        heat_capacity.append({"temp": temperatures[r], "cv": round(var / (temperatures[r] ** 2), 3)})

    mol_vol, mol_sasa, vol_se = estimate_3d_volume_and_sasa(best_coords, seed=seed)
    return {
        "mode": "offlattice_3d_remc",
        "hp_sequence": hp_seq,
        "original_sequence": raw,
        "n_replicas": R,
        "steps": n_steps,
        "lowest_energy": round(best_e, 3),
        "final_rg": round(radius_gyr(best_coords), 3),
        "swap_acceptance_rate": round(swap_accepts / max(1, swap_attempts), 3),
        "molecular_volume": mol_vol,
        "volume_se": vol_se,
        "molecular_sasa": mol_sasa,
        "coordinates_3d": [[round(x, 3) for x in pt] for pt in best_coords],
        "cold_hot_trace": cold_hot_trace,
        "rg_trace": rg_trace,
        "heat_capacity": heat_capacity,
    }


def _compute_fano_factors(trajectory: list[dict[str, Any]], species: list[str]) -> dict[str, float]:
    """Compute steady-state Fano factor (Variance / Mean) over the second half of trajectory."""
    half = len(trajectory) // 2
    tail = trajectory[half:] or trajectory
    fano: dict[str, float] = {}
    for sp in species:
        vals = [float(pt.get(sp, 0.0)) for pt in tail]
        mu = sum(vals) / max(len(vals), 1)
        var = sum((v - mu) ** 2 for v in vals) / max(len(vals), 1)
        fano[sp] = round(var / mu, 3) if mu > 1e-9 else 0.0
    return fano


def gillespie_ssa(
    model: str = "gene_expression",
    t_max: float = 50.0,
    seed: int = 42,
    params: dict[str, float] | None = None,
    solver: str = "ssa",
) -> dict[str, Any]:
    """Gillespie Exact SSA & Hybrid Poisson Tau-Leaping with Fano factor burstiness diagnostics."""
    rng = random.Random(seed)
    p = params or {}

    if model == "telegraph_autoreg":
        species = ["G_off", "G_on", "mRNA", "Protein"]
        init_state = {
            "G_off": int(p.get("G_off0", 1)),
            "G_on": int(p.get("G_on0", 0)),
            "mRNA": int(p.get("mRNA0", 0)),
            "Protein": int(p.get("Protein0", 0)),
        }
        k_on = float(p.get("k_on", 0.15))
        k_off = float(p.get("k_off", 0.25))
        alpha = float(p.get("feedback_alpha", 0.01))
        k_tx = float(p.get("k_tx", 3.5))
        k_tl = float(p.get("k_tl", 2.0))
        d_m = float(p.get("d_m", 0.30))
        d_p = float(p.get("d_p", 0.08))

        def propensities(st: dict[str, int]) -> list[tuple[float, dict[str, int]]]:
            return [
                (k_on * st["G_off"], {"G_off": -1, "G_on": 1}),
                (k_off * (1.0 + alpha * st["Protein"]) * st["G_on"], {"G_off": 1, "G_on": -1}),
                (k_tx * st["G_on"], {"mRNA": 1}),
                (k_tl * st["mRNA"], {"Protein": 1}),
                (d_m * st["mRNA"], {"mRNA": -1}),
                (d_p * st["Protein"], {"Protein": -1}),
            ]
    elif model == "gene_expression":
        species = ["mRNA", "Protein"]
        init_state = {"mRNA": int(p.get("mRNA0", 0)), "Protein": int(p.get("Protein0", 0))}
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
        species = ["Repressor_A", "Repressor_B"]
        init_state = {"Repressor_A": int(p.get("A0", 15)), "Repressor_B": int(p.get("B0", 5))}
        alpha = float(p.get("alpha", 18.0))
        K = float(p.get("K", 12.0))
        n = float(p.get("hill_n", 2.5))
        deg = float(p.get("deg", 0.35))

        def propensities(st: dict[str, int]) -> list[tuple[float, dict[str, int]]]:
            a, b = st["Repressor_A"], st["Repressor_B"]
            return [
                (alpha / (1.0 + (b / K) ** n), {"Repressor_A": 1}),
                (deg * a, {"Repressor_A": -1}),
                (alpha / (1.0 + (a / K) ** n), {"Repressor_B": 1}),
                (deg * b, {"Repressor_B": -1}),
            ]
    else:
        species = ["Susceptible", "Infected", "Recovered"]
        init_state = {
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

    def _run_exact(sub_rng: random.Random) -> tuple[list[dict[str, Any]], dict[str, int], int]:
        st = dict(init_state)
        t = 0.0
        traj: list[dict[str, Any]] = [{"t": 0.0, **st}]
        events = 0
        while t < t_max and events < 8000:
            props = propensities(st)
            a0 = sum(rate for rate, _ in props)
            if a0 <= 1e-12:
                break
            dt = -math.log(max(sub_rng.random(), 1e-12)) / a0
            t += dt
            if t > t_max:
                break
            u2 = sub_rng.random() * a0
            cum = 0.0
            for rate, delta in props:
                cum += rate
                if cum >= u2:
                    for sp, dv in delta.items():
                        st[sp] = max(0, st[sp] + dv)
                    break
            events += 1
            traj.append({"t": round(t, 3), **st})
        if len(traj) > 160:
            step = len(traj) // 160
            traj = traj[::step] + [traj[-1]]
        return traj, st, events

    def _run_tau_leaping(sub_rng: random.Random, tau_step: float = 0.35) -> tuple[list[dict[str, Any]], dict[str, int], int]:
        st = dict(init_state)
        t = 0.0
        traj: list[dict[str, Any]] = [{"t": 0.0, **st}]
        leaps = 0
        while t < t_max and leaps < 4000:
            props = propensities(st)
            if model == "telegraph_autoreg":
                a_prom = props[0][0] + props[1][0]
                dt_sw = -math.log(max(sub_rng.random(), 1e-12)) / max(a_prom, 1e-12)
                dt = min(tau_step, dt_sw, t_max - t)
                for rate, delta in props[2:]:
                    k = _knuth_poisson(rate * dt, sub_rng)
                    if k > 0:
                        for sp, dv in delta.items():
                            st[sp] = max(0, st[sp] + k * dv)
                if dt == dt_sw and a_prom > 1e-12:
                    if st["G_off"] == 1:
                        st["G_off"], st["G_on"] = 0, 1
                    else:
                        st["G_off"], st["G_on"] = 1, 0
            else:
                dt = min(tau_step, t_max - t)
                for rate, delta in props:
                    k = _knuth_poisson(rate * dt, sub_rng)
                    if k > 0:
                        for sp, dv in delta.items():
                            st[sp] = max(0, st[sp] + k * dv)
            t += dt
            leaps += 1
            traj.append({"t": round(t, 3), **st})
        if len(traj) > 160:
            step = len(traj) // 160
            traj = traj[::step] + [traj[-1]]
        return traj, st, leaps

    tau_traj = None
    tau_fano = None
    if solver == "tau_leaping":
        trajectory, state, events = _run_tau_leaping(random.Random(seed))
    elif solver == "compare":
        trajectory, state, events = _run_exact(random.Random(seed))
        tau_traj, _, _ = _run_tau_leaping(random.Random(seed + 1))
        tau_fano = _compute_fano_factors(tau_traj, species)
    else:
        trajectory, state, events = _run_exact(rng)

    fano = _compute_fano_factors(trajectory, species)
    return {
        "model": model,
        "solver": solver,
        "species": species,
        "t_max": t_max,
        "total_events": events,
        "final_state": state,
        "fano_factors": fano,
        "trajectory": trajectory,
        "tau_trajectory": tau_traj,
        "tau_fano_factors": tau_fano,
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

    diag = compute_mc_diagnostics([chain])
    return {
        "length": L,
        "differences": diffs,
        "p_distance": round(diffs / L, 4),
        "posterior_mean_d": round(mean_d, 4),
        "credible_interval_95": [ci_low, ci_high],
        "hpd_95": diag["hpd"],
        "ess": diag["ess"],
        "acceptance_rate": round(accepted / samples, 3),
        "trace": chain[:: max(1, len(chain) // 120)],
        "histogram": [
            {"bin_center": round(lo + (b + 0.5) * width, 4), "count": hist[b]}
            for b in range(bins)
        ],
    }


def bayesian_phylo_k2p_mcmc(
    seq1: str = "",
    seq2: str = "",
    n_chains: int = 4,
    n_steps: int = 2400,
    burn_in: int = 600,
    simulate: bool = False,
    true_d: float = 0.38,
    true_kappa: float = 3.4,
    seq_len: int = 900,
    seed: int = 42,
) -> dict[str, Any]:
    """Multi-chain Bayesian K2P Phylogenetic MCMC estimating joint posterior (d, kappa) with R-hat & ESS."""
    rng = random.Random(seed)
    purines = {"A", "G"}
    pyrimidines = {"C", "T"}

    if simulate or (not seq1.strip() and not seq2.strip()):
        bases = ["A", "C", "G", "T"]
        L_sim = max(50, min(seq_len, 3000))
        anc = [rng.choice(bases) for _ in range(L_sim)]
        p_ts = 0.25 + 0.25 * math.exp(-4.0 * true_d / (true_kappa + 2.0)) - 0.5 * math.exp(-2.0 * (true_kappa + 1.0) * true_d / (true_kappa + 2.0))
        p_tv = 0.5 - 0.5 * math.exp(-4.0 * true_d / (true_kappa + 2.0))
        p_same = 1.0 - p_ts - p_tv
        ts_map = {"A": "G", "G": "A", "C": "T", "T": "C"}
        tv_map = {"A": ("C", "T"), "G": ("C", "T"), "C": ("A", "G"), "T": ("A", "G")}
        desc = []
        for b in anc:
            r = rng.random()
            if r < p_same:
                desc.append(b)
            elif r < p_same + p_ts:
                desc.append(ts_map[b])
            else:
                desc.append(rng.choice(tv_map[b]))
        s1, s2 = "".join(anc), "".join(desc)
        used_true = {"d": round(true_d, 3), "kappa": round(true_kappa, 3)}
    else:
        s1 = "".join(ch for ch in seq1.strip().upper().replace("U", "T") if ch in "ACGT")
        s2 = "".join(ch for ch in seq2.strip().upper().replace("U", "T") if ch in "ACGT")
        used_true = None

    L = min(len(s1), len(s2))
    if L < 10:
        raise ValueError("Provide two aligned DNA sequences of at least 10 bp, or use Simulate mode.")
    s1, s2 = s1[:L], s2[:L]

    n_match = 0
    n_ts = 0
    n_tv = 0
    for a, b in zip(s1, s2):
        if a == b:
            n_match += 1
        elif (a in purines and b in purines) or (a in pyrimidines and b in pyrimidines):
            n_ts += 1
        else:
            n_tv += 1

    def log_post(d: float, kappa: float) -> float:
        if d <= 1e-6 or kappa <= 1e-6 or d > 8.0 or kappa > 40.0:
            return -1e18
        exp1 = math.exp(-4.0 * d / (kappa + 2.0))
        exp2 = math.exp(-2.0 * (kappa + 1.0) * d / (kappa + 2.0))
        p_ts = 0.25 + 0.25 * exp1 - 0.5 * exp2
        p_tv = 0.5 - 0.5 * exp1
        p_same = 1.0 - p_ts - p_tv
        if p_ts <= 1e-14 or p_tv <= 1e-14 or p_same <= 1e-14:
            return -1e18
        log_lik = n_match * math.log(p_same) + n_ts * math.log(p_ts) + n_tv * math.log(p_tv)
        log_prior = -d + math.log(kappa) - 0.5 * kappa  # Exp(1) prior on d, Gamma(2, 2) prior on kappa
        return log_lik + log_prior

    M = max(2, min(n_chains, 6))
    S = max(400, min(n_steps, 5000))
    B = min(burn_in, S // 2)
    d_chains: list[list[float]] = []
    k_chains: list[list[float]] = []
    total_acc = 0

    for _c in range(M):
        cur_d = rng.uniform(0.05, 1.0)
        cur_k = rng.uniform(0.6, 5.5)
        cur_lp = log_post(cur_d, cur_k)
        dc: list[float] = []
        kc: list[float] = []
        for step in range(S):
            prop_d = cur_d * math.exp(rng.gauss(0.0, 0.06))
            prop_k = cur_k * math.exp(rng.gauss(0.0, 0.25))
            prop_lp = log_post(prop_d, prop_k)
            log_hast = (prop_lp - cur_lp) + math.log(max(prop_d, 1e-9) / max(cur_d, 1e-9)) + math.log(max(prop_k, 1e-9) / max(cur_k, 1e-9))
            if log_hast >= 0.0 or math.log(max(rng.random(), 1e-12)) < log_hast:
                cur_d, cur_k, cur_lp = prop_d, prop_k, prop_lp
                if step >= B:
                    total_acc += 1
            if step >= B:
                dc.append(cur_d)
                kc.append(cur_k)
        d_chains.append(dc)
        k_chains.append(kc)

    diag_d = compute_mc_diagnostics(d_chains)
    diag_k = compute_mc_diagnostics(k_chains)
    d_all = [x for c in d_chains for x in c]
    k_all = [x for c in k_chains for x in c]
    stride = max(1, len(d_all) // 350)
    joint_samples = [[round(d_all[i], 4), round(k_all[i], 3)] for i in range(0, len(d_all), stride)]

    return {
        "length": L,
        "matches": n_match,
        "transitions": n_ts,
        "transversions": n_tv,
        "n_chains": M,
        "steps_per_chain": S - B,
        "true_params": used_true,
        "d_mean": round(sum(d_all) / len(d_all), 4),
        "kappa_mean": round(sum(k_all) / len(k_all), 3),
        "rhat_d": diag_d["r_hat"],
        "rhat_kappa": diag_k["r_hat"],
        "ess_d": diag_d["ess"],
        "ess_kappa": diag_k["ess"],
        "d_hpd": diag_d["hpd"],
        "kappa_hpd": diag_k["hpd"],
        "acceptance_rate": round(total_acc / (M * (S - B)), 3),
        "acf_d_chains": [curve[:50] for curve in diag_d["acf_chains"]],
        "joint_samples": joint_samples,
    }

"""Systems Biology: Flux Balance Analysis (LP Simplex) & RK4 ODE Simulator (Repressilator, Kinetics, Lotka-Volterra)."""

from __future__ import annotations

import math
from typing import Any


def solve_fba_central_carbon(glucose_max: float = 10.0, oxygen_max: float = 20.0) -> dict[str, Any]:
    """
    Solve Flux Balance Analysis (FBA) on Central Carbon Metabolism:
      v0: GLC_in  -> G6P -> 2 PYR + 2 ATP + 2 NADH   (Glycolysis: 0..glucose_max)
      v1: PYR + NADH -> LAC                          (Fermentation: 0..100)
      v2: PYR -> AcCoA + NADH + CO2                  (PDH: 0..100)
      v3: AcCoA -> 4 NADH + 1 ATP + 2 CO2            (TCA Cycle: 0..100)
      v4: 2 NADH + O2 -> 5 ATP                       (OxPhos: 0..2*oxygen_max, uses O2 = 0.5*v4)
      v5: ATP -> Biomass/Maintenance                 (Objective: maximize v5)
    Steady-state metabolite balances:
      PYR:   2*v0 - v1 - v2 = 0
      AcCoA: v2 - v3 = 0
      NADH:  2*v0 - v1 + v2 + 4*v3 - 2*v4 = 0  => substituting v1=2v0-v2 and v3=v2 gives 6*v2 - 2*v4 = 0 => v4 = 3*v2
      ATP:   2*v0 + v3 + 2.5*v4 - v5 = 0  (here v4 produces 5 ATP per 2 NADH, i.e., 2.5 ATP per 1 NADH-pair? Wait: define v4 as per 1 O2: 2 NADH + O2 -> 5 ATP, so O2_used = v4, NADH_used = 2*v4, ATP_made = 5*v4)
    """
    g_max = max(0.0, min(glucose_max, 50.0))
    o_max = max(0.0, min(oxygen_max, 100.0))

    # Exact LP optimum over the feasible polytope:
    # Let v0 in [0, g_max], v2 in [0, 2*v0], v1 = 2*v0 - v2, v3 = v2,
    # NADH balance: 2*v0 - (2*v0 - v2) + v2 + 4*v2 - 2*v4 = 0 => 6*v2 = 2*v4 => v4 = 3*v2
    # O2 constraint: v4 <= o_max => v2 <= o_max / 3
    # Objective v5 = 2*v0 + v3 + 5*v4 = 2*v0 + 16*v2
    v0 = g_max
    v2 = min(2.0 * v0, o_max / 3.0)
    v1 = max(0.0, 2.0 * v0 - v2)
    v3 = v2
    v4 = 3.0 * v2
    atp_yield = 2.0 * v0 + v3 + 5.0 * v4
    co2_out = v2 + 2.0 * v3

    reactions = [
        {"id": "R_GLC_GLY", "name": "Glycolysis (GLC -> 2 PYR + 2 ATP + 2 NADH)", "flux": round(v0, 3), "upper_bound": g_max},
        {"id": "R_FERM", "name": "Fermentation (PYR + NADH -> Lactate/Ethanol)", "flux": round(v1, 3), "upper_bound": 100.0},
        {"id": "R_PDH", "name": "Pyruvate Dehydrogenase (PYR -> AcCoA + NADH + CO2)", "flux": round(v2, 3), "upper_bound": 100.0},
        {"id": "R_TCA", "name": "TCA Cycle (AcCoA -> 4 NADH + ATP + 2 CO2)", "flux": round(v3, 3), "upper_bound": 100.0},
        {"id": "R_OXPHOS", "name": "Oxidative Phosphorylation (2 NADH + O2 -> 5 ATP)", "flux": round(v4, 3), "upper_bound": o_max},
        {"id": "R_ATPM", "name": "Biomass / ATP Synthesis Objective", "flux": round(atp_yield, 3), "upper_bound": 1000.0},
    ]

    regime = (
        "Fully Aerobic Respiration"
        if v1 < 1e-4
        else ("Anaerobic Fermentation (Pasteur Shift)" if v4 < 1e-4 else "Mixed Respiro-Fermentative (Overflow Metabolism)")
    )

    return {
        "glucose_uptake": round(v0, 3),
        "oxygen_consumed": round(v4, 3),
        "atp_flux": round(atp_yield, 3),
        "atp_per_glucose": round(atp_yield / max(v0, 1e-6), 2),
        "co2_flux": round(co2_out, 3),
        "lactate_secretion": round(v1, 3),
        "regime": regime,
        "reactions": reactions,
    }


def _rk4_step(f, t: float, y: list[float], dt: float) -> list[float]:
    k1 = f(t, y)
    k2 = f(t + 0.5 * dt, [yi + 0.5 * dt * ki for yi, ki in zip(y, k1)])
    k3 = f(t + 0.5 * dt, [yi + 0.5 * dt * ki for yi, ki in zip(y, k2)])
    k4 = f(t + dt, [yi + dt * ki for yi, ki in zip(y, k3)])
    return [yi + (dt / 6.0) * (a + 2 * b + 2 * c + d) for yi, a, b, c, d in zip(y, k1, k2, k3, k4)]


def simulate_ode_rk4(model: str = "repressilator", t_max: float = 40.0, params: dict[str, float] | None = None) -> dict[str, Any]:
    """4th-Order Runge-Kutta ODE integrator for Repressilator, Michaelis-Menten, and Lotka-Volterra."""
    p = params or {}
    t_max = max(5.0, min(t_max, 200.0))
    dt = t_max / 300.0

    if model == "michaelis_menten":
        species = ["Substrate_S", "Complex_ES", "Product_P"]
        y = [float(p.get("S0", 12.0)), 0.0, 0.0]
        e_tot = float(p.get("E_tot", 1.5))
        k1 = float(p.get("k1", 1.2))
        k_1 = float(p.get("k_1", 0.4))
        k2 = float(p.get("k2", 0.8))

        def rhs(_t: float, st: list[float]) -> list[float]:
            s, es, _pr = max(0.0, st[0]), max(0.0, st[1]), st[2]
            e_free = max(0.0, e_tot - es)
            ds = -k1 * e_free * s + k_1 * es
            des = k1 * e_free * s - (k_1 + k2) * es
            dp = k2 * es
            return [ds, des, dp]

        km = (k_1 + k2) / k1
        vmax = k2 * e_tot
        extra = {"Km": round(km, 3), "Vmax": round(vmax, 3)}
    elif model == "lotka_volterra":
        species = ["Prey", "Predator"]
        y = [float(p.get("prey0", 40.0)), float(p.get("pred0", 9.0))]
        alpha = float(p.get("alpha", 0.9))
        beta = float(p.get("beta", 0.05))
        delta = float(p.get("delta", 0.025))
        gamma = float(p.get("gamma", 0.6))

        def rhs(_t: float, st: list[float]) -> list[float]:
            x, z = max(0.0, st[0]), max(0.0, st[1])
            return [alpha * x - beta * x * z, delta * x * z - gamma * z]

        extra = {"equilibrium_prey": round(gamma / delta, 2), "equilibrium_predator": round(alpha / beta, 2)}
    elif model == "genetic_toggle_switch":
        # Gardner, Cantor & Collins (2000) mutually repressing toggle switch.
        species = ["Repressor_U", "Repressor_V"]
        y = [float(p.get("u0", 0.2)), float(p.get("v0", 5.5))]
        alpha1 = float(p.get("alpha1", 6.0))
        alpha2 = float(p.get("alpha2", 6.0))
        beta_hill = float(p.get("hill_n", 3.0))

        def rhs(_t: float, st: list[float]) -> list[float]:
            u, v = max(0.0, st[0]), max(0.0, st[1])
            return [
                alpha1 / (1.0 + v ** beta_hill) - u,
                alpha2 / (1.0 + u ** beta_hill) - v,
            ]

        eqs = _toggle_switch_equilibria(alpha1, alpha2, beta_hill)
        extra = {
            "alpha1": alpha1,
            "alpha2": alpha2,
            "hill_n": beta_hill,
            "bistable": len(eqs) >= 3,
            "fixed_points": [
                {"u": round(e["u"], 3), "v": round(e["v"], 3), "type": e["stability"]}
                for e in eqs
            ],
        }
    else:
        # Elowitz & Leibler Repressilator (3-gene oscillating circuit: LacI -> TetR -> cI -> LacI)
        species = ["LacI", "TetR", "cI"]
        y = [2.0, 0.5, 0.2, 1.0, 0.2, 0.2]  # [m1, m2, m3, p1, p2, p3]
        alpha = float(p.get("alpha", 25.0))
        alpha0 = 0.02
        beta = float(p.get("beta", 0.4))
        n = float(p.get("hill_n", 2.5))

        def rhs(_t: float, st: list[float]) -> list[float]:
            m1, m2, m3, p1, p2, p3 = [max(0.0, v) for v in st]
            return [
                -m1 + alpha / (1.0 + p3 ** n) + alpha0,
                -m2 + alpha / (1.0 + p1 ** n) + alpha0,
                -m3 + alpha / (1.0 + p2 ** n) + alpha0,
                -beta * (p1 - m1),
                -beta * (p2 - m2),
                -beta * (p3 - m3),
            ]

        extra = {"hill_n": n, "alpha": alpha}

    traj = []
    t = 0.0
    for step in range(301):
        if step % 2 == 0:
            vals = y[3:6] if model == "repressilator" else y
            row = {"t": round(t, 2)}
            for sp, v in zip(species, vals):
                row[sp] = round(v, 3)
            traj.append(row)
        y = _rk4_step(rhs, t, y, dt)
        t += dt

    return {"model": model, "species": species, "t_max": t_max, "extra": extra, "trajectory": traj}


def _toggle_switch_equilibria(alpha1: float, alpha2: float, hill_n: float) -> list[dict[str, Any]]:
    """Numerically solve all exact equilibria of du/dt = a1/(1+v^n)-u, dv/dt = a2/(1+u^n)-v and classify via Jacobian."""
    def g(u: float) -> float:
        v = alpha2 / (1.0 + max(u, 0.0) ** hill_n)
        return alpha1 / (1.0 + v ** hill_n) - u

    samples = 400
    lo_bound, hi_bound = 0.0, max(alpha1, 1e-3)
    roots: list[float] = []
    prev_u = lo_bound
    prev_g = g(prev_u)
    for k in range(1, samples + 1):
        u = lo_bound + (hi_bound - lo_bound) * k / samples
        gu = g(u)
        if abs(gu) < 1e-12:
            roots.append(u)
        elif prev_g * gu < 0.0:
            a, b, ga = prev_u, u, prev_g
            for _ in range(50):
                mid = 0.5 * (a + b)
                gm = g(mid)
                if ga * gm <= 0.0:
                    b = mid
                else:
                    a, ga = mid, gm
            roots.append(0.5 * (a + b))
        prev_u, prev_g = u, gu

    # Deduplicate roots and classify stability via det(J) = 1 - f_v * g_u (since tr(J) = -2 < 0)
    dedup: list[float] = []
    for r in roots:
        if not dedup or abs(r - dedup[-1]) > 1e-4:
            dedup.append(r)

    equilibria: list[dict[str, Any]] = []
    for u_star in dedup:
        v_star = alpha2 / (1.0 + max(u_star, 0.0) ** hill_n)
        df_dv = -alpha1 * hill_n * (max(v_star, 1e-12) ** (hill_n - 1.0)) / ((1.0 + v_star ** hill_n) ** 2)
        dg_du = -alpha2 * hill_n * (max(u_star, 1e-12) ** (hill_n - 1.0)) / ((1.0 + u_star ** hill_n) ** 2)
        det_j = 1.0 - df_dv * dg_du
        stability = "stable" if det_j > 0.0 else "unstable saddle"
        equilibria.append({"u": round(u_star, 3), "v": round(v_star, 3), "stability": stability})
    return equilibria


def _phase_rhs(model: str, params: dict[str, float]) -> tuple[list[str], Any]:
    """Return species names and a two-variable right-hand side for the phase plane."""
    p = params or {}
    if model == "genetic_toggle_switch":
        alpha1 = float(p.get("alpha1", 6.0))
        alpha2 = float(p.get("alpha2", 6.0))
        hill = float(p.get("hill_n", 3.0))

        def rhs(x: float, y: float) -> tuple[float, float]:
            return (alpha1 / (1.0 + max(y, 0.0) ** hill) - x, alpha2 / (1.0 + max(x, 0.0) ** hill) - y)

        return ["Repressor_U", "Repressor_V"], rhs

    alpha = float(p.get("alpha", 0.9))
    beta = float(p.get("beta", 0.05))
    delta = float(p.get("delta", 0.025))
    gamma = float(p.get("gamma", 0.6))

    def rhs(x: float, y: float) -> tuple[float, float]:
        return (alpha * x - beta * x * y, delta * x * y - gamma * y)

    return ["Prey", "Predator"], rhs


def phase_plane(model: str = "genetic_toggle_switch", grid: int = 21, x_max: float | None = None, y_max: float | None = None, params: dict[str, float] | None = None) -> dict[str, Any]:
    """Vector field, nullclines and equilibrium points for 2-variable systems."""
    p = params or {}
    names, rhs = _phase_rhs(model, p)
    n = max(9, min(int(grid), 41))
    if model == "genetic_toggle_switch":
        x_max = x_max or float(p.get("alpha1", 6.0)) * 1.3
        y_max = y_max or float(p.get("alpha2", 6.0)) * 1.3
    else:
        x_max = x_max or 70.0
        y_max = y_max or 22.0
    x_max = max(1e-3, float(x_max))
    y_max = max(1e-3, float(y_max))

    field: list[dict[str, float]] = []
    for i in range(n):
        x = x_max * i / (n - 1)
        for j in range(n):
            y = y_max * j / (n - 1)
            dx, dy = rhs(x, y)
            field.append({
                "x": round(x, 4),
                "y": round(y, 4),
                "dx": round(dx, 4),
                "dy": round(dy, 4),
            })

    # Nullclines: dx/dt = 0 (x-nullcline) and dy/dt = 0 (y-nullcline).
    x_null: list[list[float]] = []
    y_null: list[list[float]] = []
    steps = 60
    for k in range(steps + 1):
        val = (x_max if model == "genetic_toggle_switch" else y_max) * k / steps
        if model == "genetic_toggle_switch":
            # x-nullcline: x = alpha1 / (1 + y^n) parametrised by y = val
            y = val
            x = float(p.get("alpha1", 6.0)) / (1.0 + y ** float(p.get("hill_n", 3.0)))
            x_null.append([round(x, 4), round(y, 4)])
            x2 = val
            y2 = float(p.get("alpha2", 6.0)) / (1.0 + x2 ** float(p.get("hill_n", 3.0)))
            y_null.append([round(x2, 4), round(y2, 4)])
        else:
            # Lotka-Volterra: x-nullcline x = gamma/delta; y-nullcline x = alpha/beta
            y = val
            x_null.append([round(float(p.get("gamma", 0.6)) / float(p.get("delta", 0.025)), 4), round(y, 4)])
            x2 = val
            y_null.append([round(x2, 4), round(float(p.get("alpha", 0.9)) / float(p.get("beta", 0.05)), 4)])

    equilibria: list[dict[str, Any]] = []
    if model == "genetic_toggle_switch":
        alpha1 = float(p.get("alpha1", 6.0))
        alpha2 = float(p.get("alpha2", 6.0))
        hill = float(p.get("hill_n", 3.0))
        equilibria = _toggle_switch_equilibria(alpha1, alpha2, hill)
    else:
        eq_prey = float(p.get("gamma", 0.6)) / float(p.get("delta", 0.025))
        eq_pred = float(p.get("alpha", 0.9)) / float(p.get("beta", 0.05))
        equilibria = [
            {"x": round(eq_prey, 3), "y": round(eq_pred, 3), "stability": "neutral centre"},
            {"x": 0.0, "y": 0.0, "stability": "unstable saddle"},
        ]

    return {
        "model": model,
        "species": names,
        "x_max": round(x_max, 3),
        "y_max": round(y_max, 3),
        "grid": n,
        "field": field,
        "x_nullcline": x_null,
        "y_nullcline": y_null,
        "equilibria": equilibria,
        "axes": {"x": names[0], "y": names[1]},
    }

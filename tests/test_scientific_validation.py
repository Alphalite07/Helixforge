"""Analytical and mathematical scientific validation suite for HelixForge v1.2.

Unlike smoke tests or cross-engine parity tests, this suite verifies exact
mathematical theorems, conservation laws, symmetries, and textbook benchmarks
that every computational biology engine must satisfy.
"""

from __future__ import annotations

import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from engine.algo_lab import grid_pathfinding
from engine.alignment import needleman_wunsch
from engine.blast import karlin_altschul_stats
from engine.hmm import HMM_PRESETS, forward_backward, viterbi_decode
from engine.rna_assembly import bwt_decode, bwt_fm_search
from engine.sandbox_mc import mc_applications
from engine.structural_pro import kabsch_align_structures
from engine.systems_bio import phase_plane, solve_fba_central_carbon


class TestScientificValidation(unittest.TestCase):
    """Verify exact mathematical invariants and analytical textbook benchmarks."""

    def test_levenshtein_metric_axioms_and_textbook(self) -> None:
        # Textbook Jurafsky & Martin benchmark: d("INTENTION", "EXECUTION") == 5
        d_ie = needleman_wunsch("INTENTION", "EXECUTION", levenshtein=True)["edit_distance"]
        d_ei = needleman_wunsch("EXECUTION", "INTENTION", levenshtein=True)["edit_distance"]
        self.assertEqual(d_ie, 5)
        self.assertEqual(d_ie, d_ei, "Levenshtein distance must be symmetric")

        # Identity of indiscernibles
        self.assertEqual(needleman_wunsch("GATTACA", "GATTACA", levenshtein=True)["edit_distance"], 0)

        # Triangle inequality: d(a, c) <= d(a, b) + d(b, c)
        a, b, c = "INTENTION", "INSERTION", "EXECUTION"
        dab = needleman_wunsch(a, b, levenshtein=True)["edit_distance"]
        dbc = needleman_wunsch(b, c, levenshtein=True)["edit_distance"]
        dac = needleman_wunsch(a, c, levenshtein=True)["edit_distance"]
        self.assertLessEqual(dac, dab + dbc, "Levenshtein distance violated triangle inequality")

    def test_hmm_probability_conservation_and_viterbi_bound(self) -> None:
        for preset_name in ("cpg_island", "dishonest_casino"):
            cfg = HMM_PRESETS[preset_name]
            fb = forward_backward(
                cfg["sample_seq"],
                cfg["states"],
                cfg["start_prob"],
                cfg["trans_prob"],
                cfg["emit_prob"],
            )
            vit = viterbi_decode(
                cfg["sample_seq"],
                cfg["states"],
                cfg["start_prob"],
                cfg["trans_prob"],
                cfg["emit_prob"],
            )
            # Every position's posterior distribution over hidden states must sum to 1.0
            for t, post in enumerate(fb["posterior"]):
                self.assertAlmostEqual(
                    sum(post.values()),
                    1.0,
                    places=3,
                    msg=f"{preset_name} posterior at t={t} did not sum to 1",
                )
            # Forward log P(O) = log sum_pi P(O, pi) >= max_pi log P(O, pi) = Viterbi score
            self.assertGreaterEqual(
                fb["log_likelihood"],
                vit["log_probability"] - 1e-6,
                f"{preset_name}: Forward log-likelihood must bound Viterbi path log-probability",
            )

    def test_bwt_lossless_bijection_across_alphabets(self) -> None:
        cases = [
            ("GATTACA", "DNA"),
            ("AUGCUAGCUAGC", "RNA"),
            ("MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHF", "PROTEIN"),
            ("BANANA", "TEXT"),
            ("THE QUICK BROWN FOX", "TEXT"),
            ("AAAAAAA", "DNA"),
        ]
        for text, seq_type in cases:
            fwd = bwt_fm_search(text, text[:2], seq_type=seq_type)
            inv = bwt_decode(fwd["bwt"], fwd["primary_index"])
            self.assertEqual(
                inv["decoded"],
                text,
                f"BWT -> IBWT round-trip failed for {text!r} ({seq_type})",
            )
            self.assertTrue(fwd["roundtrip_passed"], f"Built-in roundtrip check failed for {text!r}")

    def test_karlin_altschul_bit_score_invariance_and_evalue_scaling(self) -> None:
        small_db = karlin_altschul_stats(raw_score=100.0, query_length=200, db_length=1_000_000)
        large_db = karlin_altschul_stats(raw_score=100.0, query_length=200, db_length=10_000_000)

        # Bit score S' = (lambda * S - ln K) / ln 2 is independent of database length N
        self.assertAlmostEqual(small_db["bit_score"], large_db["bit_score"], places=5)
        # E-value E = m * n * exp(-lambda * S) scales linearly with database size (10x DB => 10x E-value)
        ratio = large_db["e_value"] / small_db["e_value"]
        self.assertAlmostEqual(ratio, 10.0, places=2)

    def test_kabsch_rigid_body_rotation_and_translation_invariance(self) -> None:
        # Build a synthetic 25-residue helical C-alpha PDB backbone
        n_res = 25
        coords_a = [
            (2.3 * math.cos(i * 1.745), 2.3 * math.sin(i * 1.745), 1.5 * i)
            for i in range(n_res)
        ]
        # Apply a known 3D rotation (yaw=0.7 rad, pitch=0.5 rad) + translation (12.5, -8.3, 4.1)
        cy, sy = math.cos(0.7), math.sin(0.7)
        cp, sp = math.cos(0.5), math.sin(0.5)
        coords_b = []
        for x, y, z in coords_a:
            x1, y1, z1 = cy * x - sy * y, sy * x + cy * y, z
            x2, y2, z2 = cp * x1 + sp * z1, y1, -sp * x1 + cp * z1
            coords_b.append((x2 + 12.5, y2 - 8.3, z2 + 4.1))

        def _to_pdb(coords: list[tuple[float, float, float]]) -> str:
            lines = []
            for idx, (x, y, z) in enumerate(coords, start=1):
                lines.append(
                    f"ATOM  {idx:5d}  CA  ALA A{idx:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 95.00           C"
                )
            lines.append("END")
            return "\n".join(lines)

        res = kabsch_align_structures(_to_pdb(coords_a), _to_pdb(coords_b))
        self.assertLess(res["rmsd_angstrom"], 1e-2, "Kabsch alignment must recover zero RMSD under exact rigid motion")
        self.assertGreater(res["tm_score"], 0.999, "TM-score must be ~1.0 under exact rigid motion")

    def test_fba_thermodynamic_regimes_and_monotonicity(self) -> None:
        # Pure anaerobic fermentation yields exactly 2.0 ATP / Glucose
        anaerobic = solve_fba_central_carbon(glucose_max=10.0, oxygen_max=0.0)
        self.assertAlmostEqual(anaerobic["atp_per_glucose"], 2.0, places=3)
        self.assertIn("Anaerobic", anaerobic["regime"])

        # Increasing O2 monotonically increases ATP/Glc up to full aerobic saturation (34.0 ATP/Glc)
        yields = [
            solve_fba_central_carbon(glucose_max=10.0, oxygen_max=o2)["atp_per_glucose"]
            for o2 in (0.0, 10.0, 30.0, 60.0, 100.0)
        ]
        for prev, curr in zip(yields, yields[1:]):
            self.assertGreaterEqual(curr, prev)
        self.assertAlmostEqual(yields[-1], 34.0, places=3)

    def test_monte_carlo_analytical_laws(self) -> None:
        # 1. Antithetic variates must achieve variance reduction factor > 2.0 on monotone exp(-x^2)
        vr = mc_applications(mode="integration", samples=4000, integrand="exp_neg_x2", seed=42)
        self.assertGreater(vr["variance_reduction_factor"], 2.0)
        self.assertAlmostEqual(vr["antithetic_estimate"], vr["exact_value"], delta=0.02)

        # 2. Brownian motion MSD estimator must recover theoretical D = sigma^2 / (2 dt) within 20%
        bm = mc_applications(mode="diffusion", dim=2, n_walkers=300, n_steps=120, seed=42)
        self.assertAlmostEqual(bm["estimated_d"], bm["theoretical_d"], delta=0.04)

        # 3. Polar cardioid hit-or-miss area must agree with exact analytical pi*(a^2 + 0.5*b^2)
        reg = mc_applications(mode="region", samples=10000, seed=42)
        self.assertAlmostEqual(reg["area_estimate"], reg["exact_area"], delta=0.10)

    def test_astar_optimality_vs_dijkstra(self) -> None:
        walls = [[r, 7] for r in range(2, 13)]
        astar = grid_pathfinding(size=16, walls=walls, start=[1, 1], goal=[14, 14], algorithm="astar")
        dijk = grid_pathfinding(size=16, walls=walls, start=[1, 1], goal=[14, 14], algorithm="dijkstra")

        self.assertTrue(astar["found"])
        self.assertTrue(dijk["found"])
        # Admissible Manhattan heuristic guarantees A* finds the exact shortest path length
        self.assertEqual(astar["path_length"], dijk["path_length"])
        self.assertLessEqual(astar["nodes_explored"], dijk["nodes_explored"])

    def test_toggle_switch_exact_equilibria_and_jacobian(self) -> None:
        # Gardner-Cantor-Collins toggle switch with alpha1=alpha2=6, hill_n=3 has 3 exact equilibria:
        # 2 stable nodes and 1 symmetric unstable saddle satisfying u*(1 + u^3) = 6 (u* ~= 1.463).
        pp = phase_plane(model="genetic_toggle_switch", params={"alpha1": 6.0, "alpha2": 6.0, "hill_n": 3.0})
        eqs = pp["equilibria"]
        self.assertEqual(len(eqs), 3)
        stables = [e for e in eqs if e["stability"] == "stable"]
        saddles = [e for e in eqs if "unstable" in e["stability"]]
        self.assertEqual(len(stables), 2)
        self.assertEqual(len(saddles), 1)
        for e in eqs:
            u, v = e["u"], e["v"]
            du = 6.0 / (1.0 + v ** 3) - u
            dv = 6.0 / (1.0 + u ** 3) - v
            self.assertLess(abs(du), 1e-2, f"Equilibrium ({u}, {v}) not on du/dt=0 nullcline")
            self.assertLess(abs(dv), 1e-2, f"Equilibrium ({u}, {v}) not on dv/dt=0 nullcline")
        self.assertAlmostEqual(saddles[0]["u"], 1.463, delta=0.005)
        self.assertAlmostEqual(saddles[0]["v"], 1.463, delta=0.005)


if __name__ == "__main__":
    unittest.main()

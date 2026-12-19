"""Executable verifier for HelixForge Labs 1-4 and INSTRUCTOR_KEY.md numerical reference answers."""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from engine.alignment import needleman_wunsch, smith_waterman
from engine.blast import karlin_altschul_stats
from engine.hmm import HMM_PRESETS, forward_backward, viterbi_decode
from engine.matrices import substitution_matrix_explorer
from engine.montecarlo import bayesian_phylo_k2p_mcmc, gillespie_ssa
from engine.motif import gibbs_motif_sampler
from engine.phylogenetics import calculate_dn_ds
from engine.rna_assembly import bwt_decode, bwt_fm_search
from engine.structural_pro import compute_af3_complex_metrics, kabsch_align_structures
from engine.structure import get_sample_structures
from engine.systems_bio import phase_plane, solve_fba_central_carbon


def verify_all(verbose: bool = False) -> dict[str, object]:
    results: dict[str, object] = {}

    # Lab 1 — Sequence Alignment, Karlin-Altschul & BWT
    nw = needleman_wunsch("HEAGAWGHEE", "PAWHEAE", matrix="blosum62", affine=False, gap_open=-5)
    sw = smith_waterman("HEAGAWGHEE", "PAWHEAE", matrix="blosum62")
    aff = needleman_wunsch("HEAGAWGHEE", "PAWHEAE", matrix="blosum62", affine=True, gap_open=-5, gap_extend=-1)
    assert nw["dp_matrix"][3][4] == -10, f"Expected DP[3][4]=-10, got {nw['dp_matrix'][3][4]}"
    assert nw["score"] == 7, f"Expected NW score=7, got {nw['score']}"
    assert sw["score"] == 29, f"Expected SW score=29, got {sw['score']}"
    assert aff["score"] == 14, f"Expected Affine NW score=14, got {aff['score']}"

    b62 = substitution_matrix_explorer("blosum62")
    ka30 = karlin_altschul_stats(30, 100, 50_000_000, "blastp")
    ka45 = karlin_altschul_stats(45, 100, 50_000_000, "blastp")
    ka60 = karlin_altschul_stats(60, 100, 50_000_000, "blastp")
    ka45_x10 = karlin_altschul_stats(45, 100, 500_000_000, "blastp")
    assert ka45["bit_score"] == ka45_x10["bit_score"], "Bit score must be invariant to database size"
    assert abs(ka45_x10["e_value"] / ka45["e_value"] - 10.0) < 0.05, "E-value must scale linearly with db size"

    bwt_gat = bwt_fm_search("GATTACA", "AC", seq_type="DNA")
    assert bwt_gat["bwt"] == "ACTGA$TA"
    assert bwt_gat["primary_index"] == 5
    assert bwt_gat["match_positions_1based"] == [5]

    inv_ban = bwt_decode("ANNB$AA", primary_index=4)
    assert inv_ban["decoded"] == "BANANA"

    results["lab1"] = {
        "nw_score": nw["score"],
        "nw_cell_3_4": nw["dp_matrix"][3][4],
        "nw_cell_3_4_dir": nw["cell_details"][3][4]["dir"],
        "sw_score": sw["score"],
        "sw_aligned": (sw["aligned_seq1"], sw["aligned_seq2"]),
        "aff_score": aff["score"],
        "ka_30": (ka30["bit_score"], ka30["e_value"]),
        "ka_45": (ka45["bit_score"], ka45["e_value"]),
        "ka_60": (ka60["bit_score"], ka60["e_value"]),
        "bwt_gattaca": (bwt_gat["bwt"], bwt_gat["primary_index"], bwt_gat["match_positions_1based"]),
        "ibwt_banana": inv_ban["decoded"],
        "blosum62_AA": b62["matrix"][b62["order"].index("A")][b62["order"].index("A")],
        "blosum62_WW": b62["matrix"][b62["order"].index("W")][b62["order"].index("W")],
        "blosum62_DW": b62["matrix"][b62["order"].index("D")][b62["order"].index("W")],
    }

    # Lab 2 — HMM, Gibbs Motif & Monte Carlo
    cpg = HMM_PRESETS["cpg_island"]
    vit = viterbi_decode("GCGC", cpg["states"], cpg["start_prob"], cpg["trans_prob"], cpg["emit_prob"])
    fb = forward_backward("GCGC", cpg["states"], cpg["start_prob"], cpg["trans_prob"], cpg["emit_prob"])
    assert vit["viterbi_path"][2] == "CpG_Island"
    assert abs(sum(fb["posterior"][0].values()) - 1.0) < 1e-3

    prom_path = ROOT / "data" / "promoters_tata.fasta"
    proms = [ln.strip() for ln in prom_path.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.startswith(">")]
    gibbs = gibbs_motif_sampler(proms, motif_width=8, iterations=200, restarts=5, seed=42)
    assert gibbs["total_information_bits"] > 6.0

    ssa = gillespie_ssa("telegraph_autoreg", t_max=100.0, solver="compare", seed=42)
    assert ssa["fano_factors"]["Protein"] > 1.0

    results["lab2"] = {
        "hmm_gcgc_path": vit["viterbi_path"],
        "hmm_gcgc_logp": vit["log_probability"],
        "hmm_gcgc_fwd_ll": fb["log_likelihood"],
        "gibbs_consensus": gibbs["consensus"],
        "gibbs_ic_bits": gibbs["total_information_bits"],
        "telegraph_fano": ssa["fano_factors"],
    }

    # Lab 3 — Structure, AlphaFold 3 & Superposition
    samples = get_sample_structures()
    af3_ins = compute_af3_complex_metrics(samples["INSULIN_AB"]["pdb"])
    mm_self = kabsch_align_structures(samples["1UBQ_AF"]["pdb"], samples["1UBQ_AF"]["pdb"])
    assert mm_self["rmsd_angstrom"] < 0.01
    assert mm_self["tm_score"] > 0.99

    results["lab3"] = {
        "insulin_ptm": af3_ins["ptm"],
        "insulin_iptm": af3_ins["iptm"],
        "ubq_self_rmsd": mm_self["rmsd_angstrom"],
        "ubq_self_tm": mm_self["tm_score"],
    }

    # Lab 4 — Phylogenetics, dN/dS, Bayesian K2P, FBA & Phase Plane
    cds_path = ROOT / "data" / "tp53_cds_pair.fasta"
    cds = [ln.strip() for ln in cds_path.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.startswith(">")]
    ds = calculate_dn_ds(cds[0], cds[1])
    assert ds["dN_dS"] < 0.8

    k2p = bayesian_phylo_k2p_mcmc(simulate=True, true_d=0.38, true_kappa=3.4, n_steps=1200, burn_in=300, seed=42)
    assert k2p["ess_d"] > 10

    aer = solve_fba_central_carbon(10.0, 20.0)
    ana = solve_fba_central_carbon(10.0, 0.0)
    assert abs(ana["atp_per_glucose"] - 2.0) < 0.05
    assert aer["atp_flux"] > ana["atp_flux"]

    pp = phase_plane("genetic_toggle_switch", grid=15)
    assert len(pp["equilibria"]) >= 1

    results["lab4"] = {
        "dnds": (ds["dN"], ds["dS"], ds["dN_dS"], ds["interpretation"]),
        "k2p_d_kappa": (k2p["d_mean"], k2p["kappa_mean"], k2p["rhat_d"], k2p["rhat_kappa"]),
        "fba_aer": (aer["atp_flux"], aer["atp_per_glucose"], aer["lactate_secretion"]),
        "fba_ana": (ana["atp_flux"], ana["atp_per_glucose"], ana["lactate_secretion"]),
        "toggle_equilibria": len(pp["equilibria"]),
    }

    if verbose:
        for k, v in results.items():
            print(f"{k}: {v}")
    return results


if __name__ == "__main__":
    res = verify_all(verbose="--print" in sys.argv)
    print(f"All 4 lab verification benchmarks passed ({len(res)} labs verified).")

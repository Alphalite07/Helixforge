"""Comprehensive unit & API tests for HelixForge workbench (Bio + Non-Bio Sandboxes)."""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

from tornado.testing import AsyncHTTPTestCase

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from engine.algo_lab import aho_corasick_search, grid_pathfinding
from engine.alignment import dot_plot, multiple_sequence_alignment, needleman_wunsch, smith_waterman
from engine.blast import karlin_altschul_stats, run_blast
from engine.genomics import (
    analyze_dna_and_orfs,
    analyze_fastq_qc,
    analyze_protein_properties,
    design_crispr_grnas,
    restriction_digest,
)
from engine.hmm import HMM_PRESETS, baum_welch_train, build_profile_hmm, forward_backward, viterbi_decode
from engine.matrices import substitution_matrix_explorer
from engine.montecarlo import (
    bayesian_phylo_k2p_mcmc,
    gillespie_ssa,
    hp_lattice_folding_mc,
    mcmc_jukes_cantor,
    off_lattice_protein_remc,
)
from engine.motif import em_motif_finder, generate_planted_motif_benchmark, gibbs_motif_sampler
from engine.ngs_gwas import call_variants_pileup, chipseq_peak_caller, gwas_manhattan
from engine.omics_ml import cluster_sequences_kmer, differential_expression_volcano, run_pca_clustering
from engine.phylogenetics import build_phylogenetic_tree, calculate_dn_ds
from engine.protein_design import inverse_folding_design, simulate_verlet_md
from engine.rna_assembly import (
    analyze_smiles,
    bwt_decode,
    bwt_fm_search,
    de_bruijn_assemble,
    fold_rna_mfe,
    population_genetics_sim,
)
from engine.sandbox_mc import (
    ising_model_2d,
    mc_applications,
    mcmc_2d_sampler,
    monte_carlo_pi,
    tsp_simulated_annealing,
)
from engine.structural_pro import (
    compute_af3_complex_metrics,
    deep_mutational_scan,
    find_binding_pockets,
    kabsch_align_structures,
    score_ligand_docking,
)
from engine.structure import fold_with_esmfold_or_local, get_sample_structures, parse_pdb_structure
from engine.systems_bio import phase_plane, simulate_ode_rk4, solve_fba_central_carbon
from server import make_app


class TestBioEngines(unittest.TestCase):
    def test_alignment_bio_and_nonbio(self) -> None:
        nw = needleman_wunsch("HEAGAWGHEE", "PAWHEAE", matrix="blosum62", affine=False)
        self.assertEqual(len(nw["aligned_seq1"]), len(nw["aligned_seq2"]))
        self.assertIsNotNone(nw["cell_details"])

        # Levenshtein INTENTION -> EXECUTION = 5
        lev = needleman_wunsch("INTENTION", "EXECUTION", levenshtein=True)
        self.assertEqual(lev["edit_distance"], 5)

        # Word-level diff
        wd = needleman_wunsch("the quick brown fox", "the fast brown fox", token_mode="word", affine=False)
        self.assertEqual(wd["identities"], 3)

        sw = smith_waterman("XXXXATGCGATYYYY", "ZZZATGCGATWWW", matrix="identity")
        self.assertEqual(sw["aligned_seq1"], "ATGCGAT")

        dp = dot_plot("ATGCGAT", "ATGCGAT", window=3, threshold=3)
        self.assertGreaterEqual(len(dp["forward_points"]), 5)

        msa = multiple_sequence_alignment([
            {"name": "S1", "seq": "MVLSPADKTN"},
            {"name": "S2", "seq": "MVLSGEDKSN"},
            {"name": "S3", "seq": "MSLSDKDKAA"},
        ])
        self.assertEqual(len(msa["aligned"]), 3)

    def test_blast_and_kmer_clustering(self) -> None:
        res = run_blast("MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG", program="blastp")
        self.assertIn("UBC_HUMAN", res["hits"][0]["id"])

        cl = cluster_sequences_kmer([
            {"name": "A", "seq": "MQIFVKTLTGKTITLEVEPS"},
            {"name": "B", "seq": "MQIFVKTLTGKTITLEVEPA"},
            {"name": "C", "seq": "GGGGGGGGGGGGGGGGGGGG"},
        ], k=4, min_jaccard=0.3)
        self.assertEqual(cl["num_clusters"], 2)

    def test_hmm_bio_and_casino(self) -> None:
        cfg = HMM_PRESETS["cpg_island"]
        vit = viterbi_decode(cfg["sample_seq"], cfg["states"], cfg["start_prob"], cfg["trans_prob"], cfg["emit_prob"])
        self.assertIn("CpG_Island", vit["viterbi_path"])
        self.assertGreater(len(vit["trellis"]), 10)

        casino = HMM_PRESETS["dishonest_casino"]
        cv = viterbi_decode(casino["sample_seq"], casino["states"], casino["start_prob"], casino["trans_prob"], casino["emit_prob"])
        self.assertIn("Loaded", cv["viterbi_path"])

        fb = forward_backward(cfg["sample_seq"], cfg["states"], cfg["start_prob"], cfg["trans_prob"], cfg["emit_prob"])
        self.assertAlmostEqual(sum(fb["posterior"][0].values()), 1.0, places=2)

        bw = baum_welch_train(["1 2 6 6 6 3", "4 1 6 6 6 2"], ["Fair", "Loaded"], [], max_iter=6)
        self.assertEqual(len(bw["log_likelihood_history"]), 6)

        prof = build_profile_hmm(["ACGT-TGCA", "ACGTATGCA", "ACGT-TGCT"], query="ACGTATGCA")
        self.assertGreater(prof["query_log_odds_score"], 0)

    def test_motif_gibbs_stepper_and_nonbio(self) -> None:
        seqs = ["ATGCTATAAAAGCTTAGCTAGCTAG", "CGATCGATCATATAAAAGGCTAGCA", "TTTTGGGGCTATAAAATCCCGATCG", "ACGTACGTACGTTATAAAAGACTGA"]
        gibbs = gibbs_motif_sampler(seqs, motif_width=7, iterations=120, restarts=2)
        self.assertGreater(len(gibbs["step_trace"]), 10)
        self.assertGreater(gibbs["total_information_bits"], 4.0)

        txt = gibbs_motif_sampler(["xyzERROR404abc", "qqqERROR404zzz", "mmmERROR404ppp"], motif_width=8, iterations=80, raw_text=True)
        self.assertEqual(len(txt["consensus"]), 8)

        em = em_motif_finder(seqs, motif_width=7, iterations=25)
        self.assertEqual(len(em["sites"]), 4)

    def test_monte_carlo_and_sandboxes(self) -> None:
        mc = hp_lattice_folding_mc("HPHPPHHPHPPHPHHPPHPH", steps=300)
        self.assertEqual(len({tuple(c) for c in mc["coordinates"]}), 20)
        self.assertGreater(len(gillespie_ssa("gene_expression", t_max=15.0)["trajectory"]), 1)
        self.assertGreater(mcmc_jukes_cantor("ACGTACGTACGT", "ACGTAGGTACGT", samples=200, burn_in=40)["posterior_mean_d"], 0)

        tsp = tsp_simulated_annealing(num_cities=12, steps=800)
        self.assertLessEqual(tsp["best_length"], tsp["initial_length"])

        ising_low = ising_model_2d(size=12, temperature=1.2, sweeps=35)
        ising_high = ising_model_2d(size=12, temperature=4.5, sweeps=35)
        self.assertGreater(ising_low["final_magnetization"], ising_high["final_magnetization"])

        pi_res = monte_carlo_pi(samples=600)
        self.assertAlmostEqual(pi_res["pi_estimate"], 3.14159, delta=0.45)

        m2 = mcmc_2d_sampler("bimodal", steps=400)
        self.assertGreater(m2["acceptance_rate"], 0.1)
        self.assertIn("rhat_x", m2["diagnostics"])

        remc = off_lattice_protein_remc("HPHPPHHPHPPHPHHPPHPH", steps=250)
        self.assertGreater(remc["molecular_sasa"], 0)
        self.assertGreater(remc["molecular_volume"], 0)

        tau_res = gillespie_ssa("telegraph_autoreg", t_max=40.0, solver="compare")
        self.assertIsNotNone(tau_res["tau_trajectory"])
        self.assertIn("mRNA", tau_res["fano_factors"])

        k2p = bayesian_phylo_k2p_mcmc(simulate=True, n_steps=500, burn_in=100)
        self.assertGreater(k2p["ess_d"], 0)
        self.assertEqual(len(k2p["d_hpd"]), 2)

        int_app = mc_applications("integration", samples=2000)
        self.assertGreater(int_app["variance_reduction_factor"], 1.5)
        bm = generate_planted_motif_benchmark(n_seqs=6, seq_len=40)
        self.assertEqual(len(bm["sequences"]), 6)

        ibwt = bwt_decode("ANNB$AA", primary_index=4)
        self.assertEqual(ibwt["decoded"], "BANANA")

    def test_structural_pro_and_af3(self) -> None:
        samples = get_sample_structures()
        ubq = samples["1UBQ_AF"]["pdb"]
        ins = samples["INSULIN_AB"]["pdb"]

        # Self-alignment RMSD should be ~0.0 and TM-score ~1.0
        mm_self = kabsch_align_structures(ubq, ubq)
        self.assertAlmostEqual(mm_self["rmsd_angstrom"], 0.0, places=2)
        self.assertAlmostEqual(mm_self["tm_score"], 1.0, places=2)

        af3 = compute_af3_complex_metrics(ins)
        self.assertEqual(af3["chains"], ["A", "B"])
        self.assertIsNotNone(af3["iptm"])

        pockets = find_binding_pockets(ubq)
        self.assertIn("pockets", pockets)

        dock = score_ligand_docking(ubq)
        self.assertLess(dock["estimated_affinity_kcal_mol"], 0)

        dms = deep_mutational_scan("MQIFVKTLTGKTITLEVE")
        self.assertEqual(len(dms["matrix"]), 20)
        self.assertEqual(len(dms["matrix"][0]), 18)

        folded = fold_with_esmfold_or_local("MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTL", timeout=1.0)
        self.assertIsNotNone(folded["pae_matrix"])

    def test_omics_genomics_phylo_rna_bwt_chem(self) -> None:
        pca = run_pca_clustering("scrna_pbmc", k_clusters=4)
        self.assertEqual(pca["n_samples"], 72)
        self.assertEqual(len(pca["cluster_profiles"]), 4)

        vol = differential_expression_volcano()
        self.assertGreater(len(vol["genes"]), 15)
        self.assertGreater(len(vol["pathways"]), 3)

        self.assertGreaterEqual(len(analyze_dna_and_orfs("ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTGA", min_orf_aa=10)["orfs"]), 1)
        self.assertAlmostEqual(analyze_protein_properties("MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG")["molecular_weight_da"], 8564.8, delta=30.0)
        self.assertGreaterEqual(restriction_digest("ATGGAATTCGTAGCGATCGATGCGGATCCATGCGATCGATAAGCTTCTAG")["num_fragments"], 3)
        self.assertGreater(design_crispr_grnas("ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCA")["total_guides"], 0)
        self.assertEqual(analyze_fastq_qc("@R1\nACGTACGT\n+\nIIIIIIII\n")["num_reads"], 1)
        self.assertTrue(build_phylogenetic_tree([{"name": "A", "seq": "ACGTACGT"}, {"name": "B", "seq": "ACGTACGA"}, {"name": "C", "seq": "ACATACGA"}])["newick"].endswith(";"))
        self.assertGreater(calculate_dn_ds("ATGGAGGAGCCGCAGTCAGATCCTAGC", "ATGGAGGAGCCGCAATCAGATCCTAGT")["codons_compared"], 5)
        self.assertLess(fold_rna_mfe("GGGAAACCC")["mfe_kcal_mol"], 0)
        self.assertIn("ATGGCATTC", de_bruijn_assemble(["ATGGCA", "TGGCAT", "GGCATT", "GCATTC"], k=4)["contigs"])

        bwt = bwt_fm_search("BANANA", "ANA", raw_text=True)
        self.assertEqual(bwt["match_positions_1based"], [2, 4])
        self.assertIsNotNone(bwt["bwt_matrix"])

        self.assertTrue(population_genetics_sim(obs_aa=25, obs_ab=50, obs_bb=25, pop_size=50, generations=20)["hwe"]["in_equilibrium_p05"])
        self.assertEqual(analyze_smiles("CC(=O)OC1=CC=CC=C1C(=O)O")["formula"], "C9H8O4")

    def test_ngs_systems_design_and_algolab(self) -> None:
        vcf = call_variants_pileup(
            "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCA",
            ["ATGGAGGAGCCGCAATCAGATCCTAG", "GAGGAGCCGCAATCAGATCCTAGCGT", "GCCGCAATCAGATCCTAGCGTCGAGC"],
        )
        self.assertGreaterEqual(vcf["variants_count"], 1)
        self.assertIn("VCFv4.2", vcf["vcf_text"])

        gwas = gwas_manhattan(n_snps=180)
        self.assertEqual(gwas["total_snps"], 180)
        self.assertGreater(gwas["top_hits"][0]["neg_log10_p"], 5.0)

        chip = chipseq_peak_caller(length=120, z_thresh=2.0)
        self.assertGreaterEqual(len(chip["peaks"]), 2)

        fba_aer = solve_fba_central_carbon(glucose_max=10.0, oxygen_max=60.0)
        fba_ana = solve_fba_central_carbon(glucose_max=10.0, oxygen_max=0.0)
        self.assertGreater(fba_aer["atp_flux"], fba_ana["atp_flux"])

        ode = simulate_ode_rk4("repressilator", t_max=30.0)
        self.assertGreater(len(ode["trajectory"]), 50)

        inv = inverse_folding_design("CCHHHHHHHCCCEEEEECC", steps=250)
        self.assertEqual(len(inv["designed_sequence"]), 19)

        md = simulate_verlet_md(n_particles=10, steps=60)
        self.assertEqual(len(md["final_positions"]), 10)

        ac = aho_corasick_search("AGATCGGAAGAGCGAATTCGGATCC", ["GAATTC", "GGATCC", "AGATCG"])
        self.assertEqual(ac["total_matches"], 3)

        astar = grid_pathfinding(size=12, walls=[[3, 4], [4, 4], [5, 4]], algorithm="astar")
        dijk = grid_pathfinding(size=12, walls=[[3, 4], [4, 4], [5, 4]], algorithm="dijkstra")
        self.assertTrue(astar["found"])
        self.assertEqual(astar["path_length"], dijk["path_length"])
        self.assertLessEqual(astar["nodes_explored"], dijk["nodes_explored"])


    def test_courseware_scientific_additions(self) -> None:
        mx = substitution_matrix_explorer("blosum62")
        self.assertEqual(len(mx["matrix"]), 20)
        self.assertEqual(len(mx["cells"]), 400)
        self.assertEqual(mx["diagonal"][0], 4)  # A/A in BLOSUM62
        self.assertLess(mx["expected_score"], 0)
        self.assertGreater(mx["information_bits"], 0)
        self.assertEqual(len(mx["background_freq"]), 20)

        pam = substitution_matrix_explorer("pam250")
        self.assertEqual(pam["name"], "pam250")
        self.assertEqual(pam["diagonal"][0], 2)  # A/A in PAM250

        ks = karlin_altschul_stats(raw_score=45, query_length=100, db_length=50_000_000, program="blastp")
        self.assertGreater(ks["bit_score"], 0)
        self.assertGreater(ks["e_value"], 0)
        self.assertEqual(len(ks["score_curve"]), 41)
        self.assertEqual(len(ks["db_curve"]), 9)
        better = karlin_altschul_stats(raw_score=80, query_length=100, db_length=50_000_000)
        self.assertLess(better["e_value"], ks["e_value"])
        self.assertGreater(better["bit_score"], ks["bit_score"])
        bigger_db = karlin_altschul_stats(raw_score=45, query_length=100, db_length=500_000_000)
        self.assertGreater(bigger_db["e_value"], ks["e_value"])

        pp = phase_plane("genetic_toggle_switch", grid=13)
        self.assertEqual(len(pp["field"]), 13 * 13)
        self.assertEqual(len(pp["equilibria"]), 3)
        self.assertGreater(len(pp["x_nullcline"]), 10)
        self.assertGreater(len(pp["y_nullcline"]), 10)

        lv = phase_plane("lotka_volterra", grid=9)
        self.assertEqual(len(lv["field"]), 81)
        self.assertIn("Prey", lv["species"])

        # The toggle switch is bistable: opposite starting points settle in opposite states.
        low_v = simulate_ode_rk4("genetic_toggle_switch", t_max=60.0, params={"u0": 0.2, "v0": 5.5})
        last = low_v["trajectory"][-1]
        self.assertGreater(last["Repressor_V"], last["Repressor_U"])
        low_u = simulate_ode_rk4("genetic_toggle_switch", t_max=60.0, params={"u0": 5.5, "v0": 0.2})
        last2 = low_u["trajectory"][-1]
        self.assertGreater(last2["Repressor_U"], last2["Repressor_V"])
        self.assertTrue(low_v["extra"]["bistable"])


class TestHelixForgeAPI(AsyncHTTPTestCase):
    def get_app(self):
        return make_app()

    def post_json(self, path: str, payload: dict) -> dict:
        resp = self.fetch(path, method="POST", body=json.dumps(payload))
        self.assertEqual(resp.code, 200, f"{path} failed: {resp.body}")
        data = json.loads(resp.body.decode("utf-8"))
        self.assertTrue(data["ok"])
        return data["data"]

    def test_all_api_endpoints(self) -> None:
        self.assertEqual(self.fetch("/api/health").code, 200)
        self.assertEqual(self.fetch("/api/samples").code, 200)
        self.assertEqual(self.fetch("/").code, 200)

        self.post_json("/api/align/global", {"seq1": "INTENTION", "seq2": "EXECUTION", "levenshtein": True})
        self.post_json("/api/align/local", {"seq1": "ATGCGAT", "seq2": "CGAT"})
        self.post_json("/api/align/dotplot", {"seq1": "ATGCGAT", "seq2": "ATGCGAT", "window": 3, "threshold": 3})
        self.post_json("/api/align/msa", {"sequences": ">a\nACGTAC\n>b\nACGTGC"})
        self.post_json("/api/blast", {"query": "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEG", "program": "blastp"})
        self.post_json("/api/hmm/decode", {"preset": "dishonest_casino", "sequence": "1 2 6 6 6 4"})
        self.post_json("/api/hmm/train", {"sequences": "AAATTTCGCGCG\nTTTAAACGCGCC", "states": ["S1", "S2"], "max_iter": 5})
        self.post_json("/api/hmm/profile", {"aligned_sequences": "ACGT\nACGA\nAGGT", "query": "ACGT"})
        self.post_json("/api/motif", {"sequences": "ATGCTATAAAAG\nCGATTATAAAAC\nTTTTTATAAAAT", "width": 6, "iterations": 40})
        self.post_json("/api/mc/fold", {"sequence": "HPHPPHHPHPPH", "steps": 200})
        self.post_json("/api/mc/gillespie", {"model": "toggle_switch", "t_max": 20})
        self.post_json("/api/mc/bayesian", {"seq1": "ACGTACGTACGT", "seq2": "ACGTAGGTACGT", "samples": 200})
        self.post_json("/api/mc/tsp", {"num_cities": 10, "steps": 300})
        self.post_json("/api/mc/ising", {"size": 10, "temperature": 2.1, "sweeps": 15})
        self.post_json("/api/mc/pi", {"samples": 200})
        self.post_json("/api/mc/mcmc2d", {"target": "banana", "steps": 300})
        self.post_json("/api/structure/predict", {"sequence": "MQIFVKTLTGKTITLEVE"})
        self.post_json("/api/structure/pdb", {"pdb_id": "1UBQ_AF"})
        self.post_json("/api/structure/matchmaker", {"pdb1": "1UBQ_AF", "pdb2": "1UBQ_AF"})
        self.post_json("/api/structure/pockets", {"pdb": "1UBQ_AF"})
        self.post_json("/api/structure/af3", {"pdb": "INSULIN_AB"})
        self.post_json("/api/structure/dms", {"sequence": "MQIFVKTLTGKT"})
        self.post_json("/api/structure/docking", {"pdb": "1UBQ_AF", "smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"})
        self.post_json("/api/genomics/dna", {"sequence": "ATGAAAGGGCCCTTTTGA"})
        self.post_json("/api/genomics/protein", {"sequence": "MQIFVKTLTG"})
        self.post_json("/api/genomics/digest", {"sequence": "ATGGAATTCGCGGATCCAAA"})
        self.post_json("/api/genomics/crispr", {"sequence": "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAG"})
        self.post_json("/api/genomics/fastq", {"fastq": "@R1\nACGTACGT\n+\nIIIIIIII"})
        self.post_json("/api/omics/pca", {"preset": "scrna_pbmc", "k_clusters": 4})
        self.post_json("/api/omics/volcano", {})
        self.post_json("/api/omics/cluster", {"sequences": ">a\nACGTACGT\n>b\nACGTACGA"})
        self.post_json("/api/phylo/tree", {"sequences": ">A\nACGTACGT\n>B\nACGTACGA\n>C\nACATACGA"})
        self.post_json("/api/phylo/dnds", {"cds1": "ATGAAAGGGCCCTTT", "cds2": "ATGAAGGGGCCCTTC"})
        self.post_json("/api/rna/fold", {"sequence": "GGGAAACCC"})
        self.post_json("/api/assembly/debruijn", {"reads": "ATGGCA\nTGGCAT\nGGCATT", "k": 4})
        self.post_json("/api/assembly/bwt", {"text": "BANANA", "pattern": "ANA", "raw_text": True, "run_benchmarks": True})
        self.post_json("/api/assembly/bwt/decode", {"bwt": "ANNB$AA", "primary_index": 4})
        self.post_json("/api/motif/benchmark", {"n_seqs": 6, "seq_len": 40})
        self.post_json("/api/mc/fold", {"mode": "offlattice_3d_remc", "sequence": "HPHPPHHPHPPH", "steps": 200})
        self.post_json("/api/mc/gillespie", {"model": "telegraph_autoreg", "solver": "compare", "t_max": 30})
        self.post_json("/api/mc/applications", {"mode": "integration", "samples": 1000})
        self.post_json("/api/mc/phylo_k2p", {"simulate": True, "n_steps": 450, "burn_in": 100})
        self.post_json("/api/popgen/sim", {"obs_aa": 25, "obs_ab": 50, "obs_bb": 25})
        self.post_json("/api/chem/smiles", {"smiles": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C"})
        self.post_json("/api/ngs/variants", {"reference": "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAG", "reads": "ATGGAGGAGCCGCAATCAGATCCTAG\nGAGGAGCCGCAATCAGATCCTAGCGT"})
        self.post_json("/api/ngs/gwas", {"n_snps": 180})
        self.post_json("/api/ngs/chipseq", {"length": 120})
        self.post_json("/api/systems/fba", {"glucose_max": 10, "oxygen_max": 20})
        self.post_json("/api/systems/ode", {"model": "lotka_volterra", "t_max": 25})
        self.post_json("/api/design/inverse_fold", {"target_ss": "CCHHHHHHHCCCEEEEECC", "steps": 200})
        self.post_json("/api/design/md", {"n_particles": 10, "steps": 60})
        self.post_json("/api/algo/aho_corasick", {"text": "ERROR SQL_INJECTION WARN", "patterns": "ERROR\nWARN"})
        self.post_json("/api/algo/pathfind", {"size": 12, "algorithm": "astar"})
        self.post_json("/api/align/matrix", {"matrix": "blosum62"})
        self.post_json("/api/align/matrix", {"matrix": "pam250"})
        self.post_json("/api/blast/stats", {"raw_score": 60, "query_length": 120, "db_length": 1000000, "program": "blastp"})
        self.post_json("/api/systems/phaseplane", {"model": "genetic_toggle_switch", "grid": 15})
        self.post_json("/api/systems/ode", {"model": "genetic_toggle_switch", "t_max": 30})


if __name__ == "__main__":
    unittest.main(verbosity=2)

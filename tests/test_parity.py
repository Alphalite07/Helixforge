"""Cross-engine numerical parity tests: Python backend (`engine/`) vs Standalone JS (`standalone/`)."""

from __future__ import annotations

import json
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from engine.algo_lab import aho_corasick_search, grid_pathfinding
from engine.alignment import multiple_sequence_alignment, needleman_wunsch, smith_waterman
from engine.blast import karlin_altschul_stats, run_blast
from engine.matrices import substitution_matrix_explorer
from engine.genomics import (
    analyze_dna_and_orfs,
    analyze_fastq_qc,
    analyze_protein_properties,
    design_crispr_grnas,
    restriction_digest,
)
from engine.hmm import HMM_PRESETS, forward_backward, viterbi_decode
from engine.ngs_gwas import call_variants_pileup
from engine.phylogenetics import build_phylogenetic_tree, calculate_dn_ds
from engine.rna_assembly import (
    analyze_smiles,
    bwt_decode,
    bwt_fm_search,
    de_bruijn_assemble,
    fold_rna_mfe,
    population_genetics_sim,
)
from engine.structural_pro import kabsch_align_structures
from engine.structure import get_sample_structures
from engine.systems_bio import phase_plane, solve_fba_central_carbon


def _run_js_batch(requests: list[tuple[str, dict]]) -> list[dict]:
    """Execute a batch of endpoint calls against standalone/engine_core.js + engine_bio2.js in Node."""
    runner = r"""
const fs = require("fs");
require("./standalone/engine_core.js");
const engine = require("./standalone/engine_bio2.js");
const reqs = JSON.parse(fs.readFileSync(0, "utf8"));
(async () => {
  const out = [];
  for (const [url, payload] of reqs) {
    out.push(await engine.handle(url, payload));
  }
  process.stdout.write(JSON.stringify(out));
})().catch((e) => { console.error(e); process.exit(1); });
"""
    proc = subprocess.run(
        ["node", "-e", runner],
        input=json.dumps(requests),
        text=True,
        capture_output=True,
        cwd=str(ROOT),
        check=True,
    )
    return json.loads(proc.stdout)


class TestPythonJSParity(unittest.TestCase):
    """Verify deterministic scientific parity between Python engine and Standalone JS engine."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.requests = [
            ("/api/align/global", {"seq1": "HEAGAWGHEE", "seq2": "PAWHEAE", "matrix": "blosum62", "affine": False, "gap_open": -5}),
            ("/api/align/global", {"seq1": "INTENTION", "seq2": "EXECUTION", "levenshtein": True}),
            ("/api/align/local", {"seq1": "XXXXATGCGATYYYY", "seq2": "ZZZATGCGATWWW", "matrix": "identity"}),
            ("/api/align/msa", {"sequences": ">S1\nMVLSPADKTN\n>S2\nMVLSGEDKSN\n>S3\nMSLSDKDKAA", "matrix": "blosum62"}),
            ("/api/blast", {"query": "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG", "program": "blastp"}),
            ("/api/hmm/decode", {"preset": "cpg_island", "sequence": HMM_PRESETS["cpg_island"]["sample_seq"]}),
            ("/api/hmm/decode", {"preset": "dishonest_casino", "sequence": HMM_PRESETS["dishonest_casino"]["sample_seq"]}),
            ("/api/assembly/bwt", {"text": "BANANA", "pattern": "ANA", "raw_text": True}),
            ("/api/assembly/bwt", {"text": "GATTACA", "pattern": "AC", "seq_type": "DNA"}),
            ("/api/assembly/bwt/decode", {"bwt": "ANNB$AA", "primary_index": 4}),
            ("/api/assembly/debruijn", {"reads": "ATGGCA\nTGGCAT\nGGCATT\nGCATTC", "k": 4}),
            ("/api/rna/fold", {"sequence": "GGGAAACCCUUUGGGAAACCC"}),
            ("/api/systems/fba", {"glucose_max": 10.0, "oxygen_max": 20.0}),
            ("/api/systems/fba", {"glucose_max": 10.0, "oxygen_max": 0.0}),
            ("/api/phylo/tree", {"sequences": ">A\nACGTACGT\n>B\nACGTACGA\n>C\nACATACGA", "method": "upgma", "model": "jukes_cantor"}),
            ("/api/phylo/dnds", {"cds1": "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCA", "cds2": "ATGGAGGAGCCGCAATCAGATCCTAGCGTTGAACCCCCTCTGAGTCAGGAAACATTTTCA"}),
            ("/api/algo/aho_corasick", {"text": "AGATCGGAAGAGCGAATTCGGATCC", "patterns": "GAATTC\nGGATCC\nAGATCG"}),
            ("/api/algo/pathfind", {"size": 12, "walls": [[3, 4], [4, 4], [5, 4]], "start": [1, 1], "goal": [10, 10], "algorithm": "astar"}),
            ("/api/popgen/sim", {"obs_aa": 45, "obs_ab": 40, "obs_bb": 15}),
            ("/api/chem/smiles", {"smiles": "CC(=O)OC1=CC=CC=C1C(=O)O"}),
            ("/api/genomics/dna", {"sequence": "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCA"}),
            ("/api/genomics/protein", {"sequence": "MQIFVKTLTGKTITLEVEPS"}),
            ("/api/genomics/digest", {"sequence": "ATGGAATTCGCGGATCCAAA"}),
            ("/api/genomics/crispr", {"sequence": "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAG", "nuclease": "SpCas9"}),
            ("/api/genomics/fastq", {"fastq": "@R1\nACGTACGT\n+\nIIIIIIII\n@R2\nTGCATGCA\n+\nHHHHHHHH"}),
            ("/api/ngs/variants", {"reference": "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAG", "reads": "ATGGAGGAGCCGCAATCAGATCCTAG\nGAGGAGCCGCAATCAGATCCTAGCGT"}),
            ("/api/structure/matchmaker", {"pdb1": "1UBQ_AF", "pdb2": "1UBQ_AF"}),
            ("/api/align/matrix", {"matrix": "blosum62"}),
            ("/api/blast/stats", {"raw_score": 50, "query_length": 100, "db_length": 50000000, "program": "blastp"}),
            ("/api/systems/phaseplane", {"model": "genetic_toggle_switch", "grid": 11}),
        ]
        cls.js_results = _run_js_batch(cls.requests)

    def test_alignment_and_blast_parity(self) -> None:
        py_nw = needleman_wunsch("HEAGAWGHEE", "PAWHEAE", matrix="blosum62", affine=False, gap_open=-5)
        js_nw = self.js_results[0]
        self.assertEqual(py_nw["score"], js_nw["score"])
        self.assertEqual(py_nw["aligned_seq1"], js_nw["aligned_seq1"])
        self.assertEqual(py_nw["aligned_seq2"], js_nw["aligned_seq2"])

        py_lev = needleman_wunsch("INTENTION", "EXECUTION", levenshtein=True)
        self.assertEqual(py_lev["edit_distance"], self.js_results[1]["edit_distance"])

        py_sw = smith_waterman("XXXXATGCGATYYYY", "ZZZATGCGATWWW", matrix="identity")
        self.assertEqual(py_sw["score"], self.js_results[2]["score"])
        self.assertEqual(py_sw["aligned_seq1"], self.js_results[2]["aligned_seq1"])

        py_msa = multiple_sequence_alignment([
            {"name": "S1", "seq": "MVLSPADKTN"},
            {"name": "S2", "seq": "MVLSGEDKSN"},
            {"name": "S3", "seq": "MSLSDKDKAA"},
        ], matrix="blosum62")
        self.assertEqual(py_msa["consensus"], self.js_results[3]["consensus"])

        py_bl = run_blast("MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG", program="blastp")
        self.assertEqual(py_bl["hits"][0]["id"], self.js_results[4]["hits"][0]["id"])
        self.assertAlmostEqual(py_bl["hits"][0]["bit_score"], self.js_results[4]["hits"][0]["bit_score"], places=1)

    def test_hmm_parity(self) -> None:
        for idx, key in [(5, "cpg_island"), (6, "dishonest_casino")]:
            cfg = HMM_PRESETS[key]
            py_v = viterbi_decode(cfg["sample_seq"], cfg["states"], cfg["start_prob"], cfg["trans_prob"], cfg["emit_prob"])
            py_fb = forward_backward(cfg["sample_seq"], cfg["states"], cfg["start_prob"], cfg["trans_prob"], cfg["emit_prob"])
            js = self.js_results[idx]
            self.assertEqual(py_v["viterbi_path"], js["viterbi_path"])
            self.assertAlmostEqual(py_v["log_probability"], js["viterbi_log_prob"], places=2)
            self.assertAlmostEqual(py_fb["log_likelihood"], js["forward_log_likelihood"], places=2)

    def test_bwt_debruijn_rna_parity(self) -> None:
        py_b1 = bwt_fm_search("BANANA", "ANA", raw_text=True)
        js_b1 = self.js_results[7]
        self.assertEqual(py_b1["bwt"], js_b1["bwt"])
        self.assertEqual(py_b1["primary_index"], js_b1["primary_index"])
        self.assertEqual(py_b1["suffix_array"], js_b1["suffix_array"])
        self.assertEqual(py_b1["match_positions_1based"], js_b1["match_positions_1based"])

        py_b2 = bwt_fm_search("GATTACA", "AC", seq_type="DNA")
        js_b2 = self.js_results[8]
        self.assertEqual(py_b2["bwt"], js_b2["bwt"])
        self.assertEqual(py_b2["primary_index"], js_b2["primary_index"])
        self.assertEqual(py_b2["match_positions_1based"], js_b2["match_positions_1based"])

        py_dec = bwt_decode("ANNB$AA", primary_index=4)
        self.assertEqual(py_dec["decoded"], self.js_results[9]["decoded"])

        py_dbg = de_bruijn_assemble(["ATGGCA", "TGGCAT", "GGCATT", "GCATTC"], k=4)
        self.assertEqual(py_dbg["contigs"], self.js_results[10]["contigs"])
        self.assertEqual(py_dbg["n50"], self.js_results[10]["n50"])

        py_rna = fold_rna_mfe("GGGAAACCCUUUGGGAAACCC")
        self.assertEqual(py_rna["dot_bracket"], self.js_results[11]["dot_bracket"])
        self.assertAlmostEqual(py_rna["mfe_kcal_mol"], self.js_results[11]["mfe_kcal_mol"], places=2)

    def test_systems_phylo_algo_popgen_chem_parity(self) -> None:
        py_aer = solve_fba_central_carbon(10.0, 20.0)
        py_ana = solve_fba_central_carbon(10.0, 0.0)
        self.assertAlmostEqual(py_aer["atp_flux"], self.js_results[12]["atp_flux"], places=2)
        self.assertAlmostEqual(py_ana["atp_flux"], self.js_results[13]["atp_flux"], places=2)

        py_tr = build_phylogenetic_tree(
            [{"name": "A", "seq": "ACGTACGT"}, {"name": "B", "seq": "ACGTACGA"}, {"name": "C", "seq": "ACATACGA"}],
            method="upgma",
            model="jukes_cantor",
        )
        import re
        self.assertEqual(re.sub(r"[0-9.]+", "#", py_tr["newick"]), re.sub(r"[0-9.]+", "#", self.js_results[14]["newick"]))
        py_nums = [float(x) for x in re.findall(r"[0-9]+\.[0-9]+", py_tr["newick"])]
        js_nums = [float(x) for x in re.findall(r"[0-9]+\.[0-9]+", self.js_results[14]["newick"])]
        for a, b in zip(py_nums, js_nums):
            self.assertAlmostEqual(a, b, delta=0.001)

        py_ds = calculate_dn_ds("ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCA", "ATGGAGGAGCCGCAATCAGATCCTAGCGTTGAACCCCCTCTGAGTCAGGAAACATTTTCA")
        self.assertAlmostEqual(py_ds["dN_dS"], self.js_results[15]["dN_dS"], places=3)

        py_ac = aho_corasick_search("AGATCGGAAGAGCGAATTCGGATCC", ["GAATTC", "GGATCC", "AGATCG"])
        self.assertEqual(py_ac["total_matches"], self.js_results[16]["total_matches"])

        py_pf = grid_pathfinding(size=12, walls=[[3, 4], [4, 4], [5, 4]], start=[1, 1], goal=[10, 10], algorithm="astar")
        self.assertEqual(py_pf["path_length"], self.js_results[17]["path_length"])

        py_pg = population_genetics_sim(obs_aa=45, obs_ab=40, obs_bb=15)
        self.assertAlmostEqual(py_pg["hwe"]["chi_square"], self.js_results[18]["hwe"]["chi_square"], places=3)

        py_sm = analyze_smiles("CC(=O)OC1=CC=CC=C1C(=O)O")
        self.assertEqual(py_sm["formula"], self.js_results[19]["formula"])
        self.assertAlmostEqual(py_sm["molecular_weight"], self.js_results[19]["molecular_weight"], places=1)
        self.assertEqual(py_sm["lipinski_pass"], self.js_results[19]["lipinski_pass"])

    def test_genomics_ngs_structure_parity(self) -> None:
        py_dna = analyze_dna_and_orfs("ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCA")
        self.assertAlmostEqual(py_dna["gc_pct"], self.js_results[20]["gc_pct"], places=2)
        self.assertAlmostEqual(py_dna["tm_celsius"], self.js_results[20]["tm_celsius"], places=2)

        py_pr = analyze_protein_properties("MQIFVKTLTGKTITLEVEPS")
        self.assertAlmostEqual(py_pr["molecular_weight_da"], self.js_results[21]["molecular_weight_da"], places=1)
        self.assertAlmostEqual(py_pr["isoelectric_point"], self.js_results[21]["isoelectric_point"], places=2)

        py_dg = restriction_digest("ATGGAATTCGCGGATCCAAA")
        self.assertEqual(py_dg["fragments_bp"], self.js_results[22]["fragments_bp"])

        py_cr = design_crispr_grnas("ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAG", nuclease="SpCas9")
        self.assertEqual(len(py_cr["guides"]), len(self.js_results[23]["guides"]))

        py_fq = analyze_fastq_qc("@R1\nACGTACGT\n+\nIIIIIIII\n@R2\nTGCATGCA\n+\nHHHHHHHH")
        self.assertAlmostEqual(py_fq["overall_mean_q"], self.js_results[24]["overall_mean_q"], places=2)

        py_vc = call_variants_pileup("ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAG", ["ATGGAGGAGCCGCAATCAGATCCTAG", "GAGGAGCCGCAATCAGATCCTAGCGT"])
        self.assertEqual(py_vc["variants_count"], self.js_results[25]["variants_count"])

        ubq = get_sample_structures()["1UBQ_AF"]["pdb"]
        py_mm = kabsch_align_structures(ubq, ubq)
        self.assertAlmostEqual(py_mm["rmsd_angstrom"], self.js_results[26]["rmsd_angstrom"], places=3)

        py_mat = substitution_matrix_explorer("blosum62")
        self.assertEqual(py_mat["order"], self.js_results[27]["order"])
        self.assertEqual(py_mat["matrix"][0][0], self.js_results[27]["matrix"][0][0])

        py_ka = karlin_altschul_stats(50, 100, 50000000, "blastp")
        self.assertAlmostEqual(py_ka["bit_score"], self.js_results[28]["bit_score"], places=2)
        self.assertAlmostEqual(py_ka["e_value"], self.js_results[28]["e_value"], delta=max(1e-6, py_ka["e_value"] * 1e-3))

        py_pp = phase_plane("genetic_toggle_switch", grid=11)
        self.assertEqual(len(py_pp["equilibria"]), len(self.js_results[29]["equilibria"]))


if __name__ == "__main__":
    unittest.main(verbosity=2)

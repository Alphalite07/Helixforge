"""HelixForge Web Server — Unified Bioinformatics & Algorithm Workbench API."""

from __future__ import annotations

import argparse
import json
import os
import sys
import traceback
from pathlib import Path
from typing import Any, Callable

__version__ = "1.2.0"

import tornado.ioloop
import tornado.web

BASE_DIR = Path(__file__).resolve().parent
if str(BASE_DIR) not in sys.path:
    sys.path.insert(0, str(BASE_DIR))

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
from engine.hmm import (
    HMM_PRESETS,
    baum_welch_train,
    build_profile_hmm,
    forward_backward,
    viterbi_decode,
)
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
from engine.structure import (
    fetch_alphafold_db,
    fetch_rcsb_pdb,
    fold_with_esmfold_or_local,
    get_sample_structures,
    parse_pdb_structure,
    predict_secondary_structure,
)
from engine.matrices import substitution_matrix_explorer
from engine.systems_bio import phase_plane, simulate_ode_rk4, solve_fba_central_carbon


def _parse_sequences_payload(raw: Any) -> list[dict[str, str]]:
    if isinstance(raw, list):
        out = []
        for idx, item in enumerate(raw):
            if isinstance(item, dict):
                out.append({"name": str(item.get("name", f"Seq_{idx+1}")), "seq": str(item.get("seq", ""))})
            else:
                out.append({"name": f"Seq_{idx+1}", "seq": str(item)})
        return out
    text = str(raw or "")
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if any(ln.startswith(">") for ln in lines):
        records: list[dict[str, str]] = []
        name = None
        buf: list[str] = []
        for ln in lines:
            if ln.startswith(">"):
                if name is not None and buf:
                    records.append({"name": name, "seq": "".join(buf)})
                name = ln[1:].strip() or f"Seq_{len(records)+1}"
                buf = []
            else:
                buf.append(ln)
        if name is not None and buf:
            records.append({"name": name, "seq": "".join(buf)})
        return records
    return [{"name": f"Seq_{i+1}", "seq": ln} for i, ln in enumerate(lines)]


def _resolve_pdb_text(pdb_id_or_text: str) -> str:
    if "ATOM" in pdb_id_or_text or "HETATM" in pdb_id_or_text:
        return pdb_id_or_text
    samples = get_sample_structures()
    pid = pdb_id_or_text.strip().upper()
    if pid in samples:
        return samples[pid]["pdb"]
    return fetch_rcsb_pdb(pid)["pdb_text"]


class BaseApiHandler(tornado.web.RequestHandler):
    def set_default_headers(self) -> None:
        self.set_header("Content-Type", "application/json; charset=utf-8")
        self.set_header("Cache-Control", "no-store")

    def json_body(self) -> dict[str, Any]:
        if not self.request.body:
            return {}
        return json.loads(self.request.body.decode("utf-8"))

    def send_ok(self, data: Any) -> None:
        self.write(json.dumps({"ok": True, "data": data}))

    def send_err(self, message: str, status: int = 400) -> None:
        self.set_status(status)
        self.write(json.dumps({"ok": False, "error": message}))


def make_post_handler(fn: Callable[[dict[str, Any]], Any]) -> type[BaseApiHandler]:
    class Handler(BaseApiHandler):
        def post(self) -> None:
            try:
                body = self.json_body()
                result = fn(body)
                self.send_ok(result)
            except ValueError as exc:
                self.send_err(str(exc), status=400)
            except RuntimeError as exc:
                self.send_err(str(exc), status=502)
            except Exception as exc:
                traceback.print_exc()
                self.send_err(f"Internal error: {exc}", status=500)

    return Handler


class HealthHandler(BaseApiHandler):
    def get(self) -> None:
        self.send_ok({
            "service": "HelixForge — Bioinformatics & Algorithm Workbench",
            "version": __version__,
            "modules": [
                "alignment", "msa", "blast", "hmm", "motif", "montecarlo", "sandbox_mc",
                "alphafold3", "chimerax_3d", "matchmaker", "pockets_docking", "dms",
                "inverse_folding", "molecular_dynamics",
                "genomics", "scrnaseq_pca", "volcano_de", "ngs_variants", "gwas", "chipseq",
                "fba_metabolism", "ode_rk4", "aho_corasick", "pathfinding",
                "phylogenetics", "rna_folding", "assembly", "bwt", "popgen", "cheminformatics",
            ],
        })


class SamplesHandler(BaseApiHandler):
    def get(self) -> None:
        samples = get_sample_structures()
        self.send_ok({
            "structures": [{"id": k, "name": v["name"], "source": v["source"]} for k, v in samples.items()],
            "hmm_presets": HMM_PRESETS,
        })


class NoCacheStaticHandler(tornado.web.StaticFileHandler):
    def set_extra_headers(self, path: str) -> None:
        self.set_header("Cache-Control", "no-store, no-cache, must-revalidate, max-age=0")
        self.set_header("Pragma", "no-cache")


class IndexHandler(tornado.web.RequestHandler):
    def get(self) -> None:
        self.set_header("Cache-Control", "no-store")
        index_path = BASE_DIR / "static" / "index.html"
        with open(index_path, "r", encoding="utf-8") as f:
            self.write(f.read())


# Endpoint adapters
def _ep_align_global(b: dict[str, Any]) -> Any:
    return needleman_wunsch(
        b.get("seq1", ""),
        b.get("seq2", ""),
        matrix=b.get("matrix", "identity"),
        match=int(b.get("match", 2)),
        mismatch=int(b.get("mismatch", -1)),
        gap_open=int(b.get("gap_open", -5)),
        gap_extend=int(b.get("gap_extend", -1)),
        affine=bool(b.get("affine", True)),
        token_mode=b.get("token_mode", "char"),
        levenshtein=bool(b.get("levenshtein", False)),
    )


def _ep_align_local(b: dict[str, Any]) -> Any:
    return smith_waterman(
        b.get("seq1", ""),
        b.get("seq2", ""),
        matrix=b.get("matrix", "identity"),
        match=int(b.get("match", 3)),
        mismatch=int(b.get("mismatch", -2)),
        gap_penalty=int(b.get("gap_penalty", -2)),
        token_mode=b.get("token_mode", "char"),
    )


def _ep_dotplot(b: dict[str, Any]) -> Any:
    return dot_plot(b.get("seq1", ""), b.get("seq2", ""), window=int(b.get("window", 5)), threshold=int(b.get("threshold", 4)))


def _ep_msa(b: dict[str, Any]) -> Any:
    return multiple_sequence_alignment(_parse_sequences_payload(b.get("sequences", "")), matrix=b.get("matrix", "blosum62"), gap_penalty=int(b.get("gap_penalty", -4)))


def _ep_blast(b: dict[str, Any]) -> Any:
    return run_blast(
        query=b.get("query", ""),
        program=b.get("program", "blastp"),
        custom_db_fasta=b.get("custom_db_fasta", ""),
        word_size=int(b["word_size"]) if b.get("word_size") else None,
        evalue_cutoff=float(b.get("evalue_cutoff", 10.0)),
    )


def _ep_hmm_decode(b: dict[str, Any]) -> Any:
    preset_key = b.get("preset")
    if preset_key and preset_key in HMM_PRESETS and not b.get("custom_params"):
        cfg = HMM_PRESETS[preset_key]
        states, start_p, trans_p, emit_p = cfg["states"], cfg["start_prob"], cfg["trans_prob"], cfg["emit_prob"]
    else:
        states, start_p, trans_p, emit_p = b["states"], b["start_prob"], b["trans_prob"], b["emit_prob"]
    seq = b.get("sequence", "")
    vit = viterbi_decode(seq, states, start_p, trans_p, emit_p)
    fb = forward_backward(seq, states, start_p, trans_p, emit_p)
    return {
        "sequence": vit["sequence"],
        "tokens": vit["tokens"],
        "states": states,
        "viterbi_path": vit["viterbi_path"],
        "viterbi_log_prob": vit["log_probability"],
        "segments": vit["segments"],
        "trellis": vit["trellis"],
        "forward_log_likelihood": fb["log_likelihood"],
        "posterior": fb["posterior"],
        "params": {"start_prob": start_p, "trans_prob": trans_p, "emit_prob": emit_p},
    }


def _ep_hmm_train(b: dict[str, Any]) -> Any:
    seqs = [r["seq"] for r in _parse_sequences_payload(b.get("sequences", ""))]
    states = b.get("states") or ["State_1", "State_2"]
    alphabet = b.get("alphabet") or []
    return baum_welch_train(seqs, states, alphabet, max_iter=int(b.get("max_iter", 25)))


def _ep_hmm_profile(b: dict[str, Any]) -> Any:
    seqs = [r["seq"] for r in _parse_sequences_payload(b.get("aligned_sequences", ""))]
    return build_profile_hmm(seqs, query=b.get("query", ""))


def _ep_align_matrix(b: dict[str, Any]) -> Any:
    return substitution_matrix_explorer(str(b.get("matrix", "blosum62")))


def _ep_blast_stats(b: dict[str, Any]) -> Any:
    return karlin_altschul_stats(
        raw_score=float(b.get("raw_score", 50.0)),
        query_length=int(b.get("query_length", 100)),
        db_length=int(b.get("db_length", 5_000_000)),
        program=str(b.get("program", "blastp")),
        evalue_cutoff=float(b.get("evalue_cutoff", 10.0)),
    )


def _ep_systems_phase(b: dict[str, Any]) -> Any:
    return phase_plane(
        model=str(b.get("model", "genetic_toggle_switch")),
        grid=int(b.get("grid", 21)),
        x_max=b.get("x_max"),
        y_max=b.get("y_max"),
        params=b.get("params"),
    )


def _ep_motif(b: dict[str, Any]) -> Any:
    seqs = [r["seq"] for r in _parse_sequences_payload(b.get("sequences", ""))]
    method = b.get("method", "gibbs")
    width = int(b.get("width", 8))
    raw_text = bool(b.get("raw_text", False))
    if method == "em":
        return em_motif_finder(seqs, motif_width=width, iterations=int(b.get("iterations", 40)), raw_text=raw_text)
    return gibbs_motif_sampler(
        seqs,
        motif_width=width,
        iterations=int(b.get("iterations", 200)),
        restarts=int(b.get("restarts", 5)),
        pseudocount=float(b.get("pseudocount", 0.5)),
        raw_text=raw_text,
        patience=int(b.get("patience", 50)),
        annealing=bool(b.get("annealing", False)),
        target_motif=str(b.get("target_motif", "")),
    )


def _ep_motif_benchmark(b: dict[str, Any]) -> Any:
    return generate_planted_motif_benchmark(
        n_seqs=int(b.get("n_seqs", 20)),
        seq_len=int(b.get("seq_len", 80)),
        planted_motif=str(b.get("planted_motif", "TATAWAWR")),
        mutation_rate=float(b.get("mutation_rate", 0.10)),
        seed=int(b.get("seed", 42)),
    )


def _ep_mc_fold(b: dict[str, Any]) -> Any:
    if b.get("mode", "lattice_2d") == "offlattice_3d_remc":
        return off_lattice_protein_remc(
            b.get("sequence", "HPHPPHHPHPPHPHHPPHPH"),
            n_replicas=int(b.get("n_replicas", 6)),
            t_min=float(b.get("temp_end", 0.15)),
            t_max=float(b.get("temp_start", 2.0)),
            steps=int(b.get("steps", 900)),
            swap_interval=int(b.get("swap_interval", 20)),
        )
    return hp_lattice_folding_mc(
        b.get("sequence", "HPHPPHHPHPPHPHHPPHPH"),
        steps=int(b.get("steps", 1500)),
        temp_start=float(b.get("temp_start", 2.5)),
        temp_end=float(b.get("temp_end", 0.2)),
    )


def _ep_mc_gillespie(b: dict[str, Any]) -> Any:
    return gillespie_ssa(
        model=b.get("model", "gene_expression"),
        t_max=float(b.get("t_max", 50.0)),
        params=b.get("params"),
        solver=str(b.get("solver", "ssa")),
    )


def _ep_mc_bayesian(b: dict[str, Any]) -> Any:
    return mcmc_jukes_cantor(b.get("seq1", ""), b.get("seq2", ""), samples=int(b.get("samples", 1200)))


def _ep_mc_phylo_k2p(b: dict[str, Any]) -> Any:
    return bayesian_phylo_k2p_mcmc(
        seq1=str(b.get("seq1", "")),
        seq2=str(b.get("seq2", "")),
        n_chains=int(b.get("n_chains", 4)),
        n_steps=int(b.get("n_steps", 2400)),
        burn_in=int(b.get("burn_in", 600)),
        simulate=bool(b.get("simulate", False)),
        true_d=float(b.get("true_d", 0.38)),
        true_kappa=float(b.get("true_kappa", 3.4)),
        seq_len=int(b.get("seq_len", 900)),
    )


def _ep_mc_applications(b: dict[str, Any]) -> Any:
    return mc_applications(
        mode=str(b.get("mode", "integration")),
        samples=int(b.get("samples", 8000)),
        integrand=str(b.get("integrand", "exp_neg_x2")),
        dim=int(b.get("dim", 2)),
        n_walkers=int(b.get("n_walkers", 250)),
        n_steps=int(b.get("n_steps", 120)),
        n_resamples=int(b.get("n_resamples", 2000)),
    )


def _ep_mc_tsp(b: dict[str, Any]) -> Any:
    return tsp_simulated_annealing(
        cities=b.get("cities"),
        num_cities=int(b.get("num_cities", 20)),
        steps=int(b.get("steps", 2500)),
        temp_start=float(b.get("temp_start", 120.0)),
        temp_end=float(b.get("temp_end", 0.2)),
    )


def _ep_mc_ising(b: dict[str, Any]) -> Any:
    return ising_model_2d(
        size=int(b.get("size", 24)),
        temperature=float(b.get("temperature", 2.27)),
        sweeps=int(b.get("sweeps", 80)),
    )


def _ep_mc_pi(b: dict[str, Any]) -> Any:
    return monte_carlo_pi(samples=int(b.get("samples", 1200)))


def _ep_mc_mcmc2d(b: dict[str, Any]) -> Any:
    return mcmc_2d_sampler(
        target=b.get("target", "banana"),
        steps=int(b.get("steps", 1200)),
        step_size=float(b.get("step_size", 0.65)),
    )


def _ep_struct_predict(b: dict[str, Any]) -> Any:
    return predict_secondary_structure(b.get("sequence", ""))


def _ep_struct_fold(b: dict[str, Any]) -> Any:
    res = fold_with_esmfold_or_local(b.get("sequence", ""))
    res["af3_metrics"] = compute_af3_complex_metrics(res["pdb_text"])
    return res


def _ep_struct_fetch_pdb(b: dict[str, Any]) -> Any:
    if b.get("pdb_text"):
        parsed = parse_pdb_structure(b["pdb_text"])
        parsed["source"] = "Uploaded / Custom PDB"
        parsed["title"] = b.get("title", "Custom Structure")
    else:
        parsed = fetch_rcsb_pdb(b.get("pdb_id", "1UBQ_AF"))
    parsed["af3_metrics"] = compute_af3_complex_metrics(parsed["pdb_text"])
    return parsed


def _ep_struct_alphafold(b: dict[str, Any]) -> Any:
    res = fetch_alphafold_db(b.get("uniprot_id", "P04637"))
    res["af3_metrics"] = compute_af3_complex_metrics(res["pdb_text"])
    return res


def _ep_struct_matchmaker(b: dict[str, Any]) -> Any:
    p1 = _resolve_pdb_text(b.get("pdb1", "1UBQ_AF"))
    p2 = _resolve_pdb_text(b.get("pdb2", "1UBQ_AF"))
    return kabsch_align_structures(p1, p2)


def _ep_struct_pockets(b: dict[str, Any]) -> Any:
    pdb_text = _resolve_pdb_text(b.get("pdb", "1UBQ_AF"))
    return find_binding_pockets(pdb_text)


def _ep_struct_af3(b: dict[str, Any]) -> Any:
    pdb_text = _resolve_pdb_text(b.get("pdb", "INSULIN_AB"))
    return compute_af3_complex_metrics(pdb_text)


def _ep_struct_dms(b: dict[str, Any]) -> Any:
    return deep_mutational_scan(b.get("sequence", ""))


def _ep_struct_docking(b: dict[str, Any]) -> Any:
    pdb_text = _resolve_pdb_text(b.get("pdb", "1UBQ_AF"))
    return score_ligand_docking(pdb_text, ligand_smiles=b.get("smiles", "CC(=O)OC1=CC=CC=C1C(=O)O"))


def _ep_genomics_dna(b: dict[str, Any]) -> Any:
    return analyze_dna_and_orfs(b.get("sequence", ""), min_orf_aa=int(b.get("min_orf_aa", 12)), window=int(b.get("window", 20)))


def _ep_genomics_protein(b: dict[str, Any]) -> Any:
    return analyze_protein_properties(b.get("sequence", ""))


def _ep_genomics_digest(b: dict[str, Any]) -> Any:
    return restriction_digest(b.get("sequence", ""), enzymes=b.get("enzymes"), circular=bool(b.get("circular", False)))


def _ep_genomics_crispr(b: dict[str, Any]) -> Any:
    return design_crispr_grnas(b.get("sequence", ""), nuclease=b.get("nuclease", "SpCas9"))


def _ep_genomics_fastq(b: dict[str, Any]) -> Any:
    return analyze_fastq_qc(b.get("fastq", ""))


def _ep_omics_pca(b: dict[str, Any]) -> Any:
    return run_pca_clustering(preset=b.get("preset", "scrna_pbmc"), csv_text=b.get("csv_text", ""), k_clusters=int(b.get("k_clusters", 4)))


def _ep_omics_volcano(b: dict[str, Any]) -> Any:
    return differential_expression_volcano(seed=int(b.get("seed", 42)))


def _ep_omics_cluster(b: dict[str, Any]) -> Any:
    return cluster_sequences_kmer(_parse_sequences_payload(b.get("sequences", "")), k=int(b.get("k", 4)), min_jaccard=float(b.get("min_jaccard", 0.25)))


def _ep_phylo_tree(b: dict[str, Any]) -> Any:
    return build_phylogenetic_tree(_parse_sequences_payload(b.get("sequences", "")), method=b.get("method", "nj"), model=b.get("model", "jukes_cantor"))


def _ep_phylo_dnds(b: dict[str, Any]) -> Any:
    return calculate_dn_ds(b.get("cds1", ""), b.get("cds2", ""))


def _ep_rna_fold(b: dict[str, Any]) -> Any:
    return fold_rna_mfe(b.get("sequence", ""), min_loop=int(b.get("min_loop", 3)))


def _ep_debruijn(b: dict[str, Any]) -> Any:
    reads = [r["seq"] for r in _parse_sequences_payload(b.get("reads", ""))]
    return de_bruijn_assemble(reads, k=int(b.get("k", 5)), raw_text=bool(b.get("raw_text", False)))


def _ep_bwt(b: dict[str, Any]) -> Any:
    return bwt_fm_search(
        b.get("text", ""),
        b.get("pattern", ""),
        raw_text=bool(b.get("raw_text", False)),
        seq_type=str(b.get("seq_type", "AUTO")),
        run_benchmarks=bool(b.get("run_benchmarks", False)),
    )


def _ep_bwt_decode(b: dict[str, Any]) -> Any:
    p_idx = b.get("primary_index")
    p_idx_int = int(p_idx) if p_idx not in (None, "") else None
    return bwt_decode(b.get("bwt", ""), primary_index=p_idx_int)


def _ep_popgen(b: dict[str, Any]) -> Any:
    return population_genetics_sim(
        obs_aa=int(b.get("obs_aa", 45)),
        obs_ab=int(b.get("obs_ab", 40)),
        obs_bb=int(b.get("obs_bb", 15)),
        pop_size=int(b.get("pop_size", 100)),
        generations=int(b.get("generations", 60)),
        num_replicates=int(b.get("num_replicates", 6)),
        init_p=float(b.get("init_p", 0.5)),
    )


def _ep_smiles(b: dict[str, Any]) -> Any:
    return analyze_smiles(b.get("smiles", ""))


def _ep_ngs_variants(b: dict[str, Any]) -> Any:
    reads = [r["seq"] for r in _parse_sequences_payload(b.get("reads", ""))]
    return call_variants_pileup(b.get("reference", ""), reads)


def _ep_ngs_gwas(b: dict[str, Any]) -> Any:
    return gwas_manhattan(n_snps=int(b.get("n_snps", 360)), seed=int(b.get("seed", 42)))


def _ep_ngs_chipseq(b: dict[str, Any]) -> Any:
    return chipseq_peak_caller(length=int(b.get("length", 160)), z_thresh=float(b.get("z_thresh", 2.5)))


def _ep_systems_fba(b: dict[str, Any]) -> Any:
    return solve_fba_central_carbon(glucose_max=float(b.get("glucose_max", 10.0)), oxygen_max=float(b.get("oxygen_max", 20.0)))


def _ep_systems_ode(b: dict[str, Any]) -> Any:
    return simulate_ode_rk4(model=b.get("model", "repressilator"), t_max=float(b.get("t_max", 40.0)), params=b.get("params"))


def _ep_design_invfold(b: dict[str, Any]) -> Any:
    return inverse_folding_design(target_ss=b.get("target_ss", "CCHHHHHHHHHCCCCEEEEECCCCEEEEECCCC"), steps=int(b.get("steps", 1000)))


def _ep_design_md(b: dict[str, Any]) -> Any:
    return simulate_verlet_md(n_particles=int(b.get("n_particles", 16)), temperature=float(b.get("temperature", 1.0)), steps=int(b.get("steps", 200)))


def _ep_algo_ac(b: dict[str, Any]) -> Any:
    pats = [p.strip() for p in str(b.get("patterns", "")).replace(",", "\n").splitlines() if p.strip()]
    return aho_corasick_search(b.get("text", ""), pats, case_sensitive=bool(b.get("case_sensitive", False)))


def _ep_algo_path(b: dict[str, Any]) -> Any:
    return grid_pathfinding(
        size=int(b.get("size", 16)),
        walls=b.get("walls"),
        start=b.get("start"),
        goal=b.get("goal"),
        algorithm=b.get("algorithm", "astar"),
    )


def make_app() -> tornado.web.Application:
    static_path = str(BASE_DIR / "static")
    routes = [
        (r"/", IndexHandler),
        (r"/api/health", HealthHandler),
        (r"/api/samples", SamplesHandler),
        (r"/api/align/global", make_post_handler(_ep_align_global)),
        (r"/api/align/local", make_post_handler(_ep_align_local)),
        (r"/api/align/dotplot", make_post_handler(_ep_dotplot)),
        (r"/api/align/msa", make_post_handler(_ep_msa)),
        (r"/api/blast", make_post_handler(_ep_blast)),
        (r"/api/blast/stats", make_post_handler(_ep_blast_stats)),
        (r"/api/align/matrix", make_post_handler(_ep_align_matrix)),
        (r"/api/hmm/decode", make_post_handler(_ep_hmm_decode)),
        (r"/api/hmm/train", make_post_handler(_ep_hmm_train)),
        (r"/api/hmm/profile", make_post_handler(_ep_hmm_profile)),
        (r"/api/motif", make_post_handler(_ep_motif)),
        (r"/api/motif/benchmark", make_post_handler(_ep_motif_benchmark)),
        (r"/api/mc/fold", make_post_handler(_ep_mc_fold)),
        (r"/api/mc/gillespie", make_post_handler(_ep_mc_gillespie)),
        (r"/api/mc/bayesian", make_post_handler(_ep_mc_bayesian)),
        (r"/api/mc/phylo_k2p", make_post_handler(_ep_mc_phylo_k2p)),
        (r"/api/mc/applications", make_post_handler(_ep_mc_applications)),
        (r"/api/mc/tsp", make_post_handler(_ep_mc_tsp)),
        (r"/api/mc/ising", make_post_handler(_ep_mc_ising)),
        (r"/api/mc/pi", make_post_handler(_ep_mc_pi)),
        (r"/api/mc/mcmc2d", make_post_handler(_ep_mc_mcmc2d)),
        (r"/api/structure/predict", make_post_handler(_ep_struct_predict)),
        (r"/api/structure/fold", make_post_handler(_ep_struct_fold)),
        (r"/api/structure/pdb", make_post_handler(_ep_struct_fetch_pdb)),
        (r"/api/structure/alphafold", make_post_handler(_ep_struct_alphafold)),
        (r"/api/structure/matchmaker", make_post_handler(_ep_struct_matchmaker)),
        (r"/api/structure/pockets", make_post_handler(_ep_struct_pockets)),
        (r"/api/structure/af3", make_post_handler(_ep_struct_af3)),
        (r"/api/structure/dms", make_post_handler(_ep_struct_dms)),
        (r"/api/structure/docking", make_post_handler(_ep_struct_docking)),
        (r"/api/genomics/dna", make_post_handler(_ep_genomics_dna)),
        (r"/api/genomics/protein", make_post_handler(_ep_genomics_protein)),
        (r"/api/genomics/digest", make_post_handler(_ep_genomics_digest)),
        (r"/api/genomics/crispr", make_post_handler(_ep_genomics_crispr)),
        (r"/api/genomics/fastq", make_post_handler(_ep_genomics_fastq)),
        (r"/api/omics/pca", make_post_handler(_ep_omics_pca)),
        (r"/api/omics/volcano", make_post_handler(_ep_omics_volcano)),
        (r"/api/omics/cluster", make_post_handler(_ep_omics_cluster)),
        (r"/api/phylo/tree", make_post_handler(_ep_phylo_tree)),
        (r"/api/phylo/dnds", make_post_handler(_ep_phylo_dnds)),
        (r"/api/rna/fold", make_post_handler(_ep_rna_fold)),
        (r"/api/assembly/debruijn", make_post_handler(_ep_debruijn)),
        (r"/api/assembly/bwt", make_post_handler(_ep_bwt)),
        (r"/api/assembly/bwt/decode", make_post_handler(_ep_bwt_decode)),
        (r"/api/popgen/sim", make_post_handler(_ep_popgen)),
        (r"/api/chem/smiles", make_post_handler(_ep_smiles)),
        (r"/api/ngs/variants", make_post_handler(_ep_ngs_variants)),
        (r"/api/ngs/gwas", make_post_handler(_ep_ngs_gwas)),
        (r"/api/ngs/chipseq", make_post_handler(_ep_ngs_chipseq)),
        (r"/api/systems/fba", make_post_handler(_ep_systems_fba)),
        (r"/api/systems/ode", make_post_handler(_ep_systems_ode)),
        (r"/api/systems/phaseplane", make_post_handler(_ep_systems_phase)),
        (r"/api/design/inverse_fold", make_post_handler(_ep_design_invfold)),
        (r"/api/design/md", make_post_handler(_ep_design_md)),
        (r"/api/algo/aho_corasick", make_post_handler(_ep_algo_ac)),
        (r"/api/algo/pathfind", make_post_handler(_ep_algo_path)),
        (r"/static/(.*)", NoCacheStaticHandler, {"path": static_path}),
    ]
    return tornado.web.Application(routes)


def main(argv: list[str] | None = None) -> None:
    default_port = int(os.environ.get("HELIXFORGE_PORT", os.environ.get("BIOOMNI_PORT", "8765")))
    parser = argparse.ArgumentParser(
        prog="helixforge",
        description="HelixForge v1.2 — Interactive Computational Biology Workbench & Research Course.",
    )
    parser.add_argument("--host", default="127.0.0.1", help="Bind address (default: 127.0.0.1)")
    parser.add_argument("--port", type=int, default=default_port, help=f"TCP port (default: {default_port})")
    parser.add_argument("--version", action="version", version=f"HelixForge v1.2 ({__version__})")
    args = parser.parse_args(argv)

    app = make_app()
    app.listen(args.port, address=args.host)
    print(f"HelixForge v1.2 ({__version__}) running at http://{args.host}:{args.port}", flush=True)
    tornado.ioloop.IOLoop.current().start()


if __name__ == "__main__":
    main()

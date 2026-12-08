"""Modern Omics & Machine Learning: scRNA-seq PCA + k-Means, Differential Expression Volcano, K-mer Clustering."""

from __future__ import annotations

import math
import random
from typing import Any

from .structural_pro import jacobi_eigen_symmetric


def _generate_scrna_preset(seed: int = 42) -> tuple[list[str], list[list[float]], list[str]]:
    """Generate realistic 4-population PBMC scRNA-seq expression matrix (cells x marker genes)."""
    rng = random.Random(seed)
    genes = ["CD3D", "CCR7", "MS4A1", "CD79A", "CD14", "LYZ", "NKG7", "GNLY"]
    cell_types = [
        ("CD4_T_Cell", [4.8, 4.2, 0.2, 0.1, 0.2, 0.3, 0.4, 0.2]),
        ("B_Cell", [0.2, 1.1, 4.9, 4.6, 0.3, 0.2, 0.1, 0.1]),
        ("CD14_Monocyte", [0.3, 0.2, 0.2, 0.2, 5.1, 4.9, 0.4, 0.3]),
        ("NK_Cell", [1.1, 0.3, 0.1, 0.1, 0.3, 0.4, 5.0, 4.8]),
    ]
    rows: list[list[float]] = []
    labels: list[str] = []
    for cname, means in cell_types:
        for _ in range(18):
            rows.append([round(max(0.0, rng.gauss(m, 0.65)), 2) for m in means])
            labels.append(cname)
    return genes, rows, labels


def _generate_nonbio_iris_preset(seed: int = 42) -> tuple[list[str], list[list[float]], list[str]]:
    """Non-bio classic tabular dataset (3 botanical/iris feature clusters across 4 dimensions)."""
    rng = random.Random(seed)
    features = ["Sepal_Len", "Sepal_Wid", "Petal_Len", "Petal_Wid"]
    groups = [
        ("Setosa", [5.0, 3.4, 1.5, 0.25]),
        ("Versicolor", [5.9, 2.8, 4.3, 1.3]),
        ("Virginica", [6.6, 3.0, 5.5, 2.0]),
    ]
    rows: list[list[float]] = []
    labels: list[str] = []
    for gname, means in groups:
        for _ in range(20):
            rows.append([round(max(0.1, rng.gauss(m, 0.35)), 2) for m in means])
            labels.append(gname)
    return features, rows, labels


def run_pca_clustering(
    preset: str = "scrna_pbmc",
    csv_text: str = "",
    k_clusters: int = 4,
    seed: int = 42,
) -> dict[str, Any]:
    """Run exact PCA (covariance Jacobi eigendecomposition) and k-Means clustering on scRNA-seq or tabular CSV."""
    true_labels: list[str] = []
    if csv_text.strip():
        lines = [ln.strip() for ln in csv_text.strip().splitlines() if ln.strip()]
        headers = [h.strip() for h in lines[0].split(",")]
        rows = []
        for ln in lines[1:]:
            parts = [p.strip() for p in ln.split(",")]
            vals = []
            label = None
            for p in parts:
                try:
                    vals.append(float(p))
                except ValueError:
                    label = p
            if vals:
                rows.append(vals)
                if label is not None:
                    true_labels.append(label)
        feat_names = headers[: len(rows[0])]
    elif preset == "iris_nonbio":
        feat_names, rows, true_labels = _generate_nonbio_iris_preset(seed)
    else:
        feat_names, rows, true_labels = _generate_scrna_preset(seed)

    n = len(rows)
    p = len(rows[0])
    if n < 3 or p < 2:
        raise ValueError("Need at least 3 samples and 2 numeric features for PCA.")

    # Standardize features (z-score)
    means = [sum(rows[i][j] for i in range(n)) / n for j in range(p)]
    stds = [
        max(1e-6, math.sqrt(sum((rows[i][j] - means[j]) ** 2 for i in range(n)) / n))
        for j in range(p)
    ]
    Z = [[(rows[i][j] - means[j]) / stds[j] for j in range(p)] for i in range(n)]

    # Covariance matrix (p x p)
    cov = [[0.0] * p for _ in range(p)]
    for j1 in range(p):
        for j2 in range(j1, p):
            val = sum(Z[i][j1] * Z[i][j2] for i in range(n)) / max(n - 1, 1)
            cov[j1][j2] = cov[j2][j1] = val

    evals, evecs = jacobi_eigen_symmetric(cov)
    tot_var = max(sum(max(0.0, v) for v in evals), 1e-9)
    var_exp = [round(100.0 * max(0.0, evals[i]) / tot_var, 2) for i in range(min(3, p))]

    # Project onto PC1 & PC2
    pc_pts = []
    for i in range(n):
        pc1 = sum(Z[i][j] * evecs[j][0] for j in range(p))
        pc2 = sum(Z[i][j] * evecs[j][1] for j in range(p))
        pc_pts.append([round(pc1, 3), round(pc2, 3)])

    # k-Means clustering on standardized Z
    k = max(2, min(k_clusters, n))
    rng = random.Random(seed)
    centroids = [list(Z[idx]) for idx in rng.sample(range(n), k)]
    assign = [0] * n
    for _ in range(25):
        changed = False
        for i in range(n):
            best_c = min(range(k), key=lambda c: sum((Z[i][j] - centroids[c][j]) ** 2 for j in range(p)))
            if best_c != assign[i]:
                assign[i] = best_c
                changed = True
        for c in range(k):
            members = [Z[i] for i in range(n) if assign[i] == c]
            if members:
                centroids[c] = [sum(m[j] for m in members) / len(members) for j in range(p)]
        if not changed:
            break

    # Cluster feature means for heatmap / marker table
    cluster_profiles = []
    for c in range(k):
        members = [rows[i] for i in range(n) if assign[i] == c]
        if not members:
            continue
        prof = {feat_names[j]: round(sum(m[j] for m in members) / len(members), 2) for j in range(p)}
        top_feat = max(prof.items(), key=lambda x: x[1])[0]
        cluster_profiles.append({"cluster": c + 1, "count": len(members), "top_marker": top_feat, "means": prof})

    points = [
        {
            "id": i + 1,
            "pc1": pc_pts[i][0],
            "pc2": pc_pts[i][1],
            "cluster": assign[i] + 1,
            "label": true_labels[i] if i < len(true_labels) else f"Sample_{i+1}",
        }
        for i in range(n)
    ]

    return {
        "n_samples": n,
        "n_features": p,
        "features": feat_names,
        "variance_explained_pct": var_exp,
        "points": points,
        "cluster_profiles": cluster_profiles,
    }


def _normal_cdf(x: float) -> float:
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def differential_expression_volcano(seed: int = 42) -> dict[str, Any]:
    """Compute log2FC, Welch t-test p-value, BH FDR, and Pathway Enrichment (Tumor vs Control demo)."""
    rng = random.Random(seed)
    genes_spec = [
        ("TP53", 3.1, 0.7, "DNA Repair / Apoptosis"),
        ("MYC", -2.4, 0.6, "Cell Cycle"),
        ("EGFR", 2.8, 0.8, "RTK Signaling"),
        ("BRCA1", 1.9, 0.5, "DNA Repair / Apoptosis"),
        ("CDK2", 2.2, 0.6, "Cell Cycle"),
        ("VEGFA", 2.6, 0.7, "Angiogenesis"),
        ("CASP3", -2.1, 0.5, "DNA Repair / Apoptosis"),
        ("BAX", -1.8, 0.6, "DNA Repair / Apoptosis"),
        ("GAPDH", 0.08, 0.2, "Metabolism"),
        ("ACTB", -0.05, 0.2, "Cytoskeleton"),
        ("STAT3", 1.7, 0.55, "JAK-STAT Signaling"),
        ("KRAS", 2.1, 0.65, "RTK Signaling"),
        ("IL6", 3.3, 0.85, "Inflammation"),
        ("TNF", 2.5, 0.75, "Inflammation"),
        ("BCL2", 1.6, 0.5, "DNA Repair / Apoptosis"),
        ("LDHA", 2.0, 0.5, "Metabolism"),
        ("PTEN", -2.2, 0.6, "PI3K-AKT"),
        ("FOXO3", -1.6, 0.5, "PI3K-AKT"),
        ("E2F1", 1.95, 0.55, "Cell Cycle"),
        ("RPL13A", 0.12, 0.22, "Ribosome"),
        ("HIF1A", 2.3, 0.6, "Angiogenesis"),
        ("MMP9", 2.9, 0.7, "ECM Remodeling"),
        ("CDKN1A", -1.9, 0.5, "Cell Cycle"),
        ("ALB", -0.25, 0.3, "Metabolism"),
    ]
    results = []
    for gene, true_fc, sd, pathway in genes_spec:
        ctrl = [rng.gauss(6.0, sd) for _ in range(6)]
        treat = [rng.gauss(6.0 + true_fc, sd) for _ in range(6)]
        m1, m2 = sum(ctrl) / 6.0, sum(treat) / 6.0
        v1 = sum((x - m1) ** 2 for x in ctrl) / 5.0
        v2 = sum((x - m2) ** 2 for x in treat) / 5.0
        se = math.sqrt(max(v1 / 6.0 + v2 / 6.0, 1e-6))
        t_stat = (m2 - m1) / se
        p_val = max(1e-12, 2.0 * (1.0 - _normal_cdf(abs(t_stat))))
        log2fc = m2 - m1
        results.append({
            "gene": gene,
            "pathway": pathway,
            "log2_fc": round(log2fc, 3),
            "p_value": p_val,
            "neg_log10_p": round(-math.log10(p_val), 2),
        })

    # Benjamini-Hochberg FDR
    results.sort(key=lambda r: r["p_value"])
    m = len(results)
    for rank, r in enumerate(results, start=1):
        fdr = min(1.0, r["p_value"] * m / rank)
        r["fdr"] = float(f"{fdr:.2e}")
        r["p_value"] = float(f"{r['p_value']:.2e}")
        if fdr < 0.05 and r["log2_fc"] >= 1.0:
            r["status"] = "UP"
        elif fdr < 0.05 and r["log2_fc"] <= -1.0:
            r["status"] = "DOWN"
        else:
            r["status"] = "NS"

    # Pathway enrichment counts
    pathway_counts: dict[str, dict[str, int]] = {}
    for r in results:
        pw = r["pathway"]
        pathway_counts.setdefault(pw, {"total": 0, "sig": 0})
        pathway_counts[pw]["total"] += 1
        if r["status"] != "NS":
            pathway_counts[pw]["sig"] += 1

    pathways = sorted(
        [
            {"pathway": pw, "sig_genes": v["sig"], "total_genes": v["total"], "ratio": round(v["sig"] / v["total"], 2)}
            for pw, v in pathway_counts.items()
        ],
        key=lambda x: (-x["sig_genes"], -x["ratio"]),
    )
    return {"genes": results, "pathways": pathways}


def cluster_sequences_kmer(sequences: list[dict[str, str]], k: int = 4, min_jaccard: float = 0.25) -> dict[str, Any]:
    """MMseqs2 / Linclust-inspired fast k-mer Jaccard similarity clustering."""
    cleaned = [
        {"name": item.get("name", f"Seq_{i+1}"), "seq": "".join(ch for ch in item["seq"].strip().upper() if ch.isalpha())}
        for i, item in enumerate(sequences)
        if item.get("seq", "").strip()
    ]
    if len(cleaned) < 2:
        raise ValueError("Provide at least 2 sequences for clustering.")

    k = max(2, min(k, min(len(c["seq"]) for c in cleaned)))
    kmers = [
        {c["seq"][i : i + k] for i in range(len(c["seq"]) - k + 1)}
        for c in cleaned
    ]
    # Sort longest first (representative greedy clustering like CD-HIT / Linclust)
    order = sorted(range(len(cleaned)), key=lambda idx: -len(cleaned[idx]["seq"]))
    clusters: list[dict[str, Any]] = []
    assigned = set()

    for rep in order:
        if rep in assigned:
            continue
        assigned.add(rep)
        members = [{"name": cleaned[rep]["name"], "length": len(cleaned[rep]["seq"]), "jaccard": 1.0}]
        for cand in order:
            if cand in assigned:
                continue
            inter = len(kmers[rep] & kmers[cand])
            union = max(len(kmers[rep] | kmers[cand]), 1)
            jac = inter / union
            if jac >= min_jaccard:
                assigned.add(cand)
                members.append({"name": cleaned[cand]["name"], "length": len(cleaned[cand]["seq"]), "jaccard": round(jac, 3)})
        clusters.append({"representative": cleaned[rep]["name"], "size": len(members), "members": members})

    return {"k": k, "min_jaccard": min_jaccard, "num_clusters": len(clusters), "clusters": clusters}

"""Modern Structural Biology: Kabsch 3D Alignment, Cavity/Pocket Finder, AF3 ipTM/pTM, DMS & Docking."""

from __future__ import annotations

import math
from typing import Any

from .matrices import BLOSUM62, BLOSUM62_ORDER, CHOU_FASMAN, KYTE_DOOLITTLE
from .structure import parse_pdb_structure, predict_secondary_structure


def jacobi_eigen_symmetric(mat: list[list[float]], max_iter: int = 80) -> tuple[list[float], list[list[float]]]:
    """Exact Jacobi eigenvalue/eigenvector decomposition for a small real symmetric matrix."""
    n = len(mat)
    A = [list(map(float, row)) for row in mat]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]

    for _ in range(max_iter):
        # Find largest off-diagonal
        p, q, max_val = 0, 1, 0.0
        for i in range(n):
            for j in range(i + 1, n):
                val = abs(A[i][j])
                if val > max_val:
                    max_val = val
                    p, q = i, j
        if max_val < 1e-10:
            break

        app, aqq, apq = A[p][p], A[q][q], A[p][q]
        if abs(app - aqq) < 1e-12:
            theta = math.pi / 4.0
        else:
            theta = 0.5 * math.atan2(2.0 * apq, aqq - app)
        c, s = math.cos(theta), math.sin(theta)

        for i in range(n):
            if i != p and i != q:
                aip, aiq = A[i][p], A[i][q]
                A[i][p] = A[p][i] = c * aip - s * aiq
                A[i][q] = A[q][i] = s * aip + c * aiq
        A[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        A[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        A[p][q] = A[q][p] = 0.0

        for i in range(n):
            vip, viq = V[i][p], V[i][q]
            V[i][p] = c * vip - s * viq
            V[i][q] = s * vip + c * viq

    evals = [A[i][i] for i in range(n)]
    # Sort descending
    order = sorted(range(n), key=lambda idx: -evals[idx])
    sorted_vals = [evals[i] for i in order]
    sorted_vecs = [[V[row][i] for i in order] for row in range(n)]
    return sorted_vals, sorted_vecs


def _quat_to_rot(q: list[float]) -> list[list[float]]:
    w, x, y, z = q
    return [
        [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
        [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
        [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
    ]


def kabsch_align_structures(pdb1_text: str, pdb2_text: str) -> dict[str, Any]:
    """ChimeraX MatchMaker-style 3D superposition (Horn's quaternion Kabsch), RMSD, and TM-score."""
    p1 = parse_pdb_structure(pdb1_text)
    p2 = parse_pdb_structure(pdb2_text)
    bb1 = p1["backbone"]
    bb2 = p2["backbone"]
    L = min(len(bb1), len(bb2))
    if L < 3:
        raise ValueError("Need at least 3 aligned backbone residues in each structure.")

    pts1 = [(bb1[i]["x"], bb1[i]["y"], bb1[i]["z"]) for i in range(L)]
    pts2 = [(bb2[i]["x"], bb2[i]["y"], bb2[i]["z"]) for i in range(L)]

    c1 = [sum(p[k] for p in pts1) / L for k in range(3)]
    c2 = [sum(p[k] for p in pts2) / L for k in range(3)]

    P = [(p[0] - c1[0], p[1] - c1[1], p[2] - c1[2]) for p in pts1]
    Q = [(p[0] - c2[0], p[1] - c2[1], p[2] - c2[2]) for p in pts2]

    # Cross-covariance S = sum P_i * Q_i^T
    S = [[0.0] * 3 for _ in range(3)]
    for p, q in zip(P, Q):
        for r in range(3):
            for c in range(3):
                S[r][c] += q[r] * p[c]

    Sxx, Sxy, Sxz = S[0]
    Syx, Syy, Syz = S[1]
    Szx, Szy, Szz = S[2]
    N = [
        [Sxx + Syy + Szz, Syz - Szy, Szx - Sxz, Sxy - Syx],
        [Syz - Szy, Sxx - Syy - Szz, Sxy + Syx, Szx + Sxz],
        [Szx - Sxz, Sxy + Syx, -Sxx + Syy - Szz, Syz + Szy],
        [Sxy - Syx, Szx + Sxz, Syz + Szy, -Sxx - Syy + Szz],
    ]
    _, vecs = jacobi_eigen_symmetric(N)
    quat = [vecs[r][0] for r in range(4)]
    R = _quat_to_rot(quat)

    aligned_pts2 = []
    per_res_disp = []
    d0 = max(0.5, 1.24 * ((max(L, 16) - 15) ** (1.0 / 3.0)) - 1.8)
    tm_sum = 0.0
    sq_sum = 0.0

    for i in range(L):
        qx, qy, qz = Q[i]
        rx = R[0][0] * qx + R[0][1] * qy + R[0][2] * qz + c1[0]
        ry = R[1][0] * qx + R[1][1] * qy + R[1][2] * qz + c1[1]
        rz = R[2][0] * qx + R[2][1] * qy + R[2][2] * qz + c1[2]
        aligned_pts2.append([round(rx, 3), round(ry, 3), round(rz, 3)])
        d = math.sqrt((rx - pts1[i][0]) ** 2 + (ry - pts1[i][1]) ** 2 + (rz - pts1[i][2]) ** 2)
        sq_sum += d * d
        tm_sum += 1.0 / (1.0 + (d / d0) ** 2)
        per_res_disp.append({
            "pos": i + 1,
            "res1": f"{bb1[i]['aa']}{bb1[i]['resseq']}",
            "res2": f"{bb2[i]['aa']}{bb2[i]['resseq']}",
            "ca_distance": round(d, 3),
        })

    rmsd = math.sqrt(sq_sum / L)
    tm_score = tm_sum / L

    return {
        "aligned_residues": L,
        "rmsd_angstrom": round(rmsd, 3),
        "tm_score": round(tm_score, 4),
        "rotation_matrix": [[round(v, 4) for v in row] for row in R],
        "per_residue_displacement": per_res_disp,
    }


def find_binding_pockets(pdb_text: str, grid_step: float = 2.4) -> dict[str, Any]:
    """KVFinder-inspired 3D grid cavity & druggable binding pocket detector."""
    parsed = parse_pdb_structure(pdb_text)
    atoms = parsed["atoms"]
    if len(atoms) < 12:
        raise ValueError("Structure too small for cavity detection.")

    xs = [a["x"] for a in atoms]
    ys = [a["y"] for a in atoms]
    zs = [a["z"] for a in atoms]
    min_x, max_x = min(xs) - 2.0, max(xs) + 2.0
    min_y, max_y = min(ys) - 2.0, max(ys) + 2.0
    min_z, max_z = min(zs) - 2.0, max(zs) + 2.0

    # Cap grid density for responsiveness
    span = max(max_x - min_x, max_y - min_y, max_z - min_z)
    step = max(grid_step, span / 18.0)

    cavity_pts: list[tuple[float, float, float, list[dict[str, Any]]]] = []
    hydrophobic = {"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "PRO"}

    x = min_x
    while x <= max_x:
        y = min_y
        while y <= max_y:
            z = min_z
            while z <= max_z:
                min_d2 = 1e9
                near_atoms = []
                octants = set()
                for a in atoms:
                    dx, dy, dz = x - a["x"], y - a["y"], z - a["z"]
                    d2 = dx * dx + dy * dy + dz * dz
                    if d2 < min_d2:
                        min_d2 = d2
                    if d2 < 9.0:  # clash < 3.0 A
                        break
                    if d2 <= 56.25:  # within 7.5 A shell
                        near_atoms.append(a)
                        octants.add((1 if dx >= 0 else 0, 1 if dy >= 0 else 0, 1 if dz >= 0 else 0))
                else:
                    # Buried pocket criterion: outside VdW (> 3.0 A), surrounded in >= 5 octants by >= 6 atoms
                    if min_d2 >= 9.0 and len(near_atoms) >= 6 and len(octants) >= 5:
                        cavity_pts.append((x, y, z, near_atoms))
                z += step
            y += step
        x += step

    # Cluster nearby cavity grid points into distinct pockets
    visited = [False] * len(cavity_pts)
    pockets: list[dict[str, Any]] = []
    cluster_r2 = (step * 1.9) ** 2

    for i in range(len(cavity_pts)):
        if visited[i]:
            continue
        queue = [i]
        visited[i] = True
        comp = []
        while queue:
            cur = queue.pop()
            comp.append(cavity_pts[cur])
            cx, cy, cz, _ = cavity_pts[cur]
            for j in range(len(cavity_pts)):
                if not visited[j]:
                    jx, jy, jz, _ = cavity_pts[j]
                    if (cx - jx) ** 2 + (cy - jy) ** 2 + (cz - jz) ** 2 <= cluster_r2:
                        visited[j] = True
                        queue.append(j)
        if len(comp) < 2:
            continue
        cx = sum(p[0] for p in comp) / len(comp)
        cy = sum(p[1] for p in comp) / len(comp)
        cz = sum(p[2] for p in comp) / len(comp)
        lining_res = sorted({f"{a['chain']}:{a['resname']}{a['resseq']}" for p in comp for a in p[3]})
        hydro_cnt = sum(1 for r in lining_res if any(h in r for h in hydrophobic))
        hydro_frac = hydro_cnt / max(len(lining_res), 1)
        vol = len(comp) * (step ** 3)
        druggability = min(0.99, round(0.35 + 0.4 * hydro_frac + 0.25 * min(1.0, vol / 450.0), 3))
        pockets.append({
            "pocket_id": len(pockets) + 1,
            "centroid": [round(cx, 2), round(cy, 2), round(cz, 2)],
            "volume_a3": round(vol, 1),
            "grid_points": len(comp),
            "hydrophobic_ratio": round(hydro_frac, 2),
            "druggability_score": druggability,
            "lining_residues": lining_res[:16],
        })

    pockets.sort(key=lambda pk: -pk["volume_a3"])
    for idx, pk in enumerate(pockets, start=1):
        pk["pocket_id"] = idx

    return {
        "total_pockets": len(pockets),
        "pockets": pockets[:8],
    }


def compute_af3_complex_metrics(pdb_text: str) -> dict[str, Any]:
    """Compute AlphaFold 3-style pLDDT breakdown, global pTM, interface ipTM, and chain-pair contacts."""
    parsed = parse_pdb_structure(pdb_text)
    bb = parsed["backbone"]
    chains = parsed["chains"]
    if not bb:
        raise ValueError("No backbone atoms found.")

    plddt_vals = [r["bfactor"] for r in bb]
    mean_plddt = sum(plddt_vals) / len(plddt_vals)
    # Empirical mapping from pLDDT + compactness to pTM [0, 1]
    ptm = max(0.15, min(0.97, (mean_plddt / 100.0) * 0.94))

    # Pairwise chain interface metrics
    k = len(chains)
    pairwise_iptm = [[0.0] * k for _ in range(k)]
    interface_contacts: list[dict[str, Any]] = []

    for ci, ch1 in enumerate(chains):
        r1 = [r for r in bb if r["chain"] == ch1]
        for cj, ch2 in enumerate(chains):
            if ci == cj:
                ch_plddt = sum(r["bfactor"] for r in r1) / max(len(r1), 1)
                pairwise_iptm[ci][cj] = round(min(0.98, ch_plddt / 100.0), 3)
            elif ci < cj:
                r2 = [r for r in bb if r["chain"] == ch2]
                contacts = []
                for a in r1:
                    for b in r2:
                        d = math.sqrt((a["x"] - b["x"]) ** 2 + (a["y"] - b["y"]) ** 2 + (a["z"] - b["z"]) ** 2)
                        if d <= 10.0:
                            contacts.append((a, b, d))
                if contacts:
                    mean_iface_plddt = sum((a["bfactor"] + b["bfactor"]) * 0.5 for a, b, _ in contacts) / len(contacts)
                    score = max(0.1, min(0.96, (mean_iface_plddt / 100.0) * (0.65 + 0.35 * min(1.0, len(contacts) / 15.0))))
                else:
                    score = 0.12
                pairwise_iptm[ci][cj] = pairwise_iptm[cj][ci] = round(score, 3)
                for a, b, d in contacts[:25]:
                    interface_contacts.append({
                        "chain1": ch1,
                        "res1": f"{a['aa']}{a['resseq']}",
                        "chain2": ch2,
                        "res2": f"{b['aa']}{b['resseq']}",
                        "distance_a": round(d, 2),
                    })

    off_diag = [pairwise_iptm[i][j] for i in range(k) for j in range(i + 1, k)]
    global_iptm = round(sum(off_diag) / len(off_diag), 3) if off_diag else None

    return {
        "chains": chains,
        "residue_count": len(bb),
        "mean_plddt": round(mean_plddt, 2),
        "ptm": round(ptm, 3),
        "iptm": global_iptm,
        "ranking_score": round(0.8 * (global_iptm if global_iptm is not None else ptm) + 0.2 * ptm, 3),
        "pairwise_iptm": pairwise_iptm,
        "interface_contacts": interface_contacts,
    }


def deep_mutational_scan(sequence: str) -> dict[str, Any]:
    """AlphaMissense / ESM zero-shot style 20xL Deep Mutational Scanning pathogenicity heatmap."""
    seq = "".join(ch for ch in sequence.strip().upper() if ch.isalpha())
    if len(seq) < 5:
        raise ValueError("Protein sequence must be at least 5 amino acids.")
    seq = seq[:100]  # cap for clean heatmap rendering
    ss_info = predict_secondary_structure(seq)
    ss_str = ss_info["ss_string"]

    aas = list(BLOSUM62_ORDER)
    matrix: list[list[float]] = []  # rows=20 AAs, cols=positions; 0=benign, 1=pathogenic
    top_variants: list[dict[str, Any]] = []

    for aa_mut in aas:
        row = []
        for idx, wt in enumerate(seq):
            if wt == aa_mut:
                row.append(0.0)
                continue
            blos = BLOSUM62.get((wt, aa_mut), -4)
            # Normalize BLOSUM delta to [0, 1]
            sub_pen = max(0.0, min(1.0, (4.0 - blos) / 10.0))
            # Secondary structure disruption penalty (e.g. Proline in helix/sheet)
            ss = ss_str[idx]
            cf_wt = CHOU_FASMAN.get(wt, (1.0, 1.0, 1.0))
            cf_mut = CHOU_FASMAN.get(aa_mut, (1.0, 1.0, 1.0))
            ss_idx = 0 if ss == "H" else (1 if ss == "E" else 2)
            ss_pen = max(0.0, min(0.35, (cf_wt[ss_idx] - cf_mut[ss_idx]) * 0.35))
            # Hydropathy shift
            kd_shift = abs(KYTE_DOOLITTLE.get(wt, 0.0) - KYTE_DOOLITTLE.get(aa_mut, 0.0)) / 9.0
            score = round(max(0.02, min(0.99, 0.55 * sub_pen + 0.25 * kd_shift + 0.20 * (ss_pen / 0.35))), 3)
            row.append(score)
            if score >= 0.72:
                top_variants.append({
                    "variant": f"{wt}{idx+1}{aa_mut}",
                    "pos": idx + 1,
                    "ss": ss,
                    "pathogenicity": score,
                    "classification": "Likely Pathogenic" if score >= 0.65 else ("Ambiguous" if score >= 0.4 else "Likely Benign"),
                })
        matrix.append(row)

    top_variants.sort(key=lambda v: -v["pathogenicity"])
    return {
        "sequence": seq,
        "amino_acids": aas,
        "secondary_structure": ss_str,
        "matrix": matrix,
        "top_pathogenic_variants": top_variants[:25],
    }


def score_ligand_docking(pdb_text: str, ligand_smiles: str = "CC(=O)OC1=CC=CC=C1C(=O)O") -> dict[str, Any]:
    """Detect binding pocket and run physics-inspired docking score evaluation (LJ + H-bond + hydrophobic)."""
    pockets_res = find_binding_pockets(pdb_text)
    parsed = parse_pdb_structure(pdb_text)
    atoms = parsed["atoms"]

    if pockets_res["pockets"]:
        pocket = pockets_res["pockets"][0]
        cx, cy, cz = pocket["centroid"]
    else:
        cx = sum(a["x"] for a in atoms) / len(atoms)
        cy = sum(a["y"] for a in atoms) / len(atoms)
        cz = sum(a["z"] for a in atoms) / len(atoms)
        pocket = {"pocket_id": 1, "centroid": [round(cx, 2), round(cy, 2), round(cz, 2)], "volume_a3": 0.0, "druggability_score": 0.4, "lining_residues": []}

    # Evaluate contact shell around pocket centroid
    polar_elems = {"N", "O", "S"}
    hbond_contacts = 0
    hydro_contacts = 0
    clashes = 0
    lj_energy = 0.0

    for a in atoms:
        d = math.sqrt((a["x"] - cx) ** 2 + (a["y"] - cy) ** 2 + (a["z"] - cz) ** 2)
        if d < 2.2:
            clashes += 1
        elif 2.4 <= d <= 5.8:
            # Simplified 6-12 Lennard-Jones well around 3.8 A
            ratio = 3.6 / d
            lj_energy += 0.25 * ((ratio ** 12) - 2.0 * (ratio ** 6))
            if a["elem"] in polar_elems and ("N" in ligand_smiles or "O" in ligand_smiles):
                hbond_contacts += 1
            elif a["elem"] == "C":
                hydro_contacts += 1

    # Estimate binding free energy (kcal/mol)
    hbond_term = -0.45 * min(hbond_contacts, 8)
    hydro_term = -0.18 * min(hydro_contacts, 18)
    clash_pen = 2.5 * clashes
    delta_g = max(-13.5, min(-1.2, lj_energy * 0.2 + hbond_term + hydro_term + clash_pen - 2.2))

    return {
        "ligand_smiles": ligand_smiles,
        "target_pocket": pocket,
        "estimated_affinity_kcal_mol": round(delta_g, 2),
        "estimated_kd_um": round(math.exp(delta_g / 0.592) * 1e6, 3),
        "hbond_partners": hbond_contacts,
        "hydrophobic_contacts": hydro_contacts,
        "steric_clashes": clashes,
    }

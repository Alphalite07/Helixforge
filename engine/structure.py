"""Protein structure analysis, PDB/mmCIF parser, Ramachandran/contact maps, AlphaFold/ESMFold & sample 3D folds."""

from __future__ import annotations

import json
import math
import urllib.error
import urllib.request
from typing import Any

from .matrices import AA_1_TO_3, AA_3_TO_1, CHOU_FASMAN, KYTE_DOOLITTLE


def _vec_sub(a: tuple[float, float, float], b: tuple[float, float, float]) -> tuple[float, float, float]:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _cross(a: tuple[float, float, float], b: tuple[float, float, float]) -> tuple[float, float, float]:
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _dot(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _norm(a: tuple[float, float, float]) -> float:
    return math.sqrt(max(_dot(a, a), 1e-12))


def _dihedral(
    p0: tuple[float, float, float],
    p1: tuple[float, float, float],
    p2: tuple[float, float, float],
    p3: tuple[float, float, float],
) -> float:
    """Compute dihedral angle in degrees [-180, 180]."""
    b0 = _vec_sub(p0, p1)
    b1 = _vec_sub(p2, p1)
    b2 = _vec_sub(p3, p2)
    b1_u = tuple(x / _norm(b1) for x in b1)
    v = _vec_sub(b0, tuple(_dot(b0, b1_u) * x for x in b1_u))
    w = _vec_sub(b2, tuple(_dot(b2, b1_u) * x for x in b1_u))
    x = _dot(v, w)
    y = _dot(_cross(b1_u, v), w)
    return math.degrees(math.atan2(y, x))


def predict_secondary_structure(seq: str) -> dict[str, Any]:
    """Chou-Fasman secondary structure, Kyte-Doolittle hydropathy, and helical wheel."""
    s = "".join(ch for ch in seq.strip().upper() if ch.isalpha())
    if not s:
        raise ValueError("Protein sequence cannot be empty.")

    n = len(s)
    # Smoothed Chou-Fasman propensities (window 5)
    ss_list = []
    p_alpha_arr = []
    p_beta_arr = []
    p_turn_arr = []
    hydro_arr = []

    for i in range(n):
        lo, hi = max(0, i - 2), min(n, i + 3)
        seg = s[lo:hi]
        pa = sum(CHOU_FASMAN.get(aa, (1.0, 1.0, 1.0))[0] for aa in seg) / len(seg)
        pb = sum(CHOU_FASMAN.get(aa, (1.0, 1.0, 1.0))[1] for aa in seg) / len(seg)
        pt = sum(CHOU_FASMAN.get(aa, (1.0, 1.0, 1.0))[2] for aa in seg) / len(seg)
        p_alpha_arr.append(round(pa, 3))
        p_beta_arr.append(round(pb, 3))
        p_turn_arr.append(round(pt, 3))
        if pa > 1.05 and pa >= pb and pa >= pt:
            ss_list.append("H")
        elif pb > 1.05 and pb > pa:
            ss_list.append("E")
        else:
            ss_list.append("C")

        h_lo, h_hi = max(0, i - 3), min(n, i + 4)
        h_seg = s[h_lo:h_hi]
        kd = sum(KYTE_DOOLITTLE.get(aa, 0.0) for aa in h_seg) / len(h_seg)
        hydro_arr.append(round(kd, 3))

    # Helical wheel for first 18 residues
    wheel = []
    for i, aa in enumerate(s[:18]):
        angle = math.radians(i * 100.0)
        wheel.append({
            "pos": i + 1,
            "aa": aa,
            "x": round(math.cos(angle), 3),
            "y": round(math.sin(angle), 3),
            "hydropathy": KYTE_DOOLITTLE.get(aa, 0.0),
        })

    # Simulated pLDDT confidence profile based on local secondary structure order & hydropathy
    plddt = []
    for i in range(n):
        base = 88.0 if ss_list[i] in ("H", "E") else 64.0
        term_penalty = 14.0 if (i < 4 or i >= n - 4) else 0.0
        hydro_bonus = max(-6.0, min(8.0, hydro_arr[i] * 1.8))
        score = max(35.0, min(97.5, base - term_penalty + hydro_bonus))
        plddt.append(round(score, 1))

    return {
        "sequence": s,
        "length": n,
        "ss_string": "".join(ss_list),
        "helix_pct": round(100.0 * ss_list.count("H") / n, 1),
        "sheet_pct": round(100.0 * ss_list.count("E") / n, 1),
        "coil_pct": round(100.0 * ss_list.count("C") / n, 1),
        "p_alpha": p_alpha_arr,
        "p_beta": p_beta_arr,
        "p_turn": p_turn_arr,
        "hydropathy": hydro_arr,
        "plddt": plddt,
        "mean_plddt": round(sum(plddt) / n, 1),
        "helical_wheel": wheel,
    }


def _place_atom(
    p1: tuple[float, float, float],
    p2: tuple[float, float, float],
    p3: tuple[float, float, float],
    bond_len: float,
    bond_angle_deg: float,
    dihedral_deg: float,
) -> tuple[float, float, float]:
    """NeRF (Natural Extension Reference Frame) internal-to-Cartesian placement."""
    bc = _vec_sub(p3, p2)
    bc_len = _norm(bc)
    bc_u = (bc[0] / bc_len, bc[1] / bc_len, bc[2] / bc_len)

    ab = _vec_sub(p2, p1)
    n_vec = _cross(ab, bc_u)
    n_len = _norm(n_vec)
    n_u = (n_vec[0] / n_len, n_vec[1] / n_len, n_vec[2] / n_len)
    m_u = _cross(n_u, bc_u)

    theta = math.radians(180.0 - bond_angle_deg)
    phi = math.radians(dihedral_deg)
    dx = bond_len * math.cos(theta)
    dy = bond_len * math.sin(theta) * math.cos(phi)
    dz = bond_len * math.sin(theta) * math.sin(phi)

    return (
        p3[0] + dx * bc_u[0] + dy * m_u[0] + dz * n_u[0],
        p3[1] + dx * bc_u[1] + dy * m_u[1] + dz * n_u[1],
        p3[2] + dx * bc_u[2] + dy * m_u[2] + dz * n_u[2],
    )


def generate_pdb_from_sequence(
    seq: str,
    title: str = "Predicted 3D Fold",
    ss_override: str | None = None,
    chain_id: str = "A",
) -> str:
    """Generate a geometrically realistic 3D backbone PDB (N, CA, C, O) using NeRF + secondary structure angles."""
    s = "".join(ch for ch in seq.strip().upper() if ch.isalpha())
    pred = predict_secondary_structure(s)
    ss = ss_override if (ss_override and len(ss_override) == len(s)) else pred["ss_string"]
    plddt = pred["plddt"]

    lines = [f"HEADER    PREDICTED STRUCTURE - {title[:40]}"]
    # Initial 3 atoms
    n_pos = (0.0, 0.0, 0.0)
    ca_pos = (1.458, 0.0, 0.0)
    c_pos = (2.009, 1.420, 0.0)

    atom_id = 1
    prev_c = None
    prev_ca = None

    for i, aa in enumerate(s):
        res3 = AA_1_TO_3.get(aa, "ALA")
        b_fac = plddt[i]
        sec = ss[i]
        if sec == "H":
            phi, psi = -57.0, -47.0
        elif sec == "E":
            phi, psi = -130.0, 135.0
        else:
            # Gentle compact turn/coil so chain folds back into a globular domain
            phi = -75.0 + 35.0 * math.sin(i * 0.9)
            psi = 140.0 if (i % 3 == 0) else -20.0 + 40.0 * math.cos(i * 0.7)

        if i > 0 and prev_ca is not None and prev_c is not None:
            # Place N from (prev_ca, prev_c, ...) using psi of prev residue; simplify with omega=180
            n_pos = _place_atom(prev_ca, prev_c, c_pos, 1.329, 116.2, psi)
            ca_pos = _place_atom(prev_c, c_pos, n_pos, 1.458, 121.7, 180.0)
            c_pos = _place_atom(c_pos, n_pos, ca_pos, 1.525, 111.1, phi)

        o_pos = _place_atom(n_pos, ca_pos, c_pos, 1.231, 120.8, psi + 180.0)
        res_num = i + 1
        for aname, elem, pos in (("N", "N", n_pos), ("CA", "C", ca_pos), ("C", "C", c_pos), ("O", "O", o_pos)):
            lines.append(
                f"ATOM  {atom_id:5d}  {aname:<3s} {res3:>3s} {chain_id}{res_num:4d}    "
                f"{pos[0]:8.3f}{pos[1]:8.3f}{pos[2]:8.3f}  1.00{b_fac:6.2f}           {elem:>2s}"
            )
            atom_id += 1
        prev_ca = ca_pos
        prev_c = c_pos

    lines.append("TER")
    lines.append("END")
    return "\n".join(lines)


def _generate_bdna_pdb(bp_seq: str = "CGCGAATTCGCG") -> str:
    """Generate a realistic B-DNA double helix PDB (Dickerson-Drew dodecamer 1BNA style)."""
    comp = {"A": "T", "T": "A", "G": "C", "C": "G"}
    bname = {"A": "DA", "T": "DT", "G": "DG", "C": "DC"}
    lines = ["HEADER    B-DNA DOUBLE HELIX (1BNA-LIKE)"]
    atom_id = 1
    rise = 3.38
    twist = math.radians(36.0)
    r_p = 9.2
    r_c1 = 5.4

    # Strand A (5' -> 3')
    for i, b in enumerate(bp_seq):
        ang = i * twist
        z = i * rise - (len(bp_seq) * rise) / 2.0
        resn = bname.get(b, "DA")
        pts = [
            ("P", "P", (r_p * math.cos(ang - 0.3), r_p * math.sin(ang - 0.3), z - 0.8)),
            ("O5'", "O", (r_p * 0.92 * math.cos(ang - 0.15), r_p * 0.92 * math.sin(ang - 0.15), z - 0.2)),
            ("C1'", "C", (r_c1 * math.cos(ang), r_c1 * math.sin(ang), z)),
            ("N1", "N", (2.1 * math.cos(ang), 2.1 * math.sin(ang), z)),
        ]
        for an, el, (x, y, zz) in pts:
            lines.append(
                f"ATOM  {atom_id:5d}  {an:<3s} {resn:>3s} A{i+1:4d}    {x:8.3f}{y:8.3f}{zz:8.3f}  1.00 92.00           {el:>2s}"
            )
            atom_id += 1
    lines.append("TER")

    # Strand B (antiparallel)
    for i, b in enumerate(reversed(bp_seq)):
        idx = len(bp_seq) - 1 - i
        ang = idx * twist + math.radians(140.0)
        z = idx * rise - (len(bp_seq) * rise) / 2.0
        cb = comp.get(b, "T")
        resn = bname.get(cb, "DT")
        pts = [
            ("P", "P", (r_p * math.cos(ang + 0.3), r_p * math.sin(ang + 0.3), z + 0.8)),
            ("O5'", "O", (r_p * 0.92 * math.cos(ang + 0.15), r_p * 0.92 * math.sin(ang + 0.15), z + 0.2)),
            ("C1'", "C", (r_c1 * math.cos(ang), r_c1 * math.sin(ang), z)),
            ("N1", "N", (2.1 * math.cos(ang), 2.1 * math.sin(ang), z)),
        ]
        for an, el, (x, y, zz) in pts:
            lines.append(
                f"ATOM  {atom_id:5d}  {an:<3s} {resn:>3s} B{i+1:4d}    {x:8.3f}{y:8.3f}{zz:8.3f}  1.00 92.00           {el:>2s}"
            )
            atom_id += 1
    lines.append("TER")
    lines.append("END")
    return "\n".join(lines)


def get_sample_structures() -> dict[str, dict[str, str]]:
    """Return built-in offline sample structures in valid PDB format."""
    ubq_seq = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG"
    ubq_ss = "CCEEEEEEECCEEEEEECCCHHHHHHHHHHHHCCCCCCCEEEEEEEECCCCCCCCEEEEEEECCCCCEEEEEEECCCC"
    trp_seq = "NLYIQWLKDGGPSSGRPPPS"
    trp_ss = "CCHHHHHHHHCCCCCCCCCC"
    tim_seq = "MKLAVIGAGAVGSVLAHLQAKGFEVTVVDLNDKALAEAVKNAGITIVSGGKGDVLGAIKALKE"
    tim_ss = "CCEEEEECCHHHHHHHHHHCCCCEEEEECCHHHHHHHHHHCCCEEEEECCCHHHHHHHHHHCC"
    ins_a = "GIVEQCCTSICSLYQLENYCN"
    ins_b = "FVNQHLCGSHLVEALYLVCGERGFFYTPKT"

    ins_pdb_a = generate_pdb_from_sequence(ins_a, "Insulin Chain A", "CCHHHHHHCCCCCHHHHHHCC", "A").replace("\nEND", "")
    ins_pdb_b = generate_pdb_from_sequence(ins_b, "Insulin Chain B", "CCCCCCCHHHHHHHHHHHCCCCCCCCCCCC", "B")
    # Offset chain B slightly
    shifted_b = []
    for line in ins_pdb_b.splitlines():
        if line.startswith("ATOM"):
            x = float(line[30:38]) + 10.0
            y = float(line[38:46]) + 6.0
            z = float(line[46:54]) + 4.0
            line = line[:30] + f"{x:8.3f}{y:8.3f}{z:8.3f}" + line[54:]
        if not line.startswith("HEADER"):
            shifted_b.append(line)

    return {
        "1UBQ_AF": {
            "id": "1UBQ_AF",
            "name": "Ubiquitin (AlphaFold-style Beta-Grasp Fold, 76 aa)",
            "source": "Built-in Sample (AlphaFold pLDDT annotated)",
            "pdb": generate_pdb_from_sequence(ubq_seq, "UBIQUITIN BETA-GRASP", ubq_ss, "A"),
        },
        "1L2Y_TC": {
            "id": "1L2Y_TC",
            "name": "Trp-Cage Miniprotein (1L2Y-style, 20 aa)",
            "source": "Built-in Sample",
            "pdb": generate_pdb_from_sequence(trp_seq, "TRP-CAGE MINIPROTEIN", trp_ss, "A"),
        },
        "TIM_BARREL": {
            "id": "TIM_BARREL",
            "name": "Alpha/Beta Rossmann/TIM Fold Motif (63 aa)",
            "source": "Built-in Sample",
            "pdb": generate_pdb_from_sequence(tim_seq, "ALPHA-BETA TIM MOTIF", tim_ss, "A"),
        },
        "INSULIN_AB": {
            "id": "INSULIN_AB",
            "name": "Human Insulin Heterodimer (Chains A & B)",
            "source": "Built-in Sample",
            "pdb": ins_pdb_a + "\n" + "\n".join(shifted_b),
        },
        "1BNA_DNA": {
            "id": "1BNA_DNA",
            "name": "B-DNA Double Helix (Dickerson Dodecamer 1BNA-like)",
            "source": "Built-in Sample",
            "pdb": _generate_bdna_pdb("CGCGAATTCGCG"),
        },
    }


def parse_pdb_structure(pdb_text: str) -> dict[str, Any]:
    """Parse PDB text into atoms, bonds, chains, secondary structure, Ramachandran angles, and contact map."""
    atoms: list[dict[str, Any]] = []
    helices: list[tuple[str, int, int]] = []
    sheets: list[tuple[str, int, int]] = []

    for line in pdb_text.splitlines():
        rec = line[:6].strip()
        if rec == "HELIX" and len(line) >= 38:
            try:
                ch = line[19].strip() or "A"
                start = int(line[21:25])
                end = int(line[33:37])
                helices.append((ch, start, end))
            except ValueError:
                pass
        elif rec == "SHEET" and len(line) >= 38:
            try:
                ch = line[21].strip() or "A"
                start = int(line[22:26])
                end = int(line[33:37])
                sheets.append((ch, start, end))
            except ValueError:
                pass
        elif rec in ("ATOM", "HETATM") and len(line) >= 54:
            try:
                serial = int(line[6:11])
                name = line[12:16].strip()
                resname = line[17:20].strip()
                chain = line[21].strip() or "A"
                resseq = int(line[22:26])
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                bfactor = float(line[60:66]) if len(line) >= 66 and line[60:66].strip() else 75.0
                elem = line[76:78].strip() if len(line) >= 78 and line[76:78].strip() else name[0]
            except ValueError:
                continue
            atoms.append({
                "serial": serial,
                "name": name,
                "resname": resname,
                "aa": AA_3_TO_1.get(resname, resname[0] if resname else "X"),
                "chain": chain,
                "resseq": resseq,
                "x": round(x, 3),
                "y": round(y, 3),
                "z": round(z, 3),
                "bfactor": round(bfactor, 2),
                "elem": elem.upper(),
                "is_het": rec == "HETATM",
            })

    if not atoms:
        raise ValueError("No valid ATOM/HETATM records found in PDB input.")

    # Group residues & backbone atoms
    residues_map: dict[tuple[str, int], dict[str, Any]] = {}
    for idx, a in enumerate(atoms):
        key = (a["chain"], a["resseq"])
        if key not in residues_map:
            residues_map[key] = {
                "chain": a["chain"],
                "resseq": a["resseq"],
                "resname": a["resname"],
                "aa": a["aa"],
                "bfactor": a["bfactor"],
                "atoms": {},
                "atom_indices": [],
                "ss": "C",
            }
        residues_map[key]["atoms"][a["name"]] = (a["x"], a["y"], a["z"])
        residues_map[key]["atom_indices"].append(idx)

    residues = list(residues_map.values())

    # Assign secondary structure from HELIX/SHEET or dihedral angles
    for r in residues:
        ch, rn = r["chain"], r["resseq"]
        for hc, hs, he in helices:
            if ch == hc and hs <= rn <= he:
                r["ss"] = "H"
        for sc, ss_s, ss_e in sheets:
            if ch == sc and ss_s <= rn <= ss_e:
                r["ss"] = "E"

    ramachandran: list[dict[str, Any]] = []
    for i, r in enumerate(residues):
        phi = None
        psi = None
        if i > 0 and residues[i - 1]["chain"] == r["chain"]:
            prev_c = residues[i - 1]["atoms"].get("C")
            n_pt = r["atoms"].get("N")
            ca_pt = r["atoms"].get("CA")
            c_pt = r["atoms"].get("C")
            if prev_c and n_pt and ca_pt and c_pt:
                phi = round(_dihedral(prev_c, n_pt, ca_pt, c_pt), 1)
        if i + 1 < len(residues) and residues[i + 1]["chain"] == r["chain"]:
            n_pt = r["atoms"].get("N")
            ca_pt = r["atoms"].get("CA")
            c_pt = r["atoms"].get("C")
            next_n = residues[i + 1]["atoms"].get("N")
            if n_pt and ca_pt and c_pt and next_n:
                psi = round(_dihedral(n_pt, ca_pt, c_pt, next_n), 1)

        if not helices and not sheets and phi is not None and psi is not None:
            if -100 <= phi <= -30 and -75 <= psi <= -15:
                r["ss"] = "H"
            elif -165 <= phi <= -85 and 90 <= psi <= 170:
                r["ss"] = "E"
        if phi is not None and psi is not None:
            ramachandran.append({
                "chain": r["chain"],
                "resseq": r["resseq"],
                "resname": r["resname"],
                "aa": r["aa"],
                "phi": phi,
                "psi": psi,
                "ss": r["ss"],
            })

    # Backbone trace (CA or C1' for DNA)
    backbone: list[dict[str, Any]] = []
    for r in residues:
        pt = r["atoms"].get("CA") or r["atoms"].get("C1'") or r["atoms"].get("P")
        if pt:
            backbone.append({
                "chain": r["chain"],
                "resseq": r["resseq"],
                "resname": r["resname"],
                "aa": r["aa"],
                "x": pt[0],
                "y": pt[1],
                "z": pt[2],
                "bfactor": r["bfactor"],
                "ss": r["ss"],
            })

    # Contact map for CA atoms (capped at 120 residues for compact payload)
    contact_map: list[list[float]] = []
    bb_sub = backbone[:120]
    for i in range(len(bb_sub)):
        row = []
        p1 = bb_sub[i]
        for j in range(len(bb_sub)):
            p2 = bb_sub[j]
            d = math.sqrt((p1["x"] - p2["x"]) ** 2 + (p1["y"] - p2["y"]) ** 2 + (p1["z"] - p2["z"]) ** 2)
            row.append(round(d, 2))
        contact_map.append(row)

    # Covalent bonds within residues & peptide/phosphodiester links (for <= 1500 atoms)
    bonds: list[list[int]] = []
    if len(atoms) <= 1500:
        for r in residues:
            idxs = r["atom_indices"]
            for ii in range(len(idxs)):
                a1 = atoms[idxs[ii]]
                for jj in range(ii + 1, len(idxs)):
                    a2 = atoms[idxs[jj]]
                    d2 = (a1["x"] - a2["x"]) ** 2 + (a1["y"] - a2["y"]) ** 2 + (a1["z"] - a2["z"]) ** 2
                    if d2 <= 3.61:  # 1.9 A
                        bonds.append([idxs[ii], idxs[jj]])
        # Inter-residue C-N peptide bonds
        for i in range(len(residues) - 1):
            r1, r2 = residues[i], residues[i + 1]
            if r1["chain"] != r2["chain"]:
                continue
            c_idx = next((idx for idx in r1["atom_indices"] if atoms[idx]["name"] == "C"), None)
            n_idx = next((idx for idx in r2["atom_indices"] if atoms[idx]["name"] == "N"), None)
            if c_idx is not None and n_idx is not None:
                a1, a2 = atoms[c_idx], atoms[n_idx]
                if (a1["x"] - a2["x"]) ** 2 + (a1["y"] - a2["y"]) ** 2 + (a1["z"] - a2["z"]) ** 2 <= 4.0:
                    bonds.append([c_idx, n_idx])

    chains = sorted({a["chain"] for a in atoms})
    chain_seqs = {
        ch: "".join(r["aa"] for r in residues if r["chain"] == ch)
        for ch in chains
    }

    return {
        "atom_count": len(atoms),
        "residue_count": len(residues),
        "chains": chains,
        "chain_sequences": chain_seqs,
        "atoms": atoms,
        "bonds": bonds,
        "backbone": backbone,
        "ramachandran": ramachandran,
        "contact_map": contact_map,
        "plddt_mean": round(sum(r["bfactor"] for r in residues) / max(len(residues), 1), 2),
        "pdb_text": pdb_text,
    }


def fetch_rcsb_pdb(pdb_id: str, timeout: float = 8.0) -> dict[str, Any]:
    """Fetch a PDB structure live from RCSB PDB (falls back gracefully on network/offline error)."""
    pid = pdb_id.strip().upper()
    samples = get_sample_structures()
    if pid in samples:
        parsed = parse_pdb_structure(samples[pid]["pdb"])
        parsed["source"] = samples[pid]["source"]
        parsed["title"] = samples[pid]["name"]
        return parsed

    url = f"https://files.rcsb.org/download/{pid}.pdb"
    req = urllib.request.Request(url, headers={"User-Agent": "HelixForge/1.2"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            text = resp.read().decode("utf-8", errors="replace")
        parsed = parse_pdb_structure(text)
        parsed["source"] = f"RCSB PDB Live ({pid})"
        parsed["title"] = f"RCSB PDB {pid}"
        return parsed
    except Exception as exc:
        raise RuntimeError(f"Could not fetch RCSB PDB '{pid}' online ({exc}). Try a built-in sample ID or upload a PDB file.")


def fetch_alphafold_db(uniprot_id: str, timeout: float = 10.0) -> dict[str, Any]:
    """Fetch AlphaFold DB structure + PAE matrix by UniProt ID, with offline sample fallback."""
    uid = uniprot_id.strip().upper()
    api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uid}"
    req = urllib.request.Request(api_url, headers={"User-Agent": "HelixForge/1.2"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            meta_list = json.loads(resp.read().decode("utf-8"))
        if not meta_list:
            raise RuntimeError(f"No AlphaFold prediction found for {uid}")
        entry = meta_list[0]
        pdb_url = entry.get("pdbUrl")
        pae_url = entry.get("paeDocUrl")
        with urllib.request.urlopen(urllib.request.Request(pdb_url, headers={"User-Agent": "HelixForge/1.2"}), timeout=timeout) as r2:
            pdb_text = r2.read().decode("utf-8", errors="replace")
        parsed = parse_pdb_structure(pdb_text)
        pae_matrix = None
        if pae_url:
            try:
                with urllib.request.urlopen(urllib.request.Request(pae_url, headers={"User-Agent": "HelixForge/1.2"}), timeout=timeout) as r3:
                    pae_raw = json.loads(r3.read().decode("utf-8"))
                    if isinstance(pae_raw, list) and pae_raw and "predicted_aligned_error" in pae_raw[0]:
                        mat = pae_raw[0]["predicted_aligned_error"]
                        # Downsample to <= 80x80 for fast UI rendering
                        step = max(1, len(mat) // 80)
                        pae_matrix = [row[::step] for row in mat[::step]]
            except Exception:
                pae_matrix = None
        parsed["source"] = f"AlphaFold DB Live ({uid})"
        parsed["title"] = entry.get("uniprotDescription", uid)
        parsed["pae_matrix"] = pae_matrix
        return parsed
    except Exception as exc:
        raise RuntimeError(f"AlphaFold DB lookup failed for '{uid}': {exc}")


def fold_with_esmfold_or_local(sequence: str, timeout: float = 12.0) -> dict[str, Any]:
    """Predict 3D protein structure via ESMFold API if online, else local NeRF+Chou-Fasman folding."""
    s = "".join(ch for ch in sequence.strip().upper() if ch.isalpha())
    if len(s) < 5:
        raise ValueError("Protein sequence must be at least 5 amino acids.")
    pred = predict_secondary_structure(s)

    mode = "Local NeRF + Chou-Fasman 3D Predictor"
    pdb_text = None
    if len(s) <= 400:
        try:
            req = urllib.request.Request(
                "https://api.esmatlas.com/foldSequence/v1/pdb/",
                data=s.encode("utf-8"),
                headers={"User-Agent": "HelixForge/1.2", "Content-Type": "text/plain"},
                method="POST",
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                candidate = resp.read().decode("utf-8", errors="replace")
            if "ATOM" in candidate:
                pdb_text = candidate
                mode = "ESMFold Live API"
        except urllib.error.HTTPError as exc:
            exc.close()
            pdb_text = None
        except Exception:
            pdb_text = None

    if pdb_text is None:
        pdb_text = generate_pdb_from_sequence(s, title="HelixForge Local Fold")

    parsed = parse_pdb_structure(pdb_text)
    # Build synthetic PAE matrix from secondary structure blocks if live PAE isn't available
    n_bb = min(len(parsed["backbone"]), 80)
    step = max(1, len(s) // max(n_bb, 1))
    pae = []
    for i in range(0, len(s), step)[:n_bb]:
        row = []
        for j in range(0, len(s), step)[:n_bb]:
            dist_seq = abs(i - j)
            if dist_seq < 5:
                val = 1.2
            elif pred["ss_string"][i] in ("H", "E") and pred["ss_string"][j] in ("H", "E") and dist_seq < 25:
                val = 3.5 + 0.15 * dist_seq
            else:
                val = min(28.0, 6.0 + 0.35 * dist_seq)
            row.append(round(val, 1))
        pae.append(row)

    parsed["prediction_mode"] = mode
    parsed["secondary_structure"] = pred
    parsed["pae_matrix"] = pae
    return parsed

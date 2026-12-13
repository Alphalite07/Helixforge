"""BLAST-style heuristic local alignment search engine (blastp & blastn)."""

from __future__ import annotations

import math
from typing import Any

from .alignment import smith_waterman
from .matrices import BLOSUM62, BLOSUM62_ORDER, score_pair

BUILTIN_PROTEIN_DB: list[dict[str, str]] = [
    {
        "id": "sp|P0CG48|UBC_HUMAN",
        "title": "Polyubiquitin-C [Homo sapiens]",
        "seq": "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG",
    },
    {
        "id": "sp|P04637|P53_HUMAN",
        "title": "Cellular tumor antigen p53 [Homo sapiens]",
        "seq": "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPRMPEAAPPVAPAPAAPTPAAPAPAPSWPLSSSVPSQKTYQGSYGFRLGFLHSGTAKSVTCTYSPALNKMFCQLAKTCPVQLWVDSTPPPGTRVRAMAIYKQSQHMTEVVRRCPHHERCSDSDGLAPPQHLIRVEGNLRVEYLDDRNTFRHSVVVPYEPPEVGSDCTTIHYNYMCNSSCMGGMNRRPILTIITLEDSSGNLLGRNSFEVRVCACPGRDRRTEEENLRKKGEPHHELPPGSTKRALPNNTSSSPQPKKKPLDGEYFTLQIRGRERFEMFRELNEALELKDAQAGKEPGGSRAHSSHLKSKKGQSTSRHKKLMFKTEGPDSD",
    },
    {
        "id": "sp|P01308|INS_HUMAN",
        "title": "Insulin [Homo sapiens]",
        "seq": "MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKTRREAEDLQVGQVELGGGPGAGSLQPLALEGSLQKRGIVEQCCTSICSLYQLENYCN",
    },
    {
        "id": "sp|P69905|HBA_HUMAN",
        "title": "Hemoglobin subunit alpha [Homo sapiens]",
        "seq": "MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR",
    },
    {
        "id": "sp|P68871|HBB_HUMAN",
        "title": "Hemoglobin subunit beta [Homo sapiens]",
        "seq": "MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDLSTPDAVMGNPKVKAHGKKVLGAFSDGLAHLDNLKGTFATLSELHCDKLHVDPENFRLLGNVLVCVLAHHFGKEFTPPVQAAYQKVVAGVANALAHKYH",
    },
    {
        "id": "sp|P42212|GFP_AEQVI",
        "title": "Green fluorescent protein [Aequorea victoria]",
        "seq": "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKQHDFFKSAMPEGYVQERTIFFKDDGNYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNYNSHNVYIMADKQKNGIKVNFKIRHNIEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSALSKDPNEKRDHMVLLEFVTAAGITHGMDELYK",
    },
    {
        "id": "sp|P00698|LYSC_CHICK",
        "title": "Lysozyme C [Gallus gallus]",
        "seq": "MRSLLILVLCFLPLAALGKVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSRWWCNDGRTPGSRNLCNIPCSALLSSDITASVNCAKKIVSDGNGMNAWVAWRNRCKGTDVQAWIRGCRL",
    },
    {
        "id": "sp|P99999|CYC_HUMAN",
        "title": "Cytochrome c [Homo sapiens]",
        "seq": "MGDVEKGKKIFIMKCSQCHTVEKGGKHKTGPNLHGLFGRKTGQAPGYSYTAANKNKGIIWGEDTLMEYLENPKKYIPGTKMIFVGIKKKEERADLIAYLKKATNE",
    },
]

BUILTIN_DNA_DB: list[dict[str, str]] = [
    {
        "id": "NM_000546.6",
        "title": "Homo sapiens TP53 mRNA (CDS fragment)",
        "seq": "ATGGAGGAGCCGCAGTCAGATCCTAGCGTCGAGCCCCCTCTGAGTCAGGAAACATTTTCAGACCTATGGAAACTACTTCCTGAAAACAACGTTCTGTCCCCCTTGCCGTCCCAAGCAATGGATGATTTGATGCTGTCCCCGGACGATATTGAACAATGGTTCACTGAAGACCCAGGTCCAGATGAAGCTCCCAGAATGCCAGAGGCTGCTCCCCCCGTGGCCCCTGCACCAGCAGCTCCTACACCGGCGGCCCCTGCACCAGCCCCCTCCTGGCCCCTGTCATCTTCTGTCCCTTCCCAGAAAACCTACCAGGGCAGCTACGGTTTCCGTCTGGGCTTCTTGCATTCTGGGACAGCCAAGTCTGTGACTTGCACGTACTCCCCTGCCCTCAACAAGATGTTTTGCCAACTGGCCAAGACCTGCCCTGTGCAGCTGTGGGTTGATTCCACACCCCCGCCCGGCACCCGCGTCCGCGCCATGGCCATCTACAAGCAGTCACAGCACATGACGGAGGTTGTGAGGCGCTGCCCCCACCATGAGCGCTGCTCAGATAGCGATGGTCTGGCCCCTCCTCAGCATCTTATCCGAGTGGAAGGAAATTTGCGTGTGGAGTATTTGGATGACAGAAACACTTTTCGACATAGTGTGGTGGTGCCCTATGAGCCGCCTGAGGTTGGCTCTGACTGTACCACCATCCACTACAACTACATGTGTAACAGTTCCTGCATGGGCGGCATGAACCGGAGGCCCATCCTCACCATCATCACACTGGAAGACTCCAGTGGTAATCTACTGGGACGGAACAGCTTTGAGGTGCGTGTTTGTGCCTGTCCTGGGAGAGACCGGCGCACAGAGGAAGAGAATCTCCGCAAGAAAGGGGAGCCTCACCACGAGCTGCCCCCAGGGAGCACTAAGCGAGCACTGCCCAACAACACCAGCTCCTCTCCCCAGCCAAAGAAGAAACCACTGGATGGAGAATATTTCACCCTTCAGATCCGTGGGCGTGAGCGCTTCGAGATGTTCCGAGAGCTGAATGAGGCCTTGGAACTCAAGGATGCCCAGGCTGGGAAGGAGCCAGGGGGGAGCAGGGCTCACTCCAGCCACCTGAAGTCCAAAAAGGGTCAGTCTACCTCCCGCCATAAAAAACTCATGTTCAAGACAGAAGGGCCTGACTCAGACTGA",
    },
    {
        "id": "NM_000207.3",
        "title": "Homo sapiens Insulin (INS) mRNA CDS",
        "seq": "ATGGCCCTGTGGATGCGCCTCCTGCCCCTGCTGGCGCTGCTGGCCCTCTGGGGACCTGACCCAGCCGCAGCCTTTGTGAACCAACACCTGTGCGGCTCACACCTGGTGGAAGCTCTCTACCTAGTGTGCGGGGAACGAGGCTTCTTCTACACACCCAAGACCCGCCGGGAGGCAGAGGACCTGCAGGTGGGGCAGGTGGAGCTGGGCGGGGGCCCTGGTGCAGGCAGCCTGCAGCCCTTGGCCCTGGAGGGGTCCCTGCAGAAGCGTGGCATTGTGGAACAATGCTGTACCAGCATCTGCTCCCTCTACCAGCTGGAGAACTACTGCAACTAG",
    },
    {
        "id": "NM_000518.5",
        "title": "Homo sapiens Hemoglobin subunit beta (HBB) CDS",
        "seq": "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTGAGCTGCACTGTGACAAGCTGCACGTGGATCCTGAGAACTTCAGGCTCCTGGGCAACGTGCTGGTCTGTGTGCTGGCCCATCACTTTGGCAAAGAATTCACCCCACCAGTGCAGGCTGCCTATCAGAAAGTGGTGGCTGGTGTGGCTAATGCCCTGGCCCACAAGTATCACTAA",
    },
    {
        "id": "NC_045512_S_RBD",
        "title": "SARS-CoV-2 Spike Receptor Binding Domain (nucleotide fragment)",
        "seq": "AGAGTCCAACCAACAGAATCTATTGTTAGATTTCCTAATATTACAAACTTGTGCCCTTTTGGTGAAGTTTTTAACGCCACCAGATTTGCATCTGTTTATGCTTGGAACAGGAAGAGAATCAGCAACTGTGTTGCTGATTATTCTGTCCTATATAATTCCGCATCATTTTCCACTTTTAAGTGTTATGGAGTGTCTCCTACTAAATTAAATGATCTCTGCTTTACTAATGTCTATGCAGATTCATTTGTAATTAGAGGTGATGAAGTCAGACAAATCGCTCCAGGGCAAACTGGAAAGATTGCTGATTATAATTATAAATTACCAGATGATTTTACAGGCTGCGTTATAGCTTGGAATTCTAACAATCTTGATTCTAAGGTTGGTGGTAATTATAATTACCTGTATAGATTGTTTAGGAAGTCTAATCTCAAACCTTTTGAGAGAGATATTTCAACTGAAATCTATCAGGCCGGTAGCACACCTTGTAATGGTGTTGAAGGTTTTAATTGTTACTTTCCTTTACAATCATATGGTTTCCAACCCACTAATGGTGTTGGTTACCAACCATACAGAGTAGTAGTACTTTCTTTTGAACTTCTACATGCACCAGCAACTGTTTGTGGACCTAAAAAGTCTACTAATTTGGTTAAAAACAAATGTGTCAATTTCAACTTCAATGGTTTAACAGGCACAGGTGTTCTTACTGAGTCTAACAAAAAGTTTCTGCCTTTCCAACAATTTGGCAGAGACATTGCTGACACTACTGATGCTGTCCGTGATCCACAGACACTTGAGATTCTTGACATTACACCATGTTCTTTTGGTGGTGTCAGTGTTATAACACCAGGAACAAATACTTCTAACCAGGTTGCTGTTCTTTATCAGGATGTTAACTGCACAGAAGTCCCTGTTGCTATTCATGCAGATCAACTTACTCCTACTTGGCGTGTTTATTCTACAGGTTCTAATGTTTTTCAAACACGTGCAGGCTGTTTAATAGGGGCTGAACATGTCAACAACTCATATGAGTGTGACATACCCATTGGTGCAGGTATATGCGCTAGTTATCAGACTCAGACTAATTCTCCTCGGCGGGCACGTAGTGTAGCTAGTCAATCCATCATTGCCTACACTATGTCACTTGGTGCAGAAAATTCAGTTGCTTACTCTAATAACTCTATTGCCATACCCACAAATTTTACTATTAGTGTTACCACAGAAATTCTACCAGTGTCTATGACCAAGACATCAGTAGATTGTACAATGTACATTTGTGGTGATTCAACTGAATGCAGCAATCTTTTGTTGCAATATGGCAGTTTTTGTACACAATTAAACCGTGCTTTAACTGGAATAGCTGTTGAACAAGACAAAAACACCCAAGAAGTTTTTGCACAAGTCAAACAAATTTACAAAACACCACCAATTAAAGATTTTGGTGGTTTTAATTTTTCACAAATATTACCAGATCCATCAAAACCAAGCAAGAGGTCATTTATTGAAGATCTACTTTTCAACAAAGTGACACTTGCAGATGCTGGCTTCATCAAACAATATGGTGATTGCCTTGGTGATATTGCTGCTAGAGACCTCATTTGTGCACAAAAGTTTAACGGCCTTACTGTTTTGCCACCTTTGCTCACAGATGAAATGATTGCTCAATACACTTCTGCACTGTTAGCGGGTACAATCACTTCTGGTTGGACCTTTGGTGCAGGTGCTGCATTACAAATACCATTTGCTATGCAAATGGCTTATAGGTTTAATGGTATTGGAGTTACACAGAATGTTCTCTATGAGAACCAAAAATTGATTGCCAACCAATTTAATAGTGCTATTGGCAAAATTCAAGACTCACTTTCTTCCACAGCAAGTGCACTTGGAAAACTTCAAGATGTGGTCAACCAAAATGCACAAGCTTTAAACACGCTTGTTAAACAACTTAGCTCCAATTTTGGTGCAATTTCAAGTGTTTTAAATGATATCCTTTCACGTCTTGACAAAGTTGAGGCTGAAGTGCAAATTGATAGGTTGATCACAGGCAGACTTCAAAGTTTGCAGACATATGTGACTCAACAATTAATTAGAGCTGCAGAAATCAGAGCTTCTGCTAATCTTGCTGCTACTAAAATGTCAGAGTGTGTACTTGGACAATCAAAAAGAGTTGATTTTTGTGGAAAGGGCTATCATCTTATGTCCTTCCCTCAGTCAGCACCTCATGGTGTAGTCTTCTTGCATGTGACTTATGTCCCTGCACAAGAAAAGAACTTCACAACTGCTCCTGCCATTTGTCATGATGGAAAAGCACACTTTCCTCGTGAAGGTGTCTTTGTTTCAAATGGCACACACTGGTTTGTAACACAAAGGAATTTTTATGAACCACAAATCATTACTACAGACAACACATTTGTGTCTGGTAACTGTGATGTTGTAATAGGAATTGTCAACAACACAGTTTATGATCCTTTGCAACCTGAATTAGACTCATTCAAGGAGGAGTTAGATAAATATTTTAAGAATCATACATCACCAGATGTTGATTTAGGTGACATCTCTGGCATTAATGCTTCAGTTGTAAACATTCAAAAAGAAATTGACCGCCTCAATGAGGTTGCCAAGAATTTAAATGAATCTCTCATCGATCTCCAAGAACTTGGAAAGTATGAGCAGTATATAAAATGGCCATGGTACATTTGGCTAGGTTTTATAGCTGGCTTGATTGCCATAGTAATGGTGACAATTATGCTTTGCTGTATGACCAGTTGCTGTAGTTGTCTCAAGGGCTGTTGTTCTTGTGGATCCTGCTGCAAATTTGATGAAGACGACTCTGAGCCAGTGCTCAAAGGAGTCAAATTACATTACACATAA",
    },
]


def _neighborhood_words(kmer: str, threshold: int = 11) -> list[tuple[str, int]]:
    """Generate high-scoring protein k-mer neighborhood words using BLOSUM62."""
    k = len(kmer)
    results: list[tuple[str, int]] = []
    # Recursive search with pruning
    max_remaining = [4 * (k - 1 - idx) for idx in range(k)]

    def dfs(pos: int, current: list[str], score: int) -> None:
        if score + (max_remaining[pos - 1] if pos > 0 else 4 * k) < threshold:
            return
        if pos == k:
            if score >= threshold:
                results.append(("".join(current), score))
            return
        qch = kmer[pos]
        for aa in BLOSUM62_ORDER:
            s = BLOSUM62.get((qch, aa), -4)
            current.append(aa)
            dfs(pos + 1, current, score + s)
            current.pop()

    dfs(0, [], 0)
    return results


def parse_fasta_db(fasta_text: str) -> list[dict[str, str]]:
    """Parse multi-FASTA text into list of {id, title, seq}."""
    records: list[dict[str, str]] = []
    cur_id = None
    cur_title = ""
    buf: list[str] = []
    for raw_line in fasta_text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur_id is not None and buf:
                records.append({"id": cur_id, "title": cur_title, "seq": "".join(buf).upper()})
            header = line[1:].strip()
            parts = header.split(None, 1)
            cur_id = parts[0] if parts else f"seq_{len(records)+1}"
            cur_title = parts[1] if len(parts) > 1 else cur_id
            buf = []
        else:
            if cur_id is None:
                cur_id = f"seq_{len(records)+1}"
                cur_title = cur_id
            buf.append(line)
    if cur_id is not None and buf:
        records.append({"id": cur_id, "title": cur_title, "seq": "".join(buf).upper()})
    return records


def run_blast(
    query: str,
    program: str = "blastp",
    custom_db_fasta: str = "",
    word_size: int | None = None,
    evalue_cutoff: float = 10.0,
    max_hits: int = 10,
) -> dict[str, Any]:
    """Run local BLAST heuristic search (word seeding -> ungapped HSP -> gapped alignment -> E-value)."""
    q = "".join(ch for ch in query.strip().upper() if ch.isalpha())
    if not q:
        raise ValueError("Query sequence cannot be empty.")

    is_prot = program.lower() == "blastp"
    k = word_size if word_size else (3 if is_prot else 7)
    k = max(2, min(k, len(q)))

    if custom_db_fasta.strip():
        db = parse_fasta_db(custom_db_fasta)
    else:
        db = BUILTIN_PROTEIN_DB if is_prot else BUILTIN_DNA_DB

    # Karlin-Altschul statistical parameters (standard BLOSUM62 / blastn approximations)
    lam = 0.267 if is_prot else 1.37
    k_stat = 0.041 if is_prot else 0.711
    total_db_len = max(sum(len(rec["seq"]) for rec in db), 1)
    matrix_name = "blosum62" if is_prot else "identity"

    # Build query seed index
    seed_index: dict[str, list[int]] = {}
    if is_prot:
        thresh = 11 if k == 3 else max(7, 4 * k - 2)
        for i in range(len(q) - k + 1):
            w = q[i : i + k]
            if k <= 3:
                for nw, _ in _neighborhood_words(w, threshold=thresh):
                    seed_index.setdefault(nw, []).append(i)
            else:
                seed_index.setdefault(w, []).append(i)
    else:
        for i in range(len(q) - k + 1):
            w = q[i : i + k]
            seed_index.setdefault(w, []).append(i)

    hits: list[dict[str, Any]] = []
    for rec in db:
        subj = rec["seq"]
        if len(subj) < k:
            continue
        # Step 1: Seed hits
        seed_hits: list[tuple[int, int]] = []
        for j in range(len(subj) - k + 1):
            w = subj[j : j + k]
            if w in seed_index:
                for qi in seed_index[w]:
                    seed_hits.append((qi, j))
        if not seed_hits:
            continue

        # Step 2: Ungapped HSP extension with X-dropoff
        x_drop = 22 if is_prot else 15
        best_hsp_score = -1
        best_region = (0, len(q), 0, len(subj))
        seen_diags: set[tuple[int, int]] = set()
        for qi, sj in seed_hits[:200]:
            diag = qi - sj
            if (diag, qi // 10) in seen_diags:
                continue
            seen_diags.add((diag, qi // 10))
            # Extend left
            l_q, l_s = qi, sj
            cur, best_l = 0, 0
            best_l_pos = (qi, sj)
            while l_q > 0 and l_s > 0:
                l_q -= 1
                l_s -= 1
                cur += score_pair(q[l_q], subj[l_s], matrix_name, match=2, mismatch=-3)
                if cur > best_l:
                    best_l = cur
                    best_l_pos = (l_q, l_s)
                elif best_l - cur > x_drop:
                    break
            # Extend right
            r_q, r_s = qi, sj
            cur, best_r = 0, 0
            best_r_pos = (qi + k, sj + k)
            # Initial k-mer score
            init_score = sum(
                score_pair(q[qi + t], subj[sj + t], matrix_name, match=2, mismatch=-3)
                for t in range(k)
            )
            r_q, r_s = qi + k, sj + k
            while r_q < len(q) and r_s < len(subj):
                cur += score_pair(q[r_q], subj[r_s], matrix_name, match=2, mismatch=-3)
                r_q += 1
                r_s += 1
                if cur > best_r:
                    best_r = cur
                    best_r_pos = (r_q, r_s)
                elif best_r - cur > x_drop:
                    break
            total_hsp = init_score + best_l + best_r
            if total_hsp > best_hsp_score:
                best_hsp_score = total_hsp
                pad = 25
                q_lo = max(0, best_l_pos[0] - pad)
                q_hi = min(len(q), best_r_pos[0] + pad)
                s_lo = max(0, best_l_pos[1] - pad)
                s_hi = min(len(subj), best_r_pos[1] + pad)
                best_region = (q_lo, q_hi, s_lo, s_hi)

        # Step 3: Gapped local alignment on best HSP window
        q_lo, q_hi, s_lo, s_hi = best_region
        gapped = smith_waterman(
            q[q_lo:q_hi],
            subj[s_lo:s_hi],
            matrix=matrix_name,
            match=2,
            mismatch=-3,
            gap_penalty=-5 if is_prot else -4,
            return_matrix=False,
        )
        raw_score = max(gapped["score"], best_hsp_score)
        bit_score = (lam * raw_score - math.log(k_stat)) / math.log(2.0)
        e_value = len(q) * total_db_len * math.exp(-lam * raw_score)

        if e_value <= evalue_cutoff and raw_score > 0:
            hits.append({
                "id": rec["id"],
                "title": rec["title"],
                "subject_length": len(subj),
                "raw_score": raw_score,
                "bit_score": round(bit_score, 1),
                "e_value": float(f"{e_value:.3e}"),
                "identity_pct": gapped["identity_pct"],
                "similarity_pct": gapped["similarity_pct"],
                "alignment_length": gapped["length"],
                "query_start": q_lo + gapped["start1"],
                "query_end": q_lo + gapped["end1"],
                "subject_start": s_lo + gapped["start2"],
                "subject_end": s_lo + gapped["end2"],
                "aligned_query": gapped["aligned_seq1"],
                "midline": gapped["midline"],
                "aligned_subject": gapped["aligned_seq2"],
                "seed_hits": len(seed_hits),
            })

    hits.sort(key=lambda h: (-h["bit_score"], h["e_value"]))
    return {
        "program": program,
        "query_length": len(q),
        "word_size": k,
        "database_sequences": len(db),
        "database_residues": total_db_len,
        "hits": hits[:max_hits],
    }


# Karlin-Altschul gapped parameters used by NCBI BLAST for the default scoring schemes.
KARLIN_ALTSCHUL_PARAMS: dict[str, dict] = {
    "blastp": {"lambda": 0.318, "K": 0.134, "H": 0.40, "matrix": "BLOSUM62, gap 11/1"},
    "blastn": {"lambda": 1.33, "K": 0.621, "H": 0.78, "matrix": "blastn reward 2 / penalty -3"},
}


def karlin_altschul_stats(
    raw_score: float = 50.0,
    query_length: int = 100,
    db_length: int = 5_000_000,
    program: str = "blastp",
    evalue_cutoff: float = 10.0,
) -> dict[str, Any]:
    """Karlin-Altschul bit-score and E-value calculator with sensitivity curves.

    Bit score:  S' = (lambda * S - ln K) / ln 2
    E-value:    E  = m * n * exp(-lambda * S)
    p-value:    p  = 1 - exp(-E)
    """
    prog = "blastn" if str(program).lower() == "blastn" else "blastp"
    params = KARLIN_ALTSCHUL_PARAMS[prog]
    lam, k_stat, h_stat = params["lambda"], params["K"], params["H"]
    m = max(1, int(query_length))
    n = max(1, int(db_length))
    score = float(raw_score)
    ln2 = math.log(2.0)

    bit_score = (lam * score - math.log(k_stat)) / ln2
    e_value = m * n * math.exp(-lam * score)
    bit_threshold = math.log(m * n / max(evalue_cutoff, 1e-300)) / ln2
    required_raw_score = (math.log(m * n / max(evalue_cutoff, 1e-300)) + math.log(k_stat)) / lam

    # E-value versus raw score curve
    max_score = max(score * 2.0, required_raw_score * 1.3, 40.0)
    score_curve = []
    for step in range(41):
        s = round((max_score * step) / 40.0, 2)
        e = m * n * math.exp(-lam * s)
        score_curve.append({
            "raw_score": s,
            "e_value": float(f"{e:.3e}"),
            "neg_log10_e": round(-math.log10(max(e, 1e-300)), 3),
        })

    # E-value versus database size curve at the fixed query score
    db_curve = []
    for expo in range(2, 11):
        d = 10 ** expo
        e = m * d * math.exp(-lam * score)
        db_curve.append({
            "db_length": d,
            "e_value": float(f"{e:.3e}"),
            "neg_log10_e": round(-math.log10(max(e, 1e-300)), 3),
        })

    if e_value <= evalue_cutoff:
        verdict = "Significant hit at the chosen E-value cutoff"
    elif e_value <= 10.0:
        verdict = "Suggestive hit; confirm with a larger database or profile method"
    else:
        verdict = "Not significant; score is consistent with random chance"

    return {
        "program": prog,
        "lambda": lam,
        "k": k_stat,
        "h": h_stat,
        "scoring_scheme": params["matrix"],
        "raw_score": score,
        "query_length": m,
        "db_length": n,
        "search_space": m * n,
        "bit_score": round(bit_score, 2),
        "e_value": float(f"{e_value:.3e}"),
        "p_value": float(f"{(1.0 - math.exp(-min(e_value, 50.0))):.3e}"),
        "evalue_cutoff": evalue_cutoff,
        "required_bit_score": round(bit_threshold, 2),
        "required_raw_score": round(required_raw_score, 2),
        "verdict": verdict,
        "score_curve": score_curve,
        "db_curve": db_curve,
        "formula": "S' = (lambda*S - ln K)/ln2   |   E = m*n*exp(-lambda*S)",
    }

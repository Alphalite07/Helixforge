"""Genomics & Sequence Toolkit: Central Dogma, ORFs, Protein properties, Restriction Gel, CRISPR gRNA, FASTQ QC."""

from __future__ import annotations

import math
from typing import Any

from .matrices import (
    AA_WEIGHTS,
    CODON_TABLE,
    DNA_COMPLEMENT,
    KYTE_DOOLITTLE,
    PKA_C_TERM,
    PKA_N_TERM,
    PKA_NEG,
    PKA_POS,
    RESTRICTION_ENZYMES,
)


def reverse_complement(seq: str) -> str:
    s = "".join(ch for ch in seq.strip().upper().replace("U", "T") if ch.isalpha())
    return s.translate(DNA_COMPLEMENT)[::-1]


def translate_dna(dna: str, frame: int = 0) -> str:
    s = "".join(ch for ch in dna.strip().upper().replace("U", "T") if ch.isalpha())
    aa = []
    for i in range(frame, len(s) - 2, 3):
        codon = s[i : i + 3]
        aa.append(CODON_TABLE.get(codon, "X"))
    return "".join(aa)


def analyze_dna_and_orfs(seq: str, min_orf_aa: int = 15, window: int = 20) -> dict[str, Any]:
    """Comprehensive DNA/RNA sequence analysis: 6-frame translation, ORFs, GC skew, Tm, codon usage."""
    s = "".join(ch for ch in seq.strip().upper().replace("U", "T") if ch.isalpha())
    if not s:
        raise ValueError("DNA sequence cannot be empty.")
    L = len(s)
    rc = reverse_complement(s)
    mrna = s.replace("T", "U")

    a_cnt, c_cnt, g_cnt, t_cnt = s.count("A"), s.count("C"), s.count("G"), s.count("T")
    gc_pct = round(100.0 * (g_cnt + c_cnt) / L, 2)
    at_pct = round(100.0 * (a_cnt + t_cnt) / L, 2)
    if L < 14:
        tm = 2.0 * (a_cnt + t_cnt) + 4.0 * (g_cnt + c_cnt)
    else:
        tm = 64.9 + 41.0 * (g_cnt + c_cnt - 16.4) / L

    # Sliding window GC% & GC skew
    w = max(4, min(window, L))
    step = max(1, w // 4)
    gc_profile = []
    for i in range(0, max(1, L - w + 1), step):
        sub = s[i : i + w]
        g = sub.count("G")
        c = sub.count("C")
        gc = round(100.0 * (g + c) / len(sub), 2)
        skew = round((g - c) / max(g + c, 1), 3)
        gc_profile.append({"pos": i + 1 + w // 2, "gc_pct": gc, "gc_skew": skew})

    # 6-frame translations & ORFs
    frames: dict[str, str] = {}
    orfs: list[dict[str, Any]] = []
    for strand, seq_str in (("+", s), ("-", rc)):
        for f in range(3):
            prot = translate_dna(seq_str, f)
            frames[f"{strand}{f+1}"] = prot
            # Scan ORFs (ATG -> Stop)
            i = 0
            while i < len(prot):
                if prot[i] == "M":
                    stop_idx = prot.find("*", i)
                    if stop_idx != -1:
                        orf_aa = prot[i:stop_idx]
                        if len(orf_aa) >= min_orf_aa:
                            nt_start = f + i * 3 + 1
                            nt_end = f + (stop_idx + 1) * 3
                            if strand == "-":
                                nt_start, nt_end = L - nt_end + 1, L - nt_start + 1
                            orfs.append({
                                "strand": strand,
                                "frame": f"{strand}{f+1}",
                                "nt_start": nt_start,
                                "nt_end": nt_end,
                                "aa_length": len(orf_aa),
                                "nt_length": len(orf_aa) * 3 + 3,
                                "protein": orf_aa,
                            })
                        i = stop_idx + 1
                        continue
                i += 1
    orfs.sort(key=lambda o: -o["aa_length"])

    # Codon usage (frame +1)
    codon_counts: dict[str, int] = {}
    for i in range(0, L - 2, 3):
        c = s[i : i + 3]
        codon_counts[c] = codon_counts.get(c, 0) + 1

    return {
        "length": L,
        "gc_pct": gc_pct,
        "at_pct": at_pct,
        "tm_celsius": round(tm, 2),
        "counts": {"A": a_cnt, "C": c_cnt, "G": g_cnt, "T": t_cnt},
        "reverse_complement": rc,
        "mrna": mrna,
        "frames": frames,
        "orfs": orfs[:25],
        "gc_profile": gc_profile,
        "codon_usage": dict(sorted(codon_counts.items(), key=lambda x: -x[1])[:24]),
    }


def analyze_protein_properties(seq: str) -> dict[str, Any]:
    """Compute molecular weight, isoelectric point (pI), extinction coefficient, GRAVY, and charge."""
    s = "".join(ch for ch in seq.strip().upper() if ch.isalpha() and ch != "*")
    if not s:
        raise ValueError("Protein sequence cannot be empty.")
    L = len(s)
    mw = sum(AA_WEIGHTS.get(aa, 110.0) for aa in s) - (L - 1) * 18.015

    # Charge at pH via bisection for pI
    def net_charge(ph: float) -> float:
        q = 10 ** (PKA_N_TERM - ph) / (1.0 + 10 ** (PKA_N_TERM - ph))
        q -= 10 ** (ph - PKA_C_TERM) / (1.0 + 10 ** (ph - PKA_C_TERM))
        for aa in s:
            if aa in PKA_POS:
                pk = PKA_POS[aa]
                q += 10 ** (pk - ph) / (1.0 + 10 ** (pk - ph))
            elif aa in PKA_NEG:
                pk = PKA_NEG[aa]
                q -= 10 ** (ph - pk) / (1.0 + 10 ** (ph - pk))
        return q

    lo, hi = 0.0, 14.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if net_charge(mid) > 0:
            lo = mid
        else:
            hi = mid
    pi_val = 0.5 * (lo + hi)

    gravy = sum(KYTE_DOOLITTLE.get(aa, 0.0) for aa in s) / L
    ext_reduced = s.count("W") * 5500 + s.count("Y") * 1490
    ext_oxidized = ext_reduced + (s.count("C") // 2) * 125
    comp = {aa: s.count(aa) for aa in sorted(set(s))}
    aromaticity = (s.count("F") + s.count("W") + s.count("Y")) / L

    return {
        "length": L,
        "molecular_weight_da": round(mw, 2),
        "isoelectric_point": round(pi_val, 2),
        "charge_at_ph7": round(net_charge(7.0), 2),
        "gravy": round(gravy, 3),
        "aromaticity": round(aromaticity, 3),
        "extinction_coeff_reduced": ext_reduced,
        "extinction_coeff_cystines": ext_oxidized,
        "composition": comp,
    }


def restriction_digest(seq: str, enzymes: list[str] | None = None, circular: bool = False) -> dict[str, Any]:
    """Find restriction cut sites and compute virtual agarose gel fragment sizes."""
    s = "".join(ch for ch in seq.strip().upper().replace("U", "T") if ch.isalpha())
    if not s:
        raise ValueError("DNA sequence cannot be empty.")
    L = len(s)
    chosen = enzymes if enzymes else list(RESTRICTION_ENZYMES.keys())
    search_seq = s + (s[:15] if circular else "")

    cuts: list[dict[str, Any]] = []
    cut_positions: list[int] = []
    for enz in chosen:
        if enz not in RESTRICTION_ENZYMES:
            continue
        site, offset = RESTRICTION_ENZYMES[enz]
        start = 0
        while True:
            idx = search_seq.find(site, start)
            if idx == -1 or idx >= L:
                break
            cut_pos = (idx + offset) % L
            cuts.append({"enzyme": enz, "recognition": site, "site_start": idx + 1, "cut_position": cut_pos})
            cut_positions.append(cut_pos)
            start = idx + 1

    sorted_cuts = sorted(set(cut_positions))
    if not sorted_cuts:
        fragments = [L]
    elif circular:
        fragments = [
            sorted_cuts[i + 1] - sorted_cuts[i] for i in range(len(sorted_cuts) - 1)
        ] + [L - sorted_cuts[-1] + sorted_cuts[0]]
    else:
        pts = [0] + [p for p in sorted_cuts if 0 < p < L] + [L]
        fragments = [pts[i + 1] - pts[i] for i in range(len(pts) - 1)]

    fragments.sort(reverse=True)
    return {
        "sequence_length": L,
        "circular": circular,
        "cuts": sorted(cuts, key=lambda c: c["cut_position"]),
        "fragments_bp": fragments,
        "num_fragments": len(fragments),
    }


def design_crispr_grnas(seq: str, nuclease: str = "SpCas9") -> dict[str, Any]:
    """Scan DNA (both strands) for CRISPR PAMs and rank gRNA targets by heuristic on-target score."""
    s = "".join(ch for ch in seq.strip().upper().replace("U", "T") if ch.isalpha())
    if len(s) < 25:
        raise ValueError("Sequence must be at least 25 bp for CRISPR gRNA design.")
    rc = reverse_complement(s)
    L = len(s)

    candidates: list[dict[str, Any]] = []

    def score_spacer(spacer: str) -> float:
        gc = (spacer.count("G") + spacer.count("C")) / len(spacer)
        # Ideal GC 40-65%, penalize TTTT (Pol III terminator) & extreme homopolymers
        score = 65.0
        if 0.40 <= gc <= 0.65:
            score += 20.0
        else:
            score -= abs(gc - 0.52) * 80.0
        if "TTTT" in spacer:
            score -= 25.0
        if spacer[-1] == "G":
            score += 8.0
        if spacer[-4] == "C":
            score += 5.0
        if "GGGG" in spacer or "AAAA" in spacer:
            score -= 10.0
        return round(max(5.0, min(99.0, score)), 1)

    for strand, seq_str in (("+", s), ("-", rc)):
        if nuclease == "Cas12a":
            # 5'-TTTV + 23nt spacer
            for i in range(len(seq_str) - 27):
                pam = seq_str[i : i + 4]
                if pam[:3] == "TTT" and pam[3] in ("A", "C", "G"):
                    spacer = seq_str[i + 4 : i + 27]
                    pos = i + 1 if strand == "+" else L - (i + 27) + 1
                    candidates.append({
                        "strand": strand,
                        "start": pos,
                        "pam": pam,
                        "spacer": spacer,
                        "gc_pct": round(100.0 * (spacer.count("G") + spacer.count("C")) / 23, 1),
                        "efficiency_score": score_spacer(spacer),
                    })
        else:
            # SpCas9: 20nt spacer + 3'-NGG
            for i in range(20, len(seq_str) - 2):
                pam = seq_str[i : i + 3]
                if pam[1:] == "GG":
                    spacer = seq_str[i - 20 : i]
                    pos = i - 19 if strand == "+" else L - (i + 3) + 1
                    candidates.append({
                        "strand": strand,
                        "start": pos,
                        "pam": pam,
                        "spacer": spacer,
                        "gc_pct": round(100.0 * (spacer.count("G") + spacer.count("C")) / 20, 1),
                        "efficiency_score": score_spacer(spacer),
                    })

    candidates.sort(key=lambda c: -c["efficiency_score"])
    return {
        "nuclease": nuclease,
        "sequence_length": L,
        "total_guides": len(candidates),
        "guides": candidates[:30],
    }


def analyze_fastq_qc(fastq_text: str) -> dict[str, Any]:
    """Analyze FASTQ (Phred+33) reads: per-base quality percentiles, GC% distribution, read lengths."""
    lines = [ln.rstrip("\r\n") for ln in fastq_text.splitlines() if ln.strip()]
    if len(lines) < 4:
        raise ValueError("Provide at least one 4-line FASTQ record.")

    reads = []
    i = 0
    while i + 3 < len(lines):
        if lines[i].startswith("@"):
            seq = lines[i + 1].strip().upper()
            qual = lines[i + 3].strip()
            reads.append((seq, [ord(ch) - 33 for ch in qual[: len(seq)]]))
            i += 4
        else:
            i += 1

    if not reads:
        raise ValueError("No valid FASTQ records starting with '@' found.")

    max_len = max(len(s) for s, _ in reads)
    per_base = []
    for pos in range(max_len):
        vals = sorted(q[pos] for _, q in reads if pos < len(q))
        if vals:
            n = len(vals)
            per_base.append({
                "pos": pos + 1,
                "mean": round(sum(vals) / n, 2),
                "median": vals[n // 2],
                "q25": vals[n // 4],
                "q75": vals[(3 * n) // 4],
                "min": vals[0],
                "max": vals[-1],
            })

    gc_vals = [round(100.0 * (s.count("G") + s.count("C")) / max(len(s), 1), 1) for s, _ in reads]
    mean_quals = [round(sum(q) / max(len(q), 1), 2) for _, q in reads]

    return {
        "num_reads": len(reads),
        "min_length": min(len(s) for s, _ in reads),
        "max_length": max_len,
        "overall_mean_q": round(sum(mean_quals) / len(mean_quals), 2),
        "overall_gc_pct": round(sum(gc_vals) / len(gc_vals), 2),
        "per_base_quality": per_base,
        "read_gc_pcts": gc_vals[:200],
    }

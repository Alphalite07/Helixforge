"""NGS Variant Calling (Pileup & VCF), GWAS Manhattan/QQ Analysis, and ChIP-seq Peak Calling."""

from __future__ import annotations

import math
import random
from typing import Any


def call_variants_pileup(reference: str, reads: list[str]) -> dict[str, Any]:
    """Align short NGS reads to reference, build pileup, and call SNPs in VCF format."""
    ref = "".join(ch for ch in reference.strip().upper() if ch.isalpha())
    cleaned = ["".join(ch for ch in r.strip().upper() if ch.isalpha()) for r in reads if r.strip()]
    if len(ref) < 10 or not cleaned:
        raise ValueError("Provide a reference (>=10 bp) and at least 1 read.")

    L = len(ref)
    pileup: list[dict[str, int]] = [{"A": 0, "C": 0, "G": 0, "T": 0} for _ in range(L)]
    mapped_reads = 0

    for r in cleaned:
        if len(r) > L:
            continue
        # Best ungapped offset by mismatch count
        best_pos = 0
        best_mm = len(r) + 1
        for pos in range(L - len(r) + 1):
            mm = sum(1 for k in range(len(r)) if r[k] != ref[pos + k])
            if mm < best_mm:
                best_mm = mm
                best_pos = pos
        if best_mm <= max(2, len(r) // 4):
            mapped_reads += 1
            for k, b in enumerate(r):
                if b in pileup[best_pos + k]:
                    pileup[best_pos + k][b] += 1

    variants: list[dict[str, Any]] = []
    vcf_lines = [
        "##fileformat=VCFv4.2",
        "##source=HelixForge_PileupCaller",
        f"##contig=<ID=chr1,length={L}>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE",
    ]
    coverage_track = []

    for i in range(L):
        counts = pileup[i]
        dp = sum(counts.values())
        coverage_track.append({"pos": i + 1, "depth": dp})
        if dp == 0:
            continue
        ref_b = ref[i]
        alt_b, alt_cnt = max(((b, c) for b, c in counts.items() if b != ref_b), key=lambda x: x[1])
        vaf = alt_cnt / dp
        if alt_cnt >= 2 and vaf >= 0.2:
            gt = "1/1" if vaf >= 0.8 else "0/1"
            # Binomial Phred-scaled quality approximation
            err = 0.01
            ll_alt = alt_cnt * math.log10(max(vaf, 0.05)) + (dp - alt_cnt) * math.log10(max(1 - vaf, 0.05))
            ll_ref = alt_cnt * math.log10(err) + (dp - alt_cnt) * math.log10(1 - err)
            gq = min(99, max(10, int(round(10.0 * (ll_alt - ll_ref)))))
            variants.append({
                "pos": i + 1,
                "ref": ref_b,
                "alt": alt_b,
                "depth": dp,
                "alt_count": alt_cnt,
                "vaf": round(vaf, 3),
                "genotype": gt,
                "qual": gq,
            })
            vcf_lines.append(
                f"chr1\t{i+1}\t.\t{ref_b}\t{alt_b}\t{gq}\tPASS\tDP={dp};AF={vaf:.3f}\tGT:GQ\t{gt}:{gq}"
            )

    return {
        "reference_length": L,
        "total_reads": len(cleaned),
        "mapped_reads": mapped_reads,
        "mean_depth": round(sum(c["depth"] for c in coverage_track) / L, 2),
        "variants_count": len(variants),
        "variants": variants,
        "coverage_track": coverage_track,
        "vcf_text": "\n".join(vcf_lines),
    }


def gwas_manhattan(n_snps: int = 360, seed: int = 42) -> dict[str, Any]:
    """Generate/analyze multi-chromosome GWAS summary statistics, Manhattan plot, Q-Q plot, and lambda_GC."""
    rng = random.Random(seed)
    n_snps = max(100, min(n_snps, 800))
    chroms = 12
    snps_per_chr = n_snps // chroms
    # Inject 3 causal risk loci
    causal_loci = {
        (2, snps_per_chr // 2): ("rs7903146 (TCF7L2)", 34.0),
        (6, snps_per_chr // 3): ("rs9272346 (HLA-DQA1)", 42.0),
        (10, (2 * snps_per_chr) // 3): ("rs429358 (APOE)", 28.0),
    }

    snps: list[dict[str, Any]] = []
    chi2_vals: list[float] = []
    global_idx = 0

    for c in range(1, chroms + 1):
        for pos in range(snps_per_chr):
            global_idx += 1
            if (c, pos) in causal_loci:
                rsid, chi2 = causal_loci[(c, pos)]
            elif any(c == cc and abs(pos - cp) <= 2 for (cc, cp) in causal_loci):
                # LD proxy SNPs
                chi2 = rng.uniform(12.0, 24.0)
                rsid = f"rs{100000 + global_idx}"
            else:
                # Null chi2(df=1) = Z^2
                z = rng.gauss(0.0, 1.0)
                chi2 = z * z
                rsid = f"rs{100000 + global_idx}"
            p_val = max(1e-16, math.erfc(math.sqrt(chi2 / 2.0)))
            neg_log_p = -math.log10(p_val)
            chi2_vals.append(chi2)
            snps.append({
                "index": global_idx,
                "chr": c,
                "pos": (pos + 1) * 100000,
                "rsid": rsid,
                "chi2": round(chi2, 2),
                "p_value": float(f"{p_val:.2e}"),
                "neg_log10_p": round(neg_log_p, 2),
            })

    # Genomic inflation factor lambda_GC = median(chi2) / 0.454936
    sorted_chi2 = sorted(chi2_vals)
    med_chi2 = sorted_chi2[len(sorted_chi2) // 2]
    lambda_gc = round(med_chi2 / 0.454936, 3)

    # Q-Q plot expected vs observed -log10(p)
    obs_sorted = sorted(s["neg_log10_p"] for s in snps)
    n = len(obs_sorted)
    qq = [
        {
            "expected": round(-math.log10((n - i) / (n + 1.0)), 3),
            "observed": obs_sorted[i],
        }
        for i in range(0, n, max(1, n // 80))
    ]
    top_hits = sorted(snps, key=lambda s: -s["neg_log10_p"])[:12]
    gw_thresh = round(-math.log10(5e-8), 2)

    return {
        "total_snps": len(snps),
        "chromosomes": chroms,
        "lambda_gc": lambda_gc,
        "gw_significance_neglog10p": gw_thresh,
        "snps": snps,
        "qq_plot": qq,
        "top_hits": top_hits,
    }


def chipseq_peak_caller(length: int = 160, z_thresh: float = 2.5, seed: int = 42) -> dict[str, Any]:
    """MACS-style sliding-window Poisson/Z-score ChIP-seq binding peak caller."""
    rng = random.Random(seed)
    L = max(60, min(length, 400))
    peaks_centers = [int(0.2 * L), int(0.55 * L), int(0.82 * L)]
    signal = []
    for i in range(L):
        bg = max(1, int(rng.gauss(6.0, 2.0)))
        bump = sum(int(26.0 * math.exp(-0.5 * ((i - c) / 3.5) ** 2)) for c in peaks_centers)
        signal.append(bg + bump)

    mean_bg = sum(signal) / L
    std_bg = max(1.0, math.sqrt(sum((x - mean_bg) ** 2 for x in signal) / L))

    peaks: list[dict[str, Any]] = []
    in_peak = False
    start = 0
    for i, val in enumerate(signal):
        z = (val - mean_bg) / std_bg
        if z >= z_thresh and not in_peak:
            in_peak = True
            start = i
        elif (z < z_thresh or i == L - 1) and in_peak:
            end = i if z < z_thresh else i + 1
            seg = signal[start:end]
            summit_rel = max(range(len(seg)), key=lambda k: seg[k])
            peaks.append({
                "peak_id": len(peaks) + 1,
                "start": start + 1,
                "end": end,
                "summit": start + summit_rel + 1,
                "max_signal": max(seg),
                "z_score": round((max(seg) - mean_bg) / std_bg, 2),
            })
            in_peak = False

    return {
        "length": L,
        "background_mean": round(mean_bg, 2),
        "z_threshold": z_thresh,
        "signal": [{"pos": i + 1, "coverage": signal[i]} for i in range(L)],
        "peaks": peaks,
    }

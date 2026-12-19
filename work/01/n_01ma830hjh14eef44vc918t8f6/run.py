"""Offline reproducible audit for DOI 10.1016/j.ajpc.2026.101701.

Reads the pinned Westmarch reading copy via /inputs/manifest.json, parses all audited
statistics directly from the text (no hardcoded numbers or quotes), extracts verbatim
cited passages plus neighboring paragraphs (idx-1, idx, idx+1), runs offline checks,
and writes /out/result.json.
"""
from __future__ import annotations

import json
import math
import os
import pathlib
import re


def load_pinned_paper() -> tuple[dict, str]:
    inputs_dir = pathlib.Path(os.environ.get("WESTMARCH_INPUTS", "/inputs"))
    manifest = json.loads((inputs_dir / "manifest.json").read_text(encoding="utf-8"))
    if not manifest:
        raise ValueError("Empty /inputs/manifest.json")
    chosen = next(
        (
            it
            for it in manifest
            if it.get("archiveId") == "https"
            and str(it.get("canonicalId", "")).startswith("https://westmarch.org/api/texts/")
        ),
        manifest[0],
    )
    blob = pathlib.Path(chosen["path"]) if "path" in chosen else inputs_dir / chosen["sha256"]
    return chosen, blob.read_text(encoding="utf-8")


def extract_passages(text: str, quotes: list[str], *, radius: int = 1, max_chars: int = 12_000) -> dict:
    marker = "\nSections SHA-256 "
    pos = text.find(marker)
    body = text[text.find("\n", pos + 1) + 1 :] if pos != -1 and text.find("\n", pos + 1) != -1 else text
    blocks = [b.strip() for b in body.split("\n\n") if b.strip()]
    if not blocks:
        raise ValueError("Pinned text contains no body blocks")
    selected: set[int] = set()
    matches = []
    for quote in quotes:
        hits = [i for i, blk in enumerate(blocks) if quote in blk]
        if not hits:
            raise ValueError(f"Verbatim quote not found in pinned paper text: {quote[:120]!r}")
        idx = hits[0]
        matches.append({"quote": quote, "blockIndex": idx})
        for nb in range(max(0, idx - radius), min(len(blocks), idx + radius + 1)):
            selected.add(nb)
    full = sum(len(b) for b in blocks) <= max_chars
    indices = list(range(len(blocks))) if full else sorted(selected)
    passages, used, matched_set = [], 0, {m["blockIndex"] for m in matches}
    for i in indices:
        blk = blocks[i]
        if used + len(blk) > max_chars and i not in matched_set:
            continue
        passages.append({"blockIndex": i, "text": blk})
        used += len(blk)
    return {"blockCount": len(blocks), "fullBodyIncluded": full, "matches": matches, "passages": passages}


def norm_sf(z: float) -> float:
    return 0.5 * math.erfc(z / math.sqrt(2.0))


def betainc(a: float, b: float, x: float) -> float:
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0

    def cf(p: float, q: float, z: float) -> float:
        qab, qap, qam = p + q, p + 1.0, p - 1.0
        c, d = 1.0, 1.0 - qab * z / qap
        d = 1.0 / (1e-300 if abs(d) < 1e-300 else d)
        h = d
        for m in range(1, 201):
            m2 = 2 * m
            for aa in (
                m * (q - m) * z / ((qam + m2) * (p + m2)),
                -(p + m) * (qab + m) * z / ((p + m2) * (qap + m2)),
            ):
                d = 1.0 / (1e-300 if abs(1.0 + aa * d) < 1e-300 else 1.0 + aa * d)
                c = 1e-300 if abs(1.0 + aa / c) < 1e-300 else 1.0 + aa / c
                delta = d * c
                h *= delta
            if abs(delta - 1.0) < 3e-15:
                break
        return h

    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1.0 - x))
    return bt * cf(a, b, x) / a if x < (a + 1.0) / (a + b + 2.0) else 1.0 - bt * cf(b, a, 1.0 - x) / b


def t_p2(t_val: float, df: int) -> float:
    return betainc(df / 2.0, 0.5, df / (df + t_val * t_val))


def chi2_sf(x: float, df: int) -> float:
    if df == 1:
        return 2.0 * norm_sf(math.sqrt(x))
    if df == 3:
        return math.erfc(math.sqrt(x / 2.0)) + math.sqrt(2.0 * x / math.pi) * math.exp(-x / 2.0)
    raise ValueError(f"Unsupported df={df}")


def corr_t_p(r: float, n: int, extra_df: int = 0) -> tuple[float, float]:
    df = n - 2 - extra_df
    t_val = r * math.sqrt(df / (1.0 - r * r))
    return t_val, t_p2(t_val, df)


def invert_r(p_target: float, df: int) -> tuple[float, float]:
    lo, hi = 0.0, 50.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if t_p2(mid, df) > p_target:
            lo = mid
        else:
            hi = mid
    t_val = 0.5 * (lo + hi)
    return t_val, t_val / math.sqrt(t_val * t_val + df)


def grab(pattern: str, text: str, label: str) -> re.Match[str]:
    m = re.search(pattern, text)
    if not m:
        raise ValueError(f"Pattern not found in pinned paper: {label}")
    return m


def parse_paper(text: str) -> tuple[dict, list[str]]:
    m_n = grab(r"For this analysis, we included (\d+) patients with ANOCA[^.]*\.", text, "cohort N")
    m_knn = grab(
        r"To address missing data, k-nearest neighbors \(kNN\) imputation \(k = (\d+)\)[^.]*\.",
        text,
        "kNN imputation",
    )
    m_demo = grab(
        r"The cohort had a mean age of ([0-9.]+)±([0-9.]+) years, and ([0-9.]+) % were female\.",
        text,
        "demographics",
    )
    m_evt = grab(
        r"During median follow-up of (\d+) years, (\d+) patients \(([0-9.]+) %\) experienced MACE "
        r"and (\d+) \(([0-9.]+) %\) died of cardiovascular causes \(Fig\. 1A\)\.",
        text,
        "events",
    )
    m_corr = grab(
        r"NT-proBNP was weakly correlated with galectin-3 \(r = ([0-9.]+), p = ([0-9.]+)\)\. "
        r"No statistically significant correlations were found between NT-proBNP and homocysteine, "
        r"and between Galectin-3 and homocysteine\.",
        text,
        "correlations",
    )
    m_brs = grab(
        r"A BRS of 0 was present in ([0-9.]+) % of patients, 1 in ([0-9.]+) %, "
        r"2 in ([0-9.]+) %, and 3 in ([0-9.]+) %\.",
        text,
        "BRS distribution",
    )
    m_mace = grab(
        r"In multivariable Fine-Gray models[^.]*highest cumulative incidence at ([0-9.]+) %[^.]*"
        r"sHR of ([0-9.]+) \(95 % CI: ([0-9.]+)-([0-9.]+), p = ([0-9.]+)\)[^.]*"
        r"MACE cumulative incidence of ([0-9.]+) %\.",
        text,
        "MACE Fine-Gray",
    )
    m_cv = grab(
        r"Similarly, for CV death[^.]*highest cumulative incidence of ([0-9.]+) %, "
        r"with an adjusted sHR of ([0-9.]+) \(95 % CI: ([0-9.]+)-([0-9.]+), p = ([0-9.]+)\)[^.]*"
        r"CV death cumulative incidence of ([0-9.]+) % \(Fig\. 1D\)\.",
        text,
        "CV death Fine-Gray",
    )
    m_c1 = grab(
        r"For MACE, the C-statistic increased from ([0-9.]+) % with clinical variables alone "
        r"to ([0-9.]+) % with biomarkers added\.",
        text,
        "MACE C-stat",
    )
    m_c2 = grab(
        r"For cardiovascular death, the C-statistic increased from ([0-9.]+) % to ([0-9.]+) %[^.]*\.",
        text,
        "CV death C-stat",
    )
    m_fig1 = grab(r"Fig\. 1 \(Results\): Panel A\.[^.]*\.", text, "Fig 1A caption")

    data = {
        "n_cohort": int(m_n.group(1)),
        "knn_k": int(m_knn.group(1)),
        "female_pct": float(m_demo.group(3)),
        "mace_n": int(m_evt.group(2)),
        "mace_pct": float(m_evt.group(3)),
        "cv_death_n": int(m_evt.group(4)),
        "cv_death_pct": float(m_evt.group(5)),
        "corr_r": float(m_corr.group(1)),
        "corr_p": float(m_corr.group(2)),
        "brs_pcts": [float(m_brs.group(i)) for i in range(1, 5)],
        "mace_fg": {
            "cif3": float(m_mace.group(1)),
            "sHR": float(m_mace.group(2)),
            "lo": float(m_mace.group(3)),
            "hi": float(m_mace.group(4)),
            "p": float(m_mace.group(5)),
            "cif0": float(m_mace.group(6)),
        },
        "cv_death_fg": {
            "cif3": float(m_cv.group(1)),
            "sHR": float(m_cv.group(2)),
            "lo": float(m_cv.group(3)),
            "hi": float(m_cv.group(4)),
            "p": float(m_cv.group(5)),
            "cif0": float(m_cv.group(6)),
        },
        "c_stats": {
            "mace": [float(m_c1.group(1)), float(m_c1.group(2))],
            "cv_death": [float(m_c2.group(1)), float(m_c2.group(2))],
        },
    }
    quotes = [m.group(0) for m in (m_n, m_knn, m_evt, m_corr, m_brs, m_mace, m_cv, m_c1, m_c2, m_fig1)]
    return data, quotes


def check_correlation(n: int, r: float, p_rep: float) -> dict:
    r_lo, r_hi = r - 0.005, r + 0.005
    p_lo, p_hi = p_rep - 0.0005, p_rep + 0.0005
    t_ex, p_ex = corr_t_p(r, n)
    _, p_rlo = corr_t_p(r_lo, n)
    _, p_rhi = corr_t_p(r_hi, n)
    _, p_part7 = corr_t_p(r, n, extra_df=7)
    p_fisher = 2.0 * norm_sf(abs(math.atanh(r) * math.sqrt(n - 3)))
    p_sp_norm = 2.0 * norm_sf(abs(r * math.sqrt(n - 1)))
    p_kendall = 2.0 * norm_sf(abs(r / math.sqrt(2.0 * (2 * n + 5) / (9.0 * n * (n - 1)))))
    p_phi = chi2_sf(n * r * r, 1)

    n_exact = [{"n": k, "p": round(corr_t_p(r, k)[1], 6)} for k in range(10, n + 1) if p_lo <= corr_t_p(r, k)[1] < p_hi]
    n_round = [k for k in range(10, n + 1) if corr_t_p(r_hi, k)[1] < p_hi and corr_t_p(r_lo, k)[1] >= p_lo]
    n_one = [k for k in range(10, n + 1) if p_lo <= 0.5 * corr_t_p(r, k)[1] < p_hi]
    n_tau = [
        k for k in range(10, n + 1)
        if p_lo <= 2.0 * norm_sf(r / math.sqrt(2.0 * (2 * k + 5) / (9.0 * k * (k - 1)))) < p_hi
    ]
    t_imp, r_imp = invert_r(p_rep, n - 2)
    _, r_imp_lo = invert_r(p_hi, n - 2)
    _, r_imp_hi = invert_r(p_lo, n - 2)
    n_min, n_max = min(n_round), max(n_round)
    return {
        "at_reported_n": {
            "t": round(t_ex, 4),
            "df": n - 2,
            "p_two_sided": float(f"{p_ex:.4e}"),
            "p_rounding_window_r_pm_0.005": [float(f"{p_rhi:.4e}"), float(f"{p_rlo:.4e}")],
            "p_ratio_reported_over_exact": round(p_rep / p_ex, 1),
            "p_ratio_reported_over_worst_rounding": round(p_rep / p_rlo, 1),
            "partial_7_cov_p": float(f"{p_part7:.4e}"),
            "fisher_z_p": float(f"{p_fisher:.4e}"),
            "spearman_norm_p": float(f"{p_sp_norm:.4e}"),
            "kendall_tau_p": float(f"{p_kendall:.4e}"),
            "binary_phi_p": float(f"{p_phi:.4e}"),
            "bonferroni_3_pairs_p": float(f"{3.0 * p_ex:.4e}"),
            "exact_perm_sd": round(1.0 / math.sqrt(n - 1), 6),
            "r_in_perm_sds": round(r * math.sqrt(n - 1), 4),
        },
        "implied_n_for_reported_r_and_p": {
            "exact_r_t_matches": n_exact,
            "rounding_window_n": [n_min, n_max],
            "observed_cohort_pct": [round(100.0 * n_min / n, 1), round(100.0 * n_max / n, 1)],
            "missing_pair_pct": [round(100.0 * (1.0 - n_max / n), 1), round(100.0 * (1.0 - n_min / n), 1)],
            "one_sided_t_n": n_one,
            "kendall_tau_n": n_tau,
        },
        "implied_r_at_reported_n": {
            "t": round(t_imp, 4),
            "r": round(r_imp, 4),
            "r_rounding_window": [round(r_imp_lo, 4), round(r_imp_hi, 4)],
            "reported_over_implied_r": round(r / r_imp, 2),
        },
    }


def check_brs(n: int, brs_pcts: list[float], r12: float, n_imp: int, data: dict) -> dict:
    probs = [p / 100.0 for p in brs_pcts]
    mean_s = sum(k * p for k, p in enumerate(probs))
    var_s = sum((k - mean_s) ** 2 * p for k, p in enumerate(probs))
    chi2_ind = sum(((o - e) ** 2 / e) * n for o, e in zip(probs, (0.125, 0.375, 0.375, 0.125)))

    sum_phi_lb = 4.0 * (probs[0] + probs[3]) - 1.0 - ((2.0 * mean_s - 3.0) ** 2) / 3.0
    min_lb = sum_phi_lb
    for d0 in (-0.0005, 0.0, 0.0005):
        for d1 in (-0.0005, 0.0, 0.0005):
            for d2 in (-0.0005, 0.0, 0.0005):
                p0, p1, p2 = probs[0] + d0, probs[1] + d1, probs[2] + d2
                p3 = 1.0 - p0 - p1 - p2
                if probs[3] - 0.0005 - 1e-12 <= p3 <= probs[3] + 0.0005 + 1e-12:
                    ms = p1 + 2.0 * p2 + 3.0 * p3
                    min_lb = min(min_lb, 4.0 * (p0 + p3) - 1.0 - ((2.0 * ms - 3.0) ** 2) / 3.0)

    phi12_g = (2.0 / math.pi) * math.asin(r12)
    other_phi_g = 0.5 * (min_lb - phi12_g)
    other_r_g = math.sin(0.5 * math.pi * other_phi_g)
    other_phi_d = 0.5 * (min_lb - r12)

    gran = []
    for idx, pct in enumerate(brs_pcts):
        k0, k1 = math.floor(pct / 100.0 * n), math.ceil(pct / 100.0 * n)
        gran.append(
            {
                "brs": idx,
                "pct": pct,
                "floor_k": k0,
                "floor_pct": round(100.0 * k0 / n, 3),
                "ceil_k": k1,
                "ceil_pct": round(100.0 * k1 / n, 3),
                "ok_at_n": round(100.0 * k0 / n, 1) == pct or round(100.0 * k1 / n, 1) == pct,
            }
        )

    denoms = []
    for cn in range(1, n + 10):
        vlists = []
        for pct in brs_pcts:
            ks = [
                k
                for k in range(max(0, math.floor((pct - 0.05) / 100.0 * cn) - 1), min(cn, math.ceil((pct + 0.05) / 100.0 * cn) + 1) + 1)
                if (pct - 0.05 - 1e-12) <= 100.0 * k / cn <= (pct + 0.05 + 1e-12)
            ]
            if not ks:
                break
            vlists.append(ks)
        if len(vlists) == 4:
            for k0 in vlists[0]:
                for k1 in vlists[1]:
                    for k2 in vlists[2]:
                        k3 = cn - k0 - k1 - k2
                        if k3 in vlists[3]:
                            denoms.append({"n": cn, "counts": [k0, k1, k2, k3]})
                            break

    n_alt = n - 1
    return {
        "moments_and_independence": {
            "mean": round(mean_s, 4),
            "variance": round(var_s, 4),
            "binom_3_0.5_variance": 0.75,
            "chi2_vs_indep_at_n": round(chi2_ind, 3),
            "p_vs_indep_at_n": float(f"{chi2_sf(chi2_ind, 3):.4e}"),
        },
        "model_free_phi_bounds": {
            "min_sum_pos_phi_point": round(sum_phi_lb, 4),
            "min_sum_pos_phi_rounding": round(min_lb, 4),
            "gauss_phi12": round(phi12_g, 4),
            "gauss_min_max_other_phi": round(other_phi_g, 4),
            "gauss_min_max_other_r": round(other_r_g, 4),
            "gauss_other_binary_p_at_n": float(f"{chi2_sf(n * other_phi_g**2, 1):.4e}"),
            "gauss_other_cont_p_at_n": float(f"{corr_t_p(other_r_g, n)[1]:.4e}"),
            "gauss_other_binary_p_at_implied_n": round(chi2_sf(n_imp * other_phi_g**2, 1), 4),
            "gauss_other_cont_p_at_implied_n": round(corr_t_p(other_r_g, n_imp)[1], 4),
            "direct_phi12_eq_r_min_max_other_phi": round(other_phi_d, 4),
            "direct_other_binary_p_at_n": float(f"{chi2_sf(n * other_phi_d**2, 1):.4e}"),
            "direct_other_binary_p_at_implied_n": round(chi2_sf(n_imp * other_phi_d**2, 1), 4),
        },
        "granularity": {
            "all_achievable_at_reported_n": all(g["ok_at_n"] for g in gran),
            "at_reported_n": gran,
            "smallest_exact_sum_n": denoms[0] if denoms else None,
            "exact_sum_n_near_reported": [d for d in denoms if n - 15 <= d["n"] <= n + 5],
            "n_minus_1_checks": {
                "n": n_alt,
                "female_277_pct": round(100.0 * round(data["female_pct"] / 100.0 * n) / n_alt, 2),
                "mace_pct": round(100.0 * data["mace_n"] / n_alt, 2),
                "cv_death_pct": round(100.0 * data["cv_death_n"] / n_alt, 2),
            },
        },
    }


def check_controls(data: dict, n_imp: int) -> dict:
    n, z975 = data["n_cohort"], 1.959963984540054
    p0, p3 = data["brs_pcts"][0] / 100.0, data["brs_pcts"][3] / 100.0

    def fg_check(fg: dict) -> dict:
        se = (math.log(fg["hi"]) - math.log(fg["lo"])) / (2.0 * z975)
        z_val = math.log(fg["sHR"]) / se
        p_w = 2.0 * norm_sf(abs(z_val))
        e0, e3 = n * p0 * fg["cif0"] / 100.0, n * p3 * fg["cif3"] / 100.0
        return {
            "geom_ci_mid": round(math.sqrt(fg["lo"] * fg["hi"]), 4),
            "se_log_hr": round(se, 4),
            "wald_z": round(z_val, 4),
            "wald_p": round(p_w, 4),
            "wald_ok": abs(round(p_w, 3) - fg["p"]) <= 0.001,
            "est_events_full_n": [round(e0, 2), round(e3, 2)],
            "est_unadj_se_full_n": round(math.sqrt(1.0 / e0 + 1.0 / e3), 4),
            "est_events_implied_n": [round(n_imp * p0 * fg["cif0"] / 100.0, 2), round(n_imp * p3 * fg["cif3"] / 100.0, 2)],
            "min_n_for_1_brs0_event": math.ceil(1.0 / (p0 * fg["cif0"] / 100.0)),
        }

    k_fem = round(data["female_pct"] / 100.0 * n)
    return {
        "counts_at_n": {
            "female_k": k_fem,
            "female_pct_calc": round(100.0 * k_fem / n, 3),
            "mace_pct_calc": round(100.0 * data["mace_n"] / n, 3),
            "cv_death_pct_calc": round(100.0 * data["cv_death_n"] / n, 3),
            "all_match_reported": (
                round(100.0 * k_fem / n, 1) == data["female_pct"]
                and round(100.0 * data["mace_n"] / n, 1) == data["mace_pct"]
                and round(100.0 * data["cv_death_n"] / n, 1) == data["cv_death_pct"]
            ),
        },
        "fine_gray_mace": fg_check(data["mace_fg"]),
        "fine_gray_cv_death": fg_check(data["cv_death_fg"]),
        "epv_10_predictors": {"mace": round(data["mace_n"] / 10.0, 2), "cv_death": round(data["cv_death_n"] / 10.0, 2)},
        "c_stat_delta_pp": {
            "mace": round(data["c_stats"]["mace"][1] - data["c_stats"]["mace"][0], 1),
            "cv_death": round(data["c_stats"]["cv_death"][1] - data["c_stats"]["cv_death"][0], 1),
        },
    }


def main() -> None:
    lock, text = load_pinned_paper()
    data, quotes = parse_paper(text)
    evidence = extract_passages(text, quotes, radius=1, max_chars=12_000)
    corr = check_correlation(data["n_cohort"], data["corr_r"], data["corr_p"])
    n_imp = corr["implied_n_for_reported_r_and_p"]["exact_r_t_matches"][0]["n"]
    result = {
        "source": {"canonicalId": lock["canonicalId"], "sha256": lock["sha256"]},
        "extracted": data,
        "checks": {
            "correlation_vs_cohort_n": corr,
            "brs_variance_and_granularity": check_brs(data["n_cohort"], data["brs_pcts"], data["corr_r"], n_imp, data),
            "positive_controls_and_survival_models": check_controls(data, n_imp),
        },
        "evidence": evidence,
    }
    out_dir = pathlib.Path(os.environ.get("WESTMARCH_OUT", "/out"))
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "result.json").write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

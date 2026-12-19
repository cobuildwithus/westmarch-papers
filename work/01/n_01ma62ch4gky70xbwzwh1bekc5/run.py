"""Offline audit of DOI 10.1016/j.acepjo.2026.100543 (off-hours ED presentation, Mayo Clinic).

Reads the pinned copy via /inputs/manifest.json; regex anchors locate passages and every number is
parsed from the pinned text (none hardcoded). INPUTS_DIR/OUT_DIR env vars exist only for local tests.
"""
from __future__ import annotations

import datetime as dt
import json
import math
import os
import pathlib
import re


IN = pathlib.Path(os.environ.get("INPUTS_DIR", "/inputs"))
OUT = pathlib.Path(os.environ.get("OUT_DIR", "/out"))


def load_pinned_paper() -> tuple[dict, str]:
    manifest = json.loads((IN / "manifest.json").read_text(encoding="utf-8"))
    if not manifest:
        raise ValueError("Empty /inputs/manifest.json")
    item = next((m for m in manifest if str(m.get("canonicalId", "")).startswith(
        "https://westmarch.org/api/texts/")), manifest[0])
    p = pathlib.Path(item["path"]) if item.get("path") else IN / item["sha256"]
    return item, p.read_text(encoding="utf-8")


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
    if sum(len(b) for b in blocks) <= max_chars:
        indices, full = list(range(len(blocks))), True
    else:
        indices, full = sorted(selected), False
    passages, used = [], 0
    matched_set = {m["blockIndex"] for m in matches}
    for i in indices:
        blk = blocks[i]
        if used + len(blk) > max_chars and i not in matched_set:
            continue
        passages.append({"blockIndex": i, "text": blk})
        used += len(blk)
    return {"blockCount": len(blocks), "fullBodyIncluded": full, "matches": matches, "passages": passages}


QUOTES: list[str] = []


def grab(text: str, pat: str) -> re.Match:
    m = re.search(pat, text)
    if not m:
        raise ValueError(f"pattern not found: {pat[:80]!r}")
    QUOTES.append(m.group(0))  # the verbatim matched text (from the pinned file) becomes the cited quote
    return m


def num(s: str) -> float:
    return float(s.replace(",", ""))


CI = r"\(aOR, ([\d.]+); 95% CI, ([\d.]+)-([\d.]+)\)"


def ci_check(est, lo, hi):
    gm, z2 = math.sqrt(lo * hi), 2 * 1.959964
    se = (math.log(hi) - math.log(lo)) / z2
    se_rng = [max(0.0, math.log((hi - 0.005) / (lo + 0.005)) / z2), math.log((hi + 0.005) / (lo - 0.005)) / z2]
    return {"aOR": est, "ci": [lo, hi], "geomMid": round(gm, 4), "logSymmetric": abs(gm - est) <= 0.011,
            "se": round(se, 5), "seRoundingRange": [round(x, 5) for x in se_rng]}


def main() -> None:
    lock, t = load_pinned_paper()
    R = {}
    # ---------- passages / parsed numbers ----------
    m_abs_cov = grab(t, r"Multivariable models adjusted for ([^.]+)\.")
    m_cov = grab(t, r"Covariates were ([^.]+)\.")
    m_reg_adj = grab(t, r"retained in region-adjusted overall models")
    m_flow = grab(t, r"Of ([\d,]+) ED encounters, ([\d,]+) \(([\d.]+)%\) with missing or invalid ESI were excluded, "
                     r"leaving ([\d,]+) encounters; (\d+) encounters")
    m_excl = grab(t, r"LWBS/AMA ([\d.]+)% vs ([\d.]+)%; admission ([\d.]+)% vs ([\d.]+)%")
    m_cat = grab(t, r"Weekday daytime accounted for ([\d,]+) encounters \(([\d.]+)%\), weeknight ([\d,]+) \(([\d.]+)%\), "
                    r"weekend ([\d,]+) \(([\d.]+)%\), and holiday ([\d,]+) \(([\d.]+)%\)")
    m_reg = grab(t, r"Midwest \(([\d.]+)%\), Arizona \(([\d.]+)%\), and Florida \(([\d.]+)%\)")
    m_age = grab(t, r"overall mean age was ([\d.]+) years \(SD ([\d.]+)\)[^;]*; by time category, the mean age ranged "
                    r"from ([\d.]+) years \(weeknight\) to ([\d.]+) years \(weekday daytime\)")
    m_adm = grab(t, r"The overall admission rate was ([\d.]+)%\. After adjustment, weeknight presentation was associated "
                    r"with marginally higher admission \(adjusted odds ratio \[aOR\], ([\d.]+); 95% CI, ([\d.]+)-([\d.]+)\), "
                    r"and weekend " + CI + r" and holiday " + CI)
    m_mort = grab(t, r"Inpatient mortality was ([\d.]+)% overall; it was higher on weeknights " + CI + r" and holidays "
                     + CI + r", with no weekend difference " + CI)
    m_img = grab(t, r"Imaging was used in ([\d.]+)% of encounters")
    m_ret = grab(t, r"The 72-hour return rate was ([\d.]+)% overall and was higher during all off-hours periods "
                    r"\(weeknight aOR, ([\d.]+); 95% CI, ([\d.]+)-([\d.]+); weekend ([\d.]+); holiday ([\d.]+)\)")
    m_radm = grab(t, r"([\d.]+)% of returns resulted in admission")
    m_rrng = grab(t, r"admission-on-return did not differ by index time category \(([\d.]+)%-([\d.]+)%\)")
    m_rimg = grab(t, r"patients who returned were no less likely to have been imaged at the index visit than those who "
                     r"did not \(([\d.]+)% vs ([\d.]+)%\)")
    grab(t, r"These findings do not support a mechanism[^.]*\.")
    grab(t, r"return visits were not explained by index under-imaging")
    m_crse = grab(t, r"models were refit with cluster-robust standard errors by ED")
    m_cl = grab(t, r"Refitting the primary models with cluster-robust standard errors by ED widened CIs but did not change "
                   r"the direction or significance of the principal findings \( \): holiday inpatient mortality remained "
                   r"elevated " + CI + r", and all 72-hour return associations remained \(weeknight aOR, ([\d.]+); "
                   r"95% CI, ([\d.]+)-([\d.]+)\)")
    m_icc = grab(t, r"ICC by ED, ([\d.]+) for admission and ([\d.]+) for 72-hour return")
    m_per = grab(t, r"from January 1, (\d{4}) through December 31, (\d{4})")
    m_hol = grab(t, r"Federal holidays comprised ([^.]+)\.")

    # ---------- A. arithmetic ----------
    tot, exc, exc_pct, kept, n48 = (num(x) for x in m_flow.groups())
    cats = [num(m_cat.group(i)) for i in (1, 3, 5, 7)]
    pcts = [num(m_cat.group(i)) for i in (2, 4, 6, 8)]
    reg = [num(x) for x in m_reg.groups()]
    age_all, age_sd, age_min, age_max = (num(x) for x in m_age.groups())
    w = [c / kept for c in cats]
    rest = (age_all - w[0] * age_max - w[1] * age_min) / (w[2] + w[3])
    R["A_arithmetic"] = {
        "excludedPlusKeptEqualsTotal": tot - exc == kept, "excludedPctRecomputed": round(100 * exc / tot, 3),
        "excludedPctReported": exc_pct, "categorySum": sum(cats), "categorySumEqualsKept": sum(cats) == kept,
        "categoryPctRecomputed": [round(100 * c / kept, 2) for c in cats], "categoryPctReported": pcts,
        "categoryPctRoundingOK": all(abs(100 * c / kept - p) <= 0.051 for c, p in zip(cats, pcts)),
        "regionPctSum": round(sum(reg), 2),
        "ageImpliedMeanWeekendHolidayPooled": round(rest, 2), "ageFeasible": age_min <= rest <= age_max,
        "excludedVsIncludedAdmissionPct": [num(m_excl.group(3)), num(m_excl.group(4))],
    }

    # ---------- B. CI internal consistency ----------
    adm_rate = num(m_adm.group(1)) / 100
    g = [num(x) for x in m_adm.groups()[1:]]
    adm = {"weeknight": ci_check(*g[0:3]), "weekend": ci_check(*g[3:6]), "holiday": ci_check(*g[6:9])}
    mort_rate = num(m_mort.group(1)) / 100
    g = [num(x) for x in m_mort.groups()[1:]]
    mort = {"weeknight": ci_check(*g[0:3]), "holiday": ci_check(*g[3:6]), "weekend": ci_check(*g[6:9])}
    ret_rate = num(m_ret.group(1)) / 100
    ret_wn = ci_check(*[num(m_ret.group(i)) for i in (2, 3, 4)])
    cl = [num(x) for x in m_cl.groups()]
    cl_mort, cl_ret = ci_check(*cl[0:3]), ci_check(*cl[3:6])
    # crude Wald SE if every category had the overall event rate (rough plausibility only)
    n_d, n_n, n_w, n_h = cats

    def crude_se(n1, n0, p):
        return math.sqrt(1 / (n1 * p) + 1 / (n1 * (1 - p)) + 1 / (n0 * p) + 1 / (n0 * (1 - p)))

    def ratio(c, n, p):  # implied-SE / crude-SE, as a range over 2-decimal rounding of the CI bounds
        return [round(x / crude_se(n, n_d, p), 2) for x in c["seRoundingRange"]]

    grp = (("weeknight", n_n), ("weekend", n_w), ("holiday", n_h))
    se_ratio = {"mortality": {k: ratio(mort[k], n, mort_rate) for k, n in grp},
                "admission": {k: ratio(adm[k], n, adm_rate) for k, n in grp},
                "return72h_weeknight": ratio(ret_wn, n_n, ret_rate)}
    R["B_confidence_intervals"] = {"admission": adm, "mortality": mort, "return72h_weeknight": ret_wn,
                                   "impliedSE_over_crudeSE": se_ratio,
                                   "allSymmetric": all(v["logSymmetric"] for v in
                                                       [*adm.values(), *mort.values(), ret_wn, cl_mort, cl_ret])}

    # ---------- C. cluster-robust refit moves a point estimate ----------
    hol_mort = mort["holiday"]["aOR"]
    dlog = math.log(hol_mort) - math.log(cl_mort["aOR"])
    dlog_min = math.log(hol_mort - 0.005) - math.log(cl_mort["aOR"] + 0.005)
    d_h = mort_rate * n_h
    exp_hol_deaths_in_excluded = n48 * (n_h / kept) * mort_rate
    R["C_cluster_robust_point_shift"] = {
        "holidayMortality_main_vs_clusterRobust": [[hol_mort, mort["holiday"]["ci"]], [cl_mort["aOR"], cl_mort["ci"]]],
        "weeknightReturn_main_vs_clusterRobust": [[ret_wn["aOR"], ret_wn["ci"]], [cl_ret["aOR"], cl_ret["ci"]]],
        "deltaLogOR": round(dlog, 4), "deltaLogOR_minUnderRounding": round(dlog_min, 4),
        "approxHolidayDeaths": round(d_h), "encountersDroppedFromClusterModels": n48,
        "holidayDeathsAmongDroppedNeeded_min": round(dlog_min * d_h, 1),
        "holidayDeathsAmongDroppedExpected": round(exp_hol_deaths_in_excluded, 4),
        "seInflation_mortality": round(cl_mort["se"] / mort["holiday"]["se"], 2),
        "seInflation_return": round(cl_ret["se"] / ret_wn["se"], 2),
        "iccAdmission_iccReturn": [num(m_icc.group(1)), num(m_icc.group(2))],
        "note": "Sandwich (cluster-robust) SEs leave logistic coefficients unchanged; a 1.17->1.15 shift implies a "
                "different estimator/sample than described.",
    }

    # ---------- D. returners' index imaging: direction, precision, sensitivity ----------
    p_ret, p_non = num(m_rimg.group(1)) / 100, num(m_rimg.group(2)) / 100
    lwbs = num(m_excl.group(2)) / 100
    n_dis = kept * (1 - adm_rate - lwbs)
    out = {"returnersImagedPct": round(p_ret * 100, 2), "nonReturnersImagedPct": round(p_non * 100, 2),
           "gapPctPoints": round(100 * (p_non - p_ret), 2), "returnersImagedLess": p_ret < p_non}
    zs = {}
    for lab, n_r in (("returners=rate*discharged", ret_rate * n_dis), ("returners=rate*all", ret_rate * kept)):
        n_0 = n_dis - n_r if lab.endswith("discharged") else kept - n_r
        se = math.sqrt(p_ret * (1 - p_ret) / n_r + p_non * (1 - p_non) / n_0)
        z = (p_non - p_ret) / se
        zs[lab] = {"nReturners": round(n_r), "z": round(z, 2), "twoSidedP": float(f"{math.erfc(z / math.sqrt(2)):.2e}"),
                   "gap95CI_pp": [round(100 * (p_non - p_ret - 1.96 * se), 2), round(100 * (p_non - p_ret + 1.96 * se), 2)]}
    pbar = (p_ret + p_non) / 2
    out["precision"] = zs
    out["minReturnersForZ1.96"] = round(pbar * (1 - pbar) * (1.96 / (p_non - p_ret)) ** 2)
    # simple mediation model: excess off-hours returns (OR~RR) and fraction m of them arising from un-imaged patients
    s = [c / kept for c in cats]
    rr = [1.0, num(m_ret.group(2)), num(m_ret.group(5)), num(m_ret.group(6))]
    r0 = ret_rate / sum(si * ri for si, ri in zip(s, rr))
    f_excess = r0 * sum(si * (ri - 1) for si, ri in zip(s, rr)) / ret_rate
    m_obs = (1 - p_ret / p_non) / f_excess
    lo_gap, hi_gap = (x / 100 for x in zs["returners=rate*discharged"]["gap95CI_pp"])
    out["mediationModel"] = {
        "fractionOfReturnsThatAreOffHoursExcess": round(f_excess, 4),
        "gapExpectedIfAllExcessFromUnimaged_pp": round(100 * p_non * f_excess, 2),
        "mediatedFractionImpliedByObservedGap": round(m_obs, 3),
        "mediatedFraction95range": [round(lo_gap / p_non / f_excess, 3), round(hi_gap / p_non / f_excess, 3)],
        "assumptions": "no confounding of imaging-return link; OR~RR; category shares of all encounters used for discharged",
    }
    a_lo, a_hi, a_all = num(m_rrng.group(1)), num(m_rrng.group(2)), num(m_radm.group(1))
    out["returnWithAdmissionWeeknightRatioRange"] = [round(rr[1] * a_lo / a_hi, 3), round(rr[1] * a_hi / a_lo, 3)]
    out["overallAdmissionOnReturnPct"] = a_all
    out["imagingOverallPct"] = num(m_img.group(1))
    R["D_return_imaging_inference"] = out

    # ---------- E. definitions / reporting ----------
    y0, y1 = int(m_per.group(1)), int(m_per.group(2))
    listed = [h.strip() for h in re.split(r",\s*(?:and\s+)?", m_hol.group(1)) if h.strip()]

    def nth(y, mo, wd, n):
        d = dt.date(y, mo, 1)
        while d.weekday() != wd:
            d += dt.timedelta(1)
        return d + dt.timedelta(7 * (n - 1))

    def last_mon(y, mo):
        d = dt.date(y, mo + 1, 1) - dt.timedelta(1)
        while d.weekday() != 0:
            d -= dt.timedelta(1)
        return d

    H = set()
    for y in range(y0, y1 + 1):
        H |= {dt.date(y, 1, 1), nth(y, 1, 0, 3), nth(y, 2, 0, 3), last_mon(y, 5), dt.date(y, 7, 4), nth(y, 9, 0, 1),
              nth(y, 10, 0, 2), dt.date(y, 11, 11), nth(y, 11, 3, 4), dt.date(y, 12, 25)}
    wk = we = 0
    d = dt.date(y0, 1, 1)
    while d <= dt.date(y1, 12, 31):
        if d not in H:
            wk, we = (wk + 1, we) if d.weekday() < 5 else (wk, we + 1)
        d += dt.timedelta(1)
    R["E_definitions_reporting"] = {
        "abstractAdjustmentSet": m_abs_cov.group(1), "methodsCovariates": m_cov.group(1),
        "siteVsSiteRegionMismatch": (" site," in m_abs_cov.group(1)) and ("site region" in m_cov.group(1)),
        "regionAdjustedStatementPresent": bool(m_reg_adj), "clusterMethodSentence": m_crse.group(0),
        "holidaysListedCount": len(listed), "juneteenthMentioned": "Juneteenth" in t,
        "juneteenthFederalYearsInPeriod": len([y for y in range(max(y0, 2021), y1 + 1)]),
        "calendarDays_weekday_weekend_holiday": [wk, we, len(H)],
        "encountersPerDay": {"weekdayAll": round((n_d + n_n) / wk), "weekend": round(n_w / we),
                             "holiday": round(n_h / len(H))},
    }
    R["summary"] = {
        "arithmeticAndCIsConsistent": R["A_arithmetic"]["categorySumEqualsKept"]
        and R["A_arithmetic"]["excludedPlusKeptEqualsTotal"] and R["B_confidence_intervals"]["allSymmetric"],
        "finding1_returnImagingDirectionMisstated": out["returnersImagedLess"],
        "finding2_clusterRobustRefitChangesPointEstimate": cl_mort["aOR"] != hol_mort,
        "minor_siteVsSiteRegion": R["E_definitions_reporting"]["siteVsSiteRegionMismatch"],
        "minor_juneteenthOmitted": not R["E_definitions_reporting"]["juneteenthMentioned"],
    }
    result = {"source": {"canonicalId": lock.get("canonicalId"), "sha256": lock.get("sha256")},
              "checks": R, "evidence": extract_passages(t, QUOTES)}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "result.json").write_text(json.dumps(result, indent=1, ensure_ascii=False) + "\n")


if __name__ == "__main__":
    main()

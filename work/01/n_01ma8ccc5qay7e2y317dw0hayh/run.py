"""Offline audit of 10.1016/j.ajpc.2026.101718 (Bittner et al., sex-specific BMI/cytokine/CCTA letter).

Reads the pinned reading copy via /inputs/manifest.json, extracts cited passages (+/-1 paragraph),
parses every number from the text/table (nothing hardcoded), recomputes statistics, writes /out/result.json.
"""
from __future__ import annotations

import json
import math
import pathlib
import re

import numpy as np
from scipy import stats

IN, OUT = pathlib.Path("/inputs"), pathlib.Path("/out")


def load_pinned_paper() -> tuple[dict, str]:
    manifest = json.loads((IN / "manifest.json").read_text(encoding="utf-8"))
    items = manifest if isinstance(manifest, list) else manifest.get("inputs", [])
    if not items:
        raise ValueError("Empty /inputs/manifest.json")
    pick = next((i for i in items if str(i.get("canonicalId", "")).startswith("https://westmarch.org/api/texts/")), items[0])
    p = pathlib.Path(pick["path"]) if pick.get("path") and pathlib.Path(pick["path"]).exists() else IN / pick["sha256"]
    return pick, p.read_text(encoding="utf-8")


def body_blocks(text: str) -> list[str]:
    pos = text.find("\nSections SHA-256 ")
    body = text[text.find("\n", pos + 1) + 1:] if pos != -1 and text.find("\n", pos + 1) != -1 else text
    return [b.strip() for b in body.split("\n\n") if b.strip()]


def extract_passages(text: str, quotes: list[str], *, radius: int = 1, max_chars: int = 18_000) -> dict:
    blocks = body_blocks(text)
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
        selected.update(range(max(0, idx - radius), min(len(blocks), idx + radius + 1)))
    full = sum(len(b) for b in blocks) <= max_chars
    indices = list(range(len(blocks))) if full else sorted(selected)
    passages, used, matched = [], 0, {m["blockIndex"] for m in matches}
    for i in indices:
        if used + len(blocks[i]) > max_chars and i not in matched:
            continue
        passages.append({"blockIndex": i, "text": blocks[i]})
        used += len(blocks[i])
    return {"blockCount": len(blocks), "fullBodyIncluded": full, "matches": matches, "passages": passages}


QUOTES = [
    "To account for multiple testing, Bonferroni correction was included.",
    "Out of 301 patients, 94 (31%) were female and 207 (69%) were male.",
    "In women, BMI positively correlated only with hyperlipidemia",
    "Across BMI tertiles, the prevalence of diabetes, hypertension and number of CVRF increased (p < 0.01).",
    "In men, BMI positively correlated with hypertension (0.170; p = 0.02), diabetes (0.134; p = 0.05)",
    "BMI in women positively correlated with vulnerable plaque volume",
    "BMI in women positively correlated only with IL-1a (0.314; p < 0.01)",
    "IL-1a (−0.190; p > 0.01)",
    "In univariate analysis, only IL-6 showed a significant inverse association to BMI",
    "a trend to higher vulnerable plaque volume were observed only in women",
    "Tables A and B (Results)",
]

NUM = lambda s: float(s.replace(",", ".").replace("−", "-"))
R = lambda x, k=4: None if x is None else round(float(x), k)


# ---------------------------------------------------------------- table parsing
def parse_table(tbl: str) -> dict:
    rows = [[f.strip() for f in r.strip().rstrip(";").split("|")] for r in re.split(r"\[Row \d+\]", tbl)[1:]]
    mi = next(i for i, r in enumerate(rows) if r[0] == "MALE")
    out = {}
    for sex, part in (("F", rows[:mi]), ("M", rows[mi:])):
        n = [int(x) for x in re.findall(r"n = (\d+)", " | ".join(part[0] if sex == "M" else next(r for r in part if r[0] == "FEMALE")))]
        cnt_re, ms_re = re.compile(r"^(\d+) \((\d+)%\)$"), re.compile(r"^(\d+[.,]?\d*)\s*\(±(\d+[.,]?\d*)\)$")
        parsed = []
        for r in part:
            cnts = [cnt_re.match(f) for f in r if cnt_re.match(f)]
            ms = [ms_re.match(f) for f in r if ms_re.match(f)]
            lab = " ".join(f for f in r if f and not cnt_re.match(f) and not ms_re.match(f) and not re.match(r"^[<>]?\s?\d*\.\d+", f))
            tail = r[-1] if r[-1] else (r[-2] if len(r) > 1 else "")
            pm = re.match(r"^([<>]?)\s?(\d*\.\d+)", tail)
            parsed.append({"label": lab, "counts": [int(c.group(1)) for c in cnts], "pcts": [int(c.group(2)) for c in cnts],
                           "ms": [(NUM(m.group(1)), NUM(m.group(2))) for m in ms],
                           "p": (pm.group(1) + pm.group(2)) if pm and (len(cnts) == 3 or len(ms) == 3 or "IL_" in lab or "MIP" in lab) else None})
        binary, i = [], 0
        while i < len(parsed):
            r = parsed[i]
            if len(r["counts"]) == 3:
                nxt = parsed[i + 1] if i + 1 < len(parsed) else None
                if r["p"] and nxt and len(nxt["counts"]) == 3 and not nxt["p"]:
                    binary.append({"label": (r["label"] + " -> " + nxt["label"]).strip(), "event": nxt["counts"], "pcts": nxt["pcts"],
                                   "other": r["counts"], "p": r["p"], "hrp": True})
                    i += 2
                    continue
                binary.append({"label": r["label"], "event": r["counts"], "pcts": r["pcts"],
                               "other": [a - b for a, b in zip(n, r["counts"])], "p": r["p"], "hrp": False})
            i += 1
        out[sex] = {"n": n, "rows": parsed, "binary": binary}
    return out


def chi2_tests(ev, other):
    t = np.array([ev, other], float)
    c, p, _, e = stats.chi2_contingency(t, correction=False)
    n = t.sum(0)
    sc, y = np.repeat([1, 2, 3], n.astype(int)), np.concatenate([np.r_[np.ones(a), np.zeros(b)] for a, b in zip(ev, other)])
    r = np.corrcoef(sc, y)[0, 1]
    return {"chi2": R(c, 3), "p_pearson": R(p), "p_linear_by_linear": R(stats.chi2.sf((n.sum() - 1) * r * r, 1)), "min_expected": R(e.min(), 2)}


def spearman_p(r, n):
    t = r * math.sqrt((n - 2) / (1 - r * r))
    return 2 * stats.t.sf(abs(t), n - 2)


def or_from_2x2(a, b, c, d):
    o, se = a * d / (b * c), math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return o, o * math.exp(-1.959964 * se), o * math.exp(1.959964 * se)


def logit(X, y):
    b = np.zeros(X.shape[1])
    for _ in range(60):
        p = 1 / (1 + np.exp(-X @ b))
        H = X.T @ (X * (p * (1 - p))[:, None])
        b = b + np.linalg.solve(H, X.T @ (y - p))
    p = 1 / (1 + np.exp(-X @ b))
    return b, float(np.sum(y * np.log(p) + (1 - y) * np.log(1 - p)))


def main() -> None:
    lock, text = load_pinned_paper()
    evidence = extract_passages(text, QUOTES)
    blocks = body_blocks(text)
    blk = lambda q: next(b for b in blocks if q in b)
    T = parse_table(blk("Tables A and B (Results)"))
    nF, nM = sum(T["F"]["n"]), sum(T["M"]["n"])
    checks: dict = {}

    # 1. sample sizes
    s = re.search(r"Out of (\d+) patients, (\d+) \((\d+)%\) were female and (\d+) \((\d+)%\) were male", text)
    tot, f, fp, m, mp = map(int, s.groups())
    checks["sample_sizes"] = {"total": tot, "female": f, "male": m, "female_tertiles": T["F"]["n"], "male_tertiles": T["M"]["n"],
                              "tertiles_sum_ok": nF == f and nM == m and f + m == tot,
                              "pct_ok": round(100 * f / tot) == fp and round(100 * m / tot) == mp}

    # 2. every 2x3 categorical row: percentages + Pearson chi2 vs table p
    cat = []
    for sex in "FM":
        for b in T[sex]["binary"]:
            pc = [100 * e / n for e, n in zip(b["event"], T[sex]["n"])]
            t = chi2_tests(b["event"], b["other"])
            rep = b["p"]
            cat.append({"sex": sex, "row": b["label"], "events": b["event"], "pct_calc": [R(x, 1) for x in pc],
                        "pct_ok": all(abs(x - r) <= 0.5001 for x, r in zip(pc, b["pcts"])), "p_table": rep, **t,
                        "p_matches_2dp": rep is not None and abs(t["p_pearson"] - float(rep.lstrip("<>"))) <= 0.0051})
    cat_out = [[c["sex"], c["row"], c["events"], c["pct_ok"], c["p_table"], c["p_pearson"], c["p_linear_by_linear"]] for c in cat]
    checks["categorical_rows"] = {"n_rows": len(cat), "n_p_match": sum(c["p_matches_2dp"] for c in cat),
                                  "n_pct_ok": sum(c["pct_ok"] for c in cat),
                                  "cols": ["sex", "row", "events_by_tertile", "pct_ok", "p_table", "p_pearson_chi2", "p_trend"], "rows": cat_out}

    # 3. mean number of CVRF / HRP features vs sums of the component prevalences
    ident = {}
    for sex in "FM":
        rows, n = T[sex]["rows"], T[sex]["n"]
        i0 = next(i for i, r in enumerate(rows) if r["label"].startswith("Cardiovascular riskfactors"))
        i1 = next(i for i, r in enumerate(rows) if r["label"].startswith("Number of CVRF"))
        cv = [r["counts"] for r in rows[i0 + 1:i1] if len(r["counts"]) == 3]
        hrp = [b["event"] for b in T[sex]["binary"] if b["hrp"]]
        hr_row = next(r for r in rows if r["label"].startswith("Number of HRP"))
        ident[sex] = {"nCVRF_reported": [x[0] for x in rows[i1]["ms"]], "nCVRF_from_counts": [R(sum(c[k] for c in cv) / n[k], 3) for k in range(3)],
                      "HRP_reported": [x[0] for x in hr_row["ms"]], "HRP_from_counts": [R(sum(c[k] for c in hrp) / n[k], 3) for k in range(3)]}
    checks["mean_identities"] = ident

    # 4. Spearman rho -> p (t-approximation, n = sex total; n can only be <= this)
    sp = []
    for b in blocks:
        if not re.search(r"BMI (in (?:wo)?men )?(positively|inversely) correlated", b):
            continue
        sex = "F" if re.search(r"\bwomen\b", b) else "M"
        n = nF if sex == "F" else nM
        for mt in re.finditer(r"\(([−-]?0\.\d+); p ([<>=]) (0?\.\d+)\)", b):
            r, op, thr = NUM(mt.group(1)), mt.group(2), float(mt.group(3))
            p = spearman_p(r, n)
            lo, hi = spearman_p(abs(r) + 0.0005, n), spearman_p(abs(r) - 0.0005, n)
            ok = (p < thr) if op == "<" else (p > thr) if op == ">" else (lo <= thr + 0.005 and hi >= thr - 0.005)
            sp.append({"sex": sex, "term": re.split(r",| with | and ", b[max(0, mt.start() - 40):mt.start()])[-1].strip(), "rho": r, "reported": f"p {op} {thr}",
                       "p_calc": R(p), "consistent": bool(ok), "nominal_p_lt_0.05": bool(p < 0.05)})
    checks["spearman"] = {"rows": sp, "inconsistent": [x for x in sp if not x["consistent"]],
                          "reported_as_correlated_but_p_ge_0.05": [x for x in sp if not x["nominal_p_lt_0.05"]],
                          "rho_needed_for_p_lt_0.05": {"F": R(stats.t.ppf(.975, nF - 2) / math.sqrt(nF - 2 + stats.t.ppf(.975, nF - 2) ** 2)),
                                                       "M": R(stats.t.ppf(.975, nM - 2) / math.sqrt(nM - 2 + stats.t.ppf(.975, nM - 2) ** 2))}}

    # 5. Men's tertile sentence vs table / recomputed chi2
    s = re.search(r"Across BMI tertiles, the prevalence of ([^()]+?) increased \(p < (0\.\d+)\)", text)
    claim_thr = float(s.group(2))
    rows = {c["row"]: c for c in cat if c["sex"] == "M"}
    dm, htn = rows["Diabetes mellitus"], rows["Hypertension"]
    ncv = next(r for r in T["M"]["rows"] if r["label"].startswith("Number of CVRF"))
    checks["men_tertile_claim"] = {"text_items": s.group(1), "text_threshold": f"p < {claim_thr}",
                                   "diabetes": {"pct": dm["pct_calc"], "p_table": dm["p_table"], "p_chi2": dm["p_pearson"], "p_trend": dm["p_linear_by_linear"]},
                                   "hypertension": {"pct": htn["pct_calc"], "p_table": htn["p_table"], "p_chi2": htn["p_pearson"], "p_trend": htn["p_linear_by_linear"]},
                                   "nCVRF_p_table": ncv["p"],
                                   "diabetes_monotonic": dm["pct_calc"][0] <= dm["pct_calc"][1] <= dm["pct_calc"][2],
                                   "text_contradicts_table": min(dm["p_pearson"], dm["p_linear_by_linear"]) >= claim_thr and min(htn["p_pearson"], htn["p_linear_by_linear"]) >= claim_thr}

    # 6. OR / 95% CI / p internal consistency (Wald on log scale)
    ors = []
    for b in blocks:
        if not re.search(r"\bOR \d", b):
            continue
        sex, prev = ("F" if re.search(r"\bwomen\b", b) else "M"), 0
        for mt in re.finditer(r"OR (\d+\.\d+);? \(?95%CI:? (\d+\.\d+)–(\d+\.\d+); p = (0?\.\d+)", b):
            seg = b[prev:mt.start()].lower()
            kws = ["hyperlipidemia", "hypertension", "10.6mm", "vulnerable plaque volume", "hrp", "il-1a", "il-6"]
            kw = max(kws, key=lambda k: seg.rfind(k))
            prev = mt.end()
            o, l, u, p = map(float, mt.groups())
            se = (math.log(u) - math.log(l)) / (2 * 1.959964)
            pz = 2 * stats.norm.sf(abs(math.log(o)) / se)
            ors.append({"sex": sex, "term": kw, "OR": o, "CI": [l, u], "p_reported": p, "p_from_CI": R(pz),
                        "geo_mid_CI": R(math.sqrt(l * u), 3), "consistent": abs(pz - p) <= 0.0035 and abs(math.sqrt(l * u) - o) <= 0.012})
    checks["odds_ratios"] = {"n": len(ors), "n_consistent": sum(x["consistent"] for x in ors), "rows": ors}

    # 7. Reconstruct women's univariate ORs: is there ONE binary BMI split reproducing all ORs whose
    #    event totals are fixed by Table A (hyperlipidemia, hypertension, VP>=10.6)?
    fb = {c["row"]: sum(c["events"]) for c in cat if c["sex"] == "F"}
    tgt = {"hyperlipidemia": fb["Hyperlipidemia"], "hypertension": fb["Hypertension"],
           "10.6mm": next(v for k, v in fb.items() if "10.6" in k)}
    fors: dict = {}
    for x in ors:
        if x["sex"] == "F":
            fors.setdefault(x["term"], x)  # first = univariate

    def fits(o, l, u, a, b, c, d):
        if min(a, b, c, d) <= 0:
            return False
        O, L, U = or_from_2x2(a, b, c, d)
        return abs(O - o) < 0.0051 and abs(L - l) < 0.0101 and abs(U - u) < 0.0101

    splits = []
    for nh in range(5, nF - 4):
        sol = {}
        for k, tot_ev in tgt.items():
            x = fors[k]
            hit = [a for a in range(1, nh) if fits(x["OR"], *x["CI"], a, nh - a, tot_ev - a, nF - nh - tot_ev + a)]
            if not hit:
                break
            sol[k] = {"events_in_high_BMI": hit, "event_total": tot_ev}
        else:
            splits.append({"n_high_BMI": nh, "n_low_BMI": nF - nh, "tables": sol})
    other = {}
    for k in ("vulnerable plaque volume", "hrp", "il-1a"):
        x = fors.get(k)
        if x and len(splits) == 1:
            nh = splits[0]["n_high_BMI"]
            other[k] = [{"positive_total": t, "in_high_BMI": a} for t in range(2, nF - 1) for a in range(1, nh)
                        if fits(x["OR"], *x["CI"], a, nh - a, t - a, nF - nh - t + a)]
    checks["women_OR_reconstruction"] = {"targets_event_totals": tgt, "consistent_splits": splits, "other_women_ORs_given_split": other}

    # 7b. ">=1 HRP feature (56% to 77%)": bounds vs component rows + implied medium tertile from HRP OR total
    hm = re.search(r"prevalence of ≥1 HRP feature \((\d+)% to (\d+)%\)", text)
    nW, hrpF = T["F"]["n"], [b["event"] for b in T["F"]["binary"] if b["hrp"]]
    lo_c, hi_c = round(int(hm.group(1)) / 100 * nW[0]), round(int(hm.group(2)) / 100 * nW[2])
    hrp_tot = [o["positive_total"] for o in other.get("hrp", [])]
    mid_c = [t - lo_c - hi_c for t in hrp_tot]
    within = lambda j, c: max(e[j] for e in hrpF) <= c <= min(nW[j], sum(e[j] for e in hrpF))
    checks["hrp_ge1_consistency"] = {"low_high_counts": [lo_c, hi_c], "bounds_ok_low_high": within(0, lo_c) and within(2, hi_c),
                                     "implied_medium_from_OR_total": [(c, R(100 * c / nW[1], 1), within(1, c)) for c in mid_c]}
    # 7c. VP median/IQR vs % >= 10.6 mm3 (quantile ordering must agree, ties aside)
    tb, vq = blk("Tables A and B (Results)"), []
    for sex, mt in zip("FM", re.finditer(r"Vulnerable plaque volume \| mm³ \| (\d+) \((\d+); (\d+)\) \| (\d+) \((\d+); (\d+)\) \| (\d+) \((\d+); (\d+)\)", tb)):
        q = [list(map(int, mt.groups()[3 * j:3 * j + 3])) for j in range(3)]
        pc = next(x for x in T[sex]["binary"] if "10.6" in x["label"])["pcts"]
        ok = [(m <= 10.6 or p >= 50) and (m >= 10.6 or p <= 50) and (q1 <= 10.6 or p >= 75) and (q1 >= 10.6 or p <= 75)
              and (q3 <= 10.6 or p >= 25) and (q3 >= 10.6 or p <= 25) for (m, q1, q3), p in zip(q, pc)]
        vq.append({"sex": sex, "median_q1_q3": q, "pct_ge_10.6": pc, "consistent": ok})
    checks["vp_quantile_vs_threshold"] = vq
    # 8. Bonferroni: Methods say it was applied; count cytokines, test which associations survive
    cyto = re.search(r"concentrations \(pg/mL\) of (.+?) \[\d+\]", text).group(1)
    k = len([c for c in re.split(r",\s*(?:and\s+)?|\s+and\s+", cyto) if c.strip()])
    a_b = 0.05 / k
    men_cyto = [x for x in sp if x["sex"] == "M" and x["term"].startswith("IL")]
    wom_cyto = [x for x in sp if x["sex"] == "F" and x["term"].startswith("IL")]
    il6 = [x for x in ors if x["sex"] == "M" and x["term"] == "il-6"]
    il6_tab = next(r["p"] for r in T["M"]["rows"] if r["label"].startswith("IL_6"))
    checks["bonferroni"] = {"n_cytokines_listed": k, "alpha_bonf": R(a_b, 5), "alpha_bonf_both_sexes": R(0.05 / (2 * k), 5),
                            "men_cytokine_spearman": [(x["term"], x["p_calc"], x["p_calc"] < a_b) for x in men_cyto],
                            "women_cytokine_spearman": [(x["term"], x["p_calc"], x["p_calc"] < a_b, x["p_calc"] < 0.05 / (2 * k)) for x in wom_cyto],
                            "men_IL6_reported_ps": {"kruskal_wallis_table": il6_tab, "logistic": [x["p_reported"] for x in il6]},
                            "men_any_cytokine_survives": any(x["p_calc"] < a_b for x in men_cyto),
                            "P_ge1_false_positive_if_20_indep_null_tests": R(1 - 0.95 ** k, 3)}

    # 9. "Sex-specific" claims: formal sex comparisons the paper did not report
    rF = next(x for x in wom_cyto if x["term"].startswith("IL-1a"))["rho"]
    rM = next(x for x in men_cyto if x["term"].startswith("IL-1a"))["rho"]
    z = (math.atanh(rF) - math.atanh(rM)) / math.sqrt(1 / (nF - 3) + 1 / (nM - 3))
    inter = {}
    for lab in [c["row"] for c in cat if c["sex"] == "F"]:
        Fr = next(c for c in cat if c["sex"] == "F" and c["row"] == lab)
        Mr = next((c for c in cat if c["sex"] == "M" and c["row"] == lab), None)
        if not Mr or 0 in Fr["events"]:
            continue
        ys, ts, ss = [], [], []
        for sx, r, nn in (("F", Fr, T["F"]["n"]), ("M", Mr, T["M"]["n"])):
            for j, (e, n) in enumerate(zip(r["events"], nn)):
                ys += [1] * e + [0] * (n - e); ts += [j] * n; ss += [1 if sx == "F" else 0] * n
        y, t, s_ = map(np.array, (ys, ts, ss))
        X1 = np.c_[np.ones(len(y)), t, s_]
        _, l1 = logit(X1, y)
        b2, l2 = logit(np.c_[X1, t * s_], y)
        inter[lab] = {"interaction_logOR_per_tertile_F_minus_M": R(b2[3], 3), "LR_p": R(stats.chi2.sf(2 * (l2 - l1), 1))}
    vp_rho_F = next(x["rho"] for x in sp if x["sex"] == "F" and "plaque volume" in x["term"])
    rmax = checks["spearman"]["rho_needed_for_p_lt_0.05"]["M"]
    vp_range = [R(2 * stats.norm.sf(abs(math.atanh(vp_rho_F) - math.atanh(rm)) / math.sqrt(1 / (nF - 3) + 1 / (nM - 3)))) for rm in (rmax, 0.0, -rmax)]
    checks["sex_comparisons"] = {"IL1a_rho_F_vs_M_fisher_z": R(z, 2), "IL1a_p": float(f"{2 * stats.norm.sf(abs(z)):.2e}"),
                                 "tertile_x_sex_interaction_from_table": inter,
                                 "VP_volume_rho_F_vs_M_p_range_given_men_nonsig(|rho|<crit)": vp_range}

    findings = {
        "men_DM_HTN_tertile_text_says_p<0.01_but_table/recalc": [dm["p_table"], dm["p_pearson"], htn["p_table"], htn["p_pearson"]],
        "spearman_reporting_inconsistencies": [(x["sex"], x["term"], x["rho"], x["reported"], x["p_calc"]) for x in checks["spearman"]["inconsistent"]],
        "described_as_correlated_but_p_calc_ge_0.05": [(x["sex"], x["term"], x["rho"], x["p_calc"]) for x in checks["spearman"]["reported_as_correlated_but_p_ge_0.05"]],
        "men_cytokine_results_surviving_stated_bonferroni": [x[0] for x in checks["bonferroni"]["men_cytokine_spearman"] if x[2]],
        "VP>=10.6_sex_interaction_LR_p": next((v["LR_p"] for kk, v in inter.items() if "10.6" in kk), None),
        "table_chi2_reproduced": f'{checks["categorical_rows"]["n_p_match"]}/{len(cat)}',
        "OR_CI_p_consistent": f'{checks["odds_ratios"]["n_consistent"]}/{len(ors)}',
    }
    result = {"source": {"canonicalId": lock.get("canonicalId"), "sha256": lock.get("sha256")}, "findings": findings,
              "checks": checks, "evidence": evidence}
    d = lambda o: json.dumps(o, ensure_ascii=False, separators=(",", ":"))
    ev = dict(evidence, passages=None)
    txt = ("{\n" + f'"source":{d(result["source"])},\n"findings":{{\n' + ",\n".join(f"{d(k)}:{d(v)}" for k, v in findings.items()) + '\n},\n"checks":{\n'
           + ",\n".join(f"{d(k)}:{d(v)}" for k, v in checks.items()) + '\n},\n"evidence":{' + d(ev)[1:-1].replace('"passages":null', '"passages":[\n')
           + ",\n".join(d(x) for x in evidence["passages"]) + "\n]}\n}\n")
    assert json.loads(txt) == json.loads(d(result))
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "result.json").write_text(txt, encoding="utf-8")
    print(d(findings))


if __name__ == "__main__":
    main()

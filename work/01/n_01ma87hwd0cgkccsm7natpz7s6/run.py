"""Offline reproducible audit for DOI 10.1016/j.adro.2026.102211.

Loads the pinned Westmarch reading copy via /inputs/manifest.json, extracts verbatim
cited passages plus immediate neighboring paragraphs, parses every table and text
quantity directly from the pinned input, checks arithmetic, cross-section consistency,
DVH inequalities, and dosimetric geometry, and writes /out/result.json.
"""
from __future__ import annotations

from decimal import Decimal, ROUND_HALF_UP
import json
import math
import os
import pathlib
import re

INPUTS_DIR = pathlib.Path(os.environ.get("INPUTS_DIR", "/inputs"))
OUT_DIR = pathlib.Path(os.environ.get("OUT_DIR", "/out"))


def load_pinned_paper() -> tuple[dict, str]:
    manifest = json.loads((INPUTS_DIR / "manifest.json").read_text(encoding="utf-8"))
    if not manifest:
        raise ValueError("Empty /inputs/manifest.json")
    item = next(
        (e for e in manifest if e.get("archiveId") == "https"
         and str(e.get("canonicalId", "")).startswith("https://westmarch.org/api/texts/")),
        manifest[0],
    )
    path = pathlib.Path(item["path"]) if "path" in item else INPUTS_DIR / item["sha256"]
    return item, path.read_text(encoding="utf-8")


def split_blocks(text: str) -> list[str]:
    marker = "\nSections SHA-256 "
    pos = text.find(marker)
    body = text[text.find("\n", pos + 1) + 1 :] if pos != -1 and text.find("\n", pos + 1) != -1 else text
    blocks = [b.strip() for b in body.split("\n\n") if b.strip()]
    if not blocks:
        raise ValueError("Pinned text contains no body blocks")
    return blocks


def extract_passages(text: str, quotes: list[str], *, radius: int = 1, max_chars: int = 16_000) -> dict:
    blocks = split_blocks(text)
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
    matched_set = {m["blockIndex"] for m in matches}
    passages, used = [], 0
    for i in indices:
        blk = blocks[i]
        if used + len(blk) > max_chars and i not in matched_set:
            continue
        passages.append({"blockIndex": i, "text": blk})
        used += len(blk)
    return {"blockCount": len(blocks), "fullBodyIncluded": full, "matches": matches, "passages": passages}


def r1(x: float) -> float:
    return float(Decimal(f"{x:.10f}").quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))


def find(pattern: str, text: str, label: str) -> re.Match[str]:
    m = re.search(pattern, text, flags=re.S)
    if not m:
        raise ValueError(f"Failed to parse {label}")
    return m


def table_rows(blocks: list[str], prefix: str) -> list[list[str]]:
    tbl = next((b for b in blocks if b.startswith(prefix)), None)
    if tbl is None:
        raise ValueError(f"Missing table {prefix!r}")
    body = tbl.split("—", 1)[1].split("Footnotes:", 1)[0]
    rows = [
        [c.strip() for c in re.sub(r"^\s*\[Row \d+\]\s*", "", raw.strip()).split("|")]
        for raw in body.split(";") if raw.strip()
    ]
    if len(rows) < 2:
        raise ValueError(f"Malformed table {prefix!r}")
    return rows[1:]


def audit(text: str) -> dict:
    blocks = split_blocks(text)
    body = "\n\n".join(blocks)

    # 1. Hydrogel mix
    inj_ml = float(find(r"A total of (\d+(?:\.\d+)?) mL of hydrogel was injected", body, "injected mL").group(1))
    m_mix = find(r"(\d+(?:\.\d+)?) mL of Gastrografin .*? mixed with (\d+(?:\.\d+)?) mL of hydrogel solution", body, "mix")
    gastro_ml, gel_ml = float(m_mix.group(1)), float(m_mix.group(2))
    hydrogel = {
        "injectedMl": inj_ml, "gastrografinMl": gastro_ml, "hydrogelMl": gel_ml,
        "sumMl": round(gastro_ml + gel_ml, 4),
        "exactSum": math.isclose(gastro_ml + gel_ml, inj_ml, abs_tol=1e-9),
    }

    # 2. Table 1 demographics & BMIs
    cadavers = []
    for name, site, sex, age_s, h_s, w_s, cause in table_rows(blocks, "Table 1 ("):
        h, w = float(h_s), float(w_s)
        cadavers.append({
            "cadaver": name, "site": site, "sex": sex, "ageY": int(age_s),
            "heightCm": h, "weightKg": w, "bmi": round(w / ((h / 100.0) ** 2), 2), "cause": cause,
        })
    t1 = {
        "n": len(cadavers), "allMale": all(c["sex"].lower() == "male" for c in cadavers),
        "meanAgeY": round(sum(c["ageY"] for c in cadavers) / len(cadavers), 2),
        "meanBmi": round(sum(c["bmi"] for c in cadavers) / len(cadavers), 2),
        "cadavers": cadavers,
    }

    # 3. Table 2 spacer stability & geometry
    loc, base, t2_rows, sep_by_site, nm_rows = "", {}, [], {}, 0
    r_inj_cm = (3.0 * inj_ml / (4.0 * math.pi)) ** (1.0 / 3.0)
    for cells in table_rows(blocks, "Table 2 ("):
        if len(cells) == 5:
            loc, t_lbl, v_s, d_s, r_s = cells
        elif len(cells) == 4:
            t_lbl, v_s, d_s, r_s = cells
        else:
            raise ValueError(f"Unexpected Table 2 row: {cells}")
        if v_s == "NM":
            nm_rows += 1
            continue
        v, d, rep = float(v_s), float(d_s), float(r_s)
        sep_by_site.setdefault(loc, []).append(d)
        if t_lbl.lower().startswith("immediately"):
            base[loc] = v
        v0 = base[loc]
        calc = 100.0 * v / v0
        dr_mm = 10.0 * (((3.0 * v / (4.0 * math.pi)) ** (1.0 / 3.0)) - r_inj_cm)
        t2_rows.append({
            "site": loc, "time": t_lbl, "volCm3": v, "sepCm": d, "repRetPct": rep,
            "calcRetPct": round(calc, 3), "exact": r1(calc) == rep,
            "roundIntervalPct": [round(100.0 * (v - 0.05) / (v0 + 0.05), 2),
                                 round(100.0 * (v + 0.05) / (v0 - 0.05), 2)],
            "vsInjPct": round(100.0 * v / inj_ml, 1), "equivSphereDeltaRMm": round(dr_mm, 2),
        })
    body_ret = float(find(r"(\d+(?:\.\d+)?)% volume retention rate at 1 month", body, "1-mo retention").group(1))
    peri_1mo = next(r for r in t2_rows if "Perirenal" in r["site"] and "1 mo" in r["time"])
    peri_sep = next(v for k, v in sep_by_site.items() if "Perirenal" in k)
    ilia_sep = next(v for k, v in sep_by_site.items() if "Iliacus" in k)
    t2 = {
        "measurableRows": len(t2_rows), "nmRows": nm_rows,
        "allRetentionExact": all(r["exact"] for r in t2_rows),
        "body1MoRetentionMatch": body_ret == peri_1mo["repRetPct"],
        "perirenalSepCm": peri_sep, "iliacusSepCm": ilia_sep,
        "iliacusSepGePerirenalAll": all(a >= b for a, b in zip(ilia_sep, peri_sep)),
        "rows": t2_rows,
    }

    # 4. Table 3 dosimetry, cross-checks & DVH/physics
    ctv_d = float(find(r"diameter of (\d+(?:\.\d+)?) cm", body, "CTV diameter").group(1))
    grid_mm = float(find(r"dose grid resolution of (\d+(?:\.\d+)?) mm", body, "dose grid").group(1))
    rx = float(find(r"single fraction of (\d+(?:\.\d+)?) Gy", body, "Rx Gy").group(1))
    margin_mm = float(find(r"adding a (\d+(?:\.\d+)?)-mm isotropic margin", body, "PTV margin").group(1))

    struct, oars, targets = "", [], []
    for cells in table_rows(blocks, "Table 3 ("):
        if cells[0]:
            struct = cells[0]
        param, pre, post = cells[1], float(cells[2]), float(cells[3])
        if cells[4] != "-":
            rep_abs, rep_rel = float(cells[4]), float(cells[5])
            c_abs, c_rel = pre - post, 100.0 * (pre - post) / pre
            eqd2 = lambda d: round(d * (1.0 + d / 3.0) / (5.0 / 3.0), 1)
            oars.append({
                "structure": struct, "param": param, "preGy": pre, "postGy": post,
                "pctRx": [round(100.0 * pre / rx, 1), round(100.0 * post / rx, 1)],
                "repAbs": rep_abs, "calcAbs": round(c_abs, 3), "absExact": r1(c_abs) == rep_abs,
                "repRel": rep_rel, "calcRel": round(c_rel, 3), "relExact": r1(c_rel) == rep_rel,
                "relIntervalPct": [round(100.0 * (1.0 - (post + 0.05) / (pre - 0.05)), 2),
                                   round(100.0 * (1.0 - (post - 0.05) / (pre + 0.05)), 2)],
                "eqd2Ab3Gy": [eqd2(pre), eqd2(post)],
            })
        else:
            targets.append({
                "param": param, "prePct": pre, "postPct": post, "deltaPp": round(post - pre, 1),
                "preGy": round(rx * pre / 100.0, 2), "postGy": round(rx * post / 100.0, 2),
            })

    om = {(r["structure"], r["param"]): r for r in oars}
    tm = {r["param"]: r for r in targets}
    si_max, si_2cc = om[("Small intestine", "D_max (Gy)")], om[("Small intestine", "D_2cc (Gy)")]
    li_max, li_2cc = om[("Large intestine", "D_max (Gy)")], om[("Large intestine", "D_2cc (Gy)")]
    m_abs = find(r"small intestine reduced by (\d+(?:\.\d+)?)% and to the large intestine by (\d+(?:\.\d+)?)%", body, "abstract %")
    m_si = find(r"small intestine decreased from (\d+(?:\.\d+)?) Gy to (\d+(?:\.\d+)?) Gy.*?D_2cc.*?decreased from (\d+(?:\.\d+)?) Gy to (\d+(?:\.\d+)?) Gy", body, "results SI")
    m_li = find(r"D_max of the large intestine decreased from (\d+(?:\.\d+)?) Gy to (\d+(?:\.\d+)?) Gy.*?D_2cc decreased from (\d+(?:\.\d+)?) Gy to (\d+(?:\.\d+)?) Gy", body, "results LI")
    cross = {
        "abstractSmallDmaxPctMatch": float(m_abs.group(1)) == si_max["repRel"],
        "abstractLargeDmaxPctMatch": float(m_abs.group(2)) == li_max["repRel"],
        "bodySmallGyMatch": [float(m_si.group(i)) for i in (1, 2, 3, 4)] == [si_max["preGy"], si_max["postGy"], si_2cc["preGy"], si_2cc["postGy"]],
        "bodyLargeGyMatch": [float(m_li.group(i)) for i in (1, 2, 3, 4)] == [li_max["preGy"], li_max["postGy"], li_2cc["preGy"], li_2cc["postGy"]],
    }

    ctv95, ctv99, ptv95, ptv99 = tm["CTV D95 (%)"], tm["CTV D99 (%)"], tm["PTV D95 (%)"], tm["PTV D99 (%)"]
    physics = {
        "dMaxGeD2ccAll4": all([si_max["preGy"] >= si_2cc["preGy"], si_max["postGy"] >= si_2cc["postGy"],
                               li_max["preGy"] >= li_2cc["preGy"], li_max["postGy"] >= li_2cc["postGy"]]),
        "d95GeD99All4": all([ctv95["prePct"] >= ctv99["prePct"], ctv95["postPct"] >= ctv99["postPct"],
                             ptv95["prePct"] >= ptv99["prePct"], ptv95["postPct"] >= ptv99["postPct"]]),
        "targetNonDecreasingPost": all(t["deltaPp"] >= 0.0 for t in targets),
        "ctvPtvSphereVolCm3": [round((4 / 3) * math.pi * (ctv_d / 2) ** 3, 2),
                               round((4 / 3) * math.pi * (ctv_d / 2 + margin_mm / 10) ** 3, 2)],
        "voxelCm3": round((grid_mm / 10.0) ** 3, 4),
        "targetShellGradGyPerMm": [round((ctv99["preGy"] - ptv99["preGy"]) / margin_mm, 2),
                                   round((ctv99["postGy"] - ptv99["postGy"]) / margin_mm, 2)],
        "largeIntestineGradOver1MoSepGyPerMm": round((li_max["preGy"] - li_max["postGy"]) / (peri_1mo["sepCm"] * 10.0), 2),
        "preLargeDmaxMinusCtvD95Gy": round(li_max["preGy"] - ctv95["preGy"], 2),
    }
    disclosures = {
        "prostateControlEvaluable1Of3": all(s in body for s in (
            "maintained a stable separation of 1 cm", "prior total hip replacement", "large volume of ascites")),
        "noStatsDisclosed": "statistical comparisons could not be performed" in body,
        "gastrografinDiffusionDisclosed": "diffusion of the Gastrografin component" in body,
    }
    all_ok = (
        hydrogel["exactSum"] and t2["allRetentionExact"] and t2["body1MoRetentionMatch"]
        and all(r["absExact"] and r["relExact"] for r in oars)
        and all(cross.values()) and physics["dMaxGeD2ccAll4"] and physics["d95GeD99All4"]
    )
    return {
        "verdict": "calibrated_null",
        "allArithmeticAndCrossChecksExact": all_ok,
        "hydrogelMix": hydrogel, "table1": t1, "table2": t2,
        "table3": {"rxGy": rx, "allOarExact": all(r["absExact"] and r["relExact"] for r in oars),
                   "oars": oars, "targets": targets, "crossChecks": cross, "physics": physics},
        "disclosures": disclosures,
    }


def main() -> None:
    lock, text = load_pinned_paper()
    quotes = [
        "Spacer stability and separation distance from organs at risk were evaluated",
        "the iliacus muscle spacer remained stable but provided limited bowel separation.",
        "To enhance CT visibility,",
        "Radiation treatment planning was performed only for the cadaver",
        "Table 2 summarizes the changes in the spacer volume, separation distance, and volume retention ratio.",
        "In the first cadaver with successful perirenal spacer placement",
        "Because hydrogel expansion after polymerization is unlikely",
        "First, only 3 cadavers were evaluated",
        "Table 1 (Cadaver model and hydrogel spacer placement):",
        "Table 2 (Spacer stability and separation distance):",
        "Table 3 (Radiation dose reduction):",
    ]
    evidence = extract_passages(text, quotes, radius=1, max_chars=16_000)
    result = {
        "source": {"canonicalId": lock["canonicalId"], "sha256": lock["sha256"]},
        "evidence": evidence,
        "checks": audit(text),
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "result.json").write_text(json.dumps(result, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

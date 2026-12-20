"""Offline audit of Table 4 classification accuracy and evaluation protocol.

Reads the pinned reading copy via /inputs/manifest.json, validates Table 4 structure,
reconstructs metrics from confusion-matrix counts, checks protocol and cross-model
split consistency, extracts cited passages plus neighbors at runtime, and writes
compact JSON to /out/result.json.
"""
from __future__ import annotations

from collections import Counter
from decimal import Decimal, ROUND_HALF_EVEN, ROUND_HALF_UP
import json
import math
import pathlib
import re

T4_HEADER = ["algorithm", "precision", "recall", "accuracy", "f1", "tn", "fp", "fn", "tp"]
METRICS = ("precision", "recall", "accuracy", "f1")


def load_pinned_paper(inputs_dir: pathlib.Path = pathlib.Path("/inputs")) -> tuple[dict, str]:
    mpath = inputs_dir / "manifest.json"
    if not mpath.is_file():
        raise FileNotFoundError(f"Missing manifest: {mpath}")
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    if not isinstance(manifest, list) or not manifest:
        raise ValueError("Empty or malformed manifest.json")
    chosen = next(
        (
            it for it in manifest
            if isinstance(it, dict)
            and it.get("archiveId") == "https"
            and str(it.get("canonicalId", "")).startswith("https://westmarch.org/api/texts/")
        ),
        manifest[0],
    )
    if not isinstance(chosen, dict):
        raise ValueError("Malformed manifest entry")
    paths = [inputs_dir / sha] if (sha := str(chosen.get("sha256", "")).strip()) else []
    if chosen.get("path"):
        paths.append(pathlib.Path(str(chosen["path"])))
    for path in paths:
        if path.is_file():
            text = path.read_text(encoding="utf-8")
            if not text.strip():
                raise ValueError("Pinned paper input is empty")
            return chosen, text
    raise FileNotFoundError("Pinned paper blob not found in inputs directory")


def split_blocks(text: str) -> list[str]:
    pos = text.find("\nSections SHA-256 ")
    body = text[text.find("\n", pos + 1) + 1 :] if pos != -1 and text.find("\n", pos + 1) != -1 else text
    blocks = [b.strip() for b in body.split("\n\n") if b.strip()]
    if not blocks:
        raise ValueError("Pinned text contains no body blocks")
    return blocks


def extract_passages(text: str, quotes: list[str], *, radius: int = 1, max_chars: int = 18_000) -> dict:
    blocks = split_blocks(text)
    selected, matches = set(), []
    for quote in quotes:
        hits = [i for i, blk in enumerate(blocks) if quote in blk]
        if not hits:
            raise ValueError(f"Verbatim quote not found in pinned paper text: {quote[:120]!r}")
        idx = hits[0]
        matches.append({"quote": quote, "blockIndex": idx})
        selected.update(range(max(0, idx - radius), min(len(blocks), idx + radius + 1)))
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


def quant(val: Decimal, dp: int, mode: str = ROUND_HALF_UP) -> Decimal:
    return val.quantize(Decimal(1).scaleb(-dp), rounding=mode)


def parse_rows(block: str, label: str) -> list[list[str]]:
    parts = re.split(r"\[Row\s+(\d+)\]\s*", block)
    if len(parts) < 5:
        raise ValueError(f"{label} lacks structured [Row N] entries")
    rows = []
    for k, i in enumerate(range(1, len(parts), 2), start=1):
        if int(parts[i]) != k:
            raise ValueError(f"{label} row index mismatch: expected {k}, got {parts[i]}")
        rows.append([c.strip() for c in parts[i + 1].strip().rstrip(";").strip().split("|")])
    return rows


def parse_metric(raw: str, col: str, algo: str) -> tuple[Decimal, int]:
    if not re.fullmatch(r"\d+(?:\.\d+)?", raw):
        raise ValueError(f"Malformed {col} {raw!r} for {algo!r}")
    val = Decimal(raw)
    if not (Decimal(0) <= val <= Decimal(1)):
        raise ValueError(f"Out-of-range {col} {raw!r} for {algo!r}")
    return val, (len(raw.split(".")[1]) if "." in raw else 0)


def parse_count(raw: str, col: str, algo: str) -> int:
    cleaned = raw.replace(",", "")
    if not re.fullmatch(r"\d+", cleaned):
        raise ValueError(f"Malformed integer {col} {raw!r} for {algo!r}")
    return int(cleaned)


def parse_table4(blocks: list[str]) -> tuple[int, list[dict]]:
    hits = [i for i, b in enumerate(blocks) if re.match(r"^Table\s+4\b", b)]
    if len(hits) != 1:
        raise ValueError(f"Expected 1 Table 4 block, found {len(hits)}")
    rows = parse_rows(blocks[hits[0]], "Table 4")
    if [c.lower() for c in rows[0]] != T4_HEADER or len(rows) < 2:
        raise ValueError(f"Invalid Table 4 header or missing data rows: {rows[0]!r}")
    parsed, seen = [], set()
    for cells in rows[1:]:
        if len(cells) != len(T4_HEADER):
            raise ValueError(f"Table 4 row has {len(cells)} cells, expected {len(T4_HEADER)}")
        algo = cells[0]
        if not algo or algo.lower() in seen:
            raise ValueError(f"Empty or duplicate Table 4 algorithm: {algo!r}")
        seen.add(algo.lower())
        tn, fp, fn, tp = (parse_count(cells[j], T4_HEADER[j].upper(), algo) for j in range(5, 9))
        if tn + fp + fn + tp <= 0 or tp + fp <= 0 or tp + fn <= 0:
            raise ValueError(f"Zero denominator in Table 4 counts for {algo!r}")
        parsed.append({
            "algorithm": algo,
            "reported": {k: parse_metric(cells[j], k, algo) for j, k in enumerate(METRICS, start=1)},
            "counts": {"tn": tn, "fp": fp, "fn": fn, "tp": tp},
        })
    return hits[0], parsed


def eval_row(row: dict) -> dict:
    c = row["counts"]
    tn, fp, fn, tp = c["tn"], c["fp"], c["fn"], c["tp"]
    n, num = tn + fp + fn + tp, tp + tn
    exact = {
        "precision": Decimal(tp) / Decimal(tp + fp),
        "recall": Decimal(tp) / Decimal(tp + fn),
        "accuracy": Decimal(num) / Decimal(n),
        "f1": Decimal(2 * tp) / Decimal(2 * tp + fp + fn),
    }
    rep_d, comp_d, rnd_d, max_diff, ok = {}, {}, {}, 0.0, True
    for k in METRICS:
        rep, dp = row["reported"][k]
        val = exact[k]
        ok = ok and (quant(val, dp, ROUND_HALF_UP) == rep) and (quant(val, dp, ROUND_HALF_EVEN) == rep)
        rep_d[k], comp_d[k], rnd_d[k] = float(rep), round(float(val), 6), float(quant(val, dp))
        max_diff = max(max_diff, abs(float(val - rep)))
    acc_f = float(exact["accuracy"])
    return {
        "algorithm": row["algorithm"], "counts": c, "numerator": num, "denominator": n,
        "actualNeg": tn + fp, "actualPos": fn + tp,
        "accPct1dp": float(quant(exact["accuracy"] * Decimal(100), 1)),
        "accSE": round(math.sqrt(acc_f * (1.0 - acc_f) / n), 6),
        "reported": rep_d, "computed": comp_d, "rounded": rnd_d,
        "maxAbsDiff": round(max_diff, 6), "allMatch": ok,
    }


def feasible_on_marginals(reported: dict, neg: int, pos: int) -> int:
    n = neg + pos
    (rr, rd), (pr, pd) = reported["recall"], reported["precision"]
    (ar, ad), (fr, fd) = reported["accuracy"], reported["f1"]
    hits = 0
    for tp in range(1, pos + 1):
        fn = pos - tp
        if quant(Decimal(tp) / Decimal(pos), rd) != rr:
            continue
        for tn in range(0, neg + 1):
            fp = neg - tn
            if (
                quant(Decimal(tp) / Decimal(tp + fp), pd) == pr
                and quant(Decimal(tp + tn) / Decimal(n), ad) == ar
                and quant(Decimal(2 * tp) / Decimal(2 * tp + fp + fn), fd) == fr
            ):
                hits += 1
    return hits


def single_cell_shift_matches(row: dict, target_n: int) -> list[str]:
    c, delta = row["counts"], target_n - sum(row["counts"].values())
    if delta == 0:
        return []
    hits = []
    for k in ("tn", "fp", "fn", "tp"):
        adj = {**c, k: c[k] + delta}
        if adj[k] >= 0 and adj["tp"] + adj["fp"] > 0 and adj["tp"] + adj["fn"] > 0:
            if eval_row({"algorithm": row["algorithm"], "reported": row["reported"], "counts": adj})["allMatch"]:
                hits.append(k)
    return hits


def find_one(blocks: list[str], pattern: str, label: str, flags: int = 0) -> tuple[int, re.Match]:
    hits = [(i, m) for i, b in enumerate(blocks) if (m := re.search(pattern, b, flags))]
    if len(hits) != 1:
        raise ValueError(f"Expected 1 match for {label}, found {len(hits)}")
    return hits[0]


def parse_table2_flags(blocks: list[str]) -> tuple[int, dict]:
    hits = [i for i, b in enumerate(blocks) if re.match(r"^Table\s+2\b", b)]
    if len(hits) != 1:
        raise ValueError(f"Expected 1 Table 2 block, found {len(hits)}")
    rows = parse_rows(blocks[hits[0]], "Table 2")
    if len(rows) < 2 or any(len(r) != 3 for r in rows):
        raise ValueError("Malformed Table 2 structure")
    notes = {}
    for model, params, _ in rows[1:]:
        if "random forest" in model.lower():
            m = re.search(r"bootstrap\s*=\s*(\w+)", params)
            notes["rfBootstrap"] = m.group(1) if m else None
        if "logistic regression" in model.lower():
            m = re.search(r"class_weight\s*=\s*['‘’\"]?(\w+)", params)
            notes["lrClassWeight"] = m.group(1) if m else None
    return hits[0], notes


def audit_paper(text: str) -> dict:
    blocks = split_blocks(text)
    t4_idx, raw_t4 = parse_table4(blocks)
    t4_rows = [eval_row(r) for r in raw_t4]
    best = max(t4_rows, key=lambda r: r["computed"]["accuracy"])

    abs_hdr = [i for i, b in enumerate(blocks) if b.lower() == "abstract"]
    if len(abs_hdr) != 1 or abs_hdr[0] + 1 >= len(blocks):
        raise ValueError("Missing Abstract section")
    abs_idx = abs_hdr[0] + 1
    abs_m = re.search(r"(\d+(?:\.\d+)?)%\s+accuracy\b[^.\n]*\bcross[- ]?validation\b", blocks[abs_idx], re.I)
    if not abs_m:
        raise ValueError("Missing Abstract cross-validation accuracy claim")
    abs_pct = float(abs_m.group(1))

    eq_idx, eq_m = find_one(blocks, r"\\mathrm\{Accuracy\}\s*=\s*\\frac\{\\mathrm\{TP\}\+\\mathrm\{TN\}\}\{n\}", "Accuracy formula")
    n_idx, n_m = find_one(blocks, r"(\d[\d,]*)\s+KOI\s+targets\b[^.\n]*\btraining\b", "KOI sample count")
    total_n = int(n_m.group(1).replace(",", ""))
    if total_n <= 0:
        raise ValueError("Non-positive KOI count")

    split_idx, split_m = find_one(blocks, r"training\s+set\s*\((\d+(?:\.\d+)?)%\)[^.\n]*testing\s+set\s*\((\d+(?:\.\d+)?)%\)", "train/test split", re.I)
    train_pct, test_pct = float(split_m.group(1)), float(split_m.group(2))
    if abs(train_pct + test_pct - 100.0) > 1e-6 or test_pct <= 0:
        raise ValueError(f"Invalid split percentages: {train_pct} / {test_pct}")
    same_seed = bool(re.search(r"\bsame\s+random\s+seed\b", blocks[split_idx], re.I))

    s33_idx, s33_m = find_one(blocks, r"((\d+(?:\.\d+)?)%\s+of\s+the\s+KOI\s+data[^.\n]*).*?Table\s*4", "Section 3.3 Table 4 link", re.S)
    rf_pat = r"Random\s+Forest[^;\n]{0,160}?(precision\D+(0\.\d+)\D+recall\D+(0\.\d+)\D+accuracy\D+(0\.\d+)\D+F1\D+(0\.\d+))"
    rf_hits = [(i, m.group(1), tuple(float(m.group(k)) for k in range(2, 6))) for i, b in enumerate(blocks) if (m := re.search(rf_pat, b, re.I))]
    if len(rf_hits) < 2:
        raise ValueError(f"Expected >= 2 narrative Random Forest metric summaries, found {len(rf_hits)}")
    t2_idx, t2_notes = parse_table2_flags(blocks)

    test_frac = test_pct / 100.0
    exact_test = total_n * test_frac
    floor_test, ceil_test = math.floor(exact_test), math.ceil(exact_test)
    train_n = total_n - ceil_test
    k_folds = max(2, round(1.0 / test_frac))
    kf_q, kf_r = divmod(total_n, k_folds)
    kfold_sizes = sorted({kf_q, kf_q + (1 if kf_r else 0)})

    cv_blocks = [i for i, b in enumerate(blocks) if re.search(r"cross[- ]?valid\w*", b, re.I)]
    fold_blocks = [i for i, b in enumerate(blocks) if re.search(r"\bfold\w*\b|\bCV\b|out[- ]of[- ]bag", b, re.I)]
    m_start = next((i for i, b in enumerate(blocks) if re.match(r"^2\s+Background\b", b)), abs_idx + 1)
    m_end = next((i for i, b in enumerate(blocks) if b.lower() == "references"), len(blocks))
    cv_methods = [i for i in cv_blocks if m_start <= i < m_end]

    sigs = [(r["denominator"], r["actualNeg"], r["actualPos"]) for r in t4_rows]
    modal_sig, modal_cnt = Counter(sigs).most_common(1)[0]
    modal_n, modal_neg, modal_pos = modal_sig
    p0 = modal_pos / modal_n
    sd_diff = math.sqrt(2.0 * modal_n * p0 * (1.0 - p0) * (total_n - modal_n) / (total_n - 1))
    sd_bern = math.sqrt(total_n * test_frac * (1.0 - test_frac))

    raw_map, deviations = {r["algorithm"]: r for r in raw_t4}, []
    for r in t4_rows:
        if (r["denominator"], r["actualNeg"], r["actualPos"]) == modal_sig:
            continue
        raw = raw_map[r["algorithm"]]
        imp = [c for c in range(total_n - 200, total_n + 200) if math.ceil(c * test_frac) == r["denominator"]]
        p_dev = r["actualPos"] / r["denominator"]
        se_rate = math.sqrt(p0 * (1.0 - p0) / modal_n + p_dev * (1.0 - p_dev) / r["denominator"])
        z_pos = abs(r["actualPos"] - modal_pos) / sd_diff if r["denominator"] == modal_n else abs(p_dev - p0) / se_rate
        deviations.append({
            "algorithm": r["algorithm"], "n": r["denominator"], "nDelta": r["denominator"] - modal_n,
            "actualNeg": r["actualNeg"], "actualPos": r["actualPos"], "posDelta": r["actualPos"] - modal_pos,
            "posRateDiff": round(p_dev - p0, 6),
            "feasibleOnModalMarginals": feasible_on_marginals(raw["reported"], modal_neg, modal_pos),
            "singleCellShiftToModalN": single_cell_shift_matches(raw, modal_n),
            "inKFoldSizes": r["denominator"] in kfold_sizes,
            "zPosShiftIndep": round(z_pos, 2),
            "zNShiftBernoulli": round((r["denominator"] - exact_test) / sd_bern, 2),
            "impliedTotalNRange": [min(imp), max(imp)] if imp else [],
        })

    anchors = [
        a for _, a in sorted({
            (abs_idx, abs_m.group(0)), (eq_idx, eq_m.group(0)), (n_idx, n_m.group(0)),
            (split_idx, split_m.group(0)), (s33_idx, s33_m.group(1)),
            *[(i, a) for i, a, _ in rf_hits[:2]],
            (t2_idx, blocks[t2_idx].split("—")[0].strip()), (t4_idx, blocks[t4_idx].split("—")[0].strip()),
        }, key=lambda x: x[0])
    ]
    best_tuple = tuple(best["reported"][k] for k in METRICS)
    return {
        "checks": {
            "table4": {
                "blockIndex": t4_idx, "header": T4_HEADER, "rowCount": len(t4_rows),
                "allMetricsMatchCounts": all(r["allMatch"] for r in t4_rows), "rows": t4_rows,
            },
            "bestModel": {
                "algorithm": best["algorithm"], "numerator": best["numerator"], "denominator": best["denominator"],
                "computedAccuracy": best["computed"]["accuracy"], "rounded3dp": best["rounded"]["accuracy"],
                "statedTable4": best["reported"]["accuracy"], "computedPct1dp": best["accPct1dp"],
                "statedAbstractPct": abs_pct, "matchesTable4": best["allMatch"],
                "matchesAbstractPct": best["accPct1dp"] == abs_pct,
                "narrativeMatchesTable4": all(vals == best_tuple for _, _, vals in rf_hits),
                "narrativeBlocks": [i for i, _, _ in rf_hits],
            },
            "protocol": {
                "totalCompleteKois": total_n, "trainPct": train_pct, "testPct": test_pct,
                "section33TestPct": float(s33_m.group(2)), "exactTestCount": round(exact_test, 4),
                "holdoutBounds": [floor_test, ceil_test], "impliedTrainCount": train_n,
                "modalDenominator": modal_n, "modalMatchesHoldoutCeil": modal_n == ceil_test,
                "modalMatchesFullOOF": modal_n == total_n, "modalMatchesTrainOOF": modal_n == train_n,
                "equivalentK": k_folds, "kFoldSizes": kfold_sizes,
                "cvBlocksAll": cv_blocks, "cvBlocksMethodsOrResults": cv_methods,
                "foldOrOobBlocks": fold_blocks, "sameRandomSeedClaimed": same_seed, "table2Notes": t2_notes,
            },
            "splitConsistency": {
                "modalSignature": {"n": modal_n, "actualNeg": modal_neg, "actualPos": modal_pos},
                "modalModels": [r["algorithm"] for r in t4_rows if (r["denominator"], r["actualNeg"], r["actualPos"]) == modal_sig],
                "modalCount": modal_cnt,
                "allShareDenominator": len({r["denominator"] for r in t4_rows}) == 1,
                "allShareMarginals": len(set(sigs)) == 1, "deviatingModels": deviations,
            },
        },
        "evidence": extract_passages(text, anchors, radius=1, max_chars=18_000),
    }


def main(inputs_dir: pathlib.Path = pathlib.Path("/inputs"), out_dir: pathlib.Path = pathlib.Path("/out")) -> None:
    lock, text = load_pinned_paper(inputs_dir)
    audited = audit_paper(text)
    result = {
        "source": {"canonicalId": lock.get("canonicalId"), "sha256": lock.get("sha256")},
        "checks": audited["checks"], "evidence": audited["evidence"],
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "result.json").write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()

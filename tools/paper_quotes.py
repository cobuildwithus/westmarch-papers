"""Reference helper for extracting verbatim passages + neighboring paragraphs from a pinned Westmarch reading copy.

Entries should inline the needed functions into their shard's `run.py` so blind-ballot
reviewers can inspect 100% of the code executed during offline Docker replay.
"""
from __future__ import annotations

import json
import pathlib
from typing import Any


def load_pinned_text(
    manifest_path: str = "/inputs/manifest.json",
    *,
    url_prefix: str = "https://westmarch.org/api/texts/",
) -> tuple[dict[str, Any], str]:
    manifest = json.loads(pathlib.Path(manifest_path).read_text(encoding="utf-8"))
    for item in manifest:
        cid = str(item.get("canonicalId") or "")
        if item.get("archiveId") == "https" and cid.startswith(url_prefix):
            return item, pathlib.Path(item["path"]).read_text(encoding="utf-8")
    if not manifest:
        raise ValueError("Empty /inputs/manifest.json")
    item = manifest[0]
    return item, pathlib.Path(item["path"]).read_text(encoding="utf-8")


def split_reading_blocks(text: str) -> tuple[str, list[str]]:
    """Split a Westmarch reading copy into (header, body_blocks)."""
    marker = "\nSections SHA-256 "
    pos = text.find(marker)
    if pos != -1:
        end_line = text.find("\n", pos + 1)
        header = text[: end_line if end_line != -1 else len(text)].strip()
        body = text[end_line + 1 :] if end_line != -1 else ""
    else:
        header, body = "", text
    blocks = [b.strip() for b in body.split("\n\n") if b.strip()]
    return header, blocks


def extract_passages(
    text: str,
    quotes: list[str],
    *,
    context_radius: int = 1,
    max_total_chars: int = 18_000,
) -> dict[str, Any]:
    """Verify every quote appears verbatim in `text` and return matched blocks with neighbors."""
    header, blocks = split_reading_blocks(text)
    if not blocks:
        raise ValueError("Pinned text contains no body blocks")
    matched_indices: set[int] = set()
    matches: list[dict[str, Any]] = []
    for quote in quotes:
        found = [idx for idx, blk in enumerate(blocks) if quote in blk]
        if not found:
            raise ValueError(f"Verbatim quote not found in pinned paper text: {quote[:120]!r}")
        idx = found[0]
        matches.append({"quote": quote, "blockIndex": idx})
        for nb in range(max(0, idx - context_radius), min(len(blocks), idx + context_radius + 1)):
            matched_indices.add(nb)

    # Include full body when compact so blind reviewers have complete paper context.
    total_body_chars = sum(len(b) for b in blocks)
    if total_body_chars <= max_total_chars:
        selected = list(range(len(blocks)))
        full_body_included = True
    else:
        selected = sorted(matched_indices)
        full_body_included = False

    passages = []
    used = 0
    for idx in selected:
        blk = blocks[idx]
        if used + len(blk) > max_total_chars and idx not in {m["blockIndex"] for m in matches}:
            continue
        passages.append({"blockIndex": idx, "text": blk})
        used += len(blk)
    return {
        "headerLines": header.splitlines()[:8],
        "blockCount": len(blocks),
        "fullBodyIncluded": full_body_included,
        "matches": matches,
        "passages": passages,
    }

"""Merge new, independently replayed paper entries using only trusted main code."""
import json
import os
import re
import subprocess
import time
from pathlib import Path

import yaml


def git(*args: str) -> bytes:
    return subprocess.check_output(["git", *args])


def gh(*args):
    return json.loads(subprocess.check_output(["gh", *args]))


def new_audit(base: str, head: str) -> bool:
    """Inspect Git objects as data. The PR never enters the working tree."""
    diff = git("diff", "--raw", "-z", "--no-renames", base + "..." + head).split(b"\0")
    if len(diff) < 9 or len(diff) > 65:
        return False
    files = set()
    shard = None
    for meta, path in zip(diff[0:-1:2], diff[1::2]):
        if not meta.startswith((b":000000 100644 ", b":000000 100755 ")) or not meta.endswith(b" A"):
            return False
        match = re.fullmatch(
            r"(work/([a-z0-9]{2})/(n_[0-7][0-9a-hjkmnp-tv-z]{25}))/"
            r"(entry\.yaml|inputs\.lock|README\.md|[A-Za-z0-9_-]+\.(?:py|js|mjs|sh|r))",
            path.decode("ascii", "replace"),
        )
        if not match or match[2] != match[3][2:4] or (shard and shard != match[1]):
            return False
        shard = match[1]
        files.add(match[4])
    if not shard or not {"entry.yaml", "README.md", "inputs.lock", "run.py"} <= files:
        return False
    if git("ls-tree", base, "--", shard):
        return False
    raw = git("cat-file", "blob", head + ":" + shard + "/entry.yaml")
    if len(raw) > 16384:
        return False
    try:
        entry = yaml.safe_load(raw)
    except (yaml.YAMLError, ValueError, RecursionError):
        return False
    # The verifier checks the matching paper lock. Only allow standalone audits,
    # never cross-entry changes, custom environments or alternate checkers.
    return (isinstance(entry, dict)
            and entry.get("id") == shard.split("/")[-1] and entry.get("parent") == "papers"
            and entry.get("kind") == "result" and not entry.get("links")
            and entry.get("claimedState") in ("supported", "ruled_out", "unobservable")
            and entry.get("run") == {"cmd": ["python3", "run.py"]}
            and isinstance(entry.get("targets"), list) and len(entry["targets"]) == 1
            and bool(re.fullmatch(r"uri:doi:10\.\d{4,9}/\S+", str(entry["targets"][0]))))


def passing(pr: dict, run: dict | None) -> bool:
    head = pr["headRefOid"]
    if not (run and run["head_sha"] == head and run["event"] == "pull_request"
            and run["path"] == ".github/workflows/verify.yml" and run["conclusion"] == "success"):
        return False
    if (pr["isDraft"] or pr["state"] != "OPEN" or pr["baseRefName"] != "main"
            or pr["mergeStateStatus"] != "CLEAN" or pr["reviewDecision"] in ("CHANGES_REQUESTED", "REVIEW_REQUIRED")
            or any(r["state"] == "CHANGES_REQUESTED" for r in pr["latestReviews"])):
        return False
    checks = pr["statusCheckRollup"]
    if not checks or len(checks) >= 100:
        return False
    replay = False
    for check in checks:
        if check["__typename"] == "StatusContext":
            if check["state"] != "SUCCESS":
                return False
        elif (check["__typename"] == "CheckRun" and check["status"] == "COMPLETED"
              and check["conclusion"] == "SUCCESS"):
            if (check["name"] == "certificates" and check["workflowName"] == "Verify entries"
                    and f"/actions/runs/{run['id']}/job/" in (check.get("detailsUrl") or "")):
                replay = True
        else:
            return False
    return replay


def merge(number: int, repo: str) -> bool:
    fields = ("state,baseRefName,headRefOid,mergeStateStatus,isDraft,reviewDecision,"
              "latestReviews,statusCheckRollup")
    for attempt in range(30):
        pr = gh("pr", "view", str(number), "--repo", repo, "--json", fields)
        # GitHub can finish the verifier before updating the combined status.
        if pr["mergeStateStatus"] == "UNKNOWN" and attempt < 4:
            time.sleep(2)
            continue
        pending = any(c.get("state") == "PENDING" or c.get("status", "COMPLETED") != "COMPLETED"
                      for c in pr["statusCheckRollup"] or [])
        if not pending or pr["headRefOid"] != os.environ.get("VERIFIED_HEAD"):
            break
        time.sleep(8)
    head = pr["headRefOid"]
    runs = gh("api", f"repos/{repo}/actions/workflows/verify.yml/runs"
              f"?head_sha={head}&event=pull_request&per_page=1")["workflow_runs"]
    if not passing(pr, runs[0] if runs else None):
        return False
    git("fetch", "--quiet", "--no-tags", "origin", "+refs/heads/main:refs/remotes/origin/main",
        f"+refs/pull/{number}/head:refs/remotes/origin/candidate")
    if git("rev-parse", "origin/candidate").decode().strip() != head or not new_audit("origin/main", head):
        return False
    # GitHub enforces branch policies and rejects a changed head atomically.
    return gh("api", "--method", "PUT", f"repos/{repo}/pulls/{number}/merge",
              "-f", "merge_method=squash", "-f", "sha=" + head)["merged"]


def main() -> None:
    repo = os.environ["GITHUB_REPOSITORY"]
    prs = gh("pr", "list", "--repo", repo, "--base", "main", "--state", "open",
             "--limit", "100", "--json", "number,isDraft")
    base = git("rev-parse", "HEAD").decode().strip()
    merged = False
    failed = False
    for pr in prs:
        if pr["isDraft"]:
            continue
        number = pr["number"]
        try:
            if merge(number, repo):
                print(f"Merged audit #{number}")
                if not merged:
                    with Path(os.environ["GITHUB_OUTPUT"]).open("a") as output:
                        print("base=" + base, file=output)
                    merged = True
            else:
                print(f"Left #{number} open for checks or maintainer review")
        except subprocess.CalledProcessError:
            print(f"Could not process #{number}")
            failed = True
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

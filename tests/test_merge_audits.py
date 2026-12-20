import contextlib
import io
import json
import os
import runpy
import subprocess
import tempfile
import unittest
from collections.abc import Mapping
from pathlib import Path
from unittest.mock import patch

code = runpy.run_path(str(Path(__file__).resolve().parents[1] / "tools/merge_audits.py"))
NODE = "n_0" + "a" * 25
SHARD = f"work/{NODE[2:4]}/{NODE}"
HEAD = "c" * 40
RUN = {"id": 41, "head_sha": HEAD, "event": "pull_request",
       "path": ".github/workflows/verify.yml", "conclusion": "success"}
CHECK = {"__typename": "CheckRun", "name": "certificates", "workflowName": "Verify entries",
         "status": "COMPLETED", "conclusion": "SUCCESS", "detailsUrl": "https://example.invalid/actions/runs/41/job/17"}
PR = {"state": "OPEN", "isDraft": False, "baseRefName": "main", "headRefOid": HEAD,
      "mergeStateStatus": "CLEAN", "latestReviews": [], "reviewDecision": "", "statusCheckRollup": [CHECK]}


class CheckPolicy(unittest.TestCase):
    def test_only_the_exact_passing_replay_is_accepted(self):
        passing = code["passing"]
        self.assertTrue(passing(PR, RUN))
        change: Mapping[str, object]
        for change in ({"isDraft": True}, {"state": "CLOSED"}, {"headRefOid": "d" * 40},
                       {"statusCheckRollup": []}, {"baseRefName": "release"}, {"mergeStateStatus": "BLOCKED"},
                       {"latestReviews": [{"state": "CHANGES_REQUESTED"}]}, {"reviewDecision": "REVIEW_REQUIRED"}):
            self.assertFalse(passing({**PR, **change}, RUN))
        for change in ({"id": 42}, {"event": "push"}, {"path": "other.yml"}, {"conclusion": "failure"}):
            self.assertFalse(passing(PR, {**RUN, **change}))
        for check in (dict(CHECK, status="IN_PROGRESS"), dict(CHECK, conclusion="SKIPPED"),
                      dict(CHECK, conclusion="FAILURE"), {"__typename": "StatusContext", "state": "PENDING"}):
            self.assertFalse(passing(dict(PR, statusCheckRollup=[CHECK, check]), RUN))

    def test_merge_is_bound_to_verified_commit_and_stops_on_new_push(self):
        merge = code["merge"]
        for candidate in (HEAD, "e" * 40):
            calls = []

            def gh(*args):
                if args[0] == "pr":
                    return PR
                if args[1] != "--method":
                    return {"workflow_runs": [RUN]}
                calls.append(args)
                return {"merged": True}

            with patch.dict(merge.__globals__, gh=gh, git=lambda *a: candidate.encode(), new_audit=lambda *a: True):
                self.assertEqual(merge(8, "fixture/journal"), candidate == HEAD)
            if candidate == HEAD:
                self.assertEqual(len(calls), 1)
                self.assertIn("sha=" + HEAD, calls[0])
                self.assertIn("merge_method=squash", calls[0])
            else:
                self.assertEqual(calls, [])

    def test_publish_only_after_an_actual_merge(self):
        main = code["main"]
        with tempfile.TemporaryDirectory() as temp:
            output = Path(temp) / "output"
            for success in (False, True):
                with contextlib.redirect_stdout(io.StringIO()), patch.dict(os.environ, GITHUB_REPOSITORY="fixture/journal", GITHUB_OUTPUT=str(output)), \
                        patch.dict(main.__globals__, gh=lambda *a: [{"number": 7, "isDraft": False}],
                                   git=lambda *a: HEAD.encode(), merge=lambda *a: success):
                    main()
                self.assertEqual(output.exists(), success)
            self.assertEqual(output.read_text().strip(), "base=" + HEAD)


class ScopePolicy(unittest.TestCase):
    def test_only_new_standalone_audit_files_are_eligible(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)

            def git(*args):
                return subprocess.check_output(["git", "-C", temp, *args])

            def save():
                git("add", "-A")
                git("commit", "-qm", "Fixture")
                return git("rev-parse", "HEAD").decode().strip()

            git("init", "-q", "-b", "main")
            git("config", "user.name", "Fixture")
            git("config", "user.email", "offline-fixture@users.noreply.github.com")
            git("config", "commit.gpgsign", "false")
            (root / "policy").write_text("fixed")
            base = save()
            directory = root / SHARD
            directory.mkdir(parents=True)
            entry = {"id": NODE, "kind": "result", "parent": "papers", "claimedState": "ruled_out",
                     "run": {"cmd": ["python3", "run.py"]}, "targets": ["uri:doi:10.7777/sample"]}
            for name in ("README.md", "inputs.lock", "run.py"):
                (directory / name).write_text("fixture")
            manifest = directory / "entry.yaml"
            manifest.write_text(json.dumps(entry))
            eligible = code["new_audit"]
            with patch.dict(eligible.__globals__, git=git):
                fresh = save()
                self.assertTrue(eligible(base, fresh))
                (directory / "helper.py").write_text("fixture")
                self.assertFalse(eligible(fresh, save()))
                change: Mapping[str, object]
                for change in ({"links": [{"rel": "refutes"}]}, {"parent": "unrelated"},
                               {"run": {"cmd": ["other"]}}, {"targets": []}):
                    manifest.write_text(json.dumps({**entry, **change}))
                    self.assertFalse(eligible(base, save()))
                manifest.write_text(json.dumps(entry))
                (directory / "helper.py").unlink()
                (directory / "helper.py").symlink_to("run.py")
                self.assertFalse(eligible(base, save()))
                (directory / "helper.py").unlink()
                (root / "policy").write_text("changed")
                self.assertFalse(eligible(base, save()))

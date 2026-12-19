"""PERSIST integration: real temporary Git + source archives; fake Slurm/agent.

No real model, server login, solver run, or user Git branch is touched.
"""
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.workflow.common import read, write, sha256
from scripts.workflow.persist_state import Ledger, digest
from scripts.workflow.persist_snapshot import install, source
from scripts.workflow.persist_server import enqueue, status, service_lock, service_tick
from scripts.workflow.persist import Local, local_lock, checked_remote, retry_failure
from test_async_controller import SHIM

ROOT = Path(__file__).resolve().parents[1]
COMMIT = "a"*40
HASH = "b"*64


def task(name="A", **overrides):
    return dict(id=name, goal="repair a targeted contract", acceptance="independent fixed gate",
                needs=[], base=COMMIT, spec="spec.json", spec_sha256=HASH,
                protected={"spec.json": HASH}, allowed=["src/"], model_calls=5,
                repairs=2, batches=2, cpu_hours=4, disk_mib=16, pr=False, **overrides)


def task_as(name, **overrides):
    return {**task(name), **overrides}


def request(token="c"*64, **overrides):
    return {**dict(schema=1, task="A", token=token, commit=COMMIT, archive=HASH,
                   spec="spec.json", spec_sha256=HASH, protected={"spec.json": HASH},
                   site_sha256=HASH, cpu_hours=2, disk_mib=8), **overrides}


def receipt(q, passed=True):
    result = dict(id="case", status="PASS" if passed else "FAIL",
                  code="OK" if passed else "NUMERICS", manifest_sha256=HASH,
                  result_sha256=HASH, job_id="701", verification_level="EXTERNAL",
                  verdict_sha256=HASH, metrics={"residual": 1e-11})
    return dict(schema=1, task=q["task"], token=q["token"], commit=q["commit"],
                archive=q["archive"], spec_sha256=q["spec_sha256"],
                request_sha256=digest(q), status=result["status"],
                code="VERIFIED" if passed else "GATE", event_sha256=HASH,
                plan_sha256=HASH, raw_transferred=False, results=[result], evidence_sha256=digest([result]),
                counts={"PASS": int(passed), "FAIL": int(not passed), "BLOCKED": 0})


class State(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dbpath = Path(self.tmp.name)/"ledger.sqlite"
        self.db = Ledger(self.dbpath)
        self.addCleanup(self.db.db.close)

    def claim(self):
        return self.db.claim(now=time.time()+1000)

    def test_dependency_and_blocked_bypass(self):
        self.db.add([task("A"), task_as("B", needs=["A"]), task("C")])
        r = self.claim()
        self.assertEqual(r["id"], "A")
        self.db.finish(r, "DEFERRED")
        r = self.claim()
        self.assertEqual(r["id"], "C")
        self.db.finish(r, "DEFERRED")
        self.assertIsNone(self.claim())

    def test_four_task_bypass_and_retry(self):
        self.db.add([task("A"), task_as("B", needs=["A"]),
                     task("C"), task_as("D", needs=["C"])])
        first = self.claim()
        self.assertEqual(first["id"], "A")
        self.db.finish(first, "DEFERRED")

        def complete(name):
            def take():
                row = self.claim()
                self.assertEqual(row["id"], name)
                return row
            self.db.finish(take(), "PUBLISH")
            self.db.finish(take(), "DISPATCH", {"commit": COMMIT})
            row = take()
            request = dict(token=row["context"]["token"], commit=COMMIT)
            self.db.finish(row, "POLL", {"request": request})
            receipt = dict(request, status="PASS", request_sha256=digest(request))
            self.db.finish(take(), "REVIEW", {"receipt": receipt})
            self.db.finish(take(), "ACCEPTED", {"review": {"decision": "ACCEPT"}})

        complete("C")
        complete("D")
        self.assertIsNone(self.claim())
        self.db.retry("A", "DEVELOP")
        complete("A")
        complete("B")
        self.assertIsNone(self.claim())

    def test_reject_cycle_and_changed_task(self):
        with self.assertRaises(ValueError):
            self.db.add([task_as("A", needs=["B"]), task_as("B", needs=["A"])])
        self.db.add([task()])
        with self.assertRaises(ValueError):
            self.db.add([task_as("A", goal="change registered contract")])

    def test_config_pin_and_pause(self):
        self.db.bind({"host": "original"})
        self.db.bind({"host": "original"})
        with self.assertRaises(ValueError):
            self.db.bind({"host": "different"})
        self.db.add([task()])
        self.db.pause(True)
        self.assertIsNone(self.claim())
        self.db.pause(False)
        self.assertEqual(self.claim()["phase"], "DEVELOP")

    def test_uncertain_dispatch_keeps_token_and_budget(self):
        self.db.add([task()])
        r = self.claim()
        self.db.finish(r, "PUBLISH")
        r = self.claim()
        self.db.finish(r, "DISPATCH", {"commit": COMMIT})
        r = self.claim()
        self.assertEqual(r["batches"], 1)
        token = r["context"]["token"]
        self.db.recover()
        retry = self.claim()
        self.assertEqual(retry["context"]["token"], token)
        self.assertEqual(retry["batches"], 1)
        with self.assertRaises(ValueError):
            self.db.finish(r, "POLL")
        self.db.finish(retry, "POLL")
        self.assertEqual(self.claim()["calls"], 1)

    def test_transport_recovery_preserves_slot_token_and_budget(self):
        self.db.add([task()])
        self.db.finish(self.claim(), "PUBLISH")
        self.db.finish(self.claim(), "DISPATCH", {"commit": COMMIT})
        row = self.claim()
        q = request(row["context"]["token"])
        client = Local.__new__(Local)
        client.c = {"poll_seconds": 10}
        for phase in ("DISPATCH", "POLL"):
            for i in range(8):
                exc = (subprocess.TimeoutExpired(["ssh"], 10) if i % 2
                       else subprocess.CalledProcessError(255, ["ssh"]))
                retry_failure(self.db, row, exc)
                self.assertIsNone(self.db.claim())
                self.db.recover()
                row = self.claim()
                self.assertEqual((row["phase"], row["context"]["token"]), (phase, q["token"]))
                self.assertEqual((row["calls"], row["batches"], row["repairs"]), (1, 1, 0))
            if phase == "DISPATCH":
                client.archive = lambda commit: (None, HASH)
                client.request = lambda row, h: q
                client.remote = lambda op, token: dict(token=token, status="UNKNOWN", request_sha256=digest(q))
                client.step(self.db, row)
                row = self.claim()
        client.remote = lambda op, token: dict(token=token, status="ABSENT")
        client.step(self.db, row)
        row = self.claim()
        self.assertEqual(row["phase"], "POLL")
        client.remote = lambda op, token: receipt(q)
        client.step(self.db, row)
        review = self.claim()
        self.assertEqual(review["phase"], "REVIEW")
        self.db.finish(review, "DEFERRED")
        self.db.add([task("B")])
        self.db.finish(self.claim(), "PUBLISH")
        self.db.finish(self.claim(), "DISPATCH", {"commit": COMMIT})
        self.assertEqual(self.claim()["id"], "B")

    def test_non_transport_fault_still_defers(self):
        self.db.add([task()])
        self.db.finish(self.claim(), "PUBLISH")
        self.db.finish(self.claim(), "DISPATCH", {"commit": COMMIT})
        for _ in range(4):
            retry_failure(self.db, self.claim(), subprocess.CalledProcessError(1, ["ssh"]))
        self.assertIsNone(self.claim())
        self.assertEqual(self.db.rows()[0]["phase"], "DEFERRED")

    def test_interrupted_model_charged_and_budget_not_reset(self):
        self.db.add([task_as("A", model_calls=1)])
        r = self.claim()
        self.assertEqual(r["calls"], 1)
        self.db.recover()
        self.assertIsNone(self.claim())
        self.assertEqual(self.db.rows()[0]["phase"], "DEFERRED")
        with self.assertRaises(ValueError):
            self.db.retry("A", "PR")
        self.db.retry("A", "DEVELOP")
        self.assertIsNone(self.claim())
        self.assertEqual(self.db.rows()[0]["calls"], 1)

    def test_active_limit_reserves_unknown(self):
        self.db.add([task("A"), task("B")])
        for name in ("A", "B"):
            r = self.claim()
            self.assertEqual(r["id"], name)
            self.db.finish(r, "PUBLISH")
        for name in ("A", "B"):
            r = self.claim()
            self.assertEqual((r["id"], r["phase"]), (name, "PUBLISH"))
            self.db.finish(r, "DISPATCH", {"commit": COMMIT})
        r = self.claim()
        self.assertEqual((r["id"], r["phase"]), ("A", "DISPATCH"))
        self.db.finish(r, "POLL", delay=2000)
        self.assertIsNone(self.claim())

    def test_no_acceptance_by_skipping_phases(self):
        self.db.add([task()])
        r = self.claim()
        with self.assertRaisesRegex(ValueError, "invalid state transition"):
            self.db.finish(r, "ACCEPTED")
        self.db.finish(r, "PUBLISH")
        self.db.finish(self.claim(), "DISPATCH", {"commit": COMMIT})
        self.db.finish(self.claim(), "POLL")
        self.db.finish(self.claim(), "REVIEW")
        r = self.claim()
        with self.assertRaisesRegex(ValueError, "matching server PASS"):
            self.db.finish(r, "ACCEPTED", {"review": {"decision": "ACCEPT"}})
        self.db.finish(r, "DEFERRED")

    def test_mock_agent_failure_then_repair(self):
        self.db.add([task()])
        client = Local.__new__(Local)
        client.c = {"poll_seconds": 10}
        commits = iter((COMMIT, "d"*40))
        observed = []
        model = iter(({"decision": "READY", "note": "first"}, {"decision": "REPAIR", "note": "fix"},
                      {"decision": "READY", "note": "repaired"}, {"decision": "ACCEPT", "note": "ok"}))
        client.agent = lambda row, review=False: next(model)
        client.publish_code = lambda row: {"commit": next(commits), "unchanged_repair": False}
        def dispatch(row):
            q = request(row["context"]["token"], commit=row["context"]["commit"])
            observed.append(q)
            return q
        client.dispatch = dispatch
        client.remote = lambda op, token: receipt(observed[-1], passed=len(observed) == 2)
        for _ in range(10):
            r = self.claim()
            self.assertIsNotNone(r)
            client.step(self.db, r)
        final = self.db.rows()[0]
        self.assertEqual(final["phase"], "ACCEPTED")
        self.assertEqual((final["calls"], final["repairs"], final["batches"]), (4, 1, 2))
        self.assertNotEqual(observed[0]["token"], observed[1]["token"])


class Receipts(unittest.TestCase):
    def test_external_decision_rehashed_without_pipe_scope(self):
        from scripts.workflow import report, verify
        with tempfile.TemporaryDirectory() as tmp:
            attempt = Path(tmp).resolve()
            work = attempt / "raw"
            work.mkdir()
            script = attempt / "gate.py"
            script.write_text("import json,sys\nfrom pathlib import Path\n"
                              "Path(sys.argv[2]).write_text(json.dumps(dict(status='PASS')))\n")
            spec = dict(kind="external", command=["{python}", str(script), "{work}", "{verdict}"])
            result = verify.verify(spec, work, {"python": sys.executable})
            self.assertEqual(result["status"], "PASS", result)
            report.check_audit(attempt, {"verify": spec}, result)
            path = attempt / result["audit"]["verdict"]
            self.assertEqual(sha256(path), result["audit"]["verdict_sha256"])
            path.write_text('{"status":"FAIL"}')
            with self.assertRaises(ValueError):
                report.check_audit(attempt, {"verify": spec}, result)

    def test_verification_level_and_evidence_binding(self):
        q = request()
        for field in ("job_id", "verification_level", "verdict_sha256", "metrics"):
            value = receipt(q)
            del value["results"][0][field]
            value["evidence_sha256"] = digest(value["results"])
            with self.subTest(field=field), self.assertRaises(ValueError):
                checked_remote(value, q)
        value = receipt(q)
        value["results"][0]["metrics"]["residual"] = 0
        with self.assertRaises(ValueError):
            checked_remote(value, q)
        value = receipt(q)
        value["counts"]["PASS"] = True
        with self.assertRaises(ValueError):
            checked_remote(value, q)

    def test_scalar_only_and_identity(self):
        q = request()
        self.assertEqual(checked_remote(receipt(q), q)["status"], "PASS")
        for x in ({**receipt(q), "raw": [1, 2]}, {**receipt(q), "commit": "c"*40},
                  {**receipt(q), "raw_transferred": True},
                  {**receipt(q), "counts": {"PASS": 2, "FAIL": 0, "BLOCKED": 0}}):
            with self.assertRaises(ValueError):
                checked_remote(x, q)
        x = receipt(q)
        x["results"][0]["metrics"] = {"field": [1, 2, 3]}
        with self.assertRaises(ValueError):
            checked_remote(x, q)

    def test_enqueue_idempotent(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            q = request()
            self.assertEqual(enqueue(root, q), enqueue(root, q))
            self.assertEqual(status(root, q["token"])["status"], "QUEUED")
            with self.assertRaises(ValueError):
                enqueue(root, {**q, "disk_mib": 9})

    def test_tar_traversal_and_tampering(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            for name in ("../escape", ".git/config"):
                buf = io.BytesIO()
                with tarfile.open(fileobj=buf, mode="w:gz") as tf:
                    info = tarfile.TarInfo(name)
                    info.size = 1
                    tf.addfile(info, io.BytesIO(b"x"))
                data = buf.getvalue()
                with self.assertRaises(ValueError):
                    install(root, COMMIT, hashlib.sha256(data).hexdigest(), io.BytesIO(data), 8)
            self.assertFalse((root/COMMIT).exists())


class Site(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.repo = self.root/"local repo"
        self.repo.mkdir()
        shutil.copytree(ROOT/"scripts/workflow", self.repo/"scripts/workflow",
                        ignore=shutil.ignore_patterns("__pycache__"))
        (self.repo/"src").mkdir()
        (self.repo/"src"/"driver.py").write_text(
            'from pathlib import Path\nPath("history.csv").write_text("residual\\n0\\n")\n'
            'Path("private-field.vtu").write_text("SERVER_ONLY_ORIGINAL")\n')
        spec = dict(partition="debug", max_parallel=1,
                    defaults=dict(ranks=1, threads=1, nodes=1, mem_mb=128, minutes=1),
                    cases=[dict(id="case", command=["{python}", "{root}/src/driver.py"],
                                disk_mb=1, verify=dict(kind="csv", path="history.csv",
                                                       rows=1, max_abs={"residual": 1e-8}))])
        write(self.repo/"spec.json", spec)
        self.git("init", "-q", "-b", "main")
        self.git("config", "user.email", "ci@example.invalid")
        self.git("config", "user.name", "PERSIST CI")
        self.git("add", ".")
        self.git("commit", "-qm", "fixture")
        self.base = self.git("rev-parse", "HEAD")
        self.remote = self.root/"bare"
        subprocess.run(["git", "init", "--bare", "-q", str(self.remote)], check=True)
        self.git("remote", "add", "origin", str(self.remote))
        self.git("push", "-u", "origin", "main")
        self.server = self.root/"server"
        self.server.mkdir()
        self.config = dict(repo=str(self.repo), state=str(self.root/"local-state"),
                           snapshot_max_mib=64)
        self.site = self.server/"site.json"
        write(self.site, dict(schema=1, python=sys.executable, build=[], build_timeout_s=30,
                             max_active_batches=1, max_cpu_hours=8, max_disk_mib=64,
                             metric_keys=["residual"], allow_screening=True,
                             whole_node_memory_mib=None))
        self.shims = self.root/"shims"
        self.shims.mkdir()
        for name in ("sbatch", "sacct"):
            p = self.shims/name
            p.write_text("#!/usr/bin/env python3\n"+SHIM)
            p.chmod(0o700)
        (self.shims/"sinfo").write_text("#!/bin/sh\nprintf 'node01|4|8192|1:00:00|idle\\n'\n")
        (self.shims/"sinfo").chmod(0o700)
        (self.shims/"squeue").write_text(
            "#!/usr/bin/env python3\nfrom pathlib import Path\n"
            "for line in (Path(__file__).parent/'history').read_text().splitlines():\n"
            "    p=line.split('|')\n    if p[0].isdigit(): print(p[0]+'|'+p[-1])\n")
        (self.shims/"squeue").chmod(0o700)

    def git(self, *args):
        return subprocess.check_output(["git", *args], cwd=self.repo, text=True,
                                       stderr=subprocess.DEVNULL).strip()

    def upload_fixture(self):
        with local_lock(Path(self.config["state"])) as fd:
            client = Local(self.config, fd)
            t = task_as("A", base=self.base, spec_sha256=sha256(self.repo/"spec.json"),
                        protected={"spec.json": sha256(self.repo/"spec.json")})
            wt, base = client.worktree(t)
            (wt/"src"/"driver.py").write_text((wt/"src"/"driver.py").read_text()+"# revised\n")
            out = client.publish_code({"spec": t, "context": {}})
            self.assertEqual(self.git("ls-remote", "origin", "refs/heads/"+out["branch"]).split()[0],
                             out["commit"])
            archive, h = client.archive(out["commit"])
            with archive.open("rb") as f:
                installed = install(self.server/"sources", out["commit"], h, f, 64)
            self.assertFalse((installed/".git").exists())
            self.assertEqual(source(installed, h), out["commit"])
            q = request(commit=out["commit"], archive=h, spec_sha256=t["spec_sha256"],
                        protected=t["protected"], site_sha256=sha256(self.site))
            return q, installed

    def test_real_git_snapshot_and_fake_slurm_recovery(self):
        q, installed = self.upload_fixture()
        self.assertEqual(enqueue(self.server, q)["status"], "QUEUED")
        env = dict(PATH=str(self.shims)+os.pathsep+os.environ["PATH"], UNCERTAIN="1")
        with patch.dict(os.environ, env), service_lock(self.server) as fd:
            service_tick(self.server, self.site, fd)
            self.assertEqual(status(self.server, q["token"])["status"], "UNKNOWN")
        # Restart controller, recover lost sbatch acknowledgement by positive job identity.
        with patch.dict(os.environ, env), service_lock(self.server) as fd:
            for _ in range(5):
                service_tick(self.server, self.site, fd)
                if status(self.server, q["token"])["status"] == "PASS":
                    break
            final = checked_remote(status(self.server, q["token"]), q, terminal=True)
            self.assertEqual(final["status"], "PASS")
            self.assertEqual(final["results"][0]["verification_level"], "SCREENING")
            service_tick(self.server, self.site, fd)
        self.assertEqual(len((self.shims/"submissions").read_text().splitlines()), 1)
        self.assertNotIn("SERVER_ONLY_ORIGINAL", json.dumps(final))
        self.assertTrue(any((self.server/"runs").rglob("private-field.vtu")))
        self.assertFalse(any(Path(self.config["state"]).rglob("private-field.vtu")))
        # Corruption of a source is detected before further jobs.
        p = installed/"src"/"driver.py"
        p.chmod(0o644)
        p.write_text("corrupt")
        with self.assertRaises(ValueError):
            source(installed, q["archive"])

    def test_protected_plan_and_outside_allowlist_rejected(self):
        with local_lock(Path(self.config["state"])) as fd:
            client = Local(self.config, fd)
            h = sha256(self.repo/"spec.json")
            t = task_as("A", base=self.base, spec_sha256=h, protected={"spec.json": h})
            wt, base = client.worktree(t)
            (wt/"secret.txt").write_text("not allowed")
            with self.assertRaises(ValueError):
                client.publish_code({"spec": t, "context": {}})
            (wt/"secret.txt").unlink()
            (wt/"spec.json").write_text("{}")
            with self.assertRaises(ValueError):
                client.publish_code({"spec": t, "context": {}})


if __name__ == "__main__":
    unittest.main()

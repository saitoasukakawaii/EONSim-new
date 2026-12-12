"""Integration on a throwaway checkout. Fake the Slurm CLI and optional model only."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.workflow import planner, recovery, submit
from scripts.workflow.common import read, write

# sbatch actually runs the generated script, including array workers and numerical gates.
# sacct records a separate .batch step to catch accidental promotion of step success.
SHIM = r'''
import json, os, re, subprocess, sys
from pathlib import Path
root = Path(__file__).parent
log = root / "history"
if Path(sys.argv[0]).name == "sacct":
    if not os.getenv("LAG"):
        print(log.read_text(), end="")
    sys.exit(0)
args = sys.argv[1:]
name = next(a.split("=")[1] for a in args if a.startswith("--job-name="))
submissions = root / "submissions"
with submissions.open("a") as f:
    print(json.dumps(args), file=f)
job = str(700 + len(submissions.read_text().splitlines()))
script = sys.stdin.read()
array = re.search(r"--array=0-(\d+)%(\d+)", " ".join(args))
for i in range(int(array[1])+1 if array else 1):
    def option(key):
        return next(a.split("=")[1] for a in args if a.startswith("--" + key + "="))
    env = dict(os.environ, SLURM_JOB_ID=job, SLURM_JOB_NAME=name,
               SLURM_JOB_PARTITION=option("partition"), SLURM_JOB_NUM_NODES=option("nodes"),
               SLURM_NTASKS=os.getenv("OVERRIDE_TASKS", option("ntasks")),
               SLURM_CPUS_PER_TASK=option("cpus-per-task"))
    child = job
    if array:
        env.update(SLURM_ARRAY_JOB_ID=job, SLURM_ARRAY_TASK_ID=str(i))
        child += "_" + str(i)
    state = os.getenv("INFRA")
    if state:
        rc = 1
    else:
        rc = subprocess.run(["/bin/sh"], input=script, text=True, env=env, stdout=sys.stderr).returncode
        state = os.getenv("FORCE") or ("FAILED" if rc else "COMPLETED")
    with log.open("a") as f:
        print(f"{child}|{state}|{rc}:0|node01||5|{name}", file=f)
        print(f"{child}.batch|COMPLETED|0:0|node01|123.25M|4|batch", file=f)
print("lost reply" if os.getenv("UNCERTAIN") else job+";cluster")
'''
DRIVER = r'''
import sys
from pathlib import Path
if len(sys.argv) > 2 and Path(sys.argv[2]).read_text() != "accepted":
    sys.exit(3)
Path("cp").write_text("accepted")
Path("history.csv").write_text("residual\n" + sys.argv[1] + "\n")
'''


def case(name, value="0", **kw):
    return dict(id=name, command=["{python}", "{root}/driver.py", value],
                verify=dict(kind="csv", path="history.csv", rows=1, max_abs={"residual": 1e-8}),
                disk_mb=1, **kw)


class Controller(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(tmp.cleanup)
        cls.base = Path(tmp.name)
        cls.repo = cls.base / "mini checkout"
        shutil.copytree(ROOT / "scripts/workflow", cls.repo / "scripts/workflow",
                        ignore=shutil.ignore_patterns("__pycache__"))
        cls.examples = cls.repo / "scripts/workflow/examples"
        for c in read(cls.examples / "replay.json")["cases"]:
            for f in c["inputs"]:
                (cls.repo / f).parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(ROOT / f, cls.repo / f)
        (cls.repo / "driver.py").write_text(DRIVER)
        for args in (["init", "-q"], ["add", "."], ["-c", "user.name=Test",
                     "-c", "user.email=ci@example.invalid", "commit", "-qm", "fixture"]):
            subprocess.run(["git", *args], check=True, cwd=cls.repo)

    def setUp(self):
        tmp = tempfile.TemporaryDirectory(dir=self.base)
        self.addCleanup(tmp.cleanup)
        self.host = Path(tmp.name)
        self.batch = self.host / "test batch"
        for command in ("sbatch", "sacct"):
            path = self.host / command
            path.write_text("#!/usr/bin/env python3\n" + SHIM)
            path.chmod(0o700)
        self.env = dict(os.environ, PATH=str(self.host) + os.pathsep + os.environ["PATH"])

    def cli(self, op, *args, ok=True, **env):
        proc = subprocess.run([sys.executable, "-B", "-m", "scripts.workflow", op, self.batch, *args],
                              cwd=self.repo, env={**self.env, **env}, timeout=25,
                              text=True, capture_output=True)
        self.assertEqual(proc.returncode == 0, ok, proc.stdout + proc.stderr)
        return proc.stdout + proc.stderr

    def plan(self, *cases, limit=2):
        cfg = self.host / "tasks.json"
        write(cfg, dict(partition="debug", max_parallel=limit, cases=cases))
        self.cli("plan", cfg, "--inventory", self.examples / "inventory.json")

    def test_array_replay_detached_handoff(self):
        self.cli("plan", self.examples / "replay.json", "--inventory", self.examples / "inventory.json")
        self.cli("submit")
        self.assertIn("--array=0-1%2", read(self.host / "submissions"))
        for _ in range(150):
            if (self.batch / "READY_FOR_REVIEW").exists():
                break
            time.sleep(.05)
        self.assertIn("PASS", self.cli("resume"))
        summary = read(self.batch / "summary.json")
        self.assertEqual(summary["counts"]["PASS"], 2)
        self.assertEqual(summary["results"]["record-854"]["max_rss_mb"], 124)
        self.assertEqual(summary["results"]["record-848"]["job_id"], "701_0")
        self.cli("decide", "REVIEWING", "--note", "inspect")
        self.cli("decide", "ACCEPTED", "--note", "fixture")

    def test_name_conflict_rechecks_without_resubmitting(self):
        self.plan(case("a"))
        self.cli("tick")
        before = read(self.batch / "jobs.json")
        job = before["active"]["a"]["job_id"]
        conflict = {job: dict(name="other", state="COMPLETED")}
        with patch.object(submit.scheduler, "account", return_value=conflict) as query, patch.object(submit.time, "sleep"):
            with self.assertRaisesRegex(OSError, "unexpected Slurm job name"):
                submit.drive(self.batch, "watch", 60, None)
        self.assertEqual(query.call_count, 3)
        self.assertEqual(read(self.batch / "jobs.json"), before)
        self.assertFalse((self.batch / "READY_FOR_REVIEW").exists())
        self.assertEqual(len(list(self.batch.glob("accounting-conflict-*.json"))), 3)
        self.cli("tick")
        self.assertEqual(read(self.batch / "summary.json")["results"]["a"]["status"], "PASS")
        self.assertEqual(len((self.host / "submissions").read_text().splitlines()), 1)

    def test_controller_stops_on_persistent_accounting_error(self):
        self.plan(case("a"))
        self.cli("tick")
        before = read(self.batch / "jobs.json")
        with patch.object(submit.scheduler, "account", side_effect=OSError("bad sacct")) as query, \
                patch.object(submit.time, "sleep"):
            with self.assertRaisesRegex(OSError, "bad sacct"):
                submit.drive(self.batch, "watch", 60, None)
        self.assertEqual(query.call_count, 3)
        self.assertEqual(read(self.batch / "controller-error.json")["active"], before["active"])
        self.assertEqual(read(self.batch / "jobs.json"), before)
        self.assertFalse((self.batch / "READY_FOR_REVIEW").exists())
        self.cli("tick")
        self.assertIn("PASS", self.cli("resume"))

    def test_failure_blocks_descendants_only(self):
        self.plan(case("unstable", "2", retries=3), case("good"),
                  case("next", needs=["unstable"]), case("last", needs=["next"]),
                  case("sibling", needs=["good"]), limit=1)
        self.cli("tick")
        self.assertIn("--array=0-1%1", read(self.host / "submissions"))
        self.cli("tick", LAG="1")
        self.assertFalse((self.batch / "READY_FOR_REVIEW").exists())
        self.cli("tick")
        self.cli("tick")
        self.assertEqual(read(self.batch / "summary.json")["counts"],
                         dict(PASS=2, BLOCKED=2, FAIL=1))
        self.assertEqual(len((self.host / "submissions").read_text().splitlines()), 2)

    def test_retry_from_verified_parent(self):
        child = case("continue", needs=["seed"], restart_from="seed", retries=1)
        child["command"].append("{checkpoint}")
        self.plan(case("seed", checkpoint="cp"), child)
        self.cli("tick")
        self.cli("tick", INFRA="NODE_FAIL")
        self.cli("tick")
        self.cli("tick")
        result = read(self.batch / "summary.json")["results"]["continue"]
        self.assertEqual((result["attempt"], result["status"]), (2, "PASS"))
        self.assertEqual(read(self.batch / "jobs.json")["retries"]["continue"][0]["job_id"], "702")

    def test_retry_budget_and_lost_reply(self):
        self.plan(case("lost", retries=1))
        self.cli("tick", UNCERTAIN="1", INFRA="PREEMPTED", ok=False)
        token = read(self.batch / "jobs.json")["pending"]["token"]
        self.assertIn("uncertain submission", self.cli("tick", ok=False))
        self.cli("reconcile", token, "701")
        self.cli("tick", INFRA="PREEMPTED")
        self.cli("tick")
        result = read(self.batch / "summary.json")["results"]["lost"]
        self.assertEqual((result["attempt"], result["status"]), (2, "BLOCKED"))

    def test_cancelled_parent_overrides_worker_success(self):
        self.plan(case("cancel", retries=3))
        self.cli("tick", FORCE="CANCELLED")
        self.cli("tick")
        self.assertEqual(read(self.batch / "summary.json")["status"], "BLOCKED")

    def test_tampering_and_lock(self):
        self.plan(case("check"))
        with submit.locked(self.batch):
            self.assertIn("already running", self.cli("tick", ok=False))
        path = self.batch / "resource_plan.json"
        path.write_text(path.read_text() + " ")
        self.assertIn("changed", self.cli("tick", ok=False))
        self.assertFalse((self.host / "submissions").exists())

    def test_legacy_git_never_falls_back_for_write_or_dispatches(self):
        from scripts.workflow import codex_hook
        with patch.object(codex_hook.subprocess, "check_output", side_effect=["git version 1.8.3", "a"*40]), \
                patch.object(codex_hook.subprocess, "run") as run:
            codex_hook.checkout(self.host / "tree", "a"*40, "workspace-write")
            self.assertEqual(run.call_count, 1)
            self.assertEqual(run.call_args.args[0][:3], ["git", "worktree", "add"])

    def test_directory_and_opt_in_review(self):
        folder = self.host / "partition"
        folder.mkdir()
        (folder / "piece").write_text("mesh")
        self.plan(case("a", inputs=[str(folder)]), case("b", inputs=[str(folder)]))
        self.cli("tick")
        # Stub asserts isolation. No model, user credentials or network required.
        cli = self.host / "codex"
        cli.write_text('#!/bin/sh\ntest "$1 $2 $3 $4" = "exec --sandbox read-only --output-last-message" || exit 3\npwd > "$5"\n')
        cli.chmod(0o700)
        hook = self.repo / "scripts/workflow/codex_hook.py"
        self.cli("tick", "--hook", hook, EONSIM_REVIEW_MODE="read-only")
        self.assertIn("already claimed", self.cli("notify", "--hook", hook))
        task = self.batch / "agent-request"
        for _ in range(150):
            if (task / "outcome.json").exists():
                break
            time.sleep(.05)
        self.assertEqual(read(task / "outcome.json")["status"], "FINISHED")
        self.assertEqual((task / "response.md").read_text().strip(), str(task / "worktree"))
        self.cli("decide", "REVIEWING", "--note", "inspect")
        self.cli("decide", "ACCEPTED", "--note", "fixture")

    def test_staging_cannot_replace_registered_shard(self):
        shard = self.host / "rank_0.h5"
        shard.write_bytes(b"changed")
        job = case("probe", inputs=[str(shard)], expected_inputs={shard.name: "a" * 64})
        cfg = self.host / "tasks.json"
        write(cfg, dict(partition="debug", cases=[job]))
        self.assertIn("staged inputs differ", self.cli("plan", cfg, "--inventory",
                      self.examples / "inventory.json", ok=False))
        self.assertFalse((self.batch / "jobs.json").exists())

    def test_reject_modified_allocation(self):
        self.plan(case("seed"))
        self.cli("tick", OVERRIDE_TASKS="2")
        self.cli("tick")
        result = read(self.batch / "summary.json")["results"]["seed"]
        self.assertEqual(result["status"], "BLOCKED")
        self.assertIn("SLURM_NTASKS", result["reason"])

    def test_held_job_is_still_active(self):
        self.plan(case("held"))
        self.cli("tick", INFRA="SPECIAL_EXIT")
        self.cli("tick")
        self.assertFalse((self.batch / "READY_FOR_REVIEW").exists())
        path = self.host / "history"
        path.write_text(path.read_text().replace("SPECIAL_EXIT", "CANCELLED"))
        self.cli("tick")
        self.assertEqual(read(self.batch / "summary.json")["status"], "BLOCKED")

    def test_exclusive_pair_pins_second_host(self):
        arms = []
        for arm in "AB":
            task = case(arm, binary=sys.executable,
                        pair=dict(group="test", index=1, arm=arm, signature="same"))
            task["command"][0] = "{binary}"
            arms.append(task)
        self.plan(*arms)
        for _ in range(3):
            self.cli("tick")
        first, second = map(json.loads, (self.host / "submissions").read_text().splitlines())
        self.assertIn("--exclusive", first)
        self.assertIn("--nodelist=node01", second)
        self.assertEqual(read(self.batch / "summary.json")["performance"]["test"]["status"], "SCREEN")

    def test_v3_checkpoint_generation(self):
        cp = self.host / "checkpoint"
        gen = cp / "generation_3"
        gen.mkdir(parents=True)
        spec = case("seed", checkpoint="checkpoint", resources=dict(ranks=2))
        (cp / "current").write_text("EONSim_checkpoint_v3 generation_3")
        (gen / "manifest").write_text("EONSim_checkpoint_v3 2 1 0.0001 0.0001")
        (gen / "state_rank0.h5").write_text("rank0")
        with self.assertRaises(ValueError):
            recovery.checkpoint(self.host, spec)
        (gen / "state_rank1.h5").write_text("rank1")
        self.assertEqual(recovery.checkpoint(self.host, spec), gen)

    def test_generated_pipe_windows(self):
        raw = subprocess.check_output([sys.executable, self.examples / "pipe.py", self.host,
                                       "--partition", "debug", "--ranks", "4", "--minutes", "15",
                                       "--mem-mb", "1000", "--disk-mb", "10",
                                       "--max-residual", "1e-8", "--max-power", "1e-7"])
        plan = planner.plan(json.loads(raw), read(self.examples / "inventory.json"), [])
        self.assertEqual([c["verify"]["last_step"] for c in plan["cases"]], [1, 4, 20, 80])
        self.assertEqual(plan["cases"][-1]["restart_from"], "pipe-20")


if __name__ == "__main__":
    unittest.main()

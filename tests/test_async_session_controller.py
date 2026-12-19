"""Offline checks for cross-host identity, crash windows and bounded delivery."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import time
import unittest
from unittest.mock import Mock
from uuid import uuid4

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.workflow import report, session_controller as controller
from scripts.workflow.common import read, sha256, write
from scripts.workflow.session_event import reader, receive


class SessionEvents(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.tid = str(uuid4())
        self.adapter = Mock()
        self.db = self.open()
        self.new_event()

    def open(self):
        db = controller.database(self.root / "state")
        self.addCleanup(db.close)
        return db

    def new_event(self, *, status="PASS"):
        self.folder = self.root / str(uuid4())
        attempt = self.folder / "cases/arm/1"
        attempt.mkdir(parents=True)
        write(attempt / "manifest.json", {"files": {}})
        self.plan = dict(root="/compute/src", source_sha=uuid4().hex + "a"*8, partition="debug",
                         cases=[dict(id="arm", needs=[], resources=dict(nodes=1, ranks=2, threads=1))])
        write(self.folder / "plan.yaml", self.plan)
        self.plan["spec_sha256"] = sha256(self.folder / "plan.yaml")
        write(self.folder / "resource_plan.json", self.plan)
        digest = sha256(self.folder / "resource_plan.json")
        write(self.folder / "source.json", dict(root=self.plan["root"], plan_sha256=digest,
                                                source_sha=self.plan["source_sha"]))
        result = dict(id="arm", attempt=1, sequence=1, elapsed_s=1.0, job_id="55_0",
                      status=status, nodes=1, ranks=2, threads=1, source_sha=self.plan["source_sha"],
                      manifest_sha256=sha256(attempt / "manifest.json"), reason="untrusted content 123")
        write(attempt / "result.json", result)
        result.update(result_sha256=sha256(attempt / "result.json"), slurm_state="COMPLETED", exit_code="0:0")
        write(self.folder / "jobs.json", dict(active={}, pending=None, plan_sha256=digest, results={"arm": result}))
        report.finalize(self.folder, self.plan, {"arm": result})
        self.ticket = dict(thread_id=self.tid, parent_turn=str(uuid4()), goal="review", remaining="check",
                           root="dev", branch="branch", development_sha="b"*40, budget=2,
                           expires=time.time()+60, plan_sha256=digest, source_sha=self.plan["source_sha"],
                           batch=str(self.folder), job_ids=["55_0"])
        self.adapter.probe.return_value = dict(status="READY", thread_id=self.tid, turn_id=self.ticket["parent_turn"])
        self.turn = str(uuid4())
        self.ack = dict(thread_id=self.tid, turn_id=self.turn, status="STARTED", turn_status="completed")
        self.adapter.dispatch.return_value = self.ack

    def copy(self):
        with reader(self.ticket) as fetch:
            return receive(fetch, self.ticket, self.root / "cache")

    def rehash(self, name):
        data = read(self.folder / "event.json")
        data["files"][name] = sha256(self.folder / name)
        write(self.folder / "event.json", data)
        (self.folder / report.READY).write_text(sha256(self.folder / "event.json"))

    def deliver(self):
        return controller.deliver(self.db, self.ticket, self.copy(), self.adapter)

    def test_reconnect_and_cache(self):
        with reader(self.ticket) as fetch:
            def broken(name):
                if name == "summary.json":
                    raise ConnectionResetError
                return fetch(name)
            with self.assertRaises(ConnectionResetError):
                receive(broken, self.ticket, self.root / "cache")
        self.assertFalse(list((self.root / "cache").iterdir()))
        path = self.copy()
        self.assertEqual(path, self.copy())
        (path / "REVIEW.md").write_bytes(b"replacement")
        with self.assertRaises(ValueError):
            self.copy()

    def test_wait_and_reject_other_batch(self):
        (self.folder / report.READY).unlink()
        self.assertIsNone(self.copy())
        self.new_event()
        for key, bad in [("plan_sha256", "c"*64), ("source_sha", "a"*40), ("job_ids", ["101"])]:
            orig, self.ticket[key] = self.ticket[key], bad
            with self.assertRaises(ValueError):
                self.copy()
            self.ticket[key] = orig
        self.adapter.dispatch.assert_not_called()

    def test_legacy_path_requires_job_anchor(self):
        self.ticket["job_ids"] = []
        with self.assertRaisesRegex(ValueError, "pinned job"):
            self.copy()

    def test_open_or_inconsistent_jobs_are_not_terminal(self):
        for change in [{"active": {"arm": {}}}, {"pending": {}}, {"results": {}}]:
            self.new_event()
            jobs = self.folder / "jobs.json"
            write(jobs, dict(read(jobs), **change))
            self.rehash("jobs.json")
            with self.assertRaises(ValueError):
                self.copy()
        self.new_event()
        for name in ("summary.json", "jobs.json"):
            obj = read(self.folder / name)
            obj["results"]["arm"]["slurm_state"] = "RUNNING"
            write(self.folder / name, obj)
            self.rehash(name)
        with self.assertRaises(ValueError):
            self.copy()

    def test_rejection_before_send_keeps_budget_and_event(self):
        self.adapter.dispatch.return_value = dict(thread_id=self.tid, status="BLOCKED",
            submission="not_sent", reason="rpc_rejected_thread_resume")
        self.assertEqual(self.deliver()["status"], "NOT_SENT")
        self.assertEqual(self.deliver()["prior_status"], "NOT_SENT")
        self.assertEqual(self.adapter.dispatch.call_count, 1)
        self.new_event()
        self.assertEqual(self.deliver()["status"], "COMPLETED")
        self.new_event()
        with self.assertRaisesRegex(ValueError, "budget"):
            self.deliver()

    def test_diagnose_and_rejection_never_clear_unknown(self):
        from unittest.mock import patch
        path = self.root / "ticket.json"
        write(path, self.ticket)
        db = controller.database(self.root / ".eonsim" / "async")
        self.addCleanup(db.close)
        key = "a"*64
        controller.claim(db, self.ticket, key)
        controller.record(db, key, self.ticket, {})
        controller.record(db, key, self.ticket, dict(status="BLOCKED", thread_id=self.tid, submission="not_sent"))
        with patch.object(Path, "home", return_value=self.root), patch(
                "scripts.workflow.codex_session.inspect_thread", return_value={"status": "BUSY"}):
            status = controller.diagnose(path)
        self.assertEqual(status["states"], {"UNKNOWN": 1})
        self.assertTrue(status["locked"])
        self.assertEqual(status["remaining"], 1)

    def test_two_turns_and_budget_even_after_restart(self):
        self.assertEqual(self.deliver()["status"], "COMPLETED")
        self.db = self.open()
        self.assertEqual(self.deliver()["status"], "DUPLICATE")
        self.new_event(status="FAIL")
        self.assertEqual(self.deliver()["status"], "COMPLETED")
        self.assertNotIn("untrusted content 123", self.adapter.dispatch.call_args.args[1])
        self.new_event()
        self.ticket["budget"] = 9
        with self.assertRaisesRegex(ValueError, "budget"):
            self.deliver()
        self.assertEqual(self.adapter.dispatch.call_count, 2)

    def test_durable_claim_precedes_start_callback(self):
        states = []
        def send(session, prompt, marker, *, on_started):
            row = self.open().execute("SELECT state FROM delivery").fetchone()
            self.assertEqual(row["state"], "DISPATCHING")
            on_started(dict(self.ack, turn_status="inProgress"))
            self.assertEqual(self.open().execute("SELECT state FROM delivery").fetchone()[0], "STARTED")
            return self.ack
        self.adapter.dispatch.side_effect = send
        result = controller.deliver(self.db, self.ticket, self.copy(), self.adapter,
                                    trace=lambda state, **data: states.append(state))
        self.assertEqual(states, ["DISPATCHING", "STARTED"])
        self.assertEqual(result["status"], "COMPLETED")

    def test_unknown_claim_is_reconciled_not_replayed(self):
        self.adapter.dispatch.side_effect = OSError("lost acknowledgement")
        with self.assertRaises(OSError):
            self.deliver()
        self.db = self.open()
        self.adapter.verify.return_value = {"status": "UNKNOWN"}
        self.assertEqual(self.deliver()["status"], "UNKNOWN")
        self.adapter.verify.return_value = self.ack
        self.assertEqual(self.deliver()["status"], "COMPLETED")
        self.adapter.dispatch.assert_called_once()

    def test_reconcile_never_dispatches_or_turns_interruption_into_success(self):
        with self.assertRaisesRegex(ValueError, "no prior dispatch"):
            controller.deliver(self.db, self.ticket, self.copy(), self.adapter, reconcile=True)
        self.adapter.dispatch.assert_not_called()
        self.adapter.dispatch.return_value = dict(self.ack, turn_status="interrupted")
        self.assertEqual(self.deliver()["status"], "TURN_FAILED")
        self.assertEqual(self.deliver()["prior_status"], "TURN_FAILED")
        self.adapter.dispatch.assert_called_once()

    def test_active_busy_or_wrong_thread_cannot_dispatch(self):
        self.adapter.probe.return_value = dict(status="BUSY")
        self.assertEqual(self.deliver()["status"], "BUSY")
        for field in ("thread_id", "turn_id"):
            self.new_event()
            self.adapter.probe.return_value[field] = str(uuid4())
            with self.assertRaises(ValueError):
                self.deliver()
        self.adapter.dispatch.assert_not_called()

    def test_concurrent_thread_lock_and_crash_before_send(self):
        token = self.copy().name
        controller.claim(self.db, self.ticket, token)
        self.db = self.open()
        self.adapter.verify.return_value = {"status": "UNKNOWN"}
        self.assertEqual(self.deliver()["status"], "UNKNOWN")
        self.new_event()
        with self.assertRaisesRegex(ValueError, "already claimed"):
            self.deliver()
        self.adapter.dispatch.assert_not_called()

    def test_plain_exit_or_different_turn_does_not_certify_delivery(self):
        self.adapter.dispatch.return_value = {"exit_code": 0}
        self.assertEqual(self.deliver()["status"], "UNKNOWN")
        self.adapter.verify.return_value = dict(self.ack, thread_id=str(uuid4()))
        self.assertEqual(self.deliver()["status"], "UNKNOWN")
        self.adapter.verify.return_value = dict(self.ack, turn_id=self.ticket["parent_turn"])
        with self.assertRaisesRegex(ValueError, "parent"):
            self.deliver()


if __name__ == "__main__":
    unittest.main()

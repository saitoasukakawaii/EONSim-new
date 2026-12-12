"""Offline 0.153.4 JSONL protocol fixtures. No Codex executable is needed."""

import copy
import hashlib
import sys
import io
import json
import queue
import unittest
from contextlib import contextmanager
from pathlib import Path
from unittest.mock import MagicMock, patch


sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.workflow import codex_session as adapter


THREAD = "10000000-0000-4000-8000-000000000001"
OTHER = "20000000-0000-4000-8000-000000000002"
OLD = "turn-old"
NEW = "turn-new"
MARK = "[EONSIM:delivery-0123456789]"
CWD = str(Path(__file__).resolve().parent)
SESSION = dict(thread_id=THREAD, cwd=CWD, model="fixture-model", effort="high", transport="stdio")
ACCOUNT = {"type": "chatgpt", "email": "fixture@example.invalid"}


def item(text=MARK, kind="userMessage", item_id="item-1"):
    return {"id": item_id, "type": kind, "content": [{"type": "text", "text": text}]}


def turn(tid, status, items=()):
    return {"id": tid, "status": status, "items": list(items), "itemsView": "full"}


def thread(state="idle", turns=None):
    return dict(id=THREAD, cwd=CWD, status={"type": state}, model=SESSION["model"],
                reasoningEffort="high", canAcceptDirectInput=True,
                turns=[turn(OLD, "completed")] if turns is None else turns)


def turn_event(method, status, items=(), tid=THREAD, turn_id=NEW):
    return {"method": method, "params": {"threadId": tid, "turn": turn(turn_id, status, items)}}


def item_event(method="item/started", tid=THREAD, turn_id=NEW):
    return {"method": method, "params": {"threadId": tid, "turnId": turn_id, "item": item()}}


def ack(tid=NEW):
    return {"id": 10, "result": {"turn": turn(tid, "inProgress")}}


class Peer:
    """Distinguish synchronous preflight reads from replies interleaved with events."""

    def __init__(self):
        self.before = thread("notLoaded")
        self.current = thread()
        self.resume = {"thread": thread(), "cwd": CWD, "model": SESSION["model"],
                       "reasoningEffort": SESSION["effort"]}
        self.accounts = [ACCOUNT, ACCOUNT]
        self.calls = []
        self.stream = [ack(), turn_event("turn/started", "inProgress", [item()]),
                       turn_event("turn/completed", "completed")]
        self.readbacks = []
        self.read_count = 0
        self.open = False
        self.activity_observed = False
        self.received = []

    @contextmanager
    def connect(self, transport):
        self.open = True
        try:
            yield self
        finally:
            self.open = False

    def call(self, method, params):
        self.calls.append((method, params))
        if method == "account/read":
            return {"account": self.accounts.pop(0)}
        if method == "thread/read":
            result = self.current if self.read_count else self.before
            self.read_count += 1
            return {"thread": copy.deepcopy(result)}
        if method == "thread/resume":
            return copy.deepcopy(self.resume)
        raise AssertionError(method)

    def send(self, method, params):
        self.calls.append((method, params))
        if method == "turn/start":
            return 10
        if method == "thread/read":
            snapshot = self.readbacks.pop(0) if self.readbacks else self.current
            self.stream.append({"id": 11, "result": {"thread": copy.deepcopy(snapshot)}})
            return 11
        raise AssertionError(method)

    def receive(self, timeout):
        if not self.stream:
            raise adapter._Disconnected
        msg = self.stream.pop(0)
        self.received.append(msg)
        return msg

    def methods(self):
        return [m for m, _ in self.calls]


class SessionTests(unittest.TestCase):
    def setUp(self):
        self.peer = Peer()
        guard = patch.object(adapter, "_connect", lambda transport: self.peer.connect(transport))
        guard.start()
        self.addCleanup(guard.stop)

    def dispatch(self, session=None, **kwargs):
        return adapter.dispatch(session or SESSION, "Continue the fixture.", MARK, **kwargs)

    def test_probe_is_read_only_and_does_not_refresh_token(self):
        result = adapter.probe(SESSION)
        self.assertEqual((result["status"], result["thread_id"], result["turn_id"]),
                         ("READY", THREAD, OLD))
        self.assertEqual(self.peer.calls, [
            ("account/read", {"refreshToken": False}),
            ("thread/read", {"threadId": THREAD, "includeTurns": True})])
        self.assertNotIn(ACCOUNT["email"], str(result))

    def test_desktop_unloaded_and_incomplete_is_busy_before_resume(self):
        for state, status in (("notLoaded", "interrupted"), ("idle", "failed"),
                              ("active", "completed"), ("idle", "inProgress"),
                              ("notLoaded", "unknown")):
            with self.subTest(state=state, status=status):
                self.peer = Peer()
                self.peer.before = thread(state, [turn(OLD, status)])
                self.assertEqual(self.dispatch()["status"], "BUSY")
                self.assertNotIn("thread/resume", self.peer.methods())
                self.assertNotIn("turn/start", self.peer.methods())

    def test_empty_history_and_older_in_progress(self):
        for turns in ([], [turn("older", "inProgress"), turn(OLD, "completed")]):
            with self.subTest(turns=len(turns)):
                self.peer = Peer()
                self.peer.before = thread("idle", turns)
                self.assertEqual(adapter.probe(SESSION)["status"], "BUSY")

    def test_deny_missing_or_mismatched_identity(self):
        for account in (None, {"type": "apiKey"}, {"type": "chatgpt", "email": ""}):
            with self.subTest(account_type=type(account).__name__):
                self.peer = Peer()
                self.peer.accounts = [account]
                self.assertEqual(self.dispatch()["status"], "BLOCKED")
                self.assertEqual(self.peer.methods(), ["account/read"])
        self.peer = Peer()
        self.assertEqual(adapter.probe(dict(SESSION, account_sha256="wrong"))["status"], "BLOCKED")
        pin = hashlib.sha256(ACCOUNT["email"].encode()).hexdigest()
        self.assertEqual(adapter.probe(dict(SESSION, account_sha256=pin))["status"], "READY")

    def test_bad_bindings_block_before_resume(self):
        for key, value in (("id", OTHER), ("cwd", "."), ("model", "other"),
                           ("reasoningEffort", None), ("status", {"type": "systemError"})):
            with self.subTest(key=key):
                self.peer = Peer()
                self.peer.before[key] = value
                self.assertEqual(self.dispatch()["status"], "BLOCKED")
                self.assertNotIn("thread/resume", self.peer.methods())
        self.peer = Peer()
        for bad in ("--last", None, "", THREAD.replace("-", "")):
            self.assertEqual(adapter.probe(dict(SESSION, thread_id=bad))["status"], "BLOCKED")
        self.assertFalse(self.peer.calls)

    def test_resume_and_final_gate(self):
        for change, status in (("model", "BLOCKED"), ("cwd", "BLOCKED"),
                               ("reasoningEffort", "BLOCKED"), ("id", "BLOCKED"),
                               ("active", "BUSY"), ("changed_tail", "BUSY"),
                               ("interrupted", "BUSY"), ("account", "BLOCKED"),
                               ("notLoaded", "BLOCKED")):
            with self.subTest(change=change):
                self.peer = Peer()
                if change == "account":
                    self.peer.accounts[-1] = dict(ACCOUNT, email="other@example.invalid")
                elif change == "id":
                    self.peer.resume["thread"]["id"] = OTHER
                elif change in ("model", "reasoningEffort", "cwd"):
                    self.peer.resume[change] = "wrong"
                elif change == "changed_tail":
                    self.peer.current["turns"].append(turn("interloper", "completed"))
                elif change == "interrupted":
                    self.peer.current["turns"][-1]["status"] = change
                else:
                    self.peer.current["status"]["type"] = change
                self.assertEqual(self.dispatch()["status"], status)
                self.assertNotIn("turn/start", self.peer.methods())

    def test_active_notification_during_attach_vetoes_idle_snapshot(self):
        self.peer.activity_observed = True
        result = self.dispatch()
        self.assertEqual((result["status"], result["reason"]), ("BUSY", "concurrent_activity"))
        self.assertNotIn("turn/start", self.peer.methods())

    def test_interrupted_resume_history_vetoes_idle_followup(self):
        self.peer.resume["thread"] = thread("idle", [turn(OLD, "interrupted")])
        self.assertEqual(self.dispatch()["status"], "BUSY")
        self.assertNotIn("turn/start", self.peer.methods())

    def test_stdio_receipt_precedes_completion_and_connection_stays_open(self):
        observations = []
        def save(result):
            observations.append((result.copy(), self.peer.open, len(self.peer.received)))

        self.peer.stream = [turn_event("turn/started", "inProgress"), item_event(), ack(),
                            item_event("item/completed"), turn_event("turn/completed", "failed")]
        result = self.dispatch(on_started=save)
        self.assertEqual((result["status"], result["turn_status"]), ("STARTED", "failed"))
        self.assertEqual(len(observations), 1)
        receipt, was_open, count = observations[0]
        self.assertEqual((receipt["thread_id"], receipt["turn_id"], was_open, count),
                         (THREAD, NEW, True, 3))
        self.assertFalse(self.peer.open)
        self.assertEqual(len(self.peer.received), 5)
        self.assertEqual(self.peer.methods().count("turn/start"), 1)
        self.assertEqual(dict(self.peer.calls)["thread/resume"], {"threadId": THREAD})
        start = dict(self.peer.calls)["turn/start"]
        self.assertEqual(set(start), {"threadId", "input", "model", "effort"})
        self.assertEqual(start["input"][0]["text"].splitlines()[-1], MARK)

    def test_stdio_callback_failure_still_drains(self):
        def broken(_):
            raise RuntimeError("private callback information")
        result = self.dispatch(on_started=broken)
        self.assertTrue(result["callback_failed"])
        self.assertEqual(result["turn_status"], "completed")
        self.assertNotIn("private", str(result))

    def test_earlier_interruption_does_not_block_a_completed_tail(self):
        for snapshot in (self.peer.before, self.peer.current, self.peer.resume["thread"]):
            snapshot["turns"].insert(0, turn("older", "interrupted"))
        self.assertEqual(self.dispatch()["status"], "STARTED")

    def test_observed_start_with_bad_ack_keeps_stdio_until_completion(self):
        self.peer.stream = [turn_event("turn/started", "inProgress", [item()]), ack(OLD),
                            turn_event("turn/completed", "completed")]
        result = self.dispatch()
        self.assertEqual(result["status"], "UNKNOWN")
        self.assertEqual(len(self.peer.received), 3)

    def test_proxy_can_disconnect_after_evidence(self):
        result = self.dispatch(dict(SESSION, transport="proxy"))
        self.assertEqual(result["status"], "STARTED")
        self.assertEqual(len(self.peer.stream), 1)

    def test_lost_connection_after_start_is_unknown_without_retry(self):
        self.peer.stream.pop()
        callbacks = []
        result = self.dispatch(on_started=callbacks.append)
        self.assertEqual((result["status"], result["turn_id"]), ("UNKNOWN", NEW))
        self.assertEqual(len(callbacks), 1)
        self.assertEqual(self.peer.methods().count("turn/start"), 1)

    def test_no_positive_receipt_from_foreign_events_ack_or_agent_text(self):
        for events in ([ack()], [ack(), turn_event("turn/started", "inProgress", [item()], OTHER)],
                       [ack(), turn_event("turn/started", "inProgress", [item()], turn_id="other")],
                       [ack(), turn_event("turn/started", "inProgress", [item(kind="agentMessage")])],
                       [ack(), turn_event("turn/started", "inProgress", [item(MARK+"\n"+MARK)])],
                       [ack(OLD)], [{"id": 10, "error": {"message": "private"}}]):
            with self.subTest(event_count=len(events)):
                self.peer = Peer()
                self.peer.stream = events + [turn_event("turn/completed", "completed")]
                callbacks = []
                result = self.dispatch(on_started=callbacks.append)
                self.assertEqual(result["status"], "UNKNOWN")
                self.assertFalse(callbacks)
                self.assertEqual(self.peer.methods().count("turn/start"), 1)

    def test_terminal_readback_when_active_read_has_no_marker(self):
        self.peer.readbacks = [thread(), thread(turns=[turn(NEW, "completed", [item()])])]
        self.peer.stream = [ack(), turn_event("turn/started", "inProgress"),
                            turn_event("turn/completed", "completed")]
        result = self.dispatch()
        self.assertEqual((result["status"], result["turn_status"]), ("STARTED", "completed"))
        self.assertEqual(self.peer.methods().count("thread/read"), 4)

    def test_verify_unique_original_user_message_and_optional_turn_pin(self):
        self.peer.before = thread("active", [turn(NEW, "inProgress", [item()])])
        result = adapter.verify(dict(SESSION, turn_id=NEW), MARK)
        self.assertEqual((result["status"], result["turn_id"]), ("STARTED", NEW))
        self.assertEqual(adapter.verify(dict(SESSION, turn_id=OLD), MARK)["status"], "UNKNOWN")
        self.assertTrue(set(self.peer.methods()) <= {"account/read", "thread/read"})

    def test_verify_absence_ambiguity_and_incomplete_history(self):
        for turns, expected in (([turn(OLD, "completed", [item("prefix "+MARK)])], "UNKNOWN"),
                                ([turn(OLD, "completed", [item(kind="agentMessage")])], "UNKNOWN"),
                                ([turn(OLD, "completed", [item(), item(item_id="i2")])], "UNKNOWN"),
                                ([turn(OLD, "completed", [item()]),
                                  turn(NEW, "completed", [item()])], "UNKNOWN"),
                                ([dict(turn(OLD, "completed"), itemsView="summary")], "BLOCKED")):
            with self.subTest(expected=expected):
                self.peer = Peer()
                self.peer.before = thread(turns=turns)
                self.assertEqual(adapter.verify(SESSION, MARK)["status"], expected)

    def test_duplicate_delivery_or_invalid_prompt_never_sends(self):
        self.peer.before = thread(turns=[turn(OLD, "completed", [item()])])
        self.assertEqual(self.dispatch()["turn_id"], OLD)
        self.assertNotIn("thread/resume", self.peer.methods())
        for prompt, marker in (("x", ""), ("x", "a\nb"), ("inline "+MARK, MARK),
                               (MARK+"\n"+MARK, MARK)):
            result = adapter.dispatch(SESSION, prompt, marker)
            self.assertEqual(result["status"], "BLOCKED")
        self.assertNotIn("turn/start", self.peer.methods())


class WireTests(unittest.TestCase):
    def test_server_requests_and_interleaved_notifications(self):
        channel = object.__new__(adapter._Wire)
        channel.serial = 0
        channel.watch_thread = THREAD
        channel.activity_observed = False
        channel.process = MagicMock()
        channel.process.stdin = io.BytesIO()
        channel.inbox = queue.Queue()
        for frame in ({"id": 1, "method": "item/commandExecution/requestApproval"},
                      {"method": "thread/status/changed", "params": {}},
                      {"id": True, "result": {"wrong": True}},
                      {"id": 1, "result": {"ok": True}}):
            channel.inbox.put(frame)
        self.assertEqual(channel.call("account/read", {"refreshToken": False}), {"ok": True})
        request, refusal = map(json.loads, channel.process.stdin.getvalue().splitlines())
        self.assertEqual(request["params"], {"refreshToken": False})
        self.assertEqual(refusal["error"]["code"], -32601)
        self.assertNotIn("result", refusal)

    def test_fixed_transport_arguments_and_handshake(self):
        for transport, flag in (("proxy", "proxy"), ("stdio", "--stdio")):
            with self.subTest(transport=transport):
                proc = MagicMock()
                proc.__enter__.return_value = proc
                proc.stdin = MagicMock()
                proc.stdout = io.BytesIO(b'{"id":1,"result":{"userAgent":"fixture"}}\n')
                with patch.object(adapter.shutil, "which", return_value="fixture-codex"), \
                        patch.object(adapter.subprocess, "Popen", return_value=proc) as spawn:
                    with adapter._connect(transport):
                        pass
                self.assertEqual(spawn.call_args.args[0], ["fixture-codex", "app-server", flag])
                sent = [json.loads(c.args[0]) for c in proc.stdin.write.call_args_list]
                self.assertEqual([v["method"] for v in sent], ["initialize", "initialized"])
                self.assertFalse(spawn.call_args.kwargs.get("shell", False))


if __name__ == "__main__":
    unittest.main()

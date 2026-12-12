"""Local Codex app-server client for an explicitly bound, existing thread.

session requires thread_id (canonical UUID), absolute cwd, model and effort.
transport defaults to stdio on Windows and proxy elsewhere. No automatic
transport switch. Optional account_sha256 pins the SHA-256 of the signed-in
ChatGPT email (stripped, casefolded, UTF-8). verify also accepts turn_id.
Model and effort come only from the bound thread's trusted local ticket.
The default resume ceiling is read-only and offline. A trusted local
resume_permissions snapshot pins inherited workspace/reviewer settings.

Every result has status, thread_id, turn_id and a non-sensitive reason code.
probe returns READY/BUSY/BLOCKED and the last observed turn ID when available.
dispatch returns STARTED for a uniquely marked turn, BUSY/BLOCKED before
submission, or UNKNOWN for uncertain delivery. Never retry on UNKNOWN without
reconciliation. verify is read-only and returns STARTED/UNKNOWN/BLOCKED.
STARTED attests delivery, including when a later terminal outcome is failed.

dispatch(..., on_started=callback) synchronously calls callback(receipt) once
on fresh, correlated start evidence. Keep callbacks short. With stdio the
caller must keep the process running until dispatch returns. The final receipt
includes turn_status when a terminal notification was observed. The caller
owns durable deduplication and serializes competing dispatches for a thread.
"""

import hashlib
import json
import os
import queue
import re
import shutil
import subprocess
import threading
import time
import uuid
from collections import Counter
from contextlib import contextmanager
from pathlib import Path


_RPC_TIMEOUT = 15
_TERMINAL = ("completed", "failed", "interrupted")
_TURN_STATUSES = _TERMINAL + ("inProgress",)


class _Stop(Exception):
    def __init__(self, reason, status="BLOCKED", turn_id=None):
        super().__init__(reason)
        self.reason, self.status, self.turn_id = reason, status, turn_id


def _rpc_info(method, error):
    # Persist only enumerated diagnostics. JSON-RPC message/data can include
    # local paths, account details, or entire prompts.
    error = error if isinstance(error, dict) else {}
    code = error.get("code")
    code = code if type(code) is int and -(2**31) <= code < 2**31 else None
    category = {-32700: "parse", -32600: "invalid_request", -32601: "method_not_found",
                -32602: "invalid_params", -32603: "internal"}.get(code, "other")
    message = error.get("message")
    if isinstance(message, str):
        for label, pattern in (
            ("thread_busy", r"already (?:loaded|active|running)|in progress|busy"),
            ("thread_missing", r"unknown thread|thread not found|no rollout found"),
            ("permissions", r"permission|sandbox|approval"),
            ("auth", r"authentication|unauthorized|login required"),
            ("unsupported", r"unsupported|not supported"),
            ("config", r"configuration|invalid config"),
        ):
            if re.search(pattern, message[:1024], flags=re.I):
                category = label
                break
    return dict(method=method, code=code, category=category)


class _Disconnected(Exception):
    pass


def _receipt(status, thread_id, turn_id=None, reason=None, **fields):
    return dict(status=status, thread_id=thread_id, turn_id=turn_id,
                reason=reason, **fields)


def _thread_id(session):
    value = session.get("thread_id") if isinstance(session, dict) else None
    try:
        parsed = uuid.UUID(value) if isinstance(value, str) else None
    except ValueError:
        return None
    return str(parsed) if parsed and parsed.int and str(parsed) == value.lower() else None


def _id(value):
    return isinstance(value, str) and re.fullmatch(r"[A-Za-z0-9_-]{1,128}", value) is not None


def _same_cwd(left, right):
    # Path resolution and case folding use the local host's filesystem rules.
    return (isinstance(left, str) and Path(left).is_absolute()
            and os.path.normcase(os.path.realpath(left)) ==
            os.path.normcase(os.path.realpath(right)))


def _settings(session):
    if not _thread_id(session):
        raise _Stop("invalid_thread_id")
    if not all(isinstance(session.get(k), str) and session[k].strip()
               for k in ("cwd", "model", "effort")):
        raise _Stop("invalid_session")
    if not Path(session["cwd"]).is_absolute() or not Path(session["cwd"]).is_dir():
        raise _Stop("invalid_cwd")
    transport = session.get("transport", "stdio" if os.name == "nt" else "proxy")
    if transport not in ("stdio", "proxy"):
        raise _Stop("invalid_transport")
    if "parent_turn" in session and not _id(session["parent_turn"]):
        raise _Stop("invalid_parent_turn")
    return transport


class _Wire:
    """Single caller, one request stream and one UTF-8 JSONL reader."""

    def __init__(self, process):
        self.process = process
        self.inbox = queue.Queue()
        self.serial = 0
        self.watch_thread = None
        self.activity_observed = False
        self.settings_update = None
        self.reader = threading.Thread(target=self._read, daemon=True)
        self.reader.start()

    def _read(self):
        try:
            for line in self.process.stdout:
                message = json.loads(line)
                if not isinstance(message, dict):
                    break
                self.inbox.put(message)
        except (ValueError, OSError, RecursionError):
            pass
        finally:
            self.inbox.put(None)

    def write(self, message):
        self.process.stdin.write((json.dumps(message, separators=(",", ":")) + "\n").encode())
        self.process.stdin.flush()

    def send(self, method, params):
        self.serial += 1
        self.write({"id": self.serial, "method": method, "params": params})
        return self.serial

    def receive(self, timeout):
        msg = self.inbox.get(timeout=timeout)
        if msg is None:
            raise _Disconnected
        if "method" in msg and "id" in msg:
            # Includes approval, user-input and credential-refresh requests.
            self.write({"id": msg["id"], "error": {"code": -32601,
                        "message": "Client method unsupported"}})
            return {}
        p = msg.get("params")
        if self.watch_thread and isinstance(p, dict) and p.get("threadId") == self.watch_thread:
            state = p.get("status")
            if (msg.get("method") == "turn/started" or
                    (msg.get("method") == "thread/status/changed" and
                     isinstance(state, dict) and state.get("type") == "active")):
                self.activity_observed = True
            if msg.get("method") == "thread/settings/updated":
                self.settings_update = p.get("threadSettings") or {}
        return msg

    def call(self, method, params):
        rid = self.send(method, params)
        deadline = time.monotonic() + _RPC_TIMEOUT
        while True:
            msg = self.receive(max(0, deadline - time.monotonic()))
            if _reply(msg, rid):
                if "error" in msg or not isinstance(msg.get("result"), dict):
                    failure = _Stop("rpc_rejected_" + method.replace("/", "_"))
                    failure.rpc = _rpc_info(method, msg.get("error"))
                    raise failure
                return msg["result"]
            if time.monotonic() >= deadline:
                raise queue.Empty


def _reply(msg, rid):
    return ("method" not in msg and type(msg.get("id")) is int and msg["id"] == rid)


@contextmanager
def _connect(transport):
    binary = shutil.which("codex.exe" if os.name == "nt" else "codex")
    if not binary:
        raise _Stop("codex_unavailable")
    command = [binary, "app-server", "proxy" if transport == "proxy" else "--stdio"]
    with subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          stderr=subprocess.DEVNULL) as process:
        wire = _Wire(process)
        try:
            wire.call("initialize", {"clientInfo": {"name": "eonsim_workflow", "version": "1"},
                                     "capabilities": {"experimentalApi": True}})
            wire.write({"method": "initialized"})
            yield wire
        finally:
            try:
                process.stdin.close()
            except OSError:
                pass
            try:
                process.wait(timeout=3)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait()
            wire.reader.join(timeout=1)


def _account(wire, session):
    result = wire.call("account/read", {"refreshToken": False})
    account = result.get("account")
    if not isinstance(account, dict):
        raise _Stop("account_unavailable")
    email = account.get("email")
    if account.get("type") != "chatgpt" or not isinstance(email, str) or not email.strip():
        raise _Stop("unverifiable_account")
    fingerprint = hashlib.sha256(email.strip().casefold().encode()).hexdigest()
    if "account_sha256" in session and session["account_sha256"] != fingerprint:
        raise _Stop("account_mismatch")
    return fingerprint


def _bound(result, session):
    t = result.get("thread")
    if not isinstance(t, dict) or t.get("id") != _thread_id(session):
        raise _Stop("thread_mismatch")
    if not _same_cwd(t.get("cwd"), session["cwd"]):
        raise _Stop("cwd_mismatch")
    if t.get("model") != session["model"]:
        raise _Stop("model_mismatch")
    if t.get("reasoningEffort") != session["effort"]:
        raise _Stop("effort_mismatch")
    return t


def _builtin(profile, name):
    return (profile == name or
            (isinstance(profile, dict) and profile.get("id") == name
             and profile.get("extends") is None and set(profile) <= {"id", "extends"}))


def _permissions(session):
    # A v1 controller ticket has no original permission snapshot. Never guess
    # workspace-write from a cwd, a branch, or the server's local defaults.
    policy = session.get("resume_permissions", {
        "approvalPolicy": "on-request", "approvalsReviewer": "user",
        "sandbox": {"type": "readOnly", "networkAccess": False},
    })
    if (not isinstance(policy, dict)
            or policy.get("approvalPolicy") not in ("on-request", "untrusted")
            or policy.get("approvalsReviewer") not in ("user", "auto_review")):
        raise _Stop("unsafe_permission_binding")
    sandbox = policy.get("sandbox")
    if not isinstance(sandbox, dict) or sandbox.get("networkAccess") is not False:
        raise _Stop("unsafe_permission_binding")
    profile = policy.get("activePermissionProfile")
    if sandbox.get("type") == "workspaceWrite":
        if ("activePermissionProfile" not in policy
                or (profile is not None and not _builtin(profile, ":workspace"))
                or not isinstance(policy.get("runtimeWorkspaceRoots"), list)
                or not isinstance(sandbox.get("writableRoots"), list)
                or not all(isinstance(root, str) and Path(root).is_absolute()
                           for root in policy["runtimeWorkspaceRoots"] + sandbox["writableRoots"])
                or any(type(sandbox.get(k)) is not bool for k in
                       ("excludeTmpdirEnvVar", "excludeSlashTmp"))):
            raise _Stop("incomplete_permission_binding")
    elif (sandbox.get("type") != "readOnly"
          or (profile is not None and not _builtin(profile, ":read-only"))):
        raise _Stop("unsafe_permission_binding")
    return policy


def _check_permissions(result, policy):
    # Compare the *effective* policy, including extra roots and tmp flags.
    # Do not construct a workspace-write policy from a lossy projection.
    profile = result.get("activePermissionProfile")
    if "activePermissionProfile" in policy:
        profile_ok = profile == policy["activePermissionProfile"]
    else:
        profile_ok = profile is None or _builtin(profile, ":read-only")
    sandbox = result.get("sandbox")
    scope_ok = (sandbox == policy["sandbox"] and ("runtimeWorkspaceRoots" not in policy or
                result.get("runtimeWorkspaceRoots") == policy["runtimeWorkspaceRoots"]))
    if policy.get("allowNarrowerWorkspace") is True and policy["sandbox"]["type"] == "workspaceWrite":
        # The local ceiling may include more roots than an independent app-server materializes.
        # Never add one to the app-server or assume an unknown profile is a built-in one.
        profile_ok = profile is None or _builtin(profile, ":workspace")
        expected = policy["sandbox"]

        def subset(actual, allowed):
            return isinstance(actual, list) and all(
                isinstance(path, str) and Path(path).is_absolute()
                and any(_same_cwd(path, root) for root in allowed) for path in actual)

        scope_ok = (isinstance(sandbox, dict) and sandbox.get("type") == "workspaceWrite"
                    and set(sandbox) <= set(expected)
                    and subset(sandbox.get("writableRoots", []), expected["writableRoots"])
                    and subset(result.get("runtimeWorkspaceRoots", []), policy["runtimeWorkspaceRoots"])
                    and all(type(sandbox.get(k, False)) is bool and (not expected[k] or sandbox.get(k))
                            for k in ("excludeTmpdirEnvVar", "excludeSlashTmp")))
    if (result.get("approvalPolicy") != policy["approvalPolicy"]
            or result.get("approvalsReviewer") != policy["approvalsReviewer"]
            or not profile_ok
            or not scope_ok or sandbox.get("networkAccess") is not False):
        raise _Stop("resume_permissions_mismatch")


def _check_update(settings, session):
    if (not isinstance(settings, dict)
            or settings.get("model") != session["model"]
            or settings.get("effort") != session["effort"]
            or not _same_cwd(settings.get("cwd"), session["cwd"])):
        raise _Stop("thread_settings_changed")
    _check_permissions(dict(settings, sandbox=settings.get("sandboxPolicy")),
                       _permissions(session))


def _history(wire, session):
    result = wire.call("thread/read", {"threadId": _thread_id(session), "includeTurns": True})
    return _bound(result, session)


def _turns(t):
    turns = t.get("turns")
    if not isinstance(turns, list):
        raise _Stop("history_unavailable")
    ids = set()
    for turn in turns:
        if not isinstance(turn, dict) or not _id(turn.get("id")) or turn["id"] in ids:
            raise _Stop("invalid_turn_history")
        ids.add(turn["id"])
    return turns


def _idle(t, *, resumed=False):
    turns = _turns(t)
    last = turns[-1]["id"] if turns else None
    state = t.get("status")
    state = state.get("type") if isinstance(state, dict) else None
    if state == "active" or any(turn.get("status") == "inProgress" for turn in turns):
        raise _Stop("active_turn", "BUSY", last)
    if not turns or turns[-1].get("status") != "completed":
        raise _Stop("last_turn_not_completed", "BUSY", last)
    if state != "idle" and (state != "notLoaded" or resumed):
        raise _Stop("idle_unverified", turn_id=last)
    if t.get("canAcceptDirectInput") is False:
        raise _Stop("direct_input_unavailable", turn_id=last)
    return last


def _preflight(wire, session, thread):
    last = _idle(thread)
    if wire.activity_observed:
        raise _Stop("concurrent_activity", "BUSY", last)
    if "parent_turn" in session and last != session["parent_turn"]:
        raise _Stop("unexpected_parent_turn", turn_id=last)
    _permissions(session)
    return last


def _marker_ok(marker):
    if (not isinstance(marker, str) or not marker or marker.strip() != marker
            or marker.splitlines() != [marker]):
        raise _Stop("invalid_marker")


def _marked_prompt(prompt, marker):
    _marker_ok(marker)
    if not isinstance(prompt, str) or not prompt.strip():
        raise _Stop("invalid_prompt")
    if marker not in prompt:
        return prompt + "\n\n" + marker
    if prompt.count(marker) == 1 and prompt.splitlines().count(marker) == 1:
        return prompt
    raise _Stop("ambiguous_prompt_marker")


def _count(item, marker):
    if not isinstance(item, dict) or not isinstance(item.get("type"), str):
        raise _Stop("incomplete_item_history")
    if item["type"] != "userMessage":
        return 0
    content = item.get("content")
    if not isinstance(content, list):
        raise _Stop("incomplete_item_history")
    total = 0
    for entry in content:
        if not isinstance(entry, dict) or not isinstance(entry.get("type"), str):
            raise _Stop("incomplete_item_history")
        if entry["type"] == "text":
            if not isinstance(entry.get("text"), str):
                raise _Stop("incomplete_item_history")
            total += entry["text"].splitlines().count(marker)
    return total


def _matches(t, marker):
    found = Counter()
    for turn in _turns(t):
        if turn.get("itemsView", "full") != "full" or not isinstance(turn.get("items"), list):
            raise _Stop("incomplete_item_history")
        n = sum(_count(item, marker) for item in turn["items"])
        if n:
            found[turn["id"]] = n
    return found


def _prior(t, marker, session):
    found = _matches(t, marker)
    if not found:
        return None
    tid = _thread_id(session)
    if sum(found.values()) != 1:
        return _receipt("UNKNOWN", tid, reason="ambiguous_marker")
    turn_id = next(iter(found))
    if "parent_turn" in session:
        ids = [turn["id"] for turn in t["turns"]]
        pos = ids.index(turn_id)
        if (not pos or ids[pos - 1] != session["parent_turn"]
                or t["turns"][pos - 1].get("status") != "completed"):
            return _receipt("UNKNOWN", tid, reason="marker_parent_mismatch")
    if "turn_id" in session and session["turn_id"] is not None and session["turn_id"] != turn_id:
        return _receipt("UNKNOWN", tid, reason="turn_mismatch")
    turn = next(turn for turn in t["turns"] if turn["id"] == turn_id)
    if turn.get("status") not in _TURN_STATUSES:
        return _receipt("UNKNOWN", tid, turn_id, "turn_status_unverified")
    return _receipt("STARTED", tid, turn_id, "marker_in_history", turn_status=turn["status"])


_IO_ERRORS = (OSError, ValueError, _Disconnected, queue.Empty)


def inspect_thread(session):
    """Read the pinned account and history without attaching or starting a turn."""
    tid = _thread_id(session)
    facts = {}
    try:
        with _connect(_settings(session)) as wire:
            wire.watch_thread = tid
            _account(wire, session)
            facts["account_pinned"] = bool(session.get("account_sha256"))
            t = _history(wire, session)
            turns = _turns(t)
            state = t.get("status")
            state = state.get("type") if isinstance(state, dict) else None
            facts["thread_state"] = state if state in ("notLoaded", "idle", "active") else "unknown"
            last = turns[-1].get("status") if turns else None
            facts["last_status"] = last if last in _TURN_STATUSES else "unknown"
            facts["parent_matches"] = bool(turns and turns[-1]["id"] == session.get("parent_turn"))
            turn = _preflight(wire, session, t)
            return _receipt("READY", tid, turn, "last_turn_completed", **facts)
    except _Stop as exc:
        if hasattr(exc, "rpc"):
            facts["rpc"] = exc.rpc
        return _receipt(exc.status, tid, exc.turn_id, exc.reason, **facts)
    except _IO_ERRORS:
        return _receipt("BLOCKED", tid, reason="transport_unavailable", **facts)


def probe(session: dict) -> dict:
    return inspect_thread(session)


def verify(session: dict, marker: str) -> dict:
    """Read-only reconciliation, also valid while the original thread is busy."""
    tid = _thread_id(session)
    try:
        _marker_ok(marker)
        with _connect(_settings(session)) as wire:
            _account(wire, session)
            return (_prior(_history(wire, session), marker, session)
                    or _receipt("UNKNOWN", tid, reason="marker_absent"))
    except _Stop as exc:
        return _receipt(exc.status, tid, exc.turn_id, exc.reason)
    except _IO_ERRORS:
        return _receipt("BLOCKED", tid, reason="transport_unavailable")


class _Events:
    """Accumulate only identifiers/counts for matching notifications, even before ACK."""

    def __init__(self, tid, marker):
        self.tid = tid
        self.marker = marker
        self.started = set()
        self.ended = {}
        self.items = {}
        self.invalid = False

    def observe(self, msg):
        p = msg.get("params")
        if not isinstance(p, dict) or p.get("threadId") != self.tid:
            return
        method = msg.get("method")
        if method in ("turn/started", "turn/completed"):
            turn = p.get("turn")
            if (not isinstance(turn, dict) or not _id(turn.get("id"))
                    or turn.get("threadId", self.tid) != self.tid):
                self.invalid = True
                return
            turn_id = turn["id"]
            if p.get("turnId", turn_id) != turn_id:
                self.invalid = True
                return
            if method == "turn/started" and turn.get("status") == "inProgress":
                if turn_id in self.ended:
                    self.invalid = True
                self.started.add(turn_id)
            elif method == "turn/completed" and turn.get("status") in _TERMINAL:
                if self.ended.get(turn_id, turn["status"]) != turn["status"]:
                    self.invalid = True
                self.ended[turn_id] = turn["status"]
            else:
                self.invalid = True
            items = turn.get("items", [])
        elif method in ("item/started", "item/completed") and _id(p.get("turnId")):
            turn_id, items = p["turnId"], [p.get("item")]
        else:
            return
        if not isinstance(items, list):
            self.invalid = True
            return
        for item in items:
            try:
                n = _count(item, self.marker)
            except _Stop:
                self.invalid = True
                continue
            if n:
                if not _id(item.get("id")):
                    self.invalid = True
                    continue
                self.items[turn_id, item["id"]] = n

    def counts(self):
        counts = Counter()
        for (turn_id, _), n in self.items.items():
            counts[turn_id] += n
        return counts


def _follow(wire, session, transport, marker, request_id, old_ids, callback):
    tid = _thread_id(session)
    events = _Events(tid, marker)
    target = None
    notified = callback_failed = False
    history_id = None
    history_phase = None
    checked_phases = set()
    history_counts = Counter()
    bad_ack = False
    rpc = None
    deadline = time.monotonic() + _RPC_TIMEOUT

    def outcome(status, reason):
        result = _receipt(status, tid, target, reason)
        if target in events.ended:
            result["turn_status"] = events.ended[target]
        if rpc is not None:
            result["rpc"] = rpc
        if callback_failed:
            result["callback_failed"] = True
        return result

    while True:
        # A private server can terminate its turn on stdin EOF. Once submitted,
        # keep pumping even across quiet periods and callback failures.
        observed_running = events.started.difference(events.ended, old_ids)
        owned = transport == "stdio" and (observed_running or
                                          (target is not None and target not in events.ended))
        if not owned and time.monotonic() >= deadline:
            return outcome("UNKNOWN", "observation_timeout")
        timeout = None if owned else max(0, deadline - time.monotonic())
        try:
            msg = wire.receive(timeout)
        except _IO_ERRORS:
            return outcome("UNKNOWN", "start_observation_lost")
        if _reply(msg, request_id):
            if "error" in msg:
                rpc = _rpc_info("turn/start", msg["error"])
            result = msg.get("result")
            turn = result.get("turn") if isinstance(result, dict) else None
            if (target is not None or bad_ack or "error" in msg
                    or not isinstance(turn, dict) or not _id(turn.get("id"))
                    or turn["id"] in old_ids or turn.get("status") != "inProgress"
                    or turn.get("threadId", tid) != tid or result.get("threadId", tid) != tid
                    or result.get("turnId", turn["id"]) != turn["id"]):
                bad_ack = True
                events.invalid = True
            else:
                target = turn["id"]
        elif _reply(msg, history_id):
            history_id = None
            checked_phases.add(history_phase)
            try:
                result = msg.get("result")
                if isinstance(result, dict) and "error" not in msg:
                    history_counts |= _matches(_bound(result, session), marker)
            except _Stop:
                events.invalid = True
        else:
            p = msg.get("params")
            if isinstance(p, dict) and p.get("threadId") == tid:
                if msg.get("method") == "model/rerouted":
                    events.invalid = True
                if msg.get("method") == "thread/settings/updated":
                    try:
                        _check_update(p.get("threadSettings"), session)
                    except _Stop:
                        events.invalid = True
            events.observe(msg)
            if msg.get("method") == "turn/completed" and (target is None or target in events.ended):
                # A long turn may outlive the original ACK/readback deadline.
                deadline = time.monotonic() + _RPC_TIMEOUT

        # A malformed reply can precede a real start. Do not close our private
        # server on that reply while it can still be producing notifications.
        if bad_ack and (transport == "proxy" or (events.ended and
                not events.started.difference(events.ended, old_ids))):
            return outcome("UNKNOWN", "start_ack_unverified")
        if not target:
            continue
        counts = events.counts() | history_counts
        proven = (not events.invalid and events.started.difference(old_ids) == {target}
                  and counts == {target: 1})
        if proven and not notified:
            notified = True
            if callback is not None:
                try:
                    callback(outcome("STARTED", "start_observed"))
                except Exception:
                    callback_failed = True
            if transport == "proxy":
                return outcome("STARTED", "start_observed")
        if target in events.ended:
            if proven:
                return outcome("STARTED", "completion_observed")
            if "terminal" in checked_phases or events.invalid or target not in events.started:
                return outcome("UNKNOWN", "completion_without_unique_start")
        phase = "terminal" if target in events.ended else "active"
        if (target in events.started and not proven and not events.invalid
                and history_id is None and phase not in checked_phases):
            # Some servers do not include user input in turn/started. Events
            # can continue arriving before this read's response.
            try:
                history_id = wire.send("thread/read", {"threadId": tid, "includeTurns": True})
                history_phase = phase
                deadline = time.monotonic() + _RPC_TIMEOUT
            except OSError:
                # The read half can still carry the original turn's terminal event.
                checked_phases.add(phase)
                if phase == "terminal":
                    return outcome("UNKNOWN", "terminal_history_unavailable")


def dispatch(session: dict, prompt: str, marker: str, *, on_started=None) -> dict:
    """Resume by UUID, recheck the idle boundary, and issue at most one turn/start."""
    tid = _thread_id(session)
    submitted = False
    try:
        transport = _settings(session)
        message = _marked_prompt(prompt, marker)
        if on_started is not None and not callable(on_started):
            raise _Stop("invalid_callback")
        with _connect(transport) as wire:
            wire.watch_thread = tid
            identity = _account(wire, session)
            before = _history(wire, session)
            last = _preflight(wire, session, before)
            prior = _prior(before, marker, session)
            if prior:
                return prior
            policy = _permissions(session)
            params = {"threadId": tid, "model": session["model"],
                      "config": {"model_reasoning_effort": session["effort"]}}
            if "resume_permissions" not in session:
                params["sandbox"] = "read-only"
            # Inherit a pinned policy without sending any permission override.
            # If the server uses different defaults, stop before turn/start.
            resumed = wire.call("thread/resume", params)
            bound = _bound(resumed, session)
            if (resumed.get("model") != session["model"]
                    or resumed.get("reasoningEffort") != session["effort"]
                    or not _same_cwd(resumed.get("cwd"), session["cwd"])):
                raise _Stop("resume_settings_mismatch")
            _check_permissions(resumed, policy)
            if bound.get("canAcceptDirectInput") is False:
                raise _Stop("direct_input_unavailable", turn_id=last)
            if isinstance(bound.get("status"), dict) and bound["status"].get("type") == "active":
                raise _Stop("active_turn", "BUSY", last)
            if bound.get("turns") and _idle(bound) != last:
                raise _Stop("last_turn_changed", "BUSY")
            if _account(wire, session) != identity:
                raise _Stop("account_changed")
            current = _history(wire, session)
            if _idle(current, resumed=True) != last:
                raise _Stop("last_turn_changed", "BUSY")
            prior = _prior(current, marker, session)
            if prior:
                return prior
            if wire.activity_observed:
                raise _Stop("concurrent_activity", "BUSY", last)
            if getattr(wire, "settings_update", None) is not None:
                _check_update(wire.settings_update, session)
            submitted = True  # A pipe write may have reached the server before failing.
            rid = wire.send("turn/start", {"threadId": tid, "model": session["model"],
                            "effort": session["effort"], "input": [{"type": "text",
                            "text": message, "text_elements": []}]})
            return _follow(wire, session, transport, marker, rid,
                           {v["id"] for v in current["turns"]}, on_started)
    except _Stop as exc:
        receipt = _receipt("UNKNOWN" if submitted else exc.status, tid, exc.turn_id, exc.reason)
        if hasattr(exc, "rpc"):
            receipt["rpc"] = exc.rpc
        if not submitted:
            receipt["submission"] = "not_sent"
        return receipt
    except KeyboardInterrupt:
        if not submitted:
            raise
        return _receipt("UNKNOWN", tid, reason="dispatch_interrupted")
    except _IO_ERRORS:
        return _receipt("UNKNOWN" if submitted else "BLOCKED", tid, reason="transport_unavailable")

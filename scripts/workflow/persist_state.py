"""Persistent task DAG. One local Linux/WSL controller owns side effects."""
import contextlib
import hashlib
import json
import math
import re
import sqlite3
import time
from graphlib import TopologicalSorter
from pathlib import Path

ID = re.compile(r"[a-zA-Z0-9][a-zA-Z0-9_-]{0,63}\Z")
SHA = re.compile(r"[0-9a-f]{40}\Z")
DIGEST = re.compile(r"[0-9a-f]{64}\Z")
ACTIONS = ("DEVELOP", "PUBLISH", "DISPATCH", "POLL", "REVIEW", "PR", "PR_POLL")
MODEL = {"DEVELOP", "REVIEW"}
TERMINAL = {"ACCEPTED", "BLOCKED_HARD", "DEFERRED"}
MAX_RECEIPT = 256 * 1024
NEXT = {
    "DEVELOP": {"DEVELOP", "PUBLISH"},
    "PUBLISH": {"PUBLISH", "DISPATCH", "DEVELOP"},
    "DISPATCH": {"DISPATCH", "POLL"},
    "POLL": {"POLL", "DISPATCH", "REVIEW"},
    "REVIEW": {"REVIEW", "DEVELOP", "PR", "ACCEPTED"},
    "PR": {"PR", "PR_POLL", "ACCEPTED"},
    "PR_POLL": {"PR_POLL", "DEVELOP", "ACCEPTED"},
}


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(value):
    return hashlib.sha256(canonical(value).encode()).hexdigest()


def relative(name):
    if not isinstance(name, str) or not name or "\\" in name:
        raise ValueError("invalid relative path")
    p = Path(name)
    if p.is_absolute() or any(x in (".", "..", ".git") for x in name.split("/")) or "//" in name:
        raise ValueError("unsafe relative path")
    return p


def positive(x, name):
    if type(x) is not int or x <= 0:
        raise ValueError("invalid " + name)
    return x


def validate_task(t):
    keys = {"id", "goal", "acceptance", "needs", "base", "spec", "spec_sha256",
            "protected", "allowed", "model_calls", "repairs", "batches",
            "cpu_hours", "disk_mib", "pr"}
    if not isinstance(t, dict) or set(t) != keys:
        raise ValueError("task fields must match the PERSIST v1 contract")
    if not isinstance(t["id"], str) or not ID.fullmatch(t["id"]):
        raise ValueError("invalid task id")
    for k in ("goal", "acceptance"):
        if not isinstance(t[k], str) or not t[k].strip() or len(t[k]) > 12000:
            raise ValueError("missing or oversized " + k)
    if not SHA.fullmatch(t["base"]) or not DIGEST.fullmatch(t["spec_sha256"]):
        raise ValueError("pin the base commit and plan SHA-256")
    relative(t["spec"])
    if not isinstance(t["needs"], list) or len(set(t["needs"])) != len(t["needs"]) or not all(
            isinstance(x, str) and ID.fullmatch(x) for x in t["needs"]):
        raise ValueError("invalid dependencies")
    if not isinstance(t["protected"], dict) or t["protected"].get(t["spec"]) != t["spec_sha256"]:
        raise ValueError("protect the approved plan and verifier sources")
    for p, h in t["protected"].items():
        relative(p)
        if not DIGEST.fullmatch(h):
            raise ValueError("invalid protected digest")
    if not isinstance(t["allowed"], list) or not t["allowed"]:
        raise ValueError("explicit write allowlist required")
    for p in t["allowed"]:
        relative(p.rstrip("/"))
    for k in ("model_calls", "repairs", "batches", "disk_mib"):
        positive(t[k], k)
    if type(t["cpu_hours"]) not in (int, float) or not math.isfinite(t["cpu_hours"]) or t["cpu_hours"] <= 0:
        raise ValueError("positive finite CPU-hour budget required")
    if t["disk_mib"] < t["batches"]:
        raise ValueError("at least one MiB per batch reservation required")
    if type(t["pr"]) is not bool:
        raise ValueError("pr must be boolean")
    return t


class Ledger:
    def __init__(self, path):
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
        self.db = sqlite3.connect(path, isolation_level=None, timeout=30)
        self.db.row_factory = sqlite3.Row
        self.db.execute("PRAGMA journal_mode=WAL")
        self.db.execute("PRAGMA synchronous=FULL")
        self.db.executescript("""
        CREATE TABLE IF NOT EXISTS task(
          id TEXT PRIMARY KEY, spec TEXT NOT NULL, phase TEXT NOT NULL,
          context TEXT NOT NULL DEFAULT '{}', calls INTEGER NOT NULL DEFAULT 0,
          repairs INTEGER NOT NULL DEFAULT 0, batches INTEGER NOT NULL DEFAULT 0,
          failures INTEGER NOT NULL DEFAULT 0, due REAL NOT NULL DEFAULT 0,
          inflight TEXT, seq INTEGER NOT NULL DEFAULT 0);
        CREATE TABLE IF NOT EXISTS event(
          task TEXT NOT NULL, seq INTEGER NOT NULL, kind TEXT NOT NULL,
          at REAL NOT NULL, detail TEXT NOT NULL, PRIMARY KEY(task, seq));
        CREATE TABLE IF NOT EXISTS control(key TEXT PRIMARY KEY, value TEXT NOT NULL);
        """)

    @contextlib.contextmanager
    def tx(self):
        self.db.execute("BEGIN IMMEDIATE")
        try:
            yield
        except BaseException:
            self.db.rollback()
            raise
        else:
            self.db.commit()

    def _event(self, name, kind, detail):
        self.db.execute("UPDATE task SET seq=seq+1 WHERE id=?", (name,))
        seq = self.db.execute("SELECT seq FROM task WHERE id=?", (name,)).fetchone()[0]
        self.db.execute("INSERT INTO event VALUES(?,?,?,?,?)",
                        (name, seq, kind, time.time(), canonical(detail)))
        return seq

    def add(self, tasks):
        items = [validate_task(t) for t in tasks]
        if len({t["id"] for t in items}) != len(items):
            raise ValueError("duplicate task")
        with self.tx():
            old = {r["id"]: json.loads(r["spec"]) for r in self.db.execute("SELECT id,spec FROM task")}
            for t in items:
                if t["id"] in old and old[t["id"]] != t:
                    raise ValueError("registered task is immutable; use a new task id")
                old[t["id"]] = t
            if any(set(t["needs"]) - old.keys() for t in old.values()):
                raise ValueError("unknown task dependency")
            tuple(TopologicalSorter({k: t["needs"] for k, t in old.items()}).static_order())
            for t in items:
                if self.db.execute("INSERT OR IGNORE INTO task(id,spec,phase) VALUES(?,?,?)",
                                   (t["id"], canonical(t), "DEVELOP")).rowcount:
                    self._event(t["id"], "REGISTERED", {"spec_sha256": digest(t)})

    def bind(self, value):
        # Configuration identity is durable. A restart may not silently change
        # server, site budgets, or permissions for already registered work.
        h = digest(value)
        with self.tx():
            row = self.db.execute("SELECT value FROM control WHERE key='config'").fetchone()
            if row and row[0] != h:
                raise ValueError("configuration differs from the registered ledger")
            self.db.execute("INSERT OR IGNORE INTO control VALUES('config',?)", (h,))

    def pause(self, paused):
        with self.tx():
            self.db.execute("INSERT OR REPLACE INTO control VALUES('paused',?)", (str(int(paused)),))

    def rows(self):
        return [dict(r, spec=json.loads(r["spec"]), context=json.loads(r["context"]))
                for r in self.db.execute("SELECT * FROM task ORDER BY id")]

    def recover(self):
        """Only call while owning the OS lock, including inherited child lock."""
        with self.tx():
            for r in self.db.execute("SELECT * FROM task WHERE inflight IS NOT NULL").fetchall():
                name, action = r["id"], r["phase"]
                # Non-model actions use stable IDs and reconcile before mutation.
                # A lost model call is charged; the next invocation is a NEW turn.
                self.db.execute("UPDATE task SET inflight=NULL,due=0 WHERE id=?", (name,))
                self._event(name, "INTERRUPTED", {"action": action, "old": r["inflight"]})

    def claim(self, now=None, max_active_batches=1):
        now = time.time() if now is None else now
        with self.tx():
            rows = self.rows()
            states = {r["id"]: r["phase"] for r in rows}
            active = sum(bool(r["context"].get("token")) and
                         r["context"].get("receipt", {}).get("token") != r["context"]["token"]
                         for r in rows)
            paused = self.db.execute("SELECT value FROM control WHERE key='paused'").fetchone()
            # Read-only polling continues while paused; no new mutation or model call.
            for r in sorted(rows, key=lambda x: (x["due"], x["id"])):
                t, phase = r["spec"], r["phase"]
                if phase not in ACTIONS or r["inflight"] or r["due"] > now:
                    continue
                if paused and paused[0] == "1" and phase != "POLL":
                    continue
                if any(states[x] != "ACCEPTED" for x in t["needs"]):
                    continue
                if phase == "DEVELOP" and r["repairs"] > t["repairs"]:
                    r["context"]["deferred_phase"] = phase
                    self.db.execute("UPDATE task SET phase='DEFERRED',context=? WHERE id=?",
                                    (canonical(r["context"]), r["id"]))
                    self._event(r["id"], "BUDGET", {"kind": "repairs"})
                    continue
                if phase in MODEL and r["calls"] >= t["model_calls"]:
                    r["context"]["deferred_phase"] = phase
                    self.db.execute("UPDATE task SET phase='DEFERRED',context=? WHERE id=?",
                                    (canonical(r["context"]), r["id"]))
                    self._event(r["id"], "BUDGET", {"kind": "model_calls"})
                    continue
                if phase == "DISPATCH" and "token" not in r["context"]:
                    if active >= max_active_batches:
                        continue
                    if r["batches"] >= t["batches"]:
                        r["context"]["deferred_phase"] = phase
                        self.db.execute("UPDATE task SET phase='DEFERRED',context=? WHERE id=?",
                                        (canonical(r["context"]), r["id"]))
                        self._event(r["id"], "BUDGET", {"kind": "batches"})
                        continue
                    # One fixed tranche per batch. Reserve BEFORE remote mutation.
                    r["batches"] += 1
                    ctx = r["context"]
                    ctx["token"] = digest([t["id"], ctx["commit"], r["batches"]])
                    self.db.execute("UPDATE task SET batches=?,context=? WHERE id=?",
                                    (r["batches"], canonical(ctx), r["id"]))
                seq = self._event(r["id"], "INTENT", {"action": phase})
                key = f"{r['id']}:{seq}"
                self.db.execute("UPDATE task SET inflight=?,calls=calls+? WHERE id=?",
                                (key, int(phase in MODEL), r["id"]))
                r["inflight"] = key
                r["calls"] += int(phase in MODEL)
                return r
        return None

    def finish(self, row, phase, patch=None, delay=0, repair=False, failure=False):
        if phase not in ACTIONS + tuple(TERMINAL):
            raise ValueError("invalid phase")
        with self.tx():
            r = self.db.execute("SELECT * FROM task WHERE id=?", (row["id"],)).fetchone()
            if r["inflight"] != row["inflight"] or r["phase"] != row["phase"]:
                raise ValueError("stale operation receipt")
            t, ctx = json.loads(r["spec"]), json.loads(r["context"])
            if phase not in NEXT[row["phase"]] | {"DEFERRED", "BLOCKED_HARD"}:
                raise ValueError("invalid state transition")
            ctx.update(patch or {})
            if phase in ("PR", "ACCEPTED"):
                q, receipt = ctx.get("request", {}), ctx.get("receipt", {})
                if (not ctx.get("token") or receipt.get("token") != ctx["token"]
                        or q.get("token") != ctx["token"]
                        or receipt.get("commit") != ctx.get("commit")
                        or q.get("commit") != ctx.get("commit")
                        or receipt.get("status") != "PASS"
                        or receipt.get("request_sha256") != digest(q)
                        or ctx.get("review", {}).get("decision") != "ACCEPT"):
                    raise ValueError("acceptance requires matching server PASS and local review")
                if phase == "ACCEPTED" and t["pr"] and (
                        row["phase"] not in ("PR", "PR_POLL")
                        or not SHA.fullmatch(ctx.get("merge_commit", ""))
                        or type(ctx.get("pr_number")) is not int or ctx["pr_number"] <= 0):
                    raise ValueError("acceptance requires a verified merged PR")
                if phase == "PR" and not t["pr"]:
                    raise ValueError("task does not authorize a PR")
            repairs = r["repairs"] + int(repair)
            failures = r["failures"] + 1 if failure else 0
            if repair:
                if "token" in ctx:
                    ctx["previous_token"] = ctx.pop("token")
                ctx["previous_commit"] = ctx.get("commit")
                if repairs > t["repairs"]:
                    phase = "DEFERRED"
            # An uncertain SSH operation owns its original slot until reconciled.
            # Never turn a network outage into an operator-only dead end.
            transport = (phase == row["phase"] and phase in ("POLL", "DISPATCH")
                         and (patch or {}).get("last_error") == "SSH_TRANSPORT")
            if failure and failures >= 4 and not transport:
                phase = "DEFERRED"
            if phase in ("DEFERRED", "BLOCKED_HARD"):
                ctx["deferred_phase"] = row["phase"] if not repair else "DEVELOP"
            if len(canonical(ctx).encode()) > MAX_RECEIPT:
                raise ValueError("context exceeds bounded receipt size")
            self.db.execute("""UPDATE task SET phase=?,context=?,repairs=?,failures=?,
                due=?,inflight=NULL WHERE id=?""",
                (phase, canonical(ctx), repairs, failures, time.time()+delay, row["id"]))
            self._event(row["id"], "RESULT", {"from": row["phase"], "to": phase,
                                             "patch": patch or {}, "repair": repair})

    def retry(self, name, phase):
        # Operator recovery never resets budgets or discards a dispatch token.
        if phase not in ACTIONS:
            raise ValueError("invalid retry phase")
        with self.tx():
            r = self.db.execute("SELECT * FROM task WHERE id=?", (name,)).fetchone()
            if r is None or r["phase"] not in ("DEFERRED", "BLOCKED_HARD") or r["inflight"]:
                raise ValueError("not a deferred task")
            ctx = json.loads(r["context"])
            if phase != ctx.get("deferred_phase"):
                raise ValueError("retry must resume the recorded deferred phase")
            if ctx.get("token") and phase not in ("DISPATCH", "POLL", "REVIEW", "PR", "PR_POLL"):
                raise ValueError("reconcile existing remote token before developing")
            self.db.execute("UPDATE task SET phase=?,due=0,failures=0 WHERE id=?", (phase, name))
            self._event(name, "OPERATOR_RETRY", {"phase": phase})

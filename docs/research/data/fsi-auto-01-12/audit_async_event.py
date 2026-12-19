"""Verify an exported ASYNC handoff against trusted event and source digests."""

import argparse
from datetime import datetime
import hashlib
import json
import math
from pathlib import Path, PurePosixPath
import re
import stat


READY = "READY_FOR_REVIEW"
TERMINAL = ("PASS", "FAIL", "BLOCKED")
FILES = ("resource_plan.json", "plan.yaml", "source.json", "jobs.json",
         "summary.json", "performance.csv", "REVIEW.md")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def digest(value, length):
    return isinstance(value, str) and len(value) == length and re.fullmatch(r"[0-9a-f]+", value)


def label(value):
    require(isinstance(value, str) and re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]{0,95}", value),
            f"invalid relative name: {value!r}")
    return value


def json_object(data):
    def unique(items):
        obj = dict(items)
        require(len(obj) == len(items), "duplicate JSON key")
        return obj

    def invalid_constant(value):
        raise ValueError(f"invalid JSON constant: {value}")

    obj = json.loads(data.decode("utf-8"), object_pairs_hook=unique, parse_constant=invalid_constant)
    require(isinstance(obj, dict), "expected JSON object")
    return obj


def read(root, relative, *, optional=False):
    path = root / relative
    require(path.resolve() == path and path.is_relative_to(root), f"linked or escaped file: {relative}")
    try:
        info = path.lstat()
    except FileNotFoundError:
        if optional:
            return None
        raise
    require(stat.S_ISREG(info.st_mode) and info.st_nlink == 1, f"not a standalone file: {relative}")
    return path.read_bytes()


def check_summary(plan, summary):
    ids = [label(case["id"]) for case in plan["cases"]]
    results = summary["results"]
    require(ids and len(ids) == len(results) and set(ids) == set(results), "batch is incomplete")
    counts = dict.fromkeys(TERMINAL, 0)
    for name, result in results.items():
        require(result["id"] == name and result["status"] in TERMINAL, f"invalid terminal result: {name}")
        counts[result["status"]] += 1
    reported = summary["counts"]
    require(counts == reported and all(type(value) is int for value in reported.values()), "wrong terminal counts")
    excluded = any(item["status"] == "EXCLUDED" for item in summary["performance"].values())
    expected = "FAIL" if counts["FAIL"] else "BLOCKED" if counts["BLOCKED"] or excluded else "PASS"
    require(summary["status"] == expected and summary["partition"] == plan["partition"], "wrong batch outcome")


def check_worker(root, case, result, source):
    name = case["id"]
    attempt = result["attempt"]
    require(type(attempt) is int and attempt >= 1, f"{name}: invalid attempt")
    base = Path("cases") / name / str(attempt)
    manifest_data = read(root, base / "manifest.json")
    result_data = read(root, base / "result.json")
    require(sha(manifest_data) == result["manifest_sha256"] and sha(result_data) == result["result_sha256"],
            f"{name}: result or manifest byte digest mismatch")
    worker = json_object(result_data)
    required = {"id", "attempt", "sequence", "job_id", "status", "manifest_sha256",
                "elapsed_s", "ranks", "threads", "nodes", "source_sha"}
    require(required <= worker.keys() and all(result.get(k) == v for k, v in worker.items())
            and worker["source_sha"] == source
            and all(worker[k] == case["resources"][k] for k in ("ranks", "threads", "nodes")),
            f"{name}: worker identity differs from result or plan")
    elapsed = worker["elapsed_s"]
    require(type(elapsed) in (int, float) and math.isfinite(elapsed) and elapsed > 0,
            f"{name}: invalid worker duration")
    scope = case.get("verify", {}).get("scope")
    artifacts = {"result_sha256": sha(result_data), "manifest_sha256": sha(manifest_data)}
    if scope is not None:
        receipt = result["audit"]
        relative = PurePosixPath(receipt["verdict"])
        require(len(relative.parts) == 2 and relative.name == "verdict.json"
                and relative.as_posix() == receipt["verdict"], f"{name}: unsafe verdict path")
        directory = label(relative.parts[0])
        verdict_data = read(root, base / directory / relative.name)
        require(scope["case"] == name and receipt["scope"] == scope
                and receipt["manifest_sha256"] == sha(manifest_data)
                and receipt["verdict_sha256"] == sha(verdict_data), f"{name}: scoped verdict binding mismatch")
        verdict = json_object(verdict_data)
        require(verdict["scope"] == scope and verdict["status"] == "PASS"
                and verdict["profile"] == "pipe" and verdict["manifest_sha256"] == sha(manifest_data)
                and verdict["metrics"]["steps_checked"] == scope["last"] - scope["first"] + 1,
                f"{name}: scoped verdict contents mismatch")
        artifacts["verdict_sha256"] = sha(verdict_data)
    return artifacts


def check_notification(root, event_sha):
    claim = read(root, "notification.claim", optional=True)
    data = read(root, "notification.json", optional=True)
    if claim is not None:
        require(claim.decode("ascii").strip() == event_sha, "notification claim belongs to another event")
    if data is None:
        return "UNRESOLVED_CLAIM" if claim is not None else "NO_EXPORTED_DELIVERY"
    notification = json_object(data)
    status = notification["status"]
    require(notification["event_sha256"] == event_sha and status in ("DELIVERED", "FAILED", "UNKNOWN"),
            "invalid notification receipt")
    if status != "UNKNOWN":
        code = notification["exit_code"]
        require(type(code) is int and (code == 0) == (status == "DELIVERED"), "notification exit mismatch")
    return {
        "reported_status": status,
        "claim_exported": claim is not None,
        "receipt_sha256": sha(data),
    }


def check_decision(root, event_sha, status):
    data = read(root, "decision.json", optional=True)
    if data is None:
        return {"status": READY}
    decision = json_object(data)
    current = decision["status"]
    require(current in ("REVIEWING", "ACCEPTED", "REVISE"), "invalid decision state")

    def time_and_binding(receipt):
        timestamp = datetime.fromisoformat(receipt["at_utc"])
        require(receipt["event_sha256"] == event_sha and receipt["note"].strip()
                and timestamp.utcoffset() is not None, "wrong decision binding, note or timestamp")
        return timestamp

    stamp = time_and_binding(decision)
    previous = decision["previous"]
    if current != "REVIEWING":
        require(previous["status"] == "REVIEWING" and time_and_binding(previous) <= stamp,
                "missing or out-of-order REVIEWING decision")
        previous = previous["previous"]
    require(previous == {"status": READY} and (current != "ACCEPTED" or status == "PASS"),
            "invalid initial state or acceptance of unsuccessful batch")
    return {"status": current, "receipt_sha256": sha(data)}


def verify(root, expected_event, expected_source, envelope_only):
    root = root.resolve(strict=True)
    marker = read(root, READY)
    event_data = read(root, "event.json")
    event_sha = sha(event_data)
    require(marker.decode("ascii").strip() == event_sha == expected_event, "untrusted or invalid READY/event digest")
    event = json_object(event_data)
    require(event["event"] == READY and event["source_sha"] == expected_source, "wrong event kind or source SHA")
    require(set(event["files"]) == set(FILES), "wrong event file set")
    data = {name: read(root, name) for name in FILES}
    sums = {name: sha(payload) for name, payload in data.items()}
    require(sums == event["files"], "handoff byte digest mismatch")

    plan, summary, source = (json_object(data[name]) for name in ("resource_plan.json", "summary.json", "source.json"))
    require(plan["source_sha"] == summary["source_sha"] == source["source_sha"] == expected_source
            and event["status"] == summary["status"] and plan["spec_sha256"] == sums["plan.yaml"]
            and source["plan_sha256"] == sums["resource_plan.json"], "inconsistent source, plan or event")
    check_summary(plan, summary)
    artifacts = {}
    if not envelope_only:
        for case in plan["cases"]:
            result = summary["results"][case["id"]]
            if result["status"] == "PASS":
                artifacts[case["id"]] = check_worker(root, case, result, expected_source)
    return dict(root=str(root), event_sha256=event_sha, source_sha=expected_source, batch_status=event["status"],
                envelope_sha256=sums, pass_receipts=artifacts, pass_receipts_checked=not envelope_only,
                notification=check_notification(root, event_sha), decision=check_decision(root, event_sha, event["status"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("batch", type=Path)
    parser.add_argument("--peer", type=Path, help="optional second copy of the same event")
    parser.add_argument("--expect-event", required=True, help="event SHA-256 from an independently trusted record")
    parser.add_argument("--expect-source", required=True, help="pinned source commit from the same record")
    parser.add_argument("--envelope-only", action="store_true", help="omit PASS receipt checks for partial exports")
    args = parser.parse_args()
    if not digest(args.expect_event, 64) or not digest(args.expect_source, 40):
        parser.error("expected lowercase event SHA-256 and 40-hex source commit")
    try:
        copies = [args.batch] if args.peer is None else [args.batch, args.peer]
        require(len(copies) == 1 or not copies[0].samefile(copies[1]), "peer must be a separate copy")
        checked = [verify(path, args.expect_event, args.expect_source, args.envelope_only) for path in copies]
        report = dict(status="VERIFIED", copies=checked)
        code = 0
    except (OSError, ValueError, TypeError, KeyError, AttributeError, ArithmeticError) as exc:
        report, code = dict(status="BLOCKED", reason=str(exc)), 2
    print(json.dumps(report, indent=2, allow_nan=False))
    return code


if __name__ == "__main__":
    raise SystemExit(main())

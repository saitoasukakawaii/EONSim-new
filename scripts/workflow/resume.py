"""Recover a bounded review context and record an explicit disposition."""

from datetime import datetime, timezone
from pathlib import Path

from . import archive
from .common import input_digest, input_root, read, sha256, write
from .report import FILES, READY, check_audit, check_pass, manifest, validate_results


def checked(batch: Path) -> dict:
    """Verify the small receipts on resume. Rehash all raw files on acceptance."""
    marker = batch / READY
    if not marker.is_file() or marker.read_text().strip() != sha256(batch / "event.json"):
        raise ValueError("missing or invalid READY_FOR_REVIEW")
    event = read(batch / "event.json")
    if event.get("event") != READY or event.get("files") != {
            name: sha256(batch / name) for name in FILES}:
        raise ValueError("changed handoff files")
    plan = read(batch / "resource_plan.json")
    summary = read(batch / "summary.json")
    if (event["status"] != summary["status"] or
            event["source_sha"] != summary["source_sha"] or
            plan["source_sha"] != summary["source_sha"]):
        raise ValueError("inconsistent event")
    validate_results(plan, summary["results"])
    for case in plan["cases"]:
        result = summary["results"][case["id"]]
        if result["status"] == "PASS":
            check_audit(manifest(batch, result).parent, case, result)
            check_pass(batch, result)
    return summary


def _decision(batch):
    path = batch / "decision.json"
    if not path.exists():
        return {"status": READY}
    receipt = read(path)
    if receipt["event_sha256"] != sha256(batch / "event.json"):
        raise ValueError("decision belongs to another event")
    return receipt


def resume(batch: Path) -> str:
    summary = checked(batch)
    decision = _decision(batch)
    findings = [r["id"] for r in summary["results"].values() if r["status"] != "PASS"]
    excluded = [group for group, row in summary["performance"].items()
                if row["status"] == "EXCLUDED"]
    next_step = {
        READY: "记录 REVIEWING 后，复核源码与原始证据。",
        "REVIEWING": "复核源码与原始证据，签发 ACCEPTED 或 REVISE。",
        "ACCEPTED": "本批已验收。复用适用证据，保留原件。",
        "REVISE": "依据 decision.json 修改代码，对受影响的路径单独回归。",
    }[decision["status"]]
    return (f"{decision['status']} · {summary['source_sha']} · {summary['status']} "
            f"{summary['counts']}\n"
            f"需排查的算例（前 10 项） {findings[:10]}，排除的配对组 {excluded[:10]}。\n"
            f"查阅 {batch.resolve() / 'REVIEW.md'} 和 summary.json。{next_step}")


def _check_acceptance(batch, summary):
    if summary["status"] != "PASS":
        raise ValueError("cannot accept failed or incomplete evidence")
    plan = read(batch / "resource_plan.json")
    source = read(batch / "source.json")
    if (source["source_sha"] != plan["source_sha"]
            or source["plan_sha256"] != sha256(batch / "resource_plan.json")
            or plan["spec_sha256"] != sha256(batch / "plan.yaml")):
        raise ValueError("inconsistent source or plan receipt")
    # Shared meshes and partitions need one scan per input set, not one per case.
    staged = {}
    for case in plan["cases"]:
        root = input_root(batch, case)
        if root not in staged:
            if root.is_symlink() or root.resolve() != root.absolute():
                raise ValueError(f"linked input directory {root}")
            staged[root] = {p.name: input_digest(p) for p in root.iterdir()}
        if staged[root] != case["input_sha256"]:
            raise ValueError(f"changed archived input set for {case['id']}")
    for result in summary["results"].values():
        archive.check(manifest(batch, result).parent / "raw", result["manifest_sha256"])


def decide(batch: Path, status: str, note: str) -> None:
    import fcntl

    if not note.strip():
        raise ValueError("review note required")
    with (batch / ".decision.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        summary = checked(batch)
        previous = _decision(batch)
        transitions = {READY: ("REVIEWING",), "REVIEWING": ("ACCEPTED", "REVISE")}
        if status not in transitions.get(previous["status"], ()):
            raise ValueError("invalid review transition")
        if status == "ACCEPTED":
            _check_acceptance(batch, summary)
        write(batch / "decision.json", dict(status=status, note=note,
                                             at_utc=datetime.now(timezone.utc).isoformat(),
                                             event_sha256=sha256(batch / "event.json"),
                                             previous=previous))

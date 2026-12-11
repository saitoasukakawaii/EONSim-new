"""Recover a bounded review context and record an explicit disposition."""

from pathlib import Path

from . import archive
from .common import read, sha256, write
from .report import FILES, READY, manifest, validate_results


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
    for result in summary["results"].values():
        digest = result.get("manifest_sha256")
        if digest and digest != sha256(manifest(batch, result)):
            raise ValueError(f"changed manifest for {result['id']}")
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
    return (f"{decision['status']} · {summary['source_sha']} · {summary['status']} "
            f"{summary['counts']}\n"
            f"需排查的算例（前 10 项） {findings[:10]}，排除的配对组 {excluded[:10]}。\n"
            f"查阅 {batch.resolve() / 'REVIEW.md'} 和 summary.json。"
            "复核源码与原始证据，记录 REVIEWING 后签发 ACCEPTED 或 REVISE。")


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
            if summary["status"] != "PASS":
                raise ValueError("cannot accept failed or incomplete evidence")
            for result in summary["results"].values():
                archive.check(manifest(batch, result).parent / "raw", result["manifest_sha256"])
        write(batch / "decision.json", dict(status=status, note=note,
                                             event_sha256=sha256(batch / "event.json"),
                                             previous=previous))

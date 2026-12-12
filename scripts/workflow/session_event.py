"""Pull bounded ASYNC handoff evidence over pinned-host SFTP or from a local spool."""

from contextlib import contextmanager
from pathlib import Path, PurePosixPath
import re
import stat
from tempfile import TemporaryDirectory

from . import report, resume, scheduler
from .common import sha256
from .fsi_evidence import digest, read, require
from .planner import _slug


@contextmanager
def reader(location, password=None):
    """No shell, host auto-enrolment, model callbacks or arbitrary remote globbing."""
    host = location.get("host")
    client = paramiko = None
    try:
        if host:
            import paramiko
            client = paramiko.SSHClient()
            client.load_host_keys(str(Path.home() / ".ssh/known_hosts"))
            client.connect(host, username=location["user"], port=location["port"],
                           password=password, timeout=12, banner_timeout=12, auth_timeout=12,
                           allow_agent=password is None, look_for_keys=password is None)
            sftp = client.open_sftp()
            sftp.get_channel().settimeout(20)
            root = PurePosixPath(location["batch"])
            require(root.is_absolute() and sftp.normalize(str(root)) == str(root), "noncanonical batch")
            info, opening = sftp.lstat, sftp.open
        else:
            root = Path(location["batch"]).resolve(strict=True)
            info, opening = lambda p: Path(p).lstat(), open

        def fetch(name):
            path = root
            for item in PurePosixPath(name).parts:
                require(re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", item), "invalid report path")
                path /= item
                meta = info(str(path))
                require(not stat.S_ISLNK(meta.st_mode), "linked report path")
            require(stat.S_ISREG(meta.st_mode) and meta.st_size <= 16 << 20, "invalid report size or kind")
            with opening(str(path), "rb") as stream:
                data = stream.read(meta.st_size + 1)
            require(len(data) == meta.st_size, "report changed during transfer")
            return data

        yield fetch
    except Exception as exc:
        if paramiko and isinstance(exc, paramiko.SSHException):
            if isinstance(exc, (paramiko.AuthenticationException, paramiko.BadHostKeyException)):
                raise ValueError("SFTP identity rejected") from exc
            raise ConnectionError("SFTP session unavailable") from exc
        raise
    finally:
        if client:
            client.close()


def validate(folder, ticket):
    plan = read(folder / "resource_plan.json")
    source = read(folder / "source.json")
    jobs = read(folder / "jobs.json")
    summary = read(folder / "summary.json")
    require(sha256(folder / "resource_plan.json") == ticket["plan_sha256"] ==
            source["plan_sha256"] == jobs["plan_sha256"], "different planned batch")
    require(source["source_sha"] == plan["source_sha"] == ticket["source_sha"]
            and source["root"] == plan["root"] and plan["spec_sha256"] == sha256(folder / "plan.yaml"),
            "source or specification mismatch")
    if "batch_path" in plan and ticket.get("host"):
        require(plan["batch_path"] == ticket["batch"], "different remote batch directory")
    require("batch_path" in plan or ticket.get("job_ids"), "legacy batch requires pinned job IDs")
    require(jobs["active"] == {} and jobs["pending"] is None, "unfinished jobs")
    report.validate_results(plan, jobs["results"])
    report.validate_results(plan, summary["results"])
    require(summary["partition"] == plan["partition"], "wrong partition")
    ids = set()
    for case in plan["cases"]:
        name = case["id"]
        result = summary["results"][name]
        job = jobs["results"][name]
        # finalize can downgrade a previously accepted worker receipt if the archive changed.
        if result != job:
            require(job["status"] == "PASS" and result["status"] == "BLOCKED"
                    and result == dict(job, status="BLOCKED", reason=result["reason"]),
                    "journal differs from summary")
        if "job_id" not in job:
            require(job["status"] == "BLOCKED" and any(
                jobs["results"][p]["status"] != "PASS" for p in case["needs"]), "unexplained missing job")
            continue
        jid = job["job_id"]
        for old in jobs.get("retries", {}).get(name, []):
            require(old["id"] == name and old["slurm_state"] in scheduler.TERMINAL
                    and old["job_id"] not in ids, "invalid retry history")
            ids.add(old["job_id"])
        require(re.fullmatch(r"[0-9]+(?:_[0-9]+)?", jid) and jid not in ids
                and job["slurm_state"] in scheduler.TERMINAL, "invalid or nonterminal Slurm receipt")
        ids.add(jid)
        if "source_sha" in job:
            require(job["source_sha"] == ticket["source_sha"], "different worker source")
        if result["status"] == "PASS":
            require(job["slurm_state"] == "COMPLETED" and job["exit_code"] == "0:0"
                    and job["source_sha"] == ticket["source_sha"]
                    and all(job[k] == case["resources"][k] for k in ("ranks", "threads", "nodes"))
                    and all(summary["results"][p]["status"] == "PASS" for p in case["needs"]),
                    "invalid successful allocation")
    require(ids and set(ticket.get("job_ids", [])) <= ids, "expected job not present")
    counts = {k: sum(r["status"] == k for r in summary["results"].values()) for k in report.TERMINAL}
    excluded = any(row["status"] == "EXCLUDED" for row in summary["performance"].values())
    expected = "FAIL" if counts["FAIL"] else "BLOCKED" if counts["BLOCKED"] or excluded else "PASS"
    require(summary["counts"] == counts and summary["status"] == expected, "inconsistent terminal status")
    resume.checked(folder)
    return sha256(folder / "event.json")


def receive(fetch, ticket, spool):
    """A missing marker means not ready. A partial transfer never becomes visible."""
    try:
        marker = fetch(report.READY)
    except FileNotFoundError:
        return None
    token = marker.decode("ascii").strip()
    require(digest(token), "invalid marker")
    spool.mkdir(mode=0o700, parents=True, exist_ok=True)
    final = spool / token
    if final.exists():
        require(validate(final, ticket) == token, "changed cached event")
        return final
    with TemporaryDirectory(dir=spool) as tmp:
        folder = Path(tmp) / "batch"
        folder.mkdir()
        remaining = 64 << 20

        def copy(name):
            nonlocal remaining
            payload = fetch(name)
            remaining -= len(payload)
            require(remaining >= 0, "receipt budget exceeded")
            dest = folder / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            with dest.open("xb") as stream:
                stream.write(payload)
            return read(dest) if name.endswith(".json") else None

        event = copy("event.json")
        require(sha256(folder / "event.json") == token and event["source_sha"] == ticket["source_sha"]
                and event["event"] == report.READY and set(event["files"]) == set(report.FILES)
                and event["files"]["resource_plan.json"] == ticket["plan_sha256"], "wrong completion event")
        for name in report.FILES:
            copy(name)
            require(sha256(folder / name) == event["files"][name], "changed report: " + name)
        summary = read(folder / "summary.json")
        report.validate_results(read(folder / "resource_plan.json"), summary["results"])
        for key, result in summary["results"].items():
            if result["status"] != "PASS":
                continue
            name = _slug(key)
            require(type(result["attempt"]) is int and 1 <= result["attempt"] <= 4, "invalid attempt")
            prefix = f"cases/{name}/{result['attempt']}/"
            copy(prefix + "manifest.json")
            copy(prefix + "result.json")
            if "audit" in result:
                verdict = result["audit"]["verdict"]
                require(re.fullmatch(r"audit-[A-Za-z0-9_-]+/verdict\.json", verdict), "bad audit path")
                copy(prefix + verdict)
        require(fetch(report.READY) == marker, "marker changed during transfer")
        (folder / report.READY).write_bytes(marker)
        require(validate(folder, ticket) == token, "event mismatch")
        try:
            folder.rename(final)
        except OSError:
            if not final.is_dir() or validate(final, ticket) != token:
                raise
    return final

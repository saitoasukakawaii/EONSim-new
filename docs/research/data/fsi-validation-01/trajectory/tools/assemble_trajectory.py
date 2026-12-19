"""Verify archived evidence and assemble the FSI-VAL-01 trajectory index."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import math
from pathlib import Path, PurePosixPath
import re
import sys
from zipfile import ZipFile

SOURCE = "a82ca9d839f7e8a780e71fabab9af6aae99dec7e"
BINARY = "2589f97fbfe58ccb4bb32401854fc005f47fb2ce7262e3aa409b354f280819b2"
DATA = Path("docs/research/data/fsi-validation-01")
STREAMS = ("operators.petsc.gz", "rhs-stream.petsc.gz", "direct-stream.petsc.gz")
TOOLS = ("verify_stage.py", "verify_direct_step.py", "verify_native_step.py",
         "mirror_phase.py", "requirements-windows.txt", "requirements-linux.txt",
         "reader/.gitattributes", "reader/verify_pipe3d_endpoints.py")
MILESTONES = {1: 0, 4: 1, 20: 4, 80: 20}
GATE_850 = "534e299eb3e372eca61c991260db5fe3ffabf5af4a5e06b9d6f69492ac6b30d6"
RERUN_850 = "b2f1028b75c9694f1915e2514d4502e51643541f1d1b911ed0122af53eadc88f"
GATE_852 = "300d3b129305cbbb779c96e9a346d2b37633f0bce7bc325d49fa2365f9cb6c34"
COORDINATOR_852 = "110f6fb535ed1fb0efa2d16d811c15c6cef5b05c54f89457b2a008adcf3a2dd2"
RUN_SNAPSHOT = "daec08faae41db61f2031b4135cfa285a57a4f552a7dcf0f70207f80cd1a8f66"
MESH_SUMS = "5e1900f86140c02f6193d0e12dd5590daed8162636852e46c392a7386786444b"
SSH = "ssh://10.7.142.15:5655"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_bytes(content)
    temporary.replace(path)


def write_json(path, document):
    write(path, (json.dumps(document, indent=2, allow_nan=False) + "\n").encode())


def artifact(path, out, member=None, remote=None):
    result = dict(uri=path.resolve().as_uri(), bytes=path.stat().st_size, sha256=digest(path))
    if remote:
        result["remote_uri"] = SSH + str(remote)
    if member:
        write(out / member, path.read_bytes())
        require(digest(out / member) == result["sha256"], f"Copy changed: {path}")
        result["member"] = member.as_posix()
    return result


def sums(path):
    return {name.removeprefix("./"): checksum
            for checksum, name in (line.split(maxsplit=1) for line in path.read_text().splitlines() if line)}


def verify_stream(path, entry, raw_size):
    require(path.stat().st_size == entry["size"], f"Compressed size differs: {path}")
    require(digest(path) == entry["sha256"], f"Compressed SHA differs: {path}")
    size = 0
    sha = hashlib.sha256()
    with gzip.open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            size += len(chunk)
            sha.update(chunk)
    require(size == raw_size and sha.hexdigest() == entry["native_sha256"],
            f"Decoded size or SHA differs: {path}")
    return size


def stage_reports(evidence):
    paths = sorted(evidence.glob("phase*-*-*/independent.json"))
    reports = {}
    for path in paths:
        report = read(path)
        if report.get("decision") != "PASS" or report.get("source_sha") != SOURCE or "through_step" not in report:
            continue
        end = report["through_step"]
        require(end in MILESTONES and report["binary_sha256"] == BINARY, f"Stage identity: {path}")
        if end == 4 and path.parent.name != "phase4-850-independent":
            continue
        if end == 4:
            require(digest(path) == GATE_850, "850 remote release gate hash differs")
        if end == 20 and path.parent.name != "phase20-852-gate":
            continue
        if end == 20:
            require(digest(path) == GATE_852, "852 remote release gate hash differs")
        if end == 80 and path.parent.name != "phase80-854-independent-recheck":
            continue
        if end in reports:
            require(read(reports[end])["publication_sha256"] == report["publication_sha256"],
                    f"Conflicting stage publications: {path}")
        reports[end] = path
    return reports


def member_ranges(corrections, name):
    slot = STREAMS.index(name)
    return [row["offsets"][name] if "offsets" in row else row["ranges"][slot]
            for row in corrections]


def verify_step(number, receipt_path, signed_path, mirror, out, cache, parse_log):
    receipt = read(receipt_path)
    archive = receipt_path.parent
    publication_path = archive / "publication.json"
    publication = read(publication_path)
    expected_job = int(archive.name.rsplit("-", 1)[1])
    require(receipt["schema"] == "fsi-val01-archive-receipt-v1"
            and publication["schema"] == "fsi-val01-publication-v1"
            and publication["step"] == number and publication["job"] == expected_job
            and publication["source_sha"] == SOURCE
            and publication["archive_relative"] == f"{SOURCE}/{archive.name}"
            and digest(publication_path) == receipt["publication_sha256"], "Publication identity or digest")
    signed = read(signed_path)
    require(signed["decision"] == "PASS" and signed["job"] == expected_job
            and signed["step"] == number and signed["source_sha"] == SOURCE
            and signed["publication_sha256"] == receipt["publication_sha256"]
            and (not receipt["independent_sha256"] or receipt["independent_sha256"] == digest(signed_path)),
            "Independent decision or identity")
    source_dir = PurePosixPath(publication["server_directory"])
    require(source_dir.is_absolute() and ".." not in source_dir.parts, "Invalid source path")
    require(digest(mirror / "step-evidence.sha256") == digest(archive / "step-evidence.sha256")
            == publication["evidence_sha256"]
            == signed.get("evidence_sha256", signed.get("publication_evidence_sha256")),
            "Source manifest does not close")
    native = sums(archive / "native-streams.sha256")
    require(native == sums(mirror / "native-streams.sha256"), "Native manifests disagree")
    manifest = sums(archive / "step-evidence.sha256")
    linear = signed["linear"] if number > 1 else signed["evidence"]["corrections_and_snes"]
    _, solves, trace, accepted, _, _, _ = parse_log(mirror, number, 1e-4, 2/3, 1e-12, 1e-8)
    require(accepted == linear.get("step", linear.get("time")), "Independent accepted clock differs from log")
    corrections = linear["corrections"]
    require(len(corrections) == len(solves) and len(trace) == len(corrections) + 1,
            "Incomplete correction sequence")
    for ordinal, row in enumerate(corrections, 1):
        require((row["step"], row["attempt"], row["newton"]) == (number, 1, ordinal)
                and 0 < row["rhs_l2"]
                and all(math.isfinite(row[key]) and 0 <= row[key] <= 1e-10
                        for key in ("fp64_relative", "wide_relative")), "Correction identity or residual limit")
    published = {x["file"]: x for x in publication["files"]}
    archived = {x["file"]: x for x in receipt["files"]}
    require(len(publication["files"]) == len(receipt["files"]) == len(STREAMS)
            and set(published) == set(archived) == set(STREAMS), "Unexpected stream inventory")
    prefix = Path("steps") / archive.name
    streams = []
    for name in STREAMS:
        entry = published[name]
        path = archive / name
        require(all(archived[name][key] == entry[key] for key in ("sha256", "native_sha256", "size"))
                and Path(archived[name]["archive_path"]).resolve() == path.resolve()
                and native[name[:-3]] == linear["decoded_native_sha256"][name[:-3]] == entry["native_sha256"],
                f"Stream identities disagree: {name}")
        cursor = 0
        for first, last in member_ranges(corrections, name):
            require(first == cursor and last > first, f"Noncontiguous correction objects in {name}")
            cursor = last
        stat = path.stat()
        identity = [stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns, entry["sha256"], entry["native_sha256"], cursor]
        if cache.get(str(path)) != identity:
            verify_stream(path, entry, cursor)
            cache[str(path)] = identity
        streams.append(dict(**entry, uri=path.resolve().as_uri(), native_bytes=cursor,
                            remote_uri=SSH + str(source_dir / name)))
    evidence = {}
    names = ("step-evidence.sha256", "native-streams.sha256", "input-manifests.sha256",
             "launch-command.txt", "start-receipt.txt", "official_pipe3d_comparison.yaml",
             "solver.stdout", "solver.stderr", "run.exit", "predecessor.json",
             f"eonsim_pipe3d{'_restart' + str(number - 1) if number > 1 else ''}.csv")
    for name in names:
        path = mirror / name
        if not path.is_file() and name in ("start-receipt.txt", "input-manifests.sha256", "predecessor.json") and number == 1:
            continue
        evidence[name] = artifact(path, out, prefix / name, source_dir / name)
        if name in manifest:
            require(evidence[name]["sha256"] == manifest[name], f"Source artifact changed: {name}")
    require("-pc_factor_mat_solver_type superlu_dist" in (mirror / "launch-command.txt").read_text(),
            "Unexpected production launch solver")
    input_manifests = []
    if "input-manifests.sha256" in evidence:
        for target, sha in sums(mirror / "input-manifests.sha256").items():
            require(target.startswith("/home/shuoxing/workspace/") and re.fullmatch("[0-9a-f]{64}", sha),
                    "Malformed input-manifest reference")
            input_manifests.append(dict(remote_uri=SSH + target, sha256=sha))
        require(any(x["sha256"] == MESH_SUMS for x in input_manifests), "Mesh manifest identity differs")
    if number > 1:
        start = dict(line.split("=", 1) for line in (mirror / "start-receipt.txt").read_text().splitlines())
        require(start["source"] == SOURCE and start["binary"] == BINARY and int(start["step"]) == number
                and start["yaml"] == evidence["official_pipe3d_comparison.yaml"]["sha256"]
                and (mirror / "launch-command.txt").read_text() == signed["producer_cli"], "Launch identity differs")
    else:
        require(signed["binary_sha256"] == BINARY, "848 binary identity differs")
    return dict(step=number, job=expected_job, state="verified", accepted=accepted,
                source_manifest_entry_count=len(manifest), corrections=len(corrections),
                max_relative_residual=max(row[k] for row in corrections for k in ("fp64_relative", "wide_relative")),
                publication=artifact(publication_path, out, prefix / publication_path.name, source_dir / publication_path.name),
                archive_receipt=artifact(receipt_path, out, prefix / receipt_path.name),
                independent=artifact(signed_path, out, prefix / "independent.json"),
                streams=streams, evidence=evidence, input_manifests=input_manifests)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=Path("D:/EONSim-validation-data/FSI-VAL-01"))
    parser.add_argument("--evidence", type=Path,
                        help="FSI-VAL-01-evidence directory containing staged receipts and upstream ZIPs")
    parser.add_argument("--delivery", type=Path, help="Output tree root (default: <evidence>/delivery)")
    parser.add_argument("--rehash", action="store_true", help="Read all archive stream bytes again")
    args = parser.parse_args()
    script = Path(__file__).resolve()
    if args.evidence is None and script.parent.name != "FSI-VAL-01-evidence":
        parser.error("--evidence is required when invoking the delivered copy")
    evidence = args.evidence.resolve() if args.evidence is not None else script.parent
    delivery = args.delivery.resolve() if args.delivery is not None else evidence / "delivery"
    out = delivery / DATA / "trajectory"
    handoff = evidence.parent / "fsi-val01-independent" / DATA
    cache_path = evidence / "trajectory-stream-verification-cache.json"
    cache = read(cache_path) if cache_path.is_file() and not args.rehash else {}
    index_path = out / "index.json"
    write_json(index_path, {"state": "checking", "source_sha": SOURCE})
    tools = {}
    older_snapshot = evidence / "FSI-VAL-01-independent.zip"
    final_snapshot = evidence / "FSI-VAL-01-independent-854.zip"
    tool_snapshot = final_snapshot if final_snapshot.is_file() else older_snapshot
    with ZipFile(tool_snapshot) as bundle:
        for name in TOOLS:
            path = handoff / name
            source_member = (DATA / name).as_posix()
            packed = bundle.read(source_member)
            if path.read_bytes() == packed:
                tools[name] = artifact(path, out, Path("tools") / name)
            else:
                require(name == "mirror_phase.py", f"Numerical tool or dependency handoffs differ: {name}")
                member = Path("tools") / name
                write(out / member, packed)
                tools[name] = dict(uri=tool_snapshot.resolve().as_uri(), source_member=source_member,
                                   sha256=hashlib.sha256(packed).hexdigest(), bytes=len(packed),
                                   member=member.as_posix(),
                                   differing_live_copy=artifact(path, out))
    older_tools = {}
    if tool_snapshot != older_snapshot:
        with ZipFile(older_snapshot) as bundle:
            for name in TOOLS:
                source_member = (DATA / name).as_posix()
                packed = bundle.read(source_member)
                member = Path("tools/pre-854") / name
                write(out / member, packed)
                older_tools[name] = dict(uri=older_snapshot.resolve().as_uri(), source_member=source_member,
                                         sha256=hashlib.sha256(packed).hexdigest(), bytes=len(packed),
                                         member=member.as_posix())
    first_failures = []
    for path in sorted(evidence.glob("phase*-*-independent/step-*.independent.json")):
        report = read(path)
        if report.get("decision") == "FAIL":
            member = Path("initial-failures") / path.parent.name / path.name
            first_failures.append(dict(step=report["step"], job=report["job"], decision="FAIL",
                                       error=report.get("error"), receipt=artifact(path, out, member)))
    first_stage_failures = []
    for path in sorted(evidence.glob("phase*-*-independent/independent.json")):
        report = read(path)
        if report.get("decision") == "FAIL":
            for entry in report["steps"]:
                if entry["decision"] == "FAIL":
                    require(digest(path.parent / entry["file"]) == entry["sha256"]
                            and any(x["receipt"]["sha256"] == entry["sha256"] for x in first_failures),
                            "Initial failed phase report does not bind failed step")
            first_stage_failures.append(artifact(path, out, Path("initial-failures") / path.parent.name / path.name))
    adjudication = {}
    adjudication_path = evidence / "phase80-854-step61-adjudication/independent.json"
    if adjudication_path.is_file():
        initial = evidence / "phase80-854-independent/step-061.independent.json"
        recheck = evidence / "phase80-854-independent-recheck/step-061.independent.json"
        report = read(adjudication_path)
        require(report["decision"] == "PASS" and read(initial)["decision"] == "FAIL"
                and report["superseded_receipt_sha256"] == digest(initial)
                and all(report["verifier_sha256"][name] == tools[name]["sha256"]
                        for name in ("verify_stage.py", "verify_direct_step.py", "verify_native_step.py")),
                "Step 61 adjudication identity differs")
        later = read(recheck)
        require(later["decision"] == "PASS"
                and all(later[k] == report[k] for k in ("job", "step", "source_sha", "publication_sha256",
                                                       "evidence_sha256", "linear", "fields")),
                "Step 61 formal recheck differs from adjudication")
        prefix = Path("adjudications/phase80-854-step61-adjudication")
        adjudication = dict(receipt=artifact(adjudication_path, out, prefix / "independent.json"),
                            formal_step_recheck=artifact(recheck, out, prefix / "formal-step-061.independent.json"),
                            reproduction_source=artifact(evidence / "check_854_step61.py", out,
                                                         Path("tools/check_854_step61.py")))
    run_snapshot = evidence / "run-receipts/fsi-val01-native-receipts-snapshot-01.zip"
    require(digest(run_snapshot) == RUN_SNAPSHOT, "Producer receipt snapshot hash differs")
    with ZipFile(run_snapshot) as bundle:
        sources = {}
        for name in ("mesh-inputs.sha256", "eonsim.sha256"):
            member = "production/" + name
            content = bundle.read(member)
            sha = hashlib.sha256(content).hexdigest()
            require(sha == MESH_SUMS if name.startswith("mesh") else content.decode().split()[0] == BINARY,
                    f"Producer source reference differs: {name}")
            dest = Path("sources") / name
            write(out / dest, content)
            sources[name] = dict(uri=run_snapshot.resolve().as_uri(), source_member=member,
                                 sha256=sha, bytes=len(content), member=dest.as_posix())
    sys.path.insert(0, str(out / "tools"))
    from verify_direct_step import parse_log

    milestones = stage_reports(evidence)
    receipts = {}
    for directory in (args.archive / SOURCE).glob("step-*-job-*"):
        if directory.is_dir():
            number = int(directory.name.split("-")[1])
            require(number not in receipts and 1 <= number <= 80, f"Unexpected duplicate/extra step: {directory}")
            receipts[number] = directory / "archive-receipt.json"
    mirror_root = args.archive / "independent-mirrors" / SOURCE
    verified = {}
    blockers = {}

    def check(number, receipt):
        job = receipt.parent.name.rsplit("-", 1)[1]
        if number == 1:
            signed = evidence / "848/independent.json"
            mirror, = (evidence / "phase-4-mirror" / "runs" / SOURCE).glob("stage-1-848/step-001")
        else:
            end = next(n for n in MILESTONES if number <= n)
            filename = f"step-{number:03d}.independent.json"
            signed = evidence / f"phase{end}-{job}-independent" / filename
            if end == 80:
                candidate = evidence / "phase80-854-independent-recheck" / filename
                if candidate.is_file() and read(candidate)["decision"] == "PASS":
                    signed = candidate
            if end in milestones:
                report_path = milestones[end]
                entry, = (x for x in read(report_path)["steps"] if x["step"] == number)
                resolved = (report_path.parent / entry["file"]).resolve()
                expected = {signed.resolve(), (report_path.parent / filename).resolve()}
                if end == 80:
                    expected.add((evidence / "phase80-854-independent" / filename).resolve())
                require(resolved in expected and resolved.name == filename, f"Unexpected signed step path at {number}")
                signed = resolved
            publication = read(receipt.parent / "publication.json")
            relative = PurePosixPath(publication["server_directory"]).relative_to("/home/shuoxing/workspace")
            mirror = mirror_root / job / Path(*relative.parts)
        return verify_step(number, receipt, signed, mirror, out, cache, parse_log)

    with ThreadPoolExecutor(max_workers=3) as pool:
        pending = {number: pool.submit(check, number, receipt) for number, receipt in sorted(receipts.items())}
        for number, result in pending.items():
            try:
                verified[number] = result.result()
            except (OSError, ValueError, KeyError, TypeError, EOFError) as error:
                receipt = receipts[number]
                prefix = Path("steps") / receipt.parent.name
                pending_files = {}
                for name in (receipt.name, "publication.json", "native-streams.sha256",
                             "step-evidence.sha256", "transfer-verified.json"):
                    source = receipt.parent / name
                    if source.is_file():
                        pending_files[name] = artifact(source, out, prefix / name)
                blockers[number] = dict(step=number, state="unverified", reason=str(error),
                                        observed_archive_metadata=pending_files)
            print(number, "verified" if number in verified else blockers[number]["reason"], flush=True)
    write_json(cache_path, cache)
    stages = {}
    if 1 in verified:
        stages[1] = {"state": "verified", "independent": verified[1]["independent"],
                     "publication": verified[1]["publication"]}
    handoffs = {}
    for end, start in list(MILESTONES.items())[1:]:
        available = verified.get(start + 1)
        if not available or stages.get(start, {}).get("state") != "verified":
            continue
        try:
            job = available["job"]
            producer = read(out / available["publication"]["member"])
            phase = PurePosixPath(producer["server_directory"]).parent.relative_to("/home/shuoxing/workspace")
            stage = mirror_root / str(job) / Path(*phase.parts) / f"stage-job-{job}"
            prior = stage / "predecessor-independent.json"
            manifest = stage / "predecessor-publication.sha256"
            previous = stages[start]
            require(digest(prior) == previous["independent"]["sha256"]
                    and list(sums(manifest).values()) == [previous["publication"]["sha256"]],
                    f"Phase {end} predecessor does not bind to the prior gate")
            prefix = Path("handoffs") / f"{end:03d}-job-{job}"
            handoffs[end] = dict(independent=artifact(prior, out, prefix / prior.name),
                                 publication_sha256=artifact(manifest, out, prefix / manifest.name))
            if end not in milestones:
                continue
            path = milestones[end]
            report = read(path)
            expected = [verified[n] for n in range(start + 1, end + 1)]
            require(report["from_step"] == start and
                    [(x["step"], x["sha256"], x["decision"]) for x in report["steps"]]
                    == [(x["step"], x["independent"]["sha256"], "PASS") for x in expected],
                    "Milestone signature does not bind ordered independent steps")
            cli = report["verifier_cli"]
            require(Path(next(x for x in cli if re.search(r"stage-job-\d+$", x))).resolve() == stage.resolve(),
                    "Milestone verifier and producer stage differ")
            pub_path = stage / "publication.json"
            pub = read(pub_path)
            require((stage / "stage.exit").read_text().strip() == "0"
                    and digest(pub_path) == report["publication_sha256"]
                    and (pub["source_sha"], pub["step"], pub["job"]) == (SOURCE, end, report["job"])
                    and [(SSH + x["path"], x["sha256"]) for x in pub["step_publications"]]
                    == [(x["publication"]["remote_uri"], x["publication"]["sha256"]) for x in expected]
                    and SSH + pub["last_publication"] == expected[-1]["publication"]["remote_uri"]
                    and pub["last_publication_sha256"] == expected[-1]["publication"]["sha256"],
                    "Phase publication or order differs")
            prefix = Path("milestones") / f"{end:03d}-job-{report['job']}"
            gate_member = prefix / path.name
            coordination = {}
            if end == 20:
                gate_member = prefix / "phase20-852-gate" / path.name
                reference = report["original_automated_receipt"]
                coordinator_dir = evidence / "phase20-852-independent"
                coordinator_path = coordinator_dir / "independent.json"
                require((path.parent / reference["file"]).resolve() == coordinator_path.resolve()
                        and digest(coordinator_path) == reference["sha256"] == COORDINATOR_852,
                        "852 coordinator receipt identity differs")
                coordinator = read(coordinator_path)
                require(all(coordinator[k] == report[k] for k in
                            ("decision", "job", "from_step", "through_step", "source_sha", "binary_sha256",
                             "publication_sha256"))
                        and [(x["step"], x["sha256"], x["decision"]) for x in coordinator["steps"]]
                        == [(x["step"], x["sha256"], x["decision"]) for x in report["steps"]]
                        and report["actual_correction_count"] == sum(x["corrections"] for x in expected),
                        "852 gate and coordinator do not bind the same step evidence")
                companion = prefix / coordinator_dir.name
                coordination["coordinator_receipt"] = artifact(coordinator_path, out, companion / coordinator_path.name)
                coordination["relative_step_receipts"] = []
                for entry, local in zip(report["steps"], coordinator["steps"]):
                    filename = f"step-{entry['step']:03d}.independent.json"
                    member = companion / filename
                    require(local["file"] == filename
                            and (out / gate_member.parent / entry["file"]).resolve() == (out / member).resolve()
                            and digest(coordinator_dir / filename) == entry["sha256"], "852 relative step reference differs")
                    coordination["relative_step_receipts"].append(artifact(coordinator_dir / filename, out, member))
            if end == 80:
                gate_member = prefix / path.parent.name / path.name
                coordination["relative_step_receipts"] = []
                for entry, item in zip(report["steps"], expected):
                    signed = (path.parent / entry["file"]).resolve()
                    member = prefix / signed.parent.name / signed.name
                    require((out / gate_member.parent / entry["file"]).resolve() == (out / member).resolve()
                            and digest(signed) == item["independent"]["sha256"],
                            f"Final gate relative path or fingerprint differs: {signed}")
                    coordination["relative_step_receipts"].append(artifact(signed, out, member))
                recheck = evidence / "phase80-854-independent-recheck/independent.json"
                require(read(recheck)["decision"] == "PASS"
                        and read(recheck)["publication_sha256"] == report["publication_sha256"],
                        "Missing or inconsistent formal 854 recheck")
                coordination["formal_recheck"] = artifact(recheck, out, prefix / recheck.parent.name / recheck.name)
            stages[end] = dict(state="verified", independent=artifact(path, out, gate_member),
                               publication=artifact(pub_path, out, prefix / pub_path.name),
                               exit=artifact(stage / "stage.exit", out, prefix / "stage.exit"), **coordination)
        except (OSError, ValueError, KeyError, StopIteration) as error:
            stages[end] = dict(state="blocked", reason=str(error))
    missing = [n for n in range(1, 81) if n not in verified]
    missing_stages = [n for n in MILESTONES if stages.get(n, {}).get("state") != "verified"]
    rerun = {}
    rerun_path = evidence / "phase4-850-final/independent.json"
    if rerun_path.is_file() and stages.get(4, {}).get("state") == "verified":
        report = read(rerun_path)
        require(digest(rerun_path) == RERUN_850 and report["decision"] == "PASS"
                and report["publication_sha256"] == stages[4]["publication"]["sha256"]
                and report["job"] == 850 and report["source_sha"] == SOURCE
                and [x["step"] for x in report["steps"]] == [2, 3, 4], "850 rerun identity differs")
        prefix = Path("milestones/004-job-850-rerun")
        rerun = {"scope": "Separate full rerun, cited by qualification-scope.json",
                 "independent": artifact(rerun_path, out, prefix / "independent.json"), "steps": []}
        for record in report["steps"]:
            n = record["step"]
            filename = f"step-{n:03d}.independent.json"
            source = rerun_path.parent / filename
            signed = read(source)
            original = read(milestones[4].parent / filename)
            require(record["file"] == filename and digest(source) == record["sha256"]
                    and record["decision"] == signed["decision"] == "PASS"
                    and signed["publication_sha256"] == verified[n]["publication"]["sha256"]
                    and all(signed[k] == original[k] for k in ("step", "job", "source_sha", "evidence_sha256", "fields"))
                    and {k: v for k, v in signed["linear"].items() if k != "stream_paths"} == original["linear"],
                    f"850 rerun step {n} differs from the release evidence")
            rerun["steps"].append(artifact(source, out, prefix / filename))
    final_gate = {}
    gate_path = evidence / "phase80-854-gate/independent.json"
    if not missing and not missing_stages and gate_path.is_file():
        gate = read(gate_path)
        recheck_ref = stages[80]["formal_recheck"]
        require((gate["decision"], gate["source_sha"], gate["binary_sha256"], gate["job"], gate["through_step"])
                == ("PASS", SOURCE, BINARY, 854, 80)
                and gate["publication_sha256"] == stages[80]["publication"]["sha256"]
                and gate["raw_automatic_phase_receipt"]["file"].replace("\\", "/")
                == "phase80-854-independent-recheck/independent.json"
                and gate["raw_automatic_phase_receipt"]["sha256"] == recheck_ref["sha256"]
                and [x["step"] for x in gate["steps"]] == list(range(1, 81))
                and gate["actual_corrections"] == sum(x["corrections"] for x in verified.values())
                and math.isclose(gate["last_time"], .008, rel_tol=0., abs_tol=8e-18),
                "Final 854 qualification gate does not bind the verified trajectory")
        require(gate["predecessor_milestone_sha256"] ==
                {"1": stages[1]["independent"]["sha256"], "4": rerun["independent"]["sha256"],
                 "20": stages[20]["independent"]["sha256"]}, "Final gate predecessor fingerprints differ")
        details = gate["step_61_log_precision_adjudication"]
        require(details["adjudication_sha256"] == adjudication["receipt"]["sha256"]
                and details["replay_receipt_sha256"] == adjudication["formal_step_recheck"]["sha256"]
                and any(x["job"] == 854 and x["step"] == 61
                        and x["receipt"]["sha256"] == details["initial_receipt_sha256"] for x in first_failures),
                "Final gate adjudication fingerprints differ")
        prefix = Path("milestones/080-job-854/final-qualification")
        for entry in gate["steps"]:
            n = entry["step"]
            step = verified[n]
            reference = Path(entry["receipt"])
            source = (evidence / reference).resolve()
            relative = source.relative_to(evidence.resolve())
            expected = rerun["steps"][n - 2] if 2 <= n <= 4 else step["independent"]
            require((out / prefix / reference).resolve() == (out / prefix / relative).resolve()
                    and digest(source) == entry["receipt_sha256"] == expected["sha256"]
                    and entry["publication_sha256"] == step["publication"]["sha256"]
                    and entry["job"] == step["job"] and entry["corrections"] == step["corrections"]
                    and all(math.isclose(entry[k], float(step["accepted"][k]), rel_tol=0., abs_tol=8e-18)
                            for k in ("time", "accepted_dt", "evaluation_time")), f"Final gate step {n} differs")
            if step["independent"]["sha256"] != expected["sha256"]:
                step["phase_release_independent"] = step["independent"]
            step["independent"] = artifact(source, out, prefix / relative)
        final_gate = dict(independent=artifact(gate_path, out, prefix / "independent.json"),
                          formal_recheck=artifact(evidence / "phase80-854-independent-recheck/independent.json",
                                                  out, prefix / "phase80-854-independent-recheck/independent.json"))
        final_gate["predecessor_receipts"] = {}
        for n, filename in ((4, "phase4-850-final/independent.json"), (20, "phase20-852-gate/independent.json")):
            final_gate["predecessor_receipts"][n] = artifact(evidence / filename, out, prefix / filename)
        review = evidence / "check_full80_qualification.py"
        section = evidence / "section_pressure.py"
        startup = evidence / "848/checkpoint-signature-correction.json"
        observables = evidence / "field-comparison/results/observables.json"
        pressure = gate["terminal"]["native_pressure_and_flow"]
        require(digest(gate_path) == "86903dab1145039a5caf8ea7210f1eac59aaf40f0669ca33a245005263f8802a"
                and digest(review) == gate["review_tool_sha256"]
                and digest(section) == pressure["section_integrator_sha256"]
                and digest(startup) == gate["terminal"]["cold_start_signature_correction_sha256"]
                and digest(observables) == pressure["independent_history_sha256"],
                "Final gate, review dependency, or referenced input changed")
        final_gate["review_source"] = artifact(review, out, Path("tools/check_full80_qualification.py"))
        final_gate["section_source"] = artifact(section, out, Path("tools/section_pressure.py"))
        final_gate["review_dependencies"] = dict(
            runtime=gate["verifier_runtime"],
            source_sha256={"check_full80_qualification.py": final_gate["review_source"]["sha256"],
                           "section_pressure.py": final_gate["section_source"]["sha256"]},
            requirements=tools["requirements-windows.txt"],
            startup_signature=artifact(startup, out, Path("sources/848-checkpoint-signature-correction.json")),
            field_history_reference=artifact(observables, out))
        dependency_path = Path("tools/full80-qualification-dependencies.json")
        write_json(out / dependency_path, final_gate["review_dependencies"])
        final_gate["dependency_manifest"] = artifact(out / dependency_path, out, dependency_path)
    complete = not missing and not missing_stages and bool(final_gate)
    if complete:
        readme_path = out.parent / "README.md"
        readme = readme_path.read_text(encoding="utf-8")
        for filename in ("field-comparison/README.md", "frozen-851-853-independent.json"):
            require((out.parent / filename).is_file(), f"Missing README link target: {filename}")
        if "## 从交付源码重建" not in readme:
            readme += """

## 从交付源码重建

交付版 [组装脚本](trajectory/tools/assemble_trajectory.py) 的运行命令为

```text
python -B trajectory/tools/assemble_trajectory.py --evidence <现场证据目录> --archive <原件归档根目录>
```

命令从本数据目录执行。脚本依赖 `trajectory/tools/requirements-windows.txt` 或 `requirements-linux.txt` 中的环境。现场证据目录需提供 `848/`、各阶段的 `phase*-*-independent/` 与正式门槛目录、`phase-4-mirror/runs/`、`FSI-VAL-01-independent.zip` 和 `run-receipts/fsi-val01-native-receipts-snapshot-01.zip`。该目录的同级需有 `fsi-val01-independent/docs/research/data/fsi-validation-01/` 的 Carver 工具源码，供与 ZIP 逐字节对照。现场 SSH 镜像助手如有更新，交付保留 ZIP 中的版本并在索引记录现场版本的指纹。

原件归档根目录包含 `<source_sha>/step-*-job-*/` 的收据与三条压缩流，以及 `independent-mirrors/<source_sha>/<job>/` 下按服务器工作目录保留的原始日志和阶段证据。现场文件的原始 URI 与哈希见索引。默认写入 `<现场证据目录>/delivery`，也可通过 `--delivery` 指定含本 README 及同级材料的独立输出树。

[六场比较](field-comparison/README.md) · [冻结 851–853 独立核验](frozen-851-853-independent.json)

[Carver 最终门槛](trajectory/milestones/080-job-854/final-qualification/independent.json) 指定全 80 步主索引的签发。第 2–4 步使用最终门槛引用的完整重跑逐步收据，850 的实际放行记录及 852 接收的签发另有原件。第 61 步的[格式初签 FAIL](trajectory/initial-failures/phase80-854-independent/step-061.independent.json)、[独立裁决](trajectory/adjudications/phase80-854-step61-adjudication/independent.json) 和正式重核均保留。原校验器在 `tools/pre-854/`，正式重核使用交付根工具目录中的 854 版。重核针对独立打印值之间的舍入比较，保留生产残量阈值。复算裁决和最终审核时，可从 `trajectory/tools/` 取原脚本到现场证据目录运行，所读六场数据使用同级专属交付。
"""
        write(readme_path, readme.encode("utf-8"))
        tools[script.name] = artifact(script, out, Path("tools") / "assemble_trajectory.py")
    write_json(index_path, dict(schema="fsi-val01-trajectory-index-v1",
                               state="complete" if complete else "partial", source_sha=SOURCE,
                               binary_sha256=BINARY, tools=tools, pre_854_tools=older_tools,
                               producer_sources=sources, handoffs=handoffs,
                               failed_initial_receipts=first_failures, failed_initial_phase_receipts=first_stage_failures,
                               step_61_adjudication=adjudication, final_qualification_gate=final_gate,
                               steps=list(verified.values()), missing_steps=missing,
                               observed_but_unverified_steps=list(blockers.values()),
                               milestones=stages, milestone_850_separate_rerun=rerun,
                               missing_milestones=missing_stages))
    print(f"{len(verified)}/80 steps; missing milestones: {missing_stages}; state={'complete' if complete else 'partial'}")
    return 0 if complete else 2


if __name__ == "__main__":
    sys.exit(main())

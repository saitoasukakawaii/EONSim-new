"""Produce independent gate receipts for the official 1/4/20/80 pipe_3D stages."""

import argparse
import json
from pathlib import Path, PurePosixPath
import re
import shlex
import subprocess
import sys
import time
import numpy as np
import scipy

from verify_direct_step import audit, capture_path, entries, require, sha256
from verify_native_step import field_arguments, native_audit

PREVIOUS = {1: 0, 4: 1, 20: 4, 80: 20}
SCOPE = {
    "linear_original_equations": "Independent J*delta-b at every actual returned correction",
    "nonlinear_stopping": "Native SNES vectors on mapped free owner rows, four field RMS tests",
    "native_solution": "Registered stage and endpoint geometry, interface and checkpoint",
    "full_domain_nonlinear_weak_form": "NOT RUN",
}


def write_receipt(path, data):
    temporary = path.with_suffix(".partial")
    with temporary.open("x", encoding="utf-8") as stream:
        json.dump(data, stream, indent=2, allow_nan=False)
        stream.write("\n")
    temporary.rename(path)


def read_stage(stage):
    return dict(line.split("=", 1) for line in (stage / "start-receipt.txt").read_text().splitlines())


def argument(command, option):
    indices = [i for i, token in enumerate(command) if token == option]
    require(len(indices) == 1 and indices[0] < len(command) - 1, f"Missing or duplicate launch argument {option}")
    return command[indices[0] + 1]


def wait_for(path, follow, exit_marker=None):
    while not path.is_file():
        if not follow or (exit_marker is not None and exit_marker.is_file()):
            raise FileNotFoundError(path)
        time.sleep(5)


def local_path(args, path):
    if args.mirror_root:
        relative = PurePosixPath(path).relative_to(args.remote_prefix)
        require(".." not in relative.parts, "Published server path leaves the mirror root")
        return args.mirror_root.joinpath(*relative.parts)
    return Path(path)


def validate_publication(publication, expected, run, number, identity, linear, args, archive=None):
    actual = sha256(publication)
    require(actual == expected, "Publication SHA-256 differs from the requested receipt")
    data = json.loads(publication.read_text())
    require(data["schema"] == "fsi-val01-publication-v1" and data["source_sha"] == identity["source_sha"]
            and int(data["job"]) == identity["job"] and int(data["step"]) == number
            and local_path(args, data["server_directory"]).resolve() == run.resolve()
            and data["evidence_sha256"] == linear["raw_member_sha256"]["step-evidence.sha256"],
            "Publication identity or sealed step manifest differs")
    objects = {obj["file"]: obj for obj in data["files"]}
    native = linear["decoded_native_sha256"]
    require(len(objects) == len(data["files"]) and set(objects) == {name + ".gz" for name in native},
            "Publication must list each of the three native PETSc streams once")
    for name, entry in objects.items():
        require(entry["sha256"] == linear["raw_member_sha256"][name]
                and entry["native_sha256"] == native[name.removesuffix(".gz")]
                and entry["size"] == capture_path(run, name, archive).stat().st_size,
                f"Publication does not authenticate {name}")
    return actual


def prior_run(args, identity, start):
    if start == 0:
        require(not args.previous_stage and not args.previous_gate, "Cold start supplied predecessor data")
        return None
    require(args.previous_stage and args.previous_gate, "Later stages need the preceding stage and its gate")
    raw = json.loads(args.previous_gate.read_text())
    require(raw["decision"] == "PASS" and int(raw["through_step"]) == start
            and raw["source_sha"] == identity["source_sha"] and raw["binary_sha256"] == identity["binary_sha256"]
            and raw["manifest_sha256"] == sha256(args.previous_stage / "stage-complete.sha256"),
            "Predecessor gate does not authorize this source and checkpoint")
    directory = args.previous_stage / f"step-{start:03d}"
    expected = entries(args.previous_stage / "stage-complete.sha256")[f"step-{start:03d}/step-evidence.sha256"]
    require(sha256(directory / "step-evidence.sha256") == expected, "Predecessor step manifest changed")
    for filename, digest in entries(directory / "step-evidence.sha256").items():
        if filename.startswith("checkpoint/") or filename.endswith((".pvd", ".pvtu", ".vtu")):
            require(sha256(directory / filename) == digest, f"Predecessor field/checkpoint changed: {filename}")
    return directory


def verify_step_launch(run, previous, n, partition, identity, sha_cache, args):
    actual = (run / "launch-command.txt").read_text()
    command = shlex.split(actual)
    require(argument(command, "-case") == "official_pipe3d_comparison.yaml"
            and local_path(args, argument(command, "-partition")).resolve() == partition.resolve()
            and int(argument(command, "-stop_after")) == n
            and argument(command, "-checkpoint") == "checkpoint"
            and argument(command, "-pc_factor_mat_solver_type") == "superlu_dist"
            and argument(command, "-n") == "32", f"Step {n}: unexpected launch configuration")
    executable = local_path(args, command[command.index("-case") - 1])
    if executable not in sha_cache:
        sha_cache[executable] = sha256(executable)
    require(sha_cache[executable] == identity["binary_sha256"], "Actual launched executable SHA-256 differs")
    if previous:
        require(local_path(args, argument(command, "-restart")).resolve() == (previous / "checkpoint").resolve(),
                f"Step {n}: launched with a different predecessor checkpoint")
    else:
        require("-restart" not in command, "First step is not a cold start")
    return actual


def stage_gate(args, result):
    stage = args.stage
    start, final = PREVIOUS[args.through], args.through
    wait_for(stage / "start-receipt.txt", args.follow, stage / "stage.exit")
    receipt = read_stage(stage)
    job = re.fullmatch(rf"stage-{final}-(\d+)", stage.name)
    require(job and int(receipt["from"]) == start and int(receipt["to"]) == final,
            "Stage directory and declared endpoints disagree")
    result.update(job=int(job[1]), source_sha=receipt["source"], binary_sha256=receipt["binary"],
                  from_step=start, through_step=final)
    require(receipt["source"] == args.source_sha and receipt["binary"] == args.binary_sha256,
            "Stage launch does not match the requested source or executable")
    checked = result["steps"]
    previous = prior_run(args, result, start)
    exe_shas = {}
    for n in range(start + 1, final + 1):
        run = stage / f"step-{n:03d}"
        # The producer starts the next directory only after publishing the current step manifest.
        # The final directory is sealed before stage.exit is written.
        if args.follow:
            finished = stage / "stage.exit"
            subsequent_launch = stage / f"step-{n + 1:03d}" / "launch-command.txt"
            while not finished.is_file() and (n == final or not subsequent_launch.is_file()):
                time.sleep(5)
        result["checking_step"] = n
        actual = verify_step_launch(run, previous, n, args.partition, result, exe_shas, args)
        linear = audit(run, number=n, af=2 / 3, linear_limit=args.linear_limit)
        require(linear["raw_member_sha256"]["official_pipe3d_comparison.yaml"] == receipt["yaml"],
                f"Step {n}: case fingerprint differs from the stage launch receipt")
        fields = native_audit(args, run, linear, previous, af=2 / 3)
        step = dict(decision="PASS", source_sha=result["source_sha"], job=result["job"],
                    step=n, evidence_sha256=linear["raw_member_sha256"]["step-evidence.sha256"],
                    linear=linear, fields=fields, producer_cli=actual, verifier_cli=result["verifier_cli"],
                    scope=SCOPE)
        if n == final and args.publication:
            step["publication_sha256"] = validate_publication(
                args.publication, args.publication_sha256, run, n, result, linear, args)
            result["publication_sha256"] = step["publication_sha256"]
        name = f"step-{n:03d}.independent.json"
        write_receipt(args.output_dir / name, step)
        checked.append(dict(step=n, decision="PASS", file=name, sha256=sha256(args.output_dir / name),
                            evidence_sha256=step["evidence_sha256"]))
        previous = run
    wait_for(stage / "stage.exit", args.follow)
    require((stage / "stage.exit").read_text().strip() == "0", "Stage returned a failure")
    final_manifest = stage / "stage-complete.sha256"
    members = entries(final_manifest)
    declared_steps = {f"step-{step['step']:03d}/step-evidence.sha256": step["evidence_sha256"] for step in checked}
    require({name: digest for name, digest in members.items() if name.startswith("step-")} == declared_steps,
            "Completed stage does not bind the independently verified step sequence")
    for name, digest in members.items():
        file = stage / name
        require(file.resolve().is_relative_to(stage.resolve()) and sha256(file) == digest,
                f"Sealed stage member changed: {name}")
    result.update(decision="PASS", step=final, manifest_sha256=sha256(final_manifest))
    result.pop("checking_step", None)


def phase_prior(args, decision, start):
    path = args.stage / "predecessor-publication.sha256"
    digest, raw_path = path.read_text().split(maxsplit=1)
    incoming = local_path(args, raw_path.strip())
    require(sha256(incoming) == digest, "Predecessor publication changed")
    gate = json.loads((args.stage / "predecessor-independent.json").read_text())
    require(gate["decision"] == "PASS" and gate["step"] == start
            and gate["source_sha"] == decision["source_sha"] and gate["publication_sha256"] == digest
            and gate.get("binary_sha256", decision["binary_sha256"]) == decision["binary_sha256"],
            "Predecessor publication and gate do not authorize this phase")
    index = json.loads(incoming.read_text())
    if index["schema"] == "fsi-val01-phase-publication-v1":
        prev = local_path(args, index["last_publication"])
        require(sha256(prev) == index["last_publication_sha256"], "Predecessor terminal step changed")
        index = json.loads(prev.read_text())
    require(index["step"] == start and index["source_sha"] == decision["source_sha"],
            "Wrong predecessor terminal checkpoint")
    directory = local_path(args, index["server_directory"])
    step_manifest = directory / "step-evidence.sha256"
    require(sha256(step_manifest) == index["evidence_sha256"], "Predecessor step manifest changed")
    for name, want in entries(step_manifest).items():
        if name.startswith("checkpoint/") or name.endswith((".pvd", ".pvtu", ".vtu")):
            require((directory / name).resolve().is_relative_to(directory.resolve())
                    and sha256(directory / name) == want, f"Predecessor field/checkpoint changed: {name}")
    return directory


def audit_phase_step(args, result, report, run, publication, previous, cache):
    n = report["step"]
    wait_for(publication, args.follow, args.stage / "stage.exit")
    data = json.loads(publication.read_text())
    require(data["archive_relative"] == f"{args.source_sha}/{run.name}", "Wrong archive stream directory")
    archive = args.archive_root / data["archive_relative"] if args.archive_root else None
    identity = read_stage(run)
    require(identity["source"] == args.source_sha and identity["binary"] == args.binary_sha256
            and int(identity["step"]) == n and int(identity["phase"]) == args.through,
            f"Step {n}: source, executable, or phase receipt differs")
    report["producer_cli"] = verify_step_launch(run, previous, n, args.partition, result, cache, args)
    report["publication_sha256"] = sha256(publication)
    report["evidence_sha256"] = data["evidence_sha256"]
    files = {obj["file"]: obj["sha256"] for obj in data["files"]}
    if args.follow:
        deadline = time.monotonic() + args.archive_wait_seconds
        while not all(capture_path(run, name, archive).is_file() for name in files):
            if time.monotonic() >= deadline:
                raise FileNotFoundError(f"Step {n}: its published native streams have not reached the archive")
            time.sleep(5)
    report["linear"] = linear = audit(run, manifest=data["evidence_sha256"], number=n, af=2 / 3,
                                      linear_limit=args.linear_limit, archive=archive, packed_sha256=files)
    require(linear["raw_member_sha256"]["official_pipe3d_comparison.yaml"] == identity["yaml"],
            f"Step {n}: the actual deck differs from its launch receipt")
    validate_publication(publication, report["publication_sha256"], run, n, result, linear, args, archive)
    report["fields"] = native_audit(args, run, linear, previous, af=2 / 3)
    report["decision"] = "PASS"


def phase_gate(args, result):
    final = args.through
    start = PREVIOUS[final]
    job = re.fullmatch(r"stage-job-(\d+)", args.stage.name)
    require(job and args.stage.parent.name == f"phase-{final}" and start > 0, "Unexpected phase directory")
    result.update(job=int(job[1]), step=final, from_step=start, through_step=final,
                  source_sha=args.source_sha, binary_sha256=args.binary_sha256)
    wait_for(args.stage / "predecessor-publication.sha256", args.follow, args.stage / "stage.exit")
    previous = phase_prior(args, result, start)
    cache = {}
    publications = []
    for n in range(start + 1, final + 1):
        run = args.stage.parent / f"step-{n:03d}-job-{result['job']}"
        publication = run / "publication.json"
        record = dict(step=n, decision="BLOCKED", job=result["job"], source_sha=args.source_sha, scope=SCOPE,
                      verifier_cli=result["verifier_cli"], verifier_runtime=result["verifier_runtime"])
        try:
            audit_phase_step(args, result, record, run, publication, previous, cache)
        except FileNotFoundError as error:
            record["error"] = str(error)
        except (ValueError, KeyError, OSError, subprocess.CalledProcessError) as error:
            record.update(decision="FAIL", error=str(error))
        name = f"step-{n:03d}.independent.json"
        write_receipt(args.output_dir / name, record)
        result["steps"].append(dict(step=n, decision=record["decision"], file=name,
                                    sha256=sha256(args.output_dir / name), error=record.get("error")))
        if publication.is_file():
            publications.append((publication, sha256(publication)))
        previous = run
    decisions = {step["decision"] for step in result["steps"]}
    if decisions != {"PASS"}:
        result["decision"] = "FAIL" if "FAIL" in decisions else "BLOCKED"
        return
    wait_for(args.stage / "stage.exit", args.follow)
    require((args.stage / "stage.exit").read_text().strip() == "0", "Phase job returned a failure")
    publication = args.publication or args.stage / "publication.json"
    wait_for(publication, args.follow, args.stage / "stage.exit")
    published = json.loads(publication.read_text())
    digest = sha256(publication)
    require(not args.publication_sha256 or digest == args.publication_sha256, "Milestone publication hash differs")
    require(published["schema"] == "fsi-val01-phase-publication-v1" and published["step"] == final
            and published["job"] == result["job"] and published["source_sha"] == args.source_sha
            and [(local_path(args, x["path"]).resolve(), x["sha256"]) for x in published["step_publications"]]
            == [(p.resolve(), h) for p, h in publications]
            and local_path(args, published["last_publication"]).resolve() == publications[-1][0].resolve()
            and published["last_publication_sha256"] == publications[-1][1],
            "Milestone publication disagrees with the ordered step receipts")
    result.update(decision="PASS", publication_sha256=digest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", type=Path)
    parser.add_argument("--through", required=True, type=int, choices=tuple(PREVIOUS))
    parser.add_argument("--source-sha", required=True)
    parser.add_argument("--binary-sha256", required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--previous-stage", type=Path)
    parser.add_argument("--previous-gate", type=Path)
    parser.add_argument("--publication", type=Path)
    parser.add_argument("--publication-sha256")
    parser.add_argument("--archive-root", type=Path)
    parser.add_argument("--mirror-root", type=Path)
    parser.add_argument("--remote-prefix", type=PurePosixPath)
    parser.add_argument("--linear-limit", type=float, default=1e-10)
    parser.add_argument("--archive-wait-seconds", type=float, default=600)
    parser.add_argument("--follow", action="store_true")
    field_arguments(parser)
    args = parser.parse_args()
    if sys.flags.optimize:
        parser.error("Run the verifier with Python optimization disabled")
    if bool(args.mirror_root) != bool(args.remote_prefix):
        parser.error("Supply mirror root and remote prefix together")
    if args.publication and not args.publication_sha256:
        parser.error("Supply the expected hash for an explicit publication")
    if args.archive_wait_seconds <= 0:
        parser.error("Archive wait duration must be positive")
    args.output_dir = args.output_dir.resolve()
    if args.output_dir.is_relative_to(args.stage.resolve()):
        parser.error("Place independent receipts outside the raw stage directory")
    args.output_dir.mkdir(parents=True, exist_ok=False)
    program = Path(__file__).resolve().parent
    scripts = ("verify_stage.py", "verify_direct_step.py", "verify_native_step.py")
    report = dict(decision="BLOCKED", steps=[], verifier_cli=getattr(sys, "orig_argv", sys.argv), scope=SCOPE,
                  verifier_runtime=dict(python=sys.version.split()[0], numpy=np.__version__,
                                        scipy=scipy.__version__, optimization=sys.flags.optimize),
                  verifier_sha256={name: sha256(program / name) for name in scripts})
    try:
        if args.stage.name.startswith("stage-job-"):
            phase_gate(args, report)
        else:
            stage_gate(args, report)
    except FileNotFoundError as exc:
        report["error"] = str(exc)
    except (ValueError, KeyError, OSError, subprocess.CalledProcessError) as exc:
        report.update(decision="FAIL", error=str(exc))
    known = {step["step"] for step in report["steps"]}
    for number in range(PREVIOUS[args.through] + 1, args.through + 1):
        if number in known:
            continue
        status = report["decision"] if report.get("checking_step") == number else "NOT RUN"
        step = dict(step=number, decision=status, source_sha=args.source_sha,
                    job=report.get("job"), verifier_cli=report["verifier_cli"], error=report.get("error"))
        name = f"step-{number:03d}.independent.json"
        write_receipt(args.output_dir / name, step)
        report["steps"].append(dict(step=number, decision=status, file=name,
                                    sha256=sha256(args.output_dir / name)))
    write_receipt(args.output_dir / "independent.json", report)
    print(json.dumps(report, indent=2))
    return {"PASS": 0, "FAIL": 1, "BLOCKED": 2}[report["decision"]]


if __name__ == "__main__":
    sys.exit(main())

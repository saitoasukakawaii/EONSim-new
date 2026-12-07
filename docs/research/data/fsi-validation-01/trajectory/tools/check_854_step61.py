"""Adjudicate the step-61 printed field limit against the archived native vectors."""

import json
from pathlib import Path, PurePosixPath
import sys
from types import SimpleNamespace


EVIDENCE = Path(__file__).resolve().parent
TOOL = EVIDENCE.parent / "fsi-val01-independent/docs/research/data/fsi-validation-01"
sys.path.insert(0, str(TOOL))

from verify_direct_step import keys, sha256
from verify_stage import argument, audit_phase_step, write_receipt


def main():
    if sys.flags.optimize:
        raise RuntimeError("Run without Python optimization")
    prior = EVIDENCE / "phase80-854-independent/step-061.independent.json"
    old = json.loads(prior.read_bytes())
    command = old["verifier_cli"]
    args = SimpleNamespace(stage=Path(command[3]), through=80, follow=False, linear_limit=1e-10,
                           source_sha=argument(command, "--source-sha"), binary_sha256=argument(command, "--binary-sha256"),
                           mirror_root=Path(argument(command, "--mirror-root")), archive_root=Path(argument(command, "--archive-root")),
                           remote_prefix=PurePosixPath(argument(command, "--remote-prefix")), official=Path(argument(command, "--official")),
                           partition=Path(argument(command, "--partition")), capture_receipt=Path(argument(command, "--capture-receipt")),
                           row_map=Path(argument(command, "--row-map")), reader_dir=TOOL / "reader")
    parent = args.stage.parent
    run = parent / "step-061-job-854"
    identity = dict(job=854, source_sha=args.source_sha, binary_sha256=args.binary_sha256)
    report = dict(step=61, **identity, verifier_cli=sys.orig_argv, optimization=sys.flags.optimize,
                  verifier_sha256={name: sha256(TOOL / name) for name in
                                   ("verify_stage.py", "verify_direct_step.py", "verify_native_step.py")},
                  superseded_receipt_sha256=sha256(prior))
    audit_phase_step(args, identity, report, run, run / "publication.json", parent / "step-060-job-854", {})
    if old["publication_sha256"] != report["publication_sha256"]:
        raise ValueError("Adjudication references a different step publication")
    logs = (run / "solver.stdout").read_text().splitlines()
    number, record = next((i, line) for i, line in enumerate(logs, 1)
                          if line.startswith("field_residual name=velocity "))
    logged = keys(record)
    nominal = 1e-12 + 1e-8 * float(logged["initial_rms"])
    report["adjudication"] = dict(
        cause="Previous log-format check was tighter than the discrepancy between independently printed values",
        stdout_line=number, stdout_record=record, limit_from_printed_initial_rms=nominal,
        printed_limit=float(logged["limit"]), relative_printed_discrepancy=abs(float(logged["limit"]) - nominal) / nominal,
        native_velocity_gate=report["fields"]["field_residuals"]["velocity"])
    output = EVIDENCE / "phase80-854-step61-adjudication"
    output.mkdir(exist_ok=False)
    path = output / "independent.json"
    write_receipt(path, report)
    print(json.dumps(dict(decision=report["decision"], step=61, receipt_sha256=sha256(path),
                          publication_sha256=report["publication_sha256"], **report["adjudication"]), indent=2))


if __name__ == "__main__":
    main()

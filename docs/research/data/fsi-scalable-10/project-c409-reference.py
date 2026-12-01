"""Project the independently qualified C409 direct reference onto its first four steps."""

import argparse
import hashlib
import json
import math
import re
import xml.etree.ElementTree as ET
from pathlib import Path

STEPS = 4
RANKS = 64
RECEIPT_SHA256 = "2cd7b1257f15b9037f63c69c3b0d46fc61fc0225bd9bd70324d8879d6e64174e"
ACCEPTED_STEP = re.compile(rb"^fsi_step=(\d+) .*? residual=([^ ]+) ")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            result.update(chunk)
    return result.hexdigest()


def verify(path, expected):
    observed = sha256(path)
    require(observed == expected, f"Changed archive member: {path}")
    return observed


def project_history(source, dest):
    header, *rows = source.read_bytes().splitlines(keepends=True)
    require(header.startswith(b"step,"), f"Unexpected history header: {source}")
    selected = []
    for row in rows:
        if int(row.split(b",", 1)[0]) <= STEPS:
            selected.append(row)
    steps = {int(row.split(b",", 1)[0]) for row in selected}
    require(steps == set(range(1, STEPS + 1)), f"Missing steps in {source}")
    dest.write_bytes(header + b"".join(selected))


def project_log(source, dest):
    original_steps = []
    selected = []
    terminal = None
    with source.open("rb") as stream:
        for line in stream:
            match = ACCEPTED_STEP.match(line)
            if match:
                step = int(match[1])
                require(math.isfinite(float(match[2])), f"Nonfinite residual at step {step}")
                original_steps.append(step)
                if step <= STEPS:
                    selected.append(line)
            if b"status=success" in line:
                terminal = line
    require(original_steps == list(range(1, 21)) and terminal, "Direct trajectory failed")
    # This is a projection of the completed run. Keep the original completion line verbatim.
    dest.write_bytes(b"".join([*selected, terminal]))


def project_fields(reference, output, outputs, suffix):
    stem = f"tube_step{STEPS}{suffix}"
    index_name = f"{stem}.pvtu"
    index = reference / index_name
    verify(index, outputs["indices"][index_name])
    actual_members = [piece.attrib["Source"] for piece in ET.parse(index).findall(
        "./PUnstructuredGrid/Piece"
    )]
    expected_members = [f"{stem}_rank{rank}.vtu" for rank in range(RANKS)]
    require(actual_members == expected_members, f"Wrong rank piece coverage: {index}")
    member_hashes = {name: sha256(reference / name) for name in expected_members}
    combined_hash = hashlib.sha256("".join(member_hashes.values()).encode()).hexdigest()
    require(combined_hash == outputs["phase_hashes"][stem], f"Changed fields: {stem}")
    for name in [index_name, *expected_members]:
        (output / name).symlink_to(reference / name)
    return combined_hash


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    reference = args.reference.resolve(strict=True)
    output = args.output.resolve()
    receipt_path = reference / "window.json"
    receipt_hash = verify(receipt_path, RECEIPT_SHA256)
    receipt = json.loads(receipt_path.read_text())
    require(str(receipt["job"]) == "588" and receipt["ranks"] == RANKS,
            "Unexpected direct-reference job or layout")
    require(receipt["accepted_steps"] == list(range(1, 21)) and receipt["exit_code"] == 0,
            "Reference does not contain the qualified 20-step trajectory")
    for name in ("case.json", "fluid.msh", "solid.msh"):
        verify(reference / name, receipt["inputs"][name])
    case = json.loads((reference / "case.json").read_text())
    fsi = case["fsi"]
    require((fsi["steps"], fsi["dt"], fsi["output_interval"]) == (20, 0.03125, 4),
            "Unexpected physical time or output schedule")
    fsi["steps"] = STEPS

    output.mkdir()
    (output / "case.json").write_text(json.dumps(case, indent=2, allow_nan=False) + "\n")
    for name in ("fluid.msh", "solid.msh"):
        (output / name).symlink_to(reference / name)
    source_hashes = {"solve.log": verify(reference / "solve.log", receipt["log_sha256"])}
    project_log(reference / "solve.log", output / "solve.log")
    for name in ("tube.csv", "tube_pressure_faces.csv"):
        source_hashes[name] = verify(reference / name, receipt["outputs"]["history"][name])
        project_history(reference / name, output / name)
    phase_hashes = {suffix or "fluid": project_fields(
        reference, output, receipt["outputs"], suffix
    ) for suffix in ("", "_solid")}
    provenance = {
        "kind": "first four steps projected from the complete independent direct reference",
        "job": "588",
        "input_sha256": receipt["inputs"],
        "accepted_steps": [1, 2, 3, 4],
        "changed_case_keys": ["fsi.steps"],
        "derived_files_sha256": {name: sha256(output / name) for name in [
            "case.json", "solve.log", "tube.csv", "tube_pressure_faces.csv"
        ]},
        "phase_hashes": phase_hashes,
        "reference_receipt_sha256": receipt_hash,
        "source_logs_sha256": source_hashes,
    }
    (output / "projection.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(json.dumps(provenance, indent=2))


if __name__ == "__main__":
    main()

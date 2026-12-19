"""Recover recorded Newton and linear diagnostics from the 788/789/792/794 receipts."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import tarfile


def fields(line):
    return dict(item.split("=", 1) for item in line.split() if "=" in item)


def parse(text):
    nonlinear, linear, line_search, final_fields = {}, {}, {}, {}
    terminal = None
    for line in text.splitlines():
        if norm := re.fullmatch(r"\s*(\d+) SNES Function norm (\S+)", line):
            nonlinear[int(norm[1])] = float(norm[2])
        elif line.startswith("linear_residual "):
            kv = fields(line)
            n = int(kv["solve"])
            linear[n] = {"rhs_l2": float(kv["rhs_norm"]), "linear_residual_l2": float(kv["norm"]),
                         "linear_equation_field_rms": {}}
        elif line.startswith("linear_field_residual "):
            kv = fields(line)
            linear[int(kv["solve"])]["linear_equation_field_rms"][kv["name"]] = float(kv["rms"])
        elif m := re.search(r"Line search terminated: lambda = ([^,]+)", line):
            line_search[n] = float(m[1])
        elif line.startswith("field_residual "):
            kv = fields(line)
            final_fields[kv["name"]] = {k: float(kv[k]) for k in ("rms", "limit", "initial_rms", "constraint_max")}
            final_fields[kv["name"]]["accepted"] = bool(int(kv["accepted"]))
        elif "Nonlinear solve" in line and " due to " in line:
            terminal = line.strip()
    if sorted(linear) != list(range(1, len(linear) + 1)) or set(nonlinear) != set(range(len(linear) + 1)) or not terminal:
        raise ValueError("Incomplete Newton sequence")
    steps = []
    for n, data in linear.items():
        if set(data["linear_equation_field_rms"]) != {"velocity", "pressure", "mesh", "structure"}:
            raise ValueError(f"Missing linear field at correction {n}")
        steps.append({"newton": n, "nonlinear_l2_before": nonlinear[n - 1], "nonlinear_l2_after": nonlinear[n],
                      "logged_line_search_factor": line_search.get(n), **data})
    return {"snes_terminal": terminal, "nonlinear_fields_at_final_gate": final_fields, "corrections": steps}


def recover(path, manifest_name, jobs):
    raw = path.read_bytes()
    output = []
    with tarfile.open(path) as archive:
        content = archive.extractfile(manifest_name).read().decode().splitlines()
        for line in content:
            expected, name = line.split(maxsplit=1)
            if hashlib.sha256(archive.extractfile(name).read()).hexdigest() != expected:
                raise ValueError(f"Member hash mismatch in {name}")
        for job, parent, expected_count in jobs:
            def read(name):
                return archive.extractfile(parent + name).read()
            stdout = read("solver.stdout")
            data = parse(stdout.decode())
            if len(data["corrections"]) != expected_count or int(read("run.exit")) == 0 or b"fsi_step=" in stdout:
                raise ValueError(f"Unexpected completion evidence for {job}")
            output.append({"job": job, "archive": path.name, "archive_sha256": hashlib.sha256(raw).hexdigest(),
                           "verified_manifest_entries": len(content), "source_output": parent + "solver.stdout",
                           "stdout_sha256": hashlib.sha256(stdout).hexdigest(), "exit_code": int(read("run.exit")),
                           "launch_command": read("launch-command.txt").decode().strip(),
                           "accepted_steps": 0, **data})
    return output


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive_directory", type=Path)
    root = cli.parse_args().archive_directory
    runs = recover(root / "d3fc827-candidate-run-evidence.tar.gz", "candidate-evidence.sha256",
                   [(788, "run-superlu-dist/", 20), (789, "run-superlu-dist-basic-additive/", 20),
                    (792, "run-mumps-l2-coo/", 20)])
    runs += recover(root / "diagnostic-794-evidence.tar.gz", "evidence.sha256", [(794, "", 5)])
    print(json.dumps({"source_sha": "d3fc827af05eaf4a67ce73332bbf8bbeafac006e",
                      "scope": "Native solver text logs. Intermediate nonlinear field vectors, updates, "
                               "element geometry and interface histories were absent from these archived logs.",
                      "runs": runs}, indent=2, allow_nan=False))

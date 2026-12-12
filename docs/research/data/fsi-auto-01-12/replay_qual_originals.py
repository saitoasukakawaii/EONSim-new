"""Recheck archived QUAL originals offline and write an AUTO-03 planning receipt."""

import argparse
import copy
import csv
import json
from pathlib import Path
import shlex
import subprocess
import sys


JOBS = {"R": (865, 916), "A": (862, 868), "B": (863, 869), "C": (864, 870)}
HISTORICAL = ["matched_continuous_timing", "original_logged_gates", "native_nine_fields",
              "positive_jacobian_and_interface"]


def emit(path, data):
    payload = json.dumps(data, indent=2, allow_nan=False)
    with path.open("x", encoding="utf-8") as stream:
        stream.write(payload + "\n")


def manifest(path):
    rows = [line.split(maxsplit=1) for line in path.read_text(encoding="utf-8").splitlines()]
    result = {name.removeprefix("./"): checksum for checksum, name in rows}
    if len(rows) != len(result):
        raise ValueError("duplicate original manifest paths")
    return result


def original(root, hashes, name, sha256):
    from fsi_evidence import contained

    path = contained(root.resolve(strict=True), name)
    if sha256(path) != hashes[name]:
        raise ValueError(f"original manifest mismatch: {name}")
    return path


def replay_receipt(args, name, work, profile, hashes, config, assets=None, asset_hashes=None):
    spec = args.output / (name + ".spec.private.json")
    target = args.output / (name + ".json")
    if target.exists():
        raise FileExistsError(f"replay receipt already exists: {target}")
    with spec.open("x", encoding="utf-8") as stream:
        json.dump(dict(schema=1, profile=profile, raw_sha256=hashes,
                       asset_sha256=asset_hashes or {}, config=config), stream, indent=2, allow_nan=False)
        stream.write("\n")
    command = [sys.executable, "-B", str(args.overlay / "scripts/workflow/fsi_external.py"),
               str(work), str(target), "--spec", str(spec), "--repo", str(args.repo), "--profile", profile]
    if assets:
        command += ["--assets", str(assets)]
    result = subprocess.run(command, check=False)
    actual = json.loads(target.read_text(encoding="utf-8"))
    if actual["profile"] != profile or {"PASS": 0, "FAIL": 1, "BLOCKED": 2}[actual["status"]] != result.returncode:
        raise ValueError(f"replay exit and fresh verdict disagree: {name}")
    print(name, result.returncode, json.dumps(actual), flush=True)


def registry(args, sha256, classify):
    qual01 = args.archives / "FSI-QUAL-01"
    compact = qual01 / "lightweight-compact-862-865"
    terminal_r = qual01 / "R865-final-compact"
    files = manifest(compact / "contents.sha256")
    rfiles = manifest(terminal_r / "contents.sha256")
    with (qual01 / "verified-remote-duplicates-and-dependencies.tsv").open(
            encoding="utf-8-sig", newline="") as stream:
        destinations = {int(row["Job"]): row for row in csv.DictReader(stream, delimiter="\t")}
    signature = args.workspace / "fsi-qual-independent/qual01-r-terminal/qual01-final-signature.json"
    independent = json.loads(signature.read_text(encoding="utf-8"))
    if independent["result"] != "PASS":
        raise ValueError("historical independent qualification did not pass")
    for name, expected in independent["input_receipts"].items():
        if Path(name).name != name or sha256(signature.parent / name) != expected:
            raise ValueError("changed independent input receipt")
    compact_audit = json.loads((signature.parent / "compact-summary.json").read_text(encoding="utf-8"))
    comparisons = independent["native_pair_summary"]
    if (set(comparisons) != {"A-R", "B-R", "C-R", "B-A", "C-A", "C-B"}
            or any(item["steps"] != 80 or item["checks"] != 720 or item["failed"] != 0
                   or not 0 <= item["max_gate_ratio"] <= 1 for item in comparisons.values())):
        raise ValueError("incomplete or failed nine-field cross checks")
    anchor = json.loads((args.workspace / "fsi-qual-independent/867-four-vec-csr.json").read_text(encoding="utf-8"))
    source = dict(line.split("=", 1) for line in original(compact, files, "effective-source.txt", sha256)
                  .read_text().splitlines())
    petsc = qual01 / "petsc-3.23.7-arch-linux-c-opt"
    depdir, depfiles = petsc / "contents.sha256", manifest(petsc / "contents.sha256")
    for name in ("capabilities.txt", "configure-excerpt.txt", "petscvariables-excerpt.txt"):
        original(petsc, depfiles, name, sha256)
    expected_mesh = {name: anchor["provenance"]["authenticated"][name] for name in ("lumen.msh", "wall.msh")}
    results, requests = [], {}
    for arm, (job, capture_job) in JOBS.items():
        root, seals, prefix = (terminal_r, rfiles, "") if arm == "R" else (compact, files, f"{job}/")

        def file(name):
            return original(root, seals, prefix + name, sha256)

        terminal_root, terminal_files = (terminal_r, rfiles) if arm == "R" else (compact, files)
        terminal = [line.split("|") for line in original(terminal_root, terminal_files, "slurm.tsv", sha256)
                    .read_text().splitlines() if line.startswith(f"{job}|")]
        if len(terminal) != 1 or terminal[0][2:4] != ["COMPLETED", "0:0"]:
            raise ValueError(f"job {job} has no authenticated successful terminal record")
        args_line = shlex.split(file("launch-command.txt").read_text())
        executable = args_line[args_line.index("--report-bindings") + 1]
        elf = next(row.split()[0] for row in file("eonsim.sha256").read_text().splitlines()
                   if row.split()[-1] == executable)
        source_sha = file("source.commit").read_text().strip()
        if source_sha != source["base_commit"] or args_line[args_line.index("-stop_after") + 1] != "80":
            raise ValueError(f"job {job} source or window changed")
        fit = independent["native_geometry"][arm]
        if fit["verified_endpoints"] != 80 or fit["interface_passes"] != 80:
            raise ValueError(f"job {job} historical coverage incomplete")
        audit = compact_audit["runs"][arm]
        baseline = compact_audit["runs"]["A"]
        if (str(audit["job"]) != str(job) or audit["accepted_steps"] != 80 or audit["end_time"] != 0.008
                or audit["compact_log_gate_pass"] is not True or audit["binds"] != baseline["binds"]
                or len(audit["binds"]) != 32 or audit["source"] != source_sha
                or audit["elf_sha256"] != elf or baseline["elf_sha256"] != elf
                or audit["deck_sha256"] != sha256(file("case.yaml"))
                or audit["stdout_sha256"] != sha256(file("solver.stdout"))
                or audit["original_csv_sha256"] != sha256(file("eonsim_pipe3d.csv"))
                or fit["verified_stages"] != 80 or fit["end_constraint_passes"] != 80
                or len(fit["minimum_jacobian"]) != 4 or not all(j > 0 for j in fit["minimum_jacobian"].values())
                or not all(0 <= audit[k]["ratio"] <= 1 for k in
                           ("worst_reported_linear", "worst_reported_nonlinear"))):
            raise ValueError(f"job {job}: published scope does not match original identity or gates")
        archive = destinations[job]
        full_path = Path(archive["PersistentPath"])
        producer_manifest = full_path / "archive.sha256"
        full_hash = archive["ProductionManifestSHA256"]
        if sha256(producer_manifest) != full_hash:
            raise ValueError(f"job {job} original producer inventory hash differs")
        producer = manifest(producer_manifest)
        for name in ("case.yaml", "launch-command.txt", "solver.stdout", "source.commit", "eonsim.sha256"):
            if sha256(file(name)) != producer[name]:
                raise ValueError(f"job {job} compact and full original differ for {name}")
        for name, expected in expected_mesh.items():
            if sha256(original(full_path, producer, name, sha256)) != expected:
                raise ValueError(f"job {job} original mesh differs: {name}")
        inputs_check = original(full_path, producer, "inputs-check.log", sha256).read_text().splitlines()
        if not set(["lumen.msh: OK", "wall.msh: OK", "part32/manifest.yaml: OK",
                    *(f"part32/rank_{rank}.h5: OK" for rank in range(32))]) <= set(inputs_check):
            raise ValueError(f"job {job} original mesh/partition input verification missing")
        options = args_line[args_line.index("-options_left") + 1:]
        identity = dict(case_id=f"official-pipe3d-{arm}", source_sha=source_sha,
                        relevant_source=source["effective_tree"], binary_sha256=elf,
                        yaml_sha256=sha256(file("case.yaml")), mesh_sha256=expected_mesh,
                        partition_sha256=anchor["provenance"]["partition_manifest_sha256"],
                        dependencies=dict(petsc="3.23.7 Release double int32 arch-linux-c-opt",
                                          mpi="Open MPI 4.1.8", configuration_sha256=sha256(depdir)),
                        ranks=int(args_line[args_line.index("-n") + 1]), threads=1, binding="core",
                        solver_options=options, initial_state="official cold start", first_step=1,
                        last_step=80, dt=1e-4, output_protocol="per-accepted-step native VTU and checkpoint",
                        protocol="FSI-QUAL-01")
        if capture_job == 916:
            candidate = qual01 / "pipe3d-R-cold-916.um9adG"
            cold = json.loads((args.workspace / "fsi-qual-independent/916-r80-cold-independent.json")
                              .read_text(encoding="utf-8"))
            capture_sha = cold["manifest_sha256"]
        else:
            candidate = Path(destinations[capture_job]["PersistentPath"])
            capture_sha = destinations[capture_job]["ProductionManifestSHA256"]
        if sha256(candidate / "archive.sha256") != capture_sha:
            raise ValueError(f"job {capture_job}: heavy producer manifest differs")
        results.append(dict(run_id=str(job), archive_id=f"fsi-qual-01/{job}", manifest_sha256=full_hash,
                            raw_paths=[str(full_path), str(candidate)], heavy_manifest_sha256=capture_sha,
                            historical_independent_receipt_sha256=sha256(signature),
                            heavy_capture_job=capture_job, heavy_capture_elf_sha256=anchor["provenance"]["elf_sha256"],
                            terminal=terminal[0], identity=identity,
                            qualification={name: "PASS" for name in HISTORICAL},
                            reverify=["native_original_endpoints"],
                            raw_available=True))
        request = dict(identity=identity, scopes=HISTORICAL, fresh_inputs_ready=False)
        requests[f"{arm}-historical"] = request
        extra = copy.deepcopy(request)
        extra["scopes"] = ["native_original_endpoints"]
        requests[f"{arm}-reread"] = extra
        extra = copy.deepcopy(request)
        extra["scopes"] = ["every_correction_independent_weak_form", "every_step_raw_snes_vectors",
                           "every_step_signed_power", "mass_balance"]
        requests[f"{arm}-full_independent"] = extra
    history = dict(schema=1, runs=results)
    emit(args.output / "historical-registry.private.json", history)
    emit(args.output / "historical-decisions.json",
         {name: classify(history, request) for name, request in requests.items()})


def replay(args):
    qual01 = args.archives / "FSI-QUAL-01"
    qual02 = args.archives / "FSI-QUAL-02"
    diagnostic = qual01 / "selected-six-steps"
    for folder, job in (("A868-B869", 868), ("A868-B869", 869), ("C870", 870)):
        pack = diagnostic / folder
        roster = {name.split("/", 1)[1]: value for name, value in manifest(pack / "contents.sha256").items()
                  if name.startswith(f"{job}/") and name.endswith(".petsc")}
        replay_receipt(args, str(job) + "-six-dut-returns", pack / str(job), "four_vec", roster,
                       dict(captures=sorted(roster), rows=288326))
    capture = qual02 / "752"
    hashed = json.loads((capture / "frozen-source-sha256.json").read_text(encoding="utf-8"))
    if set(hashed) == {"files"}:
        hashed = hashed["files"]
    from fsi_evidence import sha256

    require_hash = "1aefe9cd7cd58a5faba3d1ba097a33fcebc8f8043ecfd39eac4d36d1dcd1c5a8"
    if sha256(capture / "frozen-source-sha256.json") != require_hash:
        raise ValueError("archive 752 raw manifest differs from the QUAL-02 index")
    hashed["frozen-source-sha256.json"] = require_hash
    for call in (1, 4):
        replay_receipt(args, f"752-original-FS-{call}", capture, "svfsi_frozen", hashed,
                       dict(capture_dir=".", calls=[["FS", call]]))


def signed_power(args):
    qual01 = args.archives / "FSI-QUAL-01"
    source_a = qual01 / "A-power-13-51-64-80"
    a_sums = manifest(source_a / "contents.sha256")
    for step, name in [(13, "903.XX3pRY"), (51, "904.dpHyKM"),
                       (64, "905.qA8qIu"), (80, "906.eW6W5t")]:
        source_r = qual01 / f"pipe3d-R-replay-{name}"
        r_sums = manifest(source_r / "archive.sha256")
        anew = {key: value for key, value in a_sums.items() if key.startswith(f"{step}/") and "_power_step" in key}
        rold = {key: value for key, value in r_sums.items() if "_power_step" in key}
        a_prefix, = {key.split("_rank")[0] for key in anew}
        r_prefix, = {key.split("_rank")[0] for key in rold}
        replay_receipt(args, f"A-R-power-{step}", source_a, "signed_power", anew,
                       dict(candidate=a_prefix, reference=r_prefix, ranks=32, step=step, dt=1e-4, time=step*1e-4),
                       source_r, rold)


def fields(args, sha256):
    import numpy as np

    from fsi_external import Artifacts, TOOLS, module
    from fsi_pipe_audit import DOMAINS, checked_inputs, snapshot

    archive = args.archives / "FSI-QUAL-01"
    path = args.repo / TOOLS / "fsi-validation-01/field-comparison/tools"
    vtk = module(path / "native_reader.py", "native_reader")
    physical = module(path / "audit_native.py", "qual01_physical")
    signature = json.loads((args.workspace / "fsi-qual-independent/qual01-r-terminal/nine-fields-published-abcr.json")
                           .read_text(encoding="utf-8"))
    official = (args.workspace / "fsi-benchmark-01-svFSI-Tests/07-fsi/ale/03-pipe_3D").resolve()
    meshfiles = {Path(key).relative_to(official).as_posix(): value["sha256"]
                 for key, value in signature["official_mesh_inputs"].items()}
    mesh_inputs = Artifacts(official, meshfiles)
    reader = checked_inputs(vtk, mesh_inputs)
    mesh, groups, pairs, triangles, areas = vtk.load_mesh(reader, official)
    faces = physical.oriented_faces(reader, official, mesh)
    per_job = {}
    for arm, folder in (("A", "pipe3d-A-profile-862.lfhK4r"), ("R", "pipe3d-R-profile-865.j51NBO")):
        directory = archive / folder
        index = directory / "archive.sha256"
        expected = signature["provenance"][arm]["producer_manifest_sha256"]
        if sha256(index) != expected:
            raise ValueError(f"{arm}: native original manifest differs from the signed comparison")
        originals = Artifacts(directory, manifest(index))
        per_job[arm] = {}
        for name, suffix in (("lumen", ""), ("wall", "_solid")):
            mesh[name]["name"] = name
            pvtu = originals.file(f"eonsim_pipe3d_step1{suffix}.pvtu")
            per_job[arm][name] = snapshot(vtk, checked_inputs(vtk, originals), pvtu, mesh[name], 32)
        originals.recheck()
    official_sv = archive / "reference-772"
    sv_manifest = args.workspace / "fsi-benchmark-01-sol-evidence/raw-checked-772/raw-outputs.sha256"
    if sha256(sv_manifest) != "5f1f0620a8e8a71e73128479337186c4f522e497ca66a0a6e81bf7b910a026be":
        raise ValueError("official native reference manifest differs")
    sv = Artifacts(official_sv, {"32-procs/" + name.rsplit("/", 1)[-1]: value
                                 for name, value in manifest(sv_manifest).items()})
    reference = vtk.sv_snapshot(checked_inputs(vtk, sv), sv.file("32-procs/result_001.vtu"), mesh)
    sv.recheck()
    mesh_inputs.recheck()
    solution = per_job["A"]
    nodal = {}
    for domain, names in DOMAINS.items():
        for name in names:
            a, r = solution[domain][name], per_job["R"][domain][name]
            nodal[f"{domain}.{name}"] = float(np.linalg.norm(a - r) /
                                              (1e-12 * np.sqrt(r.size) + 1e-8 * np.linalg.norm(r)))
    metrics = physical.error_metrics(reference, solution, mesh, triangles, areas, groups["interface_all"], pairs)
    record = physical.record(solution, None, mesh, groups["interface_all"], pairs, faces, {}, 1e-4, 0.0)
    volume = record["volumes"]["lumen"]["current"]
    old_volume = mesh["lumen"]["weights"].sum()
    mass = float(volume - old_volume + sum(row["interval_relative_fluid_volume"]
                                           for name, row in record["faces"].items() if name.startswith("lumen_")))
    result = dict(job=862, native_reference=865, cross_code_reference=772, step=1,
                  max_native_gate_ratio=max(nodal.values()), native_gate_ratios=nodal,
                  cross_code_fields=metrics, interface=record["interface"],
                  volume_mass_defect=mass, volume_geometry=record["volumes"])
    emit(args.output / "862-step1-native-offline.json", result)
    print(json.dumps(result), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("registry", "replay", "power", "fields"))
    for key in ("repo", "overlay", "workspace", "archives", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(args.overlay / "scripts/workflow"))
    from fsi_evidence import classify, sha256

    if args.action == "registry":
        registry(args, sha256, classify)
    elif args.action == "replay":
        replay(args)
    elif args.action == "power":
        signed_power(args)
    else:
        fields(args, sha256)


if __name__ == "__main__":
    main()

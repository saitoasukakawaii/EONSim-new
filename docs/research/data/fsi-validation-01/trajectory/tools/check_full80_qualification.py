"""Review the four independently verified pipe_3D milestones and fresh endpoint fields."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path, PurePosixPath
import shlex
import sys

import h5py
import numpy as np

from section_pressure import section_weights


HERE = Path(__file__).resolve().parent
WORKSPACE = HERE.parent
SOURCE = "a82ca9d839f7e8a780e71fabab9af6aae99dec7e"
BINARY = "2589f97fbfe58ccb4bb32401854fc005f47fb2ce7262e3aa409b354f280819b2"
REMOTE = PurePosixPath("/home/shuoxing/workspace")
PROJECT = PurePosixPath("EONSim-fsi-val-01-production.DVN0v9sH")
RUNS = PROJECT / "runs" / SOURCE
ARCHIVE = Path("D:/EONSim-validation-data/FSI-VAL-01")
REVIEW_SHA = "b6f742ee3cd8b46bbc61e781f9d7823f501a37229abd5cb4bb43f7896853b43a"
PARTITION_SHA = "5ae4c77643a0e2a60b9dfc5e2c7d81fb0625b8639fdefa252a9f5da5169344e4"
ROW_RECEIPT_SHA = "16183ac190a674870656303a3fdcaea8f9e02c12f5222d0fb980343539703617"
DT = 1e-4
ALPHA_F = 2/3
ROWS = {"mesh": 90666, "pressure": 38214, "structure": 66686, "velocity": 92760}
PACKS = ("operators.petsc.gz", "rhs-stream.petsc.gz", "direct-stream.petsc.gz")
FIELD_KEYS = ("velocity", "pressure", "ale_displacement", "wall_velocity", "wall_displacement", "ale_velocity")
MILESTONES = (
    (1, 848, "848"),
    (4, 850, "phase4-850-final"),
    (20, 852, "phase20-852-gate"),
    (80, 854, "phase80-854-independent-recheck"),
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as input_file:
        return hashlib.file_digest(input_file, "sha256").hexdigest()


def load(path, expected=None):
    data = path.read_bytes()
    if expected is not None:
        require(hashlib.sha256(data).hexdigest() == expected, f"SHA-256 mismatch in {path}")
    return json.loads(data)


def read_sums(path):
    result = {}
    for row in path.read_text().splitlines():
        sha, name = row.split(maxsplit=1)
        name = name.removeprefix("*").removeprefix("./")
        require(name not in result, f"Duplicate checksum for {name} in {path}")
        result[name] = sha
    return result


def mirror_for(number, job):
    return ARCHIVE / "independent-mirrors" / SOURCE / str(850 if number == 1 else job)


def run_path(number, milestone, job):
    root = mirror_for(number, job) / RUNS
    if number == 1:
        return root / "stage-1-848/step-001"
    return root / f"phase-{milestone}" / f"step-{number:03d}-job-{job}"


def publication_path(number, milestone, job):
    if number == 1:
        return mirror_for(number, job) / PROJECT / "handoff/848/publication.json"
    return run_path(number, milestone, job) / "publication.json"


def gate_path(milestone, job, directory):
    if milestone == 1:
        return publication_path(1, 1, job)
    return mirror_for(milestone, job) / RUNS / f"phase-{milestone}/stage-job-{job}/publication.json"


def gate_sequence(final):
    result = {}
    index = {}
    start = 0
    for milestone, job, directory in MILESTONES:
        ledger = HERE / directory / "independent.json"
        if milestone > final and not ledger.is_file():
            for n in range(start + 1, final + 1):
                child = HERE / directory / f"step-{n:03d}.independent.json"
                result[n] = (milestone, job, child, digest(child))
            break
        gate = load(ledger)
        require(gate["decision"] == "PASS" and gate["step"] == milestone and gate["job"] == job
                and gate["source_sha"] == SOURCE and gate["binary_sha256"] == BINARY,
                f"Milestone {milestone} identity or decision differs")
        pub_path = gate_path(milestone, job, directory)
        pub = load(pub_path, gate["publication_sha256"])
        index[milestone] = (gate, ledger, pub, pub_path)
        require(pub["step"] == milestone and pub["job"] == job and pub["source_sha"] == SOURCE,
                f"Publication does not belong to milestone {milestone}")
        if milestone == 1:
            require(pub["schema"] == "fsi-val01-publication-v1", "Unexpected first-step publication schema")
            result[1] = (milestone, job, ledger, digest(ledger))
        else:
            require(pub["schema"] == "fsi-val01-phase-publication-v1"
                    and gate["from_step"] == start and gate["through_step"] == milestone
                    and gate["verifier_runtime"]["optimization"] == 0, f"Milestone {milestone} scope differs")
            rows = gate["steps"]
            pubs = pub["step_publications"]
            require([row["step"] for row in rows] == list(range(start + 1, milestone + 1))
                    and len(rows) == len(pubs), f"Milestone {milestone} has an incomplete ordered receipt list")
            for row, named in zip(rows, pubs, strict=True):
                n = row["step"]
                expected = publication_path(n, milestone, job)
                referenced = mirror_for(n, job) / PurePosixPath(named["path"]).relative_to(REMOTE)
                require(row["decision"] == "PASS" and referenced == expected
                        and digest(referenced) == named["sha256"], f"Milestone publication mismatch at step {n}")
                result[n] = (milestone, job, ledger.parent / row["file"], row["sha256"])
            require(pub["last_publication"] == pubs[-1]["path"]
                    and pub["last_publication_sha256"] == pubs[-1]["sha256"],
                    f"Wrong terminal publication for milestone {milestone}")
            parent = pub_path.parent
            require((parent / "stage.exit").read_text().strip() == "0", f"Milestone {milestone} scheduler exit differs")
            predecessor, name = (parent / "predecessor-publication.sha256").read_text().split(maxsplit=1)
            previous_gate, previous_ledger, _, _ = index[start]
            previous_pub = mirror_for(milestone, job) / PurePosixPath(name.strip()).relative_to(REMOTE)
            require(predecessor == previous_gate["publication_sha256"] and digest(previous_pub) == predecessor,
                    f"Milestone {milestone} predecessor publication does not match")
            # 852 consumed the initial 850 receipt. The follow-up 850 review independently
            # verified the same published milestone and is used for step records here.
            consumed = HERE / "phase4-850-independent/independent.json" if milestone == 20 else previous_ledger
            require(digest(parent / "predecessor-independent.json") == digest(consumed),
                    f"Milestone {milestone} used a different predecessor independent gate")
            if milestone == 20:
                early = load(consumed)
                require(early["publication_sha256"] == predecessor and early["decision"] == "PASS"
                        and early["source_sha"] == SOURCE and early["step"] == start,
                        "Initial 850 gate and final review refer to different runs")
        if final <= milestone:
            break
        start = milestone
    require(set(range(1, final + 1)) <= result.keys(), "Combined milestone sequence is incomplete")
    return result, index


def normalized(row, number):
    if number != 1:
        return row["linear"], row["fields"]
    source = row["evidence"]
    snes = source["corrections_and_snes"]
    linear = dict(n=snes["n"], step=snes["time"], corrections=snes["corrections"],
                  newton_residual_l2=snes["newton_residual_l2"],
                  relative_snes_limit=snes["field_relative_threshold"],
                  field_log=[{"name": name, **field} for name, field in snes["field_stop"].items()],
                  snes_reason=3, decoded_native_sha256=snes["decoded_native_sha256"],
                  raw_member_sha256=snes["sha256"])
    return linear, {**source["native_fields"], **source["checkpoint"]}


def listed_offsets(correction):
    names = ("operators.petsc.gz", "rhs-stream.petsc.gz", "direct-stream.petsc.gz")
    if "offsets" in correction:
        return [correction["offsets"][name] for name in names]
    return correction["ranges"]


def check_step(number, item, previous_run, previous_pub):
    milestone, job, receipt_path, receipt_sha = item
    row = load(receipt_path, receipt_sha)
    require(row["decision"] == "PASS" and row["job"] == job and row["step"] == number
            and row["source_sha"] == SOURCE, f"{number} has wrong receipt identity")
    current = run_path(number, milestone, job)
    pub_file = publication_path(number, milestone, job)
    pub = load(pub_file, row["publication_sha256"])
    require(pub["source_sha"] == SOURCE and pub["step"] == number and pub["job"] == job
            and pub["schema"] == "fsi-val01-publication-v1",
            f"{number} step publication identity differs")
    logical = current.relative_to(mirror_for(number, job))
    require(PurePosixPath(pub["server_directory"]) == REMOTE / logical, f"{number} raw source directory differs")
    require(pub["archive_relative"] == f"{SOURCE}/step-{number:03d}-job-{job}", f"{number} archive identity differs")
    manifest = current / "step-evidence.sha256"
    require(digest(manifest) == pub["evidence_sha256"], f"{number} raw step manifest differs")
    raw = read_sums(manifest)
    linear, fields = normalized(row, number)
    require(row.get("evidence_sha256", pub["evidence_sha256"]) == pub["evidence_sha256"],
            f"{number} independent receipt references a different step manifest")
    require(digest(current / "official_pipe3d_comparison.yaml")
            == "ea4b3625b427c1f6c47c1721cbf89e68d524b9e34a55758495f3451fe485b728",
            f"{number} deck differs from the frozen candidate")
    require((current / "run.exit").read_text().strip() == "0", f"{number} solver exit differs")
    cmd = shlex.split((current / "launch-command.txt").read_text())
    require(int(cmd[cmd.index("-stop_after") + 1]) == number
            and cmd[cmd.index("-pc_factor_mat_solver_type") + 1] == "superlu_dist",
            f"{number} launch differs from the planned fixed-step direct control")
    if previous_run is not None:
        require(PurePosixPath(cmd[cmd.index("-restart") + 1]) == previous_run / "checkpoint"
                and load(current / "predecessor.json") == previous_pub,
                f"{number} predecessor checkpoint chain differs")
    else:
        require("-restart" not in cmd, "First step is not a cold start")
    archive = ARCHIVE / SOURCE / f"step-{number:03d}-job-{job}"
    stored = load(archive / "archive-receipt.json")
    require(stored["publication_sha256"] == row["publication_sha256"]
            and stored["schema"] == "fsi-val01-archive-receipt-v1",
            f"{number} archive receipt binds a different publication")
    published = {entry["file"]: entry for entry in pub["files"]}
    stored_files = {entry["file"]: entry for entry in stored["files"]}
    require(len(pub["files"]) == len(stored["files"]) == len(PACKS)
            and set(published) == set(stored_files) == set(PACKS), f"{number} missing archive files")
    originals = read_sums(current / "native-streams.sha256")
    for name in PACKS:
        p = published[name]
        saved = stored_files[name]
        expected_path = archive / name
        require(all(p[k] == saved[k] for k in ("sha256", "native_sha256", "size"))
                and Path(saved["archive_path"]).resolve() == expected_path.resolve()
                and expected_path.stat().st_size == p["size"],
                f"{number} archived {name} identity or length differs")
        plain = name.removesuffix(".gz")
        require(p["sha256"] == linear["raw_member_sha256"][name]
                and p["native_sha256"] == originals[plain] == linear["decoded_native_sha256"][plain],
                f"{number} {name} compressed/decompressed verification differs")
    for key in ("solver.stdout", "solver.stderr", "launch-command.txt"):
        require(digest(current / key) == raw[key] == linear["raw_member_sha256"][key],
                f"{number} {key} seal differs")

    step = linear["step"]
    time, dt, evaluation = [float(step[k]) for k in ("time", "accepted_dt", "evaluation_time")]
    expected_time = number * DT
    expected_stage = (number - 1 + ALPHA_F) * DT
    require(int(step["fsi_step"]) == number and int(step["time_order"]) == 2
            and abs(time - expected_time) <= 8e-18 and abs(dt - DT) <= 8e-18
            and abs(evaluation - expected_stage) <= 8e-18 and float(step["applied_pressure"]) == 50000,
            f"{number} physical clock or load differs")
    corrections = linear["corrections"]
    norms = linear["newton_residual_l2"]
    require(len(corrections) == int(step["snes_iterations"]) and len(norms) == len(corrections) + 1
            and all(math.isfinite(x) and x >= 0 for x in norms)
            and math.isclose(norms[-1], float(step["residual"]), rel_tol=1e-12)
            and ((linear["snes_reason"] == 2 and norms[-1] <= 1e-12) or
                 (linear["snes_reason"] == 3 and norms[-1] <= linear["relative_snes_limit"])),
            f"{number} SNES reason or true norm fails")
    previous_offsets = [0, 0, 0]
    for i, correction in enumerate(corrections, 1):
        current_offsets = listed_offsets(correction)
        factor = (row["evidence"]["line_search_factors"][i - 1] if number == 1
                  else correction["line_search_factor"])
        require(correction["step"] == number and correction["attempt"] == 1 and correction["newton"] == i
                and 0 < factor <= 1 + 4e-15 and 0 <= correction["fp64_relative"] <= 1e-10
                and math.isfinite(correction["state_linf"])
                and all(a == previous_offsets[k] and b > a for k, (a, b) in enumerate(current_offsets)),
                f"{number} correction {i} count, identity, byte range or true residual fails")
        previous_offsets = [b for _, b in current_offsets]
    block = fields["field_residuals"]
    log_fields = {entry["name"]: entry for entry in linear["field_log"]}
    require(set(block) == set(log_fields) == set(ROWS), f"{number} field keys differ")
    for key, expected_rows in ROWS.items():
        signal = block[key]
        log = log_fields[key]
        limit = signal["limit"]
        require(int(signal["rows"]) == expected_rows and int(log.get("equation_rows", log.get("row_count"))) == expected_rows
                and math.isclose(limit, 1e-12 + 1e-8 * signal["initial_rms"], rel_tol=1e-14)
                and 0 <= signal["final_rms"] <= limit
                and int(log.get("constraint_rows", "0")) == 0
                and int(log["accepted"]) == 1 and float(log["constraint_max"]) <= float(log["constraint_limit"]),
                f"{number} {key} field acceptance or eliminated-constraint record fails")
    combined = math.sqrt(math.fsum(ROWS[key] * block[key]["final_rms"] ** 2 for key in ROWS))
    require(math.isclose(combined, norms[-1], rel_tol=1e-12), f"{number} native block norms do not close")

    endpoint, stage = fields["jacobian"], fields["stage_jacobian"]
    for domain in ("lumen", "wall"):
        require(all(math.isfinite(values[domain]["min"]) and values[domain]["min"] > 0
                    and values[domain]["nonpositive"] == 0 for values in (endpoint, stage)),
                f"{number} {domain} has nonpositive stage or endpoint J")
    interface = fields["interface"]["interface_all"]
    jumps = {key: interface[key] for key in ("ale_wall_displacement_jump_max", "fluid_wall_velocity_jump_max",
                                              "ale_wall_velocity_jump_max")}
    require(interface["nodes"] == 7294 and all(value == 0 for value in jumps.values()),
            f"{number} native interface motion has a jump")
    agree = fields.get("checkpoint_field_max_difference", fields.get("fields"))
    require(set(agree) == set(FIELD_KEYS) and all(value == 0 for value in agree.values())
            and fields.get("checkpoint_shards", fields.get("ranks")) == 32
            and fields["partition_manifest_sha256" if number > 1 else "partition_sha256"] == PARTITION_SHA
            and (number == 1 or fields["row_archive_sha256"] == ROW_RECEIPT_SHA),
            f"{number} checkpoint, partition and native field binding differs")
    return dict(step=number, job=job, time=time, accepted_dt=dt, evaluation_time=evaluation,
                corrections=len(corrections), max_relative_linear=max(x["fp64_relative"] for x in corrections),
                final_snes_l2=norms[-1], field_gate_ratio={k: block[k]["fraction_of_gate"] for k in ROWS},
                endpoint_min_j={k: endpoint[k]["min"] for k in endpoint},
                stage_min_j={k: stage[k]["min"] for k in stage}, interface_jumps=jumps,
                checkpoint=fields.get("checkpoint_generation", fields.get("current")),
                receipt=receipt_path.relative_to(HERE).as_posix(), receipt_sha256=receipt_sha,
                publication_sha256=row["publication_sha256"], archive_directory=str(archive)), REMOTE / logical, pub


def endpoint_crosscheck(step):
    from verify_direct_step import output_stem
    import verify_pipe3d_endpoints as reader

    inputs = reader.Inputs()
    mesh, groups, pair, tris, areas = reader.load_mesh(inputs, WORKSPACE / "fsi-benchmark-01-svFSI-Tests/07-fsi/ale/03-pipe_3D")
    current = run_path(step, 80, 854)
    stem = output_stem(step)
    candidate = {}
    expected_time = step * DT
    for domain, suffix in (("lumen", ""), ("wall", "_solid")):
        pvd = current / f"{stem}{suffix}.pvd"
        point = reader.pvd_series(inputs, pvd)
        require(set(point) == {step}
                and abs(point[step][0] - expected_time) <= (0 if step == 80 else 8e-18),
                f"{domain} PVD does not contain step {step} at t={expected_time}")
        candidate[domain] = reader.eon_snapshot(inputs, point[step][1], domain, mesh[domain])
        require(all(np.isfinite(val).all() for val in candidate[domain].values()), f"Non-finite {domain} endpoint field")
    reference_file = WORKSPACE / f"fsi-benchmark-01-sol-evidence/raw-checked-772/result_{step:03d}.vtu"
    expected = WORKSPACE / "fsi-benchmark-01-sol-evidence/raw-checked-772/raw-outputs.sha256"
    raw_reference = {Path(key).name: value for key, value in read_sums(expected).items()}
    reference_sha = digest(reference_file)
    require(reference_sha == raw_reference[reference_file.name], "svFSI raw VTU SHA-256 mismatch")
    reference = reader.sv_snapshot(inputs, reference_file, mesh)
    output = {}
    for key, domain, field in (("fluid_velocity", "lumen", "velocity"), ("pressure", "lumen", "pressure"),
                               ("wall_velocity", "wall", "velocity"), ("wall_displacement", "wall", "displacement"),
                               ("ale_displacement", "lumen", "mesh_displacement"),
                               ("interface_displacement", "wall", "displacement")):
        raw_reference_field, raw_candidate_field = reference[domain][field], candidate[domain][field]
        cells, weights = mesh[domain]["cells"], mesh[domain]["weights"]
        difference = raw_candidate_field - raw_reference_field
        if key == "interface_displacement":
            cells, weights = tris, areas
            difference = difference[groups["interface_all"]]
        nodal_error = np.linalg.norm(difference, axis=1) if difference.ndim == 2 else np.abs(difference)
        output[key] = reader.error_norms(raw_reference_field, raw_candidate_field, cells, weights)
        output[key]["maximum_absolute_error"] = float(np.max(nodal_error))
    minimum = {domain: reader.jacobian(candidate[domain][key], mesh[domain])["min"]
               for domain, key in (("lumen", "mesh_displacement"), ("wall", "displacement"))}
    for tag in ("wall_inlet", "wall_outlet"):
        nodes = mesh["wall"]["faces"][tag][0]
        require(all(np.all(candidate["wall"][key][nodes, 2] == 0) for key in ("displacement", "velocity")),
                f"Terminal {tag} axial constraint differs")
    interface = reader.interface_motion(reference, candidate, groups, pair)["eonsim"]["interface_all"]
    require(all(interface[name] == 0 for name in ("ale_wall_displacement_jump_max", "fluid_wall_velocity_jump_max",
                                                  "ale_wall_velocity_jump_max")), "Terminal interface jumps")
    manifest = read_sums(current / "step-evidence.sha256")
    terminal_files = {}
    for filename in inputs.fingerprints:
        path = Path(filename)
        if path.is_relative_to(current.resolve()):
            relative = path.relative_to(current.resolve()).as_posix()
            terminal_files[relative] = inputs.fingerprints[filename]["sha256"]
            require(terminal_files[relative] == manifest[relative], f"Terminal {relative} seal differs")
    require(sum(name.endswith(".vtu") for name in terminal_files) == 64
            and sum(name.endswith(".pvtu") for name in terminal_files) == 2
            and sum(name.endswith(".pvd") for name in terminal_files) == 2,
            "Terminal native output roster must include 32 VTUs per domain and both PVTU/PVD pairs")
    first = run_path(1, 1, 848)
    raw_signature = {}
    reference_signatures = None
    for run in (first, current):
        generation = (run / "checkpoint/current").read_text().split()[1]
        cp = run / "checkpoint" / generation
        clock = (cp / "manifest").read_text().split()
        trigger = 1 if run == first else step
        require(clock[0] == "EONSim_checkpoint_v3" and clock[1] == "32" and clock[2] == str(trigger)
                and abs(float(clock[3]) - trigger * DT) <= 8e-18, "Terminal checkpoint clock mismatch")
        signed = read_sums(run / "step-evidence.sha256")
        signatures = []
        for rank in range(32):
            state = cp / f"state_rank{rank}.h5"
            require(digest(state) == signed[state.relative_to(run).as_posix()],
                    f"Checkpoint raw member mismatch at step {trigger}, rank {rank}")
            with h5py.File(state, "r") as file:
                values = file["metadata"][()]
                require(int(values[1]) == rank and int(values[8]) == trigger
                        and float(file["clock"][()][0]) == float(clock[3]),
                        f"Checkpoint rank header differs at step {trigger}, rank {rank}")
                signatures.append(str(int(values[7])))
        raw_signature[str(trigger)] = signatures
        if reference_signatures is None:
            reference_signatures = signatures
        else:
            require(signatures == reference_signatures, "Raw checkpoint signature differs from cold-start artifacts")
    first_correction = HERE / "848/checkpoint-signature-correction.json"
    exact = load(first_correction)
    require([x["signature"] for x in exact["corrected_checkpoint_ranks"]] == raw_signature["1"],
            "Cold-start checkpoint correction differs from raw 848 HDF5 metadata")
    physical = endpoint_pressure_and_flow(step, mesh["lumen"], candidate["lumen"], reference["lumen"])
    return dict(reference_job=772, reference_raw_vtu_sha256=reference_sha, time=expected_time,
                six_field_reference_mass_errors=output, candidate_minimum_jacobian=minimum,
                interface=interface, terminal_pvd_and_vtu_sha256=terminal_files,
                exact_checkpoint_rank_signatures=raw_signature,
                cold_start_signature_correction_sha256=digest(first_correction), native_pressure_and_flow=physical)


def endpoint_pressure_and_flow(step, mesh, candidate, reference):
    history_path = HERE / "field-comparison/results/observables.json"
    payload = history_path.read_bytes()
    history = json.loads(payload)["runs"]
    weights = {str(z): section_weights(mesh["xyz"], mesh["cells"], z) for z in (1, 5, 9)}
    output = {}
    for label, fields in (("candidate", candidate), ("772", reference)):
        rows = history[label]["rows"]
        require(len(rows) >= step and rows[step - 1]["step"] == step,
                f"Native pressure comparison has no {label} endpoint at step {step}")
        row = rows[step - 1]
        require(abs(row["time"] - step * DT) <= 8e-18 and (label != "candidate" or int(row["job"]) == 854),
                f"Native pressure comparison identity differs for {label} at step {step}")
        pressure, velocity = fields["pressure"], fields["velocity"]
        sections = {z: float(weights[z] @ pressure / weights[z].sum()) for z in weights}
        for z, value in sections.items():
            require(math.isclose(value, row["sections"][z]["area_mean"], rel_tol=1e-12, abs_tol=2e-10),
                    f"Native pressure comparison differs for {label} at section {z}")
        xyz = mesh["xyz"] + fields["mesh_displacement"]
        caps = {}
        for end, outward_z in (("lumen_inlet", -1), ("lumen_outlet", 1)):
            faces = mesh["faces"][end][1]
            a, b, c = xyz[faces].transpose(1, 0, 2)
            area_vectors = 0.5 * np.cross(b - a, c - a)
            area_vectors *= np.where(area_vectors[:, 2] * outward_z < 0, -1., 1.)[:, None]
            area = np.linalg.norm(area_vectors, axis=1)
            face_pressure = pressure[faces].mean(axis=1)
            traction = -np.einsum("i,ij->j", face_pressure, area_vectors)
            cap_values = dict(area=float(area.sum()),
                              current_area_pressure_mean=float(area @ face_pressure / area.sum()),
                              outward_velocity_flux=float(np.sum(velocity[faces].mean(axis=1) * area_vectors)),
                              pressure_traction_resultant=traction.tolist())
            for key, value in cap_values.items():
                require(np.allclose(value, row["faces"][end][key], rtol=2e-12, atol=2e-10),
                        f"Native {label} cap integration differs for {end}.{key}")
            caps[end] = cap_values
        output[label] = dict(reference_section_mean_pressure=sections, current_cap_integrals=caps)
    return dict(validation_scope="P1 endpoint field integrals on registered native meshes",
                independent_history_sha256=hashlib.sha256(payload).hexdigest(),
                section_integrator_sha256=digest(HERE / "section_pressure.py"), endpoints=output)


def boundary_constraints(table, first, final):
    import verify_pipe3d_endpoints as reader

    inputs = reader.Inputs()
    mesh, _, _, _, _ = reader.load_mesh(inputs, WORKSPACE / "fsi-benchmark-01-svFSI-Tests/07-fsi/ale/03-pipe_3D")
    frozen = mirror_for(1, 848) / "EONSim-pipe3d-next-run.nqgwoIvH/artifacts/schema2-snapshot/capture.json"
    frozen_receipt = load(frozen)
    parts = frozen_receipt["partition_sha256"]
    part_dir = mirror_for(1, 848) / "fsi-benchmark-01-sol-evidence/ad02a929-candidate.1pQFzsed/case/part32"
    require(digest(part_dir / "manifest.yaml") == PARTITION_SHA, "Boundary check partition has changed")
    regions = {}
    fluid_boundary = mesh["lumen"]["faces"]["lumen_wall"][0]
    for end in ("inlet", "outlet"):
        fluid_cap = mesh["lumen"]["faces"][f"lumen_{end}"][0]
        wall_cap = mesh["wall"]["faces"][f"wall_{end}"][0]
        mesh_cap = np.setdiff1d(fluid_cap, fluid_boundary)
        require(len(fluid_cap) - len(mesh_cap) == 64, f"Unexpected fluid {end} interface/wall overlap")
        regions["ale_" + end] = ("lumen", mesh_cap)
        regions["wall_" + end] = ("wall", wall_cap)
    joined = {key: np.flatnonzero(np.isin(mesh[domain]["from_joined"], nodes)) + 1
              for key, (domain, nodes) in regions.items()}
    have = {key: [] for key in regions}
    owners = {}
    for rank in range(32):
        h5 = part_dir / f"rank_{rank}.h5"
        require(digest(h5) == parts[h5.name], f"Boundary index partition differs on rank {rank}")
        with h5py.File(h5, "r") as file:
            node = file["node_ids"][()]
            local_owner = file["owners"][()] == rank
        subset = {key: np.flatnonzero(np.isin(node, ids) & local_owner) for key, ids in joined.items()}
        if any(len(idx) for idx in subset.values()):
            owners[rank] = subset
            for key, idx in subset.items():
                have[key].extend(node[idx])
    for key, ids in joined.items():
        require(np.array_equal(np.sort(have[key]), ids), f"Eliminated {key} node coverage differs")

    outcome = []
    for n in range(first, final + 1):
        milestone, job, _, _ = table[n]
        current = run_path(n, milestone, job)
        pointer = (current / "checkpoint/current").read_text().split()[1]
        folder = current / "checkpoint" / pointer
        maxima = {key: dict(displacement=0., velocity=0.) for key in regions}
        for rank, subset in owners.items():
            state_path = folder / f"state_rank{rank}.h5"
            with h5py.File(state_path, "r") as state:
                physical = state["physical"][()].reshape(-1, 10)
                mesh_velocity = state["mesh_velocity"][()].reshape(-1, 3)
                wall_displacement = state["solid_displacement"][()].reshape(-1, 3)
            for key, index in subset.items():
                if not len(index):
                    continue
                if key.startswith("ale"):
                    d = physical[index, 4:7]
                    v = mesh_velocity[index]
                else:
                    d = wall_displacement[index, 2]
                    v = physical[index, 9]
                require(np.isfinite(d).all() and np.isfinite(v).all(), f"Non-finite eliminated {key}, step {n}")
                maxima[key]["displacement"] = max(maxima[key]["displacement"], float(np.max(abs(d))))
                maxima[key]["velocity"] = max(maxima[key]["velocity"], float(np.max(abs(v))))
        for key, values in maxima.items():
            require(values["displacement"] == values["velocity"] == 0,
                    f"Eliminated boundary constraint crossed at step {n}, {key}: {values}")
        outcome.append(dict(step=n, maximum_absolute_eliminated_components=maxima))
    return dict(status="PASS", excluded_interface_nodes_per_fluid_end=64,
                owner_node_counts={key: len(ids) for key, ids in joined.items()}, steps=outcome)


def comparison_crosscheck(rows, terminal):
    path = HERE / "field-comparison/results/six-field-errors.csv"
    if not path.is_file():
        return dict(status="BLOCKED", reason="Independent six-field history table is absent")
    data = path.read_bytes()
    candidates = [r for r in csv.DictReader(data.decode("utf-8-sig").splitlines())
                  if r["candidate_series"] == "candidate"]
    expected = {"fluid_velocity", "fluid_pressure", "wall_velocity", "wall_displacement",
                "ale_displacement", "interface_motion"}
    seen = {}
    job_at = {row["step"]: row["job"] for row in rows}
    for item in candidates:
        n, field = int(item["step"]), item["field"]
        require(item["origin"] == "native reanalysis" and item["reference_job"] == "772"
                and field in expected and 1 <= n <= 80 and int(item["candidate_job"]) == job_at[n]
                and abs(float(item["time"]) - n * DT) <= 8e-18 and (n, field) not in seen,
                f"Inconsistent six-field comparison row at step {n}, {field}")
        keys = ("absolute_l2", "reference_l2", "relative_l2", "absolute_rms", "maximum_absolute_error")
        values = {key: float(item[key]) for key in keys}
        require(all(math.isfinite(value) and value >= 0 for value in values.values())
                and math.isclose(values["relative_l2"], values["absolute_l2"] / values["reference_l2"],
                                 rel_tol=1e-12), f"Inconsistent reference mass norm at {n}, {field}")
        seen[n, field] = values
    if len(seen) != 480:
        return dict(status="INCOMPLETE", rows=len(seen), expected=480,
                    history_csv_sha256=hashlib.sha256(data).hexdigest())
    for field in expected:
        terminal_key = {"fluid_pressure": "pressure", "interface_motion": "interface_displacement"}.get(field, field)
        for k, val in terminal[terminal_key].items():
            require(math.isclose(seen[80, field][k], val, rel_tol=5e-11, abs_tol=1e-14),
                    f"Terminal independent mass-integral cross-check differs for {field}.{k}")
    peaks = {field: max((seen[n, field]["relative_l2"], n) for n in range(1, 81)) for field in expected}
    return dict(status="PASS", rows=len(seen), actual_terminal_fields_crosschecked=len(expected),
                history_csv_sha256=hashlib.sha256(data).hexdigest(),
                peak_relative_l2_and_step={field: dict(maximum=val, step=n) for field, (val, n) in peaks.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--through", type=int, default=80, help="Precheck only the currently reviewed prefix")
    parser.add_argument("--constraints-from", type=int, help="Also check raw eliminated cap values on the current prefix")
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    if sys.flags.optimize:
        parser.error("Python optimization must be disabled")
    require(1 <= args.through <= 80, "Invalid accepted step count")
    reader_base = WORKSPACE / "fsi-val01-independent/docs/research/data/fsi-validation-01"
    require(digest(reader_base / "reader/verify_pipe3d_endpoints.py") == REVIEW_SHA, "Endpoint reader seal differs")
    sys.path[:0] = [str(reader_base), str(reader_base / "reader")]
    table, gates = gate_sequence(args.through)
    startup_signature = load(HERE / "848/checkpoint-signature-correction.json")
    require(startup_signature["source_sha"] == SOURCE and startup_signature["step"] == 1
            and startup_signature["job"] == 848 and startup_signature["earlier_gate_sha256"] == table[1][3]
            and startup_signature["publication_sha256"] == gates[1][0]["publication_sha256"],
            "Cold-start checkpoint signature correction has wrong identity")
    exact_signatures = [item["signature"] for item in startup_signature["corrected_checkpoint_ranks"]]
    require(len(exact_signatures) == 32 and all(int(value) > 0 for value in exact_signatures),
            "Cold-start checkpoint signature roster is incomplete")
    rows = []
    prev_path = prev_pub = None
    for n in range(1, args.through + 1):
        result, prev_path, prev_pub = check_step(n, table[n], prev_path, prev_pub)
        if n > 1:
            step_receipt = load(table[n][2], table[n][3])
            ranks = step_receipt["fields"]["rank_signatures"]
            require(step_receipt["verifier_runtime"]["optimization"] == 0
                    and [str(value) for value in ranks] == exact_signatures,
                    f"Step {n} verifier optimization or raw checkpoint partition signatures differ")
        rows.append(result)
    header = dict(verified_steps=len(rows), last_time=rows[-1]["time"],
                  actual_corrections=sum(x["corrections"] for x in rows),
                  maximum_relative_linear_residual=max(x["max_relative_linear"] for x in rows))
    if args.through != 80:
        require(args.output_dir is None, "A prefix may not create an 80-step gate")
        if args.constraints_from is not None:
            require(1 <= args.constraints_from <= args.through, "Invalid constraint review interval")
            front = boundary_constraints(table, args.constraints_from, args.through)
            header["raw_cap_constraints"] = {k: v for k, v in front.items() if k != "steps"}
            header["raw_cap_review_count"] = len(front["steps"])
        print(json.dumps(header, indent=2))
        return
    require(rows[-1]["time"] == 0.008 and args.output_dir is not None, "Full stage needs exact final time and a fresh output")
    last = endpoint_crosscheck(80)
    for domain, recomputed in last["candidate_minimum_jacobian"].items():
        require(math.isclose(recomputed, rows[-1]["endpoint_min_j"][domain], rel_tol=0, abs_tol=5e-14),
                f"Terminal raw {domain} minimum J differs from the validated step")
    gate, ledger, _, _ = gates[80]
    boundary = boundary_constraints(table, 1, 80)
    comparison = comparison_crosscheck(rows, last["six_field_reference_mass_errors"])
    require(comparison["status"] == "PASS", f"Six-field trajectory review unfinished: {comparison}")
    historical = WORKSPACE / "EONSim-pipe3d-next/docs/research/data/fsi-benchmark-01/INDEPENDENT_PIPE3D.md"
    historical_patch = dict(file=historical.relative_to(WORKSPACE).as_posix(), sha256=digest(historical),
                            runs=[772, 827],
                            scope="Selected historical fluid ALE/VMS volume, pressure traction and backflow terms")
    original61 = HERE / "phase80-854-independent/step-061.independent.json"
    adjudicated61 = HERE / "phase80-854-step61-adjudication/independent.json"
    detail61 = load(adjudicated61)
    checked61 = load(table[61][2], table[61][3])
    require(detail61["decision"] == "PASS" and detail61["step"] == 61 and detail61["job"] == 854
            and detail61["superseded_receipt_sha256"] == digest(original61)
            and detail61["publication_sha256"] == rows[60]["publication_sha256"]
            and detail61["linear"] == checked61["linear"] and detail61["fields"] == checked61["fields"],
            "Step-61 stand-alone adjudication and full phase replay differ")
    step61 = dict(initial_receipt_sha256=digest(original61), replay_receipt_sha256=table[61][3],
                  adjudication_sha256=digest(adjudicated61), **detail61["adjudication"])
    answer = dict(decision="PASS", step=80, through_step=80, from_step=20, source_sha=SOURCE,
                  binary_sha256=BINARY, job=854, publication_sha256=gate["publication_sha256"],
                  raw_automatic_phase_receipt=dict(file=str(ledger.relative_to(HERE)), sha256=digest(ledger)),
                  scope=dict(linear_original_equations="Each actual returned correction independently recomputed",
                             nonlinear_stopping="SNES raw vectors and mapped free owner rows independently checked",
                             native_trajectory="80 registered, fixed-step accepted fields and checkpoints",
                             full_domain_nonlinear_weak_form="NOT RUN", pr_final_head="UNVERIFIED"),
                  verifier_runtime=dict(python=sys.version.split()[0], optimize=sys.flags.optimize,
                                        numpy=np.__version__, h5py=h5py.__version__),
                  review_tool_sha256=digest(Path(__file__)), verifier_cli=sys.orig_argv,
                  checkpoint_rank_signatures_matched_through_step=len(rows),
                  predecessor_milestone_sha256={str(k): digest(v[1]) for k, v in gates.items() if k != 80},
                  min_stage_j={k: min(row["stage_min_j"][k] for row in rows) for k in last["candidate_minimum_jacobian"]},
                  min_endpoint_j={k: min(row["endpoint_min_j"][k] for row in rows) for k in last["candidate_minimum_jacobian"]},
                  least_field_margin={k: max(row["field_gate_ratio"][k] for row in rows) for k in ROWS},
                  **header, steps=rows, terminal=last, raw_eliminated_boundary_constraints=boundary,
                  independent_trajectory_field_comparison=comparison, historical_local_weak_form=historical_patch,
                  step_61_log_precision_adjudication=step61)
    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=False)
    temporary = out / "independent.tmp"
    with temporary.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(answer, stream, indent=2, ensure_ascii=False, allow_nan=False)
        stream.write("\n")
    published = out / "independent.json"
    temporary.rename(published)
    print(json.dumps({**header, "file": str(published), "sha256": digest(published)}, indent=2))


if __name__ == "__main__":
    main()

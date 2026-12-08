"""Moving nonmatching monolithic FSI: distributed H/H^T, ALE Jv, restart and BE refinement."""
import argparse
import copy
import hashlib
import json
import math
import re
import shutil
import xml.etree.ElementTree as ET
from pathlib import Path

from verify_reference_interface import Runner, fields, generate
from verify_sampled_output import decode


def hdf_arrays(runner, path, name):
    tool = shutil.which("h5dump")
    assert tool, "Activate the locked HDF5 runtime"
    text = runner.run(name, [tool, "-x", "-m", "%.17g", path])
    arrays = {}
    for dataset in ET.fromstring(text).findall(".//{*}Dataset"):
        kind = list(dataset.find("{*}DataType/{*}AtomicType"))[0]
        data = dataset.find("{*}Data/{*}DataFromFile")
        if data is None:
            dimensions = [int(d.attrib["DimSize"]) for d in dataset.findall("{*}Dataspace/{*}SimpleDataspace/{*}Dimension")]
            assert dimensions and math.prod(dimensions) == 0
            arrays[dataset.attrib["Name"]] = []
            continue
        arrays[dataset.attrib["Name"]] = [(int if kind.tag.endswith("IntegerType") else float)(value)
                                         for value in (data.text or "").split()]
    return arrays


def projection(runner, part, ranks):
    rows = {}
    for rank in range(ranks):
        arrays = hdf_arrays(runner, part / f"rank_{rank}.h5", f"projection-{ranks}-{rank}")
        assert arrays["meta"][0] == 4 and arrays["reference_projection"] == [1]
        nodes = arrays["node_ids"]
        for i in range(len(arrays["projection_rows"]) // 4):
            item = arrays["projection_rows"][4 * i:4 * i + 4]
            weights = arrays["projection_weights"][3 * i:3 * i + 3]
            row = tuple(zip((nodes[n] for n in item[1:]), weights))
            slave = nodes[item[0]]
            if slave in rows:
                assert rows[slave] == row
            rows[slave] = row
    assert rows and any(sum(weight > 1e-12 for _, weight in row) == 3 for row in rows.values())
    assert all(abs(sum(weight for _, weight in row) - 1) < 1e-12 for row in rows.values())
    return rows


def read_fields(path, ranks):
    result = {}
    for solid in (False, True):
        support, pieces = set(), []
        entry = path.with_name(path.stem + ("_solid" if solid else "") + (".pvtu" if ranks > 1 else ".vtu"))
        paths = ([entry.parent / piece.attrib["Source"] for piece in ET.parse(entry).findall(".//Piece")]
                 if ranks > 1 else [entry])
        assert len(paths) == ranks
        for rank, piece in enumerate(paths):
            raw = piece.read_bytes()
            root = ET.fromstring(raw.split(b"<AppendedData", 1)[0] + b"</VTKFile>" if b"<AppendedData" in raw else raw)
            _, _, values = decode(piece)
            arrays = {a.attrib["Name"]: (int(a.attrib.get("NumberOfComponents", 1)), values[a.attrib["Name"]])
                      for a in root.findall(".//PointData/DataArray")}
            arrays["coordinates"] = (3, values["coordinates"])
            ids = list(map(int, arrays["mesh_node_id"][1]))
            support.update(ids[i] for i in values["connectivity"])
            pieces.append((ids, arrays))
        for rank, (ids, arrays) in enumerate(pieces):
            for i, node in enumerate(ids):
                if node not in support or int(arrays["owner"][1][i]) != rank:
                    continue
                for name, (width, values) in arrays.items():
                    if name not in ("mesh_node_id", "algebra_node_id", "sample_id", "owner"):
                        value = tuple(values[width * i:width * (i + 1)])
                        assert all(map(math.isfinite, value))
                        result[solid, node, name] = value
        assert {node for side, node, name in result if side == solid and name == "velocity"} == support
    return result


def difference(a, b, physical_only=False):
    assert a.keys() == b.keys()
    return max(abs(x - y) for key in a if not physical_only or key[2] in ("velocity", "displacement", "mesh_displacement")
               for x, y in zip(a[key], b[key]))


def verify_motion(text, data, rows, steps):
    histories = [dict(re.findall(r"(\w+)=([^\s]+)", line)) for line in text.splitlines() if line.startswith("fsi_step=")]
    assert len(histories) == steps
    assert max(abs(float(row["body_balance"])) for row in histories) < 2e-9
    assert max(abs(float(row["power_balance"])) for row in histories) < 2e-9
    assert float(histories[-1]["position"]) > 1e-7
    residuals = fields(text, "field_residual")
    assert len(residuals) == 4 * steps
    assert all(row["accepted"] == "1" and float(row["rms"]) <= float(row["limit"]) for row in residuals)
    jump = 0.
    for slave, donors in rows.items():
        assert (False, slave, "velocity") in data
        for fluid_name, solid_name in (("velocity", "velocity"), ("mesh_displacement", "displacement"), ("coordinates", "coordinates")):
            expected = [sum(weight * data[True, master, solid_name][c] for master, weight in donors) for c in range(3)]
            jump = max(jump, max(abs(x - y) for x, y in zip(expected, data[False, slave, fluid_name])))
    assert jump < 2e-10, jump
    return dict(trace_jump=jump, body_balance=max(abs(float(r["body_balance"])) for r in histories),
                power_balance=max(abs(float(r["power_balance"])) for r in histories),
                position=float(histories[-1]["position"]), velocity=float(histories[-1]["velocity"]))


def snapshot(directory):
    return {str(path.relative_to(directory)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in directory.rglob("*") if path.is_file()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--mpiexec", required=True)
    parser.add_argument("--work", required=True, type=Path)
    args = parser.parse_args()
    runner = Runner(args.work)
    executable = args.executable.resolve()
    case = generate(runner.work / "case", master=2)
    original = json.loads(case.read_text())
    results, reports, parts, maps = {}, {}, {}, {}
    for ranks in (1, 2):
        part = runner.work / f"partition-{ranks}"
        runner.run(f"prepare-{ranks}", [executable, "-case", case, "-prepare", part, "-parts", ranks])
        parts[ranks] = part
        maps[ranks] = projection(runner, part, ranks)
        output = runner.work / f"full-{ranks}.vtu"
        command = [args.mpiexec, "-n", ranks, executable, "-case", case, "-partition", part, "-output", output]
        execution = ["-fsi_residual_coo", "false"] if ranks == 1 else ["-fsi_coo", "-fsi_threads", "2", "-fsi_overlap"]
        text = runner.run(f"coupled-{ranks}", command + execution)
        results[ranks] = read_fields(output, ranks)
        reports[str(ranks)] = verify_motion(text, results[ranks], maps[ranks], 4)
        search = fields(text, "reference_projection")
        assert len(search) == 1 and (ranks == 1 or int(search[0]["remote_donors"]) > 0)
    assert maps[1] == maps[2]
    mpi_difference = difference(results[1], results[2])
    assert mpi_difference < 2e-9, mpi_difference
    prefix = [args.mpiexec, "-n", 2, executable, "-case", case, "-partition", parts[2]]
    checkpoint = runner.work / "checkpoint"
    runner.run("checkpoint-before-final", prefix + ["-checkpoint", checkpoint, "-stop_after", "2", "-output", runner.work / "partial.vtu"])
    accepted = snapshot(checkpoint)
    runner.run("reject-unconverged", prefix + ["-restart", checkpoint, "-checkpoint", checkpoint,
                                              "-snes_convergence_test", "skip", "-snes_max_it", "0",
                                              "-output", runner.work / "rejected.vtu"], "Field acceptance failed")
    assert snapshot(checkpoint) == accepted
    resumed = runner.work / "resumed.vtu"
    text = runner.run("restore", prefix + ["-restart", checkpoint, "-output", resumed])
    resumed_values = read_fields(resumed, 2)
    restore_difference = difference(results[2], resumed_values)
    assert restore_difference < 2e-9, restore_difference
    reports["restored"] = verify_motion(text, resumed_values, maps[2], 2)
    retry = copy.deepcopy(original)
    retry["time_control"] = dict(max_retries=12, minimum_dt=1e-8, reduction=.5)
    retry_case = case.parent / "retry.json"
    retry_case.write_text(json.dumps(retry))
    retried = runner.work / "retry.vtu"
    text = runner.run("retry-after-motion", [args.mpiexec, "-n", 2, executable, "-case", retry_case,
                      "-partition", parts[2], "-restart", checkpoint, "-snes_max_it", 2, "-stop_after", 3, "-output", retried])
    rejected_times = list(map(float, re.findall(r"step_retry=\d+ time=(\S+)", text)))
    assert rejected_times and all(t == .04 for t in rejected_times)
    accepted_dt, = map(float, re.findall(r"accepted_dt=(\S+)", text))
    assert 0 < accepted_dt < .02 and snapshot(checkpoint) == accepted
    replay = copy.deepcopy(original)
    replay["time_control"] = dict(step_sizes=[.02, .02, accepted_dt])
    replay_case = case.parent / "replay.json"
    replay_case.write_text(json.dumps(replay))
    replayed = runner.work / "replay.vtu"
    runner.run("replay-accepted-steps", [args.mpiexec, "-n", 2, executable, "-case", replay_case,
               "-partition", parts[2], "-stop_after", 3, "-output", replayed])
    recovery_error = difference(read_fields(retried, 2), read_fields(replayed, 2))
    assert recovery_error < 2e-9, recovery_error
    reports["retry"] = dict(rejections=len(rejected_times), accepted_dt=accepted_dt, max_difference=recovery_error)
    changed = copy.deepcopy(original)
    changed["fsi"]["domains"]["match_tolerance"] = 2e-10
    changed_path = case.parent / "changed-identity.yaml"
    changed_path.write_text(json.dumps(changed))
    runner.run("reject-trace-identity", [args.mpiexec, "-n", 2, executable, "-case", changed_path,
                                       "-partition", parts[2], "-restart", checkpoint, "-checkpoint", checkpoint],
               "Checkpoint mesh/partition/physics mismatch")
    assert snapshot(checkpoint) == accepted
    output = runner.work / "matrix-free.vtu"
    text = runner.run("exact-matrix-free-jv", prefix + ["-output", output, "-fsi_matrix_free", "-fsi_coo",
                      "-fsi_partial_assembly", "-fsi_matrix_free_simd", "-fsi_matrix_free_overlap",
                      "-verify_reference_projection_action", "-ksp_type", "fgmres", "-pc_type", "lu",
                      "-pc_factor_mat_solver_type", "mumps", "-ksp_rtol", "1e-12", "-ksp_atol", "1e-15"])
    action = fields(text, "reference_projection_action")
    action_fields = {"all", "velocity", "pressure", "mesh", "structure", "interface"}
    assert len(action) == 4 * len(action_fields)
    assert all(sum(row["field"] == field for row in action) == 4 for field in action_fields)
    assert all(float(row["norm"]) > 0 for row in action)
    assert max(float(row["assembled_relative"]) for row in action) < 1e-11
    assert max(float(row["central_relative"]) for row in action) < 5e-7
    reports["directional_action"] = {
        field: {key: max(float(row[key]) for row in action if row["field"] == field)
                for key in ("assembled_relative", "central_relative")} for field in sorted(action_fields)}
    matrix_free_values = read_fields(output, 2)
    matrix_free_difference = difference(results[2], matrix_free_values)
    assert matrix_free_difference < 2e-9, matrix_free_difference
    reports["matrix_free"] = verify_motion(text, matrix_free_values, maps[2], 4)
    refined = [results[1]]
    for level in (1, 2):
        cfg = copy.deepcopy(original)
        cfg["fsi"]["dt"] = .02 / 2 ** level
        cfg["fsi"]["steps"] = 4 * 2 ** level
        path = case.parent / f"time-level-{level}.yaml"
        path.write_text(json.dumps(cfg))
        output = runner.work / f"time-level-{level}.vtu"
        text = runner.run(f"time-refinement-{level}", [executable, "-case", path, "-partition", parts[1], "-output", output])
        values = read_fields(output, 1)
        reports[f"time_level_{level}"] = verify_motion(text, values, maps[1], cfg["fsi"]["steps"])
        refined.append(values)
    def temporal_norm(first, second):
        errors = [(x - y) ** 2 for key in first if key[2] in ("velocity", "displacement", "mesh_displacement")
                  for x, y in zip(first[key], second[key])]
        return math.sqrt(sum(errors) / len(errors))
    coarse, fine = temporal_norm(refined[0], refined[1]), temporal_norm(refined[1], refined[2])
    assert fine > 1e-10 and coarse / fine > 1.5, (coarse, fine)
    runner.save("passed", reports=reports, mpi_max_abs=mpi_difference, restart_max_abs=restore_difference,
                matrix_free_max_abs=matrix_free_difference,
                action=dict(assembled_relative=max(float(r["assembled_relative"]) for r in action),
                            central_relative=max(float(r["central_relative"]) for r in action)),
                time_refinement=dict(coarse_difference=coarse, fine_difference=fine, ratio=coarse / fine,
                                     order=math.log2(coarse / fine)))
    print("Moving nonmatching monolithic FSI, power, Jv, restart, MPI and BE refinement passed")


if __name__ == "__main__":
    main()

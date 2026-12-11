"""Moving nonmatching monolithic FSI: distributed H/H^T, ALE Jv, restart and BE refinement."""
import argparse
from collections import defaultdict
import copy
import hashlib
import json
import math
import re
import shutil
import xml.etree.ElementTree as ET
from pathlib import Path

from verification_workdir import parse_work_args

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
    rows, faces = {}, {2: [], 11: []}
    for rank in range(ranks):
        arrays = hdf_arrays(runner, part / f"rank_{rank}.h5", f"projection-{ranks}-{rank}")
        assert arrays["meta"][0] == 4 and arrays["reference_projection"] == [1]
        nodes = arrays["node_ids"]
        for i, tag in enumerate(arrays["face_tags"]):
            if tag in faces:
                faces[tag].append(tuple(nodes[j] for j in arrays["face_nodes"][3*i:3*i+3]))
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
    return rows, faces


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


def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])


def surface_balance(data, rows, faces):
    """Independently integrate affine pressure and shear on each deformed trace."""
    def integrate(solid, triangles):
        nodal = defaultdict(lambda: [0., 0., 0.])
        moment = [0., 0., 0.]
        area = 0.
        for ids in triangles:
            x = [data[solid, i, "coordinates"] for i in ids]
            normal = cross([b-a for a,b in zip(x[0], x[1])], [b-a for a,b in zip(x[0], x[2])])
            double_area = math.hypot(*normal)
            assert double_area > 0 and abs(normal[0]) > .9*double_area
            normal = [a*(1 if normal[0] > 0 else -1)/double_area for a in normal]
            area += .5 * double_area
            for q in range(3):
                shape = [2/3 if k == q else 1/6 for k in range(3)]
                p = [sum(w*pt[c] for w,pt in zip(shape,x)) for c in range(3)]
                pressure = 1. + .2*p[1] - .3*p[2]
                shear = (0., .4*p[2], -.15*p[1])
                force = [double_area/6*(pressure*normal[c]+shear[c]) for c in range(3)]
                torque = cross(p, force)
                for c in range(3):
                    moment[c] += torque[c]
                    for i, w in zip(ids, shape):
                        nodal[i][c] += w*force[c]
        return area, nodal, moment

    slave_area, slave_force, slave_moment = integrate(False, faces[2])
    master_area, master_force, master_moment = integrate(True, faces[11])
    assert len(slave_force) > len(master_force) and slave_area > .99
    transferred = {i: [0., 0., 0.] for i in master_force}
    for i, force in slave_force.items():
        for j, w in rows[i]:
            for c in range(3):
                transferred[j][c] += w*force[c]
    nodal_error = max(abs(f-g) for j in transferred for f,g in zip(transferred[j], master_force[j]))
    moment = [0., 0., 0.]
    for i, force in transferred.items():
        torque = cross(data[True, i, "coordinates"], force)
        for c in range(3):
            moment[c] += torque[c]
    torque_error = max(abs(a-b) for a,b in zip(moment, slave_moment))
    direct_error = max(abs(a-b) for a,b in zip(master_moment, slave_moment))
    power = [sum(sum(u*f for u,f in zip(data[side, i, "velocity"], force)) for i, force in total.items())
             for side,total in ((False, slave_force), (True, transferred))]
    error = max(nodal_error, torque_error, direct_error, abs(master_area-slave_area), abs(power[0]-power[1]))
    assert error < 2e-12 and max(map(abs, moment)) > .1, (error, moment)
    return dict(area=slave_area, nodal_dual_error=nodal_error, torque_error=torque_error,
                direct_torque_error=direct_error, virtual_power_error=abs(power[0]-power[1]))


def matrix_rank(matrix):
    """Small constraint matrix on the 12 analytical free-body rigid modes."""
    matrix = [row.copy() for row in matrix]
    pivot = 0
    for column in range(len(matrix[0])):
        if pivot == len(matrix):
            break
        j = max(range(pivot, len(matrix)), key=lambda i: abs(matrix[i][column]))
        if abs(matrix[j][column]) < 1e-10:
            continue
        matrix[pivot], matrix[j] = matrix[j], matrix[pivot]
        for i in range(pivot + 1, len(matrix)):
            w = matrix[i][column] / matrix[pivot][column]
            for k in range(column, len(matrix[0])):
                matrix[i][k] -= w*matrix[pivot][k]
        pivot += 1
    return pivot


def rigid_mode_check(data, rows):
    # Each nondegenerate, face-connected P1 elastic body has six free modes.
    # Compatibility must remove the six *relative* modes and preserve common motion.
    def basis(p):
        x, y, z = p
        return ([1, 0, 0, 0, z, -y], [0, 1, 0, -z, 0, x], [0, 0, 1, y, -x, 0])
    matrix, line, scalar = [], [], []
    for node, donors in rows.items():
        x = data[False, node, "coordinates"]
        u = data[False, node, "mesh_displacement"]
        p = [xi-ui for xi,ui in zip(x,u)]
        right = []
        for master, w in donors:
            pos, disp = data[True, master, "coordinates"], data[True, master, "displacement"]
            right.append((basis([xi-ui for xi,ui in zip(pos,disp)]), w))
        for component, rigid in enumerate(basis(p)):
            mapped = [sum(r[component][k]*w for r,w in right) for k in range(6)]
            assert max(abs(a-b) for a,b in zip(rigid,mapped)) < 2e-12
            eq = rigid + [-a for a in mapped]
            matrix.append(eq)
            if abs(p[1]) < 1e-12:
                line.append(eq)
        scalar.append([1., -sum(w for _,w in donors)])
    nullities = dict(elastic=12-matrix_rank(matrix), scalar=2-matrix_rank(scalar),
                     line_only_negative_control=12-matrix_rank(line))
    assert nullities == dict(elastic=6, scalar=1, line_only_negative_control=7), nullities
    return nullities


def matching_limit(runner, executable):
    from cases.fsi.generate_domains import generate as matching_mesh
    path = matching_mesh(runner.work / "matching", n=2)
    case = json.loads(path.read_text())
    results = []
    for method in ("matching", "reference_projection"):
        case["fsi"]["domains"]["interface"] = method
        variant = path.parent / (method + ".json")
        variant.write_text(json.dumps(case))
        output = runner.work / ("limit-" + method + ".vtu")
        runner.run("limit-" + method, [executable, "-case", variant, "-output", output])
        values = read_fields(output, 1)
        physical = {}
        for (solid, node, name), value in values.items():
            position = values[solid, node, "coordinates"]
            disp = values[solid, node, "displacement" if solid else "mesh_displacement"]
            material_position = tuple(round(x-u, 11) for x,u in zip(position,disp))
            key = solid, material_position, name
            assert key not in physical
            physical[key] = value
        results.append(physical)
    assert results[0].keys() == results[1].keys()
    delta = difference(*results)
    assert delta < 2e-9, delta
    return delta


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
    parser.add_argument("--checks", choices=("all", "state"), default="all",
                        help="State checks include restart, retries and Jv, excluding time refinement.")
    args = parse_work_args(parser)
    runner = Runner(args.work)
    executable = args.executable.resolve()
    case = generate(runner.work / "case", master=2)
    original = json.loads(case.read_text())
    results, reports, parts, maps = {}, {}, {}, {}
    for ranks in (1, 2):
        part = runner.work / f"partition-{ranks}"
        runner.run(f"prepare-{ranks}", [executable, "-case", case, "-prepare", part, "-parts", ranks])
        parts[ranks] = part
        maps[ranks], faces = projection(runner, part, ranks)
        output = runner.work / f"full-{ranks}.vtu"
        command = [args.mpiexec, "-n", ranks, executable, "-case", case, "-partition", part, "-output", output]
        execution = ["-fsi_residual_coo", "false"] if ranks == 1 else ["-fsi_coo", "-fsi_threads", "2", "-fsi_overlap"]
        text = runner.run(f"coupled-{ranks}", command + execution)
        results[ranks] = read_fields(output, ranks)
        reports[str(ranks)] = verify_motion(text, results[ranks], maps[ranks], 4)
        reports[str(ranks)]["deformed_surface"] = surface_balance(results[ranks], maps[ranks], faces)
        reports[str(ranks)]["free_nullities"] = rigid_mode_check(results[ranks], maps[ranks])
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
    # With a reduced P, the directional oracle still needs the complete
    # fluid/ALE tangent. Use just one accepted step for this additional case.
    reduced_output = runner.work / "reduced-matrix-free.vtu"
    text = runner.run("reduced-p-exact-jv", prefix + ["-stop_after", 1, "-output", reduced_output,
                      "-fsi_matrix_free", "-fsi_reduced_pc", "-verify_reference_projection_action",
                      "-ksp_type", "fgmres", "-pc_type", "lu", "-pc_factor_mat_solver_type", "mumps",
                      "-ksp_rtol", "1e-12", "-ksp_atol", "1e-15"])
    reduced_actions = fields(text, "reference_projection_action")
    assert {row["field"] for row in reduced_actions} == action_fields
    assert max(float(row["assembled_relative"]) for row in reduced_actions) < 1e-11
    assert max(float(row["central_relative"]) for row in reduced_actions) < 5e-7
    reports["reduced_p_directional_action"] = {
        key: max(float(row[key]) for row in reduced_actions) for key in ("assembled_relative", "central_relative")}
    if args.checks == "state":
        reports["matching_limit_max_abs"] = matching_limit(runner, executable)
        runner.save("passed", checks="state", reports=reports, mpi_max_abs=mpi_difference,
                    restart_max_abs=restore_difference, matrix_free_max_abs=matrix_free_difference)
        print("Moving nonmatching FSI state, power, exact Jv, reduced P, restart and MPI passed")
        return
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
    reports["matching_limit_max_abs"] = matching_limit(runner, executable)
    runner.save("passed", reports=reports, mpi_max_abs=mpi_difference, restart_max_abs=restore_difference,
                matrix_free_max_abs=matrix_free_difference,
                action=dict(assembled_relative=max(float(r["assembled_relative"]) for r in action),
                            central_relative=max(float(r["central_relative"]) for r in action)),
                time_refinement=dict(coarse_difference=coarse, fine_difference=fine, ratio=coarse / fine,
                                     order=math.log2(coarse / fine)))
    print("Moving nonmatching monolithic FSI, power, Jv, restart, MPI and BE refinement passed")


if __name__ == "__main__":
    main()

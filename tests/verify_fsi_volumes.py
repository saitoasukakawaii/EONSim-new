"""Native FSI volume and face integration, full solves and parallel action parity."""
import argparse
from collections import Counter
import copy
import csv
import importlib.util
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

from verify_fsi_inlet import Runner, check_rcr_history, error
from generate_mixed_tube import generate

VTK = {"Tet4": 10, "Hex8": 12, "Prism6": 13, "Pyramid5": 14}
DIRECT = ["-ksp_type", "preonly", "-pc_type", "lu", "-pc_factor_mat_solver_type", "mumps"]
ITERATIVE = ["-ksp_type", "fgmres", "-ksp_gmres_restart", 70, "-ksp_max_it", 400,
             "-ksp_rtol", "1e-10", "-ksp_atol", "1e-14", "-nonlinear_true_residual", "-solver_report"]
ACTION = [*ITERATIVE, "-pc_recipe", "physics", "-pc_plan_schur_approx", "nodal", "-fsi_matrix_free"]


def inventory(directory, label, ranks, geometry):
    for name, stem in (("fluid", label), ("solid", label+"_solid")):
        cells = Counter()
        for rank in range(ranks):
            suffix = f"_rank{rank}" if ranks > 1 else ""
            tree = ET.parse(directory/(stem+suffix+".vtu"))
            cells.update(map(int, tree.find('.//Cells/DataArray[@Name="types"]').text.split()))
        expected = {VTK[k]: v for k, v in geometry[name]["volumes"].items()}
        assert cells == expected, (name, cells, expected)


def compare(reference, fields):
    err = error(reference, fields)
    assert err < 2.e-9, err
    return err


def balances(rows, dt=.002):
    assert rows
    for row in rows:
        assert row["accepted_dt"] == dt and abs(row["time"]-row["step"]*dt) < 1.e-14
        assert abs(row["stage_mass_residual"]) < 1.e-10, row
        assert abs(row["endpoint_inlet_flow"]-row["target_endpoint_flow"]) < 1.e-10, row
        assert row["snes_iterations"] >= 1 and row["residual"] < 1.e-9
    assert abs(rows[-1]["evaluation_interface_power"]) > 1.e-12


def port_case(base):
    cfg = copy.deepcopy(base)
    f = cfg["fsi"]
    f.update(material="nhk_m94", mesh_elasticity_poisson=.3, backflow_stabilization=.2)
    d = f["domains"]
    d["wall_supports"] = [dict(tag=14, stiffness=40., damping=.5, normal_only=True)]
    d["rcr_outlet"] = dict(tag=2, proximal_resistance=3., distal_resistance=8., compliance=.025,
                           distal_pressure=.01, initial_capacitor_pressure=.03, moving_plane_axis=0)
    d["mesh_constraints"][1]["components"] = [0]
    d["solid_constraints"][1]["components"] = [0]
    return cfg


def quad_trace(run, fields, label, reference_area):
    """Integrate moving Q1 outlet directly from mesh connectivity and solution fields."""
    lines = (run.work/"fluid.msh").read_text().splitlines()
    offset = lines.index("$Elements")+2
    faces = [list(map(int, line.split())) for line in lines[offset:-1] if line.split()[3] == "2"]
    assert faces and all(f[1] == 3 for f in faces)
    area = flux = 0.
    for f in faces:
        nodes = f[5:]  # The joined mesh preserves the fluid Gmsh node tags.
        x = [fields[False, n, "coordinates"] for n in nodes]
        u = [fields[False, n, "velocity"][0] for n in nodes]
        # det of the projected bilinear face map is affine in r and s.
        for r in (.5-math.sqrt(1/12), .5+math.sqrt(1/12)):
            for s in (.5-math.sqrt(1/12), .5+math.sqrt(1/12)):
                q = ((1-r)*(1-s), r*(1-s), r*s, (1-r)*s)
                dr, ds = (s-1, 1-s, s, -s), (r-1, -r, r, 1-r)
                def derivative(w, k):
                    return sum(w[i]*x[i][k] for i in range(4))
                w = abs(derivative(dr, 1)*derivative(ds, 2)-derivative(dr, 2)*derivative(ds, 1))/4
                area += w
                flux += w*sum(a*b for a, b in zip(q, u))
    with (run.work/(label+"_pressure_faces.csv")).open() as source:
        last = list(csv.DictReader(source))[-1]
    assert abs(area-float(last["endpoint_area"])) < 2.e-10
    assert abs(flux-float(last["endpoint_outward_flow"])) < 2.e-10
    assert abs(area-reference_area) > 1.e-11, "RCR test did not move the outlet"


def piston(args, root, body):
    """One logical mixed mesh drives the fluid and its reflected solid."""
    directory = root/body
    run = Runner(args.executable, args.mpiexec, directory, timeout=90, singleton=True)
    # mixed.msh is a generated example, absent in a fresh checkout.
    mesh = directory/"mixed.msh"
    generator = Path(__file__).resolve().parents[1]/"cases/mechanics/generate.py"
    run.command([sys.executable, generator, "--kind", "hybrid", "--n", 4, "--output", mesh], "mesh")
    fsi = dict(body=body, dt=.02, steps=2, pressure=1., density=1., viscosity=1., output_interval=1)
    if body == "elastic":
        fsi.update(young=100., poisson=.3, solid_density=1., thickness=.25)
    else:
        fsi.update(mass=2., damping=.3, stiffness=5.)
    cfg = dict(mesh=str(mesh), fsi=fsi, solver=dict(relative_tolerance=1.e-10,
                                                   absolute_tolerance=1.e-12, maximum_iterations=20))
    reference = None
    for ranks, label in ((1, "aij"), (2, "coo")):
        extra = [] if ranks == 1 else ["-fsi_coo", "-fsi_threads", args.threads, "-fsi_overlap"]
        if body == "elastic":
            fields, rows, _ = run.solve(label, cfg, ranks, [*DIRECT, *extra])
        else:
            case = directory/(label+".json")
            case.write_text(json.dumps(dict(cfg, output=str(directory/(label+".vtu")))))
            part = directory/f"part-{ranks}"
            run.command([run.exe, "-case", case, "-prepare", part, "-parts", ranks], label+"-prepare")
            launch = [] if ranks == 1 else [run.mpi, "-n", ranks]
            log = run.command([*launch, run.exe, "-case", case, "-partition", part, *DIRECT, *extra], label)
            assert "status=success" in log
            with (directory/(label+".csv")).open() as source:
                rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(source)]
            fields = {(row["step"], k): [v] for row in rows for k, v in row.items()}
            # Plug flow with current fluid added mass. Solve the independent
            # backward-Euler quadratic with its cancellation-free positive root.
            x = v = 0.
            dt = fsi["dt"]
            for row in rows:
                b = (3.+x)/dt-v+.3+5.*dt
                c = 5.*x-1.-(3.+x)*v/dt
                velocity = -2.*c/(b+math.sqrt(b*b-4.*c))
                acceleration = (velocity-v)/dt
                x += dt*velocity
                v = velocity
                assert abs(row["endpoint_velocity"]-v) < 2.e-10
                assert abs(row["endpoint_position"]-x) < 2.e-10
                assert abs(row["evaluation_fluid_force"]-(1.-(1.+x)*acceleration)) < 2.e-10
        assert len(rows) == 2 and rows[-1]["endpoint_position"] > 0.
        for row in rows:
            assert all(map(math.isfinite, row.values()))
            assert abs(row["reference_interface_area"]-1.) < 1.e-12
            assert abs(row["evaluation_body_balance"]) < 2.e-9
        if reference is None:
            reference = fields
        else:
            print(f"piston={body} parity={compare(reference, fields):.6g}", flush=True)
        for stem in ([label, label+"_solid"] if body == "elastic" else [label]):
            cells = Counter()
            for rank in range(ranks):
                suffix = f"_rank{rank}" if ranks > 1 else ""
                tree = ET.parse(directory/(stem+suffix+".vtu"))
                def values(name):
                    return list(map(int, tree.find(f'.//Cells/DataArray[@Name="{name}"]').text.split()))
                xyz = list(map(float, tree.find(".//Points/DataArray").text.split()))
                if body == "rigid":
                    pressure = list(map(float, tree.find('.//PointData/DataArray[@Name="pressure"]').text.split()))
                    u = list(map(float, tree.find('.//PointData/DataArray[@Name="velocity"]').text.split()))
                    assert len(u) == len(xyz) == 3*len(pressure)
                    assert max(abs(p-1.+acceleration*xyz[3*i]) for i, p in enumerate(pressure)) < 2.e-9
                    assert max(abs(z-(v if i % 3 == 0 else 0.)) for i, z in enumerate(u)) < 2.e-9
                conn = values("connectivity")
                start = 0
                for kind, end in zip(values("types"), values("offsets"), strict=True):
                    cells[kind] += 1
                    idx = conn[start:end]
                    start = end
                    edges = (1, 2, 3) if kind in (10, 13) else (1, 3, 4)
                    a, b, c = [[xyz[3*idx[j]+i]-xyz[3*idx[0]+i] for i in range(3)] for j in edges]
                    det = sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))
                    assert det > 0., (body, stem, kind, det)
                assert start == len(conn)
            assert cells == {10: 48, 12: 31, 13: 48, 14: 6}, cells


def bent_case(args, root, kind):
    # Compare a serial AIJ run against a rigidly transformed two-rank COO
    # problem. Pressure is scalar. All three-component fields must rotate.
    from generate_bent_mixed_tube import generate as bend, read_exterior, exterior_integrals
    from verify_curved_fsi import frame_difference, reference_nodes, DIRECTION, ORIGIN

    results = []
    defects = []
    for ranks, direction, origin in ((1, (1., 0., 0.), (0., 0., 0.)), (2, DIRECTION, ORIGIN)):
        directory = root/("bent-"+kind)/str(ranks)
        cfg = json.loads(bend(directory, kind=kind, direction=direction, origin=origin).read_text())
        geo = json.loads((directory/"geometry.json").read_text())
        if kind == "mixed-trace":
            assert geo["interface_triangles"] > 0 and geo["interface_quads"] == geo["warped_quads"] > 0
        run = Runner(args.executable, args.mpiexec, directory, timeout=90,
                     interface_area=geo["interface_area"], singleton=True)
        options = ["-fsi_coo", "-fsi_threads", args.threads, "-fsi_overlap"] if ranks == 2 else []
        fields, rows, _ = run.solve("curved", cfg, ranks, [*DIRECT, *options])
        inventory(directory, "curved", ranks, geo)
        balances(rows)
        results.append(fields)

        # A surface-only volume and flux check uses the Gmsh connectivity
        # and published endpoint fields, with no solver quadrature output.
        _, _, points, faces = read_exterior(directory/"fluid.msh")

        def key(x):
            return tuple(round(v, 10) for v in x)

        target = {key(x): n for (solid, n), x in reference_nodes(fields).items() if not solid}
        ids = {i: target[key(p)] for i, p in points.items()}
        assert len(set(ids.values())) == len(target) == len(points)
        xyz = {i: fields[False, n, "coordinates"] for i, n in ids.items()}
        vel = {i: fields[False, n, "velocity"] for i, n in ids.items()}
        totals = exterior_integrals(xyz, faces, 3, vel)
        row = rows[-1]
        flow = totals["outward_flow"]
        defects.append(max(abs(totals["volume"]-row["endpoint_volume"]),
                           abs(totals["area"]-row["current_interface_area"]),
                           abs(-flow[1]-row["endpoint_inlet_flow"]),
                           abs(flow[2]-row["endpoint_outlet_flow"]),
                           abs(flow[3]-row["endpoint_wall_flux"])))
    assert max(defects) < 2.e-11, defects
    worst = max(frame_difference(*results, DIRECTION, ORIGIN).values())
    print(f"bent={kind} cells={geo['cells']} warped_quads={geo['warped_quads']} "
          f"frame={worst:.6g} surface={max(defects):.6g}", flush=True)


def exercise(args, root, kind):
    if kind == "arch":
        subprocess.run([sys.executable, Path(__file__).with_name("verify_fsi_arch.py"),
                        "--executable", args.executable, "--mpiexec", args.mpiexec,
                        "--work", root/"arch", "--m5"], check=True)
        return
    if kind.startswith("bent-"):
        return bent_case(args, root, kind.removeprefix("bent-"))
    if kind in ("rigid", "elastic"):
        return piston(args, root, kind)
    directory = root/kind
    cfg = json.loads(generate(directory, kind, wall=3 if kind == "hybrid" else 1, steps=2,
                              tet_wall=kind == "tet-prism").read_text())
    geo = json.loads((directory/"geometry.json").read_text())
    run = Runner(args.executable, args.mpiexec, directory, timeout=90,
                 interface_area=geo["interface_area"], singleton=True)
    if kind == "tet-prism":
        cfg["time"] = dict(scheme="bdf2")
        cfg["fsi"].update(mesh_diffusion_power=.6)
    if kind == "pyramid":
        cfg["time"] = dict(scheme="be")
        cfg["fsi"].update(stabilization_model="regular_tet", material="neo_hookean")
    if kind == "prism":
        cfg["fsi"].pop("stabilization_model")
    if kind == "hex":
        cfg = port_case(cfg)
    high = ["-fsi_mapped_high_order"] if kind == "mixed-trace" else []
    if kind == "mixed-trace":
        cfg["fsi"]["domains"]["wall_supports"] = [dict(tag=14, stiffness=25, damping=.2, normal_only=False)]
        cfg["fsi"].update(material="nhk_st91")
        assert geo["fluid"]["faces"]["3"] == 4*geo["sectors"]
    reference, rows, _ = run.solve("aij", cfg, 1, [*DIRECT, *high])
    inventory(directory, "aij", 1, geo)
    balances(rows)
    options = ["-fsi_coo", "-fsi_threads", args.threads, "-fsi_assembly_report", "-fsi_overlap",
               "-eon_fsi_accel", 5120, "-fsi_power_audit_step", -1]
    fields, parallel, log = run.solve("coo", cfg, 2, [*DIRECT, *options, *high])
    worst = compare(reference, fields)
    inventory(directory, "coo", 2, geo)
    balances(parallel)
    assert "coo=1" in log and f"threads_requested={args.threads}" in log
    if kind == "hex":
        check_rcr_history(run, "coo", cfg["fsi"]["domains"]["rcr_outlet"], parallel)
        quad_trace(run, fields, "coo", geo["fluid_volume"]/geo["length"])
    if kind in ("hex", "hybrid", "tet-prism"):
        plans = []
        for ranks in (1, 2):
            launch = [] if ranks == 1 else [run.mpi, "-n", ranks]
            output = run.command([*launch, run.exe, "-case", directory/"coo.json", "-inspect",
                                  "-partition", directory/f"part-{ranks}", *(["-fsi_coo"] if ranks == 2 else [])],
                                 f"inspect-{ranks}")
            plan = json.loads(next(line[13:] for line in output.splitlines() if line.startswith("problem_plan=")))
            assert plan["interface"] == "matching" and plan["stages_evaluated"] == 0
            assert plan["mesh"]["cells"] == geo["cells"] and plan["mesh"]["nodes"] == geo["nodes"]
            assert plan["time_scheme"] == cfg["time"]["scheme"]
            for field in plan["fields"]:
                region = "solid" if field["name"] == "structure" else "fluid"
                assert {k for k in VTK if k in field["basis"]} == set(geo[region]["volumes"])
            plans.append(plan)
        for name in ("fields", "constraints", "graph_entries", "boundary_facets"):
            assert plans[0][name] == plans[1][name], (name, plans)
    if kind in ("hex", "hybrid"):
        flags = ["-fsi_reduced_pc", "-fsi_partial_assembly", "-fsi_matrix_free_simd", "-fsi_assembly_report"] if kind == "hybrid" else []
        fields, _, log = run.solve("action", cfg, 2, [*ACTION, "-fsi_matrix_free_overlap", "-fsi_coo", *flags])
        assert re.search(r"\bmatrix_free_actions=[1-9]\d*", log)
        if flags:
            assert re.search(r"\bmapped_point_batches=[1-9]\d*", log)
        worst = max(worst, compare(reference, fields))
    if kind in ("tet-prism", "hybrid"):
        # The four-family transition has extra pressure vertices. Only the
        # straight extrusion has complete columns for geometric coarsening.
        levels = 2 if kind == "tet-prism" else 0
        presets = Path(__file__).resolve().parents[1]/"benchmarks/kernels/fsi_server"
        m5 = ["-options_file", presets/"34.opts", "-options_file", presets/"native-split.opts",
              *ITERATIVE, "-eon_pressure_low_order", 1.65, "-eon_pressure_gmg_levels", levels,
              "-eon_nest_block_spmv", "true", "-eon_fsi_accel", 5120]
        if kind == "hybrid":
            m5 += ["-eon_velocity_block_ilu", "true", "-eon_ale_components", "true",
                   "-eon_nest_borrow", "true", "-fsi_matnest_check", "true", "-eon_fsi_accel", 5147,
                   "-nonlinear_initial_jacobian_reuse", "false", "-eon_nest_compact", "true"]
        fields, steps, log = run.solve("m5_sparse", cfg, 2, m5)
        if kind == "hybrid":
            for tag in ("nest_borrow enabled=1", "velocity_block_ilu block_size=3", "ale_components rows="):
                assert tag in log, tag
            checks = re.findall(r"nest_validation update=(\d+) references=6 comparisons=22 ", log)
            # With startup reuse off, initial publications have no Newton
            # correction (nest_coo), but every publication must be validated.
            updates = re.findall(r"nest_update mode=5 update=(\d+) ", log)
            assembled = sum(map(int, re.findall(r"\bjacobian_assemblies=(\d+)", log)))
            assert assembled > 1 and checks == updates == [str(i+1) for i in range(assembled)]
            assert log.count("initial_jacobian_reuses=0") == len(steps)
            assert re.search(r"nest_refresh correction=1 .*factors=15 ", log)
            assert re.search(r"nest_acceleration lower=[1-9]\d* ", log)
            run.solve("m5_bad_overlap", cfg, 2, [*m5, "-fieldsplit_mesh_pc_asm_overlap", 2],
                      fail="-eon_ale_components requires -fieldsplit_mesh_pc_asm_overlap 1")
            paired = [*m5, "-eon_fsi_accel", 5131, "-eon_coupling_halo", "true"]
            paired_fields, paired_steps, paired_log = run.solve("m5_halo", cfg, 2, paired)
            assert "nest_coupling_halo enabled=1 pairs=2 products=4 verified=4" in paired_log
            assert "nest_traffic compact=1" in paired_log and "retained_index_bytes=0" in paired_log
            assert paired_log.count("references=6 comparisons=22 ") == len(checks)
            balances(paired_steps)
            worst = max(worst, compare(reference, paired_fields))
        assert "nest_pressure low_order=1.65 " in log and "nest_block_spmv " in log
        assert ("pressure_gmg levels=2 " in log) == bool(levels)
        balances(steps)
        worst = max(worst, compare(reference, fields))
    if kind == "hybrid":
        chk = directory/"restart"
        run.solve("first", cfg, 2, [*DIRECT, "-checkpoint", chk, "-stop_after", 1])
        fields, _, _ = run.solve("continue", cfg, 2, [*DIRECT, "-restart", chk])
        worst = max(worst, compare(reference, fields))
        run.solve("wrong-rule", cfg, 2, [*DIRECT, "-restart", chk, "-fsi_mapped_high_order"],
                  fail="Checkpoint mesh/partition/physics mismatch")
        # The short, highly transient first step needs a pressure solve.
        # PCD is a preconditioner for the stabilized Schur complement.
        pressure = "-fieldsplit_dynamics_fieldsplit_pressure_"
        pcd = [*ITERATIVE, "-pc_recipe", "hybrid", "-pc_plan_schur_approx", "pcd",
               "-pc_plan_pcd_velocity_mass", "-pc_plan_pcd_robin",
               pressure+"ksp_type", "fgmres", pressure+"ksp_rtol", ".01", pressure+"ksp_max_it", 12]
        fields, _, _ = run.solve("pcd", cfg, 2, pcd)
        worst = max(worst, compare(reference, fields))
    if kind == "prism":
        fields, _, _ = run.solve("fd", cfg, 1, [*DIRECT, "-fsi_fd_tangent"])
        worst = max(worst, compare(reference, fields))
    print(f"kind={kind} cells={geo['cells']} parity={worst:.6g}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--mpiexec", required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--kinds", nargs="+")
    args = parser.parse_args()
    if args.kinds is None:
        args.kinds = ["tet-prism", "hex", "hybrid", "prism", "pyramid", "mixed-trace", "elastic", "rigid",
                      "bent-tet-prism", "bent-mixed-trace"]
        # Only generating the scattered Tet4 core needs SciPy. A prebuilt
        # arch can also be checked separately with verify_fsi_arch.py --input.
        if importlib.util.find_spec("scipy"):
            args.kinds.append("arch")
        else:
            print("Optional unstructured arch generation skipped (SciPy unavailable)", flush=True)
    args.work.mkdir(exist_ok=True, parents=True)
    root = Path(tempfile.mkdtemp(dir=args.work.resolve()))
    failures = []
    for kind in args.kinds:
        try:
            exercise(args, root, kind)
        except Exception as exc:
            import traceback
            traceback.print_exc()
            failures.append(f"{kind} {str(exc)[:140]}")
    if failures:
        raise RuntimeError(f"Failed in {root} {failures}")
    if {"hex", "tet-prism"} <= set(args.kinds):
        # Same rim coordinates, incompatible Quad4 and split Tri3 traces.
        case = json.loads((root/"hex"/"case.json").read_text())
        case["fsi"]["domains"]["solid_mesh"] = str(root/"tet-prism"/"solid.msh")
        path = root/"hex"/"broken.json"
        path.write_text(json.dumps(case))
        runner = Runner(args.executable, args.mpiexec, root)
        runner.command([runner.exe, "-case", path, "-prepare", root/"bad", "-parts", 2],
                       "hanging-face", fail="Nonconforming FSI interface face")


if __name__ == "__main__":
    main()

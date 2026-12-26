"""Check the native coupled solver against closed-form solutions on 1 and 2 ranks."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

from verification_workdir import parse_work_args

CASES = Path(__file__).resolve().parents[1] / "cases" / "heat_mass3d"
MESH = CASES.parent / "scalar3d" / "hex_prism.msh"
FIELDS = ("temperature", "concentration")
TOL = 2e-9


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def patch(x, y, z):
    return 4 + x + 2*y - z, 3 + 0.5*x - y + z


def closed(x, y, z):
    # Eliminating T through T + 2C = 11 gives C' = -3(C - 13/6).
    concentration = 13/6 + (11/6)*(1 + 3*0.125)**-4
    return 11 - 2*concentration, concentration


def dimensional(x, y, z):
    # Uniform state on a closed domain. Solve the BE recurrence analytically
    # after eliminating temperature with the conserved energy.
    q = 200000/4180000
    slope = 0.0025
    equilibrium = (0.5 + slope*(300 + 4*q))/(1 + q*slope)
    c = equilibrium + (4 - equilibrium)/(1 + 0.125*2*(1 + q*slope))**4
    return 300 + q*(4 - c), c


def reaction(reference, t, c):
    if reference is dimensional:
        return 2*(c - 0.5 - 0.0025*t)
    if reference is closed:
        return 2*(c - 0.5 - 0.25*t)
    return 0.5*(c - 1 - 0.25*t)


def check_diagnostics(text, reference, steps):
    lines = [s for s in text.splitlines() if s.startswith("heat_mass3d ")]
    require(lines, "no native heat_mass3d diagnostics")
    metrics = dict(token.split("=", 1) for token in lines[-1].split() if "=" in token)
    # Integrals of affine fields on this box equal twice their midpoint values.
    t, c = reference(1, 0.5, 0.5)
    expected = dict(volume=2, temperature_integral=2*t, concentration_integral=2*c)
    if steps:
        expected.update(steps=steps, time=0.125*steps, operator_reuses=steps-1)
    expected.update(reaction_integral=2*reaction(reference, t, c))
    for name, target in expected.items():
        actual = float(metrics[name])
        require(abs(actual - target) <= 5*TOL, f"{name}: {actual} vs {target}")
    norm = float(metrics["rhs_norm"])
    rtol = 1.e-13 if reference is dimensional else 1.e-12
    require(math.isfinite(norm) and 0 <= float(metrics["true_residual"]) <= max(1.e-13, rtol*norm),
            "invalid final physical residual")
    if reference is not dimensional:
        require(float(metrics["true_residual"]) < TOL, "large residual in analytic case")


def read_fields(output, ranks, reference):
    # Use original 64-bit Gmsh IDs, never partition-dependent algebra IDs.
    lines = MESH.read_text().splitlines()
    points = {}
    for row in lines[lines.index("$Nodes")+2:lines.index("$EndNodes")]:
        key, *xyz = row.split()
        points[int(key)] = tuple(map(float, xyz))
    files = [output]
    if ranks > 1:
        files = [output.parent / p.attrib["Source"]
                 for p in ET.parse(output.with_suffix(".pvtu")).findall(".//Piece")]
    require(len(files) == ranks, f"wrong number of VTU pieces for {output}")
    data = {}
    for path in files:
        grid = ET.parse(path)
        arrays = {a.attrib["Name"]: a.text.split() for a in grid.findall(".//PointData/DataArray")}
        xyz = list(map(float, grid.find(".//Points/DataArray").text.split()))
        ids = list(map(int, arrays["sample_id"]))
        require(len(xyz) == 3*len(ids) and all(len(arrays[f]) == len(ids) for f in FIELDS),
                f"inconsistent field sizes in {path}")
        for i, key in enumerate(ids):
            require(tuple(xyz[3*i:3*i+3]) == points[key], f"incorrect coordinates for {key}")
            values = tuple(float(arrays[f][i]) for f in FIELDS)
            require(all(math.isfinite(v) for v in values), f"nonfinite field at {key}")
            rate = float(arrays["reaction_rate"][i])
            require(abs(rate - reaction(reference, *values)) < TOL, f"incorrect reaction rate at {key}")
            if key in data:
                require(data[key] == values, f"inconsistent ghost values at {key}")
            data[key] = values
    require(data.keys() == points.keys(), f"missing samples in {output}")
    for j, name in enumerate(FIELDS):
        error = max(abs(data[k][j] - reference(*x)[j]) for k, x in points.items())
        print(f"{output.stem} {name} maximum nodal error {error:.3g}", flush=True)
        require(error <= TOL, f"{output} {name} maximum nodal error {error}")
    if reference is closed:
        drift = max(abs(temperature + 2*concentration - 11) for temperature, concentration in data.values())
        require(drift <= TOL, f"closed-system invariant drift {drift}")
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--mpiexec", required=True)
    args = parse_work_args(parser)
    work = args.work.resolve()
    require(not work.exists() or not any(work.iterdir()), "use a fresh verification directory")
    work.mkdir(parents=True, exist_ok=True)
    exe = args.executable.resolve()
    env = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT="1", OMPI_ALLOW_RUN_AS_ROOT_CONFIRM="1",
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")

    def run(name, argv, error=None):
        result = subprocess.run(list(map(str, argv)), text=True, env=env, timeout=60,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        log = work / (name + ".log")
        log.write_text(result.stdout)
        if error is None:
            require(result.returncode == 0, f"{name} failed, see {log}")
        else:
            require(result.returncode != 0 and error in result.stdout, f"expected {error}, see {log}")
        return result.stdout

    # The exact patch should remain stationary when the second step reuses
    # the operator. Nonzero Dirichlet data exercise the cached boundary lift.
    steady = CASES / "steady_patch.yaml"
    stationary = work / "stationary.yaml"
    stationary.write_text(steady.read_text().replace("  mode: steady", """  mode: transient
  dt: 0.125
  steps: 2
  initial_temperature: {polynomial: [4, 1, 2, -1, 0, 0, 0, 0, 0, 0]}
  initial_concentration: {polynomial: [3, 0.5, -1, 1, 0, 0, 0, 0, 0, 0]}"""))
    parts = work / "parts"
    run("partition", [exe, "-case", steady, "-prepare", parts, "-parts", 2])
    parallel = [args.mpiexec, "-n", 2, exe, "-partition", parts]
    for case, reference, constraints, steps in ((steady, patch, 30, 0), (stationary, patch, 30, 2),
                                                 (CASES / "closed_reaction.yaml", closed, 0, 4),
                                                 (CASES / "dimensional_reaction.yaml", dimensional, 0, 4)):
        name = case.stem
        target = work / (name + "-inspect.vtu")
        text = run(name + "-inspect", parallel + ["-case", case, "-inspect", "-output", target])
        plans = [json.loads(s.split("=", 1)[1]) for s in text.splitlines() if s.startswith("problem_plan=")]
        require(len(plans) == 1 and plans[0]["model"] == "heat_mass3d", "missing native heat_mass3d plan")
        plan = plans[0]
        require({f["name"]: f["dofs"] for f in plan["fields"]} == {f: 45 for f in FIELDS}
                and plan["constraints"] == constraints, "incorrect coupled field layout or constraints")
        require(plan["time_scheme"] == ("backward_euler" if steps else "steady"),
                "unexpected inspected time scheme")
        require(not target.exists() and not target.with_suffix(".pvtu").exists(), "inspect wrote a solution")
        results = []
        for ranks, command in ((1, [exe]), (2, parallel)):
            label = f"{name}-mpi{ranks}"
            output = work / (label + ".vtu")
            options = ["-mesh", MESH] if case == stationary and ranks == 1 else []
            text = run(label, command + ["-case", case, "-output", output, "-log_format", "kv"] + options)
            check_diagnostics(text, reference, steps)
            results.append(read_fields(output, ranks, reference))
        serial, distributed = results
        diff = max(abs(serial[k][j] - distributed[k][j]) for k in serial for j in range(2))
        require(diff <= TOL, f"{name} rank-dependent fields {diff}")
        print(f"{name} passed, maximum MPI discrepancy {diff:.3g}", flush=True)

    # The same coupled matrix can use the native PETSc field index sets.
    output = work / "fieldsplit.vtu"
    text = run("fieldsplit", parallel + ["-case", CASES / "dimensional_reaction.yaml", "-output", output,
               "-log_format", "kv", "-pc_type", "fieldsplit", "-pc_fieldsplit_type", "multiplicative",
               "-fieldsplit_temperature_pc_type", "jacobi", "-fieldsplit_concentration_pc_type", "jacobi",
               "-fieldsplit_temperature_ksp_type", "preonly", "-fieldsplit_concentration_ksp_type", "preonly"])
    require("pc=fieldsplit" in text and "Option left:" not in text, "unexpected PC or unused field options")
    check_diagnostics(text, dimensional, 4)
    read_fields(output, 2, dimensional)

    source = (CASES / "closed_reaction.yaml").read_text()
    transient = source[source.index("  mode:"):source.index("  heat_capacity:")]
    for label, old, new, diagnostic in (
            ("capacity", "heat_capacity: 2", "heat_capacity: -2", "heat_mass3d.heat_capacity"),
            ("step", "dt: 0.125", "dt: 0", "heat_mass3d.dt"),
            ("unanchored", transient, "  mode: steady\n", "Steady heat_mass3d requires")):
        require(source.count(old) == 1, f"invalid test fixture for {label}")
        bad = work / (label + ".yaml")
        bad.write_text(source.replace(old, new))
        target = work / (label + ".vtu")
        run(label, [exe, "-case", bad, "-mesh", MESH, "-output", target], diagnostic)
        require(not target.exists(), "rejected input published fields")

    # Only the owner(s) at x_min intersecting z_min can detect this mismatch.
    conflict = work / "corner.yaml"
    source = steady.read_text()
    conflict.write_text(source.replace("region: z_min, type: dirichlet, value: {polynomial: [3,",
                                       "region: z_min, type: dirichlet, value: {polynomial: [4,"))
    target = work / "corner.vtu"
    run("corner", parallel + ["-case", conflict, "-output", target], "Conflicting")
    require(not target.with_suffix(".pvtu").exists(), "rejected MPI case published fields")


if __name__ == "__main__":
    main()

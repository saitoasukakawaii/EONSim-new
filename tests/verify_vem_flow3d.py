"""Regression for the built-in MPI VEM flow examples."""
import argparse
import csv
import math
from pathlib import Path
import subprocess
import tempfile

ROTATIONAL = ("vortex", "ale-rotation", "membrane-balanced", "vessel")
VESSELS = ("vessel", "quadratic-vessel", "quadratic-rcr")
MEMBRANES = ("membrane", "membrane-balanced")


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def near(a, b, tol, label):
    require(abs(a-b) <= tol, f"{label}: {a:.16g} != {b:.16g} (tolerance {tol:g})")


def shear_power(s, dt):
    # H grows at rate 0.4. In this formulation the old velocity enters the
    # mass difference, so the grid defect is known and intentionally nonzero.
    rho, b, h = 1.25, .3, 1+.4*s["time"]
    old = h-.4*dt
    exact = {
        "kinetic_energy": .5*rho*h*(h*h/3+b*b),
        "viscous_dissipation": .15*h,
        "be_dissipation": rho*.16*dt*h/6,
        "mesh_power": -rho*.4*h*h/3,
        "boundary_power": .5*rho*b*h*h,
        "mesh_boundary_power": rho*.2*(h*h+b*b),
        "mass_change_power": rho*.2*(old*old/3+b*b),
        "grid_power_defect": rho*.4*(h*h-old*old)/6,
        "body_power": 2*h**3/3+b*h,
    }
    for key, value in exact.items():
        near(s[key], value, 1e-8, f"moving shear {key}")


def history(case, stdout, intervals=()):
    steps, controls = [], []
    for line in stdout.splitlines():
        if not line.startswith(("time=", "control=")):
            continue
        data = {k: float(v) for k, v in (field.split("=") for field in line.split())}
        require(all(math.isfinite(v) for v in data.values()), "nonfinite diagnostic")
        if "time" in data:
            steps.append(data)
            controls.append([])
        else:
            require(controls and data["control"] == len(controls[-1]), "control ordering")
            controls[-1].append(data)
    steady = case in ("shear", "centroid", "gradient", "quadratic", "quadratic-ns")
    dt = 0 if steady else (.025 if case == "vortex" else .05)
    if case in VESSELS:
        dt = .04
    require(len(steps) == (len(intervals) or (1 if steady else 2)), "incomplete or duplicated history")
    nwall = 48 if case in VESSELS else (4 if case in MEMBRANES else 0)
    previous = [0.]*nwall
    for i, (step, wall) in enumerate(zip(steps, controls)):
        ratio = 0.
        if intervals:
            dt = intervals[i]
            ratio = dt/intervals[i-1] if i else 0.
            require(step["bdf2"] == int(i > 0) and step["step_size"] == dt, "BDF2 startup")
            near(step["time"], math.fsum(intervals[:i+1]), 1e-14, "variable time")
        else:
            near(step["time"], dt*(i+1), 1e-14, "time")
        for key, limit in (("residual", 1e-9), ("divergence_l2", 1e-9),
                           ("gcl", 1e-10), ("power_defect", 1e-11)):
            require(0 <= step[key] <= limit, f"step {i}: {key}={step[key]}")
        height = 1+.4*step["time"] if case == "ale-rotation" else 1.
        if case in VESSELS:
            require(step["volume"] > 6*math.sqrt(2), "lumen did not expand")
            near(step["grid_power_defect"], 0., 1e-10, "tube mesh work")
            near(step["wall_load_power"], 0., 1e-12, "imposed wall power")
            require(step["wall_energy"] > step["wall_strain_energy"] > 1e-10, "inactive vessel")
            require(step["prescribed_power"] > 0., "missing end-section work")
        else:
            near(step["volume"], height, 1e-9, "total volume")
        if case in ("quadratic", "quadratic-ns") + VESSELS:
            require(step["actions"] > step["krylov"] > 0, "missing matrix-free evaluations")
        if case == "quadratic-rcr":
            flow, pressure, cap = (step[k] for k in ("outlet_flow", "outlet_pressure", "capacitor_pressure"))
            prev = steps[i-1]["capacitor_pressure"] if i else 0.
            older = steps[i-2]["capacitor_pressure"] if i >= 2 else 0.
            rate = ((1+2*ratio)*cap-(1+ratio)**2*prev+ratio**2*older)/((1+ratio)*dt)
            near(.2*rate+cap/1.4, flow, 1e-10, "RCR history")
            near(.35*flow+cap, pressure, 1e-9, "RCR pressure")
            near(.1*cap*cap, step["outlet_energy"], 1e-12, "RCR stored energy")
            near(step["outlet_loss"], .35*flow*flow+cap*cap/1.4, 1e-12, "RCR losses")
            near(step["outlet_power"], pressure*flow, 1e-12, "RCR power")
            near(step["outlet_power"], step["outlet_energy_rate"] + step["outlet_loss"]
                 + step["outlet_time_remainder"], 1e-10, "RCR power decomposition")
            require(0 <= step["outlet_residual"] < 1e-9 and step["backflow_power"] >= 0,
                    "outlet residual or reverse-flow power")
        near(step["energy_residual"], 0., 1e-8, "algebraic energy residual")
        near(step["grid_power_defect"], step["mesh_power"]+step["mesh_boundary_power"]
             -step["mass_change_power"], 1e-12, "grid power decomposition")
        if case in ROTATIONAL:
            near(step["rotation_power"], 0., 1e-12, "work of the curl cross product")
            near(step["convective_power"], step["mesh_power"]+step["boundary_power"],
                 1e-12, "rotational transport power")
        if case == "quadratic-ns":
            require(step["newton"] >= 2, "missing nonlinear iterations")
            near(step["convective_power"], -11/120, 1e-8, "quadratic advection")
            near(step["body_power"], 13/12-11/120, 1e-8, "cubic body force work")
        if case == "ale-rotation":
            shear_power(step, dt)
        require(len(wall) == nwall, "wrong number of controls")
        if wall:
            for j, c in enumerate(wall):
                older = controls[i-2][j]["displacement"] if i >= 2 else 0.
                slope = (1+2*ratio)*c["displacement"] - (1+ratio)**2*previous[j] + ratio**2*older
                near(slope, (1+ratio)*dt*c["velocity"], 1e-11, "wall time update")
                previous[j] = c["displacement"]
            for key in ("displacement", "velocity", "fluid_on_wall"):
                require(max(abs(c[key]) for c in wall) > 1e-6, f"missing {key}")
            power = sum(c["fluid_on_wall"]*c["velocity"] for c in wall)
            require(abs(power) > 1e-6, "trivial interface power")
            if case in VESSELS:
                for c in wall[24:]:
                    near(c["fluid_on_wall"], 0., 1e-12, "fluid load on exterior controls")
                for j in (0, 2, 24):
                    require(abs(wall[j]["displacement"]) > 1e-6, "missing 3D solid response")
            if case == "membrane-balanced":
                near(step["grid_power_defect"], 0., 1e-10, "closed cavity grid leakage")
                near(step["mesh_boundary_power"], step["boundary_power"], 1e-10, "no-slip power")
                require(abs(step["boundary_power"]) > 1e-9, "trivial moving boundary flux")
                load = sum(f*c["velocity"] for f, c in zip((1., -.5, .25, -.25), wall))
                near(step["wall_load_power"], load, 1e-12, "wall load work")
                fluid = (step["kinetic_energy"]-(steps[i-1]["kinetic_energy"] if i else 0.))/dt
                solid = (step["wall_energy"]-(steps[i-1]["wall_energy"] if i else 0.))/dt
                fluid += step["viscous_dissipation"]+step["be_dissipation"]
                solid += step["wall_be_dissipation"]
                near(fluid, -power, 1e-8, "closed cavity fluid energy")
                near(fluid+solid, load, 1e-8, "closed cavity total energy")
    if case == "vortex":
        require(steps[0]["kinetic_energy"] > steps[1]["kinetic_energy"] > 0, "vortex decay")
        loss = (steps[0]["kinetic_energy"]-steps[1]["kinetic_energy"])/dt
        near(loss, steps[1]["viscous_dissipation"]+steps[1]["be_dissipation"], 1e-9,
             "vortex energy balance")
        for step in steps:
            near(step["convective_power"], 0, 1e-12, "spurious rotational work")
    if case == "gradient":
        near(steps[0]["kinetic_energy"], 0, 1e-16, "gradient-induced flow")
    if case == "centroid":
        require(steps[0]["kinetic_energy"] > 1e-10, "missing centroid load control")
    if case == "quadratic-rcr":
        require(any(s["outlet_flow"] < 0 and s["backflow_power"] > 0 for s in steps),
                "expected signed reverse flow in compliant startup")
    return steps, controls


def wall_height(x, y, wall):
    # Interior quadratic B-splines for the two half spans. The denominator
    # also includes the fixed controls, whose weights are one.
    def basis(t):
        a = min(t, 1-t)
        values = (4*a-6*a*a, 2*a*a)
        return values if t <= .5 else values[::-1]
    f = [a*b for b in basis(y) for a in basis(x)]
    return 1.125*sum(w*c["displacement"] for w, c in zip(f, wall))/(1+.125*sum(f))


def widths(cell):
    return [(1 + c*(1-(2*j+1)/3))/3 for c, j in
            zip((-.52, .32, -.16), (cell % 3, cell//3 % 3, cell//9))]


def expected_volume(case, cell, wall, time):
    if case in ("gradient", "centroid"):
        return math.prod(widths(cell))
    if case == "ale-rotation":
        return (1+.4*time)/27
    # On a face with its fan center at the corner mean, the integral of
    # the piecewise-linear normal displacement is area times the corner mean.
    i, j, k = (cell % 3)/3, (cell//3 % 3)/3, (cell//9)/3
    offsets = (0., 1/3)
    if case in MEMBRANES:
        dz = sum(wall_height(i+a, j+b, wall) for a in offsets for b in offsets)/4
        return (1+dz)/27  # linear extension in z
    if case in ("ale", "quadratic-ale"):
        sine = lambda x: math.sin(math.pi*x)
        dx = .025*sine(2*time)*(sine(i+1/3)-sine(i))
        return 1/27 + dx*sum(sine(j+a)*sine(k+b) for a in offsets for b in offsets)/36
    return 1/27


def fields(case, prefix, ranks, step, wall):
    cells = {}
    for rank in range(ranks):
        with Path(f"{prefix}.rank{rank}.csv").open(newline="") as stream:
            for row in csv.DictReader(stream):
                key = int(row.pop("cell_id"))
                require(key not in cells, f"duplicate cell {key}")
                c = {k: float(v) for k, v in row.items()}
                require(all(math.isfinite(v) for v in c.values()), f"nonfinite cell {key}")
                require(c["volume"] > 0, f"inverted cell {key}")
                if case not in VESSELS:
                    near(c["volume"], expected_volume(case, key, wall, step["time"]), 1e-11, f"cell {key} volume")
                near(c["divergence"], 0, 1e-8, f"cell {key} divergence")
                columns = {"bernoulli_pressure", "static_pressure"} if case in ROTATIONAL else {"pressure"}
                require({k for k in c if "pressure" in k} == columns, "pressure columns")
                if case == "ale-rotation":
                    x, y, z = c["x"], c["y"], c["z"]
                    h, rho, b = 1+.4*step["time"], 1.25, .3
                    # Exact P0 means for spacings dy=H/3 and dz=1/3.
                    p = 2*x*y+z**3+z/36-h/2-.25-rho*b*(x-.5)
                    pb = p+.5*rho*(y*y+h*h/108-h*h/3)
                    near(c["static_pressure"], p, 1e-8, f"cell {key} static pressure")
                    near(c["bernoulli_pressure"], pb, 1e-8, f"cell {key} Bernoulli pressure")
                    for axis, component in zip("xyz", (y, b, 0.)):
                        near(c["mean_u"+axis], component, 1e-9, f"cell {key} shear u{axis}")
                if case in ("quadratic", "quadratic-ns"):
                    x, y, z, h = c["x"], c["y"], c["z"], c["h"]
                    near(c["pressure"], 1.2*(x-.5)-.7*(y-.5)+2.3*(z-.5), 1e-8, "P1 mean")
                    for axis, value in zip("XYZ", (1.2, -.7, 2.3)):
                        near(c["p_"+axis], h*value, 1e-8, "scaled pressure slope")
                    exact = ((x*x, 2*x*h, 0, 0, h*h, 0, 0, 0, 0, 0),
                             (-2*x*y+z*z, -2*y*h, -2*x*h, 2*z*h, 0, -2*h*h, 0, 0, 0, h*h),
                             (y*y, 0, 2*y*h, 0, 0, 0, 0, h*h, 0, 0))
                    for axis, expected in zip("xyz", exact):
                        for mode, value in zip("1 X Y Z XX XY XZ YY YZ ZZ".split(), expected):
                            near(c["u"+axis+"_"+mode], value, 1e-9, "P2 coefficient")
                        near(c["mean_u"+axis], expected[0]+1/108, 1e-9, "quadratic mean")
                if case in ("quadratic-vessel", "quadratic-rcr", "quadratic-ale"):
                    require(c["h"] > 0 and len(c) == 43, "missing transient P2/P1 coefficients")
                if case == "gradient":
                    x, y, z = c["x"], c["y"], c["z"]
                    dx, _, dz = widths(key)
                    p = x**3+x*dx**2/4+2*x*y-z*z-dz**2/12-5/12
                    near(c["pressure"], p, 1e-8, f"cell {key} mean pressure")
                    for axis in "xyz":
                        near(c["mean_u"+axis], 0, 1e-9, f"cell {key} spurious velocity")
                if case in ("shear", "ale", "quadratic-ale"):
                    velocity = (c["y"], 0., 0.) if case == "shear" else (.25, -.1, .2)
                    for axis, component in zip("xyz", velocity):
                        near(c["mean_u"+axis], component, 1e-9, f"cell {key} u{axis}")
                    near(c["pressure"], 0., 1e-8, f"cell {key} pressure")
                cells[key] = c
    require(set(cells) == set(range(16 if case in VESSELS else 27)), "missing or unexpected global cells")
    near(math.fsum(c["volume"] for c in cells.values()), step["volume"], 1e-12, "CSV volume")
    div = math.sqrt(math.fsum(c["volume"]*c["divergence"]**2 for c in cells.values()))
    near(div, step["divergence_l2"], 1e-14, "CSV divergence")
    if case in ("quadratic-vessel", "quadratic-rcr"):
        require(max(abs(c["p_Z"]) for c in cells.values()) > 1e-6, "no pressure recovery")
    if case in MEMBRANES:
        require(max(abs(c["mean_uz"]) for c in cells.values()) > 1e-6, "fluid at rest")
    if case in ("membrane-balanced", "vessel"):
        kinetic = math.fsum(c["volume"]*(c["bernoulli_pressure"]-c["static_pressure"])
                            for c in cells.values())
        near(kinetic, step["kinetic_energy"], 1e-11, "physical pressure reference on the membrane")
    if case in ("ale-rotation", "vortex"):
        for key in ("static_pressure", "bernoulli_pressure"):
            near(math.fsum(c["volume"]*c[key] for c in cells.values()), 0., 1e-11, f"{key} gauge")
    return cells


def run(args, case, ranks, split=False, intervals=()):
    with tempfile.TemporaryDirectory() as temp:
        prefix = Path(temp)/case
        command = [args.mpiexec, args.numproc_flag, str(ranks), args.executable, case, prefix]
        if intervals:
            command.extend(["--bdf2", "--step-sizes="+",".join(map(str, intervals))])
        if case == "quadratic-rcr":
            command.extend(["--rcr=.35,1.4,.2,0,0", "--backflow=.5"])
        if case in VESSELS:
            if split:
                command.append("--petsc-schur-gmres" if intervals else "--petsc-fieldsplit")
            else:
                command.append("--matrix-free")
        proc = subprocess.run(command, text=True, stdout=subprocess.PIPE, timeout=90)
        require(proc.returncode == 0, f"{case} on {ranks} ranks failed: {proc.stdout}")
        steps, controls = history(case, proc.stdout, intervals)
        if intervals and split and case in VESSELS:
            counts = [int(line.split("=")[1]) for line in proc.stdout.splitlines()
                      if line.startswith("pressure_iterations=")]
            require(len(counts) == 1 and counts[0] > 0, "missing Schur inner iteration count")
            print(f"  pressure_iterations={counts[0]}")
        cells = fields(case, prefix, ranks, steps[-1], controls[-1])
        # Compare physical fields by global cell and control ID. Iteration
        # counts may change with reduction order and rank decomposition.
        values = {(i, k): v for i, c in cells.items() for k, v in c.items()}
        values.update({(t, j, k): v for t, wall in enumerate(controls)
                       for j, c in enumerate(wall) for k, v in c.items()})
        values.update({("step", t, k): v for t, s in enumerate(steps)
                       for k, v in s.items() if k not in ("newton", "krylov", "actions")})
        diagnostics = " ".join(f"{k}={max(abs(s[k]) for s in steps):.3g}"
                               for k in ("residual", "divergence_l2", "gcl", "power_defect",
                                         "grid_power_defect", "energy_residual"))
        counts = sum(int(s["krylov"]) for s in steps)
        print(f"{case} ranks={ranks} split={split} bdf2={bool(intervals)} Krylov={counts} {diagnostics}")
        return values


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--mpiexec", required=True)
    parser.add_argument("--numproc-flag", default="-n")
    parser.add_argument("--ranks", nargs="+", type=int, default=[1, 2, 4])
    parser.add_argument("--check-fieldsplit", action="store_true")
    args = parser.parse_args()
    args.executable = args.executable.resolve(strict=True)
    if min(args.ranks) < 1:
        parser.error("ranks must be positive")
    for case in ("shear", "ale", "membrane", "centroid", "gradient", "vortex",
                 "ale-rotation", "membrane-balanced", "quadratic", "quadratic-ns", "vessel",
                 "quadratic-ale", "quadratic-vessel"):
        baseline = run(args, case, args.ranks[0])
        if args.check_fieldsplit and case == "quadratic-vessel":
            petsc = run(args, case, 2, split=True)
            require(petsc.keys() == baseline.keys(), "PETSc result shape mismatch")
            error = max(abs(petsc[k]-v) for k, v in baseline.items())
            near(error, 0., 1e-8, "PETSc versus native P2 vessel fields")
            print(f"  max FieldSplit difference={error:.3g}")
        for ranks in args.ranks[1:]:
            actual = run(args, case, ranks)
            require(actual.keys() == baseline.keys(), "MPI result shape mismatch")
            diff = {k: abs(v-baseline[k]) for k, v in actual.items()}
            key = max(diff, key=diff.get)
            near(actual[key], baseline[key], 1e-9, f"{case} MPI field {key}")
            print(f"  max MPI difference={diff[key]:.3g}")

    intervals = (.04, .032, .048)
    for case in ("quadratic-ale", "quadratic-vessel", "quadratic-rcr"):
        native = run(args, case, args.ranks[0], intervals=intervals)
        if case == "quadratic-rcr":
            for ranks in args.ranks[1:]:
                parallel = run(args, case, ranks, intervals=intervals)
                require(native.keys() == parallel.keys(), "RCR result shape mismatch")
                error = max(abs(parallel[k]-v) for k, v in native.items())
                near(error, 0., 1e-9, "RCR MPI fields")
                print(f"  max RCR MPI difference={error:.3g}")
        if args.check_fieldsplit and case in VESSELS:
            nested = run(args, case, 2, split=True, intervals=intervals)
            require(nested.keys() == native.keys(), "nested Schur result shape mismatch")
            error = max(abs(nested[k]-v) for k, v in native.items())
            near(error, 0., 1e-8, "BDF2 nested Schur versus native")
            print(f"  max BDF2 FieldSplit difference={error:.3g}")


if __name__ == "__main__":
    main()

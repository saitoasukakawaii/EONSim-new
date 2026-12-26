"""Manufactured forced convection, MPI field exchange and accepted heat history."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import xml.etree.ElementTree as ET

from verification_workdir import parse_work_args

CASES = Path(__file__).resolve().parents[1] / "cases"
sys.path.insert(0, str(CASES / "mechanics"))
from generate import write_mesh


def check_output(output, ranks, count, exact, velocity):
    """Check all copies, including ghosts, against the analytic field."""
    owned = {}
    error = 0.
    for rank in range(ranks):
        piece = output if ranks == 1 else output.with_name(f"{output.stem}_rank{rank}.vtu")
        tree = ET.parse(piece)
        xyz = list(map(float, tree.find(".//Points/DataArray").text.split()))
        data = {a.get("Name"): a.text.split() for a in tree.findall(".//PointData/DataArray")}
        nodes = list(map(int, data["mesh_node_id"]))
        if len(data["temperature"]) != len(nodes) or len(xyz) != 3*len(nodes):
            raise AssertionError(f"Missing nodal values in {piece}")
        for i, node in enumerate(nodes):
            temperature = float(data["temperature"][i])
            u = tuple(map(float, data["velocity"][3*i:3*i+3]))
            target = exact(*xyz[3*i:3*i+3])
            if not abs(temperature-target) < 2e-7 or not math.dist(u, velocity) < 2e-9:
                raise AssertionError((piece, node, temperature, target, u, velocity))
            error = max(error, abs(temperature-target))
            if int(data["owner"][i]) == rank:
                if node in owned:
                    raise AssertionError(f"Duplicate owner for node {node}")
                owned[node] = temperature
    if len(owned) != count:
        raise AssertionError((output, len(owned), count))
    print(output.stem, "max temperature error", error, flush=True)
    return owned


def compare(serial, parallel):
    if serial.keys() != parallel.keys() or max(abs(t-parallel[n]) for n, t in serial.items()) > 2e-8:
        raise AssertionError("Temperature histories differ")


def modal_history(scheme, steps, rho):
    """Solve y' + y = 0 directly for the endpoint, starting every scheme with BE."""
    y = [1., 1./(1+steps[0])]
    rate = -y[1]
    am, af = (3-rho)/(2*(1+rho)), 1/(1+rho)
    gamma = .5+am-af
    for old_h, h in zip(steps, steps[1:]):
        if scheme == "bdf2":
            r = h/old_h
            y.append(((1+r)**2*y[-1]-r*r*y[-2])/(1+2*r+h*(1+r)))
        elif scheme == "generalized_alpha":
            # Enforce the weighted rate plus the weighted temperature equal to zero.
            new_rate = -(y[-1] + (1-am+af*h*(1-gamma))*rate)/(am+af*h*gamma)
            y.append(y[-1]+h*((1-gamma)*rate+gamma*new_rate))
            rate = new_rate
        else:
            y.append(y[-1]/(1+h))
    return y


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--executable", required=True)
    parser.add_argument("--mpiexec", required=True)
    args = parse_work_args(parser)
    root = args.work.resolve()
    root.mkdir(parents=True, exist_ok=True)
    partition = root / "hybrid-partition"
    mesh = root / "hybrid.msh"
    counts = write_mesh(mesh, "hybrid", 3)
    count = 4**3 + counts[7]//6  # one extra central node per pyramidal subdivision
    velocity = (0., -.25, 0.)

    def run(label, command, reject=None):
        p = subprocess.run(list(map(str, command)), text=True, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, timeout=60)
        (root / f"{label}.log").write_text(p.stdout)
        if reject is None:
            if p.returncode or "status=success" not in p.stdout:
                raise RuntimeError(p.stdout)
        elif not p.returncode or reject.lower() not in p.stdout.lower() or "status=success" in p.stdout:
            raise AssertionError(f"Expected {reject}\n{p.stdout}")

    def case(label, heat, transient=False):
        fluid = dict(mode="steady", regions=[dict(tag=10, density=2, viscosity=1)],
                     pressure_normalization="mean", heat=heat,
                     boundaries=[dict(tag=i, type="velocity", value=velocity) for i in range(1, 7)])
        inputs = dict(mesh=str(mesh), output=str(root / "default.vtu"), fluid=fluid,
                      solver=dict(relative_tolerance=1e-12, absolute_tolerance=1e-12, maximum_iterations=100))
        if transient:
            fluid.update(mode="transient", dt=.125, steps=3)
            inputs.update(time=dict(scheme="be"), time_control=dict(events=[.0625]))
        path = root / f"{label}.json"
        path.write_text(json.dumps(inputs, indent=2))
        return path

    def solve(label, path, ranks=1, extra=(), reject=None):
        output = root / f"{label}.vtu"
        command = [args.executable, "-case", path, "-output", output, "-log_format", "kv", *extra]
        if ranks == 2:
            command = [args.mpiexec, "-n", 2, *command, "-partition", partition]
        run(label, command, reject)
        if reject and (output.exists() or output.with_suffix(".pvtu").exists()):
            raise AssertionError("Failed solve published output")
        if not reject:
            for row in powers(label):
                if not abs(row["heat_balance_error"]) < 2e-7:
                    raise AssertionError((label, row))
        return output

    def powers(label):
        lines = (root / f"{label}.log").read_text().splitlines()
        rows = [dict((key, float(value)) for key, value in
                     (item.split("=", 1) for item in line.split() if item.startswith("heat_")))
                for line in lines if line.startswith("fluid_step=")]
        if not rows:
            raise AssertionError(f"Missing thermal balance in {label}")
        return rows

    def check_power(label, expected):
        for row in powers(label):
            for key, value in zip(("storage", "advection", "source", "natural_in", "dirichlet_in"), expected):
                if not abs(row["heat_"+key]-value) < 2e-7:
                    raise AssertionError((label, key, row, expected))

    # Exercise the shipped Tet4 case, including SUPG and Robin data.
    example = CASES / "fluid/flow_heat.yaml"
    check_output(solve("example", example), 1, 125, lambda x, y, z: 300+4*x, (.5, 0., 0.))
    check_power("example", (0, 12, 12, 1, -1))
    solve("bad-solve", example, extra=("-heat_ksp_type", "preonly", "-heat_pc_type", "none"),
          reject="true residual")

    # Nonuniform channel flow. The cool bath removes part of the unit wall
    # input. The inlet heat reaction and advected power must close the balance.
    channel = solve("channel", CASES / "fluid/heated_channel.yaml")
    values = list(map(float, ET.parse(channel).find(".//PointData/DataArray[@Name='temperature']").text.split()))
    net = powers("channel")[-1]
    if not (min(values) > 300-2e-7 and max(values) > 301 and 0 < net["heat_natural_in"] < 1
            and net["heat_advection"] > 0 and net["heat_dirichlet_in"] < 0):
        raise AssertionError((min(values), max(values), net))

    # A sudden wall flux on a coarse mesh exercises the optional row-sum
    # capacity with nonzero, evolving velocity. This bound is case specific.
    startup = solve("startup", CASES / "fluid/heated_startup.yaml")
    initial = list(map(float, ET.parse(startup).find(".//PointData/DataArray[@Name='temperature']").text.split()))
    if not (min(initial) > 300-1e-5 and max(initial) > 300.05 and len(powers("startup")) == 3):
        raise AssertionError((min(initial), max(initial)))
    solve("bad-lump", case("bad-lump", dict(specific_heat=1, conductivity=.1, lump_capacity=True)),
          reject="fluid.heat.lump_capacity requires transient fluid")

    # Reverse and rotate the flow. rho cp u.grad(T) = 6 and k dT/dn = +1 at y=0.
    heat = dict(specific_heat=3, conductivity=.25, source=6, supg=False,
                boundaries={4: dict(temperature=20), 3: dict(heat_flux=1)})
    steady = case("steady", heat)
    run("prepare", [args.executable, "-case", steady, "-prepare", partition, "-parts", 2])
    def patch(ranks):
        return check_output(solve(f"steady-{ranks}", steady, ranks), ranks, count,
                            lambda x, y, z: 20+4*(1-y), velocity)
    compare(patch(1), patch(2))
    for label in ("steady-1", "steady-2"):
        check_power(label, (0, 6, 6, 1, -1))

    # T = 20 + 2t. An event clips step one and the endpoint clips the last step.
    source = dict(specific_heat=3, conductivity=.25, source=12, initial_temperature=20)
    transient = case("transient", source, True)
    checkpoint = root / "checkpoint"
    full = solve("full", transient)
    part = solve("part", transient, 2, ("-checkpoint", checkpoint, "-stop_after", 1))
    check_output(part, 2, count, lambda x, y, z: 20.125, velocity)
    resumed = solve("resumed", transient, 2, ("-restart", checkpoint))
    compare(check_output(full, 1, count, lambda x, y, z: 20.75, velocity),
            check_output(resumed, 2, count, lambda x, y, z: 20.75, velocity))
    for label in ("part", "full", "resumed"):
        check_power(label, (12, 0, 12, 0, 0))
    changed = case("changed", dict(source, conductivity=.5), True)
    solve("changed", changed, 2, ("-restart", checkpoint), "Checkpoint mesh/partition/physics mismatch")
    solve("bad-k", case("bad-k", dict(heat, conductivity=0)), reject="fluid.heat.conductivity")
    solve("unanchored", case("unanchored", source), reject="Steady fluid.heat requires")
    for tag, reason in [(99, "Heat boundary tag not found"), (1, "Conflicting temperatures")]:
        invalid = dict(heat, boundaries={**heat["boundaries"], tag: dict(temperature=19)})
        label = f"bad-tag-{tag}"
        solve(label, case(label, invalid), 2, reject=reason)

    # Two Hex8 layers with fixed zero ends and insulated sides give a single
    # nonzero x mode. Its consistent mass is rho cp / 3 = 2 and stiffness 4k = 2.
    slab = root / "slab.msh"
    write_mesh(slab, "hex", 2)
    steps = [.125, .1875, .125, .0625]
    rho = .4
    zero = (0., 0., 0.)
    walls = [dict(tag=i, type="velocity", value=zero) for i in range(1, 7)]
    cooling = dict(specific_heat=3, conductivity=.5, initial_temperature=1, supg=True,
                   boundaries={1: dict(temperature=0), 2: dict(temperature=0)})

    def slab_case(label, scheme, coupling="monolithic"):
        time = dict(scheme=scheme)
        if scheme == "generalized_alpha":
            time.update(rho_infinity=rho)
        fluid = dict(mode="transient", dt=.125, steps=4, density=2, viscosity=1, coupling=coupling,
                     pressure_normalization="mean", boundaries=walls, heat=cooling)
        path = root / f"{label}.json"
        path.write_text(json.dumps(dict(mesh=str(slab), output=str(root / "slab.vtu"), fluid=fluid,
                                        time=time, time_control=dict(step_sizes=steps)), indent=2))
        return path

    def check_mode(output, expected):
        return check_output(output, 1, 27, lambda x, y, z: expected if x == .5 else 0., zero)

    for scheme in ("be", "bdf2", "generalized_alpha"):
        path = slab_case(scheme, scheme)
        expected = modal_history(scheme, steps, rho)
        full = check_mode(solve(scheme, path), expected[-1])
        if scheme != "be":
            saved = root / f"{scheme}-checkpoint"
            part = solve(f"{scheme}-part", path, extra=("-checkpoint", saved, "-stop_after", 2))
            check_mode(part, expected[2])
            resumed = solve(f"{scheme}-resumed", path, extra=("-restart", saved))
            compare(full, check_mode(resumed, expected[-1]))
    solve("bad-alpha", slab_case("bad-alpha", "generalized_alpha", "piso"),
          reject="Pressure correction requires be or bdf2")


if __name__ == "__main__":
    main()

"""Analytical thermoelastic patches and a reduced transient reference on 3D meshes."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import xml.etree.ElementTree as ET

from verification_workdir import parse_work_args

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cases/mechanics"))
from generate import FACES, write_mesh

E, NU, ALPHA, T0, CV, K = 120., .25, .002, 300., 7., 2.5
BETA = E * ALPHA / (1 - 2 * NU)
ZERO = (0., 0., 0.)


def separate_tetrahedra(path):
    # Each tetrahedron has its own boundary tag and no shared vertices.
    lines = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$Nodes", "8"]
    for b in range(2):
        for a, (x, y, z) in enumerate(((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))):
            lines.append(f"{4*b+a+1} {2*b+x} {y} {z}")
    lines.extend(["$EndNodes", "$Elements", "10"])
    for b in range(2):
        for a, face in enumerate(FACES[4]):
            nodes = " ".join(str(4*b+n+1) for n in face)
            lines.append(f"{4*b+a+1} 2 2 {b+1} {b+1} {nodes}")
    lines.extend(["9 4 2 10 10 1 2 3 4", "10 4 2 10 10 5 6 7 8", "$EndElements"])
    path.write_text("\n".join(lines)+"\n")


def supports(pressure=None):
    # Each coordinate plane fixes only its normal component.
    faces = []
    for axis in range(3):
        faces.append(dict(tag=2*axis+1, type="displacement", components=[axis], value=ZERO))
        faces.append(dict(tag=2*axis+2, type="traction", value=ZERO) if pressure is None else
                     dict(tag=2*axis+2, type="pressure", value=pressure))
    return faces


def run(command, error=None):
    result = subprocess.run(list(map(str, command)), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, timeout=75)
    if error:
        if result.returncode == 0 or error not in result.stdout or "status=success" in result.stdout:
            raise AssertionError(f"Expected {error!r} from {command}\n{result.stdout}")
    elif result.returncode or "status=success" not in result.stdout:
        raise RuntimeError(f"{command}\n{result.stdout}")
    return result.stdout


def close(actual, expected, label):
    if not math.dist(actual, expected) <= 1.e-9:
        raise AssertionError(f"{label}: {actual} != {expected}")


def read(path, ranks, xyz, cell_ids):
    owned, ghosts, cells = {}, [], {}
    for rank in range(ranks):
        piece = path if ranks == 1 else path.with_name(f"{path.stem}_rank{rank}.vtu")
        root = ET.parse(piece)

        def rows(group, index, fields):
            data = {a.get("Name"): a for a in root.findall(f".//{group}/DataArray")}
            ids = list(map(int, data[index].text.split()))
            columns = []
            for name, width in fields:
                field = data[name]
                values = list(map(float, field.text.split()))
                if int(field.get("NumberOfComponents", "1")) != width or len(values) != width*len(ids):
                    raise AssertionError(f"Invalid {name} shape in {piece}")
                if not all(map(math.isfinite, values)):
                    raise AssertionError(f"Nonfinite {name} in {piece}")
                columns.append((values, width))
            for i, key in enumerate(ids):
                yield key, tuple(v for a, w in columns for v in a[w*i:w*(i+1)])

        fields = [("owner", 1), ("displacement", 3), ("temperature", 1),
                  ("momentum_residual", 3), ("heat_residual", 1)]
        for node, row in rows("PointData", "mesh_node_id", fields):
            if row[0] == rank:
                if node in owned:
                    raise AssertionError("Repeated node owner")
                owned[node] = row[1:]
            else:
                ghosts.append((node, row[1:]))
        for cell, row in rows("CellData", "mesh_element_id", [("cauchy_stress", 9), ("heat_flux", 3)]):
            if cell in cells:
                raise AssertionError("Repeated volume ID")
            cells[cell] = row

    if owned.keys() != xyz.keys() or cells.keys() != cell_ids or (ranks > 1 and not ghosts):
        raise AssertionError("Incorrect node/cell coverage or missing ghosts")
    for node, row in ghosts:
        close(row, owned[node], f"ghost of {node}")
    return owned, cells


def mesh_data(path):
    lines = path.read_text().splitlines()
    xyz = {int(n): tuple(map(float, x)) for n, *x in
           (line.split() for line in lines[lines.index("$Nodes")+2:lines.index("$EndNodes")])}
    cells = {}
    for line in lines[lines.index("$Elements")+2:lines.index("$EndElements")]:
        cid, kind, ntags, *rest = map(int, line.split())
        if kind in FACES:
            cells[cid] = rest[ntags:]
    return xyz, cells


def check_slab(result, mesh, dt, steps, heat, h, ambient):
    # In a laterally confined Hex8 slab, zero axial resultant eliminates
    # each piecewise-constant axial strain in favor of the slice mean T.
    # This adds an all-ones term to the consistent 1D capacity matrix.
    length = .5
    mu = E/(2*(1+NU))
    modulus = 2*mu*(1-NU)/(1-2*NU)
    work_term = T0*BETA**2/modulus*length/4
    mass_diag = (CV*length/3+work_term)/dt
    mass_off = (CV*length/6+work_term)/dt
    diag = mass_diag+K/length
    off = mass_off-K/length
    theta = [0., 0., 0.]
    for _ in range(steps):
        a, b, c = theta
        rhs = [heat+mass_diag*a+mass_off*b, mass_off*(a+c)+2*mass_diag*b,
               h*(ambient-T0)+mass_off*b+mass_diag*c]
        # Thomas elimination for the three temperature layers x=0, 1/2, 1.
        d = [diag, 2*diag, diag+h]
        for j in (1, 2):
            factor = off/d[j-1]
            d[j] -= factor*off
            rhs[j] -= factor*rhs[j-1]
        theta[2] = rhs[2]/d[2]
        for j in (1, 0):
            theta[j] = (rhs[j]-off*theta[j+1])/d[j]

    strains = [BETA*(theta[j]+theta[j+1])/(2*modulus) for j in (0, 1)]
    ux = [0., length*strains[0], length*sum(strains)]
    points, cells = result
    xyz, elements = mesh_data(mesh)
    for node, values in points.items():
        layer = round(xyz[node][0]/length)
        close(values[:4], (ux[layer], 0., 0., T0+theta[layer]), f"slab state {node}")
    for cell, values in cells.items():
        j = round(min(xyz[n][0] for n in elements[cell])/length)
        transverse = -2*mu*strains[j]
        flux = K*(theta[j]-theta[j+1])/length
        close(values, (0., 0., 0., 0., transverse, 0., 0., 0., transverse, flux, 0., 0.),
              f"slab mean stress and flux {cell}")


def check_heated_block(executable, work):
    # Use the shipped dimensional input. The 3D stress magnitude differs
    # from nodal heat loads by many orders, so compare in physical units.
    cases = Path(__file__).resolve().parents[1]/"cases"
    path = work/"heated_block.vtu"
    run([executable, "-case", cases/"thermoelastic/heated_block.yaml", "-output", path])
    xyz, elements = mesh_data(cases/"scalar3d/high_order_hex.msh")
    points, cells = read(path, 1, xyz, elements.keys())
    for node, (x, _, _) in xyz.items():
        ux = 5*1.25e-5*(1+.3)/(1-.3)*x*(1-x)
        close(points[node][:4], (ux, 0., 0., 325-10*x), f"heated block {node}")
    for cell, row in cells.items():
        close(row[9:], (550., 0., 0.), f"heated block flux {cell}")
        if not math.isclose(row[0], -131.25e6, rel_tol=1.e-10):
            raise AssertionError(f"Unexpected axial stress in cell {cell}: {row[0]}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--mpiexec", required=True)
    args = parse_work_args(parser)
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    check_heated_block(args.executable, work)
    mesh = work/"hybrid.msh"
    write_mesh(mesh, "hybrid", n=3)
    xyz, _ = mesh_data(mesh)
    model = dict(young=E, poisson=NU, conductivity=K, expansion=ALPHA, reference_temperature=T0,
                 boundaries=supports(), mode="steady")

    def solve(name, options, mpi=False, error=None, grid=mesh, block=False):
        output, case = work/f"{name}.vtu", work/f"{name}.yaml"
        case.write_text(json.dumps(dict(mesh=str(grid), output=str(output), thermoelastic={**model, **options},
                                        solver=dict(relative_tolerance=1.e-11, absolute_tolerance=1.e-13))))
        cmd = [args.executable, "-case", case]
        run(cmd, error)
        if error:
            if output.exists():
                raise AssertionError(f"Rejected case published {output}")
            return
        nodes, elements = mesh_data(grid)
        serial = read(output, 1, nodes, elements.keys())
        if mpi:
            parts = work/f"{grid.stem}-parts"
            if not parts.exists():
                run([*cmd, "-prepare", parts, "-parts", 2])
            parallel = work/f"{name}-mpi.vtu"
            flags = ["-block_pc", "-ksp_rtol", "1e-11", "-solver_report"] if block else []
            log = run([args.mpiexec, "-n", 2, *cmd, "-partition", parts, "-output", parallel, *flags])
            if block and "ksp=fgmres pc=fieldsplit" not in log:
                raise AssertionError("Expected field-split FGMRES")
            for reference, distributed in zip(serial, read(parallel, 2, nodes, elements.keys())):
                for key, values in reference.items():
                    close(distributed[key], values, f"{name} MPI vs serial {key}")
        return serial

    def check(result, strain, temperature, stress, flux=ZERO, end_stress=0., heat_input=0.):
        points, cells = result
        for node, x in xyz.items():
            close(points[node][:4], (*[strain*c for c in x], temperature(x[0])), f"state {node}")
            if x[0] != 0 or not heat_input:
                close(points[node][7:], (0.,), f"heat balance {node}")
        close((sum(p[7] for p in points.values()),), (heat_input,), "prescribed temperature reaction")
        for cell, values in cells.items():
            expected = tuple(stress if i % 4 == 0 else 0. for i in range(9)) + flux
            close(values, expected, f"stress and heat flux {cell}")
        for axis in range(3):
            for side, expected in ((0, -stress), (1, end_stress)):
                reaction = sum(points[node][4+axis] for node, x in xyz.items() if x[axis] == side)
                close((reaction,), (expected,), "integrated support force")

    transient = dict(mode="transient", heat_capacity=CV, steps=3, dt=.25)
    # For free expansion sigma=0, so the effective capacity includes reversible work.
    rise = 20.*transient["steps"]*transient["dt"] / (CV+3*T0*BETA*ALPHA)
    check(solve("heating", dict(transient, source=20.), mpi=True), ALPHA*rise, lambda x: T0+rise, 0.)

    # A pressure step heats the insulated block once. Holding it must not reheat the block.
    pressure = .6
    strain = -pressure / (E/(1-2*NU)+3*T0*BETA**2/CV)
    check(solve("compression", dict(transient, boundaries=supports(pressure))),
          strain, lambda x: T0-3*T0*BETA*strain/CV, -pressure)

    fixed = [dict(tag=i, type="displacement", value=ZERO) for i in range(1, 7)]
    hot = dict(tag=1, type="temperature", value=T0+5)
    check(solve("clamped", dict(boundaries=fixed, thermal_boundaries=[hot])),
          0., lambda x: T0+5, -5*BETA, end_stress=-5*BETA)

    # A positive inward flux at x=0 leaves through convection at x=1.
    heat, h, ambient = 8., 4., T0+1.
    thermal = [dict(tag=1, type="heat_flux", value=heat),
               dict(tag=2, type="convection", coefficient=h, value=ambient)]
    def profile(x):
        return ambient+heat/h+heat*(1-x)/K

    check(solve("conduction", dict(expansion=0., thermal_boundaries=thermal)),
          0., profile, 0., (heat, 0., 0.))
    # Holding the exact inlet temperature supplies the same power as a reaction.
    inlet = dict(tag=1, type="temperature", value=profile(0.))
    check(solve("reservoir", dict(expansion=0., thermal_boundaries=[inlet, thermal[1]]), mpi=True),
          0., profile, 0., (heat, 0., 0.), heat_input=heat)

    slab = work/"slab.msh"
    write_mesh(slab, "hex", n=2)
    rollers = supports()
    for axis in (1, 2):
        rollers[2*axis+1] = dict(tag=2*axis+2, type="displacement", components=[axis], value=ZERO)
    load = dict(transient, boundaries=rollers, thermal_boundaries=thermal)
    check_slab(solve("slab", load, grid=slab, mpi=True, block=True), slab,
               load["dt"], load["steps"], heat, h, ambient)

    solve("negative-temperature", dict(transient, source=-12000.), error="Nonphysical absolute temperature")
    solve("conflict", dict(thermal_boundaries=[hot, dict(tag=3, type="temperature", value=T0)]),
          error="Conflicting temperature")
    solve("insulated", dict(thermal_boundaries=thermal[:1]), error="temperature or convection")
    loose = supports()
    loose[4] = dict(tag=5, type="traction", value=ZERO)
    solve("loose", dict(boundaries=loose, thermal_boundaries=[hot]),
          error="Underconstrained thermoelastic displacement")
    separate = work/"disconnect.msh"
    separate_tetrahedra(separate)
    solve("unanchored", dict(boundaries=fixed[:2], thermal_boundaries=[hot]),
          error="Unanchored steady temperature", grid=separate)
    print("Thermoelastic steady/transient patches, MPI fields and constraint checks passed")


if __name__ == "__main__":
    main()

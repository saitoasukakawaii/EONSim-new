"""Native Hex/Prism scalar solves against GL5 FE, analytic patches and MPI.

The independent reference is restricted to the explicitly generated affine box
cells. Warped-cell checks use physical linear exact solutions and analytic
volume. Only the standard dense linear solver is shared with older references;
no production basis, map, quadrature, assembly or mesh reader generates targets.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import subprocess
import traceback
import xml.etree.ElementTree as ET

from verify_scalar_capacity import solve_dense

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("scalar3d_case_mesh", ROOT / "cases/scalar3d/generate.py")
generator = importlib.util.module_from_spec(spec)
spec.loader.exec_module(generator)
G5 = tuple((.5 * (1 + x), .5 * w) for x, w in (
    (-.9061798459386640, .2369268850561891), (-.5384693101056831, .4786286704993665),
    (0., .5688888888888889), (.5384693101056831, .4786286704993665), (.9061798459386640, .2369268850561891)))


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def polynomial(a, x):
    r, s, t = x
    return sum(v * m for v, m in zip(a, (1, r, s, t, r*r, r*s, r*t, s*s, s*t, t*t)))


def quadrature(coordinates, cell):
    cell_type, _, nodes = cell
    xyz = [coordinates[a] for a in nodes]
    if cell_type == 5:
        lower = [min(x[d] for x in xyz) for d in range(3)]
        width = [max(x[d] for x in xyz) - lower[d] for d in range(3)]
        bits = [tuple(int(abs(x[d] - lower[d]) > 1e-12) for d in range(3)) for x in xyz]
        for r, wr in G5:
            for s, ws in G5:
                for t, wt in G5:
                    p = (r, s, t)
                    shape, gradient = [], []
                    for bit in bits:
                        factors = [p[d] if bit[d] else 1-p[d] for d in range(3)]
                        shape.append(math.prod(factors))
                        gradient.append([((1 if bit[d] else -1) / width[d]) * math.prod(factors[e] for e in range(3) if e != d) for d in range(3)])
                    yield [lower[d]+width[d]*p[d] for d in range(3)], shape, gradient, wr*ws*wt*math.prod(width)
    elif cell_type == 6:
        a, b, c = xyz[:3]
        det = (b[0]-a[0])*(c[1]-a[1])-(c[0]-a[0])*(b[1]-a[1])
        height = xyz[3][2]-a[2]
        require(det > 0 and height > 0, "reference fixture orientation")
        dl = [((b[1]-c[1])/det, (c[0]-b[0])/det),
              ((c[1]-a[1])/det, (a[0]-c[0])/det),
              ((a[1]-b[1])/det, (b[0]-a[0])/det)]
        for r, wr in G5:
            for eta, ws in G5:
                s = (1-r)*eta
                lam = [1-r-s, r, s]
                for t, wt in G5:
                    shape = [q*(1-t) for q in lam]+[q*t for q in lam]
                    gradient = [[g[0]*(1-t), g[1]*(1-t), -q/height] for q, g in zip(lam, dl)]
                    gradient += [[g[0]*t, g[1]*t, q/height] for q, g in zip(lam, dl)]
                    x = [a[d]+r*(b[d]-a[d])+s*(c[d]-a[d]) for d in range(2)]+[a[2]+height*t]
                    yield x, shape, gradient, wr*ws*wt*(1-r)*det*height
    else:
        raise AssertionError("unsupported independent reference topology")


def reference_system(coordinates, cells, boundary, coefficient, diffusivity, source):
    n = len(coordinates)
    matrix = [[0.]*n for _ in range(n)]
    rhs = [0.]*n
    for cell in cells:
        nodes = cell[2]
        for x, shape, gradient, weight in quadrature(coordinates, cell):
            force = polynomial(source, x)
            for a, row in enumerate(nodes):
                rhs[row] += weight*shape[a]*force
                for b, col in enumerate(nodes):
                    matrix[row][col] += weight*diffusivity*sum(gradient[a][d]*gradient[b][d] for d in range(3))
    for _, _, nodes, _ in boundary:
        xyz = [coordinates[a] for a in nodes]
        u = [xyz[1][d]-xyz[0][d] for d in range(3)]
        v = [xyz[-1][d]-xyz[0][d] for d in range(3)]
        cross = (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0])
        area = math.sqrt(sum(x*x for x in cross)) / (2 if len(nodes) == 3 else 1)
        for a, row in enumerate(nodes):
            for b, col in enumerate(nodes):
                if len(nodes) == 3:
                    mass = area*(2 if a == b else 1)/12
                else:
                    # Exact bilinear face mass on a rectangle: diagonal,
                    # adjacent corner, opposite corner = 4,2,1 times area/36.
                    mass = area*(4 if a == b else (1 if (a-b) % 4 == 2 else 2))/36
                matrix[row][col] += coefficient*mass
    return matrix, rhs


def reference_robin(coordinates, cells, boundary, coefficient, diffusivity, source):
    matrix, rhs = reference_system(coordinates, cells, boundary, coefficient, diffusivity, source)
    return solve_dense(matrix, rhs, {})


def read_solution(path):
    if path.suffix == ".pvtu":
        pieces = [path.parent / item.attrib["Source"] for item in ET.parse(path).findall(".//Piece")]
    else:
        pieces = [path]
    values, positions, cell_types, elements = {}, {}, {}, set()
    for piece in pieces:
        root = ET.parse(piece)
        points = [float(v) for v in (root.find(".//Points/DataArray").text or "").split()]
        fields = {a.attrib["Name"]: (a.text or "").split() for a in root.findall(".//PointData/DataArray")}
        identities = [int(v) for v in fields["sample_id"]]
        for i, (key, value) in enumerate(zip(identities, map(float, fields["u"]))):
            x = tuple(points[3*i:3*i+3])
            require(math.isfinite(value), "nonfinite solution sample")
            if key in values:
                require(abs(values[key]-value) <= 1e-11 and positions[key] == x, "inconsistent ghost sample")
            values[key], positions[key] = value, x
        arrays = {a.attrib["Name"]: (a.text or "").split() for a in root.findall(".//Cells/DataArray")}
        meta = {a.attrib["Name"]: (a.text or "").split() for a in root.findall(".//CellData/DataArray")}
        for identity, vtk in zip(map(int, meta["mesh_element_id"]), map(int, arrays["types"])):
            require(identity not in elements, "duplicate volume producer in output")
            elements.add(identity)
            cell_types[vtk] = cell_types.get(vtk, 0)+1
    return values, positions, cell_types


class Runner:
    def __init__(self, args):
        self.args = args
        self.records, self.commands = [], []
        require(not args.work.exists() or not any(args.work.iterdir()), "work directory must be fresh; previous evidence is never overwritten")
        args.work.mkdir(parents=True, exist_ok=True)
        self.env = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT="1", OMPI_ALLOW_RUN_AS_ROOT_CONFIRM="1",
                        OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")

    def command(self, argv, log, success=True, diagnostic=None):
        completed = subprocess.run([str(x) for x in argv], env=self.env, text=True, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, timeout=120)
        log.write_text(completed.stdout)
        self.commands.append(dict(argv=[str(x) for x in argv], log=str(log.relative_to(self.args.work)), returncode=completed.returncode,
                                  expected="success" if success else "reject"))
        require((completed.returncode == 0) == success, f"unexpected command status; inspect {log}")
        if diagnostic:
            require(diagnostic in completed.stdout, f"missing rejection diagnostic {diagnostic}")
        return completed.stdout

    def case(self, name, kind, mode, n=2, version="2.2", warp=0.):
        directory = self.args.work/name
        directory.mkdir()
        xyz, cells, faces, ids = generator.write_mesh(directory/"mesh.msh", kind, n, version, warp)
        kappa = 1.7
        scalar = dict(diffusivity=kappa)
        expected = None
        if mode == "patch":
            scalar["source"] = 0
            scalar["boundaries"] = [dict(region="x_min", type="dirichlet", value=dict(polynomial=[1, 1, 2, 3, 0, 0, 0, 0, 0, 0])),
                dict(region="x_max", type="robin", coefficient=1.5, value=dict(polynomial=[kappa+1.5, 1.5, 3, 4.5, 0, 0, 0, 0, 0, 0]))]
            scalar["boundaries"] += [dict(region=side, type="neumann", value=value) for side, value in
                                      (("y_min", -2*kappa), ("y_max", 2*kappa), ("z_min", -3*kappa), ("z_max", 3*kappa))]
            expected = [1+x+2*y+3*z for x, y, z in xyz]
        elif mode == "robin":
            source = [1, .2, -.3, .4, .5, -.6, .7, .8, -.9, 1.]
            scalar["source"] = dict(polynomial=source)
            scalar["boundaries"] = [dict(region=side, type="robin", coefficient=1.5, value=0.) for side in generator.NAMES]
            expected = reference_robin(xyz, cells, faces, 1.5, kappa, source)
        else:
            scalar["manufactured"] = "quadratic" if mode == "mms" else "linear"
            bc_type = "neumann" if mode == "neumann" else ("robin" if mode == "warped" else "dirichlet")
            scalar["boundaries"] = [dict(region=side, type=bc_type, **({"coefficient": 1.5} if bc_type == "robin" else {})) for side in generator.NAMES]
            if mode in {"neumann", "warped"}:
                expected = [1+x+2*y+3*z-(4.5 if mode == "neumann" else 0) for x, y, z in xyz]
        config = dict(mesh="mesh.msh", output="solution.vtu", scalar3d=scalar,
                      solver=dict(relative_tolerance=1e-12, absolute_tolerance=1e-13))
        case = directory/"case.yaml"
        case.write_text(json.dumps(config, indent=2)+"\n")
        fields, diagnostic = [], []
        for ranks in (1, 2):
            result = directory/f"rank{ranks}.vtu"
            if ranks == 2:
                self.command([self.args.exe, "-case", case, "-prepare", directory/"parts", "-parts", "2"], directory/"prepare.log")
            argv = ([self.args.mpiexec, "-n", str(ranks)] if ranks > 1 else [])+[self.args.exe, "-case", case, "-output", result]
            if ranks > 1:
                argv += ["-partition", directory/"parts"]
            text = self.command(argv, directory/f"rank{ranks}.log")
            line = next(line for line in text.splitlines() if line.startswith("scalar3d "))
            metrics = {key: float(value) for key, value in re.findall(r"(\w+)=([^ ]+)", line)}
            require(all(math.isfinite(v) for v in metrics.values()), "nonfinite published diagnostic")
            require(abs(metrics["volume"]-(2+2*warp)) <= 2e-11, "analytic volume mismatch")
            data, positions, types = read_solution(result if ranks == 1 else result.with_suffix(".pvtu"))
            require(set(data) == set(ids) and len(data) == len(xyz), "integer source IDs not preserved")
            require(types == ({12: len(cells)} if kind == "hex" else {12: n**3, 13: 2*n**3}), "actual volume types changed or split")
            for key, x in zip(ids, xyz):
                require(max(abs(a-b) for a, b in zip(positions[key], x)) < 1e-13, "sample coordinates changed")
            if expected is not None:
                error = max(abs(data[key]-target) for key, target in zip(ids, expected))
                require(error <= 2e-9*max(1., max(map(abs, expected))), f"{name}: independent field error {error}")
            else:
                error = None
            if mode in {"patch", "neumann", "warped"}:
                require(abs(metrics["boundary_flux"]) < 2e-9, "linear closed-volume flux mismatch")
            if mode in {"neumann", "warped"}:
                require(metrics["nodal_error"] < 2e-9 and metrics["l2_error"] < 2e-9 and metrics["h1_error"] < 2e-9, "linear MMS not reproduced")
            fields.append(data)
            diagnostic.append(dict(ranks=ranks, max_reference_error=error, metrics=metrics))
        mpi_error = max(abs(fields[0][key]-fields[1][key]) for key in ids)
        require(mpi_error <= 2e-9, f"{name}: MPI field discrepancy {mpi_error}")
        record = dict(case=name, topology=kind, mode=mode, subdivisions=n, version=version, warp=warp,
                      nodes=len(ids), cells=len(cells), max_mpi_error=mpi_error, solves=diagnostic)
        self.records.append(record)
        print(f"passed {name}: cells={len(cells)} mpi_error={mpi_error:.3g}", flush=True)
        return record

    def overflow(self):
        directory = self.args.work/"global-overflow"
        directory.mkdir()
        generator.write_mesh(directory/"mesh.msh", "hex", 2)
        config = dict(mesh="mesh.msh", output="rejected.vtu", scalar3d=dict(source=1e308,
                      boundaries=[dict(region=side, type="dirichlet", value=0) for side in generator.NAMES]))
        case = directory/"case.yaml"
        case.write_text(json.dumps(config))
        self.command([self.args.exe, "-case", case, "-prepare", directory/"parts", "-parts", "2"], directory/"prepare.log")
        self.command([self.args.mpiexec, "-n", "2", self.args.exe, "-case", case, "-partition", directory/"parts"],
                     directory/"reject.log", False, "Non-finite global scalar 3D volume or source integral")
        require(not (directory/"rejected.vtu").exists() and not (directory/"rejected.pvtu").exists(), "failure published output")
        self.records.append(dict(case="global-overflow", expected_rejection=True))

    def save(self, status, error=None):
        evidence = dict(status=status, executable_sha256=hashlib.sha256(self.args.exe.read_bytes()).hexdigest(),
                        checks=self.args.checks, cases=self.records, commands=self.commands, error=error)
        (self.args.work/"evidence.json").write_text(json.dumps(evidence, indent=2)+"\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--mpiexec", required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--checks", choices=("all", "hex", "mixed"), default="all")
    args = parser.parse_args()
    args.exe, args.work = args.exe.resolve(), args.work.resolve()
    runner = Runner(args)
    try:
        for kind in (("hex", "mixed") if args.checks == "all" else (args.checks,)):
            runner.case(f"{kind}-explicit-patch", kind, "patch", version="4.1")
            runner.case(f"{kind}-independent-robin", kind, "robin")
            runner.case(f"{kind}-pure-neumann", kind, "neumann")
            runner.case(f"{kind}-warped-robin", kind, "warped", warp=.1)
            convergence = [runner.case(f"{kind}-mms-{n}", kind, "mms", n) for n in (1, 2, 4)]
            for metric, threshold in (("l2_error", 1.8), ("h1_error", .9)):
                errors = [row["solves"][0]["metrics"][metric] for row in convergence]
                rates = [math.log(a/b, 2) for a, b in zip(errors, errors[1:])]
                require(min(rates) >= threshold, f"{kind} {metric} convergence {rates}")
                convergence[-1][metric+"_rates"] = rates
        if args.checks in {"all", "hex"}:
            runner.overflow()
        runner.save("passed")
        print(f"scalar3d checks passed: {len(runner.records)} records, {len(runner.commands)} commands", flush=True)
    except Exception as error:
        runner.save("failed", str(error))
        traceback.print_exc()
        raise SystemExit(1)


if __name__ == "__main__":
    main()

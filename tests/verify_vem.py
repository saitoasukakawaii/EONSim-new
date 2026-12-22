"""Serial polygon VEM checks. Run with python3 tests/verify_vem.py <eonsim-vem>."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import tempfile
import xml.etree.ElementTree as ET


CASES = Path(__file__).resolve().parents[1] / "cases/vem"
POINTS = [(0, 0), (1, 0), (2, 0), (2, 0.6), (2, 1), (1, 1), (1.25, 0.4), (0, 1)]
CELLS = [[0, 1, 6, 5, 7], [1, 6, 3, 2], [6, 3, 4, 5]]


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def max_error(actual, expected, tolerance, label):
    require(len(actual) == len(expected), f"{label} has wrong length")
    error = max(abs(a - b) for a, b in zip(actual, expected))
    require(error <= tolerance, f"{label} max error {error} exceeds {tolerance}")
    return error


def read_vtu(path, points, cells, scalar):
    piece = ET.parse(path).find("UnstructuredGrid/Piece")
    require(int(piece.get("NumberOfPoints")) == len(points), f"{path} point count")
    require(int(piece.get("NumberOfCells")) == len(cells), f"{path} cell count")

    def array(section, name, components=1, kind=float):
        selector = f"[@Name='{name}']" if name else ""
        data = piece.find(f"{section}/DataArray{selector}")
        require(data is not None and data.get("format") == "ascii", f"{path} missing ASCII {name}")
        require(int(data.get("NumberOfComponents", "1")) == components, f"{path} {name} components")
        values = list(map(kind, data.text.split()))
        require(all(map(math.isfinite, values)), f"{path} nonfinite {section} {name}")
        return values

    max_error(array("Points", None, 3), [v for x, y in points for v in (x, y, 0)], 1e-13, "points")
    offsets = array("Cells", "offsets", kind=int)
    types = array("Cells", "types", kind=int)
    conn = array("Cells", "connectivity", kind=int)
    require(len(offsets) == len(types) == len(cells), f"{path} cell metadata length")
    start = 0
    for i, cell in enumerate(cells):
        end = offsets[i]
        require(types[i] == 7 and end == start + len(cell), f"{path} expected VTK_POLYGON {i}")
        # Winding and starting vertex may change, but every edge must survive.
        ring = conn[start:end]
        require(any(ring == order[k:] + order[:k] for order in (cell, cell[::-1])
                    for k in range(len(cell))), f"{path} wrong polygon {i}: {ring}")
        start = end
    require(start == len(conn), f"{path} excess connectivity")
    field = array("PointData", "u" if scalar else "displacement", 1 if scalar else 3)
    derived = array("CellData", "gradient" if scalar else "stress", 3)
    require(len(field) == len(points) * (1 if scalar else 3), f"{path} point field length")
    require(len(derived) == 3 * len(cells), f"{path} cell field length")
    temperature = None
    if piece.find("PointData/DataArray[@Name='temperature']") is not None:
        temperature = array("PointData", "temperature")
        require(len(temperature) == len(points), f"{path} temperature field length")
    return field, derived, temperature


def patches(run):
    u, grad, _ = run("poisson", CASES / "poisson.yaml")
    err = max_error(u, [1 + 2*x - 3*y for x, y in POINTS], 1e-10, "u")
    gerr = max_error(grad, [2, -3, 0] * len(CELLS), 1e-10, "gradient")
    print(f"poisson max_u={err:.4g} max_gradient={gerr:.4g}")

    # In plane strain sigma_zz = nu * (sigma_xx + sigma_yy). Add shear
    # to exercise both traction components and the engineering shear factor.
    strain = dict(model="plane_strain", young=1e6, poisson=0.25, points=POINTS, cells=CELLS,
                  dirichlet=[[0, 0, 1e-4], [0, 1, 0], [7, 0, 6e-4], [7, 1, -0.0003125]],
                  traction=[[2, 3, 1000, 200], [3, 4, 1000, 200], [4, 5, 200, 0],
                            [5, 7, 200, 0], [0, 1, -200, 0], [1, 2, -200, 0]])
    for model, case, ex, ey, shear in (
        ("plane_stress", CASES / "elasticity.yaml", 0.001, -0.00025, 0),
        ("plane_strain", strain, 0.0009375, -0.0003125, 0.0005),
    ):
        u, stress, _ = run(model, case, scalar=False)
        expected = [v for x, y in POINTS for v in (1e-4 + ex*x + shear*y, ey*y, 0)]
        err = max_error(u, expected, 1e-12, "displacement")
        serr = max_error(stress, [1000, 0, 4e5*shear] * len(CELLS), 1e-6, "stress")
        print(f"{model} max_displacement={err:.4g} max_stress={serr:.4g}")


def thermal_patches(run):
    u, stress, temperature = run("thermal_free", CASES / "thermal.yaml", scalar=False)
    require(temperature is not None, "free expansion requires a temperature field")
    terr = max_error(temperature, [60] * len(POINTS), 1e-10, "uniform temperature")
    expected = [v for x, y in POINTS for v in (0.0004*x, 0.0004*y, 0)]
    err = max_error(u, expected, 1e-12, "free thermal displacement")
    serr = max_error(stress, [0] * (3*len(CELLS)), 1e-6, "free thermal stress")
    print(f"thermal_free max_temperature={terr:.4g} max_displacement={err:.4g} max_stress={serr:.4g}")

    # k grad(T) dot n = 100 at x=2, so T = 20 + 5x. Fix every displacement
    # to isolate the thermal stress from any mechanically induced strain.
    heat = dict(conductivity=20, expansion=1e-5, reference=20,
                dirichlet=[[0, 0, 20], [7, 0, 20]], flux=[[2, 3, 100], [3, 4, 100]])
    fixed = dict(model="plane_stress", young=1e6, poisson=0.25, points=POINTS, cells=CELLS,
                 dirichlet=[[i, d, 0] for i in range(len(POINTS)) for d in (0, 1)], thermal=heat)
    u, stress, temperature = run("thermal_fixed", fixed, scalar=False)
    require(temperature is not None, "restrained expansion requires a temperature field")
    exact = [20 + 5*x for x, y in POINTS]
    terr = max_error(temperature, exact, 1e-10, "linear temperature")
    err = max_error(u, [0] * (3*len(POINTS)), 1e-12, "fixed displacement")
    expected = []
    for cell in CELLS:
        mean = sum(exact[i] for i in cell) / len(cell)
        sigma = -1e6/(1-0.25) * 1e-5 * (mean-20)
        expected.extend([sigma, sigma, 0])
    serr = max_error(stress, expected, 1e-6, "restrained thermal stress")
    print(f"thermal_fixed max_temperature={terr:.4g} max_displacement={err:.4g} max_stress={serr:.4g}")
    run("thermal_plane_strain", dict(fixed, model="plane_strain"), reject=True)


def manufactured(n):
    """Solve -2 Δu = -8 with the trace of u = x² + y² on the unit square."""
    # Mirror alternate tiles so that both neighbors share the split vertical edge.
    ids, cells = {}, []
    for j in range(n):
        for i in range(n // 2):
            tile = []
            for x, y in POINTS:
                p = ((2*i + (2 - x if i % 2 else x)) / n, (j + y) / n)
                tile.append(ids.setdefault(p, len(ids)))
            cells.extend([[tile[a] for a in cell] for cell in CELLS])
    boundary = [[i, 0, x*x + y*y] for (x, y), i in ids.items() if x in (0, 1) or y in (0, 1)]
    return dict(model="poisson", conductivity=2, source=[-8], points=list(ids),
                cells=cells, dirichlet=boundary)


def gradient_error(points, cells, gradient):
    # For u = x² + y² the squared error is quadratic. The three edge
    # midpoints of each integration triangle give its exact mean.
    integral = 0
    for i, cell in enumerate(cells):
        gx, gy, gz = gradient[3*i:3*i+3]
        a = points[cell[0]]
        for j in range(2, len(cell)):
            b, c = points[cell[j-1]], points[cell[j]]
            area = abs((b[0]-a[0])*(c[1]-a[1]) - (c[0]-a[0])*(b[1]-a[1])) / 2
            for p, q in ((a, b), (b, c), (c, a)):
                integral += area/3 * ((gx-p[0]-q[0])**2 + (gy-p[1]-q[1])**2 + gz**2)
    return math.sqrt(integral)


def convergence(run):
    previous = None
    for n in (8, 16, 32):
        case = manufactured(n)
        points, cells = case["points"], case["cells"]
        u, gradient, _ = run(f"refine_{n}", case)
        errors = [(v - x*x - y*y)**2 for v, (x, y) in zip(u, points) if 0 < x < 1 and 0 < y < 1]
        rms = math.sqrt(sum(errors) / len(errors))
        l2 = gradient_error(points, cells, gradient)
        require(rms > 0 and l2 > 0, "expected nonzero errors on the distorted mesh")
        print(f"n={n} cells={len(cells)} interior_rms={rms:.6g} gradient_l2={l2:.6g}")
        if previous:
            p = math.log2(previous[0] / rms)
            q = math.log2(previous[1] / l2)
            print(f"orders interior_rms={p:.4f} gradient_l2={q:.4f}")
            require(p > 1.8 and q > 0.9, f"insufficient convergence at n={n}")
        previous = rms, l2
    require(rms < 2e-4 and l2 < 0.03, "fine-grid errors exceed tolerance")


def rejections(run):
    base = dict(model="poisson", conductivity=2, points=POINTS, cells=CELLS,
                dirichlet=[[0, 0, 1], [7, 0, -2]])
    for label, change in (
        ("crossed", dict(cells=[[0, 6, 1, 5, 7], *CELLS[1:]])),
        ("duplicate_cell", dict(cells=[*CELLS, CELLS[0][::-1]])),
        ("unused_point", dict(points=[*POINTS, (0.5, 0.5)])),
        ("internal_load", dict(traction=[[1, 6, 3]])),
        ("free_constant", dict(dirichlet=[])),
        ("duplicate", dict(dirichlet=[*base["dirichlet"], [0, 0, 1]])),
        ("zero_k", dict(conductivity=0)),
    ):
        run(label, dict(base, **change), reject=True)
    run("free_rotation", dict(model="plane_stress", young=1e6, poisson=0.25, points=POINTS,
                              cells=CELLS, dirichlet=[[0, 0, 0], [0, 1, 0]]), reject=True)
    # Each triangle is valid and the fan is edge-connected. The last
    # vertex either hangs on the first edge or takes the fan past one turn.
    for label, last in (("hanging", (0.5, 0)), ("overlap", (1, 1))):
        fan = dict(base, points=[(0, 0), (1, 0), (0, 1), (-1, 0), (0, -1), last],
                   cells=[[0, i, i+1] for i in range(1, 5)], dirichlet=[[0, 0, 1]])
        run(label, fan, reject=True)
    yaml = (CASES / "poisson.yaml").read_text()
    run("duplicate_key", yaml + "\nconductivity: 2\n", reject=True)
    run("extra_document", yaml + "\n---\n{}\n", reject=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    executable = parser.parse_args().executable.resolve()
    with tempfile.TemporaryDirectory(prefix="verify-vem-") as work:
        def run(label, case, scalar=True, reject=False):
            path = case
            if isinstance(case, (dict, str)):
                path = Path(work) / f"{label}.yaml"
                path.write_text(case if isinstance(case, str) else json.dumps(case))
            output = Path(work) / f"{label}.vtu"
            result = subprocess.run([executable, path, output], cwd=work, text=True,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30)
            if reject:
                require(result.returncode > 0 and "eonsim-vem:" in result.stdout and not output.exists(),
                        f"{label} expected a clean rejection, got {result.returncode} {result.stdout}")
                print(f"rejected {label}")
                return
            require(result.returncode == 0, f"{label} failed: {result.stdout}")
            if isinstance(case, dict):
                fields = read_vtu(output, case["points"], case["cells"], scalar)
                for i, k, value in case["dirichlet"]:
                    require(fields[0][i*(1 if scalar else 3)+k] == value, "inexact prescribed value")
                if "thermal" in case:
                    for i, _, value in case["thermal"]["dirichlet"]:
                        require(fields[2][i] == value, "inexact prescribed temperature")
                return fields
            return read_vtu(output, POINTS, CELLS, scalar)

        patches(run)
        thermal_patches(run)
        convergence(run)
        rejections(run)


if __name__ == "__main__":
    main()

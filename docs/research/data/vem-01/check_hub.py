"""Read one or more hub-*.vtu results. Run without arguments to check all three."""
import json
import math
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

ROOT = Path.cwd()


def check(ok, info):
    if not ok:
        raise ValueError(info)


def error(a, b):
    check(len(a) == len(b), "array length mismatch")
    return max(abs(x-y) for x, y in zip(a, b))


def cook(case, u, stress):
    pts, cells = case["points"], case["cells"]
    E, nu = case["young"], case["poisson"]
    load = moment = work = 0.
    mid = None
    for i, j, tx, ty in case["traction"]:
        a, b = pts[i], pts[j]
        fy = ty * math.dist(a, b)
        load += fy
        moment += fy * (a[0]+b[0])/2
        work += fy * (u[3*i+1]+u[3*j+1])/2
        if min(a[1], b[1]) <= 52 <= max(a[1], b[1]):
            t = (52-a[1])/(b[1]-a[1])
            mid = (1-t)*u[3*i+1]+t*u[3*j+1]

    # Affine test displacements (x,0) and (0,x) produce no stabilization.
    # Original left-edge x coordinates are within 2e-8 of zero.
    sx = shear = projected = 0.
    for k, c in enumerate(cells):
        area = sum(pts[i][0]*pts[j][1]-pts[j][0]*pts[i][1]
                   for i, j in zip(c, c[1:]+c[:1]))/2
        check(area > 0, f"unexpected input winding at {k}")
        xx, yy, xy = stress[3*k:3*k+3]
        sx += xx*area
        shear += xy*area
        projected += area/E * (xx*xx+yy*yy-2*nu*xx*yy+2*(1+nu)*xy*xy)
    balance = max(abs(sx), abs(shear-moment))/abs(moment)
    print(f"Cook load_y={load:.12g} moment={moment:.12g} mean_uy={work/load:.12g} "
          f"uy_at_y52_interpolated={mid:.12g} external_work={work:.12g} "
          f"projected_work={projected:.12g} int_xx={sx:.12g} int_xy={shear:.12g} "
          f"relative_affine_balance={balance:.4g}")
    check(abs(load-1600) < 1e-4 and abs(moment-76800) < .01, "invalid Cook loading")
    tip = min(range(len(pts)), key=lambda i: math.dist(pts[i], (48, 60)))
    uy = u[3*tip+1]
    print(f"Cook tip_uy={uy:.14g}")
    check(abs(uy-0.1804666412750788) < 1e-9, "independent Cook comparison")
    check(mid > 0 and 0 < projected <= work*(1+1e-8), "Cook deflection or energy sign")
    check(balance < 1e-7, "Cook virtual work imbalance")


def verify(path):
    case = json.loads((path.with_suffix(".yaml")).read_text())
    pts, cells = case["points"], case["cells"]
    piece = ET.parse(path).find("UnstructuredGrid/Piece")

    def field(section, name, components, count):
        filt = f"[@Name='{name}']" if name else ""
        el = piece.find(f"{section}/DataArray{filt}")
        check(int(el.get("NumberOfComponents", "1")) == components, name)
        a = list(map(float, el.text.split()))
        check(len(a) == count*components and all(map(math.isfinite, a)), name)
        return a

    n, m = len(pts), len(cells)
    check(error(field("Points", "", 3, n), [v for x, y in pts for v in (x,y,0)]) < 1e-12, "mesh")
    check(field("Cells", "types", 1, m) == [7]*m, "expected polygon cells")
    offsets = field("Cells", "offsets", 1, m)
    conn = field("Cells", "connectivity", 1, sum(map(len, cells)))
    start = 0
    for k, c in enumerate(cells):
        end = start+len(c)
        check(offsets[k] == end and set(conn[start:end]) == set(c), f"connectivity {k}")
        start = end
    scalar = case["model"] == "poisson"
    dim = 1 if scalar else 3
    u = field("PointData", "u" if scalar else "displacement", dim, n)
    s = field("CellData", "gradient" if scalar else "stress", 3, m)
    bc = max(abs(u[dim*i+d]-v) for i,d,v in case["dirichlet"])
    print(f"{path.stem} nodes={n} polygons={m} max_dirichlet_error={bc:.4g}")
    check(bc < 1e-12, "Dirichlet values")
    if scalar:
        # Ideal unit square. The original mesh deviates by up to 5e-10.
        eu = error(u, [x for x, y in pts])
        eg = error(s, [1, 0, 0]*m)
        print(f"Poisson ideal_square_max_u_error={eu:.6g} max_gradient_error={eg:.6g}")
        check(eu < 2e-9 and eg < 2e-8, "Poisson patch failed")
    elif path.stem == "hub-cook":
        cook(case, u, s)
    else:
        exact = [v for x, y in pts for v in (0.0005*x, -0.00015*y, 0)]
        eu = error(u, exact)
        es = error(s, [100, 0, 0]*m)
        print(f"Nonconvex static patch max_u_error={eu:.6g} max_stress_error={es:.6g}")
        check(eu < 1e-11 and es < 1e-6, "nonconvex patch failed")


if __name__ == "__main__":
    paths = sys.argv[1:] or [ROOT / f"hub-{s}.vtu" for s in ("poisson", "cook", "nonconvex")]
    for path in paths:
        verify(Path(path))

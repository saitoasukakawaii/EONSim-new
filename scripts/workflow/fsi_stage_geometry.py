"""B80 stage geometry and pressure test diagnostics, never a MASS_LIMITS authority."""
import json
from pathlib import Path
import sys

import numpy as np

from closure_actual import monitor
from fsi_evidence import read, require, sha256
from fsi_external import TOOLS, module
from fsi_weak_bundle import PHYSICS


def cell_rates(x, velocity):
    """Compare derivative of positive volume with flux through oriented faces."""
    require(x.shape == velocity.shape and x.shape[1:] == (4, 3), "Tet4 layout")
    x, velocity = (np.asarray(a, dtype=np.longdouble) for a in (x, velocity))
    a, b, c = (x[:, i]-x[:, 0] for i in (1, 2, 3))
    da, db, dc = (velocity[:, i]-velocity[:, 0] for i in (1, 2, 3))

    def triple(u, v, w):
        return np.sum(u*np.cross(v, w), axis=1)

    det = triple(a, b, c)
    require(np.isfinite(det).all() and np.all(det != 0), "degenerate stage")
    rate = np.sign(det)*(triple(da, b, c)+triple(a, db, c)+triple(a, b, dc))/6
    flux = np.zeros_like(rate)
    for i, j, k, opposite in ((0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 3, 1), (1, 2, 3, 0)):
        normal = np.cross(x[:, j]-x[:, i], x[:, k]-x[:, i])
        inward = np.sum(normal*(x[:, opposite]-x[:, i]), axis=1) > 0
        normal[inward] *= -1
        flux += np.sum(normal*(velocity[:, i]+velocity[:, j]+velocity[:, k]), axis=1)/6
    require(np.isfinite(rate).all() and np.isfinite(flux).all(), "nonfinite stage")
    return rate, flux


def swept_balance(start, end):
    """Volume change and swept face flux for a linear Tet4 path on [0,1].

    A cubic signed determinant with strictly same-sign Bernstein coefficients
    cannot vanish. Reject uncertified paths, even if both endpoints look valid.
    Quadratic face flux is integrated exactly by Simpson quadrature.
    """
    x, y = (np.asarray(a, dtype=np.longdouble) for a in (start, end))
    require(x.shape == y.shape and x.ndim == 3 and x.shape[1:] == (4, 3), "Tet4 path")
    a, b, c = (x[:, i]-x[:, 0] for i in (1, 2, 3))
    u, v, w = (y[:, i]-y[:, 0] for i in (1, 2, 3))

    def det(p, q, r):
        return np.sum(p*np.cross(q, r), axis=1)

    first, last = det(a, b, c), det(u, v, w)
    one = det(u, b, c)+det(a, v, c)+det(a, b, w)
    two = det(a, v, w)+det(u, b, w)+det(u, v, c)
    coeff = np.stack((first, one/3, two/3, last))
    require(np.isfinite(coeff).all() and np.all(np.sign(first)*coeff > 0),
            "uncertified Tet4 path orientation")
    dx = y-x
    f0, fm, f1 = (cell_rates(z, dx)[1] for z in (x, x+dx/2, y))
    return (abs(last)-abs(first))/6, (f0+4*fm+f1)/6


def stage(weak, data, state, rhs, physics, sign):
    # Use the actual generalized-alpha lift, not an interpolation of VTU endpoints.
    rows = data["free_row"][np.unique(data["fluid_tets"]), 3]
    selected = np.unique(rows[rows >= 0])
    require(selected.size > 0, "missing pressure space")
    assembled = np.zeros_like(rhs)
    totals = np.zeros(6, dtype=np.longdouble)
    peak = np.longdouble(0)
    cells = 0
    for batch in weak.make_batches(data, state, physics, 4096):
        if batch.kind != "fluid_tets":
            continue
        cells += len(batch.nodes)
        x, _, _, (_, ref, factor, _) = batch.args
        d = batch.local[:, :, 4:7]
        w = (d-ref)*factor
        u = batch.local[:, :, :3]
        rate, mesh_flux = cell_rates(x+d, w)
        _, relative = cell_rates(x+d, u-w)
        _, absolute = cell_rates(x+d, u)
        peak = max(peak, np.max(abs(rate-mesh_flux)))
        totals[:4] += [a.sum() for a in (rate, mesh_flux, relative, absolute)]
        for name, cols, term in batch.apply(batch.local, split=True):
            if name in ("continuity", "pspg"):
                weak.scatter(assembled, batch.test[:, :, cols], term)
                totals[4 if name == "continuity" else 5] += term.sum(dtype=np.longdouble)
    require(cells == len(data["fluid_tets"]), "incomplete domain")
    error = assembled[selected]-int(sign)*rhs[selected]
    require(np.isfinite(error).all(), "nonfinite pressure residual")
    return dict(cells=cells, pressure_rows=len(selected), constrained=int((rows < 0).sum()),
                constant_test=bool(np.all(rows >= 0)), volume_rate=float(totals[0]),
                mesh_flux=float(totals[1]), relative_flux=float(totals[2]),
                absolute_flux=float(totals[3]), geometric_peak=float(peak),
                ale_defect=float(totals[0]+totals[2]-totals[3]),
                continuity_minus_faces=float(totals[4]-totals[3]), pspg_sum=float(totals[5]),
                pressure_linf=float(abs(error).max()), pressure_l2=float(np.linalg.norm(error)))


def main(raw, bundle, settings, receipt):
    import csv
    bound = read(receipt)
    require(bound["status"] == "PASS" and bound["arm"] == "B" and bound["step"] == 80
            and bound["capture_manifest"] == sha256(raw/"archive.sha256"), "parent audit")
    require(sha256(settings) == "156646db54bd9796e9e891c69e5feeaeed5782088f0e01bacd076199957be633"
            and sha256(bundle) == "1ebb02efef27b995a4f19542d12cee3679e99bb453bcc785533fb7b7bf050211",
            "unregistered B80 inputs")
    spec = read(settings)
    for rank in range(32):
        with (raw/f"correction.step-80.attempt-1.rank-{rank}.meta.csv").open() as stream:
            item, = csv.DictReader(stream)
        require(int(item["rank"]) == rank and int(item["step"]) == 80 and
                all(float(item[k]) == spec["physics"][k] for k in PHYSICS), "stage metadata")
    weak = module(Path(__file__).resolve().parents[2]/TOOLS/"fsi-qual-01/weak-form/verify.py",
                  "qual01_weak")
    p = weak.weak.Physics(**spec["physics"])
    data, _ = weak.bundle(bundle, 288326, spec["expected_counts"])
    count = len(bound["corrections"])+1
    require(count > 1, "missing trajectory")
    states, residuals = [monitor(raw/f"snes-{key}.petsc", count) for key in ("state", "residual")]
    result = [stage(weak, data, state, rhs, p, spec["protocol"]["rhs_sign"])
              for state, rhs in zip(states, residuals)]
    print(json.dumps(dict(scope="B80_instantaneous_only", parent=sha256(receipt), stages=result),
                     allow_nan=False))


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))

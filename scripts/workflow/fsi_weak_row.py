"""Offline Decimal replay of a pure wall row. Never issues qualification evidence."""

import argparse
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path

import numpy as np

from fsi_evidence import read, require, sha256
from fsi_external import TOOLS, module


def dec(value):
    return Decimal.from_float(float(value))


def cofactor(a):
    return [[a[i-2][j-2]*a[i-1][j-1] - a[i-2][j-1]*a[i-1][j-2]
             for j in range(3)] for i in range(3)]


def determinant(a, cof):
    return sum(x*y for x, y in zip(a[0], cof[0]))


def incremental_m94(gradient, young, poisson):
    """Diagnostic FP64 first Piola stress from G=F-I, without forming det(F)-1.

    For C=cof(F)-I and j=det(F)-1, write P=iso*(G-C)+q*(I+C).
    This keeps the hydrostatic cancellation out of the order-one terms.
    """
    g = np.asarray(gradient, dtype=float)
    require(g.shape == (3, 3) and np.isfinite(g).all(), "M94 gradient")
    require(math.isfinite(young) and young > 0 and -1 < poisson < .5, "M94 material")
    g = g.tolist()
    minor = cofactor(g)
    axes = range(3)
    trace = math.fsum(g[i][i] for i in axes)
    j = math.fsum([trace, *(minor[i][i] for i in axes), determinant(g, minor)])
    require(math.isfinite(j) and j > -1, "M94 inverted or degenerate")
    iso = young/(2*(1+poisson))*(1+j)**(-2/3)
    excess = 2*trace + math.fsum(x*x for row in g for x in row)
    q = (young/(3*(1-2*poisson))*j + iso*(j-excess/3))/(1+j)
    result = np.empty((3, 3))
    for i in axes:
        for k in axes:
            c = (trace if i == k else 0) - g[k][i] + minor[i][k]
            result[i, k] = iso*(g[i][k]-c) + q*((i == k)+c)
    require(np.isfinite(result).all(), "nonfinite M94 stress")
    return result


def element(x, d, acceleration, local, component, young, poisson, density, rounding=0):
    """Reference gradients from edge cofactors, M94 from F and J directly."""
    axes = range(3)
    edges = [[x[i][j]-x[0][j] for j in axes] for i in (1, 2, 3)]
    cof = cofactor(edges)
    det = determinant(edges, cof)
    require(det != 0, "degenerate wall cell")
    g = [[v/det for v in row] for row in cof]
    g.insert(0, [-sum(column) for column in zip(*g)])
    f = [[int(i == j) + sum((d[k][i]-d[0][i])*g[k][j] for k in (1, 2, 3))
          for j in axes] for i in axes]
    if rounding >= 2:
        # Replicate the scaled Tet4 metric, then hold the material at 60 digits.
        e = [[float(v) for v in row] for row in edges]
        size = max(abs(v) for row in e for v in row)
        e = [[v/size for v in row] for row in e]
        c = cofactor(e)
        z = e[0][0]*c[0][0]+e[0][1]*c[0][1]+e[0][2]*c[0][2]
        g = [[dec(v/(z*size)) for v in row] for row in c]
        g.insert(0, [dec(-float(a)-float(b)-float(c)) for a,b,c in zip(*g)])
        det = dec(z*size*size*size/6)*6
        def gradient(i,j):
            if rounding == 2:
                return sum(d[k][i]*g[k][j] for k in range(4))
            acc = 0.
            for k in range(4):
                acc += float(d[k][i])*float(g[k][j])
            return dec(acc)
        f = [[int(i==j)+gradient(i,j) for j in axes] for i in axes]
    cof = cofactor(f)
    jac = determinant(f, cof)
    require(jac > 0, "inverted wall cell")
    mu = young/(2*(1+poisson))
    bulk = young/(3*(1-2*poisson))
    iso = mu*(-2*jac.ln()/3).exp()
    i1 = sum(v*v for row in f for v in row)
    pressure = (bulk*(jac-1)-iso*i1/3)/jac
    internal = sum(g[local][j]*(iso*f[component][j]+pressure*cof[component][j]) for j in axes)
    inertia = density*(sum(acceleration)+acceleration[local])/20
    return abs(det)*inertia/6, abs(det)*internal/6


def relative_stage(values, anchor, h, af, q):
    """Stage difference formed before rounding the absolute stage."""
    d, old, rate, velocity = (float(x)-float(y) for x, y in zip(values, anchor))
    return dec(math.fsum((d, h*(af-q)*old, af*h*h*(.5-q)*rate, q*h*velocity)))


def replay(data, state, rhs, p, protocol, row, rounding=0, *, stage_fp64=None,
           relative=None, contributions=None):
    require(relative is None or (rounding == 3 and stage_fp64 is not False
                                 and relative in ("after", "before")),
            "relative diagnostics require rounded stage and gradient")
    if stage_fp64 is None:
        stage_fp64 = bool(rounding)
    require(0 <= row < len(state), "invalid row")
    node, slot = map(int, data["representative"][row])
    require(7 <= slot <= 9 and not data["interface"][node],
            "pure wall rows only; interface rows also require fluid and face terms")
    require(protocol.residual_atol == 2e-12 and protocol.residual_rtol == 2048*np.finfo(float).eps,
            "changed residual gate")
    cells, indices = np.where(data["solid_tets"] == node)
    require(len(cells), "missing wall support")
    with localcontext() as ctx:
        ctx.prec = 60
        h, af, am, gamma, q = map(dec, (p.dt, p.alpha_f, p.alpha_m, p.gamma, p.wall_beta_over_gamma))
        material = tuple(map(dec, (p.solid_young, p.solid_poisson, p.solid_density)))
        inertia = internal = scale = Decimal(0)
        for cell, local in zip(cells, indices):
            nodes = data["solid_tets"][cell]
            x = [[dec(t) for t in point] for point in data["xyz"][nodes]]
            d, a, anchors = [], [], []
            for n in nodes:
                disp = []
                for j in range(3):
                    root = data["free_row"][n, 7+j]
                    v = dec(state[root]) if root >= 0 else Decimal(0)
                    old = dec(data["previous"][n, 7+j])
                    rate = dec(data["solid_acceleration"][n, j])
                    disp.append(dec(data["solid_displacement"][n, j]) + h*(af-q)*old
                                + af*h*h*(Decimal("0.5")-q)*rate + q*h*v)
                    if stage_fp64:
                        dt, alpha, beta_ratio = map(float, (h, af, q))
                        disp[-1] = dec(float(data["solid_displacement"][n,j])
                                       + dt*(alpha-beta_ratio)*float(old)
                                       + alpha*dt*dt*(.5-beta_ratio)*float(rate)
                                       + dt*beta_ratio*float(v))
                    if relative == "before":
                        values = (data["solid_displacement"][n, j], old, rate, v)
                        if not d:
                            anchors.append(values)
                        disp[-1] = relative_stage(values, anchors[j], dt, alpha, beta_ratio)
                    if j == slot-7:
                        a.append((v-old-af*h*(1-gamma/am)*rate)*am/(af*gamma*h))
                d.append(disp)
            if relative == "after":
                d = [[dec(float(v)-float(ref)) for v, ref in zip(point, d[0])] for point in d]
            mass, stress = element(x, d, a, local, slot-7, *material, rounding)
            if contributions is not None:
                contributions[int(cell)] = (mass, stress)
            inertia += mass
            internal += stress
            scale += abs(mass)+abs(stress)
        error = inertia + internal - int(protocol.rhs_sign)*dec(rhs[row])
        cap = dec(protocol.residual_atol)+dec(protocol.residual_rtol)*scale
        return dict(scope="diagnostic_only", row=row, node=node, slot=slot, cells=len(cells),
                    inertia=str(inertia), m94=str(internal), signed_error=str(error),
                    limit=str(cap), ratio=str(abs(error)/cap), exceeds=abs(error) > cap)


def order_effects(base, stage, metric, both):
    """Signed changes in residual units, not error bounds."""
    with localcontext() as ctx:
        ctx.prec = 60
        b, s, m, sm = map(Decimal, (base, stage, metric, both))
        return dict(stage_first=str(s-b), metric_after_stage=str(sm-s),
                    metric_first=str(m-b), stage_after_metric=str(sm-m),
                    interaction=str((sm-m)-(s-b)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("bundle", "capture", "settings"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--row", type=int, required=True)
    args = parser.parse_args()
    paths = dict(bundle=args.bundle, capture=args.capture, settings=args.settings)
    hashes = {key: sha256(path) for key, path in paths.items()}
    weak = module(Path(__file__).resolve().parents[2] / TOOLS / "fsi-qual-01/weak-form/verify.py",
                  "qual01_weak")
    settings = read(args.settings)
    state, rhs, _, _ = weak.read_capture(args.capture)
    data, _ = weak.bundle(args.bundle, len(state), settings["expected_counts"])
    summary = replay(data, state, rhs, weak.weak.Physics(**settings["physics"]),
                     weak.Protocol(**settings["protocol"]), args.row)
    # Each diagnostic changes only the indicated arithmetic and its predecessors.
    summary["cumulative_signed_error"] = {
        name: replay(data, state, rhs, weak.weak.Physics(**settings["physics"]),
                     weak.Protocol(**settings["protocol"]), args.row, mode)["signed_error"]
        for mode, name in enumerate(("stage", "metric", "gradient"), 1)}
    # Compare stage-first and metric-first using the same four corners.
    # Keep the original decision exclusively on the unrounded replay.
    metric_only = replay(data, state, rhs, weak.weak.Physics(**settings["physics"]),
                         weak.Protocol(**settings["protocol"]), args.row, 2, stage_fp64=False)
    summary["metric_only_signed_error"] = metric_only["signed_error"]
    summary["order_effects"] = order_effects(
        summary["signed_error"], summary["cumulative_signed_error"]["stage"],
        metric_only["signed_error"], summary["cumulative_signed_error"]["metric"])
    # Same FP64 metric/gradient path and high-precision constitutive law.
    # Subtract the common reference, never use these changes to accept the RHS.
    summary["candidate_minus_reference"] = {}
    with localcontext() as ctx:
        ctx.prec = 60
        reference = Decimal(summary["signed_error"])
        for label, mode in (("absolute", None), ("subtract_after", "after"),
                            ("subtract_before", "before")):
            candidate = replay(data, state, rhs, weak.weak.Physics(**settings["physics"]),
                               weak.Protocol(**settings["protocol"]), args.row, 3, relative=mode)
            summary["candidate_minus_reference"][label] = str(
                Decimal(candidate["signed_error"])-reference)
    require(all(sha256(path) == hashes[key] for key, path in paths.items()), "changed input")
    print(json.dumps(dict(summary, inputs_sha256=hashes), allow_nan=False))
    return int(summary["exceeds"])


if __name__ == "__main__":
    raise SystemExit(main())

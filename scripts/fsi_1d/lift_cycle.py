"""Algebraic lifts for inspecting offline vector predictions, not FSI restart files."""
import numpy as np
from scipy.spatial import cKDTree

from .full_cycle import interp_grid
from .periodic import check


def unit(x):
    return x/np.maximum(1e-12, np.linalg.norm(x, axis=1, keepdims=True))


def coefficients(grid, x):
    distance, ids = cKDTree(grid[:, 2:5]).query(x, k=4)
    w = 1/(distance**2+1e-7)
    w /= w.sum(1, keepdims=True)

    def average(b):
        return np.einsum("ij,ijk->ik", w, b[ids])

    axis = unit(average(grid[:, 5:8]))
    r = x-average(grid[:, 2:5])
    r -= np.sum(r*axis, axis=1, keepdims=True)*axis
    return average, axis, unit(r)


def radial(A, rate):
    R = np.sqrt(A/np.pi)
    return R, rate/(2*np.pi*R)


def lift(mesh, x, w, solid, clamp, grid, ids, first, fsi):
    """Use only the C1 state, never a later observed field."""
    with np.load(mesh/"fluid.npz") as fluid:
        boundary = [fsi["inlet"]["tag"]]+[a["tag"] for a in fsi["domains"]["rcr_outlets"]]
        caps = np.unique(np.concatenate([fluid[f"f{k}"].ravel() for k in boundary]))
    distance, matches = cKDTree(solid).query(x[w])
    check(np.max(distance) < 1e-9, "Unmatched material interface")
    fluid_avg, tangent, radial_f = coefficients(grid, x)
    solid_avg, _, radial_s = coefficients(grid, solid)
    # A wall-distance profile is zero on the actual surface even for eccentric cuts.
    distance = cKDTree(x[w]).query(x)[0]
    base = interp_grid(grid, ids, first)
    R, speed = radial(base[:, 0], base[:, 3])
    frac = np.clip(1-distance/fluid_avg(R[:, None])[:, 0], 0, 1)[:, None]
    shape = 2*(1-frac**2)

    def evaluate(stations):
        target = interp_grid(grid, ids, stations)
        r, v = radial(target[:, 0], target[:, 3])
        mean = target[:, 1]/target[:, 0]-base[:, 1]/base[:, 0]
        table = np.c_[r-R, v-speed, mean, target[:, 2]-base[:, 2]]
        wall = solid_avg(table)
        wall[clamp] = 0
        dd, dv = radial_s*wall[:, :1], radial_s*wall[:, 1:2]
        f = fluid_avg(table)
        du = tangent*shape*f[:, 2:3]+radial_f*frac*f[:, 1:2]
        du[caps] = 0
        du[w] = dv[matches]
        check(np.max(abs(du[w]-dv[matches])) < 1e-13 and np.max(abs(du[caps])) < 1e-12,
              "Lift violates cap or interface constraint")
        return du, f[:, 3], dd, dv

    return evaluate


def weights(x, tet):
    """P1 lumped mass in the reference configuration."""
    result = np.zeros(len(x))
    for start in range(0, len(tet), 100000):
        t = tet[start:start+100000]
        a = x[t]
        v = abs(np.linalg.det(a[:, 1:]-a[:, :1]))/24
        result += np.bincount(t.ravel(), np.repeat(v, 4), minlength=len(x))
    check(result.min() > 0, "Unconnected mesh node")
    return result/result.sum()


def rms(a, w):
    """Lumped or station RMS. Euclidean norm per vector sample."""
    return float(np.sqrt(w@np.sum(np.square(a.reshape(len(w), -1)), axis=1)))

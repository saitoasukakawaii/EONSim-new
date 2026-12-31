"""Harmonic initial velocities on a loaded reference geometry. All units SI."""
import numpy as np
from scipy.spatial import cKDTree
from scipy.special import jve


def coefficients(samples, harmonics, period):
    """Samples on a uniform grid starting at the initial phase, excluding T."""
    x = np.asarray(samples, float)
    if (x.ndim != 2 or not np.isfinite(x).all() or not np.isfinite(period)
            or period <= 0 or not 0 < harmonics < x.shape[1]/2):
        raise ValueError("Invalid periodic station samples")
    k = np.arange(1, harmonics+1)
    return (2*np.fft.rfft(x, axis=1)[:, k]/x.shape[1], 2*np.pi*k/period)


def womersley(flow, radius, fraction, period, rho=1060., viscosity=.004, harmonics=24):
    """Axial velocity table at t=0 for station-wise Q(t) and equivalent radii.

    The plus-i-omega convention uses z^2=-i alpha^2. The denominator is
    J0(z)-2 J1(z)/z = -J2(z); scaled Bessel functions avoid overflow.
    """
    flow = np.asarray(flow, float)
    q, omega = coefficients(flow, harmonics, period)
    r, s = np.asarray(radius, float), np.asarray(fraction, float)
    if (r.shape != (len(flow),) or s.ndim != 1 or not np.isfinite(r).all()
            or not np.isfinite(s).all() or not np.isfinite([rho, viscosity]).all()
            or min(r.min(), rho, viscosity) <= 0 or s.min() < 0 or s.max() > 1):
        raise ValueError("Invalid radius, radial coordinate or fluid")
    # Match the requested Q(0) exactly. The unresolved tail uses the DC shape.
    result = (flow[:, 0]-q.real.sum(1))[:, None]*2*(1-s*s)
    for i, w in enumerate(omega):
        z = r[:, None]*np.sqrt(-1j*rho*w/viscosity)
        ratio = (jve(0, z*s)*np.exp((s-1)*abs(z.imag))-jve(0, z))/jve(2, z)
        ratio[abs(z[:, 0]) < 1e-3] = 2*(1-s*s)
        result += (q[:, i, None]*ratio).real
    result[:, s == 1.] = 0.
    if not np.isfinite(result).all():
        raise ValueError("Nonfinite Womersley reconstruction")
    return result/(np.pi*r[:, None]**2)


def radial_motion(area, period, harmonics=20):
    """Normal speed and acceleration from the equivalent radius time series."""
    a = np.asarray(area, float)
    if not np.all(a > 0):
        raise ValueError("Nonpositive 1D area")
    z, w = coefficients(np.sqrt(a/np.pi), harmonics, period)
    return np.column_stack([(z*(1j*w)**d).real.sum(1) for d in (1, 2)])


def nodal_normals(x, triangles):
    f = np.asarray(triangles)
    a, b, c = x[f].transpose(1, 0, 2)
    area = np.cross(b-a, c-a)/6.
    w = np.zeros_like(x, dtype=float)
    for column in f.T:
        np.add.at(w, column, area)
    return w


def wall_motion(x, wall, fixed, estimate, volume_rate, taper):
    """Match inlet minus outlet flux by a weighted normal correction on free nodes."""
    normal = nodal_normals(x, wall)
    weight = np.linalg.norm(normal, axis=1)
    movable = (weight > 0) & ~fixed
    weight[~movable] = 0.
    factor = np.where(movable, taper, 0.)
    if (not np.isfinite(estimate).all() or not np.isfinite(volume_rate)
            or not np.all((factor >= 0) & (factor <= 1)) or not weight@factor > 0):
        raise ValueError("No usable wall motion")
    correction = (volume_rate-weight@(factor*estimate[:, 0]))/(weight@factor)
    speed = (estimate[:, 0]+correction)*factor
    accel = estimate[:, 1]*factor
    direction = normal/np.maximum(weight[:, None], 1e-30)
    v = speed[:, None]*direction
    a = accel[:, None]*direction
    if abs(np.sum(v*normal)-volume_rate) > 1e-14:
        raise ValueError("Incompatible wall trace")
    return v, a, float(correction)


def extend_motion(x, solid, inner, clamps, shared, trace, graph, fixed, smooth_steps=25):
    """Smoothly extend the trace through the wall and into the ALE domain."""
    error, mapping = cKDTree(x[shared]).query(solid[inner])
    if (len(inner) != len(shared) or error.max() > 1e-12 or len(np.unique(mapping)) != len(inner)
            or np.any(trace[fixed]) or not np.isfinite(trace).all()):
        raise ValueError("Nonmatching motion trace or nonzero clamp")
    corresponding = shared[mapping]
    distance, near = cKDTree(solid[inner]).query(solid, k=min(8, len(inner)))
    weights = 1/(1e-10+distance**2)
    weights /= weights.sum(1)[:, None]
    wall = np.einsum("ij,ijk->ik", weights, trace[corresponding[near]])
    wall[inner] = trace[corresponding]
    wall[clamps] = 0.
    if not np.array_equal(wall[inner], trace[corresponding]):
        raise ValueError("Fixed ring incompatible with trace")
    mesh = trace.copy()
    frozen = fixed.copy()
    frozen[shared] = True
    scale = np.asarray(graph.sum(axis=1)).reshape(-1, 1)
    if np.any(scale <= 0):
        raise ValueError("Isolated ALE vertex")
    for _ in range(smooth_steps):
        mesh = (graph@mesh)/scale
        mesh[frozen] = trace[frozen]
    return mesh, wall


def write_motion(path, x, mesh, y, wall, inner):
    """Write once per joined coordinate. The reference displacement is zero."""
    mask = np.ones(len(y), bool)
    mask[inner] = False
    values = np.vstack([np.column_stack([x, mesh]), np.column_stack([y[mask], wall[mask]])])
    if values.shape[1] != 9 or not np.isfinite(values).all():
        raise ValueError("Invalid motion table")
    np.savetxt(path, values, fmt="%.17g")

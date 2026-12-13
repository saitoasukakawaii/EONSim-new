"""Exact polynomial audit for a linearly moving oriented triangle (offline only)."""
from fractions import Fraction as Q


def _vector(v):
    x, y, z = v
    return tuple(map(Q, (x, y, z)))


def _sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def _cross(a, b):
    x, y, z = a
    u, v, w = b
    return y*w-z*v, z*u-x*w, x*v-y*u


def _edges(face):
    a, b, c = map(_vector, face)
    return _sub(b, a), _sub(c, a)


def _mean(values):
    a, b, c = map(_vector, values)
    return tuple(sum(column)/3 for column in zip(a, b, c))


def face_flux(x0, x1, u0, u1):
    """Return coefficients of outward flux in normalized time, volume/time.

    Supply matching vertex order, outward at both endpoints. Linear nodal
    interpolation on a planar face integrates exactly at the centroid.
    """
    a, b = _edges(x0)
    c, d = _edges(x1)
    da, db = _sub(c, a), _sub(d, b)
    v = _mean(u0)
    dv = _sub(_mean(u1), v)
    coeff = [Q(0)] * 4
    for i, left in enumerate((a, da)):
        for j, right in enumerate((b, db)):
            normal = _cross(left, right)
            for k, velocity in enumerate((v, dv)):
                coeff[i+j+k] += sum(x*y for x, y in zip(normal, velocity))/2
    return tuple(coeff)


def interval_defects(volume_change, swept_volume, flux, dt, stage):
    """Three volume defects and the time correction. No acceptance decision.

    flux is total absolute fluid flux (including interface), swept_volume
    is signed outward. Caller must independently verify path and stage.
    """
    dt, stage = Q(dt), Q(stage)
    if dt <= 0 or not 0 <= stage <= 1 or len(flux) != 4:
        raise ValueError("invalid interval, stage or cubic")
    integral = dt * sum(Q(c)/(i+1) for i, c in enumerate(flux))
    sample = dt * sum(Q(c)*stage**i for i, c in enumerate(flux))
    geometry = Q(volume_change) - Q(swept_volume)
    raw = geometry + integral
    correction = integral - sample
    return dict(geometry=geometry, raw=raw, correction=correction,
                corrected=raw-correction)

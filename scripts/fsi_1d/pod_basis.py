"""Small, mass-weighted snapshot POD and two-feature ridge on C1 only."""
import numpy as np

from .periodic import check


def gram(samples, weights):
    """One row per snapshot, three columns per node. Accumulate in bounded blocks."""
    n = len(samples)
    check(samples.shape == (n, len(weights), 3) and np.min(weights) > 0, "Wrong metric")
    result = np.zeros((n, n))
    for start in range(0, len(weights), 32768):
        s = slice(start, start+32768)
        block = samples[:, s, :].reshape(n, -1)
        result += (block*np.repeat(weights[s], 3))@block.T
    return (result+result.T)*.5


def snapshot_pod(blocks, weights, rank):
    """Equalize centered block RMS before fitting shared wall coefficients."""
    check(len(blocks) == len(weights) > 0, "Missing POD blocks")
    n = len(blocks[0])
    check(0 < rank < n, "More modes than independent snapshots")
    cov = np.zeros((n, n))
    scales = []
    centered = []
    for x, w in zip(blocks, weights):
        y = x-x.mean(axis=0)
        g = gram(y, w)
        s = np.sqrt(np.trace(g)/n)
        check(np.isfinite(s) and s > 0, "Degenerate training snapshots")
        scales.append(s)
        centered.append(y)
        cov += g/(s*s)
    eigen, vec = np.linalg.eigh(cov)
    eigen = np.maximum(eigen[::-1], 0)
    check(eigen[rank-1] > 1e-12*eigen[0], "Insufficient independent C1 modes")
    sigma = np.sqrt(eigen[:rank])
    basis = vec[:, ::-1][:, :rank]
    scores = basis*sigma
    modes = [((basis.T/sigma[:, None])@y.reshape(n, -1)).reshape(rank, -1, 3)
             for y in centered]
    norm = sum(gram(m, w)/s**2 for m, w, s in zip(modes, weights, scales))
    np.testing.assert_allclose(norm, np.eye(rank), atol=1e-9)
    return modes, scores, np.array(scales), eigen/eigen.sum()


def dominant(modes, weights, scales, vessel_ids):
    """Choose the segment capturing the most modal energy, independently per mode."""
    count = max(int(ids.max()) for ids in vessel_ids)+1
    power = np.zeros((len(modes[0]), count))
    for vectors, w, s, ids in zip(modes, weights, scales, vessel_ids):
        for k, v in enumerate(vectors):
            power[k] += np.bincount(ids, weights=w*np.sum(v*v, axis=1)/s**2, minlength=count)
    return np.argmax(power, axis=1)


def features(table, segments, groups, fluid):
    """Segment mean U and Udot, or A and Adot. Shape (phase,mode,2)."""
    values = []
    for g in groups:
        part = table[:, segments == g]
        f = (part[..., 1]/part[..., 0], part[..., 4]) if fluid else (part[..., 0], part[..., 3])
        values.append(np.stack(f, axis=2).mean(1))
    return np.stack(values, axis=1)


def ridge_slopes(x, scores, penalty=1.):
    """Unpenalized intercept by centering. Return slopes in physical feature units."""
    check(x.shape == scores.shape+(2,) and penalty > 0 and np.isfinite(x).all(),
          "Invalid ridge input")
    slopes = []
    for i in range(x.shape[1]):
        y = scores[:, i]-scores[:, i].mean()
        u = x[:, i]-x[:, i].mean(0)
        sd = u.std(0)
        sd[sd < 1e-16] = 1.
        z = u/sd
        slopes.append(np.linalg.solve(z.T@z+penalty*np.eye(2), z.T@y)/sd)
    return np.array(slopes)


def coefficient_delta(x, base, slopes):
    """The intercept cancels, so a zero 1D change leaves the 3D state untouched."""
    return np.einsum("tmj,mj->tm", x-base, slopes)


def projection_energy(modes, w, y):
    """Return independent best-projection energy and total energy for one block."""
    g = gram(modes, w)
    b = modes.reshape(len(modes), -1)@(w[:, None]*y).ravel()
    total = float(w@np.sum(y*y, axis=1))
    captured = float(b@np.linalg.pinv(g, rcond=1e-12)@b)
    check(0 <= captured+1e-25 and captured <= total*(1+1e-9)+1e-25, "Bad projection")
    return max(0., captured), total, b

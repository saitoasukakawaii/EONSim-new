"""Tet4 kinematic projection with fixed traces. No momentum or time step."""

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import cg

from .mesh import require


def operators(x, cells):
    """Return P1 divergence blocks, lumped volume, and vertex averaging."""
    ne, n = len(cells), len(x)
    a, b, c, d = x[cells].transpose(1, 0, 2)
    b, c, d = b - a, c - a, d - a
    # Each row of grad is V*dN_j/dx. Integral of each pressure test is V/4.
    g = np.empty((ne, 4, 3))
    g[:, 1] = np.cross(c, d) / 6
    g[:, 2] = np.cross(d, b) / 6
    g[:, 3] = np.cross(b, c) / 6
    g[:, 0] = -g[:, 1:].sum(axis=1)
    vol = np.einsum("ij,ij->i", g[:, 1], b)
    require(vol.min() > 0, "Projection needs positive Tet4")
    del a, b, c, d
    ptr = np.arange(ne + 1, dtype=np.int32) * 4

    def element(values):
        return sp.csr_matrix((values.ravel(), cells.ravel(), ptr), shape=(ne, n))

    avg = element(np.full(4 * ne, 0.25))
    mass = avg.T @ vol
    blocks = [(avg.T @ element(g[:, :, k])).tocsr() for k in range(3)]
    graph = (avg.T @ avg).tocsr()
    graph.setdiag(0.0)
    graph.eliminate_zeros()
    graph.sort_indices()
    return blocks, mass, graph, g, vol


def metrics(cells, g, vol, u):
    flux = sum(np.einsum("ij,ij->i", g[:, :, k], u[cells, k]) for k in range(3))
    div = flux / vol
    residual = np.bincount(cells.ravel(), np.repeat(flux / 4, 4), minlength=len(u))
    return {
        "div_rms_per_s": float(np.sqrt(flux @ div / vol.sum())),
        "div_abs_p99_per_s": float(np.percentile(abs(div), 99)),
        "div_max_per_s": float(abs(div).max()),
        "max_weak_residual_ml_s": float(abs(residual).max() * 1e6),
        "l2_weak_residual_ml_s": float(np.linalg.norm(residual) * 1e6),
        "signed_volume_integral_ml_s": float(flux.sum() * 1e6),
    }, div


def reduce_cell_divergence(cells, g, vol, fixed, velocity, passes):
    """Reduce the volume-weighted cell divergence before a second weak projection.

    D contains sqrt(V) grad(N). With a scalar diagonal per node equal to
    sum_e V |grad N|^2, Cauchy-Schwarz over four vertices bounds the scaled
    normal operator by 4. Use an accelerated step of size 1/4 in this metric.
    """
    gradient = g / np.sqrt(vol[:, None, None])
    diag = np.bincount(cells.ravel(), np.sum(gradient**2, axis=2).ravel(), minlength=len(velocity))
    scale = (0.25 / diag)[:, None]
    scale[fixed] = 0.0
    indices = (3 * cells[:, :, None] + np.arange(3, dtype=np.int32)).ravel()
    operator = sp.csr_matrix(
        (gradient.ravel(), indices, np.arange(len(cells) + 1, dtype=np.int32) * 12),
        shape=(len(cells), velocity.size),
    )
    v = y = velocity
    for i in range(passes):
        grad = operator.T @ (operator @ y.ravel())
        updated = y - scale * grad.reshape(-1, 3)
        y = updated + (i / (i + 3.0)) * (updated - v)
        v = updated
    return v


def project(blocks, mass, fixed, u, extra=(), rtol=1.0e-9):
    """Minimise a mesh-weighted velocity change subject to weak continuity."""
    import pyamg

    rhs = sum(b @ u[:, k] for k, b in enumerate(blocks))
    require(
        abs(rhs.sum()) < 1e-12 * max(1e-6, np.linalg.norm(rhs) * len(rhs)),
        "Incompatible net boundary flux",
    )
    if extra:
        blocks = [
            sp.vstack([b, sp.csr_matrix(np.stack([w[:, k] for w, _ in extra]))], format="csr")
            for k, b in enumerate(blocks)
        ]
        rhs = np.r_[rhs, [np.sum(w * u) - q for w, q in extra]]
    if np.linalg.norm(rhs) < 1e-19:
        return u.copy(), 0
    free = ~fixed
    require(free.any(), "No interior velocity degrees of freedom")
    # An unbounded inverse volume amplifies corrections on tiny rim tets.
    # A volume floor limits the influence of those degrees of freedom.
    inv = 1.0 / np.sqrt(mass[free] + np.median(mass[free]))
    d = [b[:, free].multiply(inv).tocsr() for b in blocks]
    gram = sum(a @ a.T for a in d).tocsr()
    gram.eliminate_zeros()
    active = gram.diagonal() > 0
    require(abs(rhs[~active]).sum() < 1e-17, "Uncontrollable divergence on fixed cells")
    require(active.any(), "Empty projection")
    # Constant pressure is a null mode. Pin one multiplier, never a velocity.
    active[np.argmax(gram.diagonal()[: len(mass)])] = False
    # Normalize the additional moment rows before AMG setup.
    scale = np.ones(len(active))
    if extra:
        diag = gram.diagonal()
        scale[len(mass) :] = np.sqrt(np.median(diag[: len(mass)]) / diag[len(mass) :])
        gram = sp.diags(scale) @ gram @ sp.diags(scale)
    mat = gram[active][:, active].tocsr()
    del gram
    print("Projection", mat.shape, mat.nnz, flush=True)
    near = np.r_[np.ones(len(mass)), np.zeros(len(extra))][active]
    amg = pyamg.smoothed_aggregation_solver(
        mat, B=near[:, None], symmetry="symmetric", max_coarse=100, smooth=("jacobi", {"degree": 1})
    )
    pre = amg.aspreconditioner()
    it = [0]

    def monitor(sol):
        it[0] += 1
        if it[0] % 100 == 0:
            print(
                "Projection iteration",
                it[0],
                np.linalg.norm(mat @ sol - f) / np.linalg.norm(f),
                flush=True,
            )

    f = (rhs * scale)[active]
    sol, info = cg(mat, f, M=pre, rtol=rtol, atol=1.0e-19, maxiter=800, callback=monitor)
    require(info == 0, f"Projection failed at iteration {info}")
    mult = np.zeros(len(active))
    mult[active] = sol * scale[active]
    out = u.copy()
    for k, a in enumerate(d):
        out[free, k] -= inv * (a.T @ mult)
    return out, it[0]

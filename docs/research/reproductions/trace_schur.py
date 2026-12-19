"""Dense algebra identities only. No EONSim, PETSc, MPI or case input."""
import numpy as np

from balanced_projection import apply, prepare, relative


def node_matrix(rng, sizes):
    result = np.zeros((sum(sizes), sum(sizes)))
    start = 0
    for size in sizes:
        node = slice(start, start + size)
        result[node, node] = 3 * np.eye(size) + .17 * rng.standard_normal((size, size))
        start += size
    return result


def audit(seed, phase, errors):
    rng = np.random.default_rng(seed)
    u = node_matrix(rng, [3, 2, 1])
    k = node_matrix(rng, [1, 3, 2, 3])
    ns, nu, np_ = len(k), len(u), 4
    # First six solid rows belong to three interface nodes. Shuffle the
    # restriction to audit the independence of the compact row numbering.
    rows = rng.permutation(6)
    r = np.eye(ns)[rows]
    c = np.eye(np_) * 2 + rng.normal(0, .12, (np_, np_))
    gu = rng.normal(0, .3, (nu, np_)) * (1 + .2 * phase)
    du = rng.normal(0, .3, (np_, nu))
    gs = rng.normal(0, .3, (len(rows), np_))
    ds = rng.normal(0, .3, (np_, len(rows))) * (0 if phase == 2 else 1 + phase)
    a = np.block([[u, gu, np.zeros((nu, ns))],
                  [du, c, ds @ r],
                  [np.zeros((ns, nu)), r.T @ gs, k]])
    eye = np.eye(len(a))
    bu, bp, bs = np.split(eye.copy(), [nu, nu + np_])
    hu = np.linalg.inv(u)
    hg = np.linalg.inv(r @ k @ r.T)
    l = ds @ hg
    hb = hu @ gu
    s = c - du @ hb - l @ gs
    u0 = hu @ bu
    pressure = np.linalg.solve(s, bp - du @ u0 - l @ (r @ bs))
    velocity = u0 - hb @ pressure
    load = bs - r.T @ gs @ pressure
    exact = np.vstack((velocity, pressure, np.linalg.solve(k, load)))

    def compare(key, actual, expected):
        delta = relative(actual, expected)
        if not np.isfinite(delta) or delta > 5.e-13:
            raise ArithmeticError((key, seed, phase, delta))
        errors[key] = max(errors.get(key, 0.), delta)

    compare("dense_inverse", exact, np.linalg.inv(a))
    compare("right_identity", a @ exact, eye)
    compare("cached_backsolve", hb @ pressure, hu @ (gu @ pressure))
    compare("unchanged_rhs", np.vstack((bu, bp, bs)), eye)
    if phase != 2 and np.linalg.norm(np.linalg.solve(s, bp - du @ u0) - pressure) < 1.e-6:
        raise AssertionError("missing interface load was not observable")

    # A deliberately inexact, nonsymmetric base map with balanced correction.
    z, _ = np.linalg.qr(rng.standard_normal((ns, 3)))
    b = .22 * np.eye(ns) + rng.normal(0, .013, (ns, ns))
    q = z @ np.linalg.solve(z.T @ k @ z, z.T)
    i = np.eye(ns)
    t = q + (i - q @ k) @ b @ (i - k @ q)
    packed = apply(b, prepare(k, b, z), load, [slice(0, 2), slice(2, 2), slice(2, ns)])
    compare("balanced_load", packed, t @ load)
    m = np.vstack((velocity, pressure, packed))
    target = eye.copy()
    target[-ns:, -ns:] = t @ k
    compare("left_factorization", m @ a, target)
    # Right preconditioning preserves the image of the injected coarse modes.
    images = a[:, -ns:] @ z
    compare("right_coarse_images", a @ m @ images, images)


if __name__ == "__main__":
    results = {}
    for seed in range(16):
        for phase in range(3):
            audit(seed, phase, results)
    print("dense identities only: 16 seeds x 3 coefficient states")
    for name, value in results.items():
        print(f"{name} max_relative_error={value:.4e}")

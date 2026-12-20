"""Dense algebra check for a bounded two-sided correction with packed moments.

No simulation, MPI or solver configuration. B must be a fixed linear map.
The partitions below slice rows in memory to audit the reduction identity.
"""
import numpy as np


def prepare(a, b, z):
    """Form the three tall factors once for this A, B, Z generation."""
    left = a.T @ z
    az = a @ z
    e = z.T @ az
    if not np.isfinite(e).all() or not (np.linalg.cond(e, 1) <= 1.0e10):
        raise ValueError("unusable coarse operator")
    f = b @ az
    r = f - z @ np.linalg.solve(e, left.T @ f)
    return z, left, r, e


def apply(b, factors, rhs, owners):
    """Apply B once, then combine the two moments in one packed sum."""
    z, left, r, e = factors
    y = b @ rhs
    local = []
    for rows in owners:
        local.append(np.stack((z[rows].T @ rhs[rows], left[rows].T @ y[rows])))
    m, t = np.sum(local, axis=0)
    alpha = np.linalg.solve(e, np.hstack((m - t, m)))
    c, d = np.hsplit(alpha, 2)
    return y + z @ c - r @ d


def relative(x, ref):
    return np.linalg.norm(x - ref) / max(1.0, np.linalg.norm(ref))


def bounded_space(a, b, seeds, cap, degree):
    """Independent dense reference for a constrained block error space."""
    if not 1 <= cap <= 24 or not 0 <= degree <= 3:
        raise ValueError("invalid budget")
    # Use SVD to filter the initial span, then project remaining columns as
    # matrices. The C++ implementation uses two-pass distributed dot products.
    u, sigma, _ = np.linalg.svd(seeds, full_matrices=False)
    z = u[:, sigma > sigma[0] * 256 * np.finfo(float).eps]
    cap = min(cap, a.shape[0] - 1)
    if not 0 < z.shape[1] <= cap:
        raise ValueError("unusable rigid space")
    front = z
    for _ in range(degree):
        if z.shape[1] == cap:
            break
        start = z.shape[1]
        trial = front - b @ (a @ front)
        threshold = 1.e-12 * np.maximum(1., np.linalg.norm(trial, axis=0))
        while z.shape[1] < cap:
            for _ in range(2):
                trial -= z @ (z.T @ trial)
            norm = np.linalg.norm(trial, axis=0)
            pivot = np.argmax(np.where(norm > threshold, norm, 0.))
            if norm[pivot] <= threshold[pivot]:
                break
            z = np.column_stack((z, trial[:, pivot] / norm[pivot]))
            trial[:, pivot] = 0.
        if start == z.shape[1]:
            break
        front = z[:, start:]
    return z


def check_bounded(rng):
    n = 35
    eye = np.eye(n)
    seeds = rng.normal(size=(n, 5))
    seeds = np.column_stack((seeds, seeds[:, 2]))
    errors = np.zeros(5)
    checks = 0
    for nonsymmetric in (False, True):
        x = rng.normal(size=(n, n))
        base = eye + x.T @ x / n
        if nonsymmetric:
            base += (x - x.T) / n
        for shift in (0., .37):
            a = base + shift * eye
            b = np.diag(1. / np.diag(a))
            for cap in (5, 7, 12, 24):
                for degree in range(4):
                    z = bounded_space(a, b, seeds, cap, degree)
                    if z.shape[1] != min(cap, 5 * (degree + 1)):
                        raise AssertionError("wrong number of retained directions")
                    q = z @ np.linalg.solve(z.T @ a @ z, z.T)
                    expected = q + (eye - q @ a) @ b @ (eye - a @ q)
                    for parts in (1, 2, 4, n + 1):
                        owners = np.array_split(rng.permutation(n), parts)
                        actual = apply(b, prepare(a, b, z), eye, owners)
                        errors = np.maximum(errors, [
                            relative(z.T @ z, np.eye(z.shape[1])),
                            relative(actual, expected),
                            relative(actual @ a @ z, z),
                            relative(z.T @ a @ actual, z.T),
                            relative(eye - a @ actual, (eye - a @ q) @ (eye - a @ b) @ (eye - a @ q))
                        ])
                        checks += 1
    # With exact B no new direction should survive. An empty seed span,
    # insufficient cap and invalid budgets must fail explicitly.
    if bounded_space(eye, eye, seeds, 24, 3).shape[1] != 5:
        raise AssertionError("spurious error modes")
    rejected = 0
    for s, cap, degree in [(seeds, 4, 1), (seeds, 25, 2), (seeds, 6, 4),
                           (np.zeros_like(seeds), 6, 2)]:
        try:
            bounded_space(eye, eye, s, cap, degree)
        except ValueError:
            rejected += 1
    if rejected != 4 or not np.all(errors < 2.e-13):
        raise AssertionError((rejected, errors))
    print(f"bounded={checks} budget_or_empty_rejections={rejected} no_growth=ok "
          f"orthogonal={errors[0]:.6e} action={errors[1]:.6e} right={errors[2]:.6e} "
          f"left={errors[3]:.6e} residual_projector={errors[4]:.6e}")


def main():
    rng = np.random.default_rng(20261216)
    worst = np.zeros(3)
    count = 0
    for n in (13, 31):
        for nonsymmetric in (False, True):
            x = rng.standard_normal((n, n))
            a = x.T @ x / n + np.eye(n)
            b = np.diag(1.0 / np.diag(a))
            if nonsymmetric:
                a += (x - x.T) / n
                b += np.tril(x, -1) / n
            for k in (1, 3, 6):
                z, _ = np.linalg.qr(rng.standard_normal((n, k)))
                factors = prepare(a, b, z)
                q = z @ np.linalg.solve(z.T @ a @ z, z.T)
                identity = np.eye(n)
                ref = q + (identity - q @ a) @ b @ (identity - a @ q)
                for parts in (1, 2, 4, n + 2):
                    owners = np.array_split(rng.permutation(n), parts)
                    actual = apply(b, factors, identity, owners)
                    errors = [relative(actual, ref), relative(actual @ a @ z, z),
                              relative(z.T @ a @ actual, z.T)]
                    worst = np.maximum(worst, errors)
                    count += 1
            try:
                prepare(a, b, np.column_stack((z[:, 0], z[:, 0])))
            except ValueError:
                pass
            else:
                raise AssertionError("dependent columns accepted")
    if not np.all(worst < 2.0e-13):
        raise AssertionError(worst)
    print(f"checks={count} dependent_rejections=4 max_relative "
          f"operator={worst[0]:.6e} right={worst[1]:.6e} left={worst[2]:.6e}")
    check_bounded(rng)


if __name__ == "__main__":
    main()

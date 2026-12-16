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
    if not np.isfinite(e).all() or np.linalg.cond(e) > 1.0e10:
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


if __name__ == "__main__":
    main()

"""Row attribution for verified conforming Tet4 bundles and same-delta actions.

The caller must establish equation identity, ordering and state provenance.
No temporal adjacency, tolerance or preconditioner inference is made here.
"""
import numpy as np


def partition(bundle, n):
    """Return mutually exclusive row indices. Unrepresented rows stay unknown."""
    roots = np.asarray(bundle["free_row"])
    if (not isinstance(n, (int, np.integer)) or n <= 0 or roots.ndim != 2
            or roots.shape[1] != 10 or roots.dtype.kind != "i"
            or np.any(roots < -1) or np.any(roots >= n)):
        raise ValueError("invalid FSI row layout")

    def domain(key):
        cells = np.asarray(bundle[key])
        if (cells.ndim != 2 or cells.shape[1] != 4 or cells.dtype.kind not in "iu"
                or np.any(cells < 0) or np.any(cells >= len(roots))):
            raise ValueError("invalid Tet4 indices")
        mask = np.zeros(len(roots), dtype=bool)
        mask[cells] = True
        return mask

    fluid, solid = domain("fluid_tets"), domain("solid_tets")
    if np.any(roots[~fluid, :7] >= 0) or np.any(roots[~solid, 7:] >= 0):
        raise ValueError("inactive field has a free row")
    trace = fluid & solid
    if not (np.array_equal(roots[trace, :3], roots[trace, 7:])
            and np.array_equal(roots[trace, 4:7], roots[trace, 7:])):
        raise ValueError("inconsistent shared velocity")
    # Only the three verified trace slots can alias. Pressure stays independent.
    groups = {}
    seen = np.zeros(n, dtype=bool)
    for name, values in (("interface", roots[trace, 7:]), ("velocity", roots[~trace, :3]),
                         ("pressure", roots[:, 3]), ("mesh", roots[~trace, 4:7]),
                         ("solid", roots[~trace, 7:])):
        ids = values[values >= 0]
        if seen[ids].any() or np.unique(ids).size != ids.size:
            raise ValueError("duplicate free row")
        groups[name] = ids
        seen[ids] = True
    groups["unknown"] = np.flatnonzero(~seen)
    return groups


def attribute(bundle, rhs, current_action, previous_action=None):
    """Split Jk*d-b, Jprev*d-b and (Jprev-Jk)*d. Undefined ratios are None."""
    def vector(raw):
        v = np.asarray(raw)
        if v.ndim != 1 or v.dtype.kind not in "fiu" or not np.isfinite(v).all():
            raise ValueError("expected a finite real vector")
        return v.astype(np.longdouble, copy=False)

    b = vector(rhs)
    groups = partition(bundle, b.size)

    def action(raw):
        v = vector(raw)
        if v.shape != b.shape:
            raise ValueError("action size mismatch")
        return v

    def number(value):
        result = float(value)
        if not np.isfinite(result):
            raise ValueError("nonfinite summary")
        return result

    def split(v):
        norm = np.linalg.norm
        total = norm(v)
        subtotal = np.longdouble(0)
        rows = {}
        for name, ids in groups.items():
            length, scale = norm(v[ids]), norm(b[ids])
            subtotal += length**2
            rows[name] = dict(rows=int(ids.size), norm=number(length), rhs=number(scale),
                              relative=number(length/scale) if scale else None,
                              fraction=number((length/total)**2) if total else None)
        if not np.isclose(subtotal, total**2, rtol=1e-12, atol=0):
            raise ValueError("row energy does not close")
        return dict(norm=number(total), groups=rows)

    current = action(current_action)
    result = {"current": split(current-b)}
    if previous_action is not None:
        previous = action(previous_action)
        result.update(lag=split(previous-b), difference=split(previous-current))
    return result

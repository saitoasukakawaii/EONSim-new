"""Audit archived structural solves in the original unscaled FP64 coordinates."""
import math
import struct

import numpy as np

from physical_fields import objects
from refine_system import FIELDS, sha


def verified(folder, outputs, name):
    path = folder / name
    if sha(path) != outputs.get(name):
        raise ValueError("Changed or unpinned capture artifact " + name)
    return path


def block_measurement(a, rows, rhs, delta, left, event):
    if (not all(np.isfinite(v).all() for v in (rhs, delta, left))
            or np.any(left <= 0) or len(rhs) != len(rows) or len(delta) != len(rows)):
        raise ValueError("Invalid recorded structural equation")
    residual = rhs - a[rows, :][:, rows] @ delta
    bnorm = float(np.linalg.norm(rhs))
    rnorm = float(np.linalg.norm(residual))
    scaled_bnorm = float(np.linalg.norm(left * rhs))
    scaled_rnorm = float(np.linalg.norm(left * residual))
    if (not all(map(math.isfinite, (bnorm, rnorm, scaled_bnorm, scaled_rnorm)))
            or not np.allclose([scaled_bnorm, scaled_rnorm],
                               [float(event['rhs']), float(event['residual'])],
                               rtol=1e-8, atol=1e-13 * scaled_bnorm)):
        raise ValueError("Independent structural equation differs from the live defect")
    return dict(rows=len(rows), rhs_norm=bnorm, residual_norm=rnorm,
                relative_residual=rnorm / bnorm if bnorm else None,
                scaled_rhs_norm=scaled_bnorm, scaled_residual_norm=scaled_rnorm,
                iterations=int(event['its']), reason=int(event['reason']),
                pc_failure=int(event['pc_failure']))


def first_return(folder, outputs, ranks, a, layout, event):
    def stage(suffix):
        return verified(folder, outputs, 'rcr_bulk_mg-app1-level0-' + suffix)
    rhs, _, left, right = objects(stage('initial.bin'), 'AAVVVV')
    pre, _ = objects(stage('postsmooth.bin'), 'VV')
    post, _ = objects(stage('solid_block_return.bin'), 'VV')
    fields, owners, _ = layout
    bulk = np.flatnonzero(fields != FIELDS.index('RCR'))
    ranks_rows = []
    for rank in range(ranks):
        local = np.loadtxt(stage(f'rank{rank}.tsv'), skiprows=1, usecols=(0, 1, 2, 10),
                           dtype=np.int64, ndmin=2)
        if len(local) and np.any(local[:, 1] != rank):
            raise ValueError("Wrong owner in captured fine rows")
        ranks_rows.append(local)
    rows, owner, active, field = np.concatenate(ranks_rows).T
    if (len(rows) != len(bulk) or not np.array_equal(rows, np.arange(len(bulk)))
            or not np.array_equal(owner, owners[bulk])
            or not np.array_equal(field == 2, fields[bulk] == FIELDS.index('structure'))
            or np.any((active < 0) | (active > 1))
            or any(len(v) != len(bulk) or not np.isfinite(v).all() for v in (rhs, pre, post, left, right))
            or np.any(left <= 0) or np.any(right <= 0)):
        raise ValueError("Original and captured fine row layouts or scales differ")
    solid = (active == 1) & (field == 2)
    unrelated = (active == 1) & (field != 2)
    if (not np.any(solid) or not np.array_equal(pre[unrelated], post[unrelated])
            or not np.array_equal(post[active == 0], rhs[active == 0])):
        raise ValueError("The recorded return does not preserve unrelated or restored rows")
    # RCR removes its port rows from the bulk PC. Restore constraint rows in
    # the presolve state exactly where cycle() restores them before solid_return().
    physical_pre = np.zeros(a.shape[1], dtype=np.float64)
    physical_pre[bulk] = right * np.where(active == 1, pre, rhs)
    original_rows = bulk[solid]
    entry = rhs[solid] / left[solid] - a[original_rows, :] @ physical_pre
    delta = right[solid] * (post[solid] - pre[solid])
    return block_measurement(a, original_rows, entry, delta, left[solid], event)


def failed_return(folder, outputs, a, layout, event):
    application = int(event['application'])
    path = verified(folder, outputs, f'rcr_bulk_mg-app{application}-level0-solid-failure.bin')
    fields, _, _ = layout
    bulk = np.flatnonzero(fields != FIELDS.index('RCR'))
    with path.open('rb') as stream:
        kind, count = struct.unpack('>2i', stream.read(8))
        if kind != 1211218 or not 0 < count <= len(bulk):
            raise ValueError("Invalid structural row IS archive")
        local_rows = np.fromfile(stream, dtype='>i4', count=count)
        vectors = []
        for _ in range(4):
            kind, length = struct.unpack('>2i', stream.read(8))
            if kind != 1211214 or length != count:
                raise ValueError("Invalid structural vector archive")
            vectors.append(np.fromfile(stream, dtype='>f8', count=count))
        if stream.tell() != path.stat().st_size or any(len(v) != count for v in vectors):
            raise ValueError("Invalid structural failure archive extent")
    if (len(local_rows) != count or local_rows[0] < 0 or local_rows[-1] >= len(bulk)
            or np.any(np.diff(local_rows) <= 0)
            or np.any(fields[bulk[local_rows]] != FIELDS.index('structure'))):
        raise ValueError("Invalid ordering or semantics in structural principal IS")
    rhs, delta, left, right = vectors
    if not all(np.isfinite(v).all() and np.all(v > 0) for v in (left, right)):
        raise ValueError("Invalid archived structural scaling")
    return block_measurement(a, bulk[local_rows], rhs / left, right * delta, left, event)

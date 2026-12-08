"""Replay one B416 mesh (MS) or coupled (FS) linear call on its native partition."""
import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path
import struct

import numpy as np
from scipy import sparse
from scipy.linalg import norm
from scipy.sparse.linalg import splu


RANKS = 32
NODES = 19565
ABS_TOL = 1e-23


def require(condition, message):
    if not condition:
        raise ValueError(message)


def header(stream, fmt):
    size = struct.calcsize(fmt)
    data = stream.read(size)
    require(len(data) == size, f"truncated header in {stream.name}")
    return struct.unpack(fmt, data)


def array(stream, dtype, count):
    require(count >= 0, "negative array length")
    data = np.fromfile(stream, dtype, count)
    require(len(data) == count and np.isfinite(data).all(), f"invalid array in {stream.name}")
    return data


def indices(stream, count, upper, unique=False):
    values = array(stream, "<i4", count)
    require(np.all((values >= 1) & (values <= upper)), f"one-based index out of range in {stream.name}")
    if unique:
        require(len(np.unique(values)) == count, f"duplicate index in {stream.name}")
    return values - 1


def end(stream):
    require(not stream.read(1), f"unexpected trailing data in {stream.name}")


def logical(word):
    require(word in (0, 1, -1), "invalid 32-bit Fortran logical")
    return bool(word)


@dataclass
class Scaled:
    blocks: np.ndarray
    rhs: np.ndarray
    weights: np.ndarray
    face: tuple | None
    cycles: int


def read_scaled(path, rank, owned, perm, ptr, col, blocks, rhs, included, coefficients):
    n, d = rhs.shape
    nz = len(col)
    with path.open("rb") as f:
        shared_nodes, nreq, prec, cycles, restart, rt, at = header(f, "<5i2d")
        require((prec, restart, rt, at) == (701, 850, .001, ABS_TOL) and cycles in (20, 24),
                "unsupported FS scaling or solver controls")
        require(0 <= shared_nodes <= owned and 0 <= nreq < RANKS, "invalid communication header")
        require(np.array_equal(indices(f, n, n, unique=True), perm), "scaled mapping differs")
        # LHS_CREATE permutes the rows and column labels; Val keeps its entry order.
        ranges = indices(f, 2*n, nz).reshape(n, 2)[perm]
        require(np.array_equal(ranges[:,0], ptr[:-1]) and np.array_equal(ranges[:,1], ptr[1:]-1),
                "scaled CSR row ranges differ")
        scol = indices(f, nz, n)
        require(np.array_equal(scol, perm[col]), "scaled CSR columns differ")
        diag = indices(f, n, nz)[perm]
        require(np.all((ptr[:-1] <= diag) & (diag < ptr[1:])) and np.array_equal(scol[diag], perm),
                "invalid scaled diagonal pointer")
        scaled_blocks = array(f, "<f8", nz*d*d).reshape(nz,d,d)
        scaled_rhs = array(f, "<f8", n*d).reshape(n,d)[perm]
        native_w = array(f, "<f8", n*d).reshape(n,d)
        w = native_w[perm]
        require(np.array_equal(scaled_rhs, w*rhs), "scaled RHS differs from W b")
        left = np.repeat(w, np.diff(ptr), axis=0)
        require(np.array_equal(scaled_blocks, (left[:,:,None]*blocks)*w[col,None,:]),
                "scaled blocks differ from W K W")
        peers = set()
        for _ in range(nreq):
            peer, count = header(f, "<2i")
            require(1 <= peer <= RANKS and peer != rank+1 and peer not in peers and 0 < count <= n,
                    "invalid communication peer or count")
            peers.add(peer)
            indices(f, count, n, unique=True)
        face = None
        for face_id, (inc_word, coefficient) in enumerate(zip(included, coefficients)):
            _, inc, coupled, shared, size, dim, group, rho, available = header(f, "<7idi")
            inc, coupled, shared, available = map(logical, (inc, coupled, shared, available))
            require(inc == bool(inc_word) and 0 <= size <= n, "inconsistent face header")
            require(coupled == (inc and group == 1 and coefficient != 0), "inconsistent coupled face")
            # An unallocated, unused face has no meaningful component count.
            if available or size or coupled:
                require(0 <= dim <= d and (not size or dim > 0), "invalid face dimension")
            require(not size or available, "missing face nodes")
            if available:
                nodes = indices(f, size, n, unique=True)
                values = array(f, "<f8", size*dim).reshape(size, dim)
            if coupled:
                require(face is None and rho == coefficient and dim == 3, "unsupported B416 RCR face")
                scaled = array(f, "<f8", size*dim).reshape(size,dim)
                if size:
                    require(shared and np.array_equal(scaled, values*native_w[nodes,:dim]),
                            "inconsistent scaled port basis")
                else:
                    nodes = np.empty(0, dtype=int)
                    values = np.empty((0,dim))
                app = np.argsort(perm)[nodes[nodes < owned]]
                face = (face_id, rho, app, values[nodes < owned], scaled[nodes < owned])
        end(f)
    return Scaled(scaled_blocks, scaled_rhs, w, face, cycles)


@dataclass(frozen=True)
class NativeReturn:
    iterations: int
    success: bool | None
    initial: float
    final: float
    db: float | str | None


def read_return(stem, mesh, n, nz, d):
    controls = None
    control_file = stem.with_suffix(".controls")
    if mesh and control_file.exists():
        with control_file.open("rb") as f:
            controls = header(f, "<3i2d")
            require(controls == (798, 709, 2000, 1e-10, ABS_TOL), "unexpected MS CG/RCS controls")
            end(f)
    path = stem.with_suffix(".returned")
    with path.open("rb") as f:
        db = None
        if mesh and controls is None:
            itr, initial, final = header(f, "<i2d")
            success = None
        elif mesh:
            itr, word, initial, final = header(f, "<2i2d")
            success = logical(word)
        else:
            itr, word, initial, final, db = header(f, "<2i3d")
            success = logical(word)
            # The diagnostic logarithm can be infinite for an exact zero residual.
            if not math.isfinite(db):
                db = str(db)
        require(itr >= 0 and math.isfinite(initial) and math.isfinite(final)
                and min(initial, final) >= 0, "invalid native returned norms or iteration count")
        returned = array(f, "<f8", n*d).reshape(n,d)
        if mesh:
            array(f, "<f8", nz*d*d)
        end(f)
    return NativeReturn(itr, success, initial, final, db), returned


def scaled_iterate(stem, returned, perm, weights):
    # Prefer the actual pre-unscaling iterate. Older captures can contain z and
    # a separately measured port action, or just the physical return x = W z.
    for suffix in (".iterate", ".action"):
        path = stem.with_suffix(suffix)
        if path.exists():
            with path.open("rb") as f:
                z = array(f, "<f8", returned.size).reshape(returned.shape)[perm]
                if suffix == ".action":
                    array(f, "<f8", returned.size)
                end(f)
            free = weights != 0
            require(np.array_equal((weights*z)[free], returned[free]), "scaled iterate differs from return")
            return z, suffix
    return np.divide(returned, weights, out=np.zeros_like(returned), where=weights != 0), "returned/W"


def solve(matrix, rhs, x, free, port, coefficient):
    matrix = matrix[free][:,free].tocsr()
    rhs, x, port = rhs[free], x[free], port[free]
    matrix.eliminate_zeros()
    # A bordered system avoids forming a dense outer product.
    if coefficient:
        u = sparse.csc_matrix(port[:,None])
        operator = sparse.bmat([[matrix, u],[u.T, sparse.csc_matrix([[-1/coefficient]])]],format="csc")
        load = np.r_[rhs,0.]
    else:
        operator = matrix.tocsc()
        load = rhs
    # Identically empty row/column pairs with zero load carry no equation.
    empty = (np.diff(operator.indptr)==0) & (np.diff(operator.tocsr().indptr)==0)
    if np.any(load[empty] != 0):
        raise ValueError("inconsistent zero equation")
    active = ~empty
    lu = splu(operator[active][:,active])
    sol = np.zeros_like(load)
    sol[active] = lu.solve(load[active])
    def residual(v):
        return rhs - matrix@v - port*(coefficient*np.dot(port,v))
    ref = sol[:len(rhs)]
    return dict(free_rows=len(rhs), empty_paired_rows=int(empty.sum()), rhs_norm=float(np.linalg.norm(rhs)),
                native_owner_residual=float(np.linalg.norm(residual(x))),
                reference_residual=float(np.linalg.norm(residual(ref))),
                solution_difference=float(np.linalg.norm(x-ref)), port_coefficient=float(coefficient))


@dataclass
class Partition:
    ids: np.ndarray
    perm: np.ndarray
    owned: int
    ptr: np.ndarray
    col: np.ndarray
    blocks: np.ndarray
    rhs: np.ndarray
    returned: np.ndarray
    header: NativeReturn
    mask: np.ndarray
    scaled: Scaled | None
    z: np.ndarray | None
    iterate_source: str | None


def read_partition(folder, mesh, slot, rank):
    stem = folder / (f"ms-{slot}-{rank:03}" if mesh else f"fs{slot}-{rank:03}")
    with stem.with_suffix(".raw").open("rb") as f:
        n, g, nz, owned, d = header(f, "<5i")
        require(g == NODES and d == (3 if mesh else 4) and 0 < n <= g and 0 <= owned <= n
                and n <= nz <= n*n, "invalid B416 partition header")
        nf = 0 if mesh else header(f, "<i")[0]
        require(nf >= 0, "invalid face count")
        ids = indices(f, n, g, unique=True)
        perm = indices(f, n, n, unique=True)
        ptr = indices(f, n+1, nz+1)
        col = indices(f, nz, n)
        require(ptr[0] == 0 and ptr[-1] == nz and np.all(np.diff(ptr) >= 1), "invalid block CSR")
        if mesh:
            mask = array(f, "<f8", n*d).reshape(n,d)
        else:
            included = array(f, "<i4", nf)
            coefficients = array(f, "<f8", nf)
        rhs = array(f, "<f8", n*d).reshape(n,d)
        blocks = array(f, "<f8", nz*d*d).reshape(nz,d,d)
        end(f)
    native, returned = read_return(stem, mesh, n, nz, d)
    scaled = z = source = None
    if not mesh:
        scaled = read_scaled(stem.with_suffix(".scaled"), rank, owned, perm, ptr, col, blocks,
                             rhs, included, coefficients)
        mask = scaled.weights != 0
        z, source = scaled_iterate(stem, returned, perm, scaled.weights)
    return Partition(ids, perm, owned, ptr, col, blocks, rhs, returned, native, mask, scaled, z, source)


def original_matrix(parts, d):
    row = np.concatenate([np.repeat(p.ids, np.diff(p.ptr)) for p in parts])
    col = np.concatenate([p.ids[p.col] for p in parts])
    index = np.arange(d)
    rs = np.broadcast_to((d*row[:,None]+index)[:,:,None], (len(row),d,d))
    cs = np.broadcast_to((d*col[:,None]+index)[:,None,:], rs.shape)
    blocks = np.concatenate([p.blocks for p in parts])
    return sparse.coo_matrix((blocks.ravel(), (rs.ravel(), cs.ravel())), shape=(d*NODES,d*NODES)).tocsr()


def fixed_return(parts, free):
    largest = 0.
    location = None
    for rank, p in enumerate(parts):
        fixed = ~free[p.ids]
        if p.scaled is not None:
            fixed |= p.scaled.weights == 0
        violations = np.where(fixed, np.abs(p.returned), 0.)
        local, component = np.unravel_index(violations.argmax(), violations.shape)
        if violations[local,component] > largest:
            largest = float(violations[local,component])
            location = dict(rank=rank, global_node=int(p.ids[local])+1, component=int(component)+1,
                            is_owner=bool(p.perm[local] < p.owned), value=float(p.returned[local,component]))
    return dict(max_abs=largest, location=location, passed=largest == 0.)


def scaled_residual(parts, scaled_rhs, owner_z, basis, rho):
    # FSILS communicates the sparse product after multiplying each local block
    # by that rank's actual iterate copy. Take each resulting owner row once.
    # The single-owner extension is a separate diagnostic for inconsistent copies.
    norms = []
    port_action = basis * (rho * np.sum(basis*owner_z))
    for broadcast_owner in (False, True):
        action = np.zeros_like(scaled_rhs)
        for p in parts:
            z = owner_z[p.ids] if broadcast_owner else p.z
            products = np.einsum("eij,ej->ei", p.scaled.blocks, z[p.col])
            np.add.at(action, p.ids, np.add.reduceat(products, p.ptr[:-1], axis=0))
        norms.append(float(norm((scaled_rhs-action-port_action).ravel())))
    return norms


def replay(folder, equation, slot):
    require(equation in ("MS", "FS") and slot >= 1, "expected MS or FS and a positive call ordinal")
    mesh = equation == "MS"
    d = 3 if mesh else 4
    parts = [read_partition(Path(folder), mesh, slot, rank) for rank in range(RANKS)]
    native = parts[0].header
    require(all(p.header == native for p in parts), "inconsistent returned headers across ranks")
    rhs, x, mask, port = (np.zeros((NODES,d)) for _ in range(4))
    owners = np.zeros(NODES, int)
    rho = 0.
    if not mesh:
        scaled_rhs, owner_z, scaled_port = (np.zeros_like(rhs) for _ in range(3))
        require(all(p.scaled.face is not None for p in parts), "missing B416 RCR face")
        face_id, rho = parts[0].scaled.face[:2]
        cycles = parts[0].scaled.cycles
        require(all(p.scaled.face[:2] == (face_id,rho) and p.scaled.cycles == cycles
                    and p.iterate_source == parts[0].iterate_source for p in parts),
                "inconsistent FS face, controls or returned iterate coverage")
        require(any(len(p.scaled.face[2]) for p in parts), "no owner nodes on the RCR face")
    for p in parts:
        keep = p.perm < p.owned
        owned_ids = p.ids[keep]
        owners[owned_ids] += 1
        rhs[owned_ids], x[owned_ids] = p.rhs[keep], p.returned[keep]
        if mesh:
            np.add.at(mask, p.ids, p.mask)
        else:
            mask[owned_ids] = p.mask[keep]
            scaled_rhs[owned_ids], owner_z[owned_ids] = p.scaled.rhs[keep], p.z[keep]
            _, _, rows, val, val_m = p.scaled.face
            port[p.ids[rows],:3], scaled_port[p.ids[rows],:3] = val, val_m
    require(np.all(owners == 1), "missing or duplicated owner")
    free = mask > .5
    constraint = fixed_return(parts, free)
    result = solve(original_matrix(parts, d), rhs.ravel(), x.ravel(), free.ravel(), port.ravel(), rho)
    rtol = 1e-10 if mesh else .001
    native_limit = max(ABS_TOL, rtol*native.initial)
    reported_pass = native.final < native_limit
    native_status = "PASS" if native.success else "FAIL"
    if native.success is None:
        native_status = "INCOMPLETE"
    if not reported_pass:
        native_status = "FAIL"
    if mesh:
        if native.success is not None:
            require(native.iterations <= 2000, "iteration count exceeds captured MS budget")
        explicit = result["native_owner_residual"]
        rhs_norm = result["rhs_norm"]
        coordinates = "original_free_owner"
        result["controls"] = dict(solver="CG", preconditioner="RCS", relative_tolerance=rtol,
                                  absolute_tolerance=ABS_TOL, max_iterations=2000,
                                  source="protocol" if native.success is None else "captured")
    else:
        require(native.iterations <= cycles*(850+1), "iteration count exceeds captured FS budget")
        early_return = native.initial <= ABS_TOL
        if early_return:
            require(native.iterations == 0 and not native.success and native.final == native.initial,
                    "inconsistent GMRES initial-norm return")
        else:
            require(native.iterations >= 2, "missing GMRES restart or Arnoldi iteration")
        rhs_norm = float(norm(scaled_rhs.ravel()))
        require(math.isclose(rhs_norm, native.initial, rel_tol=1e-12, abs_tol=0),
                "returned initial norm disagrees with captured scaled owner RHS")
        explicit, single_owner = scaled_residual(parts, scaled_rhs, owner_z, scaled_port, rho)
        coordinates = "scaled_owner_rows_actual_return_copies"
        result.update(single_owner_scaled_residual=single_owner, scaled_iterate_source=parts[0].iterate_source,
                      gmres_initial_at_or_below_atol=early_return)
        result["controls"] = dict(solver="GMRES", preconditioner="diagonal", relative_tolerance=rtol,
                                  absolute_tolerance=ABS_TOL, cycles=cycles, restart=850, source="captured")
    limit = max(ABS_TOL, rtol*rhs_norm)
    explicit_pass = explicit <= limit
    result.update(native_return=vars(native), fixed_return=constraint,
                  native_gate=dict(status=native_status, success_evidence="absent" if native.success is None
                                   else "captured", limit=native_limit, reported_pass=reported_pass),
                  explicit_gate=dict(coordinates=coordinates, residual=explicit, rhs_norm=rhs_norm,
                                     limit=limit, passed=explicit_pass))
    result["status"] = native_status if explicit_pass and constraint["passed"] else "FAIL"
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    cli.add_argument("equation", choices=["MS","FS"])
    cli.add_argument("slot", type=int)
    args = cli.parse_args()
    report = replay(args.directory, args.equation, args.slot)
    print(json.dumps(report, indent=2, allow_nan=False))
    raise SystemExit({"PASS": 0, "FAIL": 1, "INCOMPLETE": 2}[report["status"]])

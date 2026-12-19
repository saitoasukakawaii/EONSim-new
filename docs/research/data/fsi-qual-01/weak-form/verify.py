"""Reassemble a conforming FSI frozen state and check the returned Newton direction."""

import argparse
from dataclasses import dataclass
from functools import partial
import hashlib
import json
import math
from pathlib import Path
import struct

import numpy as np

import weak_form as weak


RATES = ("fluid_rate", "solid_displacement", "solid_acceleration", "mesh_velocity", "mesh_acceleration")
SLOTS = ("u_x", "u_y", "u_z", "pressure", "ale_x", "ale_y", "ale_z", "wall_vx", "wall_vy", "wall_vz")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for block in iter(lambda: stream.read(1024*1024), b""):
            digest.update(block)
        return digest.hexdigest()


@dataclass(frozen=True)
class Protocol:
    residual_atol: float
    residual_rtol: float
    linear_atol: float
    linear_rtol: float
    action_atol: float
    action_rtol: float
    rhs_sign: int

    def __post_init__(self):
        require(self.rhs_sign in (-1, 1), "rhs_sign must be +1 or -1")
        pairs = ((self.residual_atol, self.residual_rtol), (self.linear_atol, self.linear_rtol),
                 (self.action_atol, self.action_rtol))
        require(all(math.isfinite(a) and a > 0 and math.isfinite(r) and r >= 0 for a,r in pairs),
                "Absolute budgets must be positive and relative terms nonnegative")


def read_capture(path):
    """Read PETSc binary Vec in big-endian int32/real64 without a PETSc runtime."""
    arrays = []
    with path.open("rb") as stream:
        for _ in range(4):
            header = stream.read(8)
            require(len(header) == 8, "Truncated PETSc Vec header")
            class_id, n = struct.unpack(">ii", header)
            require(class_id == 1211214 and n > 0, "Expected a real PETSc Vec")
            require(not arrays or len(arrays[0]) == n, "Vec sizes differ")
            data = np.fromfile(stream, ">f8", count=n).astype(np.float64)
            require(len(data) == n and np.isfinite(data).all(), "Truncated or nonfinite PETSc Vec")
            arrays.append(data)
        require(not stream.read(1), "Expected exactly four Vec and no trailing bytes")
    return arrays


def bundle(path, rows, expected):
    required = {"xyz", "fluid_tets", "solid_tets", "pressure_faces", "pressure_parent", "free_row", "previous", *RATES}
    with np.load(path, allow_pickle=False) as file:
        require(set(file.files) == required, "Unexpected mesh/history arrays")
        data = {key: file[key] for key in required}
    x = data["xyz"]
    require(x.ndim == 2 and x.shape[1] == 3 and len(x) > 0, "Expected node coordinates of shape (points,3)")
    n = len(x)
    for name, shape in (("xyz", (n,3)), ("previous", (n,10)), *((key,(n,3)) for key in RATES)):
        values = data[name]
        require(values.shape == shape and values.dtype.kind == "f" and np.isfinite(values).all(), name)
        data[name] = values.astype(np.float64, copy=False)
    for name, width in (("fluid_tets",4),("solid_tets",4),("pressure_faces",3)):
        indices = data[name]
        require(indices.ndim == 2 and indices.shape[1] == width and len(indices) > 0 and indices.dtype.kind in "iu" and
                np.all((indices >= 0) & (indices < n)), name)
        ordered = np.sort(indices, axis=1)
        require(np.all(np.diff(ordered, axis=1) > 0) and len(np.unique(ordered,axis=0)) == len(ordered),
                f"Repeated nodes or connectivity in {name}")
        data[name] = indices.astype(np.int64, copy=False)
    fluid, solid, faces, parent = (data[k] for k in ("fluid_tets", "solid_tets", "pressure_faces", "pressure_parent"))
    require(parent.shape == (len(faces),) and parent.dtype.kind in "iu" and np.all((parent >= 0) & (parent < len(fluid))),
            "Invalid pressure parent index")
    other = ~np.any(fluid[parent,:,None] == faces[:,None,:], axis=2)
    require(np.all(other.sum(axis=1) == 1), "Pressure triangle does not belong to its fluid parent")
    all_fluid_faces = [np.sort(fluid[:,vertices],axis=1) for vertices in ((1,2,3),(0,2,3),(0,1,3),(0,1,2))]
    _, origin, incidence = np.unique(np.vstack((*all_fluid_faces,np.sort(faces,axis=1))), axis=0,
                                    return_inverse=True, return_counts=True)
    require(np.all(incidence[origin[-len(faces):]] == 2), "A pressure triangle must be an exterior fluid face")
    data["pressure_opposite"] = fluid[parent][other]
    in_fluid = np.zeros(n, dtype=bool)
    in_solid = np.zeros(n, dtype=bool)
    in_fluid[fluid] = True
    in_solid[solid] = True
    require(np.all(in_fluid | in_solid), "Bundle contains unused points")
    interface = in_fluid & in_solid
    require(interface.any(), "No conforming interface")
    data["interface"] = interface
    root = data["free_row"]
    require(root.shape == (n,10) and root.dtype.kind == "i" and np.all((root >= -1) & (root < rows)), "Invalid free-row map")
    require(np.all(root[~in_fluid,:7] == -1) and np.all(root[~in_solid,7:] == -1), "Free row on an inactive domain slot")
    require(np.array_equal(root[interface,:3], root[interface,7:]) and np.array_equal(root[interface,4:7], root[interface,7:]),
            "Conforming interface maps must share solid velocity roots")
    representatives = root.copy()
    representatives[interface,:3] = -1
    representatives[interface,4:7] = -1
    node, slot = np.where(representatives >= 0)
    ordering = np.argsort(representatives[node,slot])
    require(np.array_equal(representatives[node[ordering],slot[ordering]], np.arange(rows)), "Free roots must each have one representative")
    data["representative"] = np.column_stack((node[ordering], slot[ordering]))
    counts = dict(points=n, fluid_tets=len(fluid), solid_tets=len(solid), pressure_faces=len(faces), free_rows=rows)
    require(counts == expected, f"Bundle coverage differs from expected counts: {counts}")
    return data, counts


@dataclass
class Batch:
    kind: str
    start: int
    nodes: np.ndarray
    test: np.ndarray
    trial: np.ndarray
    scale: np.ndarray
    local: np.ndarray
    physics: weak.Physics
    evaluator: object
    args: tuple

    def apply(self, q, split=False):
        return self.evaluator(q, self.physics, *self.args, split=split)


def make_batches(data, state, physics, size, *, extended_wall=False, cofactor_wall=False):
    require(not (extended_wall and cofactor_wall), "Choose one extended wall audit")
    x, old, root, interface = (data[k] for k in ("xyz", "previous", "free_row", "interface"))
    u_ref, ale_ref, ale_factor, v_ref, d_ref, mass = weak.time_lifts(physics, old, data, interface)
    stage = np.where(root >= 0, state[root], 0.)
    scale = np.ones_like(stage)
    scale[interface,4:7] = physics.wall_beta_over_gamma * physics.dt
    stage *= scale
    stage[interface,4:7] += d_ref[interface]
    test = root.copy()
    test[interface,4:7] = -1
    # Keep the ALE interface lift and fluid mass factor unchanged in every audit.
    wall_mass = mass
    wall_evaluator = weak.solid
    if extended_wall or cofactor_wall:
        require(np.finfo(np.longdouble).nmant > 52, "extended precision unavailable")
        h, af, q = map(np.longdouble, (physics.dt, physics.alpha_f, physics.wall_beta_over_gamma))
        d_ref = (data["solid_displacement"].astype(np.longdouble)
                 + h*(af-q)*old[:, 7:10].astype(np.longdouble)
                 + af*h*h*(np.longdouble("0.5")-q)*data["solid_acceleration"].astype(np.longdouble))
        if cofactor_wall:
            am, gamma = map(np.longdouble, (physics.alpha_m, physics.gamma))
            v_ref = (old[:, 7:10].astype(np.longdouble)
                     + af*h*(1 - gamma/am)*data["solid_acceleration"].astype(np.longdouble))
            wall_mass = am / (af*gamma*h)
            wall_evaluator = partial(weak.solid, cofactor=True)
    accepted = x + old[:,4:7]
    deformed = x + stage[:,4:7]
    batches = []
    for key, end, evaluator in (("fluid_tets", slice(0,7), weak.fluid), ("solid_tets", slice(7,10), wall_evaluator),
                                ("pressure_faces", slice(0,7), weak.pressure_face)):
        elems = data[key]
        for i in range(0,len(elems),size):
            nodes = elems[i:i+size]
            test_slots = test[nodes, end]
            if key == "fluid_tets":
                base, _ = weak.tetrahedron(x[nodes])
                previous, grad = weak.tetrahedron(accepted[nodes])
                current, _ = weak.tetrahedron(deformed[nodes])
                require(np.all((previous/base > 0) & (current/base > 0)), "Inverted accepted or stage ALE cell")
                args = (x[nodes], old[nodes,4:7], grad, (u_ref[nodes],ale_ref[nodes],ale_factor[nodes],mass))
            elif key == "solid_tets":
                coordinates = x[nodes].astype(np.longdouble) if cofactor_wall else x[nodes]
                det, grad = weak.tetrahedron(coordinates)
                if extended_wall:
                    _, grad = weak.tetrahedron(x[nodes].astype(np.longdouble))
                args = (weak.volume(det), grad, v_ref[nodes], d_ref[nodes], wall_mass)
            else:
                test_slots = test[nodes,:3]
                other = data["pressure_opposite"][i:i+size]
                args = (x[nodes], deformed[other], ale_ref[nodes], ale_factor[nodes])
            batches.append(Batch(key, i, nodes, test_slots, root[nodes,end], scale[nodes,end], stage[nodes,end],
                                 physics, evaluator, args))
    return batches


def scatter(target, slots, local):
    keep = slots >= 0
    np.add.at(target, slots[keep], local[keep])


def row_contributions(batches, root):
    result = []
    for batch in batches:
        if not np.any(batch.test == root):
            continue
        for term, cols, values in batch.apply(batch.local, split=True):
            entities, nodes, components = np.where(batch.test[:,:,cols] == root)
            result.extend(dict(term=term, kind=batch.kind, entity=batch.start+int(i), node=int(batch.nodes[i,j]),
                               value=float(values[i,j,k])) for i,j,k in zip(entities,nodes,components))
    return result


def sparse_piece(batch, rows, step):
    from scipy.sparse import coo_matrix
    test = batch.test.reshape(len(batch.nodes),-1)
    trial = batch.trial.reshape(len(batch.nodes),-1)
    q = batch.local.astype(np.complex128)
    values = np.empty((len(q),test.shape[1],trial.shape[1]))
    for col in range(trial.shape[1]):
        i, j = divmod(col,q.shape[2])
        q[:,i,j].imag = step * batch.scale[:,i,j]
        values[:,:,col] = batch.apply(q).imag.reshape(test.shape) / step
        q[:,i,j].imag = 0
    a, b, c = np.where((test[:,:,None]>=0) & (trial[:,None,:]>=0) & (values!=0))
    return coo_matrix((values[a,b,c], (test[a,b],trial[a,c])), shape=(rows,rows)).tocsr()


def check_equations(data, counts, vectors, physics, protocol, batch_size, assemble, *,
                    extended_wall=False, cofactor_wall=False):
    state, b, delta, dut_action = vectors
    batches = make_batches(data, state, physics, batch_size,
                           extended_wall=extended_wall, cofactor_wall=cofactor_wall)
    complex_step = 1e-28
    residual, scale, action = (np.zeros_like(state) for _ in range(3))
    sparse_levels = {}
    for batch in batches:
        for _, cols, value in batch.apply(batch.local, split=True):
            scatter(residual,batch.test[:,:,cols],value)
            scatter(scale,batch.test[:,:,cols],abs(value))
        direction = np.where(batch.trial >= 0, delta[batch.trial] * batch.scale, 0.)
        perturbed = batch.local + 1j * complex_step * direction
        scatter(action,batch.test,batch.apply(perturbed).imag / complex_step)
        if assemble:
            matrix = sparse_piece(batch,len(state),complex_step)
            level = 0
            while level in sparse_levels:
                matrix = sparse_levels.pop(level) + matrix
                level += 1
            sparse_levels[level] = matrix
    require(all(np.isfinite(v).all() for v in (residual,scale,action)), "Independent weak form yielded nonfinite data")
    error = residual - protocol.rhs_sign*b
    limits = protocol.residual_atol + protocol.residual_rtol*scale
    ratios = abs(error) / limits
    worst = int(np.argmax(ratios))
    failing = np.flatnonzero(ratios > 1)

    def describe(row):
        node, slot = data["representative"][row]
        return dict(row=row, node=int(node), component=SLOTS[slot], signed_error=float(error[row]),
                    limit=float(limits[row]), contributions=row_contributions(batches,row))

    norm = np.linalg.norm
    linear_limit = float(max(protocol.linear_atol, protocol.linear_rtol*norm(b)))
    action_limit = float(max(protocol.action_atol, protocol.action_rtol*norm(action)))
    delta_error = float(norm(action - b))
    dut_error = float(norm(action - dut_action))
    worst_linear = int(np.argmax(abs(action - b)))
    linear_node, linear_slot = data["representative"][worst_linear]
    worst_dut = int(np.argmax(abs(action - dut_action)))
    dut_node, dut_slot = data["representative"][worst_dut]
    result = dict(coverage=counts, residual=dict(l2_error=float(norm(error)), max_row_ratio=float(ratios[worst]),
                  worst=describe(worst), first_failed=describe(int(failing[0])) if len(failing) else None),
                  independent_linear=dict(l2_true_residual=delta_error, limit=float(linear_limit), passed=delta_error <= linear_limit,
                                          worst=dict(row=worst_linear,node=int(linear_node),component=SLOTS[linear_slot],
                                                     signed_error=float(action[worst_linear]-b[worst_linear]))),
                  dut_cross_check=dict(difference_l2=dut_error, limit=float(action_limit), agrees=dut_error <= action_limit,
                                       worst=dict(row=worst_dut, node=int(dut_node), component=SLOTS[dut_slot],
                                                  signed_error=float(action[worst_dut]-dut_action[worst_dut]))))
    accepted = not len(failing) and delta_error <= linear_limit
    if assemble:
        matrix = sum(sparse_levels.values())
        assembled_action = matrix @ delta
        true_residual = float(norm(assembled_action - b))
        difference = float(norm(assembled_action - action))
        result["independent_csr"] = dict(nnz=int(matrix.nnz), l2_true_residual=true_residual,
                                         difference_from_direction_l2=difference,
                                         passed=true_residual <= linear_limit and difference <= action_limit)
        accepted = accepted and result["independent_csr"]["passed"]
    result["independent_passed"] = accepted
    if cofactor_wall:
        result["wall_arithmetic"] = "cofactor_longdouble"
    result["passed"] = accepted and result["dut_cross_check"]["agrees"]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle", type=Path, required=True, help="Canonical mesh, row map and predecessor NPZ")
    parser.add_argument("--capture", type=Path, required=True, help="PETSc state, b, returned delta, DUT J delta")
    parser.add_argument("--settings", type=Path, required=True, help="Physics, protocol and independently known counts JSON")
    parser.add_argument("--output", type=Path, required=True, help="Write the private verification receipt here")
    parser.add_argument("--batch-size", type=int, default=4096)
    parser.add_argument("--assemble", action="store_true", help="Independently assemble the CSR operator (requires SciPy)")
    parser.add_argument("--cofactor-wall", action="store_true",
                        help="Audit wall inertia and M94 stress with extended precision and relative displacements")
    args = parser.parse_args()
    if args.batch_size <= 0:
        parser.error("--batch-size must be positive")
    inputs = {name:getattr(args,name) for name in ("bundle","capture","settings")}
    if args.output.resolve() in {path.resolve() for path in inputs.values()}:
        parser.error("--output must differ from every input")
    fingerprints = {name:sha256(path) for name,path in inputs.items()}
    settings = json.loads(args.settings.read_text(encoding="utf-8"))
    vectors = read_capture(args.capture)
    data, counts = bundle(args.bundle,len(vectors[0]),settings["expected_counts"])
    result = check_equations(data,counts,vectors,weak.Physics(**settings["physics"]),
                             Protocol(**settings["protocol"]),args.batch_size,args.assemble,
                             cofactor_wall=args.cofactor_wall)
    require(all(fingerprints[name] == sha256(path) for name,path in inputs.items()), "An input changed during verification")
    result["inputs_sha256"] = fingerprints
    args.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    return int(not result["passed"])


if __name__ == "__main__":
    raise SystemExit(main())

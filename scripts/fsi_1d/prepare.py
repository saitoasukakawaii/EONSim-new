"""Check matching domains, then emit SI meshes for exact coordinate lookup."""

import json

from .mesh import Mesh, pair, require


def prepare(config, write=True):
    base = config.parent
    spec = json.loads(config.read_text(encoding="utf-8"))
    out = base / spec["output"]
    out.mkdir(parents=True, exist_ok=True)
    root = base / spec["mesh_root"]
    scale = float(spec["mesh_to_m"])
    require(scale > 0, "Invalid length unit")
    fluid = Mesh.read(spec["fluid"], root, scale)
    solid = Mesh.read(spec["solid"], root, scale)
    a, b = pair(fluid, solid, spec["wall"], spec["inner"])
    changed = fluid.flatten_inlet(spec["inlet"], spec.get("flatten_tolerance_m", 0.0))
    solid.x[a] = fluid.x[b]
    pair(fluid, solid, spec["wall"], spec["inner"])
    info = {
        "fluid_nodes": len(fluid.x),
        "fluid_tets": len(fluid.tet),
        "solid_nodes": len(solid.x),
        "solid_tets": len(solid.tet),
        "shared_nodes": len(a),
        "inlet_shift_m": changed,
        "inlet_normal_error": fluid.normal(spec["inlet"])[1],
    }
    print("Paired mesh", info, flush=True)
    if write:
        fluid.write(out / "fluid.msh", 1)
        solid.write(out / "solid.msh", 2)
    from .audit import check_mesh

    check_mesh(out / "solid.msh", solid, 2)
    return spec, out, fluid, info

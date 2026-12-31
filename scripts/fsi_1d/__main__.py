"""Prepare the initial state without launching EONSim."""

import argparse
import json
from pathlib import Path

import numpy as np

from .audit import audit
from .cuts import sections
from .mapping import boundary, map_field, skeleton
from .mesh import require
from .prepare import prepare
from .projection import metrics, operators, project, reduce_cell_divergence


def build(config, write_mesh=True, reuse_projection=False):
    spec, out, mesh, info = prepare(config, write_mesh)
    base = config.parent
    stations, labels, raw = skeleton(spec, base)
    wall = np.unique(mesh.faces[spec["wall"]])
    blocks, mass, graph, g, vol = operators(mesh.x, mesh.tet)
    print("Mapping stations", len(stations), flush=True)
    p, u, code, names = map_field(mesh, graph, stations, labels, wall)
    fixed, w, details, models, inlet = boundary(mesh, spec, base, p, u)
    before, _ = metrics(mesh.tet, g, vol, u)
    print("Before", before, flush=True)
    goals, extra = sections(spec, raw, mesh, u, details)
    passes = spec.get("divergence_smoothing", 0)
    if reuse_projection:
        require(
            passes > 0 and not write_mesh, "Refinement requires a prior mesh and a positive pass count"
        )
        previous = audit(out, spec, mesh, raw)
        require(
            previous["section_targets_ml_s"] == goals
            and previous["segments"] == names
            and not previous.get("smoothing_passes"),
            "Invalid first-pass solution",
        )
        v = np.loadtxt(out / "initial.dat")[:, 3:6]
        it = previous["iterations"]
    else:
        v, it = project(blocks, mass, fixed, u, extra)
    first, _ = metrics(mesh.tet, g, vol, v)
    if passes:
        proposal = reduce_cell_divergence(mesh.tet, g, vol, fixed, v, passes)
        print("Cell smoothing", first, metrics(mesh.tet, g, vol, proposal)[0], flush=True)
        refined, more = project(blocks, mass, fixed, proposal, extra)
        it += more
        if metrics(mesh.tet, g, vol, refined)[0]["div_rms_per_s"] < first["div_rms_per_s"]:
            v = refined
        else:
            passes = 0
    after, div = metrics(mesh.tet, g, vol, v)
    print("Projected", it, after, "speed", np.linalg.norm(v, axis=1).max(), flush=True)
    require(np.array_equal(v[fixed], u[fixed]), "Projection changed a trace")
    data = np.column_stack((mesh.x, v, p, w))
    require(np.isfinite(data).all() and np.all(w >= 0), "Nonfinite field or negative weight")
    np.savetxt(out / "initial.dat", data, fmt="%.17g")
    mesh.preview(
        out / "initial.vtu",
        {"velocity_m_s": v, "pressure_Pa": p, "profile": w, "segment": code},
        {"divergence_per_s": div},
    )
    domains = {
        "solid_mesh": "solid.msh",
        "fluid_region": 1,
        "solid_region": 2,
        "fluid_interface": spec["wall"],
        "solid_interface": spec["inner"],
        "pressure_tags": sorted(spec["ports"].values()),
        "rcr_outlets": models,
    }
    cfg = {"fsi": {"initial_field_file": "initial.dat", "inlet": inlet, "domains": domains}}
    (out / "initialization.yaml").write_text(
        json.dumps(cfg, indent=2, allow_nan=False), encoding="ascii"
    )
    report = {
        "mesh": info,
        "ports": details,
        "before": before,
        "after": after,
        "iterations": it,
        "first_projection": first,
        "smoothing_passes": passes,
        "segments": names,
        "section_targets_ml_s": goals,
    }
    (out / "mapping.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    audit(out, spec, mesh, raw)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path)
    parser.add_argument("--reuse-mesh", action="store_true")
    parser.add_argument("--reuse-projection", action="store_true")
    args = parser.parse_args()
    build(args.config, not args.reuse_mesh, args.reuse_projection)

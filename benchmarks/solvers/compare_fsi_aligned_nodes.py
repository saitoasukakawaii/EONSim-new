#!/usr/bin/env python3
"""Compare different element families at shared O-grid nodes of one timed trial.

No interpolation, cell-volume weighting or exact-solution assumption. Use
compare_fsi_volume_fields.py for solver equivalence on identical discretizations.
"""
import argparse
import math
from pathlib import Path

from benchmark_fsi_volumes import read, require, write
from compare_fsi_volume_fields import decode, identity


def nodes(run, domain):
    _, ranks, mesh = identity(run)
    solid = domain == "solid"
    stem = "tube_solid" if solid else "tube"
    displacement = "displacement" if solid else "mesh_displacement"
    scale = max(mesh[key] for key in ("radius", "thickness", "length"))
    counts = 0
    result = {}
    for rank in range(ranks):
        suffix = f"_rank{rank}" if ranks > 1 else ""
        n, cells, a = decode(run/(stem+suffix+".vtu"))
        counts += cells
        if not cells:
            continue
        names = ["velocity", displacement] if solid else ["velocity", displacement, "pressure"]
        for i in set(a["connectivity"]):
            require(0 <= i < n, "Invalid VTK connectivity")
            xyz = tuple(a["coordinates"][j]-a[displacement][j] for j in range(3*i, 3*i+3))
            # The key is for finding candidates only. Require distinct nodes
            # and check the actual reference coordinates again before use.
            key = tuple(round(x/scale, 10) for x in xyz)
            fields = {k: tuple(a[k][3*i:3*i+3]) if k != "pressure" else (a[k][i],) for k in names}
            require(all(math.isfinite(v) for u in fields.values() for v in u), "Nonfinite nodal output")
            row = (a["mesh_node_id"][i], xyz, fields)
            if key in result:
                require(result[key] == row, "Coincident distinct nodes or inconsistent ghost values")
            else:
                result[key] = row
    require(len(result) == mesh[domain]["nodes"] and len({r[0] for r in result.values()}) == len(result)
            and counts == sum(mesh[domain]["volumes"].values()), "Missing nodes or cells")
    return result


def compare(study, trial=1):
    doc = read(study/"results.json")
    first = study/f"run-{trial}"/"tet"
    case, ranks, mesh = identity(first)
    require(all(s["volumes"].keys() == {"Tet4"} for s in (mesh["fluid"], mesh["solid"])),
            "Expected a pure Tet4 control")
    keys = ("side", "radial", "layers", "wall", "axial", "radius", "thickness", "length")
    tol = 2.e-13*max(mesh[k] for k in ("radius", "thickness", "length"))
    checks = {}
    for domain in ("fluid", "solid"):
        reference = nodes(first, domain)
        for name in doc["meshes"]:
            if not name.startswith("aligned-"):
                continue
            run = first.parent/name
            other, size, geo = identity(run)
            require(case == other and ranks == size and all(mesh[k] == geo[k] for k in keys),
                    f"Incompatible tube settings for {name}")
            candidate = nodes(run, domain)
            require(reference.keys() <= candidate.keys(), f"Missing O-grid nodes for {name}")
            distance = max(math.dist(entry[1], candidate[k][1]) for k, entry in reference.items())
            require(distance < tol, f"Reference coordinates disagree for {name}")
            results = {}
            for field in next(iter(reference.values()))[2]:
                diffs, squares = [], []
                for k, (_, _, row) in reference.items():
                    for x, y in zip(row[field], candidate[k][2][field], strict=True):
                        diffs.append(abs(x-y))
                        squares.append(x*x)
                ref = math.fsum(squares)
                results[field] = dict(max_abs=max(diffs), relative_l2=(
                    math.sqrt(math.fsum(x*x for x in diffs)/ref) if ref else None))
            checks.setdefault(name, {})[domain] = dict(nodes=len(reference), extra_nodes=len(candidate)-len(reference),
                                                       max_reference_distance=distance, fields=results)
    require(checks, "Generate a study with --aligned")
    return dict(trial=trial, reference="tet", ranks=ranks, steps=case["fsi"]["steps"], comparisons=checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", type=Path, help="Directory containing results.json and run-N")
    parser.add_argument("--trial", type=int, default=1)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = compare(args.study.resolve(), args.trial)
    args.out.parent.mkdir(exist_ok=True, parents=True)
    write(args.out, result)
    for kind, data in result["comparisons"].items():
        print(kind, *(f"{d}:{key}={v['relative_l2']}" for d, row in data.items()
                      for key, v in row["fields"].items()))

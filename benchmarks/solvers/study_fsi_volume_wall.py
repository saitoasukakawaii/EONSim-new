#!/usr/bin/env python3
"""Separate wall and fluid discretization effects on the benchmark O-grid.

Reuse the existing Tet4 and aligned Tet4/Prism6 runs. Only new configurations
are solved. Run from the repository root with the same Linux MPI environment.
"""
import argparse
import math
import os
import subprocess
from pathlib import Path
from types import SimpleNamespace

from benchmark_fsi_volumes import ROOT, check, digest, generate, prepare, read, require, source_id, write
from compare_fsi_aligned_nodes import nodes


def execute(cmd, log):
    """Only solve quality is compared in this study, without RSS sampling."""
    with log.open("w", encoding="utf8") as stream:
        subprocess.run(list(map(str, cmd)), check=True, stdout=stream, stderr=subprocess.STDOUT)
    require(log.read_text(encoding="utf8", errors="replace").count("status=success") == 1, f"Incomplete {log}")


def collect(directory, geometry):
    """Read each physical node once, then retain a separate interface subset."""
    fluid = nodes(directory, "fluid")
    solid = nodes(directory, "solid")
    trace = {k: solid[k] for k in solid.keys() & fluid.keys()}
    require(len(trace) == geometry["sectors"]*(geometry["axial"]+1), "Missing interface nodes")
    for key, (_, point, fields) in trace.items():
        values = fluid[key][2]
        require(abs(math.hypot(*point[1:])-geometry["radius"]) < 1.e-12, "Unexpected interface point")
        require(math.dist(fields["displacement"], values["mesh_displacement"]) < 1.e-12
                and math.dist(fields["velocity"], values["velocity"]) < 1.e-12, "Interface mismatch")
    return {"fluid": fluid, "solid": solid, "interface": trace}


def compare(a, b, equal_wall=True):
    """Discrete node norms, referenced to a. No spatial interpolation."""
    report = {}
    for domain, field in (("fluid", "velocity"), ("fluid", "pressure"),
                          ("solid", "displacement"), ("interface", "displacement")):
        if domain == "solid" and not equal_wall:
            continue
        x, y = a[domain], b[domain]
        require(x.keys() == y.keys(), f"Different node sets for {domain}")
        error, reference = [], []
        for key, (_, point, fields) in x.items():
            require(math.dist(point, y[key][1]) < 2.e-12, "Incompatible coordinates")
            for u, v in zip(fields[field], y[key][2][field], strict=True):
                error.append(abs(u-v))
                reference.append(abs(u))
        norm = math.fsum(s*s for s in reference)
        require(norm > 0., f"Empty reference for {domain} {field}")
        report[domain+"_"+field] = dict(nodes=len(x), max_abs=max(error), reference_max=max(reference),
                                        relative_l2=math.sqrt(math.fsum(e*e for e in error)/norm))
    return report


def solve(args, study, data, tag, wall, tet_wall):
    meta, mesh = study["metadata"], study["meshes"]["aligned-tet-prism"]
    setup = args.out/"inputs"/tag
    source = setup/"tet-prism"
    ranks, steps = meta["ranks"], meta["steps"]
    work = args.out/"run-1"/tag
    sizes = (mesh["side"], mesh["radial"], mesh["layers"], wall, mesh["axial"])
    case = source/"case.json"
    parts = source/f"parts{ranks}"
    if tag not in data["runs"]:
        if not parts.exists():
            generate(source, "tet-prism", *sizes, steps=steps, tet_wall=tet_wall)
            execute([args.exe, "-case", case, "-prepare", parts, "-parts", ranks], source/"prep.log")
        else:
            require(args.resume and "status=success" in (source/"prep.log").read_text(encoding="utf8"),
                    f"Unexpected or incomplete partition for {tag}")
        require(digest(source/"fluid.msh") == data["metadata"]["fluid_sha256"], "Changed fluid mesh")
        if tet_wall and wall == mesh["wall"]:
            require(digest(source/"solid.msh") == data["metadata"]["tet_wall_sha256"], "Changed Tet4 wall")
    opts = SimpleNamespace(inputs=setup, ranks=ranks, steps=steps, reuse_inputs=True, mapped_high_order=False)
    geo, cfg = prepare(opts, "tet-prism", sizes)
    require(cfg == study["case"], "Physics changed")
    expected = "Tet4" if tet_wall else "Prism6"
    require(geo["solid"]["volumes"].keys() == {expected}, f"Unexpected wall type in {tag}")
    if tag in data["runs"]:
        require(geo == data["meshes"][tag] and digest(work/"solver.log") == data["runs"][tag][0]["log_sha256"],
                f"Changed existing result for {tag}")
        return work
    print(f"start {tag} cells={geo['cells']}", flush=True)
    work.mkdir(parents=True, exist_ok=True)
    cmd = [*meta["launch"], args.exe, "-case", case, "-partition", parts, *meta["options"],
           "-output", work/"tube.vtu", "-stop_after", steps]
    execute(cmd, work/"solver.log")
    result = check(work, steps, ranks, geo, cfg["fsi"]["dt"], meta["backend"])
    result.update(log_sha256=digest(work/"solver.log"), history_sha256=digest(work/"tube.csv"))
    data["runs"][tag] = [result]
    data["meshes"][tag] = geo
    data["order"].append([1, tag])
    write(args.out/"results.json", data)
    print(f"done {tag} dofs={result['dofs']} KSP={sum(result['iterations'])}", flush=True)
    return work


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("study", "inputs", "exe", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--extra-wall", type=int, nargs="+", default=[4, 8])
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    require(Path.cwd() == ROOT, "Run from the repository root")
    parent = args.study/"results.json"
    study = read(parent)
    meta, geo = study["metadata"], study["meshes"]["aligned-tet-prism"]
    require(meta["size"] == "medium" and meta["backend"] == "m5" and not meta["mapped_options"],
            "Expected a medium M5 study with default integration")
    require(digest(args.exe) == meta["executables_sha256"]["candidate"] and source_id() == meta["source_sha256"]
            and digest(ROOT/"cases/fsi/generate_mixed_tube.py") == meta["generator_sha256"]
            and all(digest(ROOT/p) == d for p, d in meta["files_sha256"].items()), "Changed build or options")
    for name in ("tet", "aligned-tet-prism"):
        cfg = SimpleNamespace(inputs=args.inputs, ranks=meta["ranks"], steps=meta["steps"],
                              reuse_inputs=True, mapped_high_order=False)
        grid = study["meshes"][name]
        dims = tuple(grid[k] for k in ("side", "radial", "layers", "wall", "axial"))
        ref, case = prepare(cfg, name, dims)
        require(case == study["case"] and ref["input_sha256"] == grid["input_sha256"], "Changed parent input")
    os.environ.update(meta["environment"])
    args.out.mkdir(exist_ok=True, parents=True)
    manifest = args.out/"results.json"
    settings = dict(ranks=meta["ranks"], steps=meta["steps"], parent_sha256=digest(parent),
                    executable_sha256=digest(args.exe), runner_sha256=digest(Path(__file__)),
                    fluid_sha256=digest(args.inputs/"aligned-tet-prism"/"fluid.msh"),
                    tet_wall_sha256=digest(args.inputs/"tet"/"solid.msh"))
    data = dict(metadata=settings, case=study["case"], meshes={}, runs={}, order=[], comparisons={})
    if manifest.exists():
        require(args.resume, "Select a new output directory or --resume")
        data = read(manifest)
        require(data["metadata"] == settings, "Incompatible restart")
    depth = geo["wall"]
    require(all(n > depth for n in args.extra_wall), "Additional walls must be finer")
    original = args.study/"run-1"
    previous = {}
    for wall in [depth, *sorted(set(args.extra_wall))]:
        sample = {}
        for family in ("tet", "prism"):
            if family == "prism" and wall == depth:
                path = original/"aligned-tet-prism"
            else:
                path = solve(args, study, data, f"{family}-wall-{wall}", wall, family == "tet")
            sample[family] = collect(path, geo)
        pairs = data["comparisons"]
        if wall == depth:
            pairs["fluid_only"] = compare(collect(original/"tet", geo), sample["tet"])
        else:
            for family in ("tet", "prism"):
                pairs[f"{family}_refine_{last}_{wall}"] = compare(previous[family], sample[family], equal_wall=False)
        pairs[f"wall_only_{wall}"] = compare(sample["tet"], sample["prism"])
        write(manifest, data)
        print("wall", wall, {k: v["relative_l2"] for k, v in pairs[f"wall_only_{wall}"].items()}, flush=True)
        previous, last = sample, wall


if __name__ == "__main__":
    main()

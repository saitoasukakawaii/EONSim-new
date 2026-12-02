"""Compare identical physical startup probes across non-nested Tet4 tube grids."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

import numpy as np
from scipy.spatial import cKDTree

P0 = Path("/home/shuoxing/workspace/fsi-scalable-10-runs/c20-128-newpath-20261201T140247Z-KwKexf")
sys.path.insert(0, str(P0))
from c20_inputs import DATA, W, digest, pin, read, read_mesh, require
import benchmark_fsi_assembly as assembly

GEOMETRY = W / "fsi-scalable-10-runs/publication/grid-family-physical-preflight.json"
GEOMETRY_SHA = "aab38dd4d9439ccfa59e109807995ba0e5ec77a46252ba2e4387ed9db3d57a18"
PHASE = 4
DT = 1/32


def probes(domain):
    radii = np.linspace(.0015, .0085, 5) if domain == "fluid" else np.linspace(.01035, .01165, 5)
    return np.array([(x, r*math.cos(a), r*math.sin(a))
                     for x in np.linspace(.015, .105, 7)
                     for a in np.linspace(math.pi/24, 11*math.pi/24, 7)
                     for r in radii])


def stencils(mesh, points):
    reference, tetra, _ = mesh
    ids = np.array(sorted(reference))
    xyz = np.array([reference[int(n)] for n in ids])
    connectivity = np.array(tetra)
    vertices = xyz[np.searchsorted(ids, connectivity)]
    center = vertices.mean(axis=1)
    radius = np.sqrt(np.sum((vertices - center[:, None, :])**2, axis=2)).max()
    neighborhoods = cKDTree(center).query_ball_point(points, radius * (1 + 1e-12), return_sorted=True)
    result = []
    for index, (point, possible) in enumerate(zip(points, neighborhoods)):
        require(possible, f"Probe {index} has no nearby tetrahedra")
        tet = vertices[possible]
        basis = (tet[:, 1:, :] - tet[:, :1, :]).transpose(0, 2, 1)
        require(np.all(np.linalg.det(basis) != 0), "Degenerate Tet4 near an interior probe")
        local = np.linalg.solve(basis, (point - tet[:, 0, :])[:, :, None])[:, :, 0]
        weights = np.column_stack((1-local.sum(axis=1), local))
        face_clearance = weights.min(axis=1)
        k = int(face_clearance.argmax())
        require(face_clearance[k] >= -1e-11 and np.linalg.norm(weights[k] @ tet[k] - point) < 1e-13,
                f"Probe {index} lies outside the mesh or fails affine reconstruction")
        result.append((connectivity[possible[k]], weights[k]))
    return result


def on_nodes(fields, domain, mesh):
    suffix = "" if domain == "fluid" else "_solid"
    disp = "mesh_displacement" if domain == "fluid" else "displacement"

    def ref_key(coords):
        return tuple(round(x,11) for x in coords)

    refs = {ref_key(pos): tag for tag, pos in mesh[0].items()}
    require(len(refs) == len(mesh[0]), "Ambiguous reference coordinates")
    source_nodes = {}
    for (region, num, key), moved in fields.items():
        if region != suffix or key != "coordinates":
            continue
        key = ref_key(x-d for x,d in zip(moved, fields[suffix, num, disp]))
        require(key in refs and refs[key] not in source_nodes, "VTU reference-to-mesh mapping is inconsistent")
        source_nodes[refs[key]] = num
    require(set(source_nodes) == {tag for cell in mesh[1] for tag in cell}, "Incomplete Tet4 nodal coverage")
    return suffix, source_nodes


def observe(working, ranks, geometries, names):
    case = read(working / "case.json")
    fsi = case["fsi"]
    require(fsi["dt"] == DT and fsi["steps"] >= PHASE and fsi["output_interval"] == PHASE,
            "Expected same cold-start physical phase")
    fsi.pop("steps")  # The reference archive carries 20 steps, and the new startup runner carries 4.
    target = working / f"tube_step{PHASE}.vtu"
    fields = assembly.physical_fields(target, ranks)
    result, input_hash, output_hash = {}, {}, {}
    for domain in ("fluid", "solid"):
        path = working / f"{domain}.msh"
        input_hash[domain] = digest(path)
        require(input_hash[domain] == geometries[domain]["sha256"], f"Changed published {domain} mesh")
        mesh = read_mesh(path)
        points = probes(domain)
        shapes = stencils(mesh, points)
        suffix, mapping = on_nodes(fields, domain, mesh)
        entries = ET.parse(working / f"tube{suffix}.pvd").findall(".//DataSet")
        expected = f"tube_step{PHASE}{suffix}.pvtu" if ranks > 1 else f"tube_step{PHASE}{suffix}.vtu"
        times = [float(entry.attrib["timestep"]) for entry in entries if entry.attrib["file"] == expected]
        require(times == [PHASE*DT], "VTU index does not bind the requested physical phase")
        output_hash[domain] = [digest(working / f"tube_step{PHASE}{suffix}_rank{rank}.vtu")
                               for rank in range(ranks)]
        for name in names[domain]:
            values = np.asarray([weights @ np.asarray([fields[suffix, mapping[int(node)], name] for node in cell])
                                 for cell, weights in shapes])
            require(np.isfinite(values).all(), "Nonfinite interpolated output")
            result[domain+"/"+name] = values
    return case, result, input_hash, output_hash


def difference(a, b):
    return {key: {"rms": float(np.sqrt(np.mean(np.sum((v-b[key])**2, axis=1)))),
                  "maximum": float(np.max(np.linalg.norm(v-b[key], axis=1)))} for key,v in a.items()}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=("archived-direct-reference", "new-stage"))
    p.add_argument("--arm", action="append", nargs=3, metavar=("A/B/C", "DIRECTORY", "RANKS"), required=True)
    opts = p.parse_args()
    arms = {name: (Path(path),int(ranks)) for name,path,ranks in opts.arm}
    require(len(opts.arm)==3 and set(arms)=={"A","B","C"}, "Exactly the A, B and C arms are required")
    if opts.mode == "new-stage":
        require(len({ranks for _,ranks in arms.values()}) == 1, "New stage must use one fixed MPI layout")
    family = pin(GEOMETRY, GEOMETRY_SHA)["grids"]
    spec = read(DATA / "fsi-scalable-05/output-fields-v2.1.json")["regions"]
    cases, fields, provenance = {}, {}, {}
    for name,(path,ranks) in arms.items():
        cases[name], fields[name], inputs, outputs = observe(path, ranks, family[name], spec)
        provenance[name] = dict(path=str(path), rank_count=ranks, case_sha256=digest(path/"case.json"),
                                inputs=inputs, phase_vtu_sha256=outputs,
                                tetrahedra={d:g["tets"] for d,g in family[name].items() if d in spec})
    require(cases["A"] == cases["B"] == cases["C"], "Physics differed between meshes")
    ab, bc = difference(fields["A"],fields["B"]), difference(fields["B"],fields["C"])
    result = dict(scope=opts.mode, time_s=PHASE*DT, phase=PHASE,
                  probe_sha256={d: hashlib.sha256(probes(d).astype("<f8").tobytes()).hexdigest() for d in spec},
                  interior_probes_by_domain={d: len(probes(d)) for d in spec},
                  interpolation="Tet4 shape functions at common reference coordinates",
                  statistic="Unweighted probe RMS and maximum of nodal-interpolated vector difference",
                  provenance=provenance, differences={"A_B":ab,"B_C":bc},
                  decreasing_rms={key: bc[key]["rms"]<ab[key]["rms"] for key in ab})
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__ == "__main__":
    main()

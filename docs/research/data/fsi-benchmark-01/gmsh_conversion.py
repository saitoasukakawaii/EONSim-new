"""Write two Gmsh 2.2 input meshes and verify them with the EONSim reader."""

import hashlib
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np


REGION_TAG = {"lumen": 10, "wall": 20}
FACE_TAG = {"lumen_inlet": 1, "lumen_wall": 2, "lumen_outlet": 3,
            "wall_inlet": 11, "wall_inner": 12, "wall_outlet": 13, "wall_outer": 14}
SOURCES = ("src/mesh/mesh_import.cpp", "src/fem/tet4.cpp", "src/fem/boundary_geometry.cpp")
HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def physical_names(name, volume):
    return {(3, REGION_TAG[name]): name, **{(2, FACE_TAG[face]): face for face in volume.faces}}


def write_msh(path, name, volume):
    names = physical_names(name, volume)
    triangle_count = sum(len(face.cells) for face in volume.faces.values())
    with path.open("w", encoding="ascii", newline="\n") as stream:
        stream.write(f"$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n{len(names)}\n")
        for (dim, tag), label in sorted(names.items()):
            stream.write(f'{dim} {tag} "{label}"\n')
        stream.write(f"$EndPhysicalNames\n$Nodes\n{len(volume.points)}\n")
        for idx, (x, y, z) in enumerate(volume.points.tolist(), 1):
            stream.write(f"{idx} {x:.17g} {y:.17g} {z:.17g}\n")
        stream.write(f"$EndNodes\n$Elements\n{len(volume.tets) + triangle_count}\n")
        tag = REGION_TAG[name]
        for idx, (a, b, c, d) in enumerate(volume.tets.tolist(), 1):
            stream.write(f"{idx} 4 2 {tag} {tag} {a} {b} {c} {d}\n")
        for face_name, face in volume.faces.items():
            tag = FACE_TAG[face_name]
            for a, b, c in face.triangles.tolist():
                idx += 1
                stream.write(f"{idx} 2 2 {tag} {tag} {a} {b} {c}\n")
        stream.write("$EndElements\n")


def compare_readback(stream, name, volume, maps):
    names = physical_names(name, volume)
    expected = (len(names), len(volume.points), len(volume.tets), sum(len(f.cells) for f in volume.faces.values()))
    require(tuple(map(int, stream.readline().split())) == expected, f"{name}: changed counts")
    tags = {}
    for _ in names:
        dim, tag, label = stream.readline().split()
        tags[int(dim), int(tag)] = label
    require(tags == names, f"{name}: changed physical names or tags")
    nodes = np.loadtxt(stream, dtype=np.float64, max_rows=len(volume.points), ndmin=2)
    require(np.array_equal(nodes[:, 0], np.arange(1, len(volume.points) + 1)), f"{name}: changed node IDs")
    coords = np.ascontiguousarray(nodes[:, 1:])
    require(np.array_equal(coords.view(np.uint64), volume.points.astype(np.float64).view(np.uint64)),
            f"{name}: changed coordinates after exact promotion from Float32")
    tets = np.loadtxt(stream, dtype=np.int64, max_rows=len(volume.tets), ndmin=2)
    require(np.array_equal(tets[:, 0], np.arange(1, len(volume.tets) + 1))
            and np.all(tets[:, 1] == REGION_TAG[name]) and np.array_equal(tets[:, 2:], volume.tets),
            f"{name}: changed tetrahedral IDs, connectivity, orientation, or region")
    previous_id = len(volume.tets)
    for label, face in volume.faces.items():
        data = np.loadtxt(stream, dtype=np.int64, max_rows=len(face.cells), ndmin=2)
        ids = np.arange(previous_id + 1, previous_id + len(face.cells) + 1)
        require(np.array_equal(data[:, 0], ids) and np.array_equal(data[:, 0], maps[f"{label}_element_ids"])
                and np.all(data[:, 1] == FACE_TAG[label]), f"{label}: changed boundary IDs or tags")
        require(np.array_equal(data[:, 2], face.parents) and np.array_equal(data[:, 2], maps[f"{label}_parent_ids"]),
                f"{label}: changed parent IDs")
        require(np.array_equal(data[:, 3:], face.triangles), f"{label}: changed triangle connectivity or winding")
        node_ids = maps[f"{label}_point_node_ids"]
        require(np.array_equal(node_ids, face.nodes) and np.array_equal(node_ids[face.cells], data[:, 3:])
                and np.array_equal(coords[node_ids - 1].astype("<f4").view("<u4"), face.points.view("<u4")),
                f"{label}: changed VTP-local point map")
        previous_id += len(face.cells)
    require(not stream.read().strip(), f"{name}: extra readback records")


def write_and_verify(output, repo, compiler, volumes, node_pairs, tri_pairs):
    repo = repo.resolve()
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    filenames = ("lumen.msh", "wall.msh", "official_mesh_maps.npz")
    require(not any((output / name).exists() for name in filenames),
            "Choose a new run directory for the Gmsh conversion")
    files = {}
    with tempfile.TemporaryDirectory(prefix="readback-", dir=output) as scratch:
        work = Path(scratch)
        include = os.path.relpath(repo / "include", work)
        sources = [os.path.relpath(HERE / "readback_eonsim_gmsh.cpp", work),
                   *(os.path.relpath(repo / source, work) for source in SOURCES)]
        exe = work / "readback.exe"
        msvc = Path(compiler).stem.lower() == "cl"
        if msvc:
            flags = ["/nologo", "/std:c++17", "/utf-8", "/EHsc", "/O2", f"/I{include}", f"/Fe:{exe.name}"]
        else:
            flags = ["-std=c++17", "-O2", "-I", include, "-o", exe.name]
        command = [compiler, *flags, *sources]
        subprocess.run(command, check=True, cwd=work, capture_output=True, text=True, errors="replace")
        version = subprocess.run([compiler, "/Bv" if msvc else "--version"], cwd=work,
                                 capture_output=True, text=True, errors="replace")
        compiler_id = (version.stdout.strip() or version.stderr.strip() or compiler).splitlines()[0]
        maps = {"interface_node_ids_lumen_wall": node_pairs}
        for name, volume in volumes.items():
            row = len(volume.tets)
            for label, face in volume.faces.items():
                maps[f"{label}_element_ids"] = np.arange(row + 1, row + len(face.cells) + 1)
                maps[f"{label}_point_node_ids"] = face.nodes
                maps[f"{label}_parent_ids"] = face.parents
                row += len(face.cells)
            write_msh(work / f"{name}.msh", name, volume)
        maps["interface_element_ids_lumen_wall"] = np.column_stack(
            (maps["lumen_wall_element_ids"][tri_pairs[:, 0]], maps["wall_inner_element_ids"][tri_pairs[:, 1]]))
        map_path = work / "official_mesh_maps.npz"
        np.savez_compressed(map_path, **maps)
        with np.load(map_path, allow_pickle=False) as saved:
            require(np.array_equal(saved["interface_node_ids_lumen_wall"], node_pairs), "Changed interface node map")
            for name, volume in volumes.items():
                with tempfile.TemporaryFile(mode="w+t", encoding="ascii", dir=work) as stream:
                    subprocess.run([str(exe), f"{name}.msh"], stdout=stream, stderr=subprocess.PIPE,
                                   check=True, cwd=work, text=True, errors="replace")
                    stream.seek(0)
                    compare_readback(stream, name, volume, saved)
            require(np.array_equal(saved["interface_element_ids_lumen_wall"], maps["interface_element_ids_lumen_wall"]),
                    "Changed interface triangle map")
        for filename in filenames:
            source = work / filename
            files[filename] = {"bytes": source.stat().st_size, "sha256": digest(source)}
            source.replace(output / filename)
    return {
        "status": "PASS", "directory": output.name, "format": "Gmsh 2.2 ASCII",
        "files": files, "physical_tags": {**REGION_TAG, **FACE_TAG},
        "official_to_gmsh_volume_tags": {"0": REGION_TAG["lumen"], "1": REGION_TAG["wall"]},
        "ids": "Gmsh node and Tet4 IDs are one-based source VTU rows within each domain. Triangle IDs follow Tet4 IDs, "
               "in input face-group and VTP row order. Both VTP interfaces are retained in their respective files.",
        "sidecar": "The NPZ stores each face's VTP point-row to node ID map, polygon-row to Gmsh element ID and parent "
                   "Tet4 ID maps, and paired interface node and element IDs with columns [lumen, wall].",
        "readback": {"status": "PASS", "reader": "EONSim read_gmsh, tet4_geometry, build_boundary_facets, boundary_geometry",
                     "eonsim_checkout": repo.name,
                     "eonsim_source_sha256": {source: digest(repo / source) for source in SOURCES},
                     "compiler": compiler_id,
                     "exact_coordinates_and_ordered_connectivity": True, "parent_ids_rebuilt_from_imported_tetrahedra": True},
    }

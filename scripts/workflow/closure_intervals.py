"""Reverify linear endpoint paths, separately from the production stage GCL."""
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import sys

import numpy as np


def verify_file(path, expected):
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f"changed input {path.name}")


def flux(x, dx, u, du, triangles):
    """Cubic absolute velocity flux and signed swept volume, outward order."""
    a, b, c = x[triangles].transpose(1, 0, 2)
    da, db, dc = dx[triangles].transpose(1, 0, 2)
    e, f, de, df = b-a, c-a, db-da, dc-da
    n0 = np.cross(e, f)/2
    n1 = (np.cross(e, df)+np.cross(de, f))/2
    n2 = np.cross(de, df)/2
    v, dv = u[triangles].mean(axis=1), du[triangles].mean(axis=1)

    def dot(left, right):
        return np.sum(left*right, dtype=np.longdouble)

    q = np.array([dot(v,n0), dot(v,n1)+dot(dv,n0), dot(v,n2)+dot(dv,n1), dot(dv,n2)])
    sweep = dot((da+db+dc)/3, n0+n1/2+n2/3)
    before = dot(a, n0)/3
    after = dot(a+da, n0+n1+n2)/3
    return q, sweep, before, after


def closed_cover(faces):
    if set(faces) != {"lumen_inlet", "lumen_outlet", "lumen_wall"}:
        raise ValueError("incomplete surface labels")
    f = np.concatenate(list(faces.values()))
    if len(np.unique(np.sort(f, axis=1), axis=0)) != len(f):
        raise ValueError("duplicate face")
    edges = np.concatenate([f[:, [i, (i+1)%3]] for i in range(3)])
    keys, counts = np.unique(np.sort(edges, axis=1), return_counts=True, axis=0)
    if len(keys) == 0 or np.any(counts != 2) or len(np.unique(edges, axis=0)) != len(edges):
        raise ValueError("open, nonmanifold or misoriented surface")


def audit(mass, reader, folder, domain, faces, arm):
    directory, expected = mass.ARMS[arm]
    root = folder/directory
    manifest = root/"archive.sha256"
    verify_file(manifest, expected)
    raw = mass.inputs(reader, root, mass.checksums(manifest.read_bytes()))
    if mass.digest(raw.read(root/"case.yaml")) != mass.DECK_SHA:
        raise ValueError("deck")
    history = list(csv.DictReader(io.StringIO(raw.read(root/"eonsim_pipe3d.csv").decode("ascii"))))
    series = raw.xml(root/"eonsim_pipe3d.pvd").findall("./Collection/DataSet")
    if len(history) != 80 or len(series) != 80:
        raise ValueError("incomplete history")
    x = domain["xyz"].astype(np.longdouble)
    old_d, old_u = np.zeros_like(x), np.zeros_like(x)
    rows = []
    s = np.longdouble(2)/3
    for step, (line, entry) in enumerate(zip(history, series), 1):
        name = f"eonsim_pipe3d_step{step}.pvtu"
        dt = np.longdouble(line["accepted_dt"])
        if (int(line["step"]) != step or entry.get("file") != name
                or not abs(dt-mass.DT) <= 1e-16
                or not abs(float(entry.get("timestep"))-step*mass.DT) <= 1e-14
                or not abs(float(line["time"])-step*mass.DT) <= 1e-14
                or not abs(float(line["evaluation_time"])-(step-1+s)*mass.DT) <= 1e-14):
            raise ValueError("inconsistent stage or endpoint time")
        current = reader.eon_snapshot(raw, root/name, "lumen", domain)
        d, u = [current[k].astype(np.longdouble) for k in ("mesh_displacement", "velocity")]
        parts = {tag: flux(x+old_d, d-old_d, old_u, u-old_u, tri) for tag, tri in faces.items()}
        a, b, c, cubic = sum(item[0] for item in parts.values())
        sweep, before, after = (sum(item[i] for item in parts.values()) for i in (1,2,3))
        if not after > 0 or not before > 0:
            raise ValueError("invalid signed volume")
        stage = a+s*(b+s*(c+s*cubic))
        geometry = (after-before)-sweep
        defect = geometry+dt*(a+b/2+c/3+cubic/4)
        correction = dt*(-b/6-c/9-5*cubic/108)
        rows.append(dict(step=step, dt=float(dt), volume=float(after), geometry=float(geometry),
                         stage=float(stage), raw=float(defect), correction=float(correction),
                         corrected=float(defect-correction),
                         identity=float(defect-correction-geometry-dt*stage),
                         faces={k:[list(map(float, v[0])),float(v[1])] for k,v in parts.items()}))
        old_d, old_u = d, u
    verify_file(manifest, expected)
    metrics = {k: max(abs(r[k]) for r in rows)
               for k in ("geometry", "stage", "raw", "corrected", "identity")}
    for key in ("raw", "corrected"):
        metrics[key+"_signed"] = math.fsum(r[key] for r in rows)
        metrics[key+"_absolute"] = math.fsum(abs(r[key]) for r in rows)
    return dict(manifest=expected, scope="endpoint_path_only", metrics=metrics, rows=rows)


def main(old, reference, folder, output):
    verify_file(old/"audit_pipe_mass.py", "90c7b63493fb074f00c4922a5f582a5f804008e6c2a945094f2569a69ba5528a")
    verify_file(reference/"native_reader.py", "b6f742ee3cd8b46bbc61e781f9d7823f501a37229abd5cb4bb43f7896853b43a")
    verify_file(reference/"bundle.sha256", "e524982b6f34574da8eedc8383c0661f77fcc22236a3bacbf9d88d6966e99fc8")
    sys.path[:0] = [str(old), str(reference)]
    import audit_pipe_mass as mass
    import native_reader as reader
    assets = mass.inputs(reader, reference, mass.checksums((reference/"bundle.sha256").read_bytes()))
    mesh, *_ = reader.load_mesh(assets, reference)
    faces = mass.boundary(mesh["lumen"])
    closed_cover(faces)
    for arm in "RABC":
        result = audit(mass, reader, folder, mesh["lumen"], faces, arm)
        with (output/f"{arm}.json").open("x") as stream:
            json.dump(result, stream, allow_nan=False)
        print(arm, result["metrics"], flush=True)


if __name__ == "__main__":
    main(*(Path(path).resolve() for path in sys.argv[1:]))

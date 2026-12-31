"""Re-read the solver files and integrate flux, without entering a time loop."""

import json
from pathlib import Path

import numpy as np

from .cuts import sections
from .mapping import flux, skeleton
from .mesh import area_vectors, require


def check_mesh(path, mesh, region):
    n = len(mesh.x)
    with path.open(encoding="ascii") as f:
        require(
            [next(f).strip() for _ in range(4)]
            == ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$Nodes"],
            "Unexpected Gmsh format",
        )
        require(int(next(f)) == n, "Wrong mesh size")
        points = np.loadtxt(f, max_rows=n)
        require(np.array_equal(points[:, 0], np.arange(1, n + 1)), "Unexpected node numbering")
        require(np.array_equal(points[:, 1:], mesh.x), "Mesh coordinate mismatch")
        require(next(f).strip() == "$EndNodes" and next(f).strip() == "$Elements", "Invalid mesh layout")
        total = int(next(f))
        start = 1
        for tag, cells in [*mesh.faces.items(), (region, mesh.tet)]:
            kind = 2 if cells.shape[1] == 3 else 4
            for i in range(0, len(cells), 100000):
                expected = cells[i : i + 100000]
                data = np.loadtxt(f, dtype=np.int64, max_rows=len(expected), ndmin=2)
                require(
                    np.array_equal(data[:, 0], np.arange(start, start + len(expected)))
                    and np.all(data[:, 1:5] == [kind, 2, tag, tag])
                    and np.array_equal(data[:, 5:], expected + 1),
                    "Mesh connectivity or tag mismatch",
                )
                start += len(expected)
        require(start == total + 1 and next(f).strip() == "$EndElements", "Invalid element count")
        return points[:, 1:]


def audit(out, spec, mesh, raw):
    report = json.loads((out / "mapping.json").read_text())
    cfg = json.loads((out / "initialization.yaml").read_text())["fsi"]
    data = np.loadtxt(out / cfg["initial_field_file"])
    x = check_mesh(out / "fluid.msh", mesh, 1)
    require(
        np.array_equal(x, mesh.x)
        and data.shape == (len(x), 8)
        and np.array_equal(x, data[:, :3])
        and np.isfinite(data).all(),
        "Initial field coordinate or size mismatch",
    )
    u, p, w = data[:, 3:6], data[:, 6], data[:, 7]
    wall = np.unique(mesh.faces[spec["wall"]])
    require(np.all(w >= 0) and np.all(u[wall] == 0) and np.all(w[wall] == 0), "Wall/profile violation")
    inlet = cfg["inlet"]
    require(inlet["ramp_time"] == 0 and inlet["tag"] == spec["inlet"], "Inconsistent inlet")
    flow = inlet["flow_rate"]
    f = mesh.faces[inlet["tag"]]
    direction = np.array(flow["direction"])
    direction /= np.linalg.norm(direction)
    a = area_vectors(x, f)
    require(np.max(abs((a @ direction) / np.linalg.norm(a, axis=1) + 1)) <= 1.0e-10, "Inlet alignment")
    profile = w[:, None] * direction
    profile *= -flow["samples"][0][1] / flux(x, f, profile)
    require(
        abs(u[np.unique(f)] - profile[np.unique(f)]).max() < 1.0e-13,
        "Inlet overwrite would change field",
    )
    models = {m["tag"]: m for m in cfg["domains"]["rcr_outlets"]}
    require(
        set(models) == set(spec["ports"].values()) and len(models) == len(cfg["domains"]["rcr_outlets"]),
        "RCR tags missing or duplicated",
    )
    total = 0.0
    for item in report["ports"].values():
        tag = item["tag"]
        face = mesh.faces[tag]
        q = flux(x, face, u)
        total += q
        item["file_outward_ml_s"] = float(q * 1.0e6)
        require(abs(q * 1e6 - item["target_outward_ml_s"]) < 1.0e-8, "Incorrect port flux")
        if tag in models:
            port = models[tag]
            mismatch = p[face] - port["proximal_resistance"] * q - port["initial_capacitor_pressure"]
            item["max_rcr_error_pa"] = float(abs(mismatch).max())
            require(item["max_rcr_error_pa"] < 1.0e-7, "RCR pressure mismatch")
    # Independent local check via spatial velocity derivatives on reloaded data.
    weak = np.zeros(len(x))
    norm2 = volume = 0.0
    for first in range(0, len(mesh.tet), 50000):
        c = mesh.tet[first : first + 50000]
        dx = x[c[:, 1:]] - x[c[:, :1]]
        du = u[c[:, 1:]] - u[c[:, :1]]
        v = np.linalg.det(dx) / 6
        require(v.min() > 0, "Inverted Tet4")
        divergence = np.trace(np.linalg.solve(dx, du), axis1=1, axis2=2)
        weak += np.bincount(c.ravel(), np.repeat(v * divergence / 4, 4), minlength=len(x))
        norm2 += v @ (divergence**2)
        volume += v.sum()
    report["file"] = {
        "rows": len(x),
        "net_outward_ml_s": float(total * 1.0e6),
        "wall_max_speed_m_s": float(abs(u[wall]).max()),
        "weak_max_ml_s": float(abs(weak).max() * 1.0e6),
        "integrated_div_ml_s": float(weak.sum() * 1.0e6),
        "div_rms_per_s": float(np.sqrt(norm2 / volume)),
        "max_speed_m_s": float(np.linalg.norm(u, axis=1).max()),
        "pressure_range_pa": [float(p.min()), float(p.max())],
    }
    require(
        abs(total) * 1.0e6 < 1.0e-8 and abs(weak.sum() - total) * 1.0e6 < 1.0e-8,
        "Global flux closure or divergence theorem failure",
    )
    require(abs(weak).max() * 1.0e6 < 1.0e-7, "Weak nodal continuity tolerance exceeded")
    report["sections"] = sections(spec, raw, mesh, u)
    for key, goal in report.get("section_targets_ml_s", {}).items():
        require(
            abs(report["sections"][key]["flow_ml_s"] - goal) < 1.0e-6, "Section flow mismatch: " + key
        )
    for item in spec.get("sections", []):
        if item.get("loop", False):
            key = item["name"]
            require(
                abs(report["sections"][key]["weak_flow_ml_s"] - report["section_targets_ml_s"][key])
                < 1.0e-6,
                "Loop flux mismatch",
            )
    print("Verified", report["file"], flush=True)
    print(
        "Cuts", {k: (v["area_mm2"], v["flow_ml_s"]) for k, v in report["sections"].items()}, flush=True
    )
    (out / "audit.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    return report


if __name__ == "__main__":
    import sys

    from .prepare import prepare

    path = Path(sys.argv[1])
    spec, out, mesh, _ = prepare(path, False)
    audit(out, spec, mesh, skeleton(spec, path.parent)[2])

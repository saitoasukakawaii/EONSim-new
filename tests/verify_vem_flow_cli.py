"""Check the actual VEM flow CLI, its polygon connectivity and Poiseuille fields."""
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def verify(path):
    piece = ET.parse(path).find("./UnstructuredGrid/Piece")
    require(piece is not None and int(piece.attrib["NumberOfPoints"]) == 18
            and int(piece.attrib["NumberOfCells"]) == 3, "unexpected polygon mesh size")

    def array(section, name, count, width=1, convert=float):
        tag = "DataArray" if not name else f"DataArray[@Name='{name}']"
        node = piece.find(f"{section}/{tag}")
        require(node is not None and int(node.get("NumberOfComponents", "1")) == width,
                f"missing field or incorrect width for {name}")
        values = list(map(convert, node.text.split()))
        require(len(values) == width * count and all(map(math.isfinite, values)),
                f"invalid data in {name}")
        if width == 1:
            return values
        return [values[i:i+width] for i in range(0, len(values), width)]

    points = array("Points", "", 18, 3)
    velocity = array("PointData", "velocity", 18, 3)
    for (_, y, z), (u, v, w) in zip(points, velocity):
        require(z == 0 and abs(u-4*y*(1-y)) < 1.e-9 and abs(v) < 1.e-9 and w == 0,
                "Poiseuille trace mismatch")

    means = array("CellData", "pressure", 3)
    gradients = array("CellData", "pressure_gradient", 3, 3)
    divergence = array("CellData", "divergence_l2", 3)
    connectivity = array("Cells", "connectivity", 26, convert=int)
    offsets = array("Cells", "offsets", 3, convert=int)
    require(offsets == [10,18,26] and set(connectivity) == set(range(18)), "polygon connectivity")
    require(array("Cells", "types", 3, convert=int) == [7,7,7], "expected VTK_POLYGON")
    start = 0
    shared = {}
    for k, end in enumerate(offsets):
        ids = connectivity[start:end]
        start = end
        twice_area = first_moment = 0.
        for j in range(0,len(ids),2):
            a, m, b = ids[j], ids[j+1], ids[(j+2) % len(ids)]
            edge = tuple(sorted((a,b)))
            require(a < 8 and m >= 8 and shared.setdefault(edge, m) == m, "midpoint sharing")
            x, y, _ = points[a]
            u, v, _ = points[b]
            require(math.dist(points[m], [(x+u)/2,(y+v)/2,0]) < 1.e-12, "midpoint position")
            cross = x*v-y*u
            twice_area += cross
            first_moment += (x+u)*cross
        require(twice_area > 0, "inconsistent polygon winding")
        centroid_x = first_moment / (3*twice_area)
        require(abs(means[k]-2.8*(1-centroid_x)) < 1.e-8, "pressure mean")
        require(math.dist(gradients[k], [-2.8,0,0]) < 1.e-8, "physical pressure gradient")
        require(0 <= divergence[k] < 1.e-9, "cell divergence")
    require(len(shared) == 10, "wrong edge count")


def main():
    exe = Path(sys.argv[1]).resolve()
    case = (Path(sys.argv[2]) if len(sys.argv) > 2 else
            Path(__file__).resolve().parents[1] / "cases/vem/flow_channel.yaml")
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "channel.vtu"
        subprocess.run([exe, case, out], check=True, timeout=45)
        verify(out)
        cavity = case.with_name("flow_cavity.yaml")
        def center_velocity(source):
            subprocess.run([exe, source, out], check=True, timeout=35)
            grid = ET.parse(out).find("./UnstructuredGrid/Piece")
            div = list(map(float, grid.find("CellData/DataArray[@Name='divergence_l2']").text.split()))
            require(len(div) == 16 and math.sqrt(sum(d*d for d in div)) < 1e-10, "cavity divergence")
            v = list(map(float, grid.find("PointData/DataArray[@Name='velocity']").text.split()))
            return v[36:38]  # original vertex 12 is the center

        # Regression against the independently pivoted dense linear solve.
        steady = center_velocity(cavity)
        require(math.dist(steady, [-0.167038, 0.0590919]) < 1e-6, "steady cavity velocity")
        transient = Path(tmp) / "steps.yaml"
        transient.write_text(cavity.read_text(encoding="utf-8")+"\ndt: 0.1\nsteps: 2\n", encoding="utf-8")
        unsteady = center_velocity(transient)
        require(all(map(math.isfinite, unsteady)) and math.dist(unsteady,steady) > 1e-3,
                "transient cavity velocity")
        bad = Path(tmp) / "invalid.yaml"
        bad.write_text("model: bad_flow_model\n", encoding="utf-8")
        rejected = Path(tmp) / "failure.vtu"
        result = subprocess.run([exe, bad, rejected], timeout=30)
        require(result.returncode != 0 and not rejected.exists(), "invalid case wrote output")


if __name__ == "__main__":
    main()

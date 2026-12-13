"""One-step pressure reaction and domain ownership on direct and reused Tet4 meshes."""
import argparse
import copy
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

import h5py

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cases/fsi"))
from generate_domains import generate


def run(command, failure=None):
    result = subprocess.run(list(map(str, command)), text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, timeout=90)
    if failure is None:
        if result.returncode or "status=success" not in result.stdout:
            raise RuntimeError(result.stdout)
    elif (not result.returncode or failure not in result.stdout or
          "fsi_step=" in result.stdout or "status=success" in result.stdout):
        raise RuntimeError(f"Expected pre-solve rejection {failure!r}\n{result.stdout}")
    return result.stdout


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--executable", required=True)
    parser.add_argument("--mpiexec", required=True)
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(prefix="fsi-tags-", dir=args.work)).resolve()
    case = generate(root)
    base = json.loads(case.read_text())
    # A clamped x=1 interface gives u=0, p=constant. The force replay on
    # that interface must measure +p A, independent of the input load echo.
    base["fsi"].update(steps=1, pressure=1.75)
    base["fsi"]["domains"]["solid_constraints"].append(dict(tag=11, components=[0, 1, 2]))
    case.write_text(json.dumps(base))
    part = root / "part"
    run([args.executable, "-case", case, "-prepare", part, "-parts", 2])

    def check(label, cfg, failure=None, partition=part):
        path = root / (label + ".yaml")
        path.write_text(json.dumps(cfg))
        for mode in ("direct", "mpi"):
            command = [args.executable, "-case", path, "-output", root / f"{label}-{mode}.vtu"]
            if mode == "mpi":
                command = [args.mpiexec, "-n", 2, *command, "-partition", partition]
            log = run(command, failure)
            if failure is None:
                values = re.findall(r"^fsi_step=1\s.*?\bfluid_force=(\S+)", log, re.M)
                if len(values) != 1 or not math.isclose(float(values[0]), 1.75, rel_tol=0, abs_tol=2e-9):
                    raise AssertionError((mode, values, log))
                print(mode, "pressure reaction", values[0])
            else:
                print(mode, label, "rejected", failure)

    check("clamped", base)
    for key, tag in (("pressure_tags", 12), ("pressure_tags", 99),
                     ("fluid_constraints", 13), ("mesh_constraints", 14),
                     ("solid_constraints", 3)):
        cfg = copy.deepcopy(base)
        domains = cfg["fsi"]["domains"]
        if key == "pressure_tags":
            domains[key] = [tag]
            failure = "FSI pressure tag missing"
        else:
            domains[key][0]["tag"] = tag
            failure = "FSI constraint tag missing"
        check(f"{key}-{tag}", cfg, failure)

    # The valid pressure tag remains present on fluid faces. Relabel one
    # solid face as well, leaving the original prepared files untouched.
    mixed = root / "mixed"
    shutil.copytree(part, mixed)
    for rank in range(2):
        with h5py.File(mixed / f"rank_{rank}.h5", "r+") as data:
            tags = data["face_tags"]
            indices = (tags[:] == 12).nonzero()[0]
            if len(indices):
                tags[indices[0]] = 1
                break
    else:
        raise AssertionError("Missing solid cap")
    lines = (root / "solid.msh").read_text().splitlines()
    for index in range(lines.index("$Elements") + 2, lines.index("$EndElements")):
        row = lines[index].split()
        if row[1] == "2" and row[3] == "12":
            row[3] = "1"
            lines[index] = " ".join(row)
            break
    else:
        raise AssertionError("Missing Gmsh solid cap")
    (root / "mixed.msh").write_text("\n".join(lines) + "\n")
    cfg = copy.deepcopy(base)
    cfg["fsi"]["domains"]["solid_mesh"] = "mixed.msh"
    check("mixed", cfg, "Independent FSI boundary tags must be disjoint", mixed)


if __name__ == "__main__":
    main()

"""Compare two Release executables, native output files and cross-version checkpoints."""
import argparse
import csv
import json
import math
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path


def compare_file(first, second, stats):
    if first.read_bytes() != second.read_bytes():
        raise ValueError(f"Different output in {first} and {second}")
    stats[first.suffix[1:] + "_files"] += 1
    if first.suffix == ".vtu":
        tree = ET.parse(first)
        for parent in ("Points", "Cells", "PointData", "CellData"):
            for item in tree.findall(f".//{parent}/DataArray"):
                values = (item.text or "").split()
                if not all(math.isfinite(float(v)) for v in values):
                    raise ValueError(f"Nonfinite {parent} in {first}")
                stats[parent + "_values"] += len(values)
                stats["arrays"] += 1
                if parent == "PointData":
                    stats["field_" + item.get("Name")] += len(values)
    if first.suffix == ".csv":
        with first.open() as stream:
            for row in csv.DictReader(stream):
                if not all(math.isfinite(float(x)) for x in row.values()):
                    raise ValueError(f"Nonfinite history in {first}")
                stats["csv_values"] += len(row)
                stats["csv_rows"] += 1


def compare_checkpoints(first, second):
    def generations(folder):
        result = {}
        for path in (folder / "checkpoints").glob("generation_*"):
            step = int((path / "manifest").read_text().split()[2])
            if step in result:
                raise ValueError(f"Duplicate generation for step {step}")
            result[step] = path
        return result

    stats = Counter()
    left, right = generations(first), generations(second)
    if set(left) != {1, 2, 3, 4} or left.keys() != right.keys():
        raise ValueError("Missing checkpoint step")
    for step in left:
        if (left[step] / "manifest").read_bytes() != (right[step] / "manifest").read_bytes():
            raise ValueError(f"Checkpoint manifests differ at step {step}")
        for rank in (0, 1):
            name = f"state_rank{rank}.h5"
            path = left[step] / name
            subprocess.run(["h5diff", path, right[step] / name], check=True)
            header = subprocess.check_output(["h5dump", "-H", path], text=True)
            counts = re.findall(r"DATASPACE  SIMPLE \{ \( (\d+) \)", header)
            if not counts:
                raise ValueError(f"Missing datasets in {path}")
            stats["HDF5_files"] += 1
            stats["HDF5_datasets"] += len(counts)
            stats["HDF5_values"] += sum(map(int, counts))
    return stats


def verify(model, exes, generate, official_wall):
    model.mkdir()
    case = generate(model)
    config = json.loads(case.read_text())
    if official_wall:
        config["time"] = {"scheme": "generalized_alpha", "rho_infinity": .5}
        config["fsi"]["svfsi_time_integration"] = True
    else:
        del config["fsi"]["domains"]
        config["fsi"]["thickness"] = .25
        config["time"] = {"scheme": "bdf2"}
    config["fsi"].update(steps=4, dt=.01, stabilization_tau=.05, output_interval=1,
                         pressure_face_history=True, checkpoint_interval=1)
    case.write_text(json.dumps(config, indent=2) + "\n")
    final_only = model / "final-only.yaml"
    config["fsi"].update(output_interval=0, pressure_face_history=False)
    final_only.write_text(json.dumps(config, indent=2) + "\n")

    def run(cmd, log):
        with log.open("w") as stream:
            subprocess.run(cmd, check=True, stdout=stream, stderr=subprocess.STDOUT, timeout=180)

    part = model / "part"
    run([exes[0], "-case", case, "-prepare", part, "-parts", "2"], model / "prepare.log")
    folders = [model / "baseline", model / "candidate"]

    def solve(index, label, extra=(), input_file=case):
        folder = folders[index]
        cmd = ["mpiexec", "-n", "2", exes[index], "-case", input_file, "-partition", part,
               "-ksp_type", "preonly", "-pc_type", "lu", "-pc_factor_mat_solver_type", "superlu_dist",
               *extra, "-output", folder / (label + ".vtu")]
        run(cmd, folder / (label + ".log"))

    for index, folder in enumerate(folders):
        folder.mkdir()
        solve(index, "full", ["-checkpoint", folder / "checkpoints"])
        solve(index, "part", ["-stop_after", "2", "-checkpoint", folder / "part-ck"])
        solve(index, "resume", ["-restart", folder / "part-ck"])
        solve(index, "last", input_file=final_only)
    for index in range(2):
        solve(index, "cross", ["-restart", folders[1-index] / "part-ck"])

    counts = {}
    for label in ("full", "part", "resume", "cross"):
        sets = [{p.name for p in folder.glob(label + "*") if p.suffix in (".vtu", ".pvtu", ".pvd", ".csv")}
                for folder in folders]
        if sets[0] != sets[1] or len(sets[0]) != (64 if label == "full" else 40):
            raise ValueError(f"Unexpected files for {label}: {sets}")
        stats = Counter()
        for name in sorted(sets[0]):
            compare_file(folders[0] / name, folders[1] / name, stats)
        counts["A_B_" + label] = stats

    stats, last = Counter(), Counter()
    for folder in folders:
        for label in ("resume", "cross"):
            for step in (3, 4):
                prefix = f"{label}_restart2_step{step}"
                for file in folder.glob(prefix + "*.vtu"):
                    compare_file(file, folder / file.name.replace(prefix, f"full_step{step}", 1), stats)
            for file in folder.glob(label + "*.vtu"):
                if "_restart" not in file.name:
                    compare_file(file, folder / file.name.replace(label, "full", 1), stats)
        for file in folder.glob("full_step4*.vtu"):
            compare_file(file, folder / file.name.replace("full_step4", "full", 1), stats)
        for file in folder.glob("last*.vtu"):
            compare_file(file, folder / file.name.replace("last", "full", 1), last)
    for file in folders[0].glob("last*.vtu"):
        compare_file(file, folders[1] / file.name, last)
    if stats["vtu_files"] != 112 or last["vtu_files"] != 24:
        raise ValueError("Missing final return or restart datasets")
    counts["resumed_and_last_vs_continuous"] = stats
    counts["final_only"] = last
    counts["A_B_checkpoints"] = compare_checkpoints(*folders)
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("source", "baseline", "candidate", "work"):
        parser.add_argument("--" + argument, type=Path, required=True)
    args = parser.parse_args()
    root = args.work.resolve()
    root.mkdir(exist_ok=True, parents=True)
    sys.path.insert(0, str(args.source.resolve() / "cases/fsi"))
    from generate_domains import generate

    result = {}
    for name, official_wall in (("matching_alpha", True), ("mirrored_bdf2", False)):
        result[name] = verify(root / name, (args.baseline.resolve(), args.candidate.resolve()),
                              generate, official_wall)
    (root / "comparison.json").write_text(json.dumps(result, indent=2) + "\n")

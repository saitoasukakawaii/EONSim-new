"""Compare native preparation timings and verify every dataset of each output partition."""
import argparse
import json
import re
import statistics
import subprocess
import sys
from pathlib import Path


def prepare(executable, case, directory):
    command = [str(executable), "-case", str(case), "-prepare", str(directory), "-parts", "4",
               "-partition_cell_weights", "10:1,20:3", "-partition_report"]
    log = subprocess.check_output(command, text=True)
    report = next(line for line in log.splitlines() if line.startswith("partition_report "))
    values = dict(re.findall(r"(\w+)=([\d.e+-]+)", report))
    return {key: float(values[key]) for key in ("layout_seconds", "write_seconds", "total_seconds")}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("baseline", "candidate", "work"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    repo = Path(__file__).resolve().parents[5]
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    mesh = work / "tube"
    subprocess.run([sys.executable, str(repo / "cases/fsi/generate_tube.py"), "--output", str(mesh),
                    "--sectors", "48", "--axial", "24", "--radial", "4", "--wall-layers", "2"], check=True)
    # Both binaries receive the same generated mesh and weighted METIS options.
    records = {"baseline": [], "candidate": []}
    for order in (("baseline", "candidate"), ("baseline", "candidate"),
                  ("candidate", "baseline"), ("baseline", "candidate")):
        for label in order:
            records[label].append(prepare(getattr(args, label).resolve(), mesh / "case.json", work / label))
    baseline, candidate = work / "baseline", work / "candidate"
    manifest = (baseline / "manifest.yaml").read_text()
    if manifest != (candidate / "manifest.yaml").read_text():
        raise ValueError("Partition manifests differ")
    for rank in range(4):
        name = f"rank_{rank}.h5"
        # h5diff skips empty datasets. Compare types and extents for them too.
        headers = [subprocess.check_output(["h5dump", "-H", str(folder / name)]).splitlines()[1:]
                   for folder in (baseline, candidate)]
        if headers[0] != headers[1]:
            raise ValueError(f"HDF5 schema differs in {name}")
        subprocess.run(["h5diff", str(baseline / name), str(candidate / name)], check=True)
    result = {"manifest": manifest, "equal_rank_files": 4, "warmup_and_three_samples": records,
              "medians_seconds": {key: {phase: statistics.median(s[phase] for s in samples[1:])
                                        for phase in samples[0]} for key, samples in records.items()}}
    (work / "comparison.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result["medians_seconds"]))


if __name__ == "__main__":
    main()

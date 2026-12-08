"""Fixed nonmatching scalar/elastic PDE patches, distributed support and refinement."""
import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cases/fsi"))
from generate_nonmatching import generate


class Runner:
    def __init__(self, work):
        self.work = Path(work).resolve()
        if self.work.exists() and any(self.work.iterdir()):
            raise RuntimeError("Use a fresh work directory; previous attempts are retained")
        self.work.mkdir(parents=True, exist_ok=True)
        self.records = []

    def run(self, name, command, error=None):
        start = time.monotonic()
        result = subprocess.run(list(map(str, command)), stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True, timeout=240)
        log = self.work / f"command-{len(self.records) + 1:03d}.log"
        log.write_text(result.stdout)
        passed = (result.returncode == 0) if error is None else (result.returncode != 0 and error in result.stdout)
        self.records.append(dict(name=name, exit_code=result.returncode, expected_failure=error is not None,
                                 passed=passed, seconds=time.monotonic() - start))
        self.save("running" if passed else "failed")
        print(f"{name}: {'pass' if passed else 'FAIL'}", flush=True)
        if not passed:
            raise RuntimeError(f"{name} failed; diagnostic retained in {log}")
        return result.stdout

    def save(self, status, **extra):
        (self.work / "result.json").write_text(json.dumps(dict(status=status, commands=self.records, **extra), indent=2) + "\n")


def fields(text, prefix):
    return [dict(item.split("=", 1) for item in line.split()[1:])
            for line in text.splitlines() if line.startswith(prefix + " ")]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--patch-executable", required=True, type=Path)
    parser.add_argument("--mpiexec", required=True)
    parser.add_argument("--work", required=True, type=Path)
    args = parser.parse_args()
    runner = Runner(args.work)
    executable, patch = args.executable.resolve(), args.patch_executable.resolve()
    case = generate(runner.work / "case", master=2)
    reports = {}
    for ranks in (1, 2, 4):
        part = runner.work / f"partition-{ranks}"
        runner.run(f"prepare-{ranks}", [executable, "-case", case, "-prepare", part, "-parts", ranks])
        text = runner.run(f"fixed-pdes-{ranks}", [args.mpiexec, "-n", ranks, patch, "-case", case, "-partition", part] +
                          (["-require_remote_donors"] if ranks > 1 else []))
        records = fields(text, "reference_case")
        assert len(records) == 3 and {r["name"] for r in records} == {"layered_scalar", "loaded_scalar", "affine_elastic"}
        reports[str(ranks)] = {r["name"]: {k: float(v) for k, v in r.items() if k != "name"} for r in records}
    for ranks in (2, 4):
        for name in reports["1"]:
            for key in ("l2", "h1", "energy", "volume"):
                if key in reports["1"][name]:
                    assert abs(reports["1"][name][key] - reports[str(ranks)][name][key]) < 2e-10
    fine = generate(runner.work / "fine", master=4)
    part = runner.work / "fine-partition"
    runner.run("prepare-refined", [executable, "-case", fine, "-prepare", part, "-parts", 2])
    text = runner.run("refined-pdes", [args.mpiexec, "-n", 2, patch, "-case", fine, "-partition", part])
    refined = next(r for r in fields(text, "reference_case") if r["name"] == "loaded_scalar")
    l2_ratio = reports["2"]["loaded_scalar"]["l2"] / float(refined["l2"])
    h1_ratio = reports["2"]["loaded_scalar"]["h1"] / float(refined["h1"])
    assert l2_ratio > 3.2 and h1_ratio > 1.7, (l2_ratio, h1_ratio)
    crossing = generate(runner.work / "crossing", master=2, slave=3)
    runner.run("reject-crossing", [executable, "-case", crossing, "-prepare", runner.work / "bad-crossing", "-parts", 2], "compatible subdivision")
    shifted = generate(runner.work / "shifted", master=2)
    solid = shifted.parent / "solid.msh"
    lines = solid.read_text().splitlines()
    for i in range(lines.index("$Nodes") + 2, lines.index("$EndNodes")):
        row = lines[i].split()
        row[1] = str(float(row[1]) + .001)
        lines[i] = " ".join(row)
    solid.write_text("\n".join(lines) + "\n")
    runner.run("reject-gap", [executable, "-case", shifted, "-prepare", runner.work / "bad-gap", "-parts", 2], "compatible subdivision")
    assert not (runner.work / "bad-crossing/manifest.yaml").exists()
    assert not (runner.work / "bad-gap/manifest.yaml").exists()
    runner.save("passed", cases=reports, refinement=dict(l2_ratio=l2_ratio, h1_ratio=h1_ratio))
    print("Fixed reference interface scalar/elastic, MPI, collective rejection and refinement passed")


if __name__ == "__main__":
    main()

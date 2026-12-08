"""Fixed nonmatching scalar/elastic PDE patches, distributed support and refinement."""
import argparse
import json
import math
import xml.etree.ElementTree as ET
from verify_sampled_output import decode
import subprocess
import sys
import time
from pathlib import Path

from verification_workdir import parse_work_args

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cases/fsi"))
from generate_nonmatching import generate

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cases.recipes.generate import generate as generate_recipe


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


def native_recipes(runner, executable, mpiexec):
    reports = {}
    for model in ("scalar", "elastic"):
        case = generate_recipe("fixed_" + model, runner.work / ("native-" + model))
        part = case.parent / "partition"
        runner.run(model + "-prepare", [executable, "-case", case, "-prepare", part, "-parts", 2])
        prefix = [mpiexec, "-n", 2, executable, "-case", case, "-partition", part]
        text = runner.run(model + "-dry-run", prefix + ["-dry_run"])
        plan, = [json.loads(line.partition("=")[2]) for line in text.splitlines() if line.startswith("problem_plan=")]
        assert plan["model"] == "fixed_interface" and plan["native_entry"] == "solve_reference_" + model
        assert plan["mesh"]["cell_types"] == {"Tet4": 434} and plan["interface"] == "reference_projection"
        name, width = ("scalar", 1) if model == "scalar" else ("displacement", 3)
        field, = plan["fields"]
        # 153 physical nodes, 26 constrained slave nodes, 25 nodes clamped on x=0.
        assert (field["name"], field["dofs"], plan["constraints"]) == (name, 102 * width, 51 * width)
        assert not any(case.parent.glob("*.vtu")) and not any(case.parent.glob("*.pvtu"))
        text = runner.run(model + "-solve", prefix + ["-vtu_format", "binary"])
        record, = fields(text, "fixed_interface")
        assert int(record["independent_dofs"]) == field["dofs"]
        assert float(record["trace_jump"]) < 2e-10 and float(record["interface_residual"]) < 2e-9
        entry = case.parent / "solution.pvtu"
        pieces = [entry.parent / p.attrib["Source"] for p in ET.parse(entry).findall(".//Piece")]
        assert len(pieces) == 2
        error, cell_count = 0., 0
        for piece in pieces:
            n, cells, a = decode(piece)
            assert len(a[name]) == n * width and set(a["types"]) == {10}
            cell_count += cells
            for i in range(n):
                x = a["coordinates"][3*i]
                # Constant traction or flux 3, continuous value at the interface x=1.
                if model == "scalar":
                    exact = (1 + 3*(min(x, 1)/2 + max(x-1, 0)/4),)
                else:
                    exact = (3*(min(x, 1)/100 + max(x-1, 0)/200), 0., 0.)
                actual = a[name][width*i:width*(i+1)]
                assert all(map(math.isfinite, actual))
                error = max(error, *(abs(u-v) for u, v in zip(actual, exact)))
        assert error < 2e-9 and cell_count == 434, (model, error, cell_count)
        reports[model] = dict(field_error=error, cells=cell_count, independent_dofs=field["dofs"],
                              interface_residual=float(record["interface_residual"]))
        data = json.loads(case.read_text())
        data["fixed_interface"]["boundaries"][0]["tag"] = 2
        invalid = case.parent / "invalid.json"
        invalid.write_text(json.dumps(data))
        runner.run(model + "-reject-interface-load", [executable, "-case", invalid, "-inspect"], "exterior tag")
    # Change the compatible refinement ratio from 2:1 to 3:1 at the same
    # master resolution. For the exact layered solutions the force and energy
    # are independent of the constrained trace sampling.
    for model, expected_energy in (("scalar", .5 * 9 * (1/2 + .25/4)),
                                   ("elastic", .5 * 9 * (1/100 + .25/200))):
        case = generate_recipe("fixed_" + model, runner.work / ("ratio-" + model))
        generate(case.parent, master=2, slave=6)
        text = runner.run("ratio-three-" + model, [executable, "-case", case])
        result, = fields(text, "fixed_interface")
        energy_error = abs(float(result["strain_energy"]) - expected_energy)
        assert energy_error < 2e-9 and float(result["trace_jump"]) < 2e-11
        reports[model]["ratio_three_energy_error"] = energy_error
    return reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--patch-executable", required=True, type=Path)
    parser.add_argument("--mpiexec", required=True)
    args = parse_work_args(parser)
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
    native = native_recipes(runner, executable, args.mpiexec)
    runner.save("passed", native=native, cases=reports, refinement=dict(l2_ratio=l2_ratio, h1_ratio=h1_ratio))
    print("Fixed reference interface scalar/elastic, MPI, collective rejection and refinement passed")


if __name__ == "__main__":
    main()

"""Compare the OPT-09 official iterative trajectory to shipped 32-rank direct observations."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import sys
import time
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

HISTORY = Path(__file__).resolve().parents[2] / "fsi-validation-01"
sys.path.insert(0, str(HISTORY / "field-comparison" / "tools"))
import audit_native as native
import native_reader as vtk

# Native units. The low-amplitude balance diagnostics subtract nearly equal
# force or power sums; apply a separate absolute roundoff floor to those.
RTOL = 1e-8
ATOL = 1e-9
ATOL_BY_KEY = {"evaluation_body_balance": 1e-8, "evaluation_power_balance": 1e-7}
CSV_SCHEDULE = ("step", "time", "accepted_dt", "evaluation_time", "applied_pressure", "time_order")


def csv_rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def compare(values, reference, quantity_stats=None, family="", step=0):
    worst = (0., "", 0., 0.)
    for key, actual in values.items():
        ref = np.asarray(reference[key], dtype=float)
        actual = np.asarray(actual, dtype=float)
        if ref.shape != actual.shape or not np.isfinite(ref).all() or not np.isfinite(actual).all():
            raise ValueError(f"Shape/nonfinite mismatch in {key}")
        delta = np.abs(ref - actual)
        allowance = ATOL_BY_KEY.get(key, ATOL) + RTOL * np.abs(ref)
        i = int(np.argmax(delta / allowance))
        ratio = float((delta / allowance).flat[i])
        worst = max(worst, (ratio, key, float(delta.flat[i]), float(ref.flat[i])))
        if quantity_stats is not None:
            name = key.split("_")[-1] if family == "pressure_slice" else key
            entry = quantity_stats.setdefault((family, name), dict(
                family=family, quantity=name, scalar_comparisons=0, max_abs_error=0.,
                max_ratio=-1., worst_step=None, worst_component_or_cut_index=None,
                iterative_at_worst=None, direct_at_worst=None))
            entry["scalar_comparisons"] += delta.size
            entry["max_abs_error"] = max(entry["max_abs_error"], float(delta.max()))
            if ratio > entry["max_ratio"]:
                entry.update(max_ratio=ratio, worst_step=step, worst_component_or_cut_index=i,
                             iterative_at_worst=float(actual.flat[i]), direct_at_worst=float(ref.flat[i]))
    return worst


def flatten(data, prefix=""):
    result = {}
    for key, value in data.items():
        full = f"{prefix}/{key}" if prefix else key
        if isinstance(value, dict):
            result.update(flatten(value, full))
        elif key != "crosscheck_difference":  # a quadrature self-check on each arm
            result[full] = value
    return result


def ready_grids(run, step, ranks, wait):
    start = time.monotonic()
    while True:
        paths = {}
        try:
            for domain, suffix in (("lumen", ""), ("wall", "_solid")):
                series = ET.parse(run / f"pipe{suffix}.pvd").findall(".//DataSet")
                name = f"pipe_step{step}{suffix}.pvtu"
                entry = [e for e in series if e.get("file") == name]
                if not entry:
                    break
                if len(entry) != 1 or abs(float(entry[0].attrib["timestep"]) - step*1e-4) > 1e-14:
                    raise ValueError(f"Wrong timestamp in {name}")
                path = run / name
                if len(ET.parse(path).findall(".//PUnstructuredGrid/Piece")) != ranks:
                    raise ValueError(f"Wrong expected rank count in {name}")
                paths[domain] = path
        except (FileNotFoundError, ET.ParseError):
            pass  # PVD indexes are replaced as the running solver publishes.
        if len(paths) == 2:
            return paths
        if time.monotonic() - start >= wait:
            raise ValueError(f"No paired PVD endpoint for step {step}")
        time.sleep(2)


def write_csv_exceedances(run, count, destination):
    """Retain each CSV screening exceedance and the operands of cancellation."""
    results = []
    for row in csv_rows(run / "pipe.csv"):
        step = int(row["step"])
        if step > count:
            continue
        source, = HISTORY.glob(f"trajectory/steps/step-{step:03d}-job-*/*.csv")
        ref, = [r for r in csv_rows(source) if int(r["step"]) == step]
        for key in row.keys() - set(CSV_SCHEDULE) - {"snes_iterations", "residual"}:
            ratio, _, difference, _ = compare({key: row[key]}, ref)
            if ratio <= 1.:
                continue
            detail = dict(step=step, key=key, iterative=float(row[key]), direct=float(ref[key]),
                          absolute_difference=difference, ratio_to_fixed_screen=ratio)
            if key == "evaluation_power_balance":
                powers = ("evaluation_body_power", "evaluation_interface_power")
                for label, data in (("iterative", row), ("direct", ref)):
                    detail[label + "_exchanged_powers"] = [float(data[k]) for k in powers]
                scale = max(abs(float(data[k])) for data in (row, ref) for k in powers)
                if scale:
                    detail["difference_relative_to_exchanged_power"] = difference / scale
            results.append(detail)
    results.sort(key=lambda item: (item["step"], item["key"]))
    (destination / "csv-exceedances.json").write_text(json.dumps(results, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--official-case", type=Path, required=True, help="svFSI-Tests 03-pipe_3D case directory")
    parser.add_argument("--run", type=Path, required=True, help="pilot.py trajectory output directory")
    parser.add_argument("--through", type=int, required=True, choices=range(1, 81), metavar="1..80")
    parser.add_argument("--ranks", type=int, default=8)
    parser.add_argument("--first-step-repeat", type=Path, help="independent iterative cold-start output for six-field repeatability")
    parser.add_argument("--wait-seconds", type=float, default=0., help="maximum wait for each upcoming endpoint")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    inputs = native.Inputs()
    mesh, groups, fluid_rows, interface_tri, interface_area = vtk.load_mesh(inputs, args.official_case)
    faces = native.oriented_faces(inputs, args.official_case, mesh)
    sections = {z: native.cut_section(mesh["lumen"]["xyz"], mesh["lumen"]["cells"], z) for z in native.SECTIONS}
    package = HISTORY / "field-comparison" / "replay-inputs.zip"
    with zipfile.ZipFile(package) as zf:
        historical = json.loads(zf.read("observables.json"))["runs"]["candidate"]
        with np.load(io.BytesIO(zf.read("section-mesh.npz"))) as geometry:
            for z, cut in sections.items():
                for key in ("xy", "triangles"):
                    np.testing.assert_array_equal(cut[key], geometry[f"{key}_z{z}"])
        with np.load(io.BytesIO(zf.read("section-candidate.npz"))) as data:
            section_values = {k: data[k] for k in data}
    references = {row["step"]: row for row in historical["rows"]}
    previous = None
    records = []
    quantity_stats = {}
    arrivals = {str(z): None for z in sections}
    direct_arrivals = dict(arrivals)
    for step in range(1, args.through + 1):
        grids = ready_grids(args.run, step, args.ranks, args.wait_seconds)
        fields, _ = native.native_eon(inputs, mesh, grids, False)
        if step == 1 and args.first_step_repeat:
            if args.first_step_repeat.resolve() == args.run.resolve():
                raise ValueError("The independent restart-from-zero run must be a different directory")
            repeat_inputs = native.Inputs()
            repeat_grids = ready_grids(args.first_step_repeat, 1, args.ranks, 0.)
            repeat, _ = native.native_eon(repeat_inputs, mesh, repeat_grids, False)
            norms = native.error_metrics(repeat, fields, mesh, interface_tri, interface_area,
                                         groups["interface_all"], fluid_rows)
            if not all(math.isfinite(v["relative_l2"]) and v["relative_l2"] <= 1e-8 for v in norms.values()):
                raise ValueError("Two iterative cold-start endpoints exceeded the whole-field repeatability threshold")
            cold = dict(scope="Two independently started iterative solves at step 1", ranks=args.ranks,
                        relative_l2_tolerance=1e-8, metrics=norms,
                        reference_step1_sha256={Path(k).name: v["sha256"] for k,v in repeat_inputs.fingerprints.items()},
                        candidate_step1_sha256={Path(k).name: v["sha256"] for k,v in inputs.fingerprints.items()
                                                if Path(k).parent == args.run.resolve()})
            (args.output / "cold-start.json").write_text(json.dumps(cold, indent=2) + "\n")
        direct = references[step]
        when = step*1e-4
        if abs(direct["time"] - when) > 1e-14:
            raise ValueError(f"Archive time mismatch at step {step}")
        physical = native.record(fields, previous, mesh, groups["interface_all"], fluid_rows, faces,
                                 sections, when, (step-1)*1e-4)
        quantities = flatten(physical)
        historical_values = flatten({k: direct[k] for k in physical})
        if quantities.keys() != historical_values.keys():
            raise ValueError(f"Physical quantity keys changed at step {step}")
        native_check = compare(quantities, historical_values, quantity_stats, "native", step)
        step_root, = (HISTORY / "trajectory" / "steps").glob(f"step-{step:03d}-job-*")
        archive_csv, = step_root.glob("*.csv")
        ref_row, = [r for r in csv_rows(archive_csv) if int(r["step"]) == step]
        row, = [r for r in csv_rows(args.run / "pipe.csv") if int(r["step"]) == step]
        if row.keys() != ref_row.keys():
            raise ValueError("Current and direct trajectory CSV schemas differ")
        for name in CSV_SCHEDULE:
            if not math.isclose(float(row[name]), float(ref_row[name]), rel_tol=0., abs_tol=1e-14):
                raise ValueError(f"Schedule mismatch at step {step} for {name}")
        diagnostic = {k: row[k] for k in row if k not in CSV_SCHEDULE + ("snes_iterations", "residual")}
        diag_check = compare(diagnostic, ref_row, quantity_stats, "solver_csv", step)
        # Historical aggregate interface maxima also cover wall and ALE motion.
        # The historical direct run stores exact zeros for the three jump fields.
        receipt = json.loads((step_root / "independent.json").read_text())
        independent = receipt["evidence"]["native_fields"] if step == 1 else receipt["fields"]
        reference_interface = independent["interface"]["interface_all"]
        selected = groups["interface_all"]
        wall = fields["wall"]
        interface = dict(physical["interface"])
        interface.update(ale_displacement_max=vtk.max_norm(fields["lumen"]["mesh_displacement"][fluid_rows]),
                         wall_speed_max=vtk.max_norm(wall["velocity"][selected]),
                         wall_axial_displacement_max=float(np.max(abs(wall["displacement"][selected, 2]))))
        interface = {k: v for k, v in interface.items() if k in reference_interface}
        interface_check = compare(interface, reference_interface, quantity_stats, "interface", step)
        jumps = [float(v) for k, v in interface.items() if "jump" in k]
        if len(selected) != reference_interface["nodes"] or len(jumps) != 3 or max(jumps) != 0.:
            raise ValueError(f"Interface matching failure at step {step}")
        current = {}
        native.save_sections(current, sections, fields, step)
        saved = {k: section_values[k] for k in current if k in section_values}
        if set(saved) != (set() if step in (2, 3) else set(current)):
            raise ValueError(f"Incomplete historical cut data for step {step}")
        cut_check = compare({k: current[k] for k in saved}, saved, quantity_stats, "pressure_slice", step)
        cut_max = max((np.max(abs(current[k] - saved[k])) for k in saved), default=0.)
        for z in arrivals:
            if physical["sections"][z]["area_mean"] >= 1000 and arrivals[z] is None:
                arrivals[z] = step
            if direct["sections"][z]["area_mean"] >= 1000 and direct_arrivals[z] is None:
                direct_arrivals[z] = step
        records.append(dict(step=step, time=when, archive_job=direct["job"],
                            solver_csv_count=len(diagnostic), solver_csv_worst_field=diag_check[1],
                            solver_csv_max_ratio=diag_check[0], native_scalar_count=sum(np.size(v) for v in quantities.values()),
                            native_worst_field=native_check[1], native_max_ratio=native_check[0],
                            interface_max_ratio=interface_check[0], interface_max_jump=max(jumps),
                            pressure_slice_values=sum(v.size for v in saved.values()), pressure_slice_max_abs=float(cut_max),
                            pressure_slice_max_ratio=cut_check[0], iterative_newton=int(row["snes_iterations"]),
                            direct_newton=int(ref_row["snes_iterations"])))
        previous = fields
        print(f"step={step} native_ratio={native_check[0]:.4g} cut_max_abs={cut_max:.4g}", flush=True)

    with (args.output / "per-step.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    with (args.output / "per-quantity.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(next(iter(quantity_stats.values()))), lineterminator="\n")
        writer.writeheader()
        writer.writerows(quantity_stats[key] for key in sorted(quantity_stats))
    fingerprint = hashlib.sha256()
    for path, receipt in sorted(inputs.fingerprints.items()):
        fingerprint.update(f"{Path(path).name} {receipt['sha256']}\n".encode())
    max_ratio = max(r[k] for r in records for k in ("native_max_ratio", "solver_csv_max_ratio",
                                                     "pressure_slice_max_ratio", "interface_max_ratio"))
    passed = max_ratio <= 1. and arrivals == direct_arrivals
    summary = dict(accepted_endpoints=len(records), end_time=records[-1]["time"], direct_source=historical["spec"]["commit"],
                   direct_binary_sha256=historical["spec"]["binary_sha256"], direct_ranks=32, iterative_ranks=args.ranks,
                   replay_inputs_sha256=digest(package.read_bytes()), input_file_count=len(inputs.fingerprints),
                   sorted_input_basenames_and_digests_sha256=fingerprint.hexdigest(),
                   mixed_relative_tolerance=RTOL, mixed_absolute_tolerance=ATOL,
                   balance_absolute_tolerance=ATOL_BY_KEY, schedule_absolute_tolerance=1e-14,
                   pressure_slice_values=sum(r["pressure_slice_values"] for r in records),
                   pressure_slice_missing_steps=[r["step"] for r in records if not r["pressure_slice_values"]],
                   max_pressure_slice_abs_difference=max(r["pressure_slice_max_abs"] for r in records),
                   max_original_physical_ratio=max(r["native_max_ratio"] for r in records),
                   max_solver_csv_ratio=max(r["solver_csv_max_ratio"] for r in records),
                   max_slice_ratio=max(r["pressure_slice_max_ratio"] for r in records),
                   max_interface_ratio=max(r["interface_max_ratio"] for r in records),
                   max_interface_jump=max(r["interface_max_jump"] for r in records),
                   failed_quantities=[f"{group}/{key}" for (group, key), v in quantity_stats.items() if v["max_ratio"] > 1.],
                   threshold_1000_first_steps=arrivals, direct_threshold_1000_first_steps=direct_arrivals,
                   status="passed" if passed else "failed")
    (args.output / "results.json").write_text(json.dumps(summary, indent=2) + "\n")
    write_csv_exceedances(args.run, args.through, args.output)
    if not passed:
        raise SystemExit("Historical direct comparison exceeded tolerance or pressure first-arrival step differed")


if __name__ == "__main__":
    main()

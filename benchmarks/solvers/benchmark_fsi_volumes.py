#!/usr/bin/env python3
"""Paired CPU FSI runs on conforming cylinders, with physical and solver checks.

Run from the repository with the PETSc MPI executable on PATH. Every timed
launch starts a new solver process. Geometry generation and partitioning
are shared across repetitions and excluded from solver wall time.
"""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import re
import shutil
import statistics
import subprocess
import sys
import threading
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"cases/fsi"))
from generate_mixed_tube import generate

# side, radial, boundary layers, wall layers, axial
MEDIUM = {"tet": (8, 9, 2, 2, 80), "tet-prism": (9, 10, 3, 2, 85),
          "hex": (16, 17, 4, 4, 125), "hybrid": (10, 11, 3, 3, 133)}
PILOT = {kind: (7, 8, 2, 3, 24) for kind in MEDIUM}
SMALL = {kind: (2, 3, 1, 1, 3) for kind in MEDIUM}
PRESETS = ROOT/"benchmarks/kernels/fsi_server"
OPT = ("-fsi_coo -fsi_direct_vms -eon_fsi_accel 5120 -fsi_assembly_report -fsi_step_timing "
       "-linear_report -log_format kv -vtu_format binary -nonlinear_true_residual "
       "-ksp_type fgmres -ksp_gmres_restart 80 -ksp_rtol 1e-9 -ksp_atol 1e-13 -ksp_max_it 500").split()


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def digest(path):
    with path.open("rb") as source:
        h = hashlib.sha256()
        for chunk in iter(lambda: source.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()


def fingerprint(paths, root):
    h = hashlib.sha256()
    for path in sorted(paths):
        h.update(f"{digest(path)}  {path.relative_to(root).as_posix()}\n".encode())
    return h.hexdigest()


def source_id():
    files = [ROOT/"CMakeLists.txt", ROOT/"CMakePresets.json"]
    for tree in ("cmake", "src", "include", "apps"):
        files += [p for p in (ROOT/tree).rglob("*") if p.is_file() and "__pycache__" not in p.parts]
    return fingerprint(files, ROOT)


def write(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False)+"\n", encoding="utf8")
    tmp.replace(path)


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def rows(text, tag):
    return [dict(re.findall(r"(\w+)=([^\s]+)", line)) for line in text.splitlines() if line.startswith(tag)]


def history(path):
    with path.open(encoding="utf8") as source:
        data = [{k: float(v) for k, v in line.items()} for line in csv.DictReader(source)]
    require(all(math.isfinite(v) for row in data for v in row.values()), f"Nonfinite value in {path}")
    return data


def process_rss(pid):
    """Approximate aggregate resident memory on a single Linux host.

    Traverse only the process tree of mpiexec. Shared pages can be counted
    more than once. No accounting for unrelated jobs or the mesh preparer.
    """
    seen, pending, rss = set(), [str(pid)], 0
    while pending:
        child = pending.pop()
        if child in seen:
            continue
        seen.add(child)
        try:
            proc = Path("/proc")/child
            rss += int((proc/"statm").read_text().split()[1])
            for thread in (proc/"task").iterdir():
                pending.extend((thread/"children").read_text().split())
        except (OSError, IndexError):
            pass
    return rss*os.sysconf("SC_PAGE_SIZE")


def run(cmd, log):
    peak = 0
    stopped = threading.Event()

    def sample(pid):
        nonlocal peak
        while not stopped.is_set():
            peak = max(peak, process_rss(pid))
            stopped.wait(.25)

    with log.open("w", encoding="utf8") as stream:
        start = time.perf_counter()
        with subprocess.Popen(list(map(str, cmd)), stdout=stream, stderr=subprocess.STDOUT) as proc:
            monitor = threading.Thread(target=sample, args=(proc.pid,))
            monitor.start()
            try:
                proc.wait()
                elapsed = time.perf_counter()-start
            finally:
                stopped.set()
                monitor.join()
    require(proc.returncode == 0, f"Failed ({proc.returncode}) see {log}")
    require(peak > 0, "No Linux RSS samples")
    return elapsed, peak


def prepare(args, key, sizes, *, layer_fraction=.2):
    root = args.inputs/key
    kind = key.removeprefix("aligned-")
    path, parts = root/"case.json", root/f"parts{args.ranks}"
    if not args.reuse_inputs:
        require(not path.exists() and not parts.exists(), f"Existing inputs in {root}, use --reuse-inputs")
        start = time.perf_counter()
        generate(root, kind, *sizes, steps=args.steps, layer_fraction=layer_fraction)
        gen = time.perf_counter()-start
        duration, peak = run([args.exe, "-case", path, "-prepare", parts, "-parts", args.ranks], root/"prep.log")
        write(root/"prepare.json", dict(generate_s=gen, partition_s=duration, rss_bytes=peak))
    geo, case = read(root/"geometry.json"), read(path)
    require(geo.get("layer_fraction", .2) == layer_fraction, f"Different layer fraction in {root}")
    shape = tuple(geo[k] for k in ("side", "radial", "layers", "wall", "axial"))
    require(shape == sizes and geo["kind"] == kind and case["fsi"]["steps"] == args.steps,
            f"Input mesh, schedule or element family mismatch in {root}")
    files = [path, root/"geometry.json", root/"fluid.msh", root/"solid.msh",
             parts/"manifest.yaml", *(parts/f"rank_{rank}.h5" for rank in range(args.ranks))]
    geo["input_sha256"] = fingerprint(files, root)
    if (root/"prepare.json").exists():
        geo["prepare"] = read(root/"prepare.json")
    points = {"Tet4": 4, "Prism6": 6, "Hex8": 8, "Pyramid5": 12}
    if args.mapped_high_order:
        points.update(Prism6=64, Hex8=64, Pyramid5=64)
    geo["fluid_points"] = sum(points[k]*count for k, count in geo["fluid"]["volumes"].items())
    return geo, case


def check(path, count, ranks, geo, dt, backend, *, candidate=True):
    log = path/"solver.log"
    text = log.read_text(encoding="utf8", errors="replace")
    steps, timing = rows(text, "fsi_step="), rows(text, "fsi_step_timing ")
    solver, linear = rows(text, "solver_report "), rows(text, "linear_residual ")
    fields = rows(text, "field_residual ")
    records = history(path/"tube.csv")
    faces = history(path/"tube_pressure_faces.csv")
    require(text.count("status=success") == 1 and "status=failed" not in text
            and len(steps) == len(timing) == len(solver) == len(records) == len(faces) == count,
            f"Incomplete histories in {log}")
    if candidate:
        counts, = rows(text, "volume_cells ")
        for name in ("Tet4", "Prism6", "Pyramid5", "Hex8"):
            expected = sum(geo[region]["volumes"].get(name, 0) for region in ("fluid", "solid"))
            require(int(counts.get(name, 0)) == expected, f"Native volume count changed for {name} in {log}")
    plan, = rows(text, "fsi_assembly_plan ")
    execution, = rows(text, "fsi_execution_plan ")
    require(int(plan["cells"]) == geo["cells"] and int(plan["coo"]) and int(execution["coo_runs"])
            and int(execution["residual_coo"]) and int(execution["threads_requested"]) == 1,
            f"Unexpected assembly paths in {log}")
    if backend == "m5":
        blocks = rows(text, "nest_block ")
        # The current and frozen four-field graphs are published once.
        # The two graphs persist across residuals, corrections and steps.
        require(len(blocks) == 32 and blocks[:16] == blocks[16:] and
                [(int(r["fields"]), int(r["row"]), int(r["col"])) for r in blocks[:16]]
                == [(4, i, j) for i in range(4) for j in range(4)] and
                sum(int(r["nnz"]) for r in blocks[:16]) == int(float(solver[0]["nnz"])),
                f"Incomplete four-field MatNest in {log}")
        updates = rows(text, "nest_coo ")
        require(len(updates) == sum(int(r["jacobian_assemblies"]) for r in solver)
                and all(int(r["mode"]) == 5 and int(r["root_aij"]) == 0 for r in updates),
                f"Missing direct MatNest update in {log}")
    else:
        require(not rows(text, "nest_block "), f"Unexpected MatNest in {log}")
    require(len(fields) == count*4 and all(int(r["accepted"]) == 1 and float(r["rms"]) <= float(r["limit"])
                                           for r in fields), f"Field acceptance failed in {log}")
    require(len(linear) == sum(int(r["linear_completed"]) for r in solver) > 0
            and all(int(r["true_residual_checks"]) >= int(r["linear_completed"]) > 0
                    and int(r["linear_started"]) == int(r["linear_completed"]) and int(r["ksp_reason"]) > 0
                    and int(r["ranks"]) == ranks and int(r["matrix_mallocs"]) == 0 for r in solver),
            f"Solver acceptance, allocation or rank mismatch in {log}")
    fractions = [float(r["norm"])/max(1.e-13, 1.e-9*float(r["rhs_norm"])) for r in linear]
    require(all(math.isfinite(float(r["rhs_norm"])) and 0 <= f <= 1. for r, f in zip(linear, fractions)),
            f"Original linear equation residual failed in {log}")
    for i, (s, t, row, face) in enumerate(zip(steps, timing, records, faces), 1):
        require(int(s["fsi_step"]) == int(t["step"]) == row["step"] == face["step"] == i
                and row["accepted_dt"] == float(s["accepted_dt"]) == dt
                and abs(row["time"]-i*dt) < 1.e-14 and row["snes_iterations"] > 0,
                f"Unexpected physical advance or inactive solver in {log}")
        require(min(row[k] for k in row if k.endswith("_j")) > 0.
                and abs(row["reference_interface_area"]-geo["interface_area"]) < 1.e-8
                and abs(row["evaluation_power_balance"]) < 1.e-9 and abs(row["evaluation_body_balance"]) < 1.e-9
                and abs(row["stage_mass_residual"]) < 1.e-9 and abs(row["stage_divergence"]) < 1.e-9
                and abs(row["endpoint_inlet_flow"]-row["target_endpoint_flow"]) < 1.e-10
                and abs(row["stage_outlet_flow"]-face["stage_outward_flow"]) < 1.e-10
                and abs(row["endpoint_outlet_flow"]-face["endpoint_outward_flow"]) < 1.e-10
                and abs(row["evaluation_interface_power"]) > 1.e-12,
                f"Invalid FSI balance or geometry at step {i} in {log}")
    data = dict(dofs=int(solver[0]["dofs"]), nnz=int(float(solver[0]["nnz"])),
                setup_s=float(plan["setup_seconds"]), coo_entries=int(plan["coo_entries"]),
                coo_contributions=int(execution["coo_contributions"]), linear_checks=len(linear),
                max_true_residual_fraction=max(fractions), max_residual=max(r["residual"] for r in records),
                min_fluid_j=min(r["endpoint_min_fluid_j"] for r in records),
                min_solid_j=min(r["endpoint_min_solid_j"] for r in records),
                max_mass_error=max(abs(r["stage_mass_residual"]) for r in records),
                max_power_error=max(abs(r["evaluation_power_balance"]) for r in records),
                max_force_error=max(abs(r["evaluation_body_balance"]) for r in records),
                max_inlet_error=max(abs(r["endpoint_inlet_flow"]-r["target_endpoint_flow"]) for r in records),
                step_s=[float(t["step_seconds"]) for t in timing],
                assembly_s=[float(r["assembly_seconds"]) for r in solver],
                linear_s=[float(r["linear_seconds"]) for r in solver],
                nonlinear_s=[float(t["nonlinear_seconds"]) for t in timing],
                commit_s=[float(t["observe_commit_seconds"]) for t in timing],
                output_s=[float(t["output_report_seconds"]) for t in timing],
                matrices=[int(r["jacobian_assemblies"]) for r in solver],
                newton=[int(s["snes_iterations"]) for s in steps],
                iterations=[int(r["linear_iterations"]) for r in solver],
                endpoint_outlet=records[-1]["endpoint_outlet_flow"],
                endpoint_inlet=records[-1]["endpoint_inlet_flow"],
                endpoint_position=records[-1]["endpoint_position"],
                stage_interface_power=records[-1]["evaluation_interface_power"],
                stage_wall_flux=records[-1]["stage_wall_flux"],
                endpoint_mean_pressure=faces[-1]["endpoint_mean_pressure"])
    require(all(v > 0 for k in ("step_s", "assembly_s", "linear_s", "matrices") for v in data[k]),
            f"Incomplete timing or operator data in {log}")
    return data


def statistics_for(samples, mesh):
    def median(key):
        return statistics.median(s[key] for s in samples)
    def total(key):
        return statistics.median(sum(s[key]) for s in samples)
    def mean_time(key):
        return total(key)/len(samples[0][key])
    def worst(key):
        return max(s[key] for s in samples)
    require(len({(s["dofs"], s["nnz"]) for s in samples}) == 1, "Repeated runs changed size")
    mean = mean_time("assembly_s")
    require(len({(s["coo_entries"], s["coo_contributions"]) for s in samples}) == 1,
            "Repeated assemblies changed the symbolic graph")
    data = dict(cells=mesh["cells"], nodes=mesh["nodes"], dofs=median("dofs"), nnz=median("nnz"),
                coo_entries=median("coo_entries"), coo_contributions=median("coo_contributions"),
                samples=len(samples), wall_s=median("wall_s"), setup_s=median("setup_s"),
                rss_gib=worst("rss_bytes")/2**30, step_s=mean_time("step_s"),
                steady_step_s=statistics.median(statistics.mean(s["step_s"][1:] or s["step_s"]) for s in samples),
                assembly_s=mean, linear_s=mean_time("linear_s"), nonlinear_s=mean_time("nonlinear_s"),
                commit_s=mean_time("commit_s"), output_s=mean_time("output_s"),
                step_min_s=min(statistics.mean(s["step_s"]) for s in samples),
                step_max_s=max(statistics.mean(s["step_s"]) for s in samples),
                assembly_min_s=min(statistics.mean(s["assembly_s"]) for s in samples),
                assembly_max_s=max(statistics.mean(s["assembly_s"]) for s in samples),
                newton=total("newton"), iterations=total("iterations"), matrices=total("matrices"),
                per_million_dofs_s=mean*1.e6/median("dofs"), per_million_nnz_s=mean*1.e6/median("nnz"),
                per_million_fluid_points_s=mean*1.e6/mesh["fluid_points"])
    for k in ("max_mass_error", "max_force_error", "max_power_error", "max_inlet_error",
              "max_residual", "max_true_residual_fraction"):
        data[k] = worst(k)
    for k in ("min_fluid_j", "min_solid_j"):
        data[k] = min(s[k] for s in samples)
    for k in ("endpoint_outlet", "endpoint_inlet", "endpoint_position", "stage_interface_power",
              "stage_wall_flux", "endpoint_mean_pressure"):
        data[k] = median(k)
    return data


def summarize(data):
    summary = {}
    for key, runs in data["runs"].items():
        mesh = data["meshes"]["tet" if key == "legacy" else key]
        summary[key] = statistics_for(runs, mesh)
    for values in summary.values():
        for metric in ("wall_s", "step_s", "assembly_s", "linear_s", "per_million_dofs_s"):
            values[metric+"_vs_tet"] = values[metric]/summary["tet"][metric]
    if "legacy" in summary:
        for k in ("dofs", "nnz", "newton", "iterations"):
            require(summary["legacy"][k] == summary["tet"][k], f"Tet4 baseline changed {k}")
    return summary


def compare_histories(a, b):
    """Old and new Tet4 use identical partitions and time-dependent input."""
    peak = 0.
    for suffix in (".csv", "_pressure_faces.csv"):
        x, y = (history(root/("tube"+suffix)) for root in (a, b))
        require(len(x) == len(y) and x, "Tet4 history length mismatch")
        for first, second in zip(x, y):
            require(first.keys() == second.keys(), "Tet4 observation schema mismatch")
            peak = max(peak, max(abs(first[k]-second[k])/(1+abs(first[k])) for k in first))
    require(peak < 2.e-9, f"Tet4 history changed {peak}")
    return peak


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--baseline", type=Path, help="Pre-change, optimized Tet4 executable")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--inputs", type=Path)
    parser.add_argument("--reuse-inputs", action="store_true")
    parser.add_argument("--size", choices=["small", "pilot", "medium"], default="medium")
    parser.add_argument("--aligned", action="store_true", help="Also use common O-grid and axial subdivisions")
    parser.add_argument("--mapped-high-order", action="store_true",
                        help="Use 64 fluid integration points on each mapped volume. Tet4 stays unchanged.")
    parser.add_argument("--backend", choices=["aij", "m5"], default="m5")
    parser.add_argument("--ranks", type=int, default=8)
    parser.add_argument("--mpiexec", default="mpiexec")
    parser.add_argument("--steps", type=int, default=4)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--warmup", type=int, choices=[0, 1], default=1, help="One extra untimed first step per case")
    parser.add_argument("--only", nargs="+", choices=list(MEDIUM), default=list(MEDIUM))
    parser.add_argument("--resume", action="store_true", help="Reuse successful runs with matching binary and input hashes")
    args = parser.parse_args()
    require(min(args.ranks, args.steps, args.repeat) > 0 and "tet" in args.only, "Require a Tet4 control and positive counts")
    args.exe = args.exe.resolve()
    args.out = args.out.resolve()
    args.inputs = (args.inputs or args.out/"inputs").resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    manifest = args.out/"results.json"
    require(args.resume or not manifest.exists(), f"Existing results in {args.out}")
    environment = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    os.environ.update(environment)
    shapes = {"small": SMALL, "pilot": PILOT, "medium": MEDIUM}[args.size]
    sizes = {kind: shapes[kind] for kind in args.only}
    sizes = {"tet": sizes.pop("tet"), **sizes}
    if args.aligned:
        sizes.update({"aligned-"+kind: sizes["tet"] for kind in args.only if sizes[kind] != sizes["tet"]})
    launch = [args.mpiexec, "--bind-to", "core", "-n", str(args.ranks)]
    options = ["-options_file", PRESETS/"34.opts"]
    if args.backend == "m5":
        options += ["-options_file", PRESETS/"native-split.opts"]
    options.extend(OPT)
    binaries = {"candidate": digest(args.exe)}
    if args.baseline:
        args.baseline = args.baseline.resolve()
        binaries["legacy"] = digest(args.baseline)
    meta = dict(size=args.size, steps=args.steps, ranks=args.ranks, repeat=args.repeat,
                warmup=args.warmup, backend=args.backend, launch=launch,
                mapped_options=["-fsi_mapped_high_order"] if args.mapped_high_order else [],
                options=[str(x.relative_to(ROOT)) if isinstance(x, Path) else x for x in options],
                files_sha256={str(p.relative_to(ROOT)): digest(p) for p in options if isinstance(p, Path)},
                environment=environment, executables_sha256=binaries, source_sha256=source_id(),
                runner_sha256=digest(Path(__file__)),
                generator_sha256=digest(ROOT/"cases/fsi/generate_mixed_tube.py"),
                platform=platform.release(), cpu=next((line.split(":", 1)[1].strip() for line in
                    Path("/proc/cpuinfo").read_text().splitlines() if line.startswith("model name")), "unknown"),
                mpiexec=subprocess.check_output([args.mpiexec, "--version"], text=True).splitlines()[0])
    if (ROOT/".git").exists() and shutil.which("git"):
        meta["base"] = subprocess.check_output(["git", "-C", ROOT, "rev-parse", "HEAD"], text=True).strip()
    meshes, cases = {}, {}
    for name, config in sizes.items():
        meshes[name], cases[name] = prepare(args, name, config)
        require(cases[name] == cases["tet"], "Physical configuration must be identical")
    data = dict(metadata=meta, case=cases["tet"], meshes=meshes, warmup={}, runs={}, order=[])
    if manifest.exists():
        previous = read(manifest)
        for key in ("metadata", "meshes", "case"):
            require(previous[key] == data[key], f"Cannot resume a different {key}")
        data = previous
    write(manifest, data)
    keys = list(meshes)
    if args.baseline:
        keys.insert(0, "legacy")
    dt = data["case"]["fsi"]["dt"]
    for index in range(1-args.warmup, args.repeat+1):
        # Alternate the pair order to avoid assigning all cold starts to one binary.
        order = keys if index % 2 else keys[::-1]
        for name in order:
            if (index == 0 and name in data["warmup"]) or (index and len(data["runs"].get(name, [])) >= index):
                continue
            candidate = name != "legacy"
            exe = args.exe if candidate else args.baseline
            key = name if candidate else "tet"
            root = args.inputs/key
            work = args.out/f"run-{index}"/name
            work.mkdir(parents=True, exist_ok=True)
            count = args.steps if index else 1
            cmd = [*launch, exe, "-case", root/"case.json", "-partition", root/f"parts{args.ranks}",
                   *options, *(meta["mapped_options"] if key != "tet" else []),
                   "-output", work/"tube.vtu", "-stop_after", count]
            require(digest(exe) == binaries["candidate" if candidate else "legacy"], "Executable changed during run")
            print(f"start trial={index} case={name}", flush=True)
            started = datetime.now(timezone.utc).isoformat()
            elapsed, peak = run(cmd, work/"solver.log")
            result = check(work, count, args.ranks, meshes[key], dt, args.backend, candidate=candidate)
            result.update(started_utc=started, wall_s=elapsed, rss_bytes=peak,
                          log_sha256=digest(work/"solver.log"), history_sha256=digest(work/"tube.csv"))
            if not index:
                data["warmup"][name] = result
            else:
                data["runs"].setdefault(name, []).append(result)
                data["order"].append([index, name])
            write(manifest, data)
            print(f"done trial={index} case={name} wall={elapsed:.3f} "
                  f"step={statistics.mean(result['step_s']):.3f} assembly={statistics.mean(result['assembly_s']):.3f} "
                  f"ksp={sum(result['iterations'])} rss_GiB={peak/2**30:.2f}", flush=True)
        if args.baseline:
            trial = args.out/f"run-{index}"
            error = compare_histories(trial/"legacy", trial/"tet")
            pair = data["runs"] if index else data["warmup"]
            old, new = (pair[k][index-1] if index else pair[k] for k in ("legacy", "tet"))
            for key in ("dofs", "nnz", "coo_entries", "coo_contributions", "newton", "iterations", "matrices"):
                require(old[key] == new[key], f"Trial {index} changed Tet4 {key}")
            if index:
                data.setdefault("tet4_pairs", {})[str(index)] = {
                    "history_error": error, "wall_ratio": new["wall_s"]/old["wall_s"],
                    **{k+"_ratio": sum(new[k])/sum(old[k]) for k in ("assembly_s", "linear_s", "step_s")}}
            data["tet4_history_error"] = max(error, data.get("tet4_history_error", 0.))
        if index:
            data["summary"] = summarize(data)
        write(manifest, data)
    summary = data["summary"]
    with (args.out/"summary.csv").open("w", newline="", encoding="utf8") as stream:
        writer = csv.DictWriter(stream, fieldnames=["mesh", *summary["tet"]])
        writer.writeheader()
        for name in keys:
            writer.writerow({"mesh": name, **summary[name]})
    print(f"results={manifest}", flush=True)


if __name__ == "__main__":
    main()

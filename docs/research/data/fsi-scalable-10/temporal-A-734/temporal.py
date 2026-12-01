"""Three fixed time steps on the archived A tube mesh and exact four-rank partition."""
import argparse
import json
import math
import os
from pathlib import Path
import shlex
import shutil
import sys
import traceback

P0 = Path("/home/shuoxing/workspace/fsi-scalable-10-runs/c20-128-newpath-20261201T140247Z-KwKexf")
sys.path.insert(0, str(P0))
from c20_inputs import (
    CASE_SHA, DATA, ELF, ELF_SHA, FIXED, LU, NAMES, W, audit_corrections, digest, formal,
    guard, identity, native_command, pin, read, read_mesh, require, save,
)
from paired_tube import MATERIAL, PEAK, physical
from tube_protocol import compare_trajectories, output_manifest, pressure_face_history, records, solver_options
import benchmark_fsi_assembly as assembly

sys.path.insert(0, str(DATA / "fsi-linear-transient-2026-11-24"))
from perfused_eon import periodic_modes
from study_hydrostatic_fsi import recovered_state

REFERENCE = W / "fsi-scalable-05-runs/A20-lu"
RECEIPT = "dd1cfbefc2ae53252ff64ec8cd67fd1f15a4f23edb3f3873846359f8819e2f55"
RANKS, DOFS = 4, 869
GRID = {32: 240, 64: 360, 128: 660}
CYCLES, SAMPLES = 7, 8
EXPECTED = {
    "flow_over_inlet", "area_over_static", "inlet_pressure_over_RQ",
    "interface_displacement_over_static_radius_change",
}


def setup():
    original = pin(REFERENCE / "window.json", RECEIPT)
    require(original["job"] == "482" and original["case"] == "A"
            and original["ranks"] == RANKS and original["policy"] == LU
            and original["inputs"]["case.json"] == CASE_SHA and digest(ELF) == ELF_SHA,
            "Archived A mesh and stage Release identity")
    require(all(digest(REFERENCE / filename) == original["inputs"][filename] for filename in NAMES),
            "Historical A inputs changed")
    part = Path(original["command"][original["command"].index("-partition") + 1])
    formal.partition(part, original["partition"])
    meshes = [read_mesh(REFERENCE / name) for name in NAMES[1:]]
    return original, part, meshes


def recipe(part, direct):
    if direct:
        return [original_mpi(), "--map-by", "core", "--bind-to", "core", "--report-bindings",
                "-n", str(RANKS), str(ELF), "-case", "case.json", "-partition", str(part),
                "-fsi_threads", "1", *solver_options(LU), "-snes_monitor", "-snes_linesearch_monitor"]
    argv, _ = native_command(P0, part, "B")
    argv[argv.index("-n") + 1] = str(RANKS)
    return argv


def original_mpi():
    return "/opt/software/openmpi-4.1.8-gcc-11.5.0/bin/orterun"


def arm(folder, n, part, direct):
    folder.mkdir()
    case = read(REFERENCE / "case.json")
    case["fsi"].update(steps=CYCLES * n, dt=1 / n, output_interval=n // SAMPLES)
    save(folder / "case.json", case)
    for name in NAMES[1:]:
        shutil.copyfile(REFERENCE / name, folder / name)
    cmd = recipe(part, direct)
    (folder / "launch.command").write_text(shlex.join(cmd) + "\n")
    metrics = guard.run(folder, cmd, GRID[n])
    run = dict(job=os.environ["SLURM_JOB_ID"], ranks=RANKS, command=cmd,
               log_sha256=digest(folder / "solve.log"), **metrics)
    save(folder / "run.json", run)
    require(run["exit_code"] == 0 and not run["guard_error"] and len(run["bindings"]) == RANKS
            and sorted(value[0] for value in run["bindings"].values()) == list(range(RANKS)),
            f"Solver exit or exclusive binding issue at dt=1/{n} {folder.name}")
    audit = audit_corrections(folder, CYCLES * n, RANKS, LU if direct else FIXED)
    require(audit["dofs"] == DOFS and audit["corrections"] > 0, "Unexpected A equation dimension")
    text = (folder / "solve.log").read_text().splitlines()
    coarse, structure_metadata = None, None
    if not direct:
        coupled = records(text, "pc_monolithic_mg prefix=rcr_bulk_ ")
        require(coupled and all(int(row["coarse_processes"]) == 1 and row["single_precision"] == "0"
                                for row in coupled), "Coupled one-rank FP64 PC did not instantiate")
        coarse = sorted({int(row["coarsest_rows"]) for row in coupled})
        structure_metadata = sorted({line for line in text if line.startswith("pc_monolithic_mg_solid")})[:4]
    pvd = output_manifest(folder, CYCLES * n, RANKS, dt=1/n, interval=n//SAMPLES)
    result = dict(inputs={name: digest(folder / name) for name in NAMES}, invocation=identity(folder / "run.json"),
                  linear={key: audit[key] for key in ("corrections", "dofs", "max_ratio", "ksp_iterations", "ksp", "pc")},
                  coupled_coarse_rows=coarse, structure_metadata=structure_metadata,
                  output_manifest=pvd, elapsed_s=run["T_job"], memory_peak_bytes=run["rss_peak"],
                  resource_headroom_bytes=run["lowest"]["effective_headroom_bytes"])
    save(folder / "audit.json", result)
    return result


def periodic(folder, n, meshes):
    steps, every = CYCLES * n, n // SAMPLES
    state = physical(folder, "eon", meshes, steps, RANKS, write=False, dt=1/n, interval=every)
    trace = {row["step"]: row for row in state["trace"]}
    history = assembly.history(folder / "tube.csv", steps, 1/n)
    ports = pressure_face_history(folder, history, [2], 0)
    history = {row["step"]: row for row in history}
    interface = {node for tag, tri in meshes[1][2] if tag == 13 for node in tri}
    require(interface, "No interface node in A mesh")
    samples, previous, largest = [], {}, 0.
    for step in range(5*n + every, 7*n+1, every):
        obs, row = trace[step], history[step]
        outer = ports[step, 2]["endpoint_mean_pressure"]
        samples.append(dict(time=step/n, full_inlet=4*row["endpoint_inlet_flow"], full_outlet=PEAK*obs["outlet"],
                            full_wall_flux=4*row["endpoint_wall_flux"], inlet_mean_pressure=outer+obs["dp"],
                            outlet_mean_pressure=outer, circuit_pressure=row["endpoint_rcr_pressure"],
                            capacitor_pressure=row["endpoint_capacitor_pressure"], area_strain=obs["area"]))
        field = recovered_state(folder, f"tube_step{step}_solid", meshes[1], True, RANKS)
        displacement = {node: field[node].displacement for node in interface}
        if step <= 6*n:
            previous[step] = displacement
        else:
            largest = max(largest, max(math.dist(value, previous[step-n][node])
                                      for node, value in displacement.items()))
    strain = MATERIAL.lame_area_strain(20)
    mode, change = periodic_modes(samples, 1., PEAK, 20., strain)
    scale = .01 * (math.sqrt(1+strain)-1)
    change["interface_displacement_over_static_radius_change"] = largest / scale
    require(set(change) == EXPECTED and all(math.isfinite(v) and v >= 0 for v in change.values()),
            "Invalid intercycle comparison")
    return dict(limit=1e-3, steady=all(v < 1e-3 for v in change.values()), normalized_change=change,
                last_cycle_phasor=mode, interface_nodes=len(interface), displacement_scale_m=scale,
                samples_per_cycle=SAMPLES, time_s=[[5, 6], [6, 7]])


def time_difference(output, n, cycle):
    groups = {}
    phases = []
    for phase in range(1, SAMPLES + 1):
        left = (cycle - 1) * n + phase * (n // SAMPLES)
        right = 2 * left
        coarse = assembly.physical_fields(output / f"dt-{n}/candidate/tube_step{left}.vtu", RANKS)
        fine = assembly.physical_fields(output / f"dt-{2*n}/candidate/tube_step{right}.vtu", RANKS)
        require(coarse.keys() == fine.keys(), "Temporal field nodes do not match")
        per_phase = {}
        phases.append(left/n)
        for (d, node, name), vals in coarse.items():
            size = math.dist(vals, fine[d, node, name])
            require(math.isfinite(size), "Nonfinite temporal difference")
            key = ("solid" if d else "fluid") + "/" + name
            count, squares, peak = per_phase.get(key, (0, 0., 0.))
            per_phase[key] = (count + 1, squares + size*size, max(peak, size))
        require(len(per_phase) == 11, "Incomplete temporal field set")
        for key, (count, squares, peak) in per_phase.items():
            group = groups.setdefault(key, {"squares": [], "peak": 0.})
            group["squares"].append(squares / count)
            group["peak"] = max(group["peak"], peak)
    return dict(time_s=phases, norms={key: dict(rms=math.sqrt(sum(row["squares"])/SAMPLES), maximum=row["peak"])
                                    for key, row in groups.items()})


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--run", type=Path)
    arguments = parser.parse_args()
    history, part, meshes = setup()
    definitions = dict(binary=identity(ELF), archived_input=identity(REFERENCE / "window.json"),
                       partition=dict(path=str(part), hashes=history["partition"]),
                       requested_levels=[dict(dt=1/n, cycles=CYCLES, steps=CYCLES*n,
                                              output_every=n//SAMPLES, wall_s=wall) for n,wall in GRID.items()])
    if arguments.run is None:
        print(json.dumps(definitions, indent=2))
        for direct in (False, True):
            print(shlex.join(recipe(part, direct)))
        return
    output = arguments.run
    guard.RANKS, guard.RSS_CAP = RANKS, 8 * guard.GIB
    require(sorted(os.sched_getaffinity(0)) == list(range(RANKS)), "Wrong physical CPU mask")
    result = dict(job=os.environ["SLURM_JOB_ID"], case="A", dofs=DOFS, ranks=RANKS,
                  definitions=definitions, levels={}, errors={})
    for n in GRID:
        folder = output / f"dt-{n}"
        folder.mkdir()
        item = result["levels"][str(n)] = {"eligible": False}
        try:
            item["candidate"] = arm(folder / "candidate", n, part, False)
            item["reference"] = arm(folder / "direct", n, part, True)
            compared = compare_trajectories(folder / "candidate", folder / "direct", CYCLES*n,
                                            meshes, (RANKS, RANKS), FIXED, dt=1/n, interval=n//SAMPLES)
            require(len(compared["full_field_differences"]) == CYCLES*SAMPLES
                    and all(len(row) == 12 for row in compared["full_field_differences"]),
                    "Incomplete independent trajectory comparison")
            save(folder / "physical-comparison.json", compared)
            item.update(eligible=True, physical=identity(folder / "physical-comparison.json"),
                        physical_max=max(compared["physical_gates"].values()))
            item["cycles"] = {key: periodic(folder / key, n, meshes) for key in ("candidate", "direct")}
            item["steady"] = all(row["steady"] for row in item["cycles"].values())
        except Exception as exc:
            result["errors"][str(n)] = f"{type(exc).__name__}: {exc}"
            traceback.print_exc()
        save(output / "temporal-progress.json", result)
    if not result["errors"]:
        result["starting"] = {str(n): time_difference(output, n, 1) for n in (32, 64)}
        if all(row["steady"] for row in result["levels"].values()):
            result["periodic"] = {str(n): time_difference(output, n, 7) for n in (32, 64)}
    result["steady_temporal_comparison_available"] = "periodic" in result
    save(output / "temporal-summary.json", result)
    sys.exit(0 if result["steady_temporal_comparison_available"] else 1)


if __name__ == "__main__":
    main()

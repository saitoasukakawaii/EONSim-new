"""Qualify the smaller coarse communicator and measure alternating B416 pairs."""
import importlib.util
import json
import os
from pathlib import Path
import shlex
import statistics
import subprocess
import sys

root = Path(sys.argv[1])
native_dir = root.parent/'B416-native-692'
native_spec = importlib.util.spec_from_file_location('native_b416',native_dir/'native-b416.py')
native = importlib.util.module_from_spec(native_spec)
native_spec.loader.exec_module(native)
events_spec = importlib.util.spec_from_file_location('profile_events',root/'profile_events.py')
profile = importlib.util.module_from_spec(events_spec)
events_spec.loader.exec_module(profile)


def source_identity():
    head = native.git("rev-parse", "HEAD")
    branch = native.git("symbolic-ref", "--short", "HEAD")
    tree = native.git("rev-parse", f"{native.CANDIDATE}^{{tree}}")
    native.require(branch == native.BRANCH and tree == native.TREE, "Changed branch or build tree")
    subprocess.run(["git", "merge-base", "--is-ancestor", native.CANDIDATE, head],
                   cwd=native.SOURCE, check=True)
    native.require(not native.git("status", "--porcelain"), "Nonclean checkout")
    allowed = ("docs/development/", "docs/research/data/fsi-scalable-09/", "website/drafts/")
    paths = native.git("diff", "--name-only", native.CANDIDATE, head).splitlines()
    native.require(all(path == "docs/research/KNOWLEDGE_LOG.md" or path.startswith(allowed) for path in paths), "Production or validation inputs changed")
    return dict(source=native.CANDIDATE, tree=tree, checkout=head, branch=branch)


case = "gmres_gamg_near_nullspace"
original = native.read(native_dir / "native-summary.json")
qualified, = (arm for arm in original["arms"] if arm["arm"] == case)
native.require(qualified["eligible"], "Missing qualified original B416 arm")
pieces, original_recipe = native.prepare_inputs()
source = source_identity()
build = native.build_identity(root)
meshes = [native.read_mesh(native.ORIGINAL / name) for name in ("fluid.msh", "solid.msh")]
coarse_flag = native.PREFIX + "coarse_rows_per_rank"
native.require(original_recipe.count(coarse_flag) == 1, "Missing unambiguous original coarse option")
position = original_recipe.index(coarse_flag) + 1
native.require(original_recipe[position] == "64", "Changed original coarse option")
instrumentation = [native.PREFIX + "profile_levels", "true", "-fsi_assembly_report", "true",
                   "-solver_rank_report", "true", "-log_view", ":petsc-profile.csv:ascii_csv"]
process_flag = native.PREFIX + "coarse_processes"
solver_flag = native.PREFIX + "coarse_telescope_pc_factor_mat_solver_type"
native.require(original_recipe.count(process_flag) == 1, "Missing original coarse process option")
process_position = original_recipe.index(process_flag) + 1
native.require(original_recipe[process_position] == "0", "Changed original coarse process option")
native.require(solver_flag not in original_recipe, "Existing coarse factor option")
tuning_flags = {coarse_flag, process_flag, solver_flag}
configs = {
    "rows64": (64, 16, ()),
    "rows256": (256, 4, ()),
    "rows512": (512, 2, ()),
    "one_mumps": (0, 1, (process_flag, "1", solver_flag, "mumps")),
}
common_command = None


def audit_command(folder, budget, extra):
    global common_command
    tokens = iter(shlex.split((folder / "launch.command").read_text().splitlines()[1]))
    shared, tuning = [], {}
    for token in tokens:
        if token in tuning_flags:
            native.require(token not in tuning, f"Repeated tuning option {token}")
            tuning[token] = next(tokens)
        else:
            shared.append(token)
    expected = {coarse_flag: str(budget), process_flag: "0", **dict(zip(extra[::2], extra[1::2]))}
    native.require(tuning == expected, f"Unexpected tuning options {tuning}")
    if common_command is None:
        common_command = shared
    native.require(shared == common_command, "A solver argument outside the coarse configuration changed")
    return tuning


def run(label, config):
    budget, expected_processes, extra = configs[config]
    out = root / label
    out.mkdir()
    recipe = list(original_recipe)
    recipe[position] = str(budget)
    overrides = dict(zip(extra[::2], extra[1::2]))
    recipe[process_position] = overrides.pop(process_flag, "0")
    for flag, value in overrides.items():
        recipe.extend((flag, value))
    result = native.run_arm(out, pieces, recipe + instrumentation, build, meshes, case, True)
    folder = out / case
    if (folder / "launch.command").is_file():
        native.capture(result, "tuning", lambda: audit_command(folder, budget, extra))
    if result["complete_individual_gates"]:
        native.capture(result, "comparison", lambda: native.compare_trajectories(
            folder, native_dir / "superlu_reference", native.STEPS, meshes,
            (native.RANKS, native.RANKS), native.FIXED, dt=native.DT, interval=native.INTERVAL))
    csv = folder / "petsc-profile.csv"
    event_data = {}
    if csv.is_file():
        native.capture(event_data, "events", lambda: profile.read_events(csv))
        native.capture(event_data, "native", lambda: profile.native_timings(folder / "solve.log"))
    observed = event_data.get("native", {}).get("observed_coarse_processes")
    linear = result.get("linear", {})
    eligible = (result.get("process_exit_code") == 0 and "comparison" in result
                and "tuning" in result and not result.get("errors")
                and "events" in event_data and not event_data.get("errors")
                and observed == [expected_processes]
                and len(result["accepted_steps"]) == 20 and linear.get("corrections") == 40)
    result["eligible"] = eligible
    native.save(out / "qualification-with-reference.json", result)
    native.save(out / "event-summary.json", event_data)
    row = dict(directory=label, config=config, rows_per_rank=budget, eligible=eligible,
               observed_coarse_processes=observed, elapsed_seconds=result.get("elapsed_seconds"),
               rss_peak=result.get("process_tree_rss_peak"), max_original_residual_fraction=linear.get("max_ratio"),
               corrections=linear.get("corrections"), accepted_steps=len(result["accepted_steps"]),
               errors=result.get("errors", {}), event_errors=event_data.get("errors", {}))
    print(json.dumps(row), flush=True)
    return row


pilots = []
for config in ("rows256", "rows512", "one_mumps"):
    pilots.append(run("pilot-" + config, config))
    native.save(root / "pilots.json", pilots)
eligible_pilots = [pilot for pilot in pilots if pilot["eligible"]]
native.require(eligible_pilots, "All coarse candidates failed qualification")
selected = min(eligible_pilots, key=lambda pilot: pilot["elapsed_seconds"])["config"]
print(f"Selected {selected}", flush=True)
pairs = []
for i, order in enumerate(("AB", "BA", "AB"), 1):
    steps = {arm: run(f"pair{i}-{arm}", "rows64" if arm == "A" else selected) for arm in order}
    rates = 100 * (1 - steps["B"]["elapsed_seconds"] / steps["A"]["elapsed_seconds"]) if all(
        step["eligible"] for step in steps.values()) else None
    pair = dict(pair=i, order=order, arms=steps, reduction_percent=rates)
    pairs.append(pair)
    native.save(root / f"paired-{i}.json", pair)
native.require(source_identity() == source, "Changed source during paired profiling")
rates = [pair["reduction_percent"] for pair in pairs if pair["reduction_percent"] is not None]
summary = dict(source=source, job=os.environ["SLURM_JOB_ID"], reference_job=original["job"],
               baseline="rows64", selected=selected, pilots=pilots, qualified_pairs=len(rates), pairs=pairs,
               median_reduction_percent=statistics.median(rates) if len(rates) == 3 else None)
native.save(root / "coarse-ladder-summary.json", summary)
print(json.dumps(summary, indent=2), flush=True)
sys.exit(0 if len(rates) == 3 else 1)

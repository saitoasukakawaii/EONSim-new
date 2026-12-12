"""Prepare only previously unseen FGMRES option probes on the official 32-rank pipe."""

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil

from scripts.workflow.common import ROOT, input_digest, sha256, source
from scripts.workflow.examples.fsi_auto import DECK, ITERATIVE
from scripts.workflow.fsi_evidence import classify, read


def prepare(args):
    registry = read(args.registry)
    control = next(r["identity"] for r in registry["runs"] if r["identity"]["case_id"] == "official-pipe3d-A")
    binary, directory = args.binary.resolve(strict=True), args.directory.resolve(strict=True)
    runtime = args.runtime.read_text(encoding="utf-8")
    elf = sha256(binary)
    if (not any(line.split() == [elf, str(binary)] for line in runtime.splitlines())
            or "3.23.7" not in runtime or "4.1.8" not in runtime or "not found" in runtime):
        raise ValueError("missing or incompatible Release runtime receipt")
    deck = ROOT / "cases/fsi" / DECK
    if (sha256(deck) != control["yaml_sha256"] or
            sha256(directory / "part32/manifest.yaml") != control["partition_sha256"] or
            {f: sha256(directory / f) for f in ("lumen.msh", "wall.msh")} != control["mesh_sha256"]):
        raise ValueError("official inputs differ from the qualified control")
    shards = {f"rank_{i}.h5" for i in range(32)}
    if {p.name for p in (directory / "part32").iterdir()} != shards | {"manifest.yaml"}:
        raise ValueError("expected the complete 32-rank partition")
    # The partition manifest carries counts only. Authenticate every shard.
    files = sorted((directory / "part32").iterdir())
    roster = "".join(f"{sha256(p)}  ./{p.name}\n" for p in files)
    if hashlib.sha256(roster.encode()).hexdigest() != args.partition_inventory_sha256:
        raise ValueError("partition shards differ from the audited inventory")
    partition = input_digest(directory / "part32")
    driver = ROOT / "docs/research/data/fsi-qual-03/run_pipe_screen.py"
    module = importlib.util.spec_from_file_location("screen", driver)
    screen = importlib.util.module_from_spec(module)
    module.loader.exec_module(screen)
    target = args.output.resolve()
    target.mkdir(mode=0o700)
    shutil.copyfile(deck, target / "case.yaml")
    (target / "eonsim.sha256").write_text(f"{elf}  {binary}\n", encoding="utf-8")
    launcher = ["mpirun", "-n", "32", "--map-by", "core", "--bind-to", "core", "--report-bindings", str(binary)]
    options = screen.parse_options(ITERATIVE + [
        "-nonlinear_true_residual", "true", "-ksp_gmres_restart", "30", "-skip_petscrc",
        "-options_left", "true", "-case", "case.yaml", "-partition", str(directory / "part32"),
        "-checkpoint", "checkpoint", "-stop_after", "1", "-log_view", ":petsc-profile.txt",
        "-snes_converged_reason", "-ksp_converged_reason", *screen.REPORTS])
    decisions, cases = {}, []
    script_sha = source()
    for restart, arm, leg in [(30, "restart60", "A"), (60, "restart60", "B"), (90, "restart90", "B")]:
        cid = f"restart-{restart}-probe"
        case = screen.async_leg(launcher, options, target, arm, leg, True)
        argv = case["command"]
        lock = dict(control, source_sha=script_sha, relevant_source=sha256(args.build_inventory),
                    binary_sha256=elf, first_step=1, last_step=1,
                    solver_options=argv[argv.index("{binary}") + 1:],
                    dependencies=dict(petsc="3.23.7 Release", mpi="Open MPI 4.1.8",
                                      configuration_sha256=sha256(args.runtime), partition_tree=partition),
                    output_protocol="one cold step with KSP view", protocol="FSI-AUTO-10 probe")
        request = dict(identity=lock, scopes=["effective_restart"], fresh_inputs_ready=True)
        verdict = classify(registry, request)
        decisions[cid] = dict(request=request, **verdict)
        if verdict["decision"] == "RUN":
            case.update(id=cid, disk_mb=256)
            case["inputs"].extend([str(target / "decisions.json"), str(args.runtime.resolve()),
                                   str(args.build_inventory.resolve())])
            cases.append(case)
    publish(target / "decisions.json", decisions)
    for case in cases:
        lock = decisions[case["id"]]["request"]["identity"]
        case["expected_inputs"] = {
            "case.yaml": lock["yaml_sha256"], **lock["mesh_sha256"], "part32": partition,
            "decisions.json": sha256(target / "decisions.json"), driver.name: sha256(driver),
            args.runtime.name: lock["dependencies"]["configuration_sha256"],
            args.build_inventory.name: lock["relevant_source"],
        }
    if cases:
        publish(target / "plan.json", dict(version=1, partition=args.partition, max_parallel=1,
                defaults=dict(mem_mb=12288, minutes=5, exclusive=True), cases=cases))
    return {key: entry["decision"] for key, entry in decisions.items()}


def publish(path, obj):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(obj, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("binary", "directory", "registry", "runtime", "build_inventory", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--partition", required=True)
    parser.add_argument("--partition-inventory-sha256", required=True)
    print(json.dumps(prepare(parser.parse_args())))

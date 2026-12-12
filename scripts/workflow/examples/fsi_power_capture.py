"""Plan missing cold-step R/A signed operands only, using the registered probe Release."""

import argparse
import json
from pathlib import Path
import shutil

from scripts.workflow.common import ROOT, sha256, source
from scripts.workflow.examples.fsi_auto import DECK, solver_options
from scripts.workflow.examples.fsi_restart_probe import audited_partition, publish
from scripts.workflow.fsi_evidence import classify, identity, read, require


REGISTRY = ROOT / "docs/research/data/fsi-auto-01-12/registry.json"
SCOPE = "step1_signed_operands"
PREFIX = ["env", "-u", "PETSC_OPTIONS", "-u", "PETSC_OPTIONS_YAML", "mpirun", "-n", "32",
          "--map-by", "core", "--bind-to", "core", "--report-bindings", "{binary}"]


def capture_options(arm):
    return ["-case", "{inputs}/case.yaml", "-partition", "{inputs}/part32",
            "-output", "{work}/pipe.vtu", "-stop_after", "1", "-checkpoint", "{work}/checkpoint",
            "-fsi_power_audit_step", "1", *solver_options(arm, capture=False)]


def requests(registry, release, revision):
    decisions = {}
    for arm in ("R", "A"):
        key = f"power-{arm.lower()}-01"
        lock = dict(release, case_id="official-pipe3d-" + arm, source_sha=revision,
                    solver_options=capture_options(arm), protocol="FSI-AUTO-05 signed capture",
                    output_protocol="cold step 1 native VTU, checkpoint and signed power operands")
        request = dict(identity=lock, scopes=[SCOPE], fresh_inputs_ready=True)
        decisions[key] = dict(request=request, **classify(registry, request))
    return decisions


def capture_plan(decisions, binary, inputs, hashes, partition):
    cases = []
    for arm in ("R", "A"):
        key = f"power-{arm.lower()}-01"
        entry = decisions[key]
        if entry["decision"] != "RUN":
            continue
        lock = entry["request"]["identity"]
        verify = dict(kind="external", timeout_s=300, command=[
            "{python}", "-B", "{root}/scripts/workflow/fsi_power_capture.py", "{work}", "{verdict}",
            "--repo", "{root}", "--inputs", "{inputs}", "--binary", "{binary}", "--arm", arm])
        cases.append(dict(id=key, binary=str(binary), expected_binary_sha256=lock["binary_sha256"],
                          inputs=list(map(str, inputs)), expected_inputs=hashes, verify=verify,
                          command=PREFIX + lock["solver_options"], disk_mb=768, checkpoint="checkpoint"))
    if not cases:
        return None
    # Independent raw captures. Cross-arm comparison takes place only after both are audited.
    return dict(version=1, partition=partition, max_parallel=1,
                defaults=dict(nodes=1, ranks=32, threads=1, mem_mb=49152, minutes=10, exclusive=True),
                cases=cases)


def prepare(args):
    registry = read(args.registry)
    # The 941 identity is pinned in the reviewed repository. An updated evidence registry
    # can suppress a solve, but cannot substitute a new binary, deck or partition.
    pinned = read(REGISTRY)
    release, = [r["identity"] for r in pinned["runs"] if r["run_id"] == "941_0"]
    identity(release)
    binary = args.binary.resolve(strict=True)
    mesh = args.directory.resolve(strict=True)
    deck = ROOT / "cases/fsi" / DECK
    deps = release["dependencies"]
    require(sha256(binary) == release["binary_sha256"]
            and sha256(args.runtime) == deps["configuration_sha256"]
            and sha256(args.build_inventory) == release["relevant_source"],
            "unregistered build or runtime")
    tree = audited_partition(mesh / "part32", args.partition_inventory_sha256, release["partition_sha256"])
    require(tree == deps["partition_tree"] and sha256(deck) == release["yaml_sha256"]
            and all(sha256(mesh / name) == value for name, value in release["mesh_sha256"].items()),
            "changed official inputs")
    decisions = requests(registry, release, source())
    out = args.output.resolve()
    out.mkdir(mode=0o700)
    publish(out / "decisions.json", decisions)
    if any(d["decision"] == "RUN" for d in decisions.values()):
        shutil.copyfile(deck, out / "case.yaml")
        inputs = [out / "case.yaml", mesh / "part32", *(mesh / n for n in release["mesh_sha256"]),
                  args.runtime.resolve(), args.build_inventory.resolve(), out / "decisions.json"]
        hashes = {"case.yaml": release["yaml_sha256"], **release["mesh_sha256"], "part32": tree,
                  args.runtime.name: deps["configuration_sha256"], args.build_inventory.name: release["relevant_source"],
                  "decisions.json": sha256(out / "decisions.json")}
        require(len(hashes) == len(inputs), "input filename collision")
        publish(out / "plan.json", capture_plan(decisions, binary, inputs, hashes, args.partition))
    return {key: d["decision"] for key, d in decisions.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("binary", "directory", "runtime", "build_inventory", "output"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--registry", type=Path, default=REGISTRY)
    parser.add_argument("--partition", required=True)
    parser.add_argument("--partition-inventory-sha256", required=True)
    print(json.dumps(prepare(parser.parse_args())))

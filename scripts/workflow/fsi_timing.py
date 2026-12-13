"""Continuous prediction timing evidence only. Never grants physical qualification."""

import math
from pathlib import Path

from .common import ROOT, input_digest
from .examples.fsi_auto import DECK, pipe_command, solver_options
from .fsi_evidence import contained, identity, object_pairs, read, require, sha256
from .verify import validate


def spec_name(case):
    validate(case["verify"])
    return case["verify"]["command"][9].removeprefix("{inputs}/")


def registered_specs(cases, inputs, requests):
    sources = {Path(p).name: ROOT / p for p in inputs}
    require(len(sources) == len(inputs), "duplicate timing verifier input")
    a, b = (requests[arm]["identity"] for arm in "AB")
    require({**a, "solver_options": b["solver_options"]} == b,
            "prediction pair differs outside solver options")
    for case in cases:
        name = spec_name(case)
        root, *tail = name.split("/")
        require(root in sources, "timing specification must be staged")
        path = contained(sources[root].resolve(strict=True), "/".join(tail)) if tail else sources[root]
        spec = read(path)
        check_spec(case, spec)
        require(spec["identity"] == requests[case["pair"]["arm"]]["identity"],
                "timing specification differs from registry")


def check_spec(case, spec):
    lock = spec["identity"]
    identity(lock)
    pair = case["pair"]
    arm, index = pair["arm"], pair["index"]
    last = lock["last_step"]
    require(arm in ("A", "B") and type(index) is int and 1 <= index <= (5 if last == 80 else 1)
            and last in (4, 20, 80) and pair["group"] == f"predict-{last}"
            and pair["signature"] == f"official-pipe3d-nodal-32x1-dt1e-4-steps{last}"
            and case["id"] == f"predict-{last}-{index}-{arm.lower()}"
            and spec["async_case_id"] == case["id"] and spec["profile"] == "pipe_timing"
            and type(spec["schema"]) is int and spec["schema"] == 1 and spec["config"] == {}
            and case["verify"]["scope"] == dict(case=case["id"], first=1, last=last, profile="pipe_timing"),
            "wrong timing case, profile or window")
    require(lock["protocol"] == "FSI-QUAL-01" and lock["case_id"] == "official-pipe3d-A"
            and lock["initial_state"] == "official cold start" and lock["first_step"] == 1
            and lock["dt"] == 1e-4 and lock["ranks"] == 32 and lock["threads"] == 1
            and lock["binding"] == "core" and lock["solver_options"] == solver_options("A", capture=False, leg=arm)
            and case["command"] == pipe_command("A", last, capture=False, leg=arm)
            and "restart_from" not in case and not case.get("retries"),
            "timing requires a single locked, uninterrupted prediction arm")
    return lock


def preflight(case, inputs, source):
    path = contained(inputs.resolve(strict=True), spec_name(case))
    spec = read(path)
    lock = check_spec(case, spec)
    resources = case["resources"]
    require(resources["exclusive"] is True and resources["ranks"] == 32 and resources["threads"] == 1
            and resources["nodes"] == 1 and source == lock["source_sha"]
            and case["binary_sha256"] == lock["binary_sha256"]
            and set(lock["mesh_sha256"]) == {"lumen.msh", "wall.msh"},
            "timing allocation, source, binary or meshes differ")
    expected = {DECK: lock["yaml_sha256"], **lock["mesh_sha256"],
                "part32": lock["dependencies"]["partition_tree"]}
    digests = case["input_sha256"]
    require(all(isinstance(key, str) and key not in ("", ".", "..") and Path(key).name == key
                and "\\" not in key and ":" not in key for key in digests)
            and all(digests[k] == value for k, value in expected.items())
            and sha256(contained(inputs, "part32/manifest.yaml")) == lock["partition_sha256"]
            and all(input_digest(inputs / key) == value for key, value in digests.items())
            and spec_name(case).split("/")[0] in digests, "timing staged input mismatch")
    return path, spec


def check_output(lines, last, metrics, gate):
    step, elapsed, corrections = 1, 0., 0
    solves, worst = 0, 0.
    report, ranks, accepted = None, {}, False
    hosts = set()
    for line in lines:
        if line.startswith(("linear_iteration_limit_residual ", "linear_residual_unavailable ")):
            gate(False, f"step {step}: failed or unavailable linear return")
        if line.startswith("fsi_step="):
            kind, fields = "accepted", line.split()
        elif line.startswith(("linear_residual ", "solver_report ", "solver_rank_report ", "fsi_step_timing ")):
            kind, *fields = line.split()
        else:
            continue
        require(step <= last, "extra timing record")
        item = object_pairs([token.split("=", 1) for token in fields])
        if kind == "linear_residual":
            solves += 1
            require(report is None and int(item["solve"]) == solves, "misordered linear return")
            norm, rhs = float(item["norm"]), float(item["rhs_norm"])
            require(math.isfinite(norm) and math.isfinite(rhs) and min(norm, rhs) >= 0,
                    "invalid linear residual")
            limit = max(1e-12, 1e-8 * rhs)
            gate(norm <= limit, f"step {step} solve {solves}: linear residual exceeded tolerance")
            worst = max(worst, norm / limit)
        elif kind == "solver_report":
            require(report is None and not accepted and not ranks, "duplicate solver report")
            report = item
            require(int(item["ranks"]) == 32 and int(item["dofs"]) == 288326
                    and item["ksp"] == "fgmres", "wrong timing solver")
            gate(int(item["snes_reason"]) > 0 and int(item["ksp_reason"]) > 0,
                 f"step {step}: solver failed")
        elif kind == "solver_rank_report":
            rank = int(item["rank"])
            require(report is not None and not accepted and 0 <= rank < 32 and rank not in ranks
                    and int(item["owned"]) >= 0 and item["host"], "invalid rank evidence")
            ranks[rank] = int(item["owned"])
            hosts.add(item["host"])
        elif kind == "accepted":
            require(report is not None and not accepted and len(ranks) == 32 and len(hosts) == 1
                    and sum(ranks.values()) == 288326 and int(item["fsi_step"]) == step
                    and abs(float(item["time"]) - step*1e-4) <= 1e-14
                    and abs(float(item["accepted_dt"]) - 1e-4) <= 1e-17, "incomplete continuous step")
            n = int(item["snes_iterations"])
            require(0 < n == solves == int(report["linear_started"]) == int(report["linear_completed"])
                    and int(report["true_residual_checks"]) >= n, "unverified correction count")
            gate(all(math.isfinite(float(value)) for value in item.values())
                 and float(item["residual"]) >= 0 and float(item["endpoint_min_fluid_j"]) > 0
                 and float(item["endpoint_min_solid_j"]) > 0, f"step {step}: invalid endpoint")
            corrections += n
            solves = 0
            accepted = True
        else:
            require(accepted and int(item["step"]) == step, "misordered step timing")
            now, duration = float(item["elapsed"]), float(item["step_seconds"])
            parts = [float(item[k + "_seconds"]) for k in
                     ("before_attempt", "prepare", "nonlinear", "observe_commit", "checkpoint", "output_report")]
            require(math.isfinite(now) and now > elapsed and duration > 0 and all(x >= 0 for x in parts)
                    and math.isclose(now - elapsed, duration, rel_tol=1e-10, abs_tol=1e-12)
                    and math.isclose(sum(parts), duration, rel_tol=1e-10, abs_tol=1e-12),
                    "invalid phase accounting")
            step, elapsed, report, ranks, accepted = step + 1, now, None, {}, False
    require(step == last + 1, "incomplete timing window")
    metrics.update(steps_checked=last, corrections_checked=corrections, loop_seconds=elapsed,
                   max_reported_linear_ratio=worst)


def verify_timing(raw, assets, spec_path, spec, metrics, check, gate):
    launch = read(raw.file("launch.json"))
    case = launch["case"]
    # The staged root is identified by the fixed --spec path, including subdirectories.
    inputs = spec_path.resolve(strict=True).parents[len(Path(spec_name(case)).parts) - 1]
    path, actual = preflight(case, inputs, launch["source_sha"])
    check(path == spec_path.resolve(strict=True) and assets.root in (inputs, path.parent)
          and actual == spec and not launch.get("previous"),
          "timing spec or cold start differs")
    tokens = dict(inputs=str(inputs), binary=case["binary"], ranks="32", work=str(raw.root))
    check(launch["argv"] == [arg.format_map(tokens) for arg in case["command"]]
          and all(launch["env"][k] == "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")),
          "actual timing launch differs")
    rc = read(raw.file("run.exit"))
    gate(type(rc) is int and rc == 0, "timing solver failed")
    events = raw.file("petsc-events.txt").read_text(encoding="utf-8")
    check("Event Stage" in events and "KSPSolve" in events, "missing PETSc timing events")
    check_output(raw.file("solver.stdout").read_text(encoding="utf-8").splitlines(),
                 spec["identity"]["last_step"], metrics, gate)


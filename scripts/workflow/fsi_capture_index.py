"""Assemble accepted pipe windows before the ASYNC raw manifest is sealed."""
from pathlib import Path
import math
import re
import struct

from .common import write
from .fsi_evidence import contained, require, sha256


def generations(work, first, last, ranks, dt):
    directory = contained(work, "checkpoint", directory=True)
    result = {}
    for path in directory.glob("generation_*"):
        require(re.fullmatch(r"generation_[0-9]+", path.name), "invalid generation")
        prefix = "checkpoint/" + path.name
        stamp, size, number, clock, next_dt = contained(work, prefix + "/manifest").read_text().split()
        step = int(number)
        require(stamp == "EONSim_checkpoint_v3" and int(size) == ranks and step not in result
                and first <= step <= last and abs(float(clock) - step * dt) <= 1e-14
                and abs(float(next_dt) - dt) <= 1e-17, "ambiguous checkpoint clock or shards")
        result[step] = prefix
    stamp, current = contained(work, "checkpoint/current").read_text().split()
    require(set(result) == set(range(first, last + 1)) and stamp == "EONSim_checkpoint_v3"
            and result[last] == "checkpoint/" + current, "checkpoint pointer or step coverage")
    return result


def split_history(work, name, counts, rows):
    # PETSc monitor streams include the initial iterate of each accepted step.
    # Never silently use the first n records if a line search or retry added more.
    paths = {}
    with contained(work, name + ".petsc").open("rb") as stream:
        for step, count in counts.items():
            path = f"{name}.step-{step}.petsc"
            with (work / path).open("xb") as out:
                for _ in range(count + 1):
                    header = stream.read(8)
                    require(header == struct.pack(">ii", 1211214, rows), "invalid SNES record boundary")
                    data = stream.read(8 * rows)
                    require(len(data) == 8 * rows, "short SNES history")
                    out.write(header)
                    out.write(data)
            paths[step] = path
        require(not stream.read(1), "unexpected extra SNES record")
    return paths


def accepted(work, first, last, ranks, rows, dt):
    reports, counts = [], {}
    for line in contained(work, "solver.stdout").read_text(encoding="utf-8").splitlines():
        if line.startswith("solver_report "):
            reports.append(dict(token.split("=", 1) for token in line.split()[1:]))
        if line.startswith("fsi_step="):
            item = dict(token.split("=", 1) for token in line.split())
            step, count = int(item["fsi_step"]), int(item["snes_iterations"])
            require(len(reports) == 1 and step not in counts, "unmatched solver report")
            report = reports.pop()
            require(int(report["ranks"]) == ranks and int(report["dofs"]) == rows and count > 0
                    and count == int(report["linear_started"]) == int(report["linear_completed"])
                    and abs(float(item["time"]) - step * dt) <= 1e-14
                    and abs(float(item["accepted_dt"]) - dt) <= 1e-17,
                    "wrong step clock, row count or correction coverage")
            counts[step] = count
    require(not reports and list(counts) == list(range(first, last + 1)), "incomplete accepted steps")
    return counts


def publish(work: Path, scope, ranks, rows=288326, dt=1e-4):
    from .fsi_weak_bundle import build_bundle

    work = work.resolve(strict=True)
    first, last = scope["first"], scope["last"]
    require(not (work / "audit-index.json").exists() and 1 <= first <= last <= 80
            and ranks > 1 and rows > 0 and math.isfinite(dt) and dt > 0, "invalid pipe audit scope")
    counts = accepted(work, first, last, ranks, rows, dt)
    checkpoints = generations(work, first, last, ranks, dt)
    updates = split_history(work, "snes-update", counts, rows)
    states = split_history(work, "snes-state", counts, rows)
    residuals = split_history(work, "snes-residual", counts, rows)
    stem = "pipe" if first == 1 else f"pipe_restart{first-1}"
    index = {}
    expected = set()
    for step, count in counts.items():
        prefix = f"correction.step-{step}.attempt-1"
        bundle = f"{prefix}.npz"
        meta = build_bundle(work, "correction", step, ranks, dt, work / bundle)
        require(int(meta["free_rows"]) == rows, "incorrect weak-form row count")
        captures = [f"{prefix}.solve-{i}.petsc" for i in range(1, count + 1)]
        expected.update(captures)
        checkpoint = checkpoints[step]
        power = f"{stem}_power_step{step}"
        files = [f"{prefix}.rank-{rank}.{kind}.csv" for rank in range(ranks)
                 for kind in ("nodes", "cells", "faces", "meta")]
        files += [f"{checkpoint}/state_rank{rank}.h5" for rank in range(ranks)]
        files += [f"{power}_rank{rank}_{kind}.csv" for rank in range(ranks) for kind in ("terms", "sums")]
        lumen, wall = f"{stem}_step{step}.pvtu", f"{stem}_step{step}_solid.pvtu"
        files += [lumen, wall, checkpoint + "/manifest", states[step], residuals[step], updates[step], bundle, *captures]
        index[str(step)] = dict(lumen=lumen, wall=wall, power_prefix=power, checkpoint=checkpoint,
            snes_state=states[step], snes_residual=residuals[step], snes_update=updates[step],
            corrections=[dict(capture=name, bundle=bundle) for name in captures],
            files={name: sha256(contained(work, name)) for name in files})
    require({p.name for p in work.glob("correction.step-*.solve-*.petsc")} == expected,
            "unaccounted correction or retry")
    write(work / "audit-index.json", index)

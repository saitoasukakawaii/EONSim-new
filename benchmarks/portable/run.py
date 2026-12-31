"""Paired, accuracy-gated EONSim trials. No mesh IDs or machine presets."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import statistics
import subprocess
import tempfile
import time
import xml.etree.ElementTree as ET


THREADS = {"assembly", "write", "spmv", "halo", "icc", "arnoldi"}
# Only algorithmic switches are permitted here. Accuracy and physical inputs
# must remain identical between candidates.
SWITCHES = {
    "outer": "-eon_outer", "packed": "-eon_outer_spmv",
    "ritz": "-eon_p0_ritz", "progress": "-eon_p0_progress",
    "history": "-nonlinear_krylov_predict", "batched": "-nonlinear_krylov_batched",
    "spmm": "-nonlinear_krylov_spmm", "gram": "-nonlinear_krylov_gram",
    "early": "-eon_p0_ew", "condense": "-pc_trip_condense",
}
INTEGERS = {"depth": "-nonlinear_krylov_history", "feedback_rank": "-pc_trip_rank",
            "feedback_policy": "-pc_trip_history"}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def load(path):
    def unique(items):
        obj = dict(items)
        check(len(obj) == len(items), f"duplicate JSON key in {path}")
        return obj
    return json.loads(path.read_text(encoding="utf8"), object_pairs_hook=unique)


def keys(obj, allowed):
    check(isinstance(obj, dict) and set(obj) <= set(allowed), f"unexpected configuration {obj}")


def resolve(model, flags, profile):
    """Return effective PETSc options and explicit reasons for skipped kernels."""
    keys(profile, {"threads", "features"})
    threads = profile.get("threads", {})
    features = profile.get("features", {})
    keys(threads, THREADS)
    keys(features, SWITCHES.keys() | INTEGERS.keys())
    options, skipped = {}, []
    flexible = flags.get("-ksp_type") == "fgmres" and flags.get("-nonlinear_true_residual") is True
    assembled = not any(flags.get(k) for k in ("-snes_mf", "-snes_mf_operator", "-fsi_matrix_free",
                                               "-ksp_diagonal_scale", "-ksp_guess_type", "-snes_ksp_ew"))
    verified = (flexible and assembled and model in {"fluid", "solid", "fsi"}
                and flags.get("-ksp_pc_side", "right") == "right"
                and not flags.get("-nonlinear_krylov_deflation")
                and not flags.get("-nonlinear_krylov_recycle"))
    outer = verified and features.get("outer", False)
    packed = outer and features.get("packed", False)
    history = verified and features.get("history", False)
    trip = (model == "fsi" and flags.get("-pc_trace_compact") is True
            and flags.get("-pc_recipe") == "physics" and not flags.get("-fsi_matnest")
            and flags.get("-pc_plan_schur_approx") == "nodal_trace")
    rank = features.get("feedback_rank", 0)
    for k, v in features.items():
        if k in SWITCHES:
            check(type(v) is bool, f"{k} requires a boolean")
        else:
            check(type(v) is int, f"{k} requires an integer")
    check(rank in (0, 2, 4) and 0 <= features.get("feedback_policy", 0) <= 15
          and 1 <= features.get("depth", 1) <= 6, "invalid rank, policy or history depth")
    for k, v in threads.items():
        check(type(v) is int and 1 <= v <= 256, f"invalid {k} workers")
        supported = {"assembly": model in {"fsi", "fluid"}, "write": model == "fsi",
                     "icc": model == "fsi" and any("icc" in str(v) for v in flags.values()), "spmv": packed, "halo": packed, "arnoldi": outer}[k]
        if supported:
            options["-eon_threads_" + k] = v
        else:
            skipped.append(f"{k} threads unavailable for {model} or selected solver")
    for k, v in features.items():
        if not v:
            continue
        supported = {
            "outer": verified, "packed": outer, "ritz": outer, "progress": packed,
            "early": verified and flags.get("-nonlinear_forcing_guard"),
            "history": verified, "depth": history, "batched": history,
            "spmm": history and features.get("batched"), "gram": history and features.get("batched"),
            "feedback_rank": trip, "condense": trip and rank,
            "feedback_policy": trip and rank and features.get("condense"),
        }[k]
        if supported:
            options[(SWITCHES | INTEGERS)[k]] = v
        else:
            skipped.append(f"{k} requires compatible operator, solver and parent options")
    check(not options.keys() & flags.keys(), "duplicate case and performance option")
    if profile and not options and not skipped:
        skipped.append("no enabled kernels")
    return options, skipped


def arrays(folder):
    """Read every piece, including solid and boundary data. Never truncate mismatched fields."""
    for path in sorted(folder.glob("*.vtu")):
        piece = ET.parse(path).find("./UnstructuredGrid/Piece")
        check(piece is not None, f"missing piece in {path}")
        yield (path.name, "shape"), tuple(sorted(piece.attrib.items())), True
        for section in piece:
            for i, array in enumerate(section.findall("DataArray")):
                check(array.get("format") == "ascii", "portable regression requires ASCII VTU")
                integer = "Int" in array.get("type", "")
                data = tuple(map(int if integer else float, (array.text or "").split()))
                yield (path.name, section.tag, i, tuple(sorted(array.attrib.items()))), data, integer


def validate(reference, current, gates):
    from itertools import zip_longest
    count = 0
    worst = 0.
    for a, b in zip_longest(arrays(reference), arrays(current)):
        check(a and b and a[0] == b[0] and len(a[1]) == len(b[1]), "field, layout or file mismatch")
        if a[2]:
            check(a[1] == b[1], f"mesh topology changed at {a[0]}")
            continue
        if not a[1]:
            continue
        check(all(map(math.isfinite, a[1])) and all(map(math.isfinite, b[1])), "nonfinite field")
        count += int(a[0][1] == "PointData")
        error = math.sqrt(math.fsum((x-y)**2 for x, y in zip(a[1], b[1])))
        scale = math.sqrt(math.fsum(x*x for x in a[1]))
        limit = max(gates["absolute_l2"], gates["relative_l2"] * scale)
        check(math.isfinite(error) and math.isfinite(scale) and error <= limit,
              f"field {a[0]} L2 error {error} exceeds {limit}")
        worst = max(worst, error / limit)
    check(count, "no nonempty floating-point point fields")
    return worst


def history(log):
    result = {}
    for line in log.splitlines():
        if not re.match(r"^(fluid|solid|fsi)_step=", line):
            continue
        row = dict(item.split("=", 1) for item in line.split() if "=" in item)
        step = next(iter(row))
        key = (step, row[step])
        check(key not in result, "duplicate accepted step")
        result[key] = {k: float(v) for k, v in row.items()
                       if k not in (step, "snes_iterations", "residual", "ksp_iterations")}
        check("time" in result[key] and all(map(math.isfinite, result[key].values())), "invalid time history")
        if "residual" in row:
            check(math.isfinite(float(row["residual"])), "nonfinite residual")
    return result


def compare_history(a, b, gates):
    check(a.keys() == b.keys(), "different accepted steps")
    for step in a:
        check(a[step].keys() == b[step].keys(), "different history quantities")
        for k, x in a[step].items():
            y = b[step][k]
            check(math.isclose(x, y, rel_tol=gates["relative_l2"], abs_tol=gates["absolute_l2"]),
                  f"history mismatch {step} {k}: {x} vs {y}")


def select(times, baseline, margin, disqualified):
    ref = times[baseline]
    eligible = [baseline]
    scores = {}
    check(all(math.isfinite(t) and t > 0 for t in ref), "invalid reference timing")
    for name, samples in times.items():
        check(len(samples) == len(ref) and all(math.isfinite(t) and t > 0 for t in samples), "bad timing")
        ratios = [t / b for t, b in zip(samples, ref)]
        ratio = statistics.median(ratios)
        scores[name] = {"median_s": statistics.median(samples), "paired_ratio": ratio,
                        "wins": sum(r < 1 for r in ratios), "seconds": samples}
        if (name not in disqualified and ratio < 1 - margin
                and scores[name]["wins"] * 2 > len(samples)):
            eligible.append(name)
    return min(eligible, key=lambda k: scores[k]["paired_ratio"]), scores


def verify_linear(log, flags):
    """Replay reported original-equation norms independently from KSP reasons."""
    if not flags.get("-nonlinear_true_residual"):
        return None
    rtol, atol = float(flags["-ksp_rtol"]), float(flags["-ksp_atol"])
    check(0 < rtol < 1 and 0 < atol < math.inf, "invalid reference tolerances")
    last = {}
    iterations = 0
    for line in log.splitlines():
        if not line.startswith("linear_residual "):
            continue
        d = dict(t.split("=", 1) for t in line.split() if "=" in t)
        rhs, norm = float(d["rhs_norm"]), float(d["norm"])
        eta = float(d["requested_rtol"])
        check(0 <= rhs < math.inf and 0 < eta < 1 and float(d["requested_atol"]) == atol
              and int(d["ksp_reason"]) > 0 and 0 <= norm <= max(atol, eta * rhs),
              "invalid original residual or convergence reason")
        check(eta <= rtol or flags.get("-nonlinear_inexact_newton") is True,
              "unrequested inexact correction")
        last[d["step"]] = (eta, norm, max(atol, rtol * rhs))
        iterations += int(d["ksp_iterations"])
    check(last and "linear_residual_unavailable" not in log, "missing true residual evidence")
    check(all(eta <= rtol and norm <= limit for eta, norm, limit in last.values()),
          "terminal linear gate failed")
    return iterations


def inactive(log, opts):
    """A requested algorithm with no useful work cannot win on timing noise."""
    checks = {
        "-nonlinear_krylov_predict": r"^linear_residual .* nonzero_guess=1\b",
        "-eon_p0_ritz": r"^strict_ritz .* accepted=1\b",
        "-pc_trip_rank": r"^trip_apply ",
        "-pc_trip_condense": r"^trip_condense ",
        "-eon_p0_ew": r"^linear_residual .* tightening=adaptive_strict\b",
    }
    return [k for k, pattern in checks.items() if opts.get(k) and not re.search(pattern, log, re.M)]


def run(exe, case, model, flags, team, folder, ranks, timeout, external):
    folder.mkdir()
    cmd = [str(exe), "-case", str(case), "-output", str(folder / "result.vtu"),
           "-skip_petscrc", "-log_format", "kv"]
    if not external:
        cmd.append("-eon_cost_report")
    cmd.append("-options_left")
    if flags.get("-nonlinear_true_residual"):
        cmd.extend(["-linear_report", "-nonlinear_correction_report"])
    if ranks > 1:
        cmd = ["mpiexec", "-n", str(ranks)] + cmd + ["-partition", str(folder.parent / "partition")]
    for k, v in flags.items():
        check(re.fullmatch(r"-[a-zA-Z]\w*", k) and isinstance(v, (str, int, float))
              and k not in {"-output", "-case", "-mesh", "-partition", "-parts", "-prepare", "-log_format", "-eon_cost_report"}, f"invalid case option {k}")
        cmd.extend([k, str(v).lower() if type(v) is bool else str(v)])
    env = dict(os.environ, OMP_NUM_THREADS=str(team), OMP_DYNAMIC="FALSE",
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    start = time.perf_counter()
    proc = subprocess.run(cmd, cwd=folder, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          env=env, timeout=timeout, check=False)
    elapsed = time.perf_counter() - start
    log = proc.stdout
    costs = re.findall(r"^run_cost wall_s=(\S+)", log, re.M)
    if external:
        costs = [elapsed]
    check(proc.returncode == 0 and "status=success" in log and len(costs) == 1,
          f"solver failed for {case}\n{log[-1200:]}")
    samples = history(log)
    if model in {"fluid", "solid", "fsi"}:
        check(samples, f"missing {model} time history")
    fallback = [s for s in log.splitlines() if s.startswith("optimization_fallback ")]
    for line in log.splitlines():
        if line.startswith("Option left:") and "source: code" not in line:
            fallback.append("unused option " + line)
    return float(costs[0]), samples, fallback, verify_linear(log, flags), inactive(log, flags)


def study(exe, suite_file, performance, gates, reference_exe=None):
    keys(gates, {"relative_l2", "absolute_l2", "max_slowdown"})
    check(all(type(gates[k]) in (float, int) and math.isfinite(gates[k]) and gates[k] > 0
              for k in ("relative_l2", "absolute_l2", "max_slowdown")), "invalid limits")
    suite = load(suite_file)
    keys(performance, {"baseline", "profiles", "repeats", "min_saving", "ranks", "timeout_s"})
    base, profiles = performance["baseline"], performance["profiles"]
    repeats, ranks = performance["repeats"], performance["ranks"]
    check(type(repeats) is int and repeats >= 3 and type(ranks) is int and ranks >= 1
          and 0 <= performance["min_saving"] < 1 and base in profiles and profiles[base] == {},
          "invalid trial policy or nonempty baseline")
    check(suite and all(re.fullmatch(r"\w+", n) for n in profiles), "missing cases or invalid profile names")
    output = {}
    for name, spec in suite.items():
        keys(spec, {"case", "model", "options"})
        case = (suite_file.parent / spec["case"]).resolve(strict=True)
        model = spec["model"]
        flags = spec.get("options", {})
        text = case.read_text(encoding="utf8")
        check(re.fullmatch(r"\w+", model) and
              (model in json.loads(text) if text.lstrip().startswith("{") else re.search("^"+model+r"\s*:", text, re.M)),
              f"case model mismatch for {name}")
        plan = {k: resolve(model, flags, v) for k, v in profiles.items()}
        times = {k: [] for k in profiles}
        iterations = {k: [] for k in profiles}
        unused = {k: set() for k in profiles}
        reasons = {k: list(v[1]) for k, v in plan.items()}
        errors = {k: 0. for k in profiles}
        with tempfile.TemporaryDirectory(prefix="eonsim-regression-") as tmp:
            root = Path(tmp).resolve()
            if ranks > 1:
                # Build one fixed partition for all profiles and the reference
                # binary. Never charge preprocessing to the solver or compare
                # different ownership/ghost orderings as if they were identical.
                prep = subprocess.run([str(exe), "-skip_petscrc", "-case", str(case), "-prepare",
                                       str(root / "partition"), "-parts", str(ranks)], cwd=root,
                                      text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                      check=False, timeout=performance["timeout_s"])
                check(prep.returncode == 0, f"partition failed for {name}: {prep.stdout[-1000:]}")
            for rep in range(repeats):
                order = list(profiles)
                if rep % 2:
                    order.reverse()
                elif rep:
                    shift = (rep // 2) % len(order)
                    order = order[shift:] + order[:shift]
                observed = {}
                for k in order:
                    opts = plan[k][0]
                    team = max([1]+[v for key, v in opts.items() if key.startswith("-eon_threads_")])
                    folder = root / f"{rep}-{k}"
                    binary = reference_exe if reference_exe and k == base else exe
                    cost, trace, fallback, its, idle = run(
                        binary, case, model, flags | opts, team, folder, ranks,
                        performance["timeout_s"], bool(reference_exe))
                    unused[k].update(key for key in idle if key in opts)
                    iterations[k].append(its)
                    times[k].append(cost)
                    reasons[k].extend(fallback)
                    observed[k] = folder, trace
                ref, expected = observed[base]
                for k, (folder, trace) in observed.items():
                    compare_history(expected, trace, gates)
                    errors[k] = max(errors[k], validate(ref, folder, gates))
        check(not reasons[base], f"unexpected baseline fallback {reasons[base]}")
        excluded = {k for k in reasons if reasons[k]}
        disqualified = excluded | {k for k in unused if unused[k]}
        winner, scores = select(times, base, performance["min_saving"], disqualified)
        for k in scores:
            scores[k].update(max_error_fraction=errors[k], fallback=sorted(set(reasons[k])),
                             krylov_iterations=iterations[k], inactive=sorted(unused[k]))
        regressions = [k for k in scores if k not in excluded
                       and scores[k]["paired_ratio"] > 1 + gates["max_slowdown"]]
        output[name] = dict(metric="process_s" if reference_exe else "run_cost_s", selected=winner, options=plan[winner][0], scores=scores, regressions=regressions)
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("exe", "cases", "performance", "acceptance"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--reference-exe", type=Path)
    parser.add_argument("--emit", type=Path, help="new directory for selected PETSc options")
    args = parser.parse_args()
    report = study(args.exe.resolve(), args.cases, load(args.performance), load(args.acceptance),
                   args.reference_exe.resolve() if args.reference_exe else None)
    print(json.dumps(report, indent=2, allow_nan=False))
    if any(case["regressions"] for case in report.values()):
        raise SystemExit(1)
    if args.emit:
        check(all(re.fullmatch(r"[a-zA-Z0-9_-]+", name) for name in report), "invalid case name")
        args.emit.mkdir()
        for name, result in report.items():
            path = args.emit / (name + ".opts")
            path.write_text("".join(f"{k} {str(v).lower()}\n" for k, v in result["options"].items()),
                            encoding="utf8")

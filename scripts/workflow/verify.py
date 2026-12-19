"""Independent CSV screening and explicit external verifier contract.

FSI checks apply only to a contiguous fixed-step history. They recompute balance
identities from scalar operands, not the underlying finite element residuals.
"""

import csv
import hashlib
import json
import math
from pathlib import Path, PureWindowsPath
import string
import subprocess
import sys
import tempfile


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _number(x):
    return type(x) in (int, float) and abs(x) <= sys.float_info.max


def _positive_int(x):
    return type(x) is int and x > 0


def validate(spec: dict) -> None:
    """Reject ambiguous, empty or unrecognised gates at planning time."""
    _require(isinstance(spec, dict), "verify must be an object")
    kind = spec.get("kind")
    if kind == "external":
        cmd = spec.get("command")
        _require(set(spec) <= {"kind", "command", "timeout_s", "scope"}
                 and _positive_int(spec.get("timeout_s", 600)), "invalid external verifier options")
        _require(isinstance(cmd, list) and cmd and all(isinstance(x, str) and x and "\0" not in x
                                                       for x in cmd)
                 and "{verdict}" in cmd, "external verifier needs argv and a {verdict} argument")
        if "scope" in spec:
            scope = spec["scope"]
            _require(isinstance(scope, dict) and set(scope) == {"case", "first", "last", "profile"}
                     and scope["profile"] in ("pipe", "pipe_timing") and isinstance(scope["case"], str) and scope["case"]
                     and _positive_int(scope["first"]) and _positive_int(scope["last"])
                     and scope["first"] <= scope["last"], "invalid pipe scope")
            if scope["profile"] == "pipe_timing":
                _require(scope["first"] == 1 and scope["last"] in (4, 20, 80)
                         and cmd[4:6] == ["--profile", "pipe_timing"], "invalid continuous pipe window")
                cmd = cmd[:4] + cmd[6:]
            _require(cmd[:4] == ["{python}", "{root}/scripts/workflow/fsi_external.py",
                                "{work}", "{verdict}"] and len(cmd) in (8, 10)
                     and cmd[4:7] == ["--repo", "{root}", "--spec"]
                     and cmd[7].startswith("{inputs}/") and ".." not in Path(cmd[7]).parts
                     and Path(cmd[7]).as_posix() == cmd[7] and "\\" not in cmd[7]
                     and "{" not in cmd[7][9:] and "}" not in cmd[7][9:]
                     and cmd[8:] in ([], ["--assets", "{inputs}"]),
                     "official release requires the pinned pipe verifier")
        tokens = {"root", "work", "python", "inputs", "binary", "ranks", "threads",
                  "checkpoint", "verdict"}
        fields = set()
        for arg in cmd:
            for _, name, fmt, conversion in string.Formatter().parse(arg):
                if name is not None:
                    _require(name in tokens and not fmt and not conversion,
                             f"invalid verifier placeholder: {name!r}")
                    fields.add(name)
        _require("work" in fields, "external verifier needs this attempt's {work} path")
        return

    path = spec.get("path")
    _require(isinstance(path, str) and "\0" not in path and Path(path).parts
             and not PureWindowsPath(path).anchor and ".." not in PureWindowsPath(path).parts,
             "expected a relative verification path under raw/")
    if kind == "csv":
        limits = spec.get("max_abs")
        _require(set(spec) == {"kind", "path", "rows", "max_abs"} and _positive_int(spec["rows"])
                 and isinstance(limits, dict) and limits and all(
                     isinstance(k, str) and k and _number(v) and v >= 0 for k, v in limits.items()),
                 "csv verification requires rows and non-negative max_abs limits")
    elif kind == "fsi":
        fields = {"kind", "path", "first_step", "last_step", "start_time", "dt",
                  "max_residual", "max_power"}
        _require(fields <= set(spec) <= fields | {"max_mass"}
                 and _positive_int(spec["first_step"]) and _positive_int(spec["last_step"])
                 and spec["last_step"] >= spec["first_step"]
                 and all(_number(spec[field]) and spec[field] >= 0 for field in
                         ("start_time", "dt", "max_residual", "max_power"))
                 and spec["dt"] > 0 and _number(spec.get("max_mass", 0))
                 and spec.get("max_mass", 0) >= 0, "invalid fixed-step FSI verification")
    else:
        raise ValueError("expected csv, fsi or external verification")


class _Failure(Exception):
    """A numerical gate failed on readable evidence."""


def _gate(ok, message):
    if not ok:
        raise _Failure(message)


def _fsi_row(spec, row, index, metrics):
    step = spec["first_step"] + index - 1
    expected = spec["start_time"] + index * spec["dt"]
    # TimeStepper clips the final increment to end-time. Subtraction rounds
    # on the scale of the endpoint clock, not that of the smaller increment.
    clock_error = min(64 * math.ulp(expected), spec["dt"] * 1e-8)
    _gate(row["step"] == step and math.isfinite(expected) and row["accepted_dt"] > 0
          and abs(row["accepted_dt"] - spec["dt"]) <= clock_error
          and abs(row["time"] - expected) <= clock_error,
          f"inconsistent step or time at step {step}")
    minimum = min(row[f"{phase}_min_{domain}_j"] for phase in ("stage", "endpoint")
                  for domain in ("fluid", "solid"))
    metrics["min_j"] = min(metrics.get("min_j", minimum), minimum)
    _gate(minimum > 0, f"nonpositive Jacobian at step {step}")
    # src/physics/fsi.cpp writes these operands and differences at 17 digits.
    power = row["evaluation_body_power"] - row["evaluation_interface_power"]
    _gate(power == row["evaluation_power_balance"], f"inconsistent power at step {step}")
    values = {"max_power": abs(power), "max_residual": row["residual"]}
    if "max_mass" in spec:
        mass = row["stage_inlet_flow"] - row["stage_outlet_flow"] - row["stage_wall_flux"]
        _gate(mass == row["stage_mass_residual"], f"inconsistent stage mass at step {step}")
        values["max_mass"] = abs(mass)
    for name, value in values.items():
        metrics[name] = max(value, metrics.get(name, 0))
        _gate(0 <= value <= spec[name], f"{name} outside bounds at step {step}")


def _csv(spec, work, metrics):
    path = work / spec["path"]
    _require(path.resolve(strict=True) == path.absolute() and path.is_file(), "invalid CSV path")
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        fields = next(reader, [])
        _require(fields and all(fields) and len(set(fields)) == len(fields), "invalid CSV header")
        expected = (spec["rows"] if spec["kind"] == "csv"
                    else spec["last_step"] - spec["first_step"] + 1)
        count = 0
        for count, cells in enumerate(reader, 1):
            _require(len(cells) == len(fields), f"malformed CSV row {count}")
            row = dict(zip(fields, map(float, cells)))
            _gate(all(map(math.isfinite, row.values())), f"nonfinite value in row {count}")
            if spec["kind"] == "fsi":
                _fsi_row(spec, row, count, metrics)
            else:
                for key, limit in spec["max_abs"].items():
                    value = abs(row[key])
                    name = "max_abs." + key
                    metrics[name] = max(value, metrics.get(name, 0))
                    _gate(value <= limit, f"{key} outside bounds at row {count}")
        metrics["rows"] = count
        _require(expected == count, f"expected {expected} rows, found {count}")
    return {"status": "PASS", "reason": f"{spec['kind']} history checks passed", "metrics": metrics}


def _object(pairs):
    obj = dict(pairs)
    _require(len(obj) == len(pairs), "duplicate JSON keys")
    return obj


def _external(spec, work, substitutions):
    audit = Path(tempfile.mkdtemp(dir=work.parent, prefix="audit-")).resolve()
    verdict = audit / "verdict.json"
    values = {**substitutions, "work": str(work.resolve(strict=True)), "verdict": str(verdict)}
    command = [arg.format_map(values) for arg in spec["command"]]
    with (audit / "stdout").open("xb") as out, (audit / "stderr").open("xb") as err:
        result = subprocess.run(command, cwd=audit, stdin=subprocess.DEVNULL, stdout=out,
                                stderr=err, timeout=spec.get("timeout_s", 600), check=False)
    _require(verdict.is_file() and verdict.resolve(strict=True) == verdict
             and verdict.stat().st_nlink == 1 and verdict.stat().st_size <= 1048576,
             "expected fresh verifier receipt of at most 1 MiB")
    payload = verdict.read_bytes()
    data = json.loads(payload.decode("utf-8"), object_pairs_hook=_object)
    _require(isinstance(data, dict), "invalid verifier receipt")
    status, reason, metrics = data.get("status"), data.get("reason", ""), data.get("metrics", {})
    _require(status == {0: "PASS", 1: "FAIL", 2: "BLOCKED"}.get(result.returncode)
             and isinstance(status, str), f"verdict disagrees with exit {result.returncode}")
    _require(isinstance(reason, str) and isinstance(metrics, dict)
             and all(_number(x) for x in metrics.values()), "invalid verifier metrics/reason")
    # Reject unpaired JSON surrogates before the parent writes a UTF-8 receipt.
    json.dumps(data, ensure_ascii=False, allow_nan=False).encode("utf-8")
    result = {"status": status, "reason": reason, "metrics": metrics}
    # Bind every external decision, including unscoped checks and failures.
    result["audit"] = dict(verdict_sha256=hashlib.sha256(payload).hexdigest(),
                           verdict=verdict.relative_to(work.parent.resolve()).as_posix())
    if "scope" in spec and status == "PASS":
        expected = spec["scope"]
        manifest = hashlib.sha256((work.parent / "manifest.json").read_bytes()).hexdigest()
        _require(data.get("profile") == expected["profile"] and data.get("scope") == expected
                 and data.get("manifest_sha256") == manifest
                 and metrics.get("steps_checked") == expected["last"] - expected["first"] + 1,
                 "verdict does not cover the required pipe window and sealed originals")
        result["audit"].update(scope=expected, manifest_sha256=manifest)
    return result


def verify(spec: dict, work: Path, substitutions: dict[str, str]) -> dict:
    """Fail closed. The caller checks sealed raw bytes again before gate release."""
    metrics = {}
    try:
        validate(spec)
        if spec["kind"] == "external":
            return _external(spec, work, substitutions)
        return _csv(spec, work, metrics)
    except _Failure as error:
        return {"status": "FAIL", "reason": str(error), "metrics": metrics}
    except (ValueError, OSError, KeyError, csv.Error, subprocess.SubprocessError,
            OverflowError, RuntimeError, TypeError) as error:
        return {"status": "BLOCKED", "reason": str(error), "metrics": metrics}

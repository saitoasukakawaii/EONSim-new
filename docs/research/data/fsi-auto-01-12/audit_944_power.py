"""Offline receipt check for site 944, official pipe_3D, cold step 1, A minus R."""

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import stat


SOURCE = "6b85831b904e8a6e479b6881acc47599eb4bce28"
BINARY = "6df1409e48802f20d83b53ffb042f866c6c5cfdc25c484147a886a14a89be041"
PLAN = "8c5e519020b57de9a76dc3e1b88a83b9057680f06d62cacb5bbd7d422054f10d"
VISITS = "52ca609ebcd7de652c7fc8c2f66d0940524ccf39cb707d49b45ac28c0d64c755"
READER = "599d33c131149d67cfda660ee55c572b7d293d4dd1ac328170a0708217b10e83"
INPUTS = {
    "case.yaml": "ea4b3625b427c1f6c47c1721cbf89e68d524b9e34a55758495f3451fe485b728",
    "decisions.json": "22377f8c1b5b5d04e4e652c9031fe0883a93239c29ffac9bc1e758ec781aa2ef",
    "lumen.msh": "e38befa2d4016443d02191d56a91471c6ce249c24d477a324cad2a5171e78c7a",
    "main-source-blobs.txt": "ef364a78a2b50bce2424157dbc52ce9f04363535ca5fd8bb013beb6cfc98c64b",
    "part32": "b4d99e26395687ef5c07ff99d93758fa341043c68425c1c756576fb26c4f3ccd",
    "release-runtime.txt": "0c94529616c3f5692d44fed2349d680a4a4613e55f7fc3e409dc2c006fb844a4",
    "wall.msh": "cd56f7f26ace3fc7d95a0f056cc942a3e457a90ec3d95ec831ad91de17bb22a6",
}
INDEX = {"R": "0", "A": "1"}
NATIVE_JOB = {"R": "945", "A": "944"}
CLOCK = {"step": 1, "time": 1e-4, "accepted_dt": 1e-4, "evaluation_time": (2 / 3) * 1e-4}
SCOPE = "site 944; archived independent verdicts and pipe.csv; official pipe_3D cold step 1; A-R"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def pairs(items):
    obj = dict(items)
    require(len(obj) == len(items), "duplicate JSON member")
    return obj


def json_object(data):
    obj = json.loads(data.decode("utf-8"), object_pairs_hook=pairs)
    require(isinstance(obj, dict), "expected JSON object")
    return obj


def read(root, path):
    path = root / path
    require(path.resolve(strict=True) == path and path.is_relative_to(root), f"nonlocal path: {path}")
    info = path.lstat()
    require(stat.S_ISREG(info.st_mode) and info.st_nlink == 1, f"not a standalone file: {path}")
    return path.read_bytes()


def number(value):
    return type(value) in (int, float) and math.isfinite(value)


def history(data):
    reader = csv.reader(io.StringIO(data.decode("ascii"), newline=""), strict=True)
    columns = next(reader, [])
    require(columns and all(columns) and len(columns) == len(set(columns)), "invalid pipe.csv header")
    row = next(reader, [])
    require(len(row) == len(columns) and next(reader, None) is None, "expected one pipe.csv row")
    values = {key: float(value) for key, value in zip(columns, row)}
    require(all(map(math.isfinite, values.values())), "nonfinite pipe.csv value")
    return values


def locate(root, arm):
    case = f"power-{arm.lower()}-01"
    attempts = sorted(root.glob(f"**/cases/{case}/1"))
    require(len(attempts) == 1, f"{arm}: expected one cases/{case}/1; use --{arm.lower()} for a flat export")
    attempt, = attempts
    verdicts = sorted(attempt.glob("audit-*/verdict.json"))
    require(len(verdicts) == 1, f"{arm}: expected one independent verdict.json")
    return verdicts[0], attempt / "raw" / "pipe.csv", attempt / "manifest.json"


def arm_receipt(root, arm, paths):
    verdict_path, csv_path, manifest_path = (root / p for p in paths)
    verdict_data, csv_data = read(root, verdict_path), read(root, csv_path)
    verdict = json_object(verdict_data)
    expected = dict(arm=arm, case=f"power-{arm.lower()}-01", source_sha=SOURCE, binary_sha256=BINARY,
                    input_sha256=INPUTS, visits_sha256=VISITS, reader_sha256=READER,
                    profile="signed_power_capture")
    for key, value in expected.items():
        require(verdict.get(key) == value, f"{arm}: wrong verdict {key}")
    require(verdict.get("full_qualification") is False and verdict.get("status") == "PASS",
            f"{arm}: independent signed-power verdict is absent, out of scope or not PASS")
    native_id = verdict["job_id"]
    require(native_id == NATIVE_JOB[arm], f"{arm}: wrong native Slurm job ID")

    manifest_data = read(root, manifest_path)
    manifest = json_object(manifest_data)
    require(type(manifest["schema"]) is int and manifest["schema"] == 1
            and sha(manifest_data) == verdict["manifest_sha256"], f"{arm}: verdict/manifest digest mismatch")
    require(manifest["files"]["pipe.csv"] == {"bytes": len(csv_data), "sha256": sha(csv_data)},
            f"{arm}: pipe.csv differs from sealed entry")
    metrics = verdict["metrics"]
    row = history(csv_data)
    require(all(number(x) for x in metrics.values()), f"{arm}: nonfinite/non-numeric verdict metric")
    require(all(row[k] == metrics[k] == v for k, v in CLOCK.items())
            and row["applied_pressure"] == 50000 and row["time_order"] == 2
            and row["snes_iterations"] > 0 and row["snes_iterations"].is_integer()
            and metrics["ranks"] == 32, f"{arm}: wrong cold-step clock or layout")
    for side, column in (("fluid", "evaluation_interface_power"), ("solid", "evaluation_body_power")):
        require(metrics[f"{side}_count"] == 487962 and metrics[f"{side}_abs_sum"] > 0
                and metrics[f"{side}_mpi"] == row[column], f"{arm}: verdict/CSV {side} operand mismatch")
    fluid, solid = row["evaluation_interface_power"], row["evaluation_body_power"]
    net = solid - fluid
    require(math.isfinite(net) and net == metrics["net"] == row["evaluation_power_balance"],
            f"{arm}: rounded solid-minus-fluid mismatch")

    # If the canonical export includes launch.json, bind the native ID to the array element.
    launch_path = csv_path.with_name("launch.json")
    launch_checked = False
    if csv_path.parent.name == "raw" and launch_path.exists():
        launch_data = read(root, launch_path)
        require(manifest["files"]["launch.json"] == {"bytes": len(launch_data), "sha256": sha(launch_data)},
                f"{arm}: launch.json differs from sealed entry")
        launch = json_object(launch_data)
        job, case = launch["env"], launch["case"]
        require(launch["source_sha"] == SOURCE and case["id"] == expected["case"]
                and case["binary_sha256"] == BINARY and case["input_sha256"] == INPUTS
                and job["SLURM_ARRAY_JOB_ID"] == "944" and job["SLURM_ARRAY_TASK_ID"] == INDEX[arm]
                and job["SLURM_JOB_ID"] == native_id, f"{arm}: launch/array identity mismatch")
        launch_checked = True

    worker_path = manifest_path.with_name("result.json")
    worker_checked = False
    if csv_path.parent == manifest_path.parent / "raw" and worker_path.exists():
        worker = json_object(read(root, worker_path))
        require(worker["id"] == expected["case"] and worker["job_id"] == f"944_{INDEX[arm]}"
                and type(worker["attempt"]) is int and worker["attempt"] == 1
                and worker["source_sha"] == SOURCE and worker["manifest_sha256"] == sha(manifest_data)
                and all(worker[key] == verdict[key] for key in ("status", "reason", "metrics")),
                f"{arm}: worker/verdict/array identity mismatch")
        worker_checked = True

    return dict(case=expected["case"], expected_array_element=f"944_{INDEX[arm]}",
                verdict_native_job_id=native_id, launch_array_binding_checked=launch_checked,
                worker_array_binding_checked=worker_checked,
                verdict=str(verdict_path.relative_to(root)), verdict_sha256=sha(verdict_data),
                csv=str(csv_path.relative_to(root)), csv_sha256=sha(csv_data),
                manifest=str(manifest_path.relative_to(root)), manifest_sha256=sha(manifest_data),
                fluid=fluid, solid=solid, net=net, verdict_exact_term_net=metrics["exact_term_net"])


def audit(root, options):
    plan_checked = (root / "resource_plan.json").exists()
    if plan_checked:
        require(sha(read(root, Path("resource_plan.json"))) == PLAN, "wrong site resource_plan.json")
    paths = {arm: override or locate(root, arm) for arm, override in (("A", options.a), ("R", options.r))}
    result = {arm: arm_receipt(root, arm, paths[arm]) for arm in ("A", "R")}
    a, r = result["A"], result["R"]
    for key in ("verdict", "csv", "manifest"):
        require(not (root / a[key]).samefile(root / r[key]), f"A and R share {key}")
    require(a["verdict_native_job_id"] != r["verdict_native_job_id"]
            and a["manifest_sha256"] != r["manifest_sha256"], "A and R share job or attempt identity")
    delta = a["net"] - r["net"]
    exchange = max(abs(item[key]) for item in (a, r) for key in ("fluid", "solid"))
    require(math.isfinite(delta) and exchange > 0 and math.isfinite(abs(delta) / exchange),
            "invalid cross-arm difference or exchange scale")
    mixed_limit = 1e-7 + 1e-8 * abs(r["net"])
    comparison = dict(signed_delta=delta, absolute_delta=abs(delta), fixed_limit=1e-7,
                      fixed_pass=abs(delta) <= 1e-7, mixed_limit=mixed_limit,
                      mixed_pass=abs(delta) <= mixed_limit, exchange_scale=exchange,
                      relative_to_exchange=abs(delta) / exchange)
    return dict(status="PASS" if comparison["mixed_pass"] else "FAIL", scope=SCOPE,
                source_sha=SOURCE, binary_sha256=BINARY, plan_digest_checked=plan_checked,
                arms=result, comparison=comparison)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site", type=Path, required=True)
    for arm in ("a", "r"):
        parser.add_argument(f"--{arm}", nargs=3, type=Path, metavar=("VERDICT", "CSV", "MANIFEST"),
                            help="paths under --site for a flat export")
    options = parser.parse_args()
    try:
        report = audit(options.site.resolve(strict=True), options)
    except (OSError, ValueError, TypeError, KeyError, AttributeError, ArithmeticError, csv.Error) as exc:
        report = dict(status="BLOCKED", scope=SCOPE, reason=str(exc))
    print(json.dumps(report, indent=2, allow_nan=False))
    return {"PASS": 0, "FAIL": 1, "BLOCKED": 2}[report["status"]]


if __name__ == "__main__":
    raise SystemExit(main())

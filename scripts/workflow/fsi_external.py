"""ASYNC external verifier for scoped FSI-QUAL original evidence."""

import argparse
import contextlib
import csv
import importlib.util
import json
import math
from pathlib import Path
import struct
import sys
from xml.etree.ElementTree import ParseError

from fsi_evidence import (Rejected, Unavailable, contained, digest, gate, identity,
                          read, require, sha256)


TOOLS = Path("docs/research/data")
DIAGNOSTICS = {"four_vec", "weak_form", "signed_power", "svfsi_frozen"}


def module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    require(spec is not None and spec.loader is not None, f"verifier missing: {path}")
    loaded = importlib.util.module_from_spec(spec)
    sys.modules[name] = loaded
    sys.path.insert(0, str(path.parent))
    try:
        spec.loader.exec_module(loaded)
    finally:
        sys.path.pop(0)
    return loaded


class Artifacts:
    """Verify on first use and recheck consumed bytes before a PASS."""

    def __init__(self, root, checksums):
        self.root = root.resolve(strict=True)
        require(isinstance(checksums, dict) and all(digest(x) for x in checksums.values()),
                "invalid artifact inventory")
        self.checksums = checksums
        self.checked = {}

    def file(self, name):
        require(name in self.checksums, f"raw artifact not inventoried: {name}")
        path = contained(self.root, name)
        if name not in self.checked:
            require(sha256(path) == self.checksums[name], f"raw SHA-256 mismatch: {name}")
            self.checked[name] = path
        return path

    def below(self, name):
        prefix = name + "/"
        entries = [key for key in self.checksums if key.startswith(prefix)]
        require(entries, f"empty artifact directory: {name}")
        for key in entries:
            self.file(key)
        return contained(self.root, name, directory=True)

    def recheck(self):
        for name in self.checked:
            path = contained(self.root, name)
            require(sha256(path) == self.checksums[name], f"changed during audit: {name}")


def return_ratio(residual, rhs):
    require(math.isfinite(residual) and math.isfinite(rhs) and residual >= 0 and rhs >= 0,
            "invalid or overflowed residual norm")
    return float(residual / max(1e-12, 1e-8 * rhs))


def raw_returns(raw, config, metrics):
    """DUT action minus original raw RHS. This diagnostic is weaker than reassembly."""
    import numpy as np

    captures = config["captures"]
    rows = config["rows"]
    require(type(rows) is int and rows > 0, "invalid PETSc row count")
    require(isinstance(captures, list) and captures and len(set(captures)) == len(captures),
            "missing or repeated frozen returns")
    for name in captures:
        payload = raw.file(name).read_bytes()
        width = 8 + 8 * rows
        require(len(payload) == 4 * width, f"wrong four-Vec length: {name}")
        vectors = []
        for offset in range(0, len(payload), width):
            require(struct.unpack_from(">ii", payload, offset) == (1211214, rows),
                    f"invalid PETSc Vec header: {name}")
            vector = np.frombuffer(payload, dtype=">f8", count=rows, offset=offset + 8)
            require(np.isfinite(vector).all(), f"nonfinite PETSc Vec: {name}")
            vectors.append(vector)
        _, rhs, _, action = vectors
        ratio = return_ratio(np.linalg.norm(action - rhs), np.linalg.norm(rhs))
        metrics["max_dut_action_gate_ratio"] = max(ratio, metrics.get("max_dut_action_gate_ratio", 0.0))
        metrics["frozen_returns"] = metrics.get("frozen_returns", 0) + 1
        gate(ratio <= 1, f"DUT action violates the original linear residual gate: {name}")


def weak_scalars(report, representatives, rhs, protocol, metrics):
    """Only numeric summaries leave the host. Keep entity contributions private."""
    residual = report["residual"]
    worst = residual["worst"]
    row = int(worst["row"])
    node, slot = representatives[row]
    ratio = float(residual["max_row_ratio"])
    linear = report["independent_linear"]
    csr = report["independent_csr"]
    dut = report["dut_cross_check"]
    values = dict(weak_row=row, weak_node=int(node), weak_slot=int(slot),
                  weak_signed_error=float(worst["signed_error"]), weak_limit=float(worst["limit"]),
                  weak_rhs=float(protocol.rhs_sign * rhs[row]),
                  weak_first_failed_row=int(residual["first_failed"]["row"]) if residual["first_failed"] else -1,
                  weak_linear_ratio=float(linear["l2_true_residual"] / linear["limit"]),
                  weak_csr_ratio=float(csr["l2_true_residual"] / linear["limit"]),
                  weak_csr_action_ratio=float(csr["difference_from_direction_l2"] / dut["limit"]),
                  weak_dut_ratio=float(dut["difference_l2"] / dut["limit"]),
                  weak_row_ratio=ratio)
    terms = worst["contributions"]
    for key in ("solid_inertia", "solid_m94"):
        values["weak_" + key] = math.fsum(t["value"] for t in terms if t["term"] == key)
    values["weak_term_sum"] = math.fsum(t["value"] for t in terms)
    values["weak_term_abs_sum"] = math.fsum(abs(t["value"]) for t in terms)
    require(all(math.isfinite(x) for x in values.values()), "nonfinite weak audit scalar")
    metrics.update(values)
    metrics["max_weak_row_ratio"] = max(ratio, metrics.get("max_weak_row_ratio", 0.))


def independent_equations(weak, raw, entry, settings, metrics, *, bind=None):
    import numpy as np

    vectors = weak.read_capture(raw.file(entry["capture"]))
    data, counts = weak.bundle(raw.file(entry["bundle"]), len(vectors[0]), settings["expected_counts"])
    protocol = weak.Protocol(**settings["protocol"])
    require(protocol.linear_atol == 1e-12 and protocol.linear_rtol == 1e-8
            and protocol.residual_atol == 2e-12
            and protocol.residual_rtol == 2048 * np.finfo(float).eps,
            "settings differ from the FSI-QUAL-01 residual gates")
    if bind is not None:
        bind(data, vectors)
    report = weak.check_equations(data, counts, vectors, weak.weak.Physics(**settings["physics"]),
                                  protocol, 4096, True)
    weak_scalars(report, data["representative"], vectors[1], protocol, metrics)
    metrics["independent_corrections"] = metrics.get("independent_corrections", 0) + 1
    linear = report["independent_linear"]
    require(math.isfinite(linear["l2_true_residual"]) and math.isfinite(linear["limit"]),
            "independent residual was nonfinite")
    metrics["max_independent_linear_gate_ratio"] = max(
        metrics.get("max_independent_linear_gate_ratio", 0.0),
        linear["l2_true_residual"] / linear["limit"])
    gate(report["passed"], f"frozen weak form or original Jacobian action failed: "
         f"row={metrics['weak_row']} slot={metrics['weak_slot']} ratio={metrics['weak_row_ratio']:.17g}")
    return data, vectors


def power(repo, current, reference, entry, ranks, step, time, dt, metrics):
    require(type(ranks) is int and ranks > 0 and type(step) is int and step > 0
            and math.isfinite(dt) and dt > 0 and math.isfinite(time)
            and math.isclose(time, step * dt, abs_tol=1e-14, rel_tol=0),
            "invalid signed power scope")
    tool = module(repo / TOOLS / "fsi-qual-01/replay_power.py", "qual01_power")

    def original(artifacts, prefix):
        for rank in range(ranks):
            artifacts.file(f"{prefix}_rank{rank}_terms.csv")
            sums = artifacts.file(f"{prefix}_rank{rank}_sums.csv")
            with sums.open(encoding="utf-8", newline="") as stream:
                reader = csv.DictReader(stream)
                rows = list(reader)
            require(rows and len(set(reader.fieldnames)) == len(reader.fieldnames)
                    and all(None not in row and int(row["ranks"]) == ranks and int(row["step"]) == step
                            and ("rank" not in row or int(row["rank"]) == rank)
                            and math.isclose(float(row["time"]), time, abs_tol=1e-14, rel_tol=0)
                            and math.isclose(float(row["accepted_dt"]), dt, abs_tol=1e-17, rel_tol=0)
                            and math.isclose(float(row["evaluation_time"]), time - dt / 3,
                                             abs_tol=1e-14, rel_tol=0) for row in rows),
                    f"rank {rank}: signed power stream belongs to a different step or rank layout")
        with contextlib.redirect_stdout(sys.stderr):
            totals, mpi = tool.replay(artifacts.root / prefix)
        require(all(totals[side]["count"] > 0 and math.isfinite(mpi[side]) for side in ("solid", "fluid")),
                "empty or nonfinite signed power operand stream")
        return {side: mpi[side] for side in ("solid", "fluid")}

    a0 = current.file(f"{entry['candidate']}_rank0_sums.csv")
    b0 = reference.file(f"{entry['reference']}_rank0_sums.csv")
    require(not a0.samefile(b0), "candidate and reference power streams alias one another")
    a, b = original(current, entry["candidate"]), original(reference, entry["reference"])
    net_a, net_b = (float(p["solid"] - p["fluid"]) for p in (a, b))
    error = abs(net_a - net_b)
    require(math.isfinite(error), "nonfinite signed power difference")
    metrics[f"step_{step}_signed_power_delta"] = net_a - net_b
    exchange = max(abs(float(value)) for value in (*a.values(), *b.values()))
    metrics["max_power_path_delta"] = max(metrics.get("max_power_path_delta", 0.0), error)
    metrics["fixed_power_exceedances"] = metrics.get("fixed_power_exceedances", 0) + int(error > 1e-7)
    if exchange > 0:
        metrics["max_power_relative_exchange"] = max(
            metrics.get("max_power_relative_exchange", 0.0), error / exchange)
    gate(error <= 1e-7 + 1e-8 * abs(net_b), f"step {step}: signed power path difference exceeds protocol")


def native_svfsi(repo, raw, config, metrics):
    tool = module(repo / TOOLS / "fsi-qual-02/frozen_reference.py", "qual02_frozen")
    folder = raw.below(config["capture_dir"]) if config["capture_dir"] != "." else raw.root
    if folder == raw.root:
        for name in raw.checksums:
            raw.file(name)
    # The native reader names the individual shard files itself. Reject unpinned extras.
    formats = {".raw", ".controls", ".returned", ".scaled", ".iterate", ".action"}
    files = {path.relative_to(raw.root).as_posix() for path in folder.iterdir() if path.suffix in formats}
    require(files <= raw.checked.keys(), "unregistered files in the svFSI capture directory")
    slots = config["calls"]
    require(isinstance(slots, list) and slots and len({tuple(slot) for slot in slots}) == len(slots)
            and all(len(slot) == 2 and slot[0] in ("MS", "FS") and type(slot[1]) is int
                    and slot[1] > 0 for slot in slots), "invalid svFSI call roster")
    incomplete = 0
    failures = []
    for equation, slot in slots:
        report = tool.replay(folder, equation, slot)
        require(report["status"] in {"PASS", "FAIL", "INCOMPLETE"}, "unknown svFSI replay status")
        metrics["native_calls"] = metrics.get("native_calls", 0) + 1
        explicit = report["explicit_gate"]
        require(explicit["limit"] > 0 and explicit["residual"] >= 0
                and all(math.isfinite(explicit[key]) for key in ("residual", "limit")),
                "invalid svFSI explicit residual or limit")
        ratio = explicit["residual"] / explicit["limit"]
        require(math.isfinite(ratio), "nonfinite svFSI explicit residual")
        metrics["max_native_explicit_gate_ratio"] = max(metrics.get("max_native_explicit_gate_ratio", 0.0), ratio)
        if report["status"] == "FAIL" or ratio > 1:
            failures.append(f"{equation}{slot}")
        incomplete += report["status"] == "INCOMPLETE"
    gate(not failures, f"native svFSI return, fixed components or explicit equation failed: {', '.join(failures)}")
    require(not incomplete, "native svFSI success flag absent from a required original return")


def predecessor(raw, lock):
    """Use the accepted attempt actually staged by ASYNC, never a reference copy."""
    import re
    launch = read(raw.file("launch.json"))
    prev = launch["previous"]
    case = launch["case"]
    name = case["restart_from"]
    expected = f"pipe-{lock['case_id'][-1].lower()}-{lock['first_step']-1:02d}"
    require(name == expected and prev["id"] == name and prev["status"] == "PASS"
            and name in case["needs"] and type(prev["attempt"]) is int and prev["attempt"] > 0
            and raw.root.parents[2].name == "cases", "invalid previous pipe stage")
    folder = contained(raw.root.parents[2], f"{name}/{prev['attempt']}", directory=True)
    manifest = contained(folder, "manifest.json")
    require(sha256(manifest) == prev["manifest_sha256"], "previous manifest changed")
    result_path = contained(folder, "result.json")
    require(sha256(result_path) == prev["result_sha256"], "previous result changed")
    receipt = read(result_path)
    audit = receipt["audit"]
    require(audit["manifest_sha256"] == prev["manifest_sha256"]
            and sha256(contained(folder, audit["verdict"])) == audit["verdict_sha256"],
            "previous verdict changed")
    require(receipt["status"] == "PASS" and receipt["manifest_sha256"] == prev["manifest_sha256"]
            and receipt["source_sha"] == lock["source_sha"] and receipt["id"] == name
            and receipt["attempt"] == prev["attempt"]
            and receipt["audit"]["scope"] == dict(case=name, profile="pipe",
                first={2: 1, 5: 2, 21: 5}[lock["first_step"]], last=lock["first_step"]-1),
            "previous result lacks matched pipe verification")
    parent = Artifacts(contained(folder, "raw", directory=True),
                       {k: v["sha256"] for k, v in read(manifest)["files"].items()})
    entry = read(parent.file("audit-index.json"))[str(lock["first_step"] - 1)]
    stamp, generation = parent.file("checkpoint/current").read_text().split()
    require(stamp == "EONSim_checkpoint_v3" and re.fullmatch(r"generation_[0-9]+", generation)
            and entry["checkpoint"] == "checkpoint/" + generation, "wrong predecessor generation")
    return parent, entry


def live_identity(raw, assets, identity_lock, artifact, case_id):
    launch = read(raw.file("launch.json"))
    case, args, env = launch["case"], launch["argv"], launch["env"]
    lock = identity_lock
    require(launch["source_sha"] == lock["source_sha"] and case["id"] == case_id
            and case["binary_sha256"] == lock["binary_sha256"]
            and case["resources"]["ranks"] == lock["ranks"]
            and case["resources"]["threads"] == lock["threads"]
            and env["OMP_NUM_THREADS"] == str(lock["threads"])
            and env["OPENBLAS_NUM_THREADS"] == env["MKL_NUM_THREADS"] == "1",
            "ASYNC launch provenance disagrees with the run lock")
    values = {"@work@": str(raw.root), "@assets@": str(assets.root)}
    if lock["first_step"] > 1:
        parent, entry = artifact["_restart"]
        values["@predecessor@"] = str(contained(parent.root, entry["checkpoint"], directory=True))
    effective = []
    for template in artifact["effective_args"]:
        arg = template
        for mark, value in values.items():
            arg = arg.replace(mark, value)
        effective.append(arg)

    def option(name, value):
        return args.count(name) == 1 and args[args.index(name) + 1] == str(value)
    require(option("-stop_after", lock["last_step"]) and option("--bind-to", lock["binding"])
            and option("-n", lock["ranks"]) and case["binary"] in args
            and args[args.index(case["binary"]) + 1:] == effective,
            "actual ASYNC argv differs from the registered invocation")
    options = [effective[position] for position in artifact["solver_option_indices"]]
    require(options == lock["solver_options"],
            "solver options differ from the locked invocation")
    gate(read(raw.file("run.exit")) == 0, "actual solver return failed")
    return effective


def verify(args):
    metrics = {}
    raw = assets = parent = None
    proof = {}
    try:
        spec = read(args.spec)
        require(type(spec["schema"]) is int and spec["schema"] == 1, "unknown verifier specification")
        profile = spec["profile"]
        require(profile == args.profile, "spec profile differs from the verifier invocation")
        if profile in ("pipe", "pipe_timing"):
            manifest = read(args.work.parent / "manifest.json")
            require(manifest["schema"] == 1, "unknown ASYNC raw manifest")
            expected = {name: item["sha256"] for name, item in manifest["files"].items()}
        else:
            expected = spec["raw_sha256"]
        raw = Artifacts(args.work, expected)
        assets = Artifacts(args.assets or args.spec.parent, spec.get("asset_sha256", {}))
        config = spec["config"]
        repo = args.repo.resolve(strict=True)
        if profile == "four_vec":
            raw_returns(raw, config, metrics)
        elif profile == "weak_form":
            weak = module(repo / TOOLS / "fsi-qual-01/weak-form/verify.py", "qual01_weak")
            independent_equations(weak, raw, config, read(assets.file(config["settings"])), metrics)
        elif profile == "signed_power":
            power(repo, raw, assets, config, config["ranks"], config["step"], config["time"], config["dt"], metrics)
        elif profile == "svfsi_frozen":
            native_svfsi(repo, raw, config, metrics)
        elif profile == "pipe_timing":
            sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
            try:
                from scripts.workflow.fsi_timing import verify_timing
                verify_timing(raw, assets, args.spec, spec, metrics, require, gate)
            finally:
                sys.path.pop(0)
            proof = dict(scope=dict(profile=profile, case=spec["async_case_id"],
                                    first=1, last=spec["identity"]["last_step"]),
                         manifest_sha256=sha256(args.work.parent / "manifest.json"))
        elif profile == "pipe":
            from fsi_pipe_audit import verify_pipe

            lock = spec["identity"]
            identity(lock)
            if lock["first_step"] > 1:
                parent, entry = predecessor(raw, lock)
                config = {**config, "_restart": (parent, entry)}
            config = {**config, "effective_args": live_identity(raw, assets, lock, config, spec["async_case_id"])}
            verify_pipe(repo, raw, assets, lock, config, metrics)
            proof = dict(scope=dict(profile="pipe", case=spec["async_case_id"],
                                    first=lock["first_step"], last=lock["last_step"]),
                         manifest_sha256=sha256(args.work.parent / "manifest.json"))
        else:
            raise Unavailable(f"unknown scientific profile: {profile}")
        status, reason = "PASS", f"{profile}: scoped original evidence passed"
    except (Rejected, AssertionError) as error:
        status, reason = "FAIL", str(error)
    except (ValueError, OSError, KeyError, TypeError, AttributeError, IndexError,
            ArithmeticError, ImportError, RuntimeError, StopIteration, struct.error, ParseError) as error:
        status, reason = "BLOCKED", str(error)
    if status != "BLOCKED":
        try:
            raw.recheck()
            assets.recheck()
            if parent is not None:
                parent.recheck()
        except (OSError, ValueError) as error:
            status, reason = "BLOCKED", str(error)
    return dict(status=status, profile=args.profile, reason=reason[:6000], metrics=metrics, **proof)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("verdict", type=Path)
    parser.add_argument("--spec", required=True, type=Path)
    parser.add_argument("--repo", required=True, type=Path)
    parser.add_argument("--assets", type=Path)
    parser.add_argument("--profile", default="pipe", choices=sorted(DIAGNOSTICS | {"pipe", "pipe_timing"}))
    args = parser.parse_args()
    require(not args.verdict.resolve().is_relative_to(args.work.resolve()), "verdict must be outside raw")
    verdict = verify(args)
    payload = json.dumps(verdict, indent=2, allow_nan=False)
    with args.verdict.open("x", encoding="utf-8") as stream:
        stream.write(payload + "\n")
    return {"PASS": 0, "FAIL": 1, "BLOCKED": 2}[verdict["status"]]


if __name__ == "__main__":
    raise SystemExit(main())

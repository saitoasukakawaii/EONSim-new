"""Offline, allocation-specific coarse-layout selector for the C409 frozen ladder.

Pass the completed 707 directory and the intended profiled baseline capture.
The JSON runner_arm is a C409_FROZEN_ARM label for capture_override.py. A null
arm is an abstention. This tool never launches MPI. Pass --explicit-coarse
when the caller owns any coarse option, even a value equal to the baseline.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys


PINS = {
    "postflight.json": "e8faf70373926607e990f122e85b96c81fde0e024576e33990978c9434467541",
    "ladder-summary.json": "e9ecc9420cdb6a68475ae3625015d788dcaec019ff04e9db6b48c964f400a9bc",
    "allocation.txt": "d8d7ddb1acfef4ec1deec7f348ad95626fff097d2cba13ef87029609dad7e32e",
    "provenance.json": "3c4bc7f15a750ee4d0b909c72237901b832a8cebef58c7ef83ea7f4405eaaab7",
}
PREFIX = "-rcr_bulk_monolithic_mg_coarse_"


def verified(path, expected):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError("digest mismatch: " + str(path))
    return data


def require(ok, message):
    if not ok:
        raise ValueError(message)


def observation(root, row, proof, event, policy):
    name = row["arm"]
    ranks = proof["active_coupled_ranks"]
    require(proof["accepted"] and proof["effective_argv_verified"] and
            row["original_gate_eligible"] and row["driver_exit"] == 0, "failed qualification")
    require(ranks == row["target_coupled_ranks"] and 64 % ranks == 0 and
            ranks >= policy.min_processes, "coupled communicator outside allowed range")
    require(event["active_ranks"] == 64 and event["max_rank_count"] == policy.applications,
            "uncalibrated application count")
    gate = json.loads(verified(root / name / "frozen-gate.json", proof["gate_receipt_sha256"]))
    cap = json.loads(verified(root / name / "capture.json", proof["capture_receipt_sha256"]))
    limit = max(1e-23, 1e-6 * gate["rhs_norm"])
    residuals = [float(gate["outer"]["norm"]), gate["original"]["fp64_csr_norm"], gate["original"]["wide_norm"]]
    require(gate["eligible"] and gate["outer_passed"] and int(gate["outer"]["reason"]) > 0 and
            limit == gate["limit"] and all(0 <= r <= limit for r in residuals) and
            gate["inner_target_met"] and gate["solid_near_null_modes"] == [6] and
            not gate["rejected_original_solid"], "original-equation or structural gate failed")
    # Both samplers miss short peaks. The runner's live guard is still required.
    peak = max(row["solver_tree_rss_bytes"], row["full_arm_rss_bytes"])
    require(0 < peak <= policy.rss_cap_bytes, "observed tree RSS exceeds admission cap")
    if ranks == 1:
        direct = proof["postflight_mumps_guard"]
        require(direct["petsc_confirmed_option_used"] and
                0 < direct["mumps_factorization_allocation_mb"] <= direct["icntl23_mb"] <= policy.mumps_cap_mb,
                "scoped MUMPS working-memory cap unavailable or exceeds admission cap")
    # This exact argv has passed the external postflight comparison. Extract
    # only the layout tuple for the runner, including its explicit direct cap.
    argv = cap["command"]
    controls = {key: argv[argv.index(key) + 1] for key in (
        PREFIX + "processes", PREFIX + "rows_per_rank", PREFIX + "telescope_pc_factor_mat_solver_type",
        PREFIX + "telescope_mat_mumps_icntl_23") if key in argv}
    seconds = row["solve_seconds"]
    require(math.isfinite(seconds) and seconds > 0, "invalid inclusive wall time")
    return dict(ranks=ranks, expected_seconds=seconds, terminal_parent_seconds=event["max_rank_seconds"],
                observed_peak_bytes=peak, options=controls, maximum_residual_fraction=max(residuals)/limit,
                gate_sha256=proof["gate_receipt_sha256"], capture_sha256=proof["capture_receipt_sha256"])


def check_rank_votes(path, proposal_sha256):
    """Optional launcher preflight. Any parent may veto for local options or resources."""
    data = path.read_bytes()
    votes = json.loads(data)
    require(isinstance(votes, list) and len(votes) == 64, "incomplete parent vote set")
    seen = set()
    for vote in votes:
        rank = vote["rank"]
        require(type(rank) is int and 0 <= rank < 64 and rank not in seen, "invalid or duplicate parent rank")
        seen.add(rank)
        require(vote["proposal_sha256"] == proposal_sha256, "policy identity differs on parent %d" % rank)
        require(vote["approve"] is True, "parent %d vetoed adaptation" % rank)
    return hashlib.sha256(data).hexdigest()


def decide(policy):
    root = policy.archive
    log = dict(schema=1, scope="offline frozen C409 / node01 / allocation 707", runner_arm=None,
               cost_model="inclusive replay wall for the measured application count",
               controls={k: (str(v) if isinstance(v, float) and not math.isfinite(v) else v)
                         for k, v in vars(policy).items() if k not in ("archive", "baseline_capture", "rank_votes")},
               evidence=PINS, candidates={}, exclusions={})
    if policy.explicit_coarse:
        return dict(log, reason="preserve caller-owned coarse options")
    try:
        require(1 <= policy.min_processes <= 64 and policy.rss_cap_bytes > 0 and
                policy.mumps_cap_mb >= 0 and policy.applications > 0 and
                0 <= policy.switch_margin < 1, "invalid policy controls")
        verified(root / "allocation.txt", PINS["allocation.txt"])
        provenance = json.loads(verified(root / "provenance.json", PINS["provenance.json"]))
        post = json.loads(verified(root / "postflight.json", PINS["postflight.json"]))
        ladder = json.loads(verified(root / "ladder-summary.json", PINS["ladder-summary.json"]))
        require(post["job"] == ladder["job"] == provenance["job"] == "707" and not post["validation_errors"],
                "incomplete postflight")
        proofs = {entry["arm"]: entry for entry in post["arms"]}
        # Binds the binary, partition, affinity, zero guess, six-mode policy
        # and complete profiled argv. A different caller context must abstain.
        baseline_id = proofs["baseline"]["capture_receipt_sha256"]
        verified(policy.baseline_capture, baseline_id)
        log.update(baseline_capture_sha256=baseline_id, replay_sha256=provenance["replay_sha256"],
                   inputs=post["inputs"])
        # A parent launcher distributes one resulting arm to all MPI ranks.
        # Bind optional per-parent assent to the archive and all policy inputs.
        proposal = [PINS, baseline_id, log["controls"]]
        log["proposal_sha256"] = hashlib.sha256(json.dumps(
            proposal, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        log["consensus"] = "archived single-launcher plan"
        if policy.rank_votes is not None:
            log["rank_votes_sha256"] = check_rank_votes(policy.rank_votes, log["proposal_sha256"])
            log["consensus"] = "64 matching preflight votes"
        for row in ladder["arms"]:
            name = row["arm"]
            if row["diagnostic"]:
                log["exclusions"][name] = "outer orthogonalization differs"
                continue
            try:
                log["candidates"][name] = observation(root, row, proofs[name],
                    post["events"][name]["FSI_L6_Coarse"], policy)
            except (OSError, ValueError, KeyError, TypeError) as error:
                log["exclusions"][name] = str(error)
        candidates = log["candidates"]
        require("baseline" in candidates, "baseline outside qualified domain or resource limits")
        if policy.incumbent not in candidates:
            return dict(log, runner_arm="baseline", reason="incumbent unavailable; qualified baseline")
        best = min(candidates, key=lambda name: candidates[name]["expected_seconds"])
        current_time = candidates[policy.incumbent]["expected_seconds"]
        gain = (current_time - candidates[best]["expected_seconds"]) / current_time
        switch = best != policy.incumbent and gain > policy.switch_margin
        return dict(log, runner_arm=best if switch else policy.incumbent,
                    reason="qualified improvement" if switch else "retain incumbent within switch margin",
                    best_arm=best, relative_gain=gain)
    except (OSError, ValueError, KeyError, TypeError) as error:
        return dict(log, reason=str(error))


def parser():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("baseline_capture", type=Path, help="caller context, archived profiled capture JSON")
    cli.add_argument("--min-processes", required=True, type=int)
    cli.add_argument("--rss-cap-bytes", required=True, type=int, help="observed whole-arm RSS admission bound")
    cli.add_argument("--mumps-cap-mb", type=int, default=0, help="allowed scoped ICNTL(23); zero excludes direct")
    cli.add_argument("--applications", required=True, type=int)
    cli.add_argument("--switch-margin", required=True, type=float, help="minimum fractional gain over incumbent")
    cli.add_argument("--incumbent", default="baseline")
    cli.add_argument("--explicit-coarse", action="store_true")
    cli.add_argument("--rank-votes", type=Path, help="optional JSON array of 64 {rank, proposal_sha256, approve} records")
    return cli


if __name__ == "__main__":
    decision = decide(parser().parse_args())
    print(json.dumps(decision, indent=2, sort_keys=True, allow_nan=False))
    sys.exit(0 if decision["runner_arm"] is not None or decision["controls"]["explicit_coarse"] else 2)

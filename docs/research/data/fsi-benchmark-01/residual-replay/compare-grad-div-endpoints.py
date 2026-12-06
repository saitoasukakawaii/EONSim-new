"""Pair trial errors with historical 816 errors on the original 772 inputs."""
import argparse
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("trial", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    baseline = json.loads(args.baseline.read_text(encoding="utf-8"))
    trial = json.loads(args.trial.read_text(encoding="utf-8"))
    marker = "/07-fsi/ale/03-pipe_3D/"
    old_inputs = {k: v for k, v in baseline["inputs"].items() if marker in k}
    new_inputs = {k: v for k, v in trial["inputs"].items() if marker in k}
    if not old_inputs or old_inputs != new_inputs:
        raise ValueError("Reference input fingerprints differ")
    if len(baseline["endpoints"]) != 8 or len(trial["endpoints"]) != 8:
        raise ValueError("Expected eight accepted endpoints in both arms")

    results = []
    for old, new in zip(baseline["endpoints"], trial["endpoints"]):
        for key in ("sv_step", "eon_step", "time", "sv_restart_time", "sv_restart_ranks"):
            if old[key] != new[key]:
                raise ValueError(f"Unpaired endpoint: {key}")
        if new["sv_restart_ranks"] != 32 or old["fields"].keys() != new["fields"].keys():
            raise ValueError("Unexpected rank count or field registration")
        fields = {}
        for name, metrics in old["fields"].items():
            fields[name] = {}
            for key in ("absolute_rms", "relative_l2"):
                base, candidate = metrics[key], new["fields"][name][key]
                fields[name][key] = {
                    "baseline_816": base,
                    "trial_839": candidate,
                    "trial_minus_baseline": candidate - base,
                    "fractional_change": (candidate - base) / base if base else None,
                }
        results.append({
            "step": new["sv_step"],
            "time": new["time"],
            "fields": fields,
            "baseline_jacobian": old["jacobian"]["eonsim"],
            "trial_jacobian": new["jacobian"]["eonsim"],
            "baseline_interface": old["interface"]["eonsim"],
            "trial_interface": new["interface"]["eonsim"],
            "baseline_accepted": old["eon_reported_history"],
            "trial_accepted": new["eon_reported_history"],
        })
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump({"paired_reference_file_count": len(old_inputs), "endpoints": results},
                  stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()

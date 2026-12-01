"""Bind isolated C4 trials to the exact validated native-window driver."""
import hashlib
import sys
from pathlib import Path

ORIGINAL_SHA = "002a681c4e23b1932712ce40e2d282964b75a1bc8e4a248471d87dbd7fc24c7c"
RESTART_SHA = "262cf3d92d48a9ecf6161b172bb8b3054e9ad60f6589ca8749fbf1df3c53f33a"
TRIALS = {"gmres2-r100": ("gmres2", 100, False), "gmres2-r180": ("gmres2", 180, False),
          "mumps1-fresh": ("mumps1", 100, False), "mumps1-reuse": ("mumps1", 100, True)}


def load_driver(root, restart, reuse):
    original = root / "native-window.py"
    raw = original.read_bytes()
    if hashlib.sha256(raw).hexdigest() != ORIGINAL_SHA:
        raise ValueError("C409 verification driver identity changed")
    source = raw.decode()

    def replace(before, after):
        nonlocal source
        if source.count(before) != 1:
            raise ValueError(f"Unexpected source site: {before}")
        source = source.replace(before, after)

    if restart != 100:
        replace('"restart=100" in pure', f'"restart={restart}," in pure')
        replace('    save(folder / "argv.json", command)',
                f'    command[command.index("-ksp_gmres_restart") + 1] = "{restart}"\n'
                '    save(folder / "argv.json", command)')
    if reuse:
        replace('    save(folder / "argv.json", command)',
                '    command += ["-nonlinear_adaptive_pc", "true"]\n'
                '    save(folder / "argv.json", command)')
        replace('        track(result, "structure_gate", lambda: need(',
                '''        if linear:
            reports = linear["solver_reports"]
            keys = ("pc_refreshes", "pc_reuses", "pc_rebuild_retries", "pc_drift_refreshes",
                    "pc_age_refreshes", "pc_iteration_refreshes", "pc_context_refreshes")
            result["numerical_pc"] = {key: sum(int(row[key]) for row in reports) for key in keys}
            result["numerical_pc"]["pc_monitor_seconds_rank0"] = sum(
                float(row["pc_monitor_seconds_rank0"]) for row in reports)
        track(result, "numerical_pc_gate", lambda: need(
            linear and result["numerical_pc"]["pc_refreshes"] > 0
            and result["numerical_pc"]["pc_rebuild_retries"] == 0
            and result["numerical_pc"]["pc_refreshes"] + result["numerical_pc"]["pc_reuses"] == linear["corrections"],
            "Adaptive PC did not account for every original correction"))
        track(result, "structure_gate", lambda: need(''')
        replace('len(solid) == linear["corrections"]',
                'len(solid) == result["numerical_pc"]["pc_refreshes"]')
    sys.path.insert(0, str(root))
    scope = {"__file__": str(original), "__name__": "reviewed_c409_window"}
    exec(compile(source, str(original), "exec"), scope)
    return scope


def main(root, out, label):
    arm, restart, reuse = TRIALS[label]
    driver = load_driver(root, restart, reuse)
    if label == "gmres2-r180":
        measured = root.parent / "c409-frozen-p0-restart-20261201T132740Z-2v8aYM/p0-restart-summary.json"
        record = driver["pin"](measured, RESTART_SHA)
        driver["need"](record["job"] == "718" and any(
            row["restart"] == 180 and row["accepted"] and row["actual_coupled_ranks"] == 2
            for row in record["arms"]), "Restart 180 lacks original frozen qualification")
    if out == Path("--dry-run"):
        print(label, arm, restart, reuse)
        return 0
    return driver["main"](root, out, 4, arm)


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]))

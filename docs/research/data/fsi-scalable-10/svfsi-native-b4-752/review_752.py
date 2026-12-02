"""Read-only postflight for the bounded diagnostic; preserve the exact failure."""
import json
from pathlib import Path
import sys

signed, raw, output = map(Path, sys.argv[1:])
sys.path.insert(0, str(signed))
from fs_endpoint import audit
from frozen import TIGHT, ms_result, sha
from native_mesh import history


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_text())


app = raw / "application"
terminal = read(raw / "diagnostic.json")
require(terminal["qualified_original_B4"] is False and terminal["diagnostic_gates_passed"] is False,
        "Unexpected native diagnostic scope or disposition")
watchdog = read(app / "run.json")
require(watchdog["status"] == "TimeoutError" and watchdog["error"] == "job time budget"
        and watchdog["exit_code"] == -9 and watchdog["T_job"] >= 780
        and sha(app / "solve.log") == watchdog["log_sha256"], "Watchdog or solve log differs")

rcr = app / "32-procs/RCR.dat"
rcr_rows = [list(map(float, line.split())) for line in rcr.read_text().splitlines() if line.strip()]
native_history = history(app)
times = [row[0] for row in rcr_rows]
require(len(rcr_rows) == native_history["completed_rcr_steps"] == 3
        and all(len(row) == 4 and abs(row[0] - i/32) < 1e-7 for i, row in enumerate(rcr_rows, 1))
        and not (rcr.parent / "result_004.vtu").exists(), "Unexpected partial step/field artifacts")
solve_lines = (app / "solve.log").read_text().splitlines()
calls = [line.split()[1:] for line in solve_lines if line.split()[:1] == ["B4_RETURN"]]
captures = [line.split()[1:] for line in solve_lines if line.split()[:1] == ["B4_CAPTURE"]]
require(len(captures) == len(calls)+1 and all(capture == ret[:7] for capture,ret in zip(captures,calls))
        and captures[-1] == ["4","1","1","16","17","0","7"], "Native capture/return order differs")
failed_fsi = [dict(step=int(call[0]), i_nonlin=int(call[2]), fsi_call=int(call[4]), iterations=int(call[7]),
                   initial=float(call[9]), reported=float(call[10]), cycles=int(call[11]), restart=int(call[12]))
              for call in calls if call[1] == "1" and call[8] == "F"]
require([row["fsi_call"] for row in failed_fsi] == [4, 5, 10, 15], "Native FSI failure list differs")

frozen = {}
for slot in (4, 1):
    folder = raw / f"frozen-ms{slot}"
    endpoint = ms_result(folder, slot)
    require(endpoint == terminal[f"frozen_new_ms{slot}"] and endpoint["original_pass"], f"Frozen MS{slot} differs")
    frozen[str(slot)] = {"endpoint": endpoint, "runtime": read(folder/"run.json")}
matching = read(TIGHT / "assessment.json")["returned_sha256"]
require(len(matching) == 32 and all(sha(raw/"frozen-ms4"/name) == value for name,value in matching.items()),
        "Frozen MS4 739 returned identities differ")

sampled_mesh = {}
for slot in (1, 4, 5):
    endpoint = ms_result(app, slot)
    require(endpoint == read(app/f"ms{slot}-original.json") == terminal[f"mesh_slot_{slot}"]
            and endpoint["original_pass"], f"Application MS{slot} differs")
    sampled_mesh[str(slot)] = endpoint
sampled_fsi = {}
for slot, cycles in ((1,20), (4,24), (5,20)):
    endpoint = audit(app, slot, cycles)
    require(endpoint == read(app/f"fs{slot}-original.json")
            and endpoint["passed_680_definition"] is (slot == 1), f"Application FS{slot} differs")
    sampled_fsi[str(slot)] = endpoint
    require(endpoint["operator_diagnostics"]["scaled_K_max"] == 0
            and endpoint["operator_diagnostics"]["scaled_b_max"] == 0, f"FS{slot} rescaling differs")
    if slot in (4,5):
        require(endpoint["iterations"] == 851 * cycles and not endpoint["native_success"],
                f"FS{slot} termination differs")
partial_files = {name: sha(rcr.parent/name) for name in (
    "RCR.dat", "histor.dat", "B_FS_Velocity_flux.txt", "B_FS_Pressure_average.txt")}
signed_artifacts = {name: sha(signed/name) for name in ("control","svFSI-diagnostic","manifest.sha256","fs_endpoint.py")}
require(signed_artifacts["svFSI-diagnostic"] == terminal["candidate_elf_sha256"]
        and signed_artifacts["manifest.sha256"] == "b4bffb708cfc970f28f558952f563691ac9927f4600e871101db11c57c983a46",
        "Signed diagnostic identity differs")
result = dict(job=752, scope="isolated modified native B4 failure", raw=str(raw),
              qualified_original_B4=False, diagnostic_gates_passed=False, signed_artifacts=signed_artifacts,
              independently_recomputed={"mesh_frozen":frozen,"mesh_application":sampled_mesh,"fsi_application":sampled_fsi,
                                        "frozen_ms4_matches_739_shards":len(matching)},
              watchdog=watchdog, native_fsi_failures=failed_fsi, last_unreturned_capture=captures[-1],
              physics={"completed_rcr_steps":3,"rcr_times":times,"raw_rcr_rows":rcr_rows,
                       "expected_rcr_steps":4,"terminal_vtu_present":False,"four_step_gates_evaluated":False,
                       "partial_observations_sha256":partial_files},
              raw_diagnostic_sha256=sha(raw/"diagnostic.json"), terminal_errors=terminal["errors"],
              raw_retention="The tar stores all diagnostic job files and symlinks. Historical 527 symlink targets remain at archive paths.")
output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")

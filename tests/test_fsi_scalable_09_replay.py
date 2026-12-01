"""Static regression checks for the frozen structural near-nullspace A/B driver."""
import ast
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FILES = (
    ROOT / "docs/research/data/fsi-scalable-07/capture.py",
    ROOT / "docs/research/data/fsi-scalable-08/frozen_gate.py",
    ROOT / "docs/research/data/fsi-scalable-08/block_replay.py",
)

for path in FILES:
    text = path.read_text(encoding="utf-8")
    ast.parse(text, filename=str(path))

capture = FILES[0].read_text(encoding="utf-8")
gate = FILES[1].read_text(encoding="utf-8")
replay = FILES[2].read_text(encoding="utf-8")

assert "'--solid-near-nullspace',action='store_true'" in capture
assert "'-rcr_bulk_monolithic_mg_solid_near_nullspace','true'" in capture
assert "Requested and measured structural near-nullspace mode counts differ" in capture
assert "near_enabled!=args.solid_near_nullspace" in gate
assert "inner_target_met = rnorm<=inner_rtol*bnorm" in gate
assert "args.solver!='gmres_gamg' or inner_target_met" in gate
assert "opts.append('--solid-near-nullspace')" in replay
assert "['--solid-near-nullspace'] if args.solid_near_nullspace else []" in replay

print("FSI-SCALABLE-09 frozen near-nullspace driver checks passed")

"""Static regression checks for the frozen structural near-nullspace A/B driver."""
import ast
from pathlib import Path
import hashlib
import shutil
import tempfile
from unittest.mock import Mock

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

def test_pinned_replay():
    def digest(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()

    compiler = Mock(side_effect=AssertionError("A pinned replay must not compile"))
    scope = dict(shutil=shutil, digest=digest, build_replay=compiler)
    tree = ast.parse(capture)
    selected = {"require", "stage_replay"}
    tree.body = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in selected]
    exec(compile(tree, str(FILES[0]), "exec"), scope)
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        binary = root / "replay_c"
        binary.write_bytes(b"pinned replay")
        binary.chmod(0o700)
        expected = digest(binary)
        build = {"frozen_replay": {"sha256": expected, "compile": [["compile"], ["link"]]}}
        for name in ("baseline", "near_nullspace"):
            out = root / name
            out.mkdir()
            compiled, actual = scope["stage_replay"](out, root / "libeonsim_core.a", build)
            assert compiled == build["frozen_replay"]["compile"]
            assert actual == digest(out / "replay_c") == expected
        binary.write_bytes(b"changed replay")
        rejected = root / "rejected"
        rejected.mkdir()
        try:
            scope["stage_replay"](rejected, root / "libeonsim_core.a", build)
        except ValueError as error:
            assert str(error) == "Changed pinned replay executable"
        else:
            raise AssertionError("Changed replay was accepted")
    compiler.assert_not_called()


test_pinned_replay()
print("FSI-SCALABLE-09 frozen near-nullspace driver checks passed")

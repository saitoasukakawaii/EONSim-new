"""Compatibility entrypoint for research/experiments/study_fsi_transient_tail.py."""
from pathlib import Path as _Path
_entrypoint = _Path(__file__).resolve().parents[1] / 'research/experiments/study_fsi_transient_tail.py'
__file__ = str(_entrypoint)
exec(compile(_entrypoint.read_bytes(), __file__, 'exec'), globals(), globals())

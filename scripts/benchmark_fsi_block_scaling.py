"""Compatibility entrypoint for benchmarks/scaling/benchmark_fsi_block_scaling.py."""
from pathlib import Path as _Path
_entrypoint = _Path(__file__).resolve().parents[1] / 'benchmarks/scaling/benchmark_fsi_block_scaling.py'
__file__ = str(_entrypoint)
exec(compile(_entrypoint.read_bytes(), __file__, 'exec'), globals(), globals())

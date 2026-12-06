"""Compatibility entrypoint for benchmarks/solvers/benchmark_nonlinear_setup.py."""
from pathlib import Path as _Path
_entrypoint = _Path(__file__).resolve().parents[1] / 'benchmarks/solvers/benchmark_nonlinear_setup.py'
__file__ = str(_entrypoint)
exec(compile(_entrypoint.read_bytes(), __file__, 'exec'), globals(), globals())

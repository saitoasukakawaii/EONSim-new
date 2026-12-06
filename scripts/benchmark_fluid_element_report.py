"""Compatibility entrypoint for benchmarks/kernels/benchmark_fluid_element_report.py."""
from pathlib import Path as _Path
_entrypoint = _Path(__file__).resolve().parents[1] / 'benchmarks/kernels/benchmark_fluid_element_report.py'
__file__ = str(_entrypoint)
exec(compile(_entrypoint.read_bytes(), __file__, 'exec'), globals(), globals())

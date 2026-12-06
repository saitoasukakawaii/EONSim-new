"""Compatibility alias for benchmarks/solvers/benchmark_nonlinear_setup.py."""
import importlib as _importlib
import sys as _sys
from pathlib import Path as _Path

_root = _Path(__file__).resolve().parents[2]
if str(_root / 'scripts') not in _sys.path:
    _sys.path.insert(0, str(_root / 'scripts'))
if __name__ == '__main__':
    _entrypoint = _root / 'benchmarks/solvers/benchmark_nonlinear_setup.py'
    __file__ = str(_entrypoint)
    exec(compile(_entrypoint.read_bytes(), __file__, 'exec'), globals(), globals())
else:
    _prefix = 'scripts.' if __package__ == 'scripts.benchmarks' else ''
    _sys.modules[__name__] = _importlib.import_module(_prefix + 'benchmark_nonlinear_setup')

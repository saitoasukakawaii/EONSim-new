"""Compatibility package for the first modular benchmark entrypoints."""
from pathlib import Path as _Path

# Also allow package imports of the canonical benchmark groups.
__path__.append(str(_Path(__file__).resolve().parents[2] / 'benchmarks'))

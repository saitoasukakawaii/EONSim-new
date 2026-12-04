# Opt-in performance benchmarks

The independent drivers here are not linked into EONSim and are not run by routine builds. Historical `scripts/benchmark_*.py` entry points for the three moved drivers remain compatible, including imports. Example:

```sh
python scripts/benchmarks/benchmark_nonlinear_setup.py --help
python scripts/benchmark_nonlinear_setup.py --help
```

- `benchmark_nonlinear_setup.py`: report overhead and fixed transient solver setup.
- `benchmark_pc_recipes.py`: direct/physics/quantity/hybrid fixed-problem comparison.
- `benchmark_foundations.py`: baseline serial/parallel measurements.

Other benchmark and profiling scripts remain at their historical paths for now, especially drivers whose source hash is part of archived evidence. Do not treat historical speedup or experimental options as a production default. Qualification requires the actual source, binary, numerical gates, matched resources and measurements.

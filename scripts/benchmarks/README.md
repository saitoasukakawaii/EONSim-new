# Compatibility benchmark entrypoints

The three first-stage modular benchmark paths remain valid CLI and import
aliases. Their only implementations now live under
[`benchmarks/solvers/`](../../benchmarks/solvers/).

- `benchmark_foundations.py`
- `benchmark_nonlinear_setup.py`
- `benchmark_pc_recipes.py`

The aliases preserve the historical top-level modules, including function
identity and monkeypatched module globals. See the complete
[entrypoint manifest](../../research/entrypoints.json) and
[benchmark layout](../../benchmarks/README.md).

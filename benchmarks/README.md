# Performance benchmarks and profiles

These are the canonical, opt-in Python performance drivers. They are separate
from the production libraries in `src/` and `include/eonsim/` and are not part
of a routine solver invocation.

| Directory | Actual driver responsibility |
|---|---|
| `kernels/` | Fluid COO/element-report overhead and paired FSI assembly measurements |
| `solvers/` | Baseline solves, nonlinear setup/report overhead, PC recipes and Schur/multistep profiles |
| `scaling/` | Bounded FSI block comparisons and explicit strong/weak scaling campaigns |

For example, from the repository root:

```sh
python3 benchmarks/kernels/benchmark_fsi_assembly.py --help
python3 benchmarks/solvers/benchmark_nonlinear_setup.py --help
python3 benchmarks/scaling/benchmark_fsi_block_scaling.py --help
```

The complete old-to-new mapping and each retained script's role are in
[`research/entrypoints.json`](../research/entrypoints.json). Historical
`scripts/benchmark_*.py` and `scripts/profile_*.py` commands and Python imports
remain supported. The three first-stage `scripts/benchmarks/` paths remain
aliases too. All implementations live here; aliases contain no measurements or
solver policy.

Forwarders preserve arguments, module globals, exceptions and exit status.
Their `__file__` points to the canonical implementation so new source hashes
identify the executed code. The existing physical checks, solver tolerances,
warmup/repetition order, failure receipts and resource limits are unchanged.
Recorded historical source hashes are not rewritten. As before, a study that
requires identical source identity rejects a resume after its code changes.

A benchmark is a measurement tool, not an algorithm qualification. Keep
default runtime behavior, explicitly selected and validated options, and
experimental combinations separate using the boundaries and evidence links in
[`research/README.md`](../research/README.md). A successful bounded run does not
establish mesh independence, multi-node scalability or a general speedup.

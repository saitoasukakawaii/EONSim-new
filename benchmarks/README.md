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
python3 benchmarks/solvers/benchmark_gpu.py --help
python3 benchmarks/solvers/benchmark_gpu_fsi.py --help
python3 benchmarks/scaling/benchmark_fsi_block_scaling.py --help
```

The [CUDA benchmark instructions](../docs/development/CUDA_COMPUTE.md) cover paired CPU/GPU runs with a Tet4 AIJ matrix or a generated Q3 Hex mesh. The scalar benchmark checks the original residual and every nodal value. The FSI benchmark rotates four combinations of CPU/GPU volume and solver work on the same generated VMS tube, with a host Schur preconditioner and two time steps.

Use `benchmark_gpu_fsi.py --schur` for a three-way [FSI Schur comparison](../docs/development/CUDA_SCHUR.md). The CPU reference, CUDA solver with host Schur and CUDA solver with device Schur use the same time steps, FGMRES restart, residual tolerances and binary outputs. `--keep-fields` retains all the VTUs. Comparison of every exported fluid and solid field runs outside the timed process. Give each experiment a new `--work` directory.

For a [paired SELL-C-σ measurement](../docs/development/CUDA_SELL.md), keep the reference fields with `--keep-fields` and pass that directory to `benchmark_gpu_fsi_sell.py --reference`. This uses one CUDA executable and alternates the two formats. It checks both against the same CPU history and all VTU fields. `verify_gpu_spmv` can also compare the actual GPU products on a retained PETSc AIJ matrix.

Add `--include-cpu-assembly` to the Schur comparison to time a fourth configuration with CPU element assembly and device Schur. Use a multiple of four rounds to balance all positions in the run order.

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

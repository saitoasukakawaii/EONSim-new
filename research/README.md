# Research experiments and qualification boundaries

`experiments/` owns the actual `study_*.py` implementations: temporal/spatial
studies, complete-cycle checks, checkpoint replay, phase sampling, transient
tails and analytic tube/wall reference studies. Run them explicitly with their
documented arguments; moving a study does not add it to routine builds or launch
new simulations.

```sh
python3 research/experiments/study_fsi_periodic.py --help
python3 research/experiments/study_fsi_time_accuracy.py --help
python3 research/experiments/study_lame_wall.py --help
```

Historical `scripts/study_*.py` entrypoints and import names remain supported.
Shared metrics, archive tools, external-format adapters and independent audits
remain in `scripts/`; the regression harness remains in `tests/`. These are real
shared dependencies of both studies and benchmark evidence, not alternative
solver implementations. [`entrypoints.json`](entrypoints.json) records every
relocation and retained top-level script role for CI path selection and tooling.

## Algorithm status is independent of script location

| Boundary | Meaning and evidence |
|---|---|
| Production default | Existing C++ defaults and case settings remain in `src/` and `include/eonsim/`. This separation changes no option, default, tolerance, equation or checkpoint protocol. See [current status](../docs/development/CURRENT_STATUS.md) and [dependency layers](../docs/architecture/L1_LAYERS_AND_DEPENDENCIES.md). |
| Validated optional | Explicit block PC, adaptive PC, RCR port PC, matrix-free and monolithic MG choices have existing validation for documented cases and compatible combinations. Preserve that scope; they are not promoted to defaults by moving a driver. See [block PC](../docs/development/FSI_BLOCK_PRECONDITIONER.md), [RCR](../docs/development/RCR_PORT_PRECONDITIONER.md), [monolithic MG](../docs/development/FSI_MONOLITHIC_MULTIGRID.md) and [saddle-point MG](../docs/development/FSI_SADDLE_POINT_MULTIGRID.md). |
| Experimental | Parameter studies and combinations beyond existing qualification remain research. Successful execution does not by itself establish temporal/spatial convergence, periodic steady state or performance superiority. Open gates and bounded evidence remain in [current status](../docs/development/CURRENT_STATUS.md) and [FSI-SCALABLE-10](../docs/development/FSI_SCALABLE_10.md). |
| Performance evidence | `benchmarks/` retains each driver's physical gates, true-residual checks, pinned binary/source identity, repetitions and resource scope. Timing claims remain specific to the tested cases and resources; follow [build and validation](../docs/development/BUILD_AND_VALIDATION.md). |

No directory or manifest entry disables an optional solver. Existing studies may
exercise both established and experimental choices; their original checks and
failure behavior remain authoritative. New artifacts identify canonical sources
under `experiments/` and `benchmarks/`. Existing receipts retain their original
paths and hashes, and source-identity checks continue to reject changed-code
resumes rather than silently accepting old evidence.

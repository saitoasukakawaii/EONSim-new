# ARCH-01: first behavior-preserving source separation

Baseline: 22c732039e16cc8ba6000b8262e6345537a32cd3 (PR #91). This change separates existing implementations, not numerical algorithms.

| Existing owner | Extracted responsibility |
| --- | --- |
| `src/core/config.cpp` | `boundary_waveforms.cpp`: periodic interpolation, flow and pressure evaluation, checkpoint signature |
| `src/algebra/nonlinear_system.cpp` | `solver_diagnostics.cpp/.hpp`: optional operator permutation oracle and read-only KSP tree diagnostics |
| `src/algebra/monolithic_fsi_mg.cpp` | `fsi_mg_options.cpp/.hpp`: hierarchy options, defaults and collective validation |
| `src/physics/fsi.cpp` | `fsi_output.cpp`, `fsi_output_stage.hpp`: field output and collective publication error handling |
| root `CMakeLists.txt` | `cmake/EONSimTests.cmake`, `cmake/EONSimTestLabels.cmake`: test registration and label policy |

Private headers remain next to implementations. Public headers, executable/library names, case files, default solvers and tolerances are unchanged. The four new translation units are registered in the original library. All CTest statements are relocated verbatim and included in root directory scope; no test is deleted. CI rules inherit the original source-path mappings, including the moved CMake fragments.

## Validation status

Static checks performed during generation: moved implementation bodies matched the original verbatim; the original CTest body is exactly reconstructible; existing selection rules and test lists were preserved and new paths inherit corresponding mappings. No C++ compile, CTest execution, MPI run or performance measurement has been performed for this commit at creation time. The PR must pass Release CI and targeted server regression before merging. Prior numerical evidence belongs to the baseline, not this change.

## Next bounded steps

After qualification, separate nonlinear field acceptance/workspace from SNES orchestration; split MG transfer/coarse space/hierarchy without changing data ownership or collective order; separate FSI RCR and assembly/state driver; then consider narrower CMake targets. Do not change matrix ordering, solver options, equations or accepted history as part of these moves. Keep algorithms and performance changes in independent PRs.

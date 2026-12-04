# ARCH-02–06: bounded source and build separation

Baseline `4d4fddd2e047c997e2cee6a02a28467bc145e553` (PR #93). Implementation `6dd366630de97e6105789e9f22c8ce933da3c652` plus benchmark organization and documentation in the same branch.

| Stage | Implemented boundary | Still open |
|---|---|---|
| ARCH-02 | FieldAcceptance, adaptive PC, linear policy and original-row/LU refinement are separately compiled private modules | Shared SNES/KSP callback and workspace lifecycle remain in nonlinear_system.cpp |
| ARCH-03 | Inlet profile, RCR residual/Jacobian enumeration and FSI assembly-plan construction extracted | Monolithic time/state driver and numerical assembly callbacks still in fsi.cpp |
| ARCH-04 | MG coarse-space candidates, transfer construction, energy minimization and pressure-pair audit separated from hierarchy | Hierarchy cycle, coarse solver and setup lifecycle remain in monolithic_fsi_mg.cpp |
| ARCH-05 | Named source groups and independent configuration OBJECT target (only YAML and build flags); public eonsim_core/eonsim unchanged | More granular solver/mesh/FEM target dependencies pending actual compile evidence |
| ARCH-06 | Three opt-in benchmark drivers moved to scripts/benchmarks; legacy paths/imports preserved; CLI/import smoke test added | Other evidence-bound benchmark drivers and optional solver experiment implementations unchanged |

## Verification contract

Preserve physical equations, numerical defaults, public headers, MPI collectives, COO contribution order and accepted-state/checkpoint semantics. Template port enumeration remains in a private header; non-template functions are compiled independently. No new dynamic dispatch or copy of a global field was added. The moved function bodies were compared mechanically before push; existing CI test lists remain unchanged and extracted paths inherit their rules. Benchmark bodies were compared after the repository-root adjustment; the new Python test exercises both entry points without starting MPI.

At creation: static extraction checks only. No Release build, CTest, MPI or performance benchmark has been run in this session. GitHub incremental CI must validate the exact PR head. Do not report all ARCH stages closed until the remaining boundaries and runtime evidence are addressed. The official pipe_3D numerical qualification is separate and not changed by this refactor.

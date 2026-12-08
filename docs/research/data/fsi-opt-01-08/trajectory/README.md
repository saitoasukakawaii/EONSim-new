# Compact assembled nHK/M94 trajectory

Release candidate source tree at `d7408b83fe0d9db78db6da70148e6a734dcdb460`, PETSc 3.23.7, two local MPI processes and one thread per process. The fixture uses the independently numbered slab meshes from `cases/fsi/generate_domains.py` at two subdivisions. Its matching interface keeps the generator's pressure and symmetry/support boundary tags. Both arms share the same HDF5 partition files (99 reduced unknowns and 2,464 matrix entries). Fluid rows on this small partition are owned by rank 0, while solid rows span both ranks.

The material, pressure, time coefficients, four field residual scales, and stopping thresholds come from `cases/fsi/official_pipe3d_validation_01.yaml`. They include nHK/M94, regular-Tet stabilization, pressure backflow, accepted-geometry mesh elasticity and the distinct generalized-alpha endpoint maps at spectral radius 0.5. The geometry and boundary supports are specific to these slabs. The measurements cover the generated case only.

The direct arm uses SuperLU_DIST. The iterative arm uses the production physics recipe to select a multiplicative fluid/solid/mesh split with full fluid Schur factorization and a nodal pressure approximation. Its outer FGMRES uses a right preconditioner, unpreconditioned norm, restart 30, maximum 100 iterations and absolute/relative tolerances `1e-12`/`1e-8`. These are the outer controls and solver family in the [official first-system replay](../../fsi-validation-01/frozen-851-853-independent.json). The four GAMG leaves here have two levels each. Official replay 853 used 4/3/4/4 on velocity/pressure/solid/mesh.

Each solver starts from rest for each run length. The two solvers accept the same times, with positive stage/endpoint Jacobians, second-order startup and zero retries. The driver verifies all four nonlinear field tests after every accepted step and checks every original-operator residual reported by the solver against `max(1e-12,1e-8*||b||_2)`. It reads distributed VTUs at every accepted endpoint, checks duplicate active node values on partition boundaries and compares nine physical fields by domain and global mesh node ID. For each field it requires RMS difference at most `1e-12 + 1e-8*RMS(direct)`.

| Fixed steps | Final time | Newton corrections per arm | FGMRES iterations | Largest relative field L2 difference |
|---:|---:|---:|---:|---:|
| 4 | 0.0004 | 9 | 90 | 3.25e-10 |
| 20 | 0.002 | 41 | 431 | 1.01e-9 |
| 80 | 0.008 | 161 | 1,704 | 1.58e-9 |

The peak 80-step difference is fluid algorithmic acceleration at step 26. The largest iterative true-residual fraction of its limit is 0.976057. FGMRES used 7 to 11 iterations per Newton correction. The direct result provides the comparison trajectory at the same discretization and tolerances.

From the repository root, activate the locked Release environment and run

```sh
python docs/research/data/fsi-opt-01-08/trajectory/run.py \
    --executable build/release/eonsim --mpiexec "$(command -v mpiexec)" \
    --work /tmp/eonsim-compact-trajectory
```

The work directory receives both meshes, the prepared partitions, six solver logs, native output, [results.json](results.json) and [per-step.csv](per-step.csv). The ledger gives every linear iteration count, the largest true-residual fraction per step and each of the nine field differences on the 80-step runs. Wall-clock performance and spatial convergence were outside this experiment.

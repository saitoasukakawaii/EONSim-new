# Official pipe_3D assembled iterative run

The audited lumen and wall inputs contain 53,297 global nodes and 289,925 cells. The constrained system has 288,326 unknowns and 20,144,546 nonzeros. The official case starts at zero and advances generalized-alpha at fixed `dt=1e-4`, `rho_infinity=0.5` with the nHK/M94 solid, elastic mesh, and backflow terms enabled. The phase and numerical records come from accepted time steps on one local Linux machine with eight MPI processes, one thread each. [Official case](../../../../../cases/fsi/official_pipe3d_validation_01.yaml) · [Mesh identity and conversion](../../fsi-validation-01/README.md)

The executable was a Release build with PETSc 3.23.7 and Open MPI 5.0.8. Its SHA-256 was `0cba7f6e4f7d6dcd56d0e1c4ff7bc456bfabe62c9109f5b2fe445608203da732`, corresponding to production tree `fcd93b04dea6e16af018cc0e4ab05c8415238a4c`. This also identifies the executable used for the coarse-space tests. VTUs are published for every fluid and wall endpoint. The launcher supplies no checkpoint prefix. [Build evidence](../coarse/results.json)

The baseline uses assembled right-preconditioned FGMRES with the physics split and nodal pressure Schur approximation. Each successful correction must meet `||J δ − b||₂ <= max(1e-12, 1e-8 ||b||₂)` on the current constrained operator, with 100 Krylov iterations available. The reader checks all four nonlinear field and constraint gates, positive geometry Jacobians, fixed endpoint and stage times, solver reasons, and per-correction accounting. Phase times refer to rank zero and cover the accepted loop. Inner assembly, Schur and linear timers can overlap. Summed per-process memory peaks can occur at different instants. These runs use endpoint field output and diagnostic printing.

Run the following commands inside the repository with the official audited case beside its lumen and wall Gmsh files. Use an empty work directory per run. The optional `--reserve-gib` monitors local Linux host memory during the child process. The executions recorded here used a 1.4 GiB remaining-memory floor.

```sh
runner=docs/research/data/fsi-opt-09-13/official/pilot.py
python "$runner" --exe "$EONSIM" --case "$OFFICIAL_CASE" --mpiexec "$MPIEXEC" \
  --ranks 8 --steps 80 --work "$WORK/eighty" --reserve-gib 1.4
python "$runner" --exe "$EONSIM" --case "$OFFICIAL_CASE" --mpiexec "$MPIEXEC" \
  --ranks 8 --steps 4 --tuned --work "$WORK/tuned-four" --reserve-gib 1.4 \
  --partition "$WORK/eighty/part" --reference "$WORK/eighty"
```

The second command enables four retained correction vectors, an adaptive PC probe every fourth reuse opportunity, and a maximum of eight reuses. It requires matching binary, mesh manifest and partition files and computes nine native field differences by global node at every common endpoint.

An independent one-step run produced three Newton corrections and 147 Krylov iterations. The first evidence parser expected integer text for MatInfo and rejected `2.01445e+07` after the solver exited successfully. The corrected reader accepts the legacy six-significant-digit spelling for the known topology and verified the retained original stdout and CSV. [One-step receipt](first-step.json) · [Audit code](audit.py)

## Continuous official baseline

All windows below start at zero and share one trajectory. The four and twenty-step rows represent prefixes. Every successful correction met its original true-residual bound and every physical field passed the nonlinear acceptance, with positive fluid and solid Jacobians at the evaluation stage and endpoint.

| Steps | Newton corrections | Krylov iterations | Iterations per correction | Largest residual / gate | Rank-zero accepted loop |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 3 | 147 | 43–57 | 0.953819 | 7.33 s |
| 4 | 12 | 611 | 43–59 | 0.978160 | 27.16 s |
| 20 | 60 | 3,309 | 43–69 | 0.999566 | 175.67 s |
| 80 | 240 | 13,946 | 43–69 | 0.999860 | 696.66 s |

The maximum observed process peak RSS was 433,672,192 bytes. The final step landed at `t=0.008` with the available binary64 increment `9.9999999999999395e-05`. The initial receipt parser expected the literal timestep for that last increment. The corrected audit verifies exact equality with `min(dt, end_time − previous_accepted_time)` in the original CSV, and preserves the original linear and field tolerances. The solver exited successfully, and the rank-zero loop timings were retained. The launcher's elapsed wall time and minimum host memory sample were lost when the original parser exited.

[Input, partition, binary hashes and window summaries](eighty.json) · [Step and memory measurements](eighty-steps.csv) · [All 240 original-equation checks](eighty-corrections.csv) · [All 320 nonlinear field checks](eighty-fields.csv)

## Matched four-step OPT-10 and OPT-13 run

The opt-in arm reused the same executable and the byte-identical eight-rank HDF5 partitions. Both arms accepted 12 Newton corrections. The new policy used 648 Krylov iterations (43–62 per correction), compared with 611 in the baseline prefix (43–59). It reused 11 correction-space projections and evaluated 202 scalar products in 87 batched calls. Thirteen distributed vectors were created for recycling across the four steps. The adaptive PC sampled and refreshed three times and deferred nine matrix scans while reusing the numerical PC nine times.

All 36 endpoint field comparisons passed the mixed nodewise-vector norm screening bound. The largest relative L2 difference, `4.32916e-10`, occurred in the fluid mesh algorithmic acceleration at step 4. Every original-equation correction met its linear bound, with a largest residual-to-gate ratio of 0.989744. Both arms completed with zero failed KSP attempts. The observed accepted-loop time was 22.94 s in the tuned run and 27.16 s in the baseline prefix. These are individual, sequential measurements on a shared host.

[Startup, native field comparison and binary/partition hashes](tuned-four.json) · [Policy counts, timers and geometry per step](tuned-four-steps.csv) · [Linear corrections](tuned-four-corrections.csv) · [Nonlinear fields](tuned-four-fields.csv)

## Repeated four-step timing

Three additional pairs started new MPI processes and fresh solvers on the same eight ranks with the identical executable, partitions, solver flags and output cadence recorded above. Only the recycling and adaptive PC options changed between arms. The order alternated and filesystem caches were left in place. All six jobs finished before reading their VTUs for comparison. The time in the wall columns includes MPI startup, the solution and output through process exit, using the prepared partitions.

| Pair | Order | Baseline loop (s) | Tuned loop (s) | Baseline wall (s) | Tuned wall (s) |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 | Baseline, tuned | 24.54 | 25.30 | 26.91 | 27.27 |
| 2 | Tuned, baseline | 25.06 | 23.06 | 26.51 | 24.84 |
| 3 | Baseline, tuned | 23.45 | 22.15 | 25.19 | 23.62 |

The median paired tuned/baseline ratio was 0.94476 for the accepted loop (range 0.92007–1.03108) and 0.93789 for startup-inclusive wall time (range 0.93728–1.01347). The tuned arm was slower in the first pair. Every baseline used 611 Krylov iterations and every tuned arm used 648. Each accepted 12 Newton corrections. All 108 native field comparisons passed, with a maximum relative L2 difference of about `4.33e-10`.

```sh
python docs/research/data/fsi-opt-09-13/official/paired.py \
  --exe "$EONSIM" --case "$OFFICIAL_CASE" --mpiexec "$MPIEXEC" --ranks 8 \
  --partition "$WORK/eighty/part" --work "$WORK/repeated" --reserve-gib 1.4
```

[Six individual numeric and timing receipts, input hashes and paired ratios](paired.json) · [Alternating run and audit driver](paired.py)

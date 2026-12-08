# Official pipe trajectory compared with the historical direct run

The 8-rank iterative run and the historical 32-rank direct run each accepted all 80 endpoints through `t=0.008`. All 61 native physical observables per step passed the mixed comparison. The largest normalized difference was 0.03156 of the allowance. All three interface jumps were zero on 7,294 nodes throughout. The 330,018 archived pressure cut-vertex values differed by at most `1.630e-9` in native pressure units. The three section means first reached 1,000 on steps 1, 21 and 35 in both runs. [Summary](results.json) · [Per-step results](per-step.csv) · [Per-quantity maxima and original values](per-quantity.csv)

One of the 19 solver-CSV diagnostics exceeded its declared absolute screen at steps 13, 51, 64 and 80. The largest difference in net interface/body power was `1.6670674e-7` at step 64, with exchanged power `4.2054050e6`. Their ratio is `3.9641e-14`. Every other compared CSV diagnostic stayed inside its allowance. The driver writes all receipts, records the historical comparison status as `failed`, and returns exit code 1. The solver's 240 accepted Newton corrections have their own original-equation residual and field-acceptance records. [Four exceedances with both power operands](csv-exceedances.json) · [Solver trajectory driver](../official/pilot.py)

Run `compare.py` after `../official/pilot.py`. It reads the current PVD/VTU and trajectory CSV and reuses the FSI-VAL-01 native mesh and field reader. From the repository root, with NumPy installed:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python docs/research/data/fsi-opt-09-13/official-comparison/compare.py \
  --official-case /path/to/svFSI-Tests/07-fsi/ale/03-pipe_3D \
  --run /path/to/pilot/eighty --first-step-repeat /path/to/pilot/one --ranks 8 --through 80 --output /path/to/comparison
```

The reference is the 32-rank EONSim direct trajectory from jobs 848, 850, 852 and 854. The historical field-comparison package calls this series `candidate`. It contains the evaluated direct observables, cut geometry and cut-vertex pressure values. The signed per-step direct receipts also contain the native interface maxima. The solver CSVs are indexed by physical step. [Historical comparison and definitions](../../fsi-validation-01/field-comparison/README.md) · [Per-step direct receipts](../../fsi-validation-01/trajectory/steps)

At every endpoint the driver checks the clocks, compares the solver CSV, registers both domains on the official mesh, checks shared-node agreement and matches the full Tet4 connectivity. It then integrates domain volumes and extrema of the volume ratio, surface areas, mean pressures, outward flow, relative swept volumes, pressure/viscous traction resultants and displacement and speed diagnostics. The three interface jumps must be exactly zero over all 7,294 matched nodes. The reference planes are `Z=1,5,9` in native units. The current and archived reference-plane triangulations must be identical before comparing pressure at each available cut vertex. At steps 2 and 3 only the three area means are archived. Pressure first-arrival steps use the same 1,000-native-unit threshold as the original report.

The per-value comparison is `abs(iterative - direct) <= 1e-9 + 1e-8 * abs(direct)` in each observable's native units. The trajectory CSV body- and power-balance absolute floors are `1e-8` and `1e-7` respectively for these differences of nearly cancelling resultants. The schedule absolute tolerance is `1e-14`. The reported ratios divide the absolute difference by its allowance. Newton counts are recorded for both runs. Each solver's actual equation and termination checks are in its own receipt.

The stored direct cut pressures support a pointwise comparison on three sections. The remaining native quantities support comparisons of physical integrals, extrema and interface conditions. Full nodal direct or svFSI solution vectors would be required for a new six-field volume and interface difference norm.

With an independent iterative cold-start directory, the optional first-step comparison integrates all six field differences using the consistent physical mass matrices. Its reference is the independently launched one-step iterative simulation. [Six-field cold-start result](cold-start.json)

The exact PR #111 baseline executable, verified against its committed SHA-256, also exceeded the diagnostic's fixed screen at step 13. On the same eight partition files the first 12 steps passed for both versions. At step 13 the historical direct net power was zero, the PR #111 iterative net power was `−1.2293458e-7` and the current iterative net power was `−1.2852252e-7`. The difference between iterative builds was `5.5879354e-9`. All 39 PR #111 linear corrections and all 52 final field checks passed over the 13-step repeat. Step 13's maximum relative consistent-mass difference across the six fields between these two iterative runs was `4.429e-15`. The baseline attribution window ends at step 13. [Paired power values, field metrics and hashes](baseline-attribution.json)

To repeat, run the following in a NumPy-enabled Python environment with the locked PETSc/MPI runtime available. The candidate directory supplies the 80-step input and partition identities and the unchanged comparison endpoint. The baseline work directory must be new, or use `--existing` on the recorded output to repeat only the audit.

```sh
python baseline_attribution.py --baseline /path/to/pr111/eonsim \
  --case /path/to/gmsh/case.yaml --official-case /path/to/03-pipe_3D \
  --candidate /path/to/pilot/eighty --mpiexec /path/to/mpiexec \
  --work /path/to/new-baseline-run --output baseline-attribution.json
```

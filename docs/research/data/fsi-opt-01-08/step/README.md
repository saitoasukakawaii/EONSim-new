# FSI step storage and output qualification

Two Linux Release executables from the PETSc 3.23.7 lock used the same prepared partition for each comparison. Both ran on two local MPI ranks with one thread per rank, assembled operators and SuperLU_DIST. The two generated Tet4 cases used four fixed steps of 0.01. The matching dual-domain case used the svFSI wall time map with generalized-alpha and spectral radius 0.5. The single logical mesh case used its reflected physical solid domain and BDF2 with a BE start.

| Executable | Revision with the production sources | SHA256 of measured executable |
|---|---|---|
| Baseline | `0a8adf1708a11451c4d78ae5daf58d4119f123be` | `10b37f0f869f8699cba4a3bb8d5604aca157553d0f65481a539b79ecef0b125b` |
| Candidate | `a2b97723baaa2cd84f2d1c694fa699eca0811473` | `0fdc22f7d13dcbb09ae6009486934de359bcb0d3cb030449b3587aed2abfc5fb` |

After the partition preparation change, the complete comparison was repeated against the same baseline using the candidate executable SHA256 `fbbc8a4b09fb4cfc8827e28f3a157f48a6ec57cfeebcb44a5b4d22e8d1272986` from the production tree in `d7408b83`. The generated comparison JSON was byte-identical.

Each case ran continuously, stopped at step 2, restarted from its own executable's step 2 checkpoint, and restarted from the other executable's checkpoint in both directions. The candidate and baseline produced byte-identical outputs for every paired file in this table. The pressure-face histories contain both stage and endpoint samples.

| Paired output files across both cases | Count | Checked contents |
|---|---:|---|
| ASCII VTU pieces including compact boundaries | 224 | 12,726 coordinate values, 28,700 connectivity/offset/type values, 53,844 point-data values and 10,388 cell-data values |
| PVTU and PVD | 112 and 16 | Field declarations, pieces and time-series entries |
| CSV histories | 16 | 40 rows, 880 numeric values including time, normal traction, force and pressure |
| HDF5 checkpoint rank files on the continuous runs | 16 | 168 datasets and 10,588 entries across both ranks at every step, exactly equal in `h5diff`; generation manifests also matched |

The runner also compared 224 volume and boundary pieces from resumed steps and final return values with continuous snapshots. Another 48 piece comparisons exercised final return with periodic snapshots disabled, both within each executable and across versions. These counts include repeated comparisons of the same final states for different purposes. Full per-case field counts are in [comparison.json](comparison.json).

### Reproduction

With the same PETSc Release environment active, set `baseline_source` and `candidate_source` to the corresponding checkout paths and use a fresh working directory. The runner requires Python 3, MPI, `h5diff` and `h5dump`. It stores solver logs and a detailed comparison in that directory.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python "$candidate_source/docs/research/data/fsi-opt-01-08/step/compare.py" \
  --source "$candidate_source" --baseline "$baseline_source/build/release/eonsim" \
  --candidate "$candidate_source/build/release/eonsim" --work "$(mktemp -d)"
```

### BDF2 reference-vector microbenchmark

For a synthetic contiguous array of 288,326 doubles, one warm-up was followed by 200 calls with fixed BDF2 coefficients and perturbed input. The baseline returned a new reference vector on each call; the candidate wrote to a previously allocated vector. On the shared runner, four measurements per executable used the same pinned logical CPU. Counting C++ allocations in the measured region gave 200 per baseline run and zero per candidate run. Every run produced checksum 201.50299072265625. Median time for 200 calls was 36.749 ms baseline and 19.454 ms candidate. These timings cover only the reference-vector loop. [Recorded measurements](history_reference.csv)

```sh
driver="$candidate_source/docs/research/data/fsi-opt-01-08/step/history_reference.cpp"
bench_dir=$(mktemp -d)
"$CXX" -std=c++17 -O3 -I"$baseline_source/include" "$driver" -o "$bench_dir/baseline"
"$CXX" -std=c++17 -O3 -DREUSE -I"$candidate_source/include" "$driver" -o "$bench_dir/candidate"
for variant in baseline candidate candidate baseline baseline candidate candidate baseline; do
    taskset -c "$logical_cpu" "$bench_dir/$variant"
done
```

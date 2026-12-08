# OPT-02 transfer halo microbenchmark

The executable links the production `gather_candidates` from each source revision. Each rank requests the same number of columns from a rectangular matrix layout. The last rank owns no columns. Every retrieved double and optional tag is checked against a deterministic global-column formula. A separate untimed exchange also gives one rank zero requests.

A single Linux x86-64 worker reported an AMD EPYC 9V74 80-Core Processor through `/proc/cpuinfo`. Its process affinity allowed nine logical CPUs. The measurements used PETSc 3.23.7 real double, GCC 15.3.0, Open MPI 5.0.8, one thread per rank, and no MPI binding. The worker's hwloc topology warning is retained in the raw logs. These are shared-runner measurements.

Each process ran three warmups followed by 35 calls per variant. The time includes the allocation, communication graph setup, candidate/tag exchange and disposal. Each sample reports the slowest rank's mean milliseconds per call. The table gives medians of three independent samples executed in AB, BA, AB order. There are 4,096 coarse columns per nonempty owner and 1,536 requests per rank.

| Local MPI ranks | Tags | Baseline ms | Candidate ms |
|---:|:---:|---:|---:|
| 2 | no | 0.379583 | 0.118952 |
| 2 | yes | 0.402803 | 0.126070 |
| 4 | no | 0.937298 | 0.163696 |
| 4 | yes | 0.876185 | 0.187236 |

All 12 process launches completed with exit status 0. Both tag configurations passed the exact-value checks. Full nonlinear solves, preconditioner setup time and multi-node behavior require separate measurements.

To reproduce under the Linux Release environment, run the following from a checkout containing both Git revisions. The second argument can be `HEAD` after squash merge.

```sh
bash docs/research/data/fsi-opt-01-08/transfer/run.sh \
  0a8adf1708a11451c4d78ae5daf58d4119f123be \
  99b628895dda98c3131fd46346ff5ed6bad57f05
```

[2-rank raw output](mpi2.log) · [4-rank raw output](mpi4.log) · [benchmark](bench.cpp)

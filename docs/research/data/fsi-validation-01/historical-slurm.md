# FSI-VAL-01 Slurm 历史运行收据

2026-12-07，通过 SSH 在本人项目内只读核查。以下路径相对于 /home/shuoxing/workspace/fsi-benchmark-01-sol-evidence。历史作业均在 2026-12-02 的 debug/node01。退出码来自 sacct，步数来自实际日志或结果文件。参考组终步来自落盘文件和求解日志。

| Job | Slurm / 耗时 | 路径 | 结果 |
| --- | --- | --- | --- |
| 772 | COMPLETED 0:0 / 08:29 | official-pipe3d-bound.3ft7xbS0 | svFSI 基准，result_080.vtu，原始包 baseline-772-receipts.tar.gz，output-integrity.json |
| 779 | COMPLETED 0:0 / 11:31 | svfsi-772-reference-A.dHUMkysY | result_080.vtu，trajectory.json |
| 780 | COMPLETED 0:0 / 19:42 | svfsi-772-reference-B.4Dsd0oLS | result_160.vtu，trajectory.json |
| 785 | COMPLETED 0:0 / 01:04 | svfsi-772-reference-Aprime.iYcOA4vs | result_008.vtu，Aprime-short-window.json |
| 787 | COMPLETED 0:0 / 00:27 | d3fc827-candidate.LEbZsV8m | Release 构建，release-evidence.sha256 |
| 788 | FAILED 1:0 / 06:10 | d3fc827-candidate.LEbZsV8m/run-superlu-dist | 0 步，DIVERGED_MAX_IT (20) |
| 789 | FAILED 1:0 / 05:42 | d3fc827-candidate.LEbZsV8m/run-superlu-dist-basic-additive | 0 步，DIVERGED_MAX_IT (20) |
| 790 | COMPLETED 0:0 / 04:53 | svfsi-772-reference-C.ULeCTEcI | result_032.vtu，C-native-audit.json |
| 792 | FAILED 1:0 / 03:53 | d3fc827-candidate.LEbZsV8m/run-mumps-l2-coo | 0 步，DIVERGED_MAX_IT (20) |
| 794 | FAILED 1:0 / 01:19 | d3fc827-candidate.LEbZsV8m/diagnostic-field-gate.N9zUFC4f | 0 步，结构字段验收失败 (SNES reason=5) |
| 795 | COMPLETED 0:0 / 00:23 | ad02a929-candidate.1pQFzsed | Release 构建，release-evidence.sha256、hyperelastic-ctest.log |
| 796 | COMPLETED 0:0 / 01:05:30 | ad02a929-candidate.1pQFzsed/run-superlu-dist | 80 个接受步，t=0.008，status=success，run.exit=0 |

796 的 CSV、stdout 和流体/固体 PVD 相互吻合。以只读方式重放 797 的收集器，将 dt 的浮点精确比较换成绝对容差 1e-14。第 80 步记录的 dt 为 9.9999999999999395e-05，输入文件规定 dt=1e-4。检查通过了 80 步的字段接受标志和约束阈值，并解析了每步每域 32 个体积文件。每步流体 204705 单元、固体 85220 单元，每域 2560 个 rank 体积文件。全程 endpoint 最小 Jacobian 为流体 0.9551099909026585、固体 0.9979917519797831。第 80 步为 3 次 Newton，求解器记录残量 7.4685628267223935e-10。797 原始收集器在 Python 第 26 行断言失败，没有走到写入候选原始输出 SHA 清单与打包的步骤。独立原方程残量、所有场值有限性及 checkpoint 资格仍待复核。

## 身份和环境

- 796 候选交接身份 ad02a929e07374288fbfa9aae12a60c5b3471b32，tree a2548e7890c553478df73dc874cea5eb5a7ebe41，候选基底 d3fc827af05eaf4a67ce73332bbf8bbeafac006e。交接记录同时给出 git_parent 577625c5ebf97d73ccf13d42beaeb3757379f8c7。保留 source-identity.json、handoff-identity.json、source-delta.tar.gz 与 overlay，源码身份以交接记录为据。
- 796 使用 GCC 11.5.0、CMake 3.25.1、Open MPI 4.1.8、PETSc 3.23.7 arch-linux-c-opt、OpenBLAS 0.3.29、SuperLU_DIST 9.1.0、HDF5 1.14.3。Release，32 ranks，每 rank 1 CPU，按 core 映射和绑定，OMP/OpenBLAS/MKL 线程数均为 1，时限 8 小时，无显式内存请求。绑定、实际命令和资源记录在 solver.stderr、launch-command.txt、slurm-job.txt、time.log。
- 772 使用 Intel MPI 2021.5，实际固定源码身份和依赖见 input.commit、solver.commit、build-origin.txt、elf.log、environment.log。779/780/785/790 的 solver.sha256 均记录同一 svFSI 二进制 SHA-256 cece46d013002e20e03b68db88a0d596a75d5568b0f62d30ec7c7d6ae1dcfa26，各自保留 environment.log、run.sbatch、inputs.sha256 和 raw-outputs.sha256。
- 历史 d3fc827 的 ELF 记录 SHA-256 71f6f6f8e19c0eef4074082cc093af6deff13ef1fb40f9a638ea314b53fa2068。794 的拒收详情在该诊断目录 solver.stderr。

## 796 SHA-256

```text
68101759b40244c511bc284c45dd8e43542354035f3a625fefdeb155b4589f41  build-release/eonsim
94cac6cffbeff687c45b8e89c71526e95aa668ca95139a364846a2d62d56f693  candidate.sbatch
b31bcf76184eb3a0357807ba2e8e9397f038588195d34875b09f4e90ab441d41  handoff-identity.json
c1ab5589ab7e37a195559a5df894f868e0e4e1bddf4b1fe45bf5ddc70387b3cc  source-identity.json
b73ca294c2e153a03d69c708c1a9c3815d8ad3e6de534c85a0623602a96dcf23  partition.sha256
dddced54d01fd8b221caf57146cd0b77de63e5c7163bd08efb47c86e090dc498  run-superlu-dist/solver.stdout
8fbd880de53705e3b340138bce424fdfdbeea4cf043c532fb1c5c8bf3927312f  run-superlu-dist/solver.stderr
5077d5df1a81cc82ffc1f2e7af9b700107742014945c15766fab0a80771c0da6  run-superlu-dist/eonsim_pipe3d.csv
874a9774cff76cf11f067fb6ae12eab9fa865d05677aa302876d60c51afba815  run-superlu-dist/eonsim_pipe3d.pvd
acb475da821f28a514755802afdc79d433ca0adc83f34c0af37f7c2429b6e35e  run-superlu-dist/eonsim_pipe3d_solid.pvd
af69ce2bfb9f21beb19eedf65538c9baa2989ef04222f70a160ad1f7ed689a01  run-superlu-dist/slurm-job.txt
03dcf5f4bdc8c95c396a433bf9b59cb631c1ea9380e4f0255b50ba23e6676971  run-superlu-dist/official_pipe3d_comparison.yaml
e38befa2d4016443d02191d56a91471c6ce249c24d477a324cad2a5171e78c7a  run-superlu-dist/lumen.msh
cd56f7f26ace3fc7d95a0f056cc942a3e457a90ec3d95ec831ad91de17bb22a6  run-superlu-dist/wall.msh
8790b1453cbfcb7bceb71d9e2f450b906ccbe1a7038ffdbf08218620db62d1e0  run-superlu-dist/official_mesh_maps.npz
```

## 定向计算准备

先复用 796 原始结果完成独立验收。新分支 Release 二进制及其源码 SHA 由协调器锁定后，使用 796 的 32-rank SuperLU_DIST 配置做 1 步控制组，仅调整新运行目录的 steps，固定 dt、原始网格、分区和物理参数，保留首步原始残量与诊断。按 1 → 4 → 20 → 80 的验收门槛递进。核查时 debug/node01 有 128 CPU 且空闲，共享文件系统仅余约 23 GiB（99% 已用），796 原始目录约 3.4 GiB。提交前重新核查可用内存、磁盘配额和队列。当前没有对历史目录或分支写入，也没有提交新作业。

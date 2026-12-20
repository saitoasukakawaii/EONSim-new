---
title: "让求解进度适合终端阅读，同时保留批处理日志"
description: "用瞬态流体和弹性 FSI 算例检查日志格式、MPI 伪终端和缩步重试。"
contentStatus: draft
taskId: "SOLVER-CONSOLE"
pullRequest: ""
baseCommit: "ae1aa61"
resultCommit: "afb5f21"
date: "2026-12-20"
---

# 让求解进度适合终端阅读，同时保留批处理日志

## 一步计算要看什么

运行 `cases/fsi/elastic.yaml` 时，原来十条 `fsi_step` 记录每行有 545 至 576 个字符。在窄终端里，上一行末尾的残差很难与下一行对齐。把步长、迭代次数、残差、位移和力放在固定列，能直接看出哪一步变慢或出现异常。

脚本的需求不同。`tests/verify_fluid_time.py` 读取时间阶数和重试轨迹，`benchmarks/kernels/benchmark_fsi_assembly.py` 按步骤配对求解器与 FSI 记录。这些消费者需要完整字段及原始数值精度。

## 实现与使用

提交 `0fded33` 在 `src/main.cpp` 解析 `-log_format auto|table|kv` 与 `-log_interval N`。日常直接运行时，终端显示简表，管道和文件保留键值记录。批处理程序可指定 `kv`，需要阅读 MPI 作业日志时可指定 `table`。

```bash
./build/release/eonsim -case cases/fsi/elastic.yaml -log_format table -log_interval 4
```

`src/core/solve_log.hpp` 从已接受的时钟读取步号和时间。积分器传入本步实际步长。事件截步、失败回退和重启都可能让实际步号偏离输入的 `steps`，所以表头给出目标时间，采样保留本轮第一个已接受状态和实际末步。重试提示独立于采样。计时列表示 rank 0 从进入时间循环开始的累计墙钟时间。

`src/physics/fsi.cpp` 区分末端位移与广义 α 方法的阶段流体力。`src/algebra/nonlinear_system.cpp` 保留原来的各场验收和失败详情。简表中的非线性残差来自施加约束后的向量二范数，逐场阈值和线性诊断可通过 `-solver_report`、`-linear_report` 查询。

## 为什么不能只检查终端类型

首次回归时，Open MPI 即使在外层捕获标准输出的情况下，也可能给进程分配伪终端。在本地执行 `mpiexec -n 1` 和 `-n 2` 都观察到 `isatty(1)` 返回真。实现先在 MPI 初始化前检查常用启动器变量，再结合进程总数选择自动模式。多进程统一使用键值格式，强制简表时由 rank 0 输出。遇到不常见的单进程启动器，脚本可显式传入 `-log_format kv`。

## 验证记录

在锁定的 PETSc 3.23.7 Release 环境中运行 `ctest --test-dir build/release -R '^(console_output|case_schema)$' --output-on-failure` 可复核主要契约。该组测试包含在本地复测记录 `build/console-last.log` 中。以下文件是本地验证产物，未随源码提交。

| 检查 | 实测结果 | 证据位置 |
|---|---|---|
| 串行流体与弹性 FSI，各 10 步 | 重定向日志与改动前逐字节一致，简表运行的最终 VTU 与改动前逐字节一致 | `results/console/{transient,elastic}.{original,kv,table}.log` 和本地 `cmp` 对照 |
| 双域弹性 FSI，2 个 MPI 进程，间隔 2 | 只有一个表头，显示第 1、2、4、5 步和两份 PVTU 路径 | `results/console/mpi.table.log` |
| 采用 `tests/verify_time_retry.py` 的缩步设置，间隔 10000 | 5 次重试均可见，首步步长 0.00125，第 32 步到达 0.04 | `results/console/retry.table.log` |
| 同时传入 `-schema` 和日志选项 | 导出的 JSON 与旧版逐字节一致，未混入 PETSc 未用选项警告 | `tests/verify_console.py`、`results/console/schema.log` |

## 2026-12-20 复查日志可信度

`ca441bc` 调整了输出和诊断路径。下列文件位于本地 `results/console-review/`，回归入口为 `tests/verify_console.py`。

| 复现步骤 | 现象与处理 | 对照文件 |
|---|---|---|
| 刚体步长依次为 1、1e-8、1e-8、1，目标时间为 2 | 旧表连续三行显示 1。新表显示 1、1.00000001 和 1.00000002，时间列随数值加宽 | `before-close.log`、`close.log` |
| FSI 设置 `-snes_max_it 0` | 标明 `DIVERGED_MAX_IT`、失败步号、最后接受时间、尝试步长和重试次数。缩步算例中的 5 次重试仍全部可见 | `failed.log`、`retry.log` |
| 对瞬态流体设置 `-stop_after 2` | 物理时间 0.1 早于目标 0.5，明确标记人为停步 | `stop.log` |
| PETSc 的 `-log_view` 指向不存在的目录 | 旧表先打印成功。现在主程序在 PETSc 成功收尾后才写出成功标记。标准输出写入 `/dev/full` 也会失败退出 | `before-finalize.log`、`finalize.log`、`finalize-kv.log`、`table-full.log` |
| 对 ALE shear 开启 `-ksp_converged_reason` | 流体无需线性迭代，网格延拓用了 7 次。新表把接受步的两项分列为 `KSP` 和 `MeshKSP`，不累计初始化和失败尝试 | `before-ale.log`、`ale2-after.log` |

FSI 的 `Fluid Fx` 是带符号的流体力 x 分量。广义 α 表头采用 `Stage Fx`，提醒读者力和步末位移的评价时刻可能不同。需要准确评价时间时可查 `kv` 的 `evaluation_time`。独立标量界面的能量列使用 `Diffusion energy`。

先判断采样再格式化，复用一行缓冲区，数值转换使用 `std::to_chars`。ALE 在更新历史、验证网格和写检查点后，按全体进程一致的步号跳过未显示步的误差统计。在同一次最大值归约中传入速度误差、网格误差和最小体积的相反数，随后恢复体积的符号。按代码路径计，5 步、间隔 3 时，这组诊断的 `MPI_Allreduce` 从 15 次降到 3 次。网格合法性检查仍逐步执行。简表还省去二维标量的独立阶段平衡积分及高阶 Hex 的存储统计。

## 启动环境对 FSI 的影响

首次在未加载实验环境的 WSL 里复核程序时，弹性 FSI 的 VTU 在速度字段末位出现差异。新旧程序都能复现。仅设置 `OPENBLAS_NUM_THREADS=1` 时，采样 `/proc/<pid>/status` 仍看到多达 26 个进程线程。仅在启动前设置 `OMP_NUM_THREADS=1` 即恢复了与单线程基准完全一致的两份 VTU。线程采样包括 MPI 辅助线程。见 `env-trials.log`。

此前应用在 `main` 内补写环境变量，无法保证已初始化的 OpenMP 运行时会采用新值。`afb5f21` 在启用 OpenMP 且用户未设置 `OMP_NUM_THREADS` 时调用 `omp_set_num_threads(1)`。简表通过 `omp_get_max_threads()` 显示 rank 0 的默认值。显式指定 2 的测试仍显示 2，`-fsi_threads` 控制的单元装配区域保留其显式设置。

在 WSL 的构建目录内分别运行基线和新版。以下命令仅保留 HOME 和系统 PATH，使用可执行文件已有的动态库搜索路径。

```sh
env -i HOME="$HOME" PATH=/usr/bin:/bin ./build/release/eonsim \
  -case cases/fsi/elastic.yaml -output /tmp/elastic-review.vtu -log_format table -log_interval 4
```

每版预热一次，交错计时 3 次。整进程中位数由 5.156 s 降至 1.327 s，从读取算例到写完结果的中位数由 3.563 s 降至 0.021 s。相对显式单线程基准，旧版 3 轮中流体和固体节点字段的最大绝对差分别为 4.44e-16 和 3.30e-17。新版每轮两份 VTU 均逐字节一致。记录见 `omp-samples.csv`。该组比较隔离了缺省线程配置问题。样本较少，旧版进程耗时在 4.63 至 9.22 s 间波动，启动开销也随运行环境变化。

## 显式单线程下的开销

从 `0fded33` 到 `afb5f21`，WSL 单机 i9-12900K，24 个逻辑处理器、31 GiB 内存，GCC 15.3.0，PETSc 3.23.7 实数双精度，Open MPI 5.0.8，OpenBLAS，Release。使用单进程，在启动前将 OMP、OpenBLAS 和 MKL 线程变量均设为 1。标准输出重定向至 WSL 本地普通文件。每个程序每种算例预热一次，再交替运行 7 对，报告各自中位数。

| 算例与显示间隔 | 进程耗时，旧 → 新（ms） | 读取算例至写完结果，旧 → 新（ms） |
|---|---:|---:|
| 刚体，10 万步，每步输出 | 321.57 → 177.75 | 227 → 89 |
| 刚体，100 万步，每 10000 步 | 167.54 → 104.40 | 71 → 14 |
| 瞬态流体，10 步，每 4 步 | 172.05 → 173.57 | 85 → 88 |
| 弹性 FSI，10 步，每 4 步 | 134.80 → 133.38 | 27 → 28 |
| ALE 剪切，5 步，每 4 步 | 112.75 → 109.58 | 11 → 10 |

复现实验时，刚体使用 `cases/motion/rigid.yaml` 的物理参数与 `cases/poisson/cube.msh`，分别将 `(steps, dt)` 改成 `(100000, 0.0001)` 和 `(1000000, 0.00001)`。有限元输入为 `cases/fluid/transient.yaml`、`cases/fsi/elastic.yaml`、`cases/motion/shear.yaml`。统一传入 `-log_format table -log_interval N`，每次写相同位置，外部通过 Python `time.perf_counter()` 包围 `subprocess.run`，内部使用末行耗时，分辨率 1 ms。

刚体的 100000 行和 101 行显示记录逐行核对了步号、位移和速度。计时覆盖整个算例，包含刚体积分。三种有限元算例的进程耗时范围均有重叠，未观察到一致的提速。所有计时轮次均验证输出 VTU。见 `final-samples.csv`、`final-fem-samples.csv`。尚未测量真实终端渲染、多节点调度输出、长时间单步求解中的日志等待或大规模并行效率。

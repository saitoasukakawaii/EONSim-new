---
title: "让求解进度适合终端阅读，同时保留批处理日志"
description: "用瞬态流体和弹性 FSI 算例检查日志格式、MPI 伪终端和缩步重试。"
contentStatus: draft
taskId: "SOLVER-CONSOLE"
pullRequest: ""
baseCommit: "ae1aa61"
resultCommit: "0fded33"
date: "2026-12-19"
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

这些结果覆盖本地小算例。没有测量日志带来的性能收益，也未在多节点调度系统上验证自动识别。后续评审可用实际作业输出检查默认列和采样间隔是否便于定位异常。

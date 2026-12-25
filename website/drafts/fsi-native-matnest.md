---
title: "单体 FSI 的 MatNest 原生分块装配和独立更新"
description: "从单元 COO 贡献直接组装 12 个子矩阵，分别控制速度、压力、结构和 ALE 预条件器的更新。"
contentStatus: draft
taskId: "FSI-NATIVE-NEST"
pullRequest: ""
baseCommit: "7951cd7e6c88cb30a2f95fcbe1cc2fa4609f2dc9"
resultCommit: ""
date: "2026-12-23"
---

# 单体 FSI 的 MatNest 原生分块装配和独立更新

## 目标与范围

基于 `7951cd7` 的本地开发改动。[上一轮试验](fsi-newton-matnest.md)的 M1 和 M2 先生成整体 AIJ，再通过子矩阵提取构建 Nest。本轮在原有 0、1、2 模式之外增加两个可选模式，原有批次、默认求解方式和容差不变。旧批次没有测试这里的 M3 和 M4。

| `-fsi_matnest` | Newton 精确切线 A | 预条件矩阵 P | 父预条件器保留时的行为 |
|---|---|---|---|
| 3 | 整体 AIJ，可用打包 SpMV 和 H4 多列乘法 | 原生 MatNest | 只写局部刷新或压力探测需要的叶块，无请求时写入数为零 |
| 4 | 原生 MatNest | 整体 AIJ | 每次修正更新全部 12 个切线块。无整矩阵探测、观察器和校验需求时跳过整体 AIJ 数值写入 |

两种方式使用相同的有限元切线贡献。整体 AIJ 的图和存储仍保留，父级 PCFieldSplit 建立、界面响应提取和混合列 ALE 扫描仍有 AIJ 依赖。M4 跳过写入时，真实线性残差用当前 MatNest 重算。开启 `-fsi_matnest_check true` 会强制保留当前 AIJ 参考并在每次完整发布时比较乘法、乘加与对角线。M3 的局部预条件器更新不改变精确 A。

## 从单元贡献到分块矩阵

1. `src/algebra/nonlinear_system.cpp` 在 [MatSetPreallocationCOO](https://petsc.org/release/manualpages/Mat/MatSetPreallocationCOO/) 可能重排坐标前保留原序。仅 M3 和 M4 使用这份索引。子矩阵沿用流体、结构、ALE 的物理拆分，流体再按速度和压力拆分。两方向耦合分别存储。
2. [fsi_native_coo.hpp](../../src/algebra/nonlinear/fsi_native_coo.hpp) 依据所有者的根编号、父级编号和约束行，用 [PetscSFSetGraphLayout](https://petsc.org/release/manualpages/PetscSF/PetscSFSetGraphLayout/) 仅交换当前秩需要的远端编号。图固定时复用每块的槽位表。建图时只分配一对坐标工作数组，数值装配复用一个缓冲区。单秩 COO 槽位总数受 32 位无符号索引限制。
3. [MatSetValuesCOO](https://petsc.org/release/manualpages/Mat/MatSetValuesCOO/) 使用 INSERT_VALUES，对重复项求和后覆盖旧值，包括新变成零的项。约束行的本地与远程贡献都清零，只有所有者追加的对角槽位写入一次单位值。保持其余行的约束列，匹配原先 MatZeroRows 的语义。
4. [fsi_nest.hpp](../../src/algebra/nonlinear/fsi_nest.hpp) 给每次更新编号，同一代内速度块即使被速度求解器和压力 Schur 同时请求也只装配一次。每次形成新的 Newton 切线时 A 必须更新。受 `-nonlinear_pc_probe_interval` 控制的检查和强制重建在各秩一致决定后才要求 M4 写整体矩阵。

## 独立更新的语义

在 [trace_load.hpp](../../src/algebra/preconditioner/trace_load.hpp) 和 [selective_refresh.hpp](../../src/algebra/preconditioner/selective_refresh.hpp) 中，周期按父预条件器上次完整重建后的线性化次数计。完整重建使所有周期归零，0 关闭对应局部刷新。局部更新发生在线性求解开始前。

| 参数 | 示例周期 | 作用 |
|---|---:|---|
| `-eon_velocity_refresh_interval` | 1 | 用速度对角块更新独立的速度 KSP 和 PC，需启用原生模式 |
| `-eon_pressure_refresh_interval` | 2 | 根据当前速度节点逆、梯度、散度与压力块更新或探测压力 Schur，保留界面项 |
| `-eon_solid_refresh_interval` | 3 | 更新结构对角块和结构子求解器 |
| `-eon_ale_refresh_interval` | 5 | 更新 ALE 对角块和网格子求解器 |

速度 KSP 的刷新和 Schur 使用的速度节点逆有不同的生命周期。压力探测用独立的矩阵快照，避免探测后决定沿用旧近似时污染已接受的梯度、散度与压力块。漂移阈值、最大年龄和低秩更新仍由既有压力策略决定。探测读了块并不意味着更换了压力 PC。

运行时选择 `-fsi_coo true -pc_recipe physics -pc_plan_schur_approx nodal_trace -pc_trace_compact true -nonlinear_true_residual true`，局部更新还需 `-nonlinear_adaptive_pc true`。M4 关闭整体 AIJ 专用的打包乘法与 Krylov SpMM，H4 仍可使用 Gram 路径。关闭自适应复用时也要关闭各局部周期和 `-nonlinear_krylov_retain_on_refresh`。

在 [试验目录](../../benchmarks/kernels/fsi_server/) 中，可给 `run.py` 的既有参数增加 `--profile 34-pressure-retained.opts --history 4 --retain --tuning native-hybrid.opts`。切换为 `native-exact.opts` 即可试用 M4。两份覆盖文件中的 1、2、3、5 用于展示不同的更新频率。实际最优值取决于网格和分区。调整频率时需考虑父级复用上限。

诊断时配合 `-fsi_matnest_report true` 与 `-eon_refresh_report true`。日志 `nest_coo` 报告本次是否刷新父级、是否写入整体 AIJ、块掩码、收集和写入耗时。位 0 至 3 对应速度、压力的 2×2 子矩阵，位 4 至 11 按行排列其余顶层矩阵。4095 表示全写，128 仅结构，2048 仅 ALE。计时和计划内存取打印秩的本地值，未做跨秩最大值归约。结合 `selective_refresh` 判断是否实际更新了子求解器。

## 验证记录

WSL Release、PETSc 3.23.7、每秩一个 OpenMP 线程。以下命令使用隔离构建目录。

```sh
cmake --build ../out --target verify_pc_plan verify_adaptive_pc verify_nonlinear_acceptance verify_fsi_element eonsim -j10
ctest --test-dir ../out --output-on-failure -R '^(pc_plan_mpi[124]|adaptive_pc_mpi[124]|nonlinear_acceptance(_mpi)?|fsi_flow|fsi_element_jacobian|fsi_coo_verification)$'
python -X utf8 -B -m unittest discover -s benchmarks/kernels/fsi_server -p 'test*.py'
```

11 项 CTest 和 36 项 Python 测试通过。1、2、4 秩的 8×8 人工矩阵包含非连续分区、无本地未知量的贡献秩、远端重复项、约束行和非对称耦合，另核对单独更新结构块及全零覆盖。双秩 5 步 RCR 回归检查 H4 与非精确 Newton 的联合使用、按需写入、无到期块时零写入、末场与时间历史。缺少 COO 和 M4 配合 AIJ 专用多列乘法的输入均按预期被拒绝。

补充测试使用 360 个单元、300 个自由度的固定端口 RCR 通道。双秩每组 9 步，步长 0.002，非线性相对与绝对容差为 1e-6 和 1e-10，线性基础相对与绝对容差为 1e-9 和 1e-12。压力块使用块 Jacobi 配合局部 LU。对照组采用相同 Newton 策略的整体 AIJ。下表的末场误差取流体及结构各 PointData 场相对 L2 误差的最大值。

| 试验 | 观测结果 |
|---|---|
| 18 组固定容差或受保护的非精确 Newton，均开启 H4 | 每组 18 次修正，全部通过各次真实残差限制，每步最后一次修正的真实残差与固定限值之比最大为 0.9953。末场最大相对 L2 为 9.26e-10 |
| 打开完整矩阵交叉核验 | 三种矩阵操作最大归一化差约为 3.52e-16 |
| 四个周期取 1、2、3、5 | M3 和 M4 各完整刷新 4 次，额外局部刷新速度 14 次、压力 6 次、结构 4 次、ALE 2 次。M4 未开启交叉核验时跳过 14 次整体 AIJ 数值写入 |
| 压力探测周期 1、漂移阈值 0.05、最大年龄 4 | 12 次保留，2 次局部压力重建 |
| 另加 3 组关闭初始切线复用和自适应 PC | 首次配置因仍要求跨刷新保留历史而被拒绝。移除该项后，M0、M3、M4 各 9 步完成。M3 末场与相应 M0 一致，M4 最大相对 L2 为 2.14e-10 |

本地证据保存在 `build/fsi-native-nest-7951cd7/` 下的 `test.log`、`summary.json`、`fresh2_summary.json` 和各组 `command.json`、`run.log`。补充测试用本地辅助脚本 `python3 -B "$b/small.py" ../out "$b/checked.json"`，其中 `b` 指向该证据目录。可复用回归入口是 [verify_fsi_coo.py](../../tests/verify_fsi_coo.py) 的 `native_blocks`。

## 未验证事项

尚未在大网格、生产压力 AMG 或多节点条件下评估端到端耗时和峰值内存。后续应固定分区、历史策略和精度，分别比较 M0、M3 和 M4 的外层乘法、分块装配、父级建立、各子块刷新及总耗时。需要核对分块通信与额外快照的代价能否由减少的整矩阵写入和子矩阵提取抵消。

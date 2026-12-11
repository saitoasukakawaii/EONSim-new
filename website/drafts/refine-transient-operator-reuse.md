---
title: "瞬态有限元求解中，哪些量可以跨步复用"
description: "用时变 Dirichlet 数据和 FSI 的精确 Jacobian 作用说明缓存的失效条件。"
contentStatus: draft
taskId: "REFINE-04/05/09"
baseCommit: "e422e6d29c40f531c182479fd840ba96db7cda3f"
resultCommit: "df97d7db5a9e741604f6b6a9af00cd20035dc9c0"
date: "2026-12-11"
---

# 瞬态有限元求解中，哪些量可以跨步复用

同一张网格上，改变边界值、改变时间步和改变 Newton 线性化点，对缓存的影响各不相同。以标量扩散为例，设自由行是 $F$，给定值的列是 $D$，第 $n$ 步的边值为 $g_n$。自由行上应求解

$$
A_{FF} u_F=b_F-A_{FD}g_n.
$$

如果先把边界行列清零，再从消元后的矩阵读取 $A_{FD}$，右端就会丢失边界贡献。固定边值算例有时难以暴露这个问题。更有效的检验是在相同网格和步长下逐步改变 $g_n$，用重新组装的稠密系统逐点对照。

## 哪些数据需要更新

[标量驱动](https://github.com/saitoasukakawaii/EONSim-new/blob/df97d7db5a9e741604f6b6a9af00cd20035dc9c0/src/physics/scalar_driver.hpp)按有效时间步和材料定律选择装配路径。[线性系统](https://github.com/saitoasukakawaii/EONSim-new/blob/df97d7db5a9e741604f6b6a9af00cd20035dc9c0/src/algebra/linear_system.cpp)在第一次消元前提取原始边界列，保留跨进程的列耦合。每一步重算载荷和边界项。约束支撑、有效时间步或矩阵系数变化时重装。自定义预条件器若在求解中改变矩阵状态，下一步也须重装。

精确矩阵无关 FSI 中还要区分两个对象。即便暂时沿用预条件矩阵 $P$，当前 Newton 迭代仍应计算 $J(x_k)v$。保留方向向量的空间可以节省分配，但其数值必须按新方向刷新。比较时应以完整组装的 Jacobian 为准，简化的 $P$ 只参与预条件。

## 已做的检查

在单节点 2 个 MPI 进程上给定时变源和边值，固定时间步为 1/128，每种空间各走 8 步。P1 后向 Euler、Q1 广义 α 和 P2 BDF2 分别只建立 1、2、2 次 KSP 和 PC。相对独立稠密参考的最大绝对偏差为 5.84e-11。非匹配 FSI 的 Reduced P 试验中，精确作用与完整组装对照的最大相对差为 4.35e-16。

[验证记录](https://github.com/saitoasukakawaii/EONSim-new/blob/codex/refine-01-15-runtime-solvers/docs/development/REFINE_01_15.md)和[计数复现](https://github.com/saitoasukakawaii/EONSim-new/blob/codex/refine-01-15-runtime-solvers/docs/development/REFINE_PROBES.md)给出构建环境和命令。以上检查覆盖数值一致性和建立次数。大规模场景中保留边界列的内存成本及对总时间的影响仍需实测。

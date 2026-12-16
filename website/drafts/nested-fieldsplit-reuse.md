---
title: "嵌套预条件器的复用验证"
description: "通过真实谱求解次数核对单体 FSI 预条件器复用，解释为何外层复用计数与内层重建次数可能不符。"
contentStatus: draft
benchmark: "Monolithic FSI, 299930 independent unknowns, 32 ranks"
sourceReference: "PETSc 3.23.7 SNESComputeJacobian, PCSetUp, PCApply and EONSim trace_load.hpp"
eonsimCommit: "2450c4a534b08a99eae6dbe22e7d15096d1f5841"
---

# 嵌套预条件器的复用验证

## 验证目标

对外层 FGMRES 的两种结构预条件器，检查一次复用决定能否阻止内部区域分解重新求解局部特征问题。这个问题可以通过统计 EPSSolve、外层迭代与实际墙钟来区分。结果只支持给定的短时段和进程布局。

## 参考问题与设置

私有三维流固耦合基准采用 ALE 网格、黏性流体、弹性壁和多个阻抗出口。两构建共用相同初始场、网格分区、约束、材料适配、时间积分与输出，299,930 个独立未知量，10 步，每步 2 ms。算例专用适配与受限数据保留在实验环境，公开代码提交只标识求解器改动。没有公开独立复现完整物理场所需的输入。

单节点 AMD EPYC 7763，32 个 MPI 进程，绑核，单线程。GCC 11.5、Open MPI 4.1.8、PETSc 3.23.7，使用 SLEPc、HPDDM 和 hypre。右预条件 FGMRES 的重启长度 90，上限 320，线性相对与绝对容差分别为 1e-9 和 1e-12，开启真实残差检查。时间从 MPI 启动计至退出，含写场，排除预分区和后续积分。

内层为流体、结构、网格的乘法分裂。节点压力消元和界面右端投影使用同一批近似因子。速度、压力和网格使用 BoomerAMG。结构 HPDDM 采用调和重叠 1，每子域请求 4 个谱方向。第二组另加结构双侧校正，最多 12 列，直接投影。自适应策略最多连续保留 4 次，矩阵探测间隔 4，漂移阈值 0.1，迭代增长触发值 1.5。

## 生命周期问题

对于固定的第 $k$ 次预条件器，复用应允许迭代用新的 $A_{k+1}$ 计算残差，同时继续作用已有的 $M_k$。若只保留了界面右端投影，而内部块因子按新矩阵更新，预条件器的两部分就失去了构造时的一致性。FGMRES 可以容纳可变作用，但无法省去已发生的重建。

在 PETSc 3.23.7 的 `src/snes/interface/snes.c` 中，SNESComputeJacobian 在 Jacobian 回调后将复用标志交给 KSP。`src/ksp/pc/interface/precon.c` 的 PCSetUp 在已建立并允许复用时提前返回。PCApply 会对其调用的 PC 检查建立状态。因此外层 shell 的 setup 回调并非每次复用都会经过。

提交 `8dab2ac` 只在 setup 向内部 FieldSplit 转发标志。提交 `2450c4a` 在 `src/algebra/preconditioner/trace_load.hpp` 的 apply 中，在调用内部 PCApply 之前再次同步。保留 setup 中的传递，使下一次刷新可正常重建。回归在改变矩阵状态后保持原右端和旧预条件器，并验证解除复用后的新数值作用。

## 对照结果

| 结构方案 | 构建 | 请求复用 | EPSSolve | FGMRES | 墙钟 s |
|---|---|---:|---:|---:|---:|
| HPDDM | 8dab2ac | 24 | 33 | 1746 | 138.32 |
| HPDDM | 2450c4a | 24 | 9 | 1794 | 66.50 |
| 双侧校正与 HPDDM | 8dab2ac | 24 | 33 | 1640 | 139.16 |
| 双侧校正与 HPDDM | 2450c4a | 24 | 9 | 1690 | 66.27 |

同一结构方案的两份参数逐字节相同。两组均有 33 次线性求解。修正后的谱求解次数等于 9 次刷新，双侧组的结构 setup 日志也有 9 条。两组总迭代分别增加 48 和 50 次，墙钟缩短约 52%。每个组合仅测一次，不能据此给两条修正后的路径排出稳定的速度次序。PCApply 可能包含内部 PCSetUp，二者不可直接相加。

## 证据和边界

- 运行 `mpirun -np N --bind-to core build/verify_pc_plan -skip_petscrc`，N 分别为 1、2、4。三次均成功，见实验包 `raw/fixed/mpi1.log`、`mpi2.log`、`mpi4.log`。
- 对照使用 `raw/tests/bench.sh` 的 Q、R 和 `raw/tests/benchfix.sh` 的 T、U。对应参数、求解日志与分项统计为 `raw/tests/<组>.opts`、`raw/tests/<组>.log`、`raw/tests/<组>/profile.txt`。用 `python analyze.py` 与 `python audit.py` 核对收敛、独立积分与配置。
- 逐时间步检查四场验收和真实残差。独立积分六个表面的端点流量和平均压，以同算例全局 LU 为数值参考。压力沿用原出口压力基准。未做网格与时间收敛阶、完整周期守恒或跨节点扩展验证。
- 后续评审应核对重新分区或矩阵替换时的复用失效条件，并对比预条件器建立、谱问题和迭代总成本。

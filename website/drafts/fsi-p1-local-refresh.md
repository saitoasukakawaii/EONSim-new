---
title: "在单体流固耦合中独立更新压力近似"
description: "用压力输出方向检测复用漂移，并区分近似误差、早期收敛和整体耗时。"
contentStatus: draft
algorithm: "Nodal pressure Schur complement"
sourceReferences: ["src/algebra/preconditioner/selective_refresh.hpp", "src/algebra/preconditioner/pc_workspace.cpp", "benchmarks/kernels/fsi_server/P1.md"]
eonsimCommit: "539d0ce + W1 and P1 working tree"
---

# 单体流固耦合中的独立压力更新

## 问题与数学假设

将当前 Newton 切线按非压力未知量和压力分为 \(J=[A,B;C,D]\)。若相应边界条件与压力规范已消除零空间，且 \(A\) 可逆，消元后在压力方向 \(q\) 上有
\[
S q = Dq-Cz,\qquad Az=Bq.
\]
这给出小批方向上评价近似的方法，无需显式构造稠密逆。

## 算法和推导

在实现中，速度块用节点逆和可选的缺陷修正近似，结构贡献由界面模型给出。记保留的压力预条件矩阵为 \(P_0\)，仅更新流体项的试算矩阵为 \(P_1\)。固定同一界面项，它在差分中抵消。利用上一次校正的首次压力子求解输出，计算
\[
d(q)=\frac{\|(P_1-P_0)q\|_2}{\|P_1 q\|_2}.
\]
在两次线性校正之间检查。监测量有效且未超限时继续复用，到龄或无法可靠评估时更新。父预条件器重建仍有优先权。整个 Arnoldi 周期内不因该判据改写压力矩阵。

## 实现、并行与代价

以 539d0ce 加 W1、P1 工作树为准。SelectiveRefresh::advance 在独立的 PETSc 矩阵中试算。commit_probe 保留原有分布式对象及固定非零图，提交速度节点逆和耦合块的数值，重算压力乘积和压力子求解器。结构分解和 ALE 层次继续复用。符号图改变时拒绝沿用此路径。额外存储随局部稀疏非零数和工作向量长度增长。检查本身仍要提取矩阵、进行乘法及范数归约，最终收益取决于节省的迭代成本。

## 验证与限制

局部验证使用 PETSc 3.23.7 和 3360 单元通道，2 个 MPI 进程，每进程 2 个装配线程。在相同更新时刻强制自适应路径提交，与周期更新对照各分区输出。启用早期残差检查的 8 条轨迹共 144 次线性校正，最终真实残差与未启用时逐条相同。测试入口为 CTest 的 pc_plan、adaptive_pc、schur_wall 和 verify_fsi_coo_tiles，以及 python -B -m unittest test_p1_study。实验协议和结果字段见 [P1.md](../../benchmarks/kernels/fsi_server/P1.md)。

漂移小仍可能有显著的 \(\|(P_0-S)q\|_2/\|Sq\|_2\)。两个近似可能共享同一方向上的建模误差。独立诊断要求全非压力块解收敛且原方程相对残差至多为 \(10^{-8}\)，每个样本固定同一切线和方向。不同配置沿各自轨迹采样，比较时应检查方向、负载阶段及复用年龄。大网格速度、内存和跨配置排序待正式报告验证。

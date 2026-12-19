---
title: "有界双侧粗校正的冗余列与结构回代计时"
description: "如何识别完整误差扩充留下的零列，并在 MPI 计时中分离局部矩、归约和子域求解的代价。"
contentStatus: draft
benchmark: "Private P1 Tet4 transients, 299930 and 2371026 unknowns on one CPU node"
sourceReference: "src/algebra/preconditioner/solid_balanced.hpp, pc_factory.cpp, pc_options.cpp and tests/verify_pc_plan.cpp"
eonsimCommit: "7033ee13b7e797fe3af28abdf9d8c521287e5a53"
---

# 有界双侧粗校正的冗余列与结构回代计时

## 完整扩充提供的恒等式

令 \(A\) 为当前结构块，\(B\) 为固定线性子域动作，\(E=Z^TAZ\)，\(Q=ZE^{-1}Z^T\)。对 \(M=Q+(I-QA)B(I-AQ)\)，预存 \(L=A^TZ\) 和 \(R=(I-QA)BAZ\)。若 \(y=Bb\) 和 \(m=Z^Tb\)，则

\[
 Mb=y+ZE^{-1}(m-L^Ty)-RE^{-1}m.
\]

对于已接纳的完整一层，若列 \(z_j\) 及对应的 \(e_j=(I-BA)z_j\) 都在最终空间中，则 \(BAz_j=z_j-e_j\) 也在该空间中。由 \(QAZ=Z\) 得 \(R_j=0\)。这一步无需假设 A 或 B 对称。只接纳一部分方向时，即使做过按范数选主元，也不能将整层删去。两个粗系统仍要全维求解，因为 E 的非对角项可以耦合任意列。

## 代码边界

在已配置密集粗矩阵和固定基底的 packed 结构叶上，显式启用以下选项。

~~~text
-pc_plan_solid_modes balanced
-fieldsplit_solid_balanced_pc_type asm
-fieldsplit_solid_balanced_pc_asm_overlap 2
-fieldsplit_solid_balanced_sub_ksp_type preonly
-fieldsplit_solid_balanced_sub_pc_type lu
-fieldsplit_solid_balanced_sub_pc_factor_mat_solver_type mumps
-fieldsplit_solid_balanced_degree 2
-fieldsplit_solid_balanced_max_modes 18
-fieldsplit_solid_balanced_compact true
-pc_plan_report true
~~~

每次数值刷新后重新构建并核对候选零列。列二范数超过 64 倍机器精度时，从该列起保留全部后续列。只跳过末次向量更新的冗余项。八个补偿累加器独立计算局部点积，末尾合并保留补偿项。仍使用一次集体归约。默认关闭 compact，保留直接双侧实现作为交叉检查。把局部 LU 换成显式 Cholesky 仅适用于可作对称近似且能稳定分解的子域，外层矩阵未被标记为对称。需单独检查分解失败、真残量和物理量。

## 实验证据

代码版本见页首。Release，GCC 11.5，Open MPI 4.1.8，PETSc 3.23.7 双精度。执行 mpirun -np N verify_pc_plan -skip_petscrc，N 为 1、2、4。测试覆盖部分扩充、完整两层、非对称算子、空所有者、移位刷新、集体配置一致性、直接和合并双侧动作以及两个粗空间恒等式。三组均通过。

单节点双路 EPYC 7763，128 个 MPI 进程，单线程，FGMRES 相对容差 1e-9，绝对容差 1e-12，Newton 相对容差 1e-6，绝对容差 1e-10。每个配置各测一次。计时含逐步场输出，不含预分区。读取 PETSc 日志事件最大累计时间除以事件次数。在 18 维、完整两层的试验中，末次更新由 36 列降到 24 列。

| 未知量 | 步数 | 局部矩 μs/次 | 更新 μs/次 | 结构块累计秒，原始 / 紧凑 / 紧凑加局部 Cholesky |
|---|---:|---:|---:|---:|
| 299930 | 10 | 242.1 → 109.3 | 96.3 → 52.9 | 3.317 / 2.850 / 2.381 |
| 2371026 | 3 | 1552.7 → 732.9 | 675.6 → 392.6 | 13.997 / 13.015 / 12.323 |

结构块的回代改善没有等比例传递到总墙钟。不同事件的最大值可能来自不同进程，归约时间也包含等待较慢子域的时间。不可直接相加或全部归给网络。原始版本和 compact 版在各自的两组配对运行中迭代数相同。不同构建或轮次仍可能改变重启附近的收敛路径。受控记录为 performance.csv 和对应 profile.txt。

## 长时对照的来源

另用既有物理实现跑一个入口周期。该试验与上述短时性能试验独立。核对已有输出前应按文件记录时间区间、步长、初场、材料、出口参数、网格、输出频率和摘要。相同的目录名、网格或入口波形无法证明边界模型相同。只有求解日志时可以核对收敛历史，不能由其恢复任意步的物理场。稀疏场对照只对有数据的时刻成立。单周期未证明周期稳态。原始算例、目录与逐步数据保留在私有工作区。

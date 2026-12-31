---
title: "从约束后的 AIJ 构造 BSR 与 VBR 算子"
description: "在保留 EONSim 现有逐项装配、COO 和预条件矩阵的同时，按固定或可变块宽执行分布式矩阵乘法。"
contentStatus: draft
algorithm: "Block sparse row and variable block row multiplication"
sourceReferences:
  - "https://petsc.org/release/manualpages/Mat/MatSetValuesBlocked/"
  - "https://petsc.org/release/manualpages/Mat/MatMPIAIJGetSeqAIJ/"
  - "https://petsc.org/release/manualpages/PetscSF/PetscSFSetGraphLayout/"
eonsimCommit: "0003114f576ff3c7d2dfeafb7860df97e52ba9af"
---

# 从约束后的 AIJ 构造 BSR 与 VBR 算子

## 1. 问题定义

三维位移节点常有三个分量，三维流体节点可有三个速度和一个压力。单体 FSI 的界面消元、网格位移和端口压力会改变相邻自由度组合。目标是在既有编号下计算 $y=Ax$ 和 $z=A^T u$。这里 $A$ 是一次线性装配或一次 Newton 线性化完成并施加约束后的实方阵。材料模型、SI 单位、时间离散、边界条件、残量及收敛阈值均由原问题决定。

## 2. 理论与表示

令 $r_i$、$c_j$ 为行、列块的半开区间起点，包含末尾哨兵。块高 $h_i=r_{i+1}-r_i$，块宽 $w_j=c_{j+1}-c_j$。仅保存被标量结构触及的块，块内保留空位并补零。对任意块内下标 $\alpha,\beta$，

$$
 B_{ij}[\alpha,\beta]=A_{r_i+\alpha,c_j+\beta},\qquad
 y_{r_i+\alpha}=\sum_{j}\sum_{\beta=0}^{w_j-1}B_{ij}[\alpha,\beta]x_{c_j+\beta}.
$$

BSR 使用 $h_i=w_j=b$。VBR 允许独立尺寸，例如流体行到结构列形成 $4\times3$ 的块。将上式按列累加即得到转置乘法。在精确算术下重新分组不改变线性映射，浮点求和顺序可能影响末位。

## 3. 装配和更新顺序

1. 逐项写入或按 COO 计划归并重复贡献，完成并行装配、行列消元和约束对角替换。原 PETSc AIJ 继续作为预条件矩阵 $P$。
2. 使用 `-eon_matrix_format csr` 时仍直接使用 AIJ。选择 `bsr` 或 `vbr` 时，求解器将独立的块算子作为 $A$。Newton 在每次需要新 Jacobian 时刷新块值，包括消费已缓存的初始切线。只有载荷和已知边界值改变且算子可复用的线性步可沿用原算子。
3. 按原来的 KSP 和 SNES 策略求解并检查收敛。使用 `preonly` 加 LU 时可能不执行迭代矩阵乘法。验算块乘法应显式选迭代法。
4. 遇到无效块宽、进程间设置不同或互斥选项时报告错误。一次失败的组装不得让下一轮读取半更新的数值。

## 4. 为什么要取行结构的并集

同一节点上，受约束分量可能只剩对角，其他分量仍与相邻节点耦合。BSR 对一个块行的全部标量行求列块编号并集。`MatSetValuesBlocked` 的输入采用默认行主序，单个块行有 $q$ 个列块时，传入的标量表为 $b\times(qb)$。若直接拼接 $q$ 个行主序小矩阵，多列块情形会产生行列错置。首次按本地和远端块列数预分配，后续清零后重新填入。

VBR 先将每个标量非零位置映射到连续数值数组。若当前块从 `offset[p]` 开始，标量目标位置是 $\mathrm{offset}[p]+\alpha w_j+\beta$。同一图刷新时所有映射位置都要赋值，包括本轮变成零的项。只写非零数值会把上一轮切线残留在当前矩阵中。

## 5. 数据结构和 MPI 路径

- BSR 交给 PETSc SeqBAIJ 或 MPIBAIJ 管理。块宽来自常规节点布局或 `-eon_block_size`，起始行、本地行数和全局行数都必须对齐。
- VBR 只合并同域、同顶点、同模式、同空间的连续行。刚体和边界实体单独存储。缺少语义时使用已知节点宽度，宽度也未知时退到单行。块不跨越本地所有权边界。
- VBR 的 `rows`、`cols` 标明分界，`ptr` 和 `column` 表示块图，`offset`、`values` 表示稠密块，`slot` 将 AIJ 数值映射到块内。PETSc MatShell 封装这份显式存储。
- MPIAIJ 按列所有权拆出的两个局部矩阵分别建图。拥有列的进程通过 PetscSF 广播分组起点。接收方若只用到部分分量，遇到全局编号间隙还要切开。正向乘法在广播期间计算本地列贡献，转置乘法把远端贡献求和归还列所有者。矩阵对象或非零结构变化时，各进程一致决定重建。

## 6. 实现位置

源码和测试固定在 [0003114f](https://github.com/saitoasukakawaii/EONSim-new/tree/0003114f576ff3c7d2dfeafb7860df97e52ba9af)。

- [局部打包](https://github.com/saitoasukakawaii/EONSim-new/blob/0003114f576ff3c7d2dfeafb7860df97e52ba9af/src/algebra/linear/block_rows.hpp) 中的 `FixedRow`、`VariableRows`、`partition`。
- [PETSc 适配](https://github.com/saitoasukakawaii/EONSim-new/blob/0003114f576ff3c7d2dfeafb7860df97e52ba9af/src/algebra/linear/block_operator.cpp) 中的 `blocked::create`、`blocked::refresh`、`Vbr::pack`、`Vbr::multiply`。
- [线性系统](https://github.com/saitoasukakawaii/EONSim-new/blob/0003114f576ff3c7d2dfeafb7860df97e52ba9af/src/algebra/linear_system.cpp) 和 [Newton 回调](https://github.com/saitoasukakawaii/EONSim-new/blob/0003114f576ff3c7d2dfeafb7860df97e52ba9af/src/algebra/nonlinear/snes_callbacks.cpp) 负责在正确的装配阶段选择和刷新算子。物理场划分、MPI 列所有权和存储块分别处理。

## 7. 理论成本和缺失的性能证据

若局部标量结构项数为 $n$，已存块集合为 $\mathcal B$，块内标量槽数为 $S=\sum_{(i,j)\in\mathcal B}h_iw_j$。乘法数值工作量随 $S$ 增长，块填充率为 $n/S$（$S>0$）。VBR 固定图的数值更新为 $O(n)$，保留 $n$ 个槽位映射。BSR 每次重新收集块行并排序。两条路径都保留原 AIJ，还需块数据和通信缓冲。

尚无速度或内存优势的实测结论。比较时应统一网格、分区、线程、预条件器、容差和输出频率，分别测量建立、数值刷新、迭代乘法、峰值内存及整步墙钟时间。现有 OuterSpMV 也应在同一条件下单独运行。

## 8. 验证

`tests/verify_block_rows.cpp` 在 GCC 14.2.0 上以 `g++ -std=c++17 -O3 -DNDEBUG -Wall -Wextra -Werror -pedantic -Iinclude tests/verify_block_rows.cpp -o ../verify_block_rows && ../verify_block_rows` 执行。32 位和 64 位索引各 300 组，覆盖空行、矩形局部矩阵、两轮数值及转置，稠密参考比对通过。这一检查不涉及两个版本的 PETSc 二进制。

[首轮记录](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/51230479806) 暴露出测试参考矩阵在首次装配后不允许扩展稀疏图，两个进程配置都在写参考值时失败。随后只对该测试矩阵开放结构增长。
[PETSc 3.23.7 Release 选测](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/51233301974) 202 项通过，0 失败，0 跳过。在工作流的锁定环境执行 `scripts/cloud/run.sh '3.23.7' 'release' explicit .cloud build/ci/plan.json`，测试记录在 `build/cloud-3.23.7-release/evidence/ctest.log`。

| 验证场景 | 判据 |
| --- | --- |
| `block_operators_mpi1`、`block_operators_mpi2` | BSR 和 VBR 分别与 AIJ 的正向及转置乘积比较，OuterSpMV 也与同一 AIJ 比较正向乘积。无穷范数误差低于 $10^{-12}$。另查已知边界值变化和非法配置 |
| `coo_bsr_mpi2`、`coo_vbr_mpi2` | 重复贡献、远端写入、无本地贡献的进程、约束反力、失败恢复和旧值归零。解及反力误差低于 $10^{-10}$ |
| `solid_verification` | 双进程三维拉伸，自动选择 3 阶固定块。位移最大误差低于 $10^{-11}$，反力与 $-1$ 之差低于 $10^{-10}$，应变能与 $0.005$ 之差低于 $10^{-11}$ |
| `fluid_coo_verification` | 双进程旋转通道，在逐项写入和 COO 下分别比较 4 阶 BSR 与原结果，场差低于 $2\times10^{-8}$ |
| `fsi_coo_verification` | 双进程双域 Neo-Hookean 耦合，三步变步长。逐项写入和 COO 下各比较 VBR 与原算子，场差和按 $1+\max(\lvert a\rvert,\lvert b\rvert)$ 归一化的历史差均低于 $2\times10^{-9}$ |

三个物理算例中的新分支均要求报告非零线性迭代数，采用 FGMRES 并检查真实线性残量，相对和绝对容差分别为 $10^{-11}$ 与 $10^{-14}$。以上为通过门槛，未将门槛作为实际最大误差。

## 9. 适用范围及复核问题

适用范围为 CPU 实双精度的已装配 AIJ。独立的 matrix-free、有限差分 Jacobian、对角缩放和 `-eon_outer_spmv` 与块算子互斥。需要 `A=P` 同一对象的 LU 精化或依赖逐行读取的 VBR 诊断应使用默认 CSR。尚未验证 GPU、多节点扩展及 PETSc 3.19.6。

复核时可构造一个仅约束 $x$ 位移的节点，使 $y,z$ 分量连接两个邻居，且其中一个邻居由远端进程拥有。比较块列并集、转置累加和第二轮系数归零后的输出，再检查块填充率是否值得额外存储。

## 10. PETSc 接口依据

- [MatSetValuesBlocked](https://petsc.org/release/manualpages/Mat/MatSetValuesBlocked/) 的块索引与输入值排列说明。
- [MatMPIAIJGetSeqAIJ](https://petsc.org/release/manualpages/Mat/MatMPIAIJGetSeqAIJ/) 的局部矩阵和全局列映射。
- [PetscSFSetGraphLayout](https://petsc.org/release/manualpages/PetscSF/PetscSFSetGraphLayout/) 的根布局和叶子全局编号。
- [KSPSetOperators](https://petsc.org/release/manualpages/KSP/KSPSetOperators/) 的求解算子和预条件矩阵参数。

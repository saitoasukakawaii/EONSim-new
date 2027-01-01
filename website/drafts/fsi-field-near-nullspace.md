---
title: "在流固耦合的各个物理块上构造近零空间"
description: "解释缩减自由度下如何构造流体常值场、压力常数及壁面和弹性网格的刚体模态。"
contentStatus: draft
algorithm: "Distributed field-wise FSI near-nullspaces"
sourceReferences:
  - "https://petsc.org/release/manualpages/Mat/MatSetNearNullSpace/"
  - "https://petsc.org/release/manualpages/PC/PCHYPRE/"
  - "https://github.com/petsc/petsc/blob/v3.23.7/src/ksp/pc/impls/gamg/agg.c"
  - "https://github.com/petsc/petsc/blob/v3.23.7/src/ksp/pc/impls/hypre/hypre.c"
  - "https://github.com/petsc/petsc/blob/v3.23.7/src/ksp/pc/impls/fieldsplit/fieldsplit.c"
  - "https://github.com/petsc/petsc/blob/v3.23.7/src/ksp/ksp/utils/schurm/schurm.c"
eonsimCommit: "c35593ad083555babef06d3863aa581f8d6d6b7b"
---

# 在流固耦合的各个物理块上构造近零空间

## 从哪个算子选取模态

一次单体 Newton 迭代中，流体动量、连续性、血管壁和 ALE 四部分共同决定增量。分块预条件器会针对各自的子算子构造近似解。选择粗层候选时，先看各个子块希望保留哪类空间变化。

- 常向量的速度梯度为零。给流体速度块三个独立平移场。
- 节点压力常数的梯度为零。给压力块一个常值场，附加的 Windkessel 状态行取零。压力边界可能已确定绝对压力，近零空间不应改变这个条件。
- 对参考点 X，平移和无穷小转动组成 `v(X) = a + ω × (X − Xc)`。转动梯度是反对称矩阵，对称梯度为零。用三组单位平移和三组单位旋转构造弹性壁与弹性网格的候选。结构速度和位移的刚体增量张成相同的空间。
- 分量 Laplace 网格能量来自各分量的完整梯度，旋转的完整梯度一般不为零，因此只保留三个平移候选。

坐标使用同一参考构型下的长度单位。各列最终按全局二范数归一化。质量、预应力、对流、Robin 支撑和端部约束都可能使这些场具有非零能量。对非线性系统的当前切线，不假设它们属于精确核。

## 先限制到独立行，再正交化

一个端环可能只约束了某个分量。把子矩阵每三行解释为一个节点，会让之后的分量全部错位。EONSim 从物理标签取得实体、分量和参考坐标，沿叶子到根矩阵的索引映射读取每个独立代表。消元的分量没有对应行，共享界面也不会重复计入。

旋转中心 Xc 由各进程所属的有效行一起求均值。更换同一个全局原点只会给旋转场增加一个平移项，因此保留三平移时刚体空间不变。使用不同的进程局部原点则会产生分区相关的平移跳跃。

每个块单独进行两遍分布式修正 Gram–Schmidt 正交化。若一列原始范数为零，或残余范数不超过原始范数乘以 256 倍双精度机器精度，就舍弃这一列。以所有活动点重合的情形为例，转动无法提供新的独立方向，预期只留下三个平移。

## 从代码追踪到 PETSc

代码版本见页首元数据。网格方程标记由 `src/fem/reduced_layout.cpp` 传递。`src/algebra/pc_plan.cpp` 的 `field_candidates` 记录所属分量和刚体坐标。`src/algebra/preconditioner/pc_factory.cpp` 的 `orthogonal_space` 与 `attach_field_space` 完成正交化与矩阵挂载。

压力 Schur 算子 A 和构建层级的显式矩阵 P 可能不同。实现检查二者的列分布，并将同一份基底交给两者。近零空间只通过 PETSc 的 `MatSetNearNullSpace` 提供。是否使用这些向量取决于所选 PC 及其插值设置。

在 PETSc 3.23.7 的 `selfp` 路径中，切线变化会触发显式 P 重建。首次配置时挂载的压力常数向量随旧矩阵释放。等到进入子求解器的预求解阶段再恢复，AMG 可能已完成建层。因此，`field_schur_pmat` 在 PETSc 生成新矩阵时就将 A 上的近零空间传给 P，保持原有 Schur 近似。回归测试在更新矩阵并重新求解后再次读取子块上的模态。

## 验证和成本

使用 `tests/verify_pc_plan.cpp` 中的 `verify_fsi_field_spaces`。分别检查 PETSc 回读的向量数、全局正交性及独立构造的物理场在该子空间外的残量。随后检查数值更新和已知解。用无压力节点的进程、打乱的分量顺序、部分约束、附加端口、退化坐标与不一致网格标志检查分布式边界条件。

对本地行数 n、候选数 k，基底存储量与 nk 成正比，正交化局部代价与 nk² 成正比。全局点积还会产生同步开销。若要评价效率，应以同一网格、相位、容差和预条件器设置分别记录层级建立、每次应用和总时间。合成矩阵上的正确性检查无法给出患者模型上的加速比。

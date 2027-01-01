---
title: "三维固体 SFVEM 怎样直接计算 Jacobi 对角"
description: "从投影梯度的方向收缩到 PETSc 双 MatShell，用双层固体检查压力凝聚、约束和 Newmark 惯性项。"
contentStatus: draft
algorithm: "Matrix-free solid SFVEM with a distributed Jacobi diagonal"
sourceReferences: ["https://doi.org/10.1007/s00466-024-02501-4", "https://petsc.org/release/manualpages/PC/PCJACOBI/", "src/physics/vem3d_element.cpp", "src/algebra/nonlinear/snes_callbacks.cpp"]
eonsimCommit: "2a8588300a64dae3ec13e9f6563f34727ebd8e73"
---

# 三维固体 SFVEM 怎样直接计算 Jacobi 对角

本文面向需要把单元切线接入 Krylov 求解器的开发者。[VEMHub 收录的三维超弹性 SFVEM](https://www.vemhub.com/167.html)以高阶梯度投影计算单元内的变形。EONSim 的[混合纤维版本](vem3d-mixed-fiber-pressure.md)已能直接计算 $Jv$。如果预条件器仍需完整刚度矩阵，每次更新它都要形成单元切线并插入全局稀疏矩阵。下面推导本项目采用的直接对角算法。

## 同一个自由度只需一次收缩

顶点 $a$ 的第 $i$ 个位移分量变化时，投影变形梯度的变化为 $e_i\otimes g_a$，其中 $g_a$ 是该积分点的投影基函数梯度。记 $A_{ijkl}=\partial P_{ij}/\partial F_{kl}$，混合模型中先保持压力不变。取试探和检验自由度均为 $(a,i)$，得到

$$
D_{ai}^{(0)}=\sum_q w_q\sum_{j,l=1}^{3}
g_{a,j}(q)\,A_{ijil}(q)\,g_{a,l}(q).
$$

$w_q$ 含参考体积。材料切线包含应力随几何变化的导数。每个自由度只取一个 3×3 子块。线弹性沿正交模态作相同收缩，混合时仅常数模态保留体积刚度。超弹性仍可在积分点形成 9×9 本构切线。若局部位移有 $m$ 个分量，单元刚度输出从 $m^2$ 项降为 $m$ 项。这里未统计梯度投影、积分点、MPI 缓冲区和 Krylov 基。

## 先积累，再平方

有限变形设 $t=\langle\det F\rangle$，$b=\partial t/\partial u$，$U$ 为独立体积势。凝聚项的对角是

$$
D_{ai}=D_{ai}^{(0)}+V U''(t) b_{ai}^2 .
$$

$b_{ai}$ 必须在整个单元上先平均。如果先把各积分点导数平方，结果会多出一项与方差成比例的刚度。对纯位移问题，体积能已包含在逐点材料切线中，不能再加这项。对应实现见 `src/physics/vem3d_element.cpp` 的 `tangent_diagonal`。

## 分布式求和与刷新

`src/physics/vem3d.cpp` 用全局编号累加各单元贡献。Newmark 以加速度为未知量，位移切线乘 $\Delta t^2/4$，已归并的节点质量由 owner 加一次。所有进程完成向量归并后，约束行的对角设为 1。若某个分区拒绝试算，其余进程仍需完成待处理通信。

`src/algebra/nonlinear_system.cpp` 用单独的 MatShell 向 [PCJACOBI](https://petsc.org/release/manualpages/PC/PCJACOBI/) 提供原始对角。每次刷新都要在约束处理后更新这个 shell 的状态。若复用旧对角，当前 Newton 状态和算子作用仍需更新。静力问题中，均匀网格细化、材料反差或接近不可压缩都可能增加迭代次数，存储减少不能推导出耗时减少。

## 验证

`tests/verify_vem3d_element.cpp` 用完整切线逐项核对，单进程最大缩放误差为 3.38e−15。`tests/verify_vem3d.py` 另检查双层拉伸的位移、应力、反力、压力和能量，读取 PETSc 报告核对稀疏存储与刷新次数。四进程动力算例中两个分区为空，可检查集体通信顺序和重复质量问题。见[验证记录](../../docs/development/CODEX_SESSION_LOG.md#2026-12-31--sfvem-向量-jacobi)及[运行方式](../../docs/development/VEM3D.md#单元压力和矩阵自由算子)。

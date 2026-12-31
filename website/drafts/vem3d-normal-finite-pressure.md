---
title: "内面只保留一个法向自由度，大转动时会怎样"
description: "用三维不可压缩 SFVEM 的体积导数、压力谱和四分之一转反例判断单法向富集的适用条件。"
contentStatus: draft
algorithm: "Normal face enrichment and finite-strain pressure diagnostics"
sourceReferences: ["https://www.vemhub.com/167.html", "https://doi.org/10.1007/s00466-024-02501-4", "https://dealii.org/9.4.1/doxygen/deal.II/classFE__BernardiRaugel.html"]
eonsimCommit: "548b7f6e6951d255936db4c780e0f92e103d5adf"
---

# 内面只保留一个法向自由度，大转动时会怎样

[上一轮](vem3d-enriched-face-pressure.md)在每个共享内面加三个独立位移分量。在小应变下，只有法向分量直接探测相邻单元的常压力差。能否只留它？判断依据是变形状态下的离散体积导数。

## 从面心向量到一个标量

[Xu、Peng 与 Wriggers 的三维超弹性工作](https://www.vemhub.com/167.html)第 2、3 节给出有限变形运动学和高阶梯度投影。[Bernardi–Raugel 元](https://dealii.org/9.4.1/doxygen/deal.II/classFE__BernardiRaugel.html)提供了按面增加法向泡函数的思路。这里讨论 EONSim 的分片线性面迹、单元常压力和静力完全不可压缩离散，以下组合和试验由项目实现。

内面 $f$ 有 $m_f$ 个角点，面心取其坐标平均。令 $N_f$ 为按全局角点编号确定的参考单位法向。两侧和不同 MPI 进程共用一个标量 $q_f$，单位为 m。

$$
u_c = m_f^{-1}\sum_{a\in f}u_a + q_f N_f .
$$

仿射场的 $q_f$ 为零。即便面心方程去掉两个分量，切向刚体平移和线性位移也能表示。记这个线性映射为 $T$。内力与体力按 $T^T$ 回传，面心力投到法向标量的同时完整均分给角点。含单元压力的变换为 $\widehat T=\operatorname{diag}(T,I)$。组装切线使用 $\widehat T^T K\widehat T$，矩阵自由路径先提升增量，再求物理作用并回传。预条件位移度量也使用同一变换。

`b843ba0` 的 `src/core/vem3d_case.cpp` 和 `src/physics/vem3d.cpp` 分别构造本地面迹与约化方程。原始节点的三分量和内面的标量共同构成位移块。每进程的 owned 内面排在 owned 原节点后，利用进程前缀计数压缩 ghost 编号。近零空间在角点写入刚体运动，标量位置为零。GAMG 在此模式采用标量聚合。VTU 保持完整物理向量。

## 沿加载路径检查压力空间

取压缩为正的压力，体积约束为 $-\int_E (J-1)\,dV$，$J=\det F$。固定参考位移度量 $A_0$ 与压力质量 $M=\operatorname{diag}(|E|)$，在每个收敛态计算

$$
B_E(u)v=-\int_E\operatorname{cof}(F):\Pi\nabla_X v\,dV,
\qquad
S(u)=M^{-1/2}B(u)T(T^TA_0T)^{-1}T^TB(u)^TM^{-1/2}.
$$

$T$ 在这里仅含自由增量。$A_0$ 取单位剪切模量下的小应变偏应变切线与参考平均散度项之和。压力方程中没有加入罚项。仅当当前耦合块转置消去某连通体的常压力时，才排除这个基准。若仍有额外零特征值则报告 β 为零，否则取最小保留特征值的平方根。参考度量不随变形变化，所以 β 可大于 1。该量只检查压力耦合，不判别屈曲或当前接触切线的正定性。

`542e3a8` 在 `src/physics/vem3d_element.cpp` 对余子式的常量部分做解析积分，再积分与该常量之差。这样避免相邻大单元的积分舍入误差掩盖小面的通量，仍保留非仿射变形的全部求积点。边长 0.02 的正方形连接两个不等截棱锥，面内剪切 0.6，先前出现的假零模态消失。对应 `small_face_pressure` 和 `mixed_projection` 分别核对小面与非仿射压力导数。

## 可复现的正例与反例

按[运行说明](../../docs/development/VEM3D.md#法向富集与加载后的压力谱)执行大剪切例。8 单元立方体有 12 个内面，原有 81 个位移分量和 8 个压力。三分量富集共 125 个代数未知量，单法向共 101 个。指定边界条件后，参考谱仅有 15 个自由位移增量。给定 $u_x=\gamma Y$，γ 从 0、0.2、0.4 到 0.6 时 β 依次为 0.458258、0.437579、0.421783、0.409944。`tests/verify_vem3d.py` 对照应力、反力、体积约束和逐步压力谱。

`tests/verify_vem3d_element.cpp` 中 `finite_pressure_spectrum` 用两个四面体给出反例。固定全部原角点增量，参考共享面法向为 $e_z$。刚体绕 y 轴旋转 90° 时 $J=1$，但 $\operatorname{cof}(F)e_z=e_x$ 与 $e_z$ 正交。法向标量对应的压力列为零，出现一个额外零模态。三分量富集仍给出 β 约 0.522671。仅改变压力基准不能恢复丢失的约束。大转动时优先保留三分量并核验实际加载路径。

## 并行测量的边界

[独立 MPI 基准](../../benchmarks/vem3d/normal_action.md)测试前向通信、单元作用和反向求和，报告最慢进程时间的中位数与虚功误差。若基态梯度在单元内精确恒定，材料切线与余子式也是常量。正交模式满足 $\langle\phi_i\phi_j\rangle=\delta_{ij}$，任意方向可逐模式收缩，只有常数模式与压力耦合。`apply_affine_incompressible_tangent` 显式接收已知基态位移梯度，基准与通用积分逐分量对照。一般 Newton 迭代继续按实际积分点计算，不能把平均梯度代入此特例。

审阅时需区分规则网格上的算子强扩展、真实 PETSc 小规模求解与多机全流程。后者仍需独立实测。固定参考法向何时应切换到完整面迹，也需针对不同加载路径复核。

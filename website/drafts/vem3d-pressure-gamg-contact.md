---
title: "三维 SFVEM 的独立压力、弹性多重网格与接触切线"
description: "怎样在求解器层面区分体积约束、预条件和随接触分支变化的方向导数。"
contentStatus: draft
algorithm: "Displacement–P0 saddle system, elasticity GAMG and contact tangent actions"
sourceReferences: ["https://doi.org/10.1007/s00466-024-02501-4", "https://doi.org/10.1016/j.cma.2024.117258", "https://doi.org/10.1016/j.finel.2026.104586", "https://petsc.org/release/manualpages/PC/PCGAMG/"]
eonsimCommit: "ab90c933d8f50c87e6765f95f8781df1916df93b"
---

# 三维 SFVEM 的独立压力、弹性多重网格与接触切线

本文面向维护多面体固体求解器的开发者。目标是判断一项变更影响物理残量、Newton 切线还是 Krylov 预条件。三项实现共用位移投影，但可用的组合各有边界。

## 完全不可压缩时保留哪个未知量

[VEMHub 三维超弹性 SFVEM](https://www.vemhub.com/167.html)的梯度投影给出积分点的 $F$。[三维高阶弹性工作](https://www.vemhub.com/759.html)讨论了不同阶次和体积锁定。以下独立压力离散来自本项目。对小变形取 $\theta=\operatorname{div}u$，对有限变形取 $\theta=\det F-1$。每个单元 $E$ 的乘子 $p_E$ 压缩为正。

$$
\Pi_E=\int_E W_m(F)\,dV-p_E\int_E\theta\,dV,\qquad
R_p=-\int_E\theta\,dV,\quad
K_E=\begin{bmatrix} K_{uu}|_p & B^T \\ B & 0\end{bmatrix},\quad B=\partial_u R_p .
$$

`src/physics/vem3d_element.cpp` 的 `evaluate_incompressible` 直接计算两行残量。在有限变形下，固定压力仍要对 $-p\,\mathrm{cof}(F)$ 求导。应变能输出只计材料项。`src/physics/vem3d.cpp` 在每个进程的自有位移之后插入本地单元压力，再排列共享位移。取 $p_E=(E_Y/V_E^{1/3})q_E$，两侧同步缩放，保持零压力块。两场共同交给 PETSc 求解。

边界牵引可确定静水压力。若存在常数压力零模态，可固定一个单元的压力，同时重新检查被替换的约束。该检查能拦截不相容的边界体积变化。固定一个常数无法消除其他压力振荡，局部投影满秩也不能证明全局 inf-sup 稳定。

## 多重网格中的两个算子

无接触位移系统中，MatShell 提供真实切线作用，保留自由方程对约束列的导数。供 [PETSc GAMG](https://petsc.org/release/manualpages/PC/PCGAMG/) 聚合的组装矩阵对约束行、列同时消元。`src/physics/vem3d.cpp` 中的 `configure_gamg` 用三个平移和三个绕中心转动构造候选向量，清除受约束分量，在全局自有行上重正交，跳过相关模式。位移按节点分成三分量块。回归通过 `PCMGGetLevels` 核对实际层数。该预条件器尚未求解上述零压力块的鞍点系统。

## 在同一接触分支上求导

[VEMHub 接触工作](https://www.vemhub.com/1309.html)研究二维无摩擦接触。这里沿用 EONSim 的三维点面罚律和增量库仑摩擦。设 $T$ 把多边形节点量映射到从节点和当前主三角形。虚拟面心取所有面节点平均。令 $D$ 为接触外力对当前坐标的导数，则残量的接触作用为

$$
K_c v=-\alpha T^T D(Tv),\qquad
\alpha=1\ \text{或}\ \Delta t^2/4 .
$$

`src/physics/vem3d_interface.cpp` 只在选中的扇区计算局部导数。Jacobi 对角中，同一端点也对面心有贡献，需保留端点至面心和反向两个交叉项。滑移切线可能不对称。试算不写入摩擦历史，接受步才提交。投影换面、开闭及粘滑切换处只能按当前分支解释导数。

## 验证和审查

[双单元拉伸](../../cases/vem3d/sfvem_incompressible.yaml)取 $E_Y=1200$ Pa、$\mu=400$ Pa。有限变形轴向伸长 $\lambda$ 满足 $T=\mu(\lambda-\lambda^{-2})$，两横向伸长为 $\lambda^{-1/2}$，$p=-T\lambda/3$。180 Pa 下独立 Newton 驱动得到 $\lambda=1.17469089$，$p=-70.48145$ Pa。小应变同载荷约束的是散度，几何行列式未必等于 1。

[开发记录](../../docs/development/CODEX_SESSION_LOG.md#2026-12-31--sfvem-独立压力与接触)区分了单元、临时驱动与正式 CI 证据。后续审查应关注非结构网格的压力零模态、多重网格随网格加密的迭代增长，以及几何换面时的接触切线。没有大规模性能结论。

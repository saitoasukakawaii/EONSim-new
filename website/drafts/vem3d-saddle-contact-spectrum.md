---
title: "完全不可压缩 SFVEM 的分块预条件与压力谱"
description: "用接触算例和压力谱分辨离散稳定性、线性求解与体积约束。"
contentStatus: draft
algorithm: "SFVEM P0 saddle action, auxiliary elasticity GAMG and pressure inf-sup tests"
sourceReferences: ["https://www.vemhub.com/167.html", "https://www.vemhub.com/1309.html", "https://doi.org/10.1007/s00466-024-02558-1", "https://petsc.org/release/manualpages/PC/PCFIELDSPLIT/"]
eonsimCommit: "6c759ee0c4dbff1b71392af8aaeee198c410dcc8"
---

# 完全不可压缩 SFVEM 的分块预条件与压力谱

面向维护三维多面体离散与求解器的开发者。目标是分清三件事。一个单元的零能模态数量能否通过检查，给定网格的压力是否可辨识，以及线性系统如何预条件。

## 先确定物理方程

沿用 [VEMHub 三维超弹性论文](https://www.vemhub.com/167.html)讨论的高阶梯度投影思路。下述独立压力、分块方法和接触实现由 EONSim 组合。[VEMHub 的无散投影接触论文](https://www.vemhub.com/1309.html)研究二维无摩擦情形，不提供本项目三维摩擦验证。

压力 $p_e$ 压缩为正。有限变形单元的约束为 $R_p=-\int_e(J-1)\,dV$，令 $B=\partial_u R_p$，于是 $Bv=-\int_e\operatorname{cof}F:\nabla v\,dV$。小变形把 $J-1$ 换成 $\operatorname{div}u$。将 $s_e=E_e/V_e^{1/3}$ 放在变量和测试函数两侧，令 $p_e=s_e q_e$。在给定接触分支的 Newton 线性化点，单元及界面贡献合成为

$$
\mathcal J
\begin{pmatrix}v\\r\end{pmatrix}
=
\begin{pmatrix}
(K_{uu}|_p+K_c)v + B^\top s r\\
s Bv
\end{pmatrix}.
$$

`src/physics/vem3d_element.cpp` 的 `apply_incompressible_tangent` 包含固定压力下余子式的变化。`src/physics/vem3d.cpp` 的 `solve_incompressible` 从冻结点和方向中分别取出位移及压力。接触搜索读取位移数组，散射使用插入单元压力后的全局行号。各进程只存自己的压力，仍交换共享位移。摩擦历史在体积复核通过后提交。

## 给 GAMG 一个弹性子问题

`src/algebra/nonlinear_system.cpp` 中的 `prepare_mixed_metric` 在 PETSc [加法分块](https://petsc.org/release/manualpages/PC/PCFIELDSPLIT/)中分别处理位移和压力。位移预条件矩阵由线性混合投影在参考构形给出，选辅助杨氏模量 $5E/6$ 和泊松比 $1/4$，得到 $\mu=E/3$、体积模量 $5E/9$ 和纵向模量 $E$。这保留正常数体积刚度。位移块消除受约束列，附加支承允许的刚体模式，交由 [GAMG](https://petsc.org/release/manualpages/PC/PCGAMG/) 处理。压力 Schur 补的量级取压力质量除以纵向模量，缩放后对角为 $s_e^2V_e/E_e=E_e V_e^{1/3}$。指定压力基准的行用单位对角。

压力质量只进入预条件。物理压力块仍为零。接触与摩擦切线只进入精确 MatShell。接触刚度很高、材料反差大或变形很大时，这个参考矩阵可能需要更多迭代。当前没有给出加速比或网格无关收敛结论。

## 用压力谱识别伪模态

在全边界固定位移时，常压力是零模态。参考[三维多面体有限弹性网格拓扑研究](https://doi.org/10.1007/s00466-024-02558-1)提出的问题，用本项目实际切线建立小型独立数值检查。在未变形线性化点取 $\mu=1$、$M=\mathrm{diag}(V_e)$，去掉固定自由度。用 $A=K_{\rm dev}+B^\top M^{-1} B$ 定义离散应变范数。构造

$$
S=M^{-1/2}B A^{-1}B^\top M^{-1/2}.
$$

先验证 $B^\top 1=0$。`src/physics/vem3d_element.cpp` 的 `pressure_spectrum` 用 Cholesky 三角求解构造 Gram 矩阵，再用 Jacobi 旋转求谱。只扣除一个常压力模态，特征值不大于 $10^{-10}$ 视为数值零。若仍有零模态，报告 $\beta_h=0$，否则取第二小特征值的平方根。

| 每轴划分数 | 规则六面体的额外零模态数 | 不规则星形多面体的额外零模态数 | 后者的 $\beta_h$ |
|---|---:|---:|---:|
| 2 | 4 | 0 | 0.456758 |
| 3 | 7 | 0 | 0.422634 |
| 4 | 10 | 0 | 0.405206 |

不规则网格在共用内面增加偏移顶点并分四个三角形，两侧共用连续面迹。几何和位移空间都改变了。27 个单元的试验还将长度缩为千分之一并比较全谱。结果限于这些边界条件、离散范数和三档网格。固定一个压力值无法消除额外零模态。解出一个算例也无法证明任意网格的 inf-sup 下界。

## 从算例直接检查

自 `6c759ee` 起，在单进程执行 `eonsim-vem3d case.yaml --pressure-spectrum`。`apps/vem3d_main.cpp` 从实际分区读入面环和约束掩码，在每个连通体上单独检查常压力。压力基准、摩擦或接触罚刚度均不改变该诊断。检测到额外数值零模态时返回 3。稠密谱只用于小网格，规模上限见开发文档。

单位立方体裁剪的八单元 Voronoi 剪切算例在全边界给定位移，剩余 21 个自由位移分量。单进程参考谱的常数核维数为 1，其余七个特征值均正，`beta=0.352236`。实体求解中固定第一个单元的压力为零，解析解为均匀剪切。算例文件给出所有站点和顶点，无需安装网格生成器。

## 复核

源代码 `5b3e947`、`3fc4a3f`、`d821a16` 和 `189489d`。在单进程优化构建运行 `verify_vem3d_element`，可重现上表和十种材料的联合切线作用，最大缩放误差 $1.31\times10^{-14}$ 以内。联合求解回归由 `tests/verify_vem3d.py` 和 `tests/verify_vem3d_interfaces.py` 驱动，PETSc 结果以对应提交的数值 CI 为准。

练习时可以保持全部压力自由度与支承不变，分别改动内面顶点位置和网格尺度，观察超出常数空间的核维数和最小非零特征值。

---
title: "二阶无散度虚元与三维实体壁的瞬态耦合"
description: "从扫掠通量、对称应变和界面虚功构造整体 Newton 系统，并用矩阵自由的 Jacobian 与分块预条件矩阵求解。"
contentStatus: draft
algorithm: "P2/P1 VEM, ALE, NURBS solid, Newton–Krylov"
sourceReferences: ["10.1016/j.cma.2026.119134", "10.1006/jcph.2001.6932", "arXiv:1905.01579"]
eonsimCommit: "fa8f5745583c676a9b229a56b20c2c57e71e82bf"
---

# 二阶无散度虚元与三维实体壁的瞬态耦合

本文面向实现多面体流体和等几何结构的开发者。目标是复核单元质量改变时的功率收支，追踪界面反力，并区分整体 Newton 切线与求解时采用的近似矩阵。[代码版本](https://github.com/saitoasukakawaii/EONSim-new/tree/fa8f5745583c676a9b229a56b20c2c57e71e82bf)和[构建入口](../../cases/vem_flow3d/README.md)给出对应实现。

## 离散变量和应力

沿用[固定域二阶空间](vem-flow3d-quadratic-vessel.md)的面三角扇迹和一次压力。每个单元用净通量与三个一次散度矩表示虚速度的散度。三个内部矩由约束消去。单元常压力保留在全局系统，三个压力斜率由包含惯性、网格输运和体力的内部动量方程恢复。虚速度的散度和投影场的点值散度要分开检验。

在当前物理域取常密度 $\rho$ 和动力黏度 $\mu$。令 $P$ 是二次 $H^1$ 投影，$D$ 是多项式自由度采样，$N=I-DP$。$G_4$ 是二次基乘积的体积积分矩阵，$n_b$ 是迹节点数。稳定化质量和黏性算子分别取

$$
M=P^TG_4P+\frac{|K|}{n_b}N^TN,\qquad
A=H_\varepsilon^T G_\varepsilon^{-1}H_\varepsilon+h_K N^TN .
$$

$H_{\varepsilon,ij}=(2\varepsilon(p_i),\varepsilon(v_j))_K$ 通过面牵引积分和体积均值计算。$G_\varepsilon$ 在去除六个刚体模态后的 24 维多项式空间上构造。应变能项直接使用 Cholesky 因子作用。这样转动不产生虚假黏性耗散。质量采用投影近似，已验证多项式对上的积分，尚没有一般虚元上的精确 $L^2$ 投影结论。

## 移动网格上的质量与功率

用下标 0、1 表示上一步和当前试算构形。网格顶点在时间步内直线运动，界面面心和边中点跟随顶点。记 $F$ 为按步内有向面积积分的法向网格速度加权面质量。两个二次迹和一次网格速度的乘积为五次多项式。每个面的时间平均面积向量可以由两个端点的边向量精确求得。另由闭合面的扫掠体积复核体积变化，并检查时间步内的体积极小值。

令 $H=(M_1-M_0)/\Delta t-F$，$C$ 为负网格速度的直接投影对流。将 $DP$ 分为常数部分 $S_0$ 和其余多项式部分 $S_1$。本实现采用

$$
A_w=S_0^T H S_1+\tfrac12 S_1^T(H+C-C^T)S_1
    +\tfrac12(I+S_0+S_1)^T H N .
$$

由 $S_0^THS_0=0$ 和 $S_0+S_1+N=I$ 可得 $A_w+A_w^T=H$，且常值速度被 $A_w$ 消去。惯性与网格输运配对后有

$$
u_1^T\left(M_0\frac{u_1-u_0}{\Delta t}+A_wu_1\right)
=\frac{\|u_1\|_{M_1}^2-\|u_0\|_{M_0}^2+\|u_1-u_0\|_{M_0}^2}{2\Delta t}
-\frac12 u_1^TFu_1.
$$

乘以密度后各项单位为 W。程序的 `grid_power_defect` 检验网格输运功率加扫掠边界功率与质量变化项之差。物理对流 $C_f(u,u)$ 仍为直接投影形式，必须单独计入总功率。上述恒等式只约束网格项。

## 结构与流体如何联立

实体为两端夹持的有限厚度 NURBS 直管，材料为可压缩对数体积项 Neo-Hookean，结构在参考域积分。当前未知量按自由流体速度 $u_f$、结构控制速度 $v_s$、单元压力均值 $p$ 排列。用 $T$ 表示内表面到离散流体边界的速度映射。控制位移由 $d_1=d_0+\Delta t\,v_s$ 更新。变形延拓到流体内部，所有试算几何均从参考顶点生成。

$$
r_f=\rho M_0 (u_1-u_0)/\Delta t+
 \mu A u_1+\rho C_f(u_1,u_1)+\rho A_wu_1-B^Tp-f ,
$$

$$
r_s=M_s(v_s-v_s^0)/\Delta t+f_{\rm int}(d_1)-f_{\rm ext}+T^Tr_{f,\Gamma}.
$$

同时求解自由流体动量行、$r_s=0$ 和 $-Bu_1=0$。代入 $u_\Gamma=Tv_s$ 后，流体对壁的力为 $-T^Tr_{f,\Gamma}$。压力常数由运动壁平衡决定。全边界给定速度时改为固定一格压力并在输出前去体积均值。给定网格与实体壁两种模式互斥。

控制点的有理插值只在流体侧顶点评价。角点平均给出面心，两个端点平均给出每条边中点。二次流体迹在这段边界上受分片线性运动学约束。界面功相消检验针对这个离散映射，流体曲面仍有几何误差。

## Jacobian 与 PETSc

每次 Newton 迭代都在同一试算状态构造残量与切线。速度方向包含 $C_f(u,z)+C_f(z,u)$。结构块使用材料一致切线。几何部分在保持流体迹和常压力不变时，对每个活动顶点坐标用中心差分，步幅为 $\epsilon_{\rm mach}^{1/3}h_K$。把结果存为局部方向导数，再乘上控制速度到顶点位移的映射。迹本身的变化另以解析作用计入。回溯需要减小原始残量与散度构成的联合范数。收敛后才更新历史状态。

`MatShell` 对 Krylov 向量施加完整方向导数。各进程按需取值，把单元贡献按全局行相加。小型结构状态有复制，实体内力和切线在一个进程计算。右预条件 FGMRES 用单独的 COO 矩阵

$$
P_c=\begin{pmatrix}D_c&-B_c^T\\-B_c&0\end{pmatrix},\qquad
S_p=-B_c\,\mathrm{diag}(D_c)^{-1} B_c^T .
$$

$D_c$ 保留旧构形惯性、对称应变和实体质量与材料切线。两个耦合块保留约束映射，预条件中省去对流和几何微分。FieldSplit 采用完整块三角分解，主块使用 GAMG，压力块使用 SELFP 近似上的 Jacobi。此处“完整”指分解形式，子问题求逆是近似的。会话在图不变时复用 Mat、KSP、COO 索引和通信计划，更新数值并重新检查未缩放的 $b-Jx$。该方法仍存储预条件矩阵，单元上按列生成其主块存在成本。

## 验证和复核建议

使用[算例说明](../../cases/vem_flow3d/README.md)中的 Release 命令，运行 `ctest --test-dir build/release -R '^vem_flow3d_' -V`。下表为单机双进程原生 MPI 测试。扭曲的八单元网格以 $(0.4,0,0)$ 平移，令 $X=x-0.4t$，$u=(1+t^2)(y^2,z^2,X^2)$，$p=(1+t^2)(X-0.5-2(y-0.5)+0.3(z-0.5))$。体力由连续方程代入得到。固定终止时间 0.16，误差取末步迹节点上的最大绝对值，速度同时检查投影值。

| 时间步 | 速度误差 | 压力误差 |
|---|---|---|
| 0.08 | 6.48958e-4 | 2.82562e-2 |
| 0.04 | 3.31964e-4 | 1.41305e-2 |
| 0.02 | 1.67056e-4 | 7.06519e-3 |
| 0.01 | 8.36767e-5 | 3.53257e-3 |

时间精度符合一阶后向 Euler。另用随时间线性变化的解检查二次速度、一次压力再现。ALE 匀速流检验不一定触发 Krylov，分块求解还需检查平移剪切和实际运动管壁。16 单元直管两步在 1、2、4 进程上，取非线性容差 1e-9 和线性容差 1e-11，散度 L² 低于 7.38e-12，全部离散界面样点的运动学误差低于 4e-16，机械功率收支残差低于 5.54e-14 W。它们使用验证参数，尚无患者几何、接近不可压缩管壁、高雷诺数或多节点性能证据。可进一步在多组网格、不同管壁刚度和时间步上比较主块与压力近似的迭代增长。

源码按功能分布在 `src/fem/vem_flow3d_quadratic.cpp`、`src/fem/vem_flow3d_ale2.cpp`、`src/physics/vem_flow3d_transient2.cpp` 和 `src/algebra/vem_flow3d_petsc.cpp`。对应测试为 `verify_vem_flow3d_quadratic`、`verify_vem_flow3d_ale2`、`verify_vem_flow3d_transient2`、`verify_vem_flow3d_vessel2`、`verify_vem_flow3d_petsc` 及命令行对照。

## 文献与实现边界

- [Huang 与 Wang，2026，摘要](https://doi.org/10.1016/j.cma.2026.119134)讨论多面体面辅助剖分。[Beirão da Veiga、Dassi 与 Vacca，第 5.3 节](https://arxiv.org/pdf/1905.01579#page=19)给出散度矩约化。这里的瞬态质量及网格输运采用本项目的离散构造。
- [Beirão da Veiga 等，式 (51) 与 Remark 4.2](https://arxiv.org/pdf/2007.09130#page=19)讨论对称梯度投影的核。本文采用三维 24 模态的应变投影。
- [Farhat、Geuzaine 与 Grandmont，2001，摘要](https://doi.org/10.1006/jcph.2001.6932)说明离散几何守恒与常值保持。[Bazilevs 等，第 2.4 节式 (21)](https://www.oden.utexas.edu/media/reports/2006/0605.pdf#page=8)给出等几何血管整体耦合弱式。本实现使用多面体流体和显式网格延拓。
- [PETSc 分块 Schur 预条件说明](https://petsc.org/release/manualpages/PC/PCFieldSplitSetSchurPre/)见 Notes 中的 selfp。[GAMG 说明](https://petsc.org/release/manualpages/PC/PCGAMG/)给出多层设定和向量问题的近零空间建议。

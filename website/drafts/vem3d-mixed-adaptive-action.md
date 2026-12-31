---
title: "三维 SFVEM 怎样选投影阶次并消去单元压力"
description: "从混合泛函推导凝聚切线，解释为什么压力会改变秩判据，以及怎样用单元方向导数验证 PETSc MatShell。"
contentStatus: draft
algorithm: "Rank-adaptive SFVEM with condensed cell pressures and exact tangent actions"
sourceReferences: ["https://doi.org/10.1016/j.cma.2024.116826", "https://doi.org/10.1007/s00466-024-02501-4"]
eonsimCommit: "0ccea846e80a52adb6208092a8a6459db063b236"
---

# 三维 SFVEM 怎样选投影阶次并消去单元压力

六面体可用的梯度阶次，到了正八棱柱上可能留下额外零能模态。即使纯位移算子通过了秩检验，换成常压力后也要重新检查。原因在于压力的离散空间决定了哪些体积变形会产生刚度。

## 先确定压力方程

记参考体积为 $V$，$\langle f\rangle=V^{-1}\int_E f\,dV$。每单元保留一个常压力 $p$，取压缩为正。体积模量 $K=E_Y/[3(1-2\nu)]$ 有限且为正，$E_Y$ 为杨氏模量。混合势能为

$$
\Pi_E(u,p)=V\left(\langle W_{\rm iso}\rangle-p\langle\theta\rangle-\frac{p^2}{2K}\right).
$$

小应变下 $\theta=\nabla\cdot u$，$W_{\rm iso}=\mu\|\operatorname{dev}\varepsilon\|^2$。有限变形下 $F=I+\nabla u$，$J=\det F$，$\theta=J-1$，$W_{\rm iso}=\mu(J^{-2/3}\operatorname{tr}(F^T F)-3)/2$。两种情形均有

$$
R_p=-V(\langle\theta\rangle+p/K)=0,\qquad p=-K\langle\theta\rangle .
$$

静态凝聚将体积能变成 $VK\langle\theta\rangle^2/2$。同一位移场下，逐点体积能与该项的差恰为 $VK\,\operatorname{Var}(\theta)/2$。这解释了为什么限制单元平均体积变化能减弱局部过硬，也提示我们检查未被压力观测的模式。$K\to\infty$ 时压力块趋于奇异，当前消元不再适用。没有从单元秩推出全局 inf-sup 稳定性。

## 在参考构形选阶

沿用[混合面矩的构造](vem3d-stabilization-free.md)。梯度次数为 $\ell$，增强矩条件取 $u-\Pi u$ 与 $P_{\ell-1}$ 正交。对 $q\in P_\ell$ 分部积分，剩余梯度矩由面上 $(u-\Pi u)q\,n_j$ 积分决定。每个平面面片按顶点均值分成三角扇，面心位移由节点平均给出。自适应模式允许凹面和凹多面体，要求对应顶点均值均为严格星心，验证面扇绕数、边定向以及单元的总立体角。

用 $m=\binom{\ell+3}{3}$ 个正交多项式表示每个梯度分量。纯位移小应变算子最多提供 $6m$ 个独立应变系数。常压力只约束一个体积平均量，其余每个模态只能留下五个偏应变分量，因此上限为 $5m+1$。从一阶开始，跳过上限小于 $3n-6$ 的阶次。对剩余候选，直接检查无量纲应变算子的列秩，使用带主元的二次正交化，阈值取首主元范数的 $10^{-10}$。选择首个秩等于 $3n-6$ 的阶次。到达上限仍失败时停止求解并给出单元编号。

高阶单项式先按顶点协方差缩放。构造 Gram 矩阵时，齐次次数为 $d$ 的体积矩可用面上积分乘 $3/(3+d)$ 获得。为抑制病态几何放大的舍入误差，三阶及以上在解出面矩后施加两次幂等的仿射补投影。非线性材料在体积点计算。积分精度覆盖 Gram 矩阵，通常不能精确积分全部非线性响应。

## 切线中不可漏掉的两项

记 $b=\partial\langle\theta\rangle/\partial u$。局部混合切线的非对角块为 $-Vb$ 和 $-Vb^T$，压力块为 $-V/K$。消元得到

$$
K_{\rm cond}=K_{uu}|_p+VKbb^T,\qquad
K_{\rm cond}v=K_{uu}|_p v + VK b(b^Tv).
$$

固定压力时 $P=P_{\rm iso}-p\,\operatorname{cof}F$，仍须对余子式求导。第二项来自压力本身随位移的变化。只在收敛后输出压力、只替换应力或忽略其中一项都会使内力和切线不一致。小应变时只需给常数模态完整体积刚度，其余模态使用偏应变刚度。

`src/physics/hyperelastic.cpp` 中 `mixed_nhk_from_displacement_gradient` 复用现有等容项并引入固定压力。`src/physics/vem3d_element.cpp` 中 `project` 在所属进程建立只读几何，`evaluate` 与 `apply_tangent` 共用梯度和材料响应。有限变形时先求平均体积变化，再在同一积分规则上计算应力、切线及压力耦合。方向算子将 $\delta F$ 与材料导数收缩后按正交模态回传，仅需长度 $3n$ 的压力耦合向量，不生成 $3n\times3n$ 单元矩阵。

`src/physics/vem3d.cpp` 将切线作用注册为 `NonlinearAssemblyPhases::jacobian_action`。驱动同步共享节点、累加远端贡献并设置约束单位行。Newmark 以加速度为未知量，作用为 $Mv+\Delta t^2 K_{\rm cond}v/4$，节点质量只由 owner 计一次。试探构形的积分点翻转触发集体拒绝，残量评价不提交状态。预条件矩阵仍然组装，因此不能由局部存储变化推断整个求解器的峰值内存或加速比。

## 验证与审查

- [单元核回归](../../tests/verify_vem3d_element.cpp)分别检查离散能量导数、内力导数与组装矩阵乘积。另用 $u=(a xz,b yz,0)$ 在中心对称立方体上验证 $\langle J-1\rangle=ab/3$，这能发现用平均梯度的行列式代替行列式平均值的错误。
- [近不可压测试](../../cases/vem3d/sfvem_mixed.yaml)取 $\nu=0.4999$，同一非仿射位移下逐点与凝聚体积能相差 112.4925 J。[凹棱柱](../../cases/vem3d/sfvem_star.yaml)验证局部压力、面积权重和反力。正八棱柱用固定 P₂ 失败与自适应 P₄ 成功互相对照。
- [执行命令与记录](../../docs/development/CODEX_SESSION_LOG.md#2026-12-31--自适应混合-sfvem)。下一步需在多种网格族检查压力棋盘模态及接近不可压缩极限时的位移收敛，并比较 Krylov 迭代和组装预条件矩阵的成本。

## 参考范围

Xu 与 Wriggers 的[三维线弹性工作](https://www.vemhub.com/90.html)第 4.2、6.1 节给出高阶投影与特征值分析。Xu、Peng 与 Wriggers 的[三维超弹性工作](https://www.vemhub.com/167.html)式 (41)–(52)、(75)–(77)讨论梯度投影与线性化。分片线性面迹、逐单元实际秩判据、上述常压力凝聚及 MatShell 实现为本项目的扩展。

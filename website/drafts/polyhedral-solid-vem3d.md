---
title: "在多面体上计算超弹性碰撞"
description: "从面权重构造三维虚拟元，用斜面冲击校核法向力、隐式时间积分和并行装配。"
contentStatus: draft
algorithm: "First-order conforming VEM and implicit Newmark"
sourceReferences:
  - "https://arxiv.org/abs/1311.0932"
  - "https://opensees.github.io/OpenSeesDocumentation/user/manual/analysis/integrator/Newmark.html"
  - "https://petsc.org/release/manualpages/SNES/SNESSetFunctionDomainError/"
eonsimCommit: "3022e3cef2ae4b18acd8151b5701f5d4c3d605ef"
---

# 在多面体上计算超弹性碰撞

本文面向熟悉有限元弱式、想要检查三维虚拟元程序的读者。以质量为 4 kg 的自由块体为例，运动方向与全局坐标轴斜交。在转到刚性平面的法向坐标后，三维数值结果可以用两个标量位移复核。这个例子也能暴露共享接触节点重复装配的问题。

## 从面环到投影

设参考单元体积为 $V$，有 $N$ 个顶点 $X_a$。采用一阶位移型虚拟元，边迹线性，面取保持顶点均值的线性投影。单元和各面都要求凸。下列公式说明 `3022e3c` 采用的积分、稳定和质量近似。一般的多面体弹性投影背景见 Gain 等[论文摘要](https://arxiv.org/abs/1311.0932)。本文的有限变形能量、接触和质量组合需分别检验。

在一个 $m$ 边形面 $f$ 上，用面顶点均值和各条边构造面积为 $A_i$ 的三角形。中心值取各顶点值的平均，三角形三顶点均分面积，故第 $i$ 个顶点的面积权重为

$$
w^f_i = \frac{|f|}{3m}+\frac{A_{i-1}+A_i}{3}.
$$

该规则对仿射函数精确，且相邻单元只需约定同一面环。令 $n_f$ 为外法向，$h_f$ 是单元顶点均值 $\bar X$ 到面的距离。由散度定理和各面锥体的体积一阶矩得到

$$
g_a = \frac1V\sum_{f\ni a} w^f_a n_f,\qquad
w_a = \frac{V}{4N}+\frac14\sum_{f\ni a}h_f w^f_a .
$$

$g_a$ 是平均形函数梯度，$w_a$ 用于体力和节点集总质量。可直接验证 $\sum_a w_a=V$、$\sum_a g_a=0$ 和 $\sum_a X_a\otimes g_a=I$。面上的辅助三角形只计算几何矩。体内没有人为添加四面体自由度。

## 从投影得到内力和切线

令 $u_a$ 为顶点位移，$F=I+\sum_a u_a\otimes g_a$，$J=\det F$。将仿射位移投影从节点值中扣除，得矩阵
$R_{ab}=\delta_{ab}-1/N-(X_a-\bar X)\cdot g_b$。取参考剪切模量 $\mu$，定义

$$
\Pi_E=V\,W(F)+\frac{\alpha}{2}\sum_a\left|\sum_b R_{ab}u_b\right|^2,
\qquad \alpha=2\mu V^{1/3}.
$$

$W$ 为单位参考体积的应变能，$\alpha$ 的单位是 N/m。记 $P=\partial W/\partial F$，$\mathcal A=\partial P/\partial F$。内力和切线分别为

$$
f_{ai}=V P_{ij}g_{aj}+\alpha(R^TRu)_{ai},\qquad
K_{ai,bk}=V g_{aj}\mathcal A_{ij k\ell}g_{b\ell}
+\alpha(R^TR)_{ab}\delta_{ik}.
$$

任意仿射位移都被 $R$ 消去。叠加刚体转动时 $Ru$ 只发生转动，所以其范数保持不变。应力只报告材料项。稳定项的尺度是本实现的选择，不能推断它对任意长细比、强畸变或近不可压缩材料都足够。

## 平面接触与隐式动力学

单位法向 $n$ 指向允许区域，平面常数 $d$ 为有符号距离，$g=n\cdot(X+u)-d$。将选定外表面上的权重累加为节点面积 $A$。用 $k$ (N/m³) 定义罚能 $\tfrac12 kA\min(g,0)^2$。穿透时，残量增加 $kAgn$，切线增加 $kA n\otimes n$。无穿透时两者为零。合力输出使用实体所受力的符号。有限罚刚度会允许穿透。

取 Newmark 的 $\gamma=1/2,\ \beta=1/4$。令步长为 $h$，用加速度 $a_{n+1}$ 作为未知量。已接受的状态生成预测量
$u_* = u_n + h v_n + h^2 a_n/4$，随后

$$
u_{n+1}=u_*+h^2a_{n+1}/4,\qquad
v_{n+1}=v_n+h(a_n+a_{n+1})/2.
$$

平衡残量为 $Ma_{n+1}+f_{\rm int}-f_{\rm ext}-f_{\rm contact}$，对应切线为 $M+(h^2/4)(K+K_c)$。初位移为零，自由分量的初加速度由外力与初始接触力之和除以集总质量。先用 SNES 求解并复算原始反力和约束残量，再更新位移与速度。试算 $J\le0$ 时，各进程在结束当次远程装配后共同拒绝试探点。回溯失败会终止求解。

## 实现和并行边界

- `src/core/vem3d_case.cpp` 校验网格与支座并分配体力、面力、质量和接触面积。`src/mesh/vem3d_partition.cpp` 在根进程按连续单元范围分区，通过 `MPI_Scatterv` 发送局部数据。第一处入射单元所在进程拥有该节点。
- `src/physics/vem3d_element.cpp` 的 `project` 和 `evaluate` 处理几何和材料。参考投影在分区后缓存，每个单元的响应只由一个进程插入。局部稠密切线空间为 $O(N^2)$，当前直接形成 $R^TR$ 需要 $O(N^3)$ 算术。
- `src/physics/vem3d.cpp` 在节点拥有者处加入惯性、外载和接触项。`NonlinearSystem` 同步共享自由度并处理跨进程行。静力按比例分级加载，动力学保持外载恒定。`src/io/vem3d_output.cpp` 对已接受步输出分片数据。预处理需要根进程内存，未测大规模性能。

## 斜面冲击的独立校核

[算例](../../cases/vem3d/oblique.yaml)有两个并排立方体。$n=(0,0.6,0.8)$，初始间隙 0.012 m，速度 $-n$ m/s。材料 $E=1000$ Pa，$\nu=0$，密度 2 kg/m³。对每平方米横截面，底层和顶层的等效质量各为 1 kg。设两层沿法向的位移为 $q_0,q_1$，伸长比 $\lambda=1+q_1-q_0$。此时 Neo-Hookean 名义应力为 $p=500(\lambda-1/\lambda)$ Pa。两层满足

$$
\ddot q_0=p+4000\max(0,-0.012-q_0),\qquad
\ddot q_1=-p .
$$

[回归脚本](../../tests/verify_vem3d.py)的 `oblique` 函数用二分法求每步伸长比，独立核对接触力、能量、张量应力及位移。将法向接触合力按梯形公式积分，检查总动量的改变。时间步为 0.005 s，第 8 步合力达到 127.199443 N。第 16 步力为零，第 17 步再次接触。第 30 步两层均向外运动。接触切换时不能假设离散机械能精确守恒。

源码 `3022e3c`，Release、PETSc 3.23.7、本地 1/2/4 进程。单元有限差分核对中，功和切线最大归一化误差分别为 1.54×10⁻⁹、2.14×10⁻⁹。四层五棱柱压缩另验证过单进程试探失败后的全体回溯。实际命令和证据范围见[会话记录](../../docs/development/CODEX_SESSION_LOG.md#2026-12-22--三维多面体固体-vem)，复现命令见[手册](../../docs/development/VEM3D.md)。这些证据只覆盖小算例和选定的离散时间步。空间收敛阶、罚参数极限、摩擦接触和多节点扩展性未验证。

## 参考

- Gain、Talischi、Paulino，[多面体弹性虚拟元](https://arxiv.org/abs/1311.0932)，摘要中的三维多面体线弹性与一致性背景。
- [OpenSees Newmark Integrator](https://opensees.github.io/OpenSeesDocumentation/user/manual/analysis/integrator/Newmark.html)，第 3.2.6.5 节 的位移、速度更新公式与平均加速度参数。
- [PETSc SNESSetFunctionDomainError](https://petsc.org/release/manualpages/SNES/SNESSetFunctionDomainError/)，Notes 中的函数定义域错误与线搜索行为。运行证据采用仓库锁定版。

---
title: "小流量边界与四面体均匀流"
description: "从八节点立方体出发，区分边界流量失衡、仿射数据舍入和单元梯度消去误差。"
contentStatus: draft
algorithm: "不可压流体边界相容性检查"
sourceReferences: ["src/physics/fluid_boundary.cpp", "include/eonsim/fluid_residual.hpp"]
eonsimCommit: "a2c4270c8d70c27280e8b3e19167bca38ac75334"
date: "2026-12-22"
---

# 小流量边界与四面体均匀流

在八节点单位立方体上，只给入口规定向内的 $10^{-12}$ m/s 速度，其余边界法向速度为零。即使非线性残量达到绝对容差，边界数据仍然违背质量守恒。本文说明如何在求解前识别这类配置，并给出检验均匀流的单元算例。

## 从连续性方程到离散通量

假定流体不可压、域固定且连通、无质量源。对 $\nabla\cdot u=0$ 积分得 $\int_{\partial\Omega}u\cdot n\,dA=0$，其中 $n$ 是外法向。法向速度完全给定时，压力定标不能补偿边界通量失衡。若出口留有法向速度自由度，出口流量则由求解器计算。

对边界面 $F$、节点 $a$ 和笛卡尔分量 $c$，先合并交线上的分量约束，再计算

$$
w_{Fac}=\int_F N_a n_c\,dA,\qquad q_{Fac}=w_{Fac}u_{ac}.
$$

$w$ 的单位是 m²，$q$ 的单位是 m³/s。两个端面最终流量相等、启动时间不同，启动阶段仍可能失衡。因此，求解器把相同启动时间的贡献归为一组，各组独立检查

$$
\left|\sum q_{Fac}\right| \leq
10^{-11}\sum |q_{Fac}| + \sum |w_{Fac}|\,\delta u_{ac}.
$$

常值速度的 $\delta u$ 为零。对仿射数据 $v+G(x-x_0)$，早期实现取 $16\epsilon$ 乘以该分量各乘积项的最大绝对值作为舍入余量，$\epsilon$ 为双精度机器精度。这个估计只用于比较。它允许 $0.3-0.1\times3$ 的数值残余，同时仍能检出同一算例中额外的 $10^{-12}$ 流量。各进程只归约每组的三个标量，无需汇集节点场。

在 `915929f` 中增加了远原点保护。令 $L_j$ 为同一连通域在坐标方向 $j$ 的跨度。补偿求值后使用

$$
\delta u_i=\min\left(|u_i|,16\epsilon\max_j |G_{ij}|\min(|x_j-x_{0j}|,L_j)\right).
$$

这样把 $-x$ 改写为 $2^{50}-(x+2^{50})$ 时，单位立方体的误差尺度仍由域内速度变化决定。两种写法在封闭立方体均因净流量为 $-1$ 被拒绝。对应的 `tagged_fluid_verification` 还覆盖 $2^{60}$ 和交线冲突。

## 单元内的常量场

四面体一阶形函数之和为 1。对任意节点量 $s$，有

$$
\nabla s_h = \sum_{a=1}^3 (s_a-s_0)\nabla N_a.
$$

先相减可使相同的节点值产生精确的零梯度。在偏斜四面体上，分别求出四个乘积再相加可能留下舍入误差。压力梯度可这样计算，动量弱式中的 $-\int_\Omega p\nabla N_a\,dV$ 仍须使用原压力。

## 实现和验证

源码为 `a2c4270`。[边界准备](../../src/physics/fluid_boundary.cpp)按面累加，按节点所有者生成约束。[单元梯度](../../include/eonsim/fluid_residual.hpp)由残量与解析切线共用。[算前检查](../../docs/schema/README.md#独立三维流体)返回时尚未迭代。

在 PETSc 3.23.7 的 Release 构建中，可使用以下选测。详细命令和两轮结果见[开发记录](../../docs/development/CODEX_SESSION_LOG.md#2026-12-22--流体边界与均匀流)。

```bash
ctest --preset release -R '^(tagged_fluid_verification|fluid_element_jacobian|case_schema)$' --output-on-failure
```

- [标签边界](../../tests/verify_tagged_fluid.py)在 1、2 进程下保留等量进出的小流量解，拒绝缺失出口、启动时间冲突和交线速度冲突。旋转通道各组节点速度与压力分量的最大绝对误差均小于 $2.71\times10^{-14}$。
- [单元检验](../../tests/verify_fluid_element.cpp)在偏斜 Tet4 上规定均匀速度 $(10,20,30)$，历史速度相同且压力为零，所得残量逐项为零。16 组雅可比方向导数最大相对误差为 $1.15\times10^{-10}$。
- [检查与重启](../../tests/verify_case_schema.py)对照单进程和双进程的自由度、边界约束与图项数量，并核对已完成的重启文件未被改写。

边界相容只约束总通量，局部质量误差仍要检查散度。上述测试没有验证多个不连通流体域的独立压力基准，也没有测量性能。可将立方体边长缩小十倍，检验流量和判据右侧是否同样缩小百倍。

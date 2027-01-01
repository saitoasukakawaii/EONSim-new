---
title: "三维混合 SFVEM 如何处理纤维材料的压力和伸长比"
description: "从单元体积势推导固定压力应力与凝聚方向导数，用非仿射变形和双层受限拉伸验证实现。"
contentStatus: draft
algorithm: "Cellwise pressure condensation for anisotropic hyperelastic SFVEM"
sourceReferences: ["https://doi.org/10.1007/s00466-024-02501-4", "src/physics/hyperelastic.cpp", "src/physics/vem3d_element.cpp"]
eonsimCommit: "d0d53e6efcc37235c2d53acc0e0d8e9cf31051e2"
---

# 三维混合 SFVEM 如何处理纤维材料的压力和伸长比

[VEMHub 收录的三维超弹性 SFVEM](https://www.vemhub.com/167.html)给出了用高阶投影梯度计算超弹性响应的思路。EONSim 在[单元常压力与自适应阶次](vem3d-mixed-adaptive-action.md)的基础上，进一步把体积能、纤维能和可观测伸长比分开处理。以下推导针对仓库实现。

## 压力来自哪一项

令 $F=I+\nabla u$，$J=\det F$，尖括号表示参考体积加权平均。将原材料能写为 $W_m(F)+U(J)$。用单元常数 $t,p$ 表示体积比和压缩为正的压力。单元势能为

$$
\Pi_E=V\{\langle W_m(F)\rangle+U(t)-p(\langle J\rangle-t)\}.
$$

对 $p,t$ 分别取驻值得到 $t=\langle J\rangle$ 和 $p=-U'(t)$，两者在单元内消去。积分点第一 Piola 应力为 $\partial_F W_m-p\,\operatorname{cof}F$。程序累计 $J-1$ 的平均值以保留极小变形，并在接近单位体积比时使用对数余项计算能量。

HGO 的纤维项使用等容不变量。HGO-MA 的纤维项依赖完整变形，单独替换 $U$ 仍会留下纤维对平均正应力的贡献。在受限拉伸中，两个算例即使有相同的 $p$，也可能给出不同的横向反力。后处理应分别查看 `pressure` 和 `cauchy`。

## 压力改变时如何作用切线

记 $b=\partial_u t$。在给定方向 $v$ 时，一致切线作用满足

$$
K_E v = K_{p\,\mathrm{fixed}} v+V U''(t)\,b(b^Tv).
$$

固定 $p$ 时仍要对余子式求导。纤维本构在一个自动微分方向上传播 $\delta F$，得到 $\delta P$。凝聚项使用一次单元内积。QUAD、M94、ST91 的 $U''(t)$ 分别是 $K$、$K/t^2$、$K(1+t^{-2})/2$。三者在 $t=1$ 时恰好相同，单测无变形状态会漏掉曲率计算错误。

## 用两种变形区分实现错误

1. 对居中立方体施加 $u_z=axy$，参考方向 $f_0=e_x$。即使 $\langle F\rangle=I$，物理伸长比 $\langle\sqrt{1+a^2y^2}\rangle$ 仍大于 1，且小于均方根。单元测试用二阶、四阶矩与余项界检查结果，并叠加刚体转动检查客观性。另用非均匀 $J$ 核对 $U(\langle J\rangle)$ 和压力。
2. [双层受限拉伸](../../cases/vem3d/sfvem_fiber_layers.yaml)采用 HGO 配 ST91 和 HGO-MA 配 M94。每层 $F=\mathrm{diag}(J,1,1)$，独立二分求解轴向应力平衡。300 Pa 下两个体积比分别约为 1.10046308 和 1.07834632。第一层两族伸长比均为 $\sqrt{0.64J^2+0.36}$，第二层为 $1,J$。这项仿射试验可校验应力与反力，单靠它无法区分逐点体积能和凝聚体积能。

代码和验证命令见[开发记录](../../docs/development/CODEX_SESSION_LOG.md#2026-12-31--混合-sfvem-纤维材料)。材料参数为验证值。当前方法要求有限体积模量，尚未从上述算例证明任意多面体网格的全局混合稳定性。MatShell 仍采用组装预条件矩阵。

---
title: "如何把 Windkessel 的周期初压修正应用在周期末"
description: "区分初始电容压力与末端检查点的修正量，说明多出口联动和周期验证。"
contentStatus: draft
algorithm: "WK3 cycle response"
sourceReferences: ["scripts/fsi_1d/periodic.py", "scripts/fsi_1d/response.py", "src/physics/fsi/periodic_rcr.hpp"]
eonsimCommit: "a965223"
---

# Windkessel 的周期初压和检查点修正

## 给定流量的周期解

给定一段完整流量波形，在恒定远端压下，电容方程为
\(C\dot P_c=Q-(P_c-P_d)/R_d\)。经过一个周期，初压扰动只剩
\(a=\exp[-T/(R_d C)]\) 倍。入口相位、流量正负号和积分约定都必须与原计算相同。

设循环映射为 \(F(x)=ax+b\)，\(x=P_c(0)\)，一次计算得到残差
\(r=F(x)-x\)。从周期起点算，目标初压是 \(x+r/(1-a)\)。从已经算完的检查点出发，目标初压也可写成 \(F(x)+ar/(1-a)\)。混用这两个增量会重复加入一次残差。

## 允许出口之间重新分配流量

改变一个出口的初压时，其他出口也会响应。固定其他初始场，对简化的 1D 网络逐个扰动电容初压，在同相位读取全部末端电容压力，构造响应矩阵 \(J\)。在局部线性近似下，末端检查点的更新为

\[
\Delta P_{c,T}=\omega J(I-J)^{-1}r.
\]

这里近似的是电容子系统的一周期映射。其余流固状态也有历史，1D 近似可能无法代表 3D 的局部响应。求解小型线性方程组前应检查矩阵谱半径、条件数和扰动减半的结果。受限松弛时统一缩放整个向量，以保留联动方向。

## 状态、验证和失效模式

在 EONSim 的 endpoint_linear 模式下，下一步的旧流量来自已接受的速度场。保持该速度不变时，端口总压和电容压力要平移相同数值。重启入口核对时钟、标签和两种压力，再更新电容变化率。该步骤用于周期预计算，不能把加速过程当作连续的物理瞬态。

在版本 a965223 中，运行 `python tests/test_periodic_rcr.py` 可验证线性斜坡、反流、相位旋转、独立与耦合映射、信赖范围和不完整历史。另有 128 核状态核验和双破口算例对照，见开发会话日志 2026-12-28 的周期初始化条目。这个例子提示应分别报告总储血量漂移、各支波形和实际用时。某一出口的正漂移与另一出口的负漂移可以抵消。合计值接近零时，仍需逐支检查。

参考 Pfaller 等的 [On the periodicity of cardiovascular fluid dynamics simulations](https://pmc.ncbi.nlm.nih.gov/articles/PMC9831274/) 中关于 cyclic error 与 asymptotic error 的讨论。这里利用 1D 扰动估计耦合矩阵的实现为本项目的数值试验。

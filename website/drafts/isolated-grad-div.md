---
title: "在同一四面体上比较两种散度惩罚系数"
description: "保留原有动量稳定项，单独检查 svFSI 梯度度量对残差和导数的贡献。"
contentStatus: draft
taskId: "FSI-GRAD-DIV"
pullRequest: "199"
baseCommit: "8277b85"
date: "2026-12-19"
---

# 在同一四面体上比较两种散度惩罚系数

## 比较的量

在一次仿射四面体上，基函数梯度和速度散度在单元内恒定。散度惩罚项对第 $a$ 个测试函数的贡献可写为

$$
V \nabla N_a\,(\nabla\cdot u)\sum_q w_q\,\tau_C(q),
\qquad \sum_q w_q=1 .
$$

选取第四个局部顶点作参考原点时，令 $G=\sum_{a=1}^{3}\nabla N_a\otimes\nabla N_a$，令 $c_q$ 为积分点处流体相对网格的速度。复现试验使用

$$
\tau_C(q)=\frac{\rho}{\mathrm{tr}\,G}
\sqrt{4/\Delta t^2+36\nu^2(G:G)+c_q^T G c_q}.
$$

这里用物理时间步长。改变第四个顶点会改变度量，不能把这个选择推广为任意局部排序下的等价结果。

## 实现和验证边界

在 FSI 配置中同时指定 `stabilization_model: regular_tet` 和 `svfsi_grad_div: true` 才启用该系数。默认关闭。只替换散度惩罚，保留原动量稳定参数。当前构形、相对速度以及历史项继续参与求导。完整 VMS、部分装配缓存以及目前的弱式导出不接受这一组合。

原始实验提交为 `8277b85`。合解实现见 `src/physics/fsi_element.cpp`，重启签名见 `src/physics/fsi/state.cpp`。单元测试 `tests/verify_svfsi_grad_div.cpp` 在同一构形分别计算开关两侧的残差和切线，检验差值与速度、压力、位移方向导数。整体验证 `tests/verify_fsi_metric.py` 比较单进程与双进程，开启试验项时最大场差为 1.12e-14。命令见[会话记录](../../docs/development/CODEX_SESSION_LOG.md)。

这组测试只验证指定局部排序、时间步和网格上的实现一致性。尚未复跑历史集群任务，也没有据此改变生产默认参数。

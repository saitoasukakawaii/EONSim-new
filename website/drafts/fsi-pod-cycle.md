---
title: "从首周期 POD 训练能量到跨周期修正"
description: "用质量加权投影区分模态截断误差、跨周期覆盖率和实际系数预测误差。"
contentStatus: draft
algorithm: "Phase-resolved full-state extrapolation and residual snapshot POD"
sourceReferences: ["scripts/fsi_1d/pod_basis.py", "scripts/fsi_1d/pod_cycle.py", "scripts/fsi_1d/score_pod_cycle.py", "tests/test_pod_cycle.py"]
eonsimCommit: "63732916317ded0c8e2cc02cc628bcbd65064e17"
---

# 首周期的主导模态能否用于跨周期修正

版本号为开发基线，新增实现见[会话记录](../../docs/development/CODEX_SESSION_LOG.md)中的文件摘要。本稿记录方法和离线验证边界，尚未发布。

## 先确定希望模态解释的变化

令 \(y_j\) 为首周期某一时刻的三维状态，\(\mathcal L(z_j)\) 为该时刻截面流量、面积与面积变化率的映射。将 \(y_j-\mathcal L(z_j)\) 去时间均值，按列排列为 \(Y\)。设 \(M\) 是参考构型上集总的体积权重。解小规模问题

\[
Y^\top M Y V=V\Lambda,\qquad
\Phi=Y V_r\Lambda_r^{-1/2}.
\]

训练能量占比为前 \(r\) 个特征值之和除以总和。快照法的基本推导见 Taira 等 [Modal Analysis of Fluid Flows: An Overview](https://academicweb.nd.edu/~sgordeye/Papers/ModalAnalysis-Final.pdf#page=9) 第 9 页。流固状态使用共同参考节点。壁面位移、速度按各自训练均方根缩放，合并计算相关矩阵。还原物理单位后两者共用时间系数。

预测任务关心的却是下一周期同相位的差 \(e\)。允许事后选择最优系数时，定义 \(G=\Phi^\top M\Phi\) 和 \(b=\Phi^\top M e\)。最佳可解释的能量占比为

\[
\eta(e)=\frac{b^\top G^+ b}{e^\top M e}.
\]

单独观察位移或速度时，联合基的分量未必正交，应使用各自的 Gram 矩阵。联合最佳投影需要共用系数，不能把两个单独最优结果简单相加。若 \(e\) 扣除了 1D 预测增量，该指标直接衡量模态还能解释多少剩余误差。

## 用特征差修正

先以首周期的 1D 速度和速度导数或面积和面积导数为特征，在相应模态的主导血管段拟合正则化线性回归。使用同相位 1D 外推与参考解之间的特征差来预测系数增量。这样，若特征完全不变，修正量严格为零。

给定 1D 后的余量 \(e\) 和预测增量 \(p\)，误差平方的下降量为 \(2e^\top M p-p^\top M p\)。投影覆盖率高仍需正确估计系数方向和幅度。训练误差更低也不等于这个量为正。

## 验证与边界

[运行说明](../../docs/development/FSI_POD_CYCLE.md)记录训练封存、盲预测和事后投影的独立步骤。合成测试核验体积加权、量纲缩放、秩不足、投影、相位差分和零增量。四例离线检查表明，首周期高训练能量未转化为稳定的跨周期增益。放宽截断到去均值快照的最大秩也没有逆转该结论。

现有证据只覆盖特定网络和观测相位。直接重启还需验证无散约束、界面动力平衡和积分历史。评审时尤其应检查训练量与实际待预测量是否一致，以及端点时刻是否能代表整个心动周期。

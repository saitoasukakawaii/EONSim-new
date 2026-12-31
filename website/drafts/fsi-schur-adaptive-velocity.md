---
title: "用固定稀疏图修正单体 FSI 的速度逆近似"
description: "从节点行和到两次残差修正，分离内层预条件成本和外层迭代收益。"
contentStatus: draft
algorithm: "FGMRES / Compact / Schur"
sourceReferences:
  - "src/algebra/preconditioner/schur_velocity.hpp"
  - "src/algebra/preconditioner/pc_workspace.cpp"
  - "src/algebra/linear/linear_policy.cpp"
  - "src/physics/fsi/vms_pack4.hpp"
  - "src/algebra/linear/outer_spmv.hpp"
eonsimCommit: "00a6d87 + PackSolo CPU 快照及 Schur P0 工作树"
---

# 在固定稀疏图上修正速度逆

## 数学依据

流体速度和压力的切线块记为 $A,B,C,D$。求解 $AQ=B$ 的精确响应通常需要更大存储。若初始响应 $Q_0=HB$ 使用可逆节点分块近似 $H$，对残差 $B-AQ_k$ 应用阻尼更新，得到

$$
Q_{k+1}=Q_k+\omega[Q_0-H\Pi(AQ_k)].
$$

这里 $\Pi$ 只保留 $Q_0$ 的图。节点内的速度行共享压力列图，所以按节点左乘保持该图。第二次更新右端仍用初始 $Q_0$。投影改变迭代算子，增加阶数未必降低全局误差。将同一 $Q$ 用于 $D-CQ$ 和速度回代，保留原 Compact 的结构界面项。

## 实现与限制

[试验定义](../../benchmarks/kernels/fsi_server/SCHUR_P0.md)给出可复现的权重与开关。每次更新节点逆时，用跨秩汇总的正块外行和节点占比 $f$ 构造 $t=f^2/(f^2+(1-f)^2)$，同时按局部行和缩放节点逆。集总权重随 $t$ 增大，残差修正权重随 $t$ 减小。它是试验性指标，不能保证谱半径下降。结构块、物理切线和 Newton 验收保持不变。形成 $AQ_k$ 仍有非零填充和通信成本。

严格校正只调整当前切线投影的历史列数。体积分按节点拆分 AVX2 通道，边界面保留原算法。整体切线的同类四行面板交错执行，维持每个点积累加顺序。

## 已核验证据

基于上述 CPU 快照，WSL Release、PETSc 3.23.7。批次根目录执行 bash local.sh update 的 12 项结果见 test.log，包含 1、2、4 进程的稠密参考、矩阵乘积和单元切线验证。双进程小网格 smoke.py 与 screen.py 分别有 4 个九步和 10 个五步窗口，记录在 smoke2/results.json 和 screen1/results.json。五步试验中单独启用直接 VMS 或交错 SpMV 时末态场差异为零。九步试验已观察到严格预测分别使用六列与两列。小网格用于路径和精度核查。

## 性能待核对

用每网格三轮的主场、约束、界面力、真实残差、严格阶段迭代、预条件器建立时间、整体时间与峰值内存共同判断。重点审查二阶修正能否抵消额外乘积成本，以及同轮节时是否稳定。不同网格步长不同，不能单独归因于单元数。当前没有本轮大网格性能结论。

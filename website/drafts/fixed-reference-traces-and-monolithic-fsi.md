---
title: "固定参考迹：从双域扩散到移动单体 FSI"
description: "用相容 Tri3 细分上的稀疏 P1 插值、转置虚功和分布式支撑实现有界的非匹配接口。"
contentStatus: draft
algorithm: "Reference-fixed compatible trace interpolation and weighted elimination"
sourceReferences:
  - "../../src/mesh/reference_projection.cpp"
  - "../../src/fem/trace_search.cpp"
  - "../../src/fem/trace_layout.cpp"
  - "../../src/physics/reference_interface.cpp"
  - "../../src/physics/fsi.cpp"
eonsimCommit: "5e0de28b882dce0a91ebeb41e9cd116d1af00760"
---

# 固定参考迹：从双域扩散到移动单体 FSI

未发布算法草稿，面向了解有限元弱式、MPI owned/ghost 和 Newton 线性化的开发者。学习目标是区分节点值插值、对偶力传递和移动几何链式导数，并理解它们如何进入真实 PDE 消费者。本文的理论来自下列有限维推导；实现和数值结论分别固定到源码与[精简验收证据](../../docs/research/data/fem-gen-19-20/validation.json)。没有性能测量结论。

## 1. 有界问题与假设

两个独立 Tet4 子域在同一个参考界面相接。master 侧为 Tri3，slave 侧是它的几何相容细分：每个 slave 三角形完整落在一个 master 三角形内，两侧完整覆盖、无重叠且外法向相反。节点 ID 保持独立。对于某个 slave 点 $X_i$，令其所在 master 面三个节点为 $X_{m_a}$，则

$$
X_i=\sum_{a=1}^{3}H_{i m_a}X_{m_a},\qquad
H_{i m_a}\ge0,\qquad \sum_aH_{i m_a}=1.
$$

H 每行至多三个非零项，重现常数及参考仿射坐标。共享 master 边上的候选使用稳定节点 ID 排序选择 canonical 面；零权重 donor 不增加独立自由度。完整面包含与覆盖检查排除“节点都在面上、但 slave 面跨越不同 master 面”的不相容情况。

这里采用参考固定 P1 节点插值。它没有组装 L2 投影质量矩阵，也不提供一般 mortar、滑移或接触方法。该选择的收益是有限的几何输入范围对应明确、可验证的稀疏约束；能力边界详见[使用说明](../../docs/development/FEM_GEN_19_20_REFERENCE_INTERFACE.md)。

## 2. 从插值到保守对偶传递

设 slave 值 $u_f=Hu_s$。若 $r_f$ 已经是经过体/面积积分的节点残量，允许的虚位移满足 $\delta u_f=H\delta u_s$，因此

$$
\delta u_f^Tr_f=\delta u_s^T(H^Tr_f).
$$

所以与该运动学相容的 master 残量为 $H^Tr_f$。这里没有第二次面积权重；额外乘节点面积会改变离散功。若输入首先是单位面积牵引，则应由原物理弱式完成一次积分，随后再转置传递。

对于固定标量/线弹性，物理节点向量可以写成 $u=Tq+\ell$，其中 q 为独立代数未知量，$\ell$ 包含非零本质数据。单元刚度和载荷变换为

$$
K_r=T^TKT,\qquad f_r=T^T(f-K\ell).
$$

`project_trace_element` 合并同一单元中重复 donor 后进行上述变换。`solve_reference_scalar` 和 `solve_reference_elastic` 实际调用体 kernel、积分用户载荷、解缩减系统并恢复节点场；它们并非只测 H 的独立算子。slave 本质值与 donor 已规定值相矛盾时必须拒绝，不能靠覆盖一条缩减行破坏其余约束。

## 3. 固定 H 如何进入移动 FSI

在弹性 backward Euler 中，结构速度是独立未知量之一：

$$
d_s^{n+1}=d_s^n+\Delta t\,v_s^{n+1},\qquad
u_{f,\Gamma}^{n+1}=Hv_{s,\Gamma}^{n+1},\qquad
d_{m,\Gamma}^{n+1}=H d_{s,\Gamma}^{n+1}.
$$

由于 H 在参考构形中固定，$\delta H=0$；但 $\delta d_m=\Delta t\,H\delta v_s$ 仍须进入 ALE 几何、网格速度、积分权重、梯度、流体压力/对流/稳定化和完整切线。相容细分与 master 的 P1 位移保证两侧当前界面在这个离散空间中继续相容。单元有效性检查仍约束可接受的形变。

用 K 表示完整物理槽的 trial 展开，用 W 表示测试残量到独立方程的映射，则固定时间步内

$$
R(q)=W^Tr(y(q)),\qquad J=W^T\frac{\partial r}{\partial y}K.
$$

W 与 K 不必相同：流体界面动量用 $H^T$ 进入结构方程，ALE 界面的测试行被消去；trial 位移还含 BE 时间系数。`ReducedLayout` 将多 donor 约束提供给装配、精确 matrix-free、ghost 分类和场重建，避免不同执行路径各自猜测一个“代表节点”。主 Newton 同时求解流体、结构和 ALE；只有全系统与各字段共同接受后才提交历史和 checkpoint。

## 4. 并行支撑与数据身份

离线 prepare 可以读取全网格，生成稀疏 H，并在分区中补齐必要 donor ghosts。运行时各 rank 仅读取自己的分片。分布式校验流程为：

1. 验证分区 communicator、局部参考几何、行权重和 donor 支撑。
2. 汇总每 rank 六个包围盒坐标，按相交 bbox 路由点与整面查询。
3. 接收方只搜索自己拥有的 master 面，回传匹配的几何与重心权重。
4. 核对 canonical 行、完整覆盖、法向与重叠，并共同报告任何 rank 的错误。

这一通信不复制全部界面。它仍保留 O(rank 数) 的 bbox 目录，接收候选与本地 master 面之间采用直接搜索，局部覆盖有成对重叠检查；没有宣称最优搜索复杂度或多节点扩展性。2/4 rank 实测均有远端 donor，但某个合法分区也可能把整个界面放在同一 rank。

分区 v4 保存投影开关、slave/master 索引和完整权重。FSI 用新的 `fsi_reference_projection_v1` 恢复域；网格身份覆盖 H，物理签名覆盖标签和容差。恢复同时检查速度和位移相容，避免“自由代数向量可读，但物理场不满足新接口”的假恢复。

## 5. 实现位置与验证

| 职责 | 源码 |
|---|---|
| 重心坐标、整面包含、覆盖与几何拒绝 | [reference_projection.cpp](../../src/mesh/reference_projection.cpp) |
| 分布式候选与远端支撑 | [trace_search.cpp](../../src/fem/trace_search.cpp) |
| 共享稀疏约束与固定 PDE lifting | [weighted_constraint.hpp](../../include/eonsim/weighted_constraint.hpp)、[trace_layout.cpp](../../src/fem/trace_layout.cpp) |
| 可配置双域扩散/线弹性消费者 | [reference_interface.cpp](../../src/physics/reference_interface.cpp) |
| 多 donor FSI 映射及主驱动 | [reduced_layout.cpp](../../src/fem/reduced_layout.cpp)、[fsi.cpp](../../src/physics/fsi.cpp) |

数值检查点为 `5e0de28b882dce0a91ebeb41e9cd116d1af00760`；输出事务是其后 `b79bd00e275c31cd0d7e96fa259aaf21a3332374` 的独立增量。锁定 PETSc 3.23.7 Release 的实际证据包括：

- 固定 scalar/elastic 的 1/2/4 rank：两材料标量仿射误差不超过 `2.19e-13`，弹性仿射误差不超过 `1.64e-14`；受载标量网格加密的 L2/H1 误差比分别为 `3.88247/1.96808`。
- 实际移动双向 FSI 的 1/2 rank、恢复/连续、精确 matrix-free/装配物理场最大差为 `2.22e-16`；整体 Jv 对装配和中心差分的相对误差为 `2.61e-16/1.74e-11`。
- 压力驱动的结构实际运动、ALE 网格更新及界面功传递同时参与；最大功平衡误差为 `6.36e-15`。三组 dt 在同一终点的自收敛阶为 `0.91357`，与本例 BE 的一阶时间趋势相容，未据此宣称任意问题的全局误差阶。
- 不相容细分、几何缺口、缺失 donor、冲突本质数据、communicator 错配、改变恢复身份和强制未收敛均有拒绝检查。投影输出通过真实 rank-local 文件写入失败后的旧数据保持与再次发布检查。

可复现命令、门槛及各源码身份见[使用说明的验证部分](../../docs/development/FEM_GEN_19_20_REFERENCE_INTERFACE.md#5-实际验证与复现入口)。固定 gate 曾出现真实静态 kernel 参数错误，之后又修正三个测试契约问题；原失败保留，只补跑受影响范围。摘要没有把分段成功证据冒充最终脚本的一次全通过。

## 6. 适用限制与复习问题

移动路径目前只验收弹性 BE、Tet4/Tri3 相容细分；RCR、PCD 辅助算子、一般非嵌套交叠、动态 mortar、接触与重网格均未提供。本地最多 4 rank 正确性证据不构成大规模性能资格。最终共同 `ProblemPlan` CLI 检查归本轮 G8 门控，未纳入这些已有数值结果。

读者可以从源码与上式继续检查三个问题：若把已积分节点力再乘一次面积，虚功等式哪一步失效？若只保留 H 的第一个非零 donor，常数重现与远端 ghost 支撑会怎样变化？若允许 H 随当前坐标重新搜索，残量与切线还需要哪些 $\delta H$ 项，以及 checkpoint 身份应如何变化？这些问题说明本实现选择固定参考映射的条件，也界定后续扩展所需的新数学与验证。

本文没有引用或复述外部论文；其理论内容是上面的有限维代数推导。原始依据为指定源码检查点、真实消费者门控和随文链接的数值摘要。文章保留在 drafts，尚未作为公开网站页面发布。

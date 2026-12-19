---
title: "算法说明：区域反应与 Neumann 常数模态"
description: "从弱式推导非负反应对零空间、瞬态历史和全局源汇平衡的影响，并记录 EONSim 的有界验证。"
contentStatus: draft
algorithm: "FEM-GEN-05：静态非负反应与全局零空间判定"
sourceReferences:
  - "docs/architecture/L2_DISCRETIZATION_AND_OPERATORS.md"
  - "docs/development/SCALAR_2D.md"
eonsimCommit: "10bccaa49642b9d48317e61ca80bbfdf9be4d396"
taskId: "FEM-GEN-05"
date: "2026-12-07"
---

# 算法说明：区域反应与 Neumann 常数模态

## 1. 问题定义

本文面向实现有限元材料系数、时间推进和 MPI 装配的开发者。目标是把静态
非负反应接入既有 P1/Q1/P2 扩散路径，同时正确处理常数模态、历史载荷与恢复身份。
学习重点是区分配置中的反应值、实际单元系数和离散算子的零空间。
理论结论由下述弱式直接推导；实现、实际验证和性能范围分别记录。

输入为已有二维共形网格、扩散 K、容量 c、反应 r、源项和边界条件；输出为
稳态或各接受时间端点的标量场 u。支持 Tri3/P1、Quad4/Q1、共形混合网格和
直边 Tri3/P2，P2 仍不接受 Quad4 或混合拓扑。

## 2. 数学定义

在固定、连通的二维域 \(\Omega\) 上考虑

\[
c(x)\dot u-\nabla\!\cdot(K(x)\nabla u)+r(x)u=f,
\qquad n\cdot K\nabla u=g\quad\text{于}\ \partial\Omega.
\]

本节取全 Neumann 边界。K 在各材料区域内为静态对称正定张量，c 为静态正
标量，r 为静态非负标量；均按单元区域取常数。n 为外法向，g 是外向梯度通量。
若物理扩散通量写为 \(j=-K\nabla u\)，则 \(j\cdot n=-g\)。
给定 u 的单位后，r 的单位为 c/时间，f 的单位为 c·u/时间；输入需保持一致。

乘检验函数 v 并分部积分，得到

\[
\int_\Omega cv\dot u\,dx+a(v,u)
=\int_\Omega vf\,dx+\int_{\partial\Omega}vg\,ds,
\quad
a(v,u)=\int_\Omega\nabla v^T K\nabla u\,dx+\int_\Omega rvu\,dx.
\]

r 的空间跳跃只进入体内积分；共形 H1 场仍连续，没有新增界面未知量、内部
边界载荷或 \(\nabla r\) 项。Dirichlet 和正系数 Robin 沿用既有约束路径。

## 3. 算法步骤

1. 解析 `reaction` 与 `reaction_regions`，验证有限非负值和二维名称/tag，按本地单元原序缓存 r。
2. 同步局部准备错误；对 K/c/r 标签的排序并集共同检查全局存在性。本地无区域仍参与归约。
3. 对有反应配置的稳态全 Neumann 候选，归约实际 `any(cell_r>0)`，决定是否保留常数零空间。
4. 每次试算清空局部贡献；按时间映射组装质量、扩散、反应和源项，通过有限值及共同错误检查后才插入 PETSc。
5. 沿用对称 Dirichlet 消元与求解。仅零空间分支检查载荷相容性并按 FE 体积积分去均值；成功后恢复端点并提交时间历史。

反应输入错误终止当前运行；原有线性数值失败、有限缩步和接受后输出规则保持。
本地准备/评价回调内不放置 collective，也不提交时间历史。

## 4. 关键推导

### 4.1 何时需要常数零空间

对任意 v，有

\[
a(v,v)=\int_\Omega\nabla v^T K\nabla v\,dx+\int_\Omega rv^2\,dx\ge0.
\]

若该值为零，SPD 扩散要求 \(\nabla v=0\)。连通性进一步给出 v=C。于是
剩余条件为 \(C^2\int_\Omega r\,dx=0\)。任一正面积单元上 r>0 就使 C=0，
从而约束常数模态；r 在所有实际单元上为零时，常数仍构成零空间。

因此有正反应时，源项可以具有非零总量，解的均值由方程决定。此时若继续
投影载荷或减去解均值，会改变问题。统一 r=3、f=6、g=0 的稳态解 u=2 就是
一个直接参照。实际 r 全零时，才恢复 \(\int f+\int g=0\) 的相容条件。

代码以严格的实际 `r>0` 布尔值判断，避免用配置默认值或积分小量阈值替代
上述条件。正 fallback 可被所有实际区域的零覆盖替代；正区域也可能只在一个
rank 上。本节理论与当前验收限于连通域；既有
[`read_gmsh2d`](https://github.com/saitoasukakawaii/EONSim-new/blob/10bccaa49642b9d48317e61ca80bbfdf9be4d396/src/mesh/gmsh.cpp#L118)
对二维 Gmsh 输入进行节点图连通检查。多个不连通分量需要逐分量讨论零空间，
本阶段没有扩展逐分量处理。

### 4.2 反应不能进入质量历史载荷

令 \(M_e\) 为未加容量权重的单元一致质量矩阵，\(A_{K,e}\) 为扩散矩阵。
现有时间层给出 \(\dot u_s=(u_s-u_{\rm ref})/q\)，其中 \(q=\texttt{effective_dt}\)。
代入弱式，省略边界贡献后的单元系统是

\[
\left[A_{K,e}+(c_e/q)M_e+r_eM_e\right]U_s
=F_e+(c_e/q)M_eU_{\rm ref}.
\]

只有质量系数乘历史场。如果把 \(c_e/q+r_e\) 一并用于 reference 载荷，
就会额外生成 \(r_eM_eU_{\rm ref}\)，把所求方程改成含错误历史补偿的形式。
alpha 的反应作用于 stage 场；端点恢复、端点 Dirichlet 插值和算法率历史沿用。
静态反应不增加材料历史，BDF2 仍存 u 的历史，alpha 仍存 u 的算法导数。

### 4.3 储量与反应汇项

全 Neumann 时可取 v=1。静态容量下

\[
E(t)=\int_\Omega cu\,dx,\qquad
\frac{dE}{dt}+\int_\Omega ru\,dx
=\int_\Omega f\,dx+\int_{\partial\Omega}g\,ds.
\]

瞬态验证使用相应时间格式的离散导数检查此式。现有日志 `integral` 仍为
\(\int u\)，不是 E；P1/Q1 的 `stage_reaction_integral` 使用实际 stage 场。

## 5. 数据结构与并行映射

`ScalarMaterialPlan` 拥有规范 tag 映射和 `cell_reactions` 数值缓存。单元和
DoF 保持原序，owned/ghost、空间身份和行图不变；积分点不查询名称或复制全局场。
配置标签存在性与实际正反应判定都在局部错误同步之后完成。只有满足步骤 3
条件时追加一次准备阶段归约，旧零反应配置不新增这次 collective。

零空间判定消费实际单元系数；checkpoint 签名记录完整配置身份。默认 r>0
或反应映射非空时，采用 `scalar2d-reaction-v1-` / `scalar-p2-reaction-v1-`，
保存 K/c/r 的全部默认值与排序覆盖，包括未使用默认值、零覆盖和本 rank 没有
的区域。`+0/-0` 规范为同一反应值；等价名称/数字键规范为同一 tag。
默认 r=0 且映射为空时，沿用原 K/c 签名、算术和日志列。非空全零映射仍采用新域。

## 6. EONSim 实现

阶段基线为 `main@c3007380e88b015986564b564fb23ad65e4ca314`，固定实现为
[10bccaa49642b9d48317e61ca80bbfdf9be4d396](https://github.com/saitoasukakawaii/EONSim-new/commit/10bccaa49642b9d48317e61ca80bbfdf9be4d396)，
tree 为 `61da93dfb104482273a2575b40e2553723e239e2`，由
[PR #99](https://github.com/saitoasukakawaii/EONSim-new/pull/99) 追踪。
已执行测试的候选二进制 SHA256 为
`292911bf54cbde2a5dd8e6bdba15b22e1e14f3dc1bc286e59597f75dca59d79a`。

| 源码位置 | 责任 |
|---|---|
| `include/eonsim/config.hpp`、`src/core/config.cpp` | 独立反应输入与有限非负校验 |
| `src/physics/scalar_material_plan.hpp/.cpp` | 三系数映射、原序缓存、区域存在性及完整签名 |
| `src/physics/scalar_assembly.cpp` | 集合操作边界、全局实际反应和唯一 nullspace 决定 |
| `src/physics/scalar_operators.cpp::volume` | 矩阵反应项与仅质量历史载荷；零反应跳过乘加 |
| `src/physics/scalar2d.cpp`、`scalar_p2.cpp` | `c*rate*u-K:Hessian(u)+r*u` 制造源项、时间层和签名 |

P1/Q1 增加配置条件下的反应积分日志，旧三项含义保持；P2 没有新增这组 stage
通量日志。自然边界仍只涉及 K 与已有 Robin 系数；统一 K 的制造解允许 c/r 区域。

## 7. 复杂度和性能影响

新增每本地单元一个反应值与配置映射，存储随本地单元数增长。每个积分点增加
至多一组既有局部矩阵条目的反应乘加，不增加 DoF、稀疏图或时间历史。
性能未测量；没有端到端加速、峰值内存下降或多节点扩展性结论。

## 8. 实际验证

本地使用 PETSc 3.23.7 Release。六个不同 CTest 已通过：`scalar_operator_oracles`、
`scalar_materials_failure`、`scalar_assembly`、`scalar_capacity` 和下表两项新 gate；
`tests/test_ci_selection.py` 的 32 项检查也实际通过。

| 已执行入口 | 实际结果 | 适用结论 |
|---|---|---|
| `scalar_reaction` / `tests/verify_scalar_reaction.py` | 10 场景、22 命令；484 对场值/算法率数值最大差 `5.761169319384862e-11` | 六个四步瞬态和四个稳态的独立离散 FE 对照 |
| P1 的 MPI1/2 对照 | 36 对数值最大差 `1.5543122344752192e-15` | 所列两份分区的场一致性 |
| 日志诊断对照 | 88 个数值最大差 `3.869793374633446e-12` | 日志与独立 FE 积分一致，包含实际非零通量残差 |
| 输出场源汇平衡 | 10 个点最大误差 `9.636735853746359e-14` | 八个瞬态离散率点、两个稳态点满足配置的零 Neumann 弱式 |
| `scalar_reaction_restart` / `tests/verify_scalar_reaction_restart.py` | 26 项结果、37 命令；五次恢复零差、十个签名变更及十三个非法输入拒绝 | 完整历史、规范名称/零值身份及拒绝路径 |
| 旧配置跨版本 probe | 3 场景、31 新命令；1,810 对快照与 340 对历史数值零差，六次双向恢复 | 所列旧配置与 GEN04 二进制兼容 |
| GEN04 容量签名域跨版本 probe | 2 场景、22 新命令；602 对快照、308 对历史、20 对 HDF5 dataset 的 132 对数值零差，四次双向恢复 | 所列区域 K/c、零反应配置的旧签名兼容 |

数值 gate 用独立五点积分、稠密组装与消元，alpha 从端点未知量出发推导，
不调用生产装配或时间辅助函数。显式载荷例另比较“删去反应矩阵”的轨迹，确认
夹具能发现漏项；不会只依靠可能与质量/反应同错的内置 MMS。
P2 单例区域实测两个 rank 的正反应区域单元数为 0/1；全零覆盖的 P1/P2 例
同时检查物理零均值与不相容载荷拒绝，覆盖配置默认值不足以决定零空间的情形。

原始新 gate 证据位于 `build/fem-gen-05-release/scalar_reaction/evidence.json`
与 `build/fem-gen-05-release/scalar_reaction_restart/evidence.json`，包含实际
命令、配置、输出路径和二进制摘要。[归档验证记录](../../docs/research/data/fem-gen-05/validation.json)
关联固定源码、原始证据摘要和全部执行入口。源码[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47745259936) 已实际通过 **94/94 Release CTest、60/60 Python**，0 数值跳过、0 历史复用。
六路 94 项测试集合及全部来源一致；三个 artifact ZIP 的实际字节数与 SHA256
均已核对。源码阶段网站任务只运行改动判定，构建步骤跳过。最终文档检查与
合并状态以 PR #99 为准；上表的精细误差来自本地独立证据。

### 分层示例：弱式平衡与梯度重建分别观察

[layered_reaction.yaml](../../cases/scalar2d/layered_reaction.yaml) 复用
[layered_capacity.msh](../../cases/scalar2d/layered_capacity.msh)：单位方形混合
P1/Q1、左 r=1/右 r=4、统一 K=`[[3,1],[1,2]]`、f=1、全 Neumann g=0。
实际 MPI2 输出有 24 个单元、25 个 owned 节点；独立重积分得到
`integral(r*u)=1.0000000000000044`，与源项积分 1 的差为 `4.440892098500626e-15`。
场积分为 `0.41016327065087216`，节点最小/最大值为
`0.37351625673433947` / `0.44752922308757104`，保留了由反应决定的非零均值。

同一运行中，FE 梯度重建的 `stage_boundary_flux=integral(n·K·grad(u))`
为 `-0.005595450885184511`，因此日志
`stage_flux_balance=0.0055954508851889795`；求解器 `true_residual` 为
`7.874822586412663e-13`。自然条件通过弱式载荷施加，有限网格上的 FE 梯度
无需逐点等于给定通量。弱式源汇积分、重建梯度的通量差值与代数真残量
各有不同定义。本例记录单网格观测，没有把非零通量差值报为零，也没有给出新加密阶。

## 9. 适用范围与失效模式

只支持静态分区域线性非负反应；负反应、连续/时变系数、非线性反应、材料历史、
新拓扑和不同分区恢复均未扩展。极小正反应可能导致病态线性系统，输入合法不
保证求解预算足够；不能用阈值把它静默替换为纯 Neumann 零空间问题。
当前数值结论覆盖固定小网格及 1/2 rank，未进行新的空间/时间阶或性能研究。

## 10. 参考资料与进一步阅读

关键推导由第 2 节的弱式和非负性假设直接得到。对应契约为
[离散与算子](../../docs/architecture/L2_DISCRETIZATION_AND_OPERATORS.md#fem-gen-05非负反应零空间与历史载荷)、
[二维标量](../../docs/development/SCALAR_2D.md#静态非负反应fem-gen-05)和
[时间映射](../../docs/development/TIME_INTEGRATION.md)。
前置记录见[区域容量](regional-capacity-and-transient-conservation.md)与
[共享装配](shared-scalar-assembly-and-constraints.md)。练习：在两个不连通分量
上只给一侧配置正反应，逐分量推导剩余常数模态，说明为何不能直接复用本阶段的全局布尔量。
本文保留于 `website/drafts/`，尚未发布。

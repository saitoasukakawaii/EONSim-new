---
title: "EONSim 开发记录：区域容量与瞬态守恒"
description: "为现有二维标量空间增加静态区域容量，区分场积分、容量加权储量及重启身份。"
contentStatus: draft
taskId: "FEM-GEN-04"
pullRequest: "https://github.com/saitoasukakawaii/EONSim-new/pull/98"
baseCommit: "c6a8d7ee4fa1fb99e04bfd834fc02b05673987f1"
resultCommit: "b9d61323ab0f6f70799334d03979fd14d0541811"
date: "2026-12-07"
---

# EONSim 开发记录：区域容量与瞬态守恒

## 目标与开发前状态

本文面向实现瞬态有限元与材料系数的开发者：理解容量跳跃如何进入质量项，
怎样构造独立的守恒参照，以及新增系数为何同时影响重启身份而不改变历史字段。
FEM-GEN-03 已统一 P1/Q1/P2 的装配计划，但时间项仍只消费一个统一 capacity。
本次增加 `capacity_regions`，服务于不同材料具有不同静态体积热容的扩散问题。
既有 `regions` 继续表示扩散系数，两个映射独立；不增加通用材料对象或新空间。

本草稿记录固定实现与实际本地验证，理论推导、源码行为、数值结果和性能测量
分别说明。源码提交的远端 CI 已完成成功；最终文档 head 检查与合并状态另行跟踪。

## 理论：守恒的是容量加权储量

考虑固定二维域上的线性扩散方程

\[
c(x)\dot u-\nabla\!\cdot(K(x)\nabla u)=f,\qquad c(x)>0.
\]

c 在每个材料区域内为静态常数，K 为静态对称正定张量。热扩散解释下
`c=rho*c_p` 是体积热容，二维积分按单位厚度理解；输入单位需相互一致。
先看全 Neumann 边界 `n·K·grad(u)=g`。分部积分得到

\[
\int_\Omega c\,v\dot u\,dx+
\int_\Omega \nabla v^T K\nabla u\,dx
=\int_\Omega vf\,dx+\int_{\partial\Omega}vg\,ds.
\]

取 v=1，梯度项消失。c 不随时间变化，因此

\[
E(t)=\int_\Omega c(x)u(x,t)\,dx,\qquad
\frac{dE}{dt}=\int_\Omega f\,dx+\int_{\partial\Omega}g\,ds.
\]

这里 g 是外向梯度通量；物理热通量若写为 `j=-K*grad(u)`，则 `j·n=-g`。
c 的空间跳跃不产生额外 `grad(c)` 项。共形 H1 场仍具有连续迹，区域差异由
各侧体积分表达；没有新增内部边界载荷、温度跳跃或接触热阻模型。

一致质量矩阵为 `M_ij=sum_e integral_e(c_e*N_i*N_j)`。有限元基函数构成
单位分解时，测试所有自由方程的常数模态得到相应离散守恒关系。若有 Dirichlet
边界，v=1 不再是允许的齐次检验函数，需把约束反力所代表的边界交换另计入。
上述结论直接来自弱式；相关符号和空间范围见
[离散契约](../../docs/architecture/L2_DISCRETIZATION_AND_OPERATORS.md)。

## 实现：按单元缓存，沿用时间映射

实现固定于 [b9d61323](https://github.com/saitoasukakawaii/EONSim-new/commit/b9d61323ab0f6f70799334d03979fd14d0541811)，
tree 为 `1c625d8bbded884db36e1767608d342f97be3190`，与本地验收树相同。

| 文件 | 已实现的责任 | 保留的边界 |
|---|---|---|
| `include/eonsim/config.hpp`、`src/core/config.cpp` | 独立解析 `capacity_regions` 的正有限标量 | `regions` 的扩散输入含义不变 |
| `src/physics/scalar_material_plan.hpp/.cpp` | 规范化二维 tag，缓存 `cell_capacities`，检查区域存在性 | 按本地原序，不复制全局场 |
| `src/physics/scalar_assembly.hpp` | 逐单元传入 `c_cell/effective_dt` | 同一系数用于质量矩阵和历史载荷 |
| `src/physics/scalar2d.cpp`、`scalar_p2.cpp` | 制造源项、签名及原有诊断消费单元容量 | 时间接受、空间身份和输出协议沿用 |

未覆盖的单元使用 `scalar2d.capacity`。区域键可为 dimension=2 的唯一名称或
正整数 tag；同一映射中的名称/数字别名若解析到同一 tag，则拒绝重复指定。
两种系数映射可覆盖相同或不同的区域，各自回退默认值。容量不能是数组、函数
或材料对象；连续/时变容量未实现。

BE、变步 BDF2 与一阶 generalized-alpha 仍由原时间层给出 reference 和
effective_dt。共享装配通过 reference 是否存在区分瞬态/稳态，在瞬态中计算
`c_cell/effective_dt`，保留原除法顺序。静态 c 不需要新增时间状态：BDF2 的
previous 仍保存 u，alpha 的 algorithmic_rate 仍是 u 的算法导数。
源项与自然边界继续在 stage 评价，非零 Dirichlet 继续先评价端点再映射到 stage。

统一 K 的内置制造解允许区域容量：源项逐单元使用
`c_cell*manufactured_rate*u-K:Hessian(u)`。K 区域与 manufactured 的原禁止
组合保留。P1/Q1 的容量率诊断也读取单元 c；P2 没有新增对应的通量诊断。

## 两个易漏的契约：集合顺序与重启身份

名称、别名及系数错误先在准备阶段共同同步，再对 K/c 配置 tag 的排序并集
逐项执行存在性归约。某 rank 没有对应区域合法，但仍须参与该归约；若按本地
单元决定跳过，就会使各 rank 的 collective 序列不同。全局不存在的配置区域拒绝。
积分点内只读数值，不解析名称或通信；非有限局部贡献在 PETSc 插入前共同报告。

省略 `capacity_regions` 或写空映射，保留旧签名域、参数序列与统一容量算术。
非空映射分别启用 `scalar2d-capacity-v1-` 和 `scalar-p2-capacity-v1-`，记录
完整 K/c 默认值、覆盖数量及按规范 tag 排序的覆盖值。未被单元使用的默认值、
不在当前 rank 上的区域也属于配置身份；不能只用本地实际系数生成签名。
非空覆盖即使数值等于默认值，也采用新域。名称/数字等价表示则规范到同一 tag。
checkpoint dataset 和 P2 整数空间身份沿用；容量配置改变会触发签名不匹配并拒绝恢复。

## 可运行参照：分层容量的总储量

仓库的 [layered_capacity.yaml](../../cases/scalar2d/layered_capacity.yaml) 与
[layered_capacity.msh](../../cases/scalar2d/layered_capacity.msh) 是 4×4 共形混合
网格的单位方形。左半区默认 c=2，右半区覆盖 c=5；K=`[[3,1],[1,2]]`，
全边界零 Neumann，初值 u=2，源项 f=1。BDF2 从 BE 启动，请求步长序列
为 `[0.03,0.05,0.02,0.04]`。配置 `dt=0.035`、`steps=4` 决定终时 0.14，
step_sizes 仍受终时和事件裁剪，不单独决定总时间。理论参照为

\[
E(0)=2\left(2\cdot\frac12+5\cdot\frac12\right)=7,
\qquad E(t)=7+t,\qquad E(0.14)=7.14.
\]

这不意味着 u 始终均匀，也不意味着可按每个节点直接写 `u=2+t/c`。
现有日志 `integral` 是未加权的 `integral(u)`，没有改成储量；应从输出的
有限元场、单元几何和输入容量独立积分 E。运行命令见
[二维标量说明](../../docs/development/SCALAR_2D.md#可运行的分层容量示例)。
P2 需要全三角形网格，该 mixed 示例不能只改 degree 就交给 P2。

## 验证记录：独立轨迹、储量与重启身份

本地使用锁定 PETSc 3.23.7 Release，构建成功，候选可执行程序 SHA256 为
`61158692c2a5832fc4efd07336010320a7fedff238f7999a850f8743a2aefce7`。
以下结果来自本次实际执行，命令、完整配置、原始身份与结果统一归档于
[FEM-GEN-04 验证记录](../../docs/research/data/fem-gen-04/validation.json)。

| 入口 | 实际结果 | 支持的结论 |
|---|---|---|
| CTest：`scalar_assembly`、`scalar_materials_failure`、`scalar_capacity`、`scalar_capacity_restart` | 四个不同检查全部通过 | 新容量行为及相关装配/材料拒绝回归 |
| `tests/test_ci_selection.py` 与选测覆盖核对 | 31/31 Python；142 项 inventory/catalog 一致，427 条基线已映射路径覆盖未减 | 新路径接入增量选测 |
| `tests/verify_scalar_capacity.py` | 6 场景、12 命令、24 个接受步；416 对场值/算法率数值最大差 `7.423128778327737e-11` | 独立时间离散 FE 轨迹一致 |
| P1 绝热轨迹 MPI1/2 | 36 对数值最大差 `2.220446049250313e-15`；8 个 E 检查点最大误差 `5.329070518200751e-15` | 所列分区对照与 E(t)=7+t |
| `tests/verify_scalar_capacity_restart.py` | 20 项结果、29 命令；四次恢复零差、七个签名拒绝、十个非法输入拒绝 | 完整历史、名称规范化、容量身份及本地空区域 |
| 旧配置跨版本 probe | 3 场景、31 新命令；1,810 对快照、340 对历史、25 对 HDF5 dataset 均零差；六次双向恢复 | 所列旧配置与 FEM-GEN-03 可执行程序兼容 |
| `cases/scalar2d/layered_capacity.yaml`，MPI2 | 端点 `[0.03,0.08,0.10,0.14]`；最终 E=`7.140000000000011`，最大误差 `1.1546319456101628e-14` | mixed 示例的独立储量核验 |

独立 oracle 用五点积分重建质量/刚度，以小型稠密求解器推进；alpha 从端点
未知量消元，独立于生产代码的 stage 未知量映射。P2 BDF2 例再加入 K 的
tag 10/20、c 的 tag 20，实证覆盖并集与交集。原六例首次已通过；仅为这一
具体覆盖变化重跑该 gate，生产程序未改，前后两份成功证据均保留。

示例首轮独立端点检查发现配置曾使用 `dt=0.03`、`steps=4`，所以终时是 0.12，
最后请求的 0.04 被正常裁短。修正为上述名义 dt 后才与 0.14 的参照一致。
这是算例配置与验收目标不一致；没有修改求解算法，也不记作数值求解失败。
首次配置、日志和检查失败记录与修正后的结果一并保留于本阶段证据。

守恒量能发现统一容量误用，但不能单独证明完整场正确；还需独立组装的瞬态
轨迹参照。内置制造源项和生产质量项同时误用默认容量时，单独 MMS 可能自洽
通过，因此显式源项的分层例具有不同的诊断作用。上述误差针对时间离散 FE
轨迹，本轮没有空间/时间阶加密。MPI 结论只覆盖实际运行的网格和 1/2 rank。
旧配置零差也不外推到任意平台、编译器或分区。

实现 `b9d61323` 的[远端源码 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47740298063)
实际通过 92/92 Release CTest、59/59 Python，0 数值跳过、0 旧数值证据复用。
checkout 为 `85d269d0934885284172256bb524dd8f8a5bacb6`，tree 仍为上述实现树。
plan、summary、selected-inventory、JUnit、Test.xml、receipt 的 92 项集合一致；
三份 ZIP 的字节数与 SHA256 均与 API 元数据核对通过。远端 JUnit 实际记录新
容量 gate 为 6 场景/12 命令、重启 gate 为 20 项/29 命令，精细误差仍引用本地。
文档收尾不重跑未受影响的数值项；最终文档 head 检查及合并状态以
[PR #98](https://github.com/saitoasukakawaii/EONSim-new/pull/98) 为准。

## 性能、限制与进一步阅读

性能未测量。材料计划新增每本地单元一个容量值和配置映射；不能从静态缓存推断
端到端加速或大规模扩展性。既有 P1/Q1 局部贡献暂存成本继续存在。
本次没有连续/时变容量、非线性热容、焓、材料历史或完整热输运/CHT 模型。
纯 Neumann Poisson 的体积零均值仍不加容量权重；瞬态质量项约束常数模态。

进一步阅读：[时间映射](../../docs/development/TIME_INTEGRATION.md)与
[共享装配记录](shared-scalar-assembly-and-constraints.md)。练习：从变步 BDF2
系数推导线性 E(t) 的离散关系，并解释为何初态与上一步历史缺一不可。
本文保留在 `website/drafts/`，尚未发布到知识网站栏目。

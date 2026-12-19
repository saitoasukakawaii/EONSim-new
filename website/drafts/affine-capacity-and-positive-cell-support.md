---
title: "算法说明：仿射容量与单元支撑正性"
description: "从几何插值解释空间容量的正性边界，并连接积分点质量、时间历史、储量和恢复身份。"
contentStatus: draft
algorithm: "FEM-GEN-06：物理 XY 仿射容量与积分点缓存"
sourceReferences:
  - "docs/architecture/L2_DISCRETIZATION_AND_OPERATORS.md"
  - "docs/development/SCALAR_2D.md"
eonsimCommit: "63cd861f73f98e9443d80d33f3537b45e81473f3"
taskId: "FEM-GEN-06"
date: "2026-12-07"
---

# 算法说明：仿射容量与单元支撑正性

## 1. 问题定义

本文面向实现有限元材料、积分和时间推进的开发者。目标是在现有二维 P1/Q1/P2
中表达静态空间容量，保持一致质量、历史载荷和阶段诊断使用同一个物理系数。
学习重点是区分配置系数、实际单元支撑、几何插值与场插值。
理论由下面的弱式和凸组合直接推导；固定提交的实现、原本地实测和远端交付状态分别列出。

输入是现有共形二维网格、K/c/r、初值和边界，输出是接受端点的场 u。
容量新增物理 XY 上的仿射形式，K 与 r 沿用静态区域张量/非负标量能力。
不增加拓扑、DoF、表达式引擎或时变材料。

## 2. 数学定义

在固定域上考虑

\[
c(x,y)\dot u-\nabla\!\cdot(K\nabla u)+ru=f,
\qquad c(x,y)=c_0+g_x x+g_y y>0.
\]

坐标 x、y 是物理坐标，c0 是该坐标原点处的截距；gx、gy 的单位是容量/长度。
各材料区域可选择完整的独立容量函数，不要求不同区域的函数连续。
K 为既有静态 SPD 扩散张量，r 为既有非负反应系数。下述储量推导先取全 Neumann；数据
\(g=n\cdot K\nabla u\) 使用外向梯度通量约定。

把方程乘检验函数 v 并分部积分，体内项为

\[
\int_\Omega cv\dot u+
\int_\Omega\nabla v^TK\nabla u+
\int_\Omega rvu
=\int_\Omega vf+\int_{\Gamma_N}vg.
\]

容量仅乘时间导数，因此空间变化不生成 \(\nabla c\) 项；静态假设下也没有
\(\dot c\) 项。容量跳跃不引入额外界面通量或材料历史。

## 3. 算法步骤

1. 把正标量或严格 `{constant, gradient: [gx, gy]}` 解析为 `ScalarCapacity2D`，逐项验证有限性；零梯度规范为旧正常量。
2. 按二维名称/tag 解析区域，按原本地单元次序选择完整容量函数。未覆盖单元使用 fallback。
3. 在 solve 的 geometry 本地阶段检查全部几何角点，再检查并缓存 16 个积分点的正有限容量。
4. 共同同步局部错误后，才进入既有 K/c/r 标签存在性归约；积分点不执行通信或名称解析。
5. 每次试算以缓存的 c 同时组装质量、历史和制造源项，沿用约束、求解、端点恢复及接受/重试规则。

`-prepare` 仍完成既有网格与分区工作，对容量只验证语法和系数合法性；它不
证明容量在实际域上为正。实际支撑检查发生在 solve，不成功时没有进入时间试算。

## 4. 关键推导

### 4.1 为什么必须检查几何角点

令几何映射为 \(x(\xi)=\sum_aG_a(\xi)x_a\)。直边 Tri3 与 Q1 在参考域中满足
\(G_a\ge0\)、\(\sum_aG_a=1\)。对物理坐标仿射容量，有

\[
c(x(\xi))=c_0+g^T\sum_aG_a x_a
=\sum_aG_a(c_0+g^Tx_a)=\sum_aG_a c(x_a).
\]

因此单元内 c 是角点值的凸组合；全部角点严格为正即可保证单元上存在正下界。
内部 Gauss 点为正却不能反向保证角点正性，边角处为零也不符合本阶段输入契约。
Q1 可以畸变，只要既有几何有效性检查通过；上述论证使用其非负几何形函数。
P2 的场形函数可以为负，但几何仍为三个顶点的 Tri3，正性证明只使用几何基。

这也说明截距无需为正：`c=-1+x` 在 `2<=x<=3` 上的值为 1 到 2。
非零梯度的未使用 fallback 没有实际单元支撑，只检查配置系数，不在原点或
其他区域求值。相反，梯度为零时它就是旧常量，必须保持正有限的原契约。
数学凸组合不替代浮点守卫，实际积分点仍检查求值结果的正性与有限性。

### 4.2 质心容量不能代替一致加权质量

局部质量矩阵必须为

\[
(M_{c,e})_{ij}=\int_{\Omega_e}c(x)N_iN_j\,dx.
\]

参考三角形取 `c=1+x`、`N0=1-x-y`，直接积分得到
\(\int cN_0^2=1/12+1/60=1/10\)。若先取质心容量，再乘无权质量，则得到
\((4/3)(1/12)=1/9\)，已经改变矩阵。这个代数例说明为何容量必须随积分点进入算子。

令 q 为时间映射的 `effective_dt`，\(R_e=\int rN_iN_j\)。省略边界项，
阶段未知量满足

\[
\left[K_e+M_{c,e}/q+R_e\right]U_s
=F_e+(M_{c,e}/q)U_{\rm ref}.
\]

相同积分点的 `c_q/q` 必须同时进入矩阵与历史载荷，反应仍只进入当前矩阵。
常量单元保留原位置的一次除法；非恒定单元逐积分点除。静态系数不改变保存
对象：BDF2 仍保存 u 的接受历史，alpha 仍保存 u 的算法率，端点 lifting 沿用。

### 4.3 储量关系与独立观察量

全 Neumann 时可取 v=1。静态 c 给出

\[
E(t)=\int_\Omega cu,\qquad
\frac{dE}{dt}+\int_\Omega ru
=\int_\Omega f+\int_{\partial\Omega}g.
\]

日志 `integral` 仍为 \(\int u\)。P1/Q1 的 stage 容量率读取积分点 c 和实际
stage 场，MMS 使用 `c_q*rate*u-K:Hessian(u)+r*u`。独立储量检查应重积分
输出 FE 场；装配载荷总和或 `stage_flux_balance` 不能替代这个外部观察量。

## 5. 数据结构与并行映射

`ScalarMaterialPlan::cell_capacities` 保存按实际单元选择的容量函数，
`ScalarAssemblyCell::capacities` 保存与原 16 个积分点顺序一致的只读数值。
两个实际驱动通过 `source(cell,point,c_q)` 取得同一缓存；P1/Q1 诊断也按相同
点序读取。空间、owned/ghost、行图和 P2 整数实体身份均不改变。

系数求值和实际支撑检查在现有 `local_stage` 内完成。某 rank 出错时，先共同
报告首个失败 rank，再终止；标签并集的归约始终在本地错误同步之后。
没有新增 collective，也没有把配置解析或失败同步放入积分点循环。

恢复身份记录完整配置，不能只记录当前 rank 的实际采样值。任一已配置非零
梯度，包括未使用 fallback，优先选择 `scalar2d-affine-capacity-v1-` 或
`scalar-p2-affine-capacity-v1-`，包含完整 K/c/r 默认值、排序映射及容量梯度。
全部配置梯度为零时沿用原各域及参数序列，名称/tag 和 signed zero 规范化保留。

## 6. EONSim 实现

源码开发基线为 `main@d8571036491501dc73b39cea4126320d5c1e6c3d`，原开发分支为
`codex/fem-gen-06-affine-capacity`。远端实现固定于
[63cd861f73f98e9443d80d33f3537b45e81473f3](https://github.com/saitoasukakawaii/EONSim-new/commit/63cd861f73f98e9443d80d33f3537b45e81473f3)，其 tree 为
`c174320bbd45188854f826680511b5cbc6837d7d`，与原本地实现
`fdeef04685f63b743fa39c3450e2ad4eae7807da` 完全相同；已测候选二进制 SHA256 为
`73166911b873f6c07dc41c0227a0129446bbd263fc7faf26fe3419cd33f61989`。
[PR #100](https://github.com/saitoasukakawaii/EONSim-new/pull/100) 已由账户 `saitoasukakawaii` 于北京时间 2026-12-07 13:27:49 合并为 [9362bd2c2ab80f9400b73ad1d7a44b7afb69dd88](https://github.com/saitoasukakawaii/EONSim-new/commit/9362bd2c2ab80f9400b73ad1d7a44b7afb69dd88)，
合并 tree 仍为 `c174320bbd45188854f826680511b5cbc6837d7d`，父提交为上述开发基线，
原源码分支已删除。下面的源码链接仍固定到已经验证的实现提交。


| 源码位置 | 责任 |
|---|---|
| [scalar_material.hpp](https://github.com/saitoasukakawaii/EONSim-new/blob/63cd861f73f98e9443d80d33f3537b45e81473f3/include/eonsim/scalar_material.hpp) | 具体容量类型、系数验证、零梯度和 signed zero 规范化 |
| [config.hpp](https://github.com/saitoasukakawaii/EONSim-new/blob/63cd861f73f98e9443d80d33f3537b45e81473f3/include/eonsim/config.hpp)、[config.cpp](https://github.com/saitoasukakawaii/EONSim-new/blob/63cd861f73f98e9443d80d33f3537b45e81473f3/src/core/config.cpp) | 默认/区域容量使用相同类型，严格双键解析 |
| [scalar_material_plan.hpp](https://github.com/saitoasukakawaii/EONSim-new/blob/63cd861f73f98e9443d80d33f3537b45e81473f3/src/physics/scalar_material_plan.hpp)、[scalar_material_plan.cpp](https://github.com/saitoasukakawaii/EONSim-new/blob/63cd861f73f98e9443d80d33f3537b45e81473f3/src/physics/scalar_material_plan.cpp) | 完整区域映射、单元容量函数与新旧签名序列 |
| [scalar_assembly.hpp](https://github.com/saitoasukakawaii/EONSim-new/blob/63cd861f73f98e9443d80d33f3537b45e81473f3/src/physics/scalar_assembly.hpp)、[scalar_assembly.cpp](https://github.com/saitoasukakawaii/EONSim-new/blob/63cd861f73f98e9443d80d33f3537b45e81473f3/src/physics/scalar_assembly.cpp) | 角点/积分点检查、只读缓存和质量/历史装配 |
| [scalar2d.cpp](https://github.com/saitoasukakawaii/EONSim-new/blob/63cd861f73f98e9443d80d33f3537b45e81473f3/src/physics/scalar2d.cpp)、[scalar_p2.cpp](https://github.com/saitoasukakawaii/EONSim-new/blob/63cd861f73f98e9443d80d33f3537b45e81473f3/src/physics/scalar_p2.cpp) | MMS、阶段诊断、恢复身份与既有时间层 |

统一 K 的内置 manufactured 可与容量/反应区域同用；显式扩散 `regions`
与 manufactured 的原禁止组合保持。没有新增 \(\nabla K\) 或连续扩散材料能力。

## 7. 复杂度和性能影响

每本地单元增加 16 个 double 的积分点容量缓存，每个容量模型比原单值增加
两个梯度分量，存储随本地单元和配置区域数线性增长。几何、DoF、稀疏图和
时间历史不扩展。初始化做角点和积分点求值，试算读缓存。
这些是结构与操作描述，没有速度、峰值内存、并行效率或多节点测量结论。

## 8. 原本地验证与远端交付状态

本地 Release 构建、`scalar_operator_oracles`、`scalar_capacity`、
`scalar_capacity_restart`、`scalar_reaction`、`scalar_affine_capacity` 和
`scalar_affine_capacity_restart` 六项不同 CTest 已通过。33 项 Python 选测检查
通过，inventory/catalog 均为 146 项，434 条
完整基线测试映射路径未减少覆盖。新增数值 gate 的首次运行没有历史证据复用。

| 已执行的证据 | 实际结果 | 适用结论 |
|---|---|---|
| 独立五点 FE 时间轨迹 | 6 场景、12 命令、24 个接受步；416 对场/率最大差 `3.185229857649574e-11` | 所列 P1/Q1/P2 的质量、历史与时间层 |
| 阶段诊断对照 | 80 个值最大差 `1.1022294188478554e-12` | 诊断与独立积分一致，不要求重建梯度通量差恒为零 |
| 实际输出储量 | 8 点最大误差 `1.7763568394002505e-15` | 所列绝热源驱动轨迹的加权积分 |
| MPI1/2 对照 | 36 对数值最大差 `3.1086244689504383e-15` | 所列分区的数值一致性 |
| GEN05 零梯度跨版本 | 2 场景、22 新命令；602 对快照、308 对历史、20 对 HDF5 dataset 的 132 对数值零差，四次双向恢复 | 常量与零梯度规范形式的旧恢复身份 |
| 新增恢复/拒绝 gate | 33 项结果、43 命令；14 条成功命令、29 条预期拒绝 | 新仿射配置的恢复身份、非法输入和 MPI 失败边界 |

新 gate 的 Q1 alpha/P2 BDF2 四次恢复覆盖 172 对场/算法率、92 对历史数值，
断点前另有 86 对场/率、46 对历史数值，全部零差。十二项签名拒绝检查完整
K/c/r 配置和未使用 fallback，十三项非法配置拒绝检查输入结构、数值和区域。
两个单例区域正对照确认有效路径可运行；四项几何拒绝准确报告 rank 1，包括
P1 零角点、P2 负角点以及两空间的有限系数求值溢出。零/负角点例的内部
Gauss4/Gauss5 值仍为正，实际拒绝来自角点支撑检查。原检查点、输出和分区
保护检查通过，非法求解没有发布字段或新检查点。

将独立参考质量改为质心容量，六例最大场差落在
`[0.0037064997491391694,0.24470943483490615]`；忽略梯度的五例差值范围为
`[0.031773335369612354,1.22620230370908]`。这只改变参考计算，没有修改生产
可执行程序注入故障。平移 P2 例的输出域实测为 x=[2,3]、y=[1,2]，负截距的
实际角点容量为 0.5 到 2.5；该例不求解本来就非法的负常容量反事实轨迹。

原始新数值和恢复证据分别为 `build/fem-gen-06-release/scalar_affine_capacity/evidence.json`
与 `build/fem-gen-06-release/scalar_affine_capacity_restart/evidence.json`；
[验证归档](../../docs/research/data/fem-gen-06/validation.json)记录源码身份、
实际命令、证据摘要及交付状态。

本地功能和上述检查通过。本轮恢复工作区后核对源码与原始证据指纹一致，复用
原本地通过证据，没有因恢复环境或提交号变化重跑本地数值项。此前自动审批曾阻止把
本次新增源码公开到 `saitoasukakawaii/EONSim-new`；用户随后明确批准，源码已由
[PR #100](https://github.com/saitoasukakawaii/EONSim-new/pull/100) 合并。具体源码身份与合并时间见第 6 节。

源码[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47754037574) 已实际通过
**96/96 Release CTest、61/61 Python**，0 数值跳过、0 历史复用。Python 五组
分别为 33、6、6、3、13 项。plan、summary、selected-inventory、JUnit、
CTest dashboard 和 receipt 的 96 项名称集合一致；全部来源指向本 run 与
checkout `70f53398abcbd68acfac6c892d1640a69656fad5`，其 tree 与固定实现相同。
三个 artifact ZIP 的字节数与 SHA256 均已按 API 元数据核对。

远端 JUnit 实际记录 `scalar_affine_capacity` 的 6 场景/12 命令，耗时
1.41102 秒；`scalar_affine_capacity_restart` 的 33 场景/43 命令，耗时
6.45282 秒。这些时间仅是该 CI 测试运行记录，不是性能实验。上表精细误差
继续来自原本地独立证据，不能据此声称远端重新测得了同一误差。
源码阶段的[网站任务](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47754037486) 只执行改动判定，
构建和 Markdown/草稿隔离步骤均跳过。源码的 96 项 CTest、61 项 Python 证明
及其来源冻结于已合并 PR #100。文档基于
`main@9362bd2c2ab80f9400b73ad1d7a44b7afb69dd88` 通过独立纯文档补充 PR 交付；
其 required/new numerical 均为 0，不把 96 项源码证明计作跨 PR 复用。
完整网站构建、四项保护检查和文档合并结果在对应补充 PR 的实际记录中归档；
草稿仍保留未发布。

畸变 Q1 的扩散刚度一般不是多项式。若独立对照使用不同求积规则，应分别说明
既有 K 积分的差异，不能把这部分差值误判为容量错误或据此放宽既有门槛。

[affine_capacity.yaml](../../cases/scalar2d/affine_capacity.yaml) 使用单位方形
mixed 网格、`c=1+x+2y`、u0=2、f=1、r=0、零 Neumann 和
K=`[[3,1],[1,2]]`。由弱式得到 \(E(0)=2(1+1/2+1)=5\)，故理论目标为
\(E(t)=5+t\)，最终 5.14。BDF2 配置 `dt=.035`、`steps=4`，请求步长
`[.03,.05,.02,.04]`；目标端点为 `[.03,.08,.10,.14]`。终时仍受 `dt*steps`
限制。实际 MPI2 运行的四个端点与目标一致，24 个单元、25 个 owned 节点经
独立五点积分得到终值 E=`5.139999999999994`，四端点最大误差
`6.217248937900877e-15`，离散 BDF 储量率最大差 `4.598543767997398e-13`。
末步重建梯度诊断 `stage_flux_balance=-0.002256073797067215`，不等于弱式
自然载荷的储量误差或代数残量。这里只记录单网格观测，没有新增收敛阶结论。

## 9. 适用范围与失效模式

当前实现只覆盖静态、分区域仿射容量及既有共形 P1/Q1/P2 空间。正性证明不
推广到高阶几何、多项式/任意表达式或时变容量；不支持焓、非线性材料历史和新拓扑。
浮点求值溢出直接拒绝，不能通过夹断系数改变模型。极小正容量可以加重时间
或线性系统的尺度差异，正性合法不等于给定求解预算必然充分。
恢复仍要求同 rank/分区，当前数值只覆盖所列固定小网格与 1/2 rank；没有新的
空间/时间加密、性能或多节点资格。

## 10. 参考资料与进一步阅读

本文推导来自第 2 节弱式、仿射函数的线性性质和几何形函数的单位分解；没有
引用未读取的论文。实现契约见[二维标量](../../docs/development/SCALAR_2D.md#静态仿射容量fem-gen-06)、
[离散与算子](../../docs/architecture/L2_DISCRETIZATION_AND_OPERATORS.md#fem-gen-06仿射容量与实际单元支撑)和
[时间积分](../../docs/development/TIME_INTEGRATION.md)。前置记录为
[区域常容量](regional-capacity-and-transient-conservation.md)及
[反应与零空间](regional-reaction-and-neumann-anchoring.md)。
练习：构造一个角点为零、全部内部 Gauss 点为正的仿射容量，说明为什么本阶段
仍拒绝它；再把网格整体平移，推导保持同一个物理容量场所需的截距变化。
本文保留于 `website/drafts/`，未发布。

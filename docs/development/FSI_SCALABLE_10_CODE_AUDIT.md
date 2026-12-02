# FSI-SCALABLE-10 源码审计

## 整体粗层与结构 GAMG

`MonolithicMg::configure_coarse` 在 `levels.back().matrix` 上配置由 `rcr_bulk_monolithic_mg_coarse_` 作用域控制的终层。64 个父 ranks 上，`coarse_processes=0` 与非零 `coarse_rows_per_rank` 选择满足每 rank 目标行数的最小整除布局。对于多行粗层，该模式的下限为 2 ranks。显式单 rank 使用 `coarse_rows_per_rank=0` 与 `coarse_processes=1`，并在 `coarse_telescope_` 作用域选择 MUMPS。作业 707 的终层有 1,190 行和 220,526 个存储条目。结构块仍单独运行六模态 GMRES/GAMG。

`configure_measured_coarse` 已监控 GAMG 粗层的矩阵、结构和数值世代，并检查所有 rank 的内存预算和求解器选项。单 owner、至多 256 行的准入条件限制了原入口的适用范围。C409 整体粗层需要独立核实候选 communicator 和实际内存。沿用原粗层事件，预期成本为 setup、预计应用次数乘以单次 apply、通信和重分布四项。计入独占事件或拆分父事件，避免重复累加嵌套时间。MPI 一致性、显式覆盖、迟滞和候选不合格时的回退均属于自适应策略的实现与验证边界。

## MPI setup 归约

提交 `1304419` 在 `src/algebra/monolithic_fsi_mg.cpp` 将七个同 communicator、同类型和同操作的整数 SUM 合并为一次。局部压力计数移到归约前，之后依序填充原有统计字段。保留 ownership scan、条件性 supremizer 归约与宽精度再现性核验。

`src/algebra/fsi_level_smoother.cpp` 先对 primal 与 pressure 行数做全局 SUM，然后在每个 rank 检查相同结果。省去的投票仅使用这些全域一致的总数。后续 rank-local 元数据与错误状态的集体检查仍用于保证一致返回。两处改动均作用于 setup。RCR apply 的端口 RHS 和失败标志仍在同一原有归约中收集，结构块返回仍在归还 RHS 借用视图及校正加回之前协调状态。

## FGMRES 和结构复用

当前 C409 用右预条件 FGMRES 和 MGS(100)。PETSc FGMRES 保存各步实际预条件向量。CGS2 通过根求解器的正交化选项更换投影，仍使用该柔性更新。MGS 的后续 dot 依赖已经扣除前一列投影的工作向量。见 [PETSc 3.23.7 FGMRES](https://github.com/petsc/petsc/blob/v3.23.7/src/ksp/ksp/impls/gmres/fgmres/fgmres.c) 和 [CGS](https://github.com/petsc/petsc/blob/v3.23.7/src/ksp/ksp/impls/gmres/borthog2.c)。

696 的结构块 setup 日志有 40 条。该日志记录结构近零空间维数和求解器 setup 入口。GAMG interpolation、结构矩阵数值更新、粗因子和完整层级各有独立状态。该作业的整体 MG 启动报告含 `refreshes=1 hierarchy_rebuilds=1 reuse_hierarchy=0`，需要按各次构建及实际 PETSc 事件判定后续结构层级复用。

## 校准选型的预处理入口

`coupled_coarse_choice.py` 在试验启动前绑定原始输入、有效选项、二进制、分区、绑核和作业收据，给出一个粗层配置提案。按内存、最少进程数、收据资格和迟滞筛选。显式参数覆盖会令选择器退出自动选型。应用次数只接受当前校准记录实际覆盖的范围，使用包含通信和重分布的独占试验总时间，保留 PETSc 嵌套事件供审计。实际 707 收据的两个配置分别在最少 1 或 2 个进程时选择单 rank MUMPS 或两 rank GMRES。五项选择器验证包括错误收据、越界、内存、迟滞和父 rank 否决演练。KSP 内部在运行中切换通信域以及子求解失败后的现场回退仍需测量和验证。

[实测选择器及复现命令](../research/data/fsi-scalable-10/README.md#实测粗层选择原型)

## 首个外层方向的分块残量

Braess–Sarazin 按量纲和字段 tag 分离 primal/pressure，使用局部网格实体块的缩放逆构造 $P_{pp} - B\widetilde F^{-1}G$。全局约束、压力可用性和 Jacobi 对角仍受一致性检查。RCR 层以整体 bulk 预条件器的响应构造端口小系统，外层作用时将端口 RHS 与失败标志一起归约。结构补偿在循环末端作用于实际自由结构子块。

707 的首方向在三种可比粗层布局中有相同的分块残量演化。沿同一字段比较，mesh 自由行的残量范数从预平滑后的约 $1.9\times10^{-7}$ 增至粗校正后的 11.4653，再降到返回前的 4.7099。结构自由行从 0.5164 增至约 2,268，后平滑为 968.05，结构补偿后为 0.8187。外层原式仍达标。此记录定位的是第一次 bulk PC 作用的分量传播，更高 restart 的后续方向行为仍需要同样的按字段捕获。

## 20 步结构复用

720 的实际 64-rank CSV 在每个 rank 记录 1 次结构提取、40 次结构 setup。每层 `PCGAMG Gal` 有 40 次，`PCGAMG Opt` 每层一次，累计结构 setup 最大 rank 为 2.8294 秒。PETSc 3.23.7 的 `reuse_prol` 默认开启，记录支持结构数值 Galerkin 更新期间沿用插值。该窗的累计结构 apply 事件为 561.433 秒，`VecScatterEnd` 最大 rank 为 723.684 秒，两类事件按嵌套范围各自解读。预条件器复用需要评估 ALE/约束变更与结构子解迭代增长。优先剖析 apply 和通信，因为当次 setup 占时很小。

[720 的结构和通信事件](../research/data/fsi-scalable-10/c409-native-twenty/720-gamg-events.json) · [PETSc 3.23.7 GAMG](https://github.com/petsc/petsc/blob/v3.23.7/src/ksp/pc/impls/gamg/gamg.c)


## 自适应数值 PC 与当前 Jacobian

现有 `AdaptivePcState` 逐次使用当前约束后的 Jacobian。以各行绝对和为尺度，同时监控对角和行绝对和漂移，并将漂移最大值、有界年龄及重建标志在父通信域归约。物理 FSI 的时间上下文包含步长和相关积分系数。域拒绝、时间上下文变化及迭代增长已有显式失效通路。策略通过 SNES 的 PC lag 控制数值因子复用。线性迭代耗尽会触发受限 stale-PC 重建，仍受原 Newton/function 预算限制。735 在单 rank MUMPS 的四步窗上核对原式、全场门槛、实际结构 setup 次数与策略报告。保留六模态结构的既有插值刷新机制。[性能与资格](FSI_SCALABLE_10_PERFORMANCE.md)


## PIPEFGMRES 独立运行验证

PETSc 3.23.7 的右预条件流水线实现针对可变预条件器。以同一 C409 冻结方程切换外层类型的 765 实测保留了当前 PC，独立复算两臂的原始外层和结构方程。事件归约下降，求解时间和 PC 应用代价增加，因此保留现有外层配置。试验修复只补入诊断 Python 层的历史 gate 目录，既有外层与结构门槛按原值生效。[PETSc 3.23.7 实现](https://github.com/petsc/petsc/blob/v3.23.7/src/ksp/ksp/impls/gmres/pipefgmres/pipefgmres.c) · [实测](FSI_SCALABLE_10_PERFORMANCE.md#pipefgmres-通信重叠的冻结对照)

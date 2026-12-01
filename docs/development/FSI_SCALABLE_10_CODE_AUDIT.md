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

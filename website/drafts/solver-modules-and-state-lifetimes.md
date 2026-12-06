---
title: "EONSim 开发记录：求解器模块与状态生命周期"
description: "ARCH-02 至 ARCH-06 的职责拆分、真实链接边界与跨版本重启验收。"
contentStatus: draft
taskId: "ARCH-02–ARCH-06"
pullRequest: "https://github.com/saitoasukakawaii/EONSim-new/pull/94"
baseCommit: "4d4fddd2e047c997e2cee6a02a28467bc145e553"
resultCommit: "49a1b29fdf528056c729482eb30afe5bb3c5ed93"
date: "2026-12-06"
---

# EONSim 开发记录：求解器模块与状态生命周期

## 目标与开发前状态

本次开发面向维护 PETSc 多物理求解器的读者：把已验证的计算过程拆成可以独立理解、编译和检查的模块，同时保留原有数值行为。基线是 ARCH-01 合入后的 `4d4fddd2e047c997e2cee6a02a28467bc145e553`。已有 PR #94 的 `6dd3666` 和 `ee5ecea` 只完成部分职责迁移，本次沿原分支继续补齐。

基线中，`nonlinear_system.cpp` 同时管理字段验收、KSP 真残量、精化、PC 更新和 SNES 生命周期；`fsi.cpp` 同时拥有边界处理、RCR、装配缓存和时间状态；`monolithic_fsi_mg.cpp` 包含完整层级。一个总库可以链接这些符号，却无法证明较低层模块没有反向依赖较高层。

## 设计依据与证据范围

本次依据仓库的 [L1 模块依赖](../../docs/architecture/L1_LAYERS_AND_DEPENDENCIES.md)、[耦合状态](../../docs/architecture/L2_MULTIPHYSICS_AND_STATE.md)和[单体 FSI](../../docs/architecture/L2_MONOLITHIC_FSI.md)契约实施，不提出新离散方程或求解算法。

- **实现证据**：PR #94 的实现提交 [`49a1b29`](https://github.com/saitoasukakawaii/EONSim-new/tree/49a1b29fdf528056c729482eb30afe5bb3c5ed93)。公共头文件及运行参数保持兼容，具体文件和职责见[架构记录](../../docs/architecture/ARCH_02_06_REFACTOR.md)。
- **验证证据**：实际构建、定向测试、独立模块消费程序及跨版本恢复，见[结构化记录](../../docs/development/ARCH_02_06_VALIDATION.json)。
- **理论证据**：本次没有新增数学推导；已有数学和状态契约继续适用。
- **性能证据**：本次未做成对性能测量。文件变短或模块数量增加不证明速度提升。

## 实际修改

| 范围 | 实现位置 | 责任边界 |
|---|---|---|
| ARCH-02 | `src/algebra/nonlinear/`、`linear/`、`preconditioner/` | 字段验收、真残量、精化、策略、回调和 Workspace 分开；驱动负责组织一次求解 |
| ARCH-03 | `src/physics/fsi/` 与 `src/physics/fsi.cpp` | 装配计划、临时工作区、边界、RCR、已接受状态分开；驱动保留统一提交和回退权限 |
| ARCH-04 | `src/algebra/multigrid/` | 粗空间、传递、层级、循环、粗求解、结构返回和诊断独立编译 |
| ARCH-05 | `cmake/EONSimModules.cmake` | 同一套对象构成窄模块与兼容总库；第三方依赖按真实使用要求传播 |
| ARCH-06 | `benchmarks/`、`research/experiments/` | 10 个基准/画像脚本和 12 个研究驱动归位；旧命令与导入入口继续转发 |

### 对象生命周期先于文件边界

`NonlinearSystem::Workspace` 保持原有成员和析构顺序。SNES 回调依赖的工作区、矩阵、残量与预条件状态必须在回调使用期间有效；拆成不同翻译单元后，这个约束仍由具体对象所有权表达，不引入第二套求解器后端。

FSI 中，`FsiStepAssembly` 是一次尝试借用的视图，`FsiAssemblyWorkspace` 保存可复用的装配缓存，`FsiAcceptedState` 保存已接受字段和时间历史。时间驱动决定何时接受、回退和输出。RCR 电容状态与主物理场共享时间接受点，不能因为代码移入单独文件就提前提交。检查点仍写同一组历史状态。

这些边界不要求积分点虚函数调用，也不需要在热循环里新增动态分配。函数体的机械核对和实际测试分别回答“计算是否搬对”与“组合后的程序是否仍工作”。

### 用真正的消费者核验依赖

第一次窄目标链接暴露了一个被总库掩盖的问题：FEM 调用的 `check_petsc` 定义在代数实现里。把同一函数体移到 `src/core/petsc_runtime.cpp` 后，`EONSim::fem` 可只依赖 runtime、mesh 和 geometry 完成链接，无需代数总库。

五个仓库外消费程序强制引用实际符号，完成编译、链接和运行。config、geometry、kernels 的直接动态依赖中没有 PETSc/MPI；parallel HDF5 的 MPI 使用要求则正确传给消费者。`libeonsim_core.a` 继续包含全部 67 个对象，与各模块归档对象名多重集一致，保留已有手动静态链接入口。

### 脚本入口与源码身份一起迁移

旧 `scripts/*.py` 入口在原模块 namespace 中执行 canonical 源文件，以保留函数 globals、monkeypatch、参数和错误传播。PR #94 已有的三个 `scripts/benchmarks/` 导入别名也继续存在。迁移映射和生产/可选/实验的证据边界记在 `research/entrypoints.json`。

新的运行收据哈希指向实际实现，避免只记录转发文件。历史证据不改写；已有源码身份检查继续拒绝以不同源码恢复同一研究记录。目录归属不改变求解器的默认值，也不把实验配置自动提升为已验证配置。

## 验证记录

| 已执行检查 | 实际结果 | 支持的结论 |
|---|---|---|
| 锁定 PETSc 3.23.7 Release，分别构建基线与候选 | 两者构建成功 | 当前 Linux 主工具链可编译和链接 |
| `ctest --test-dir build/arch-release -R <记录中的精确选择>` | 23/23 通过 | 覆盖受影响验收、失败传播、MG、装配、时间重试、MPI、HDF5 和重启路径 |
| 选中的 12 个 Python 模块 | 124/124 项唯一测试通过，另 19 项 FSI runner 通过 | 包括 44 次新旧 CLI help、导入、provenance、解析和 CI 证据检查；已有结果只计一次 |
| 其中 CI 选择与证据校验 | 34/34 通过，已计入上一行 | 拆出文件和 canonical 脚本继承原测试集合；未知新脚本仍拒绝遗漏映射 |
| 五个独立模块消费者 | 5/5 通过 | 使用要求与窄链接可用；不依赖总库掩盖符号缺失 |
| 四步 FSI 基线/候选与双向 checkpoint 恢复 | 字段与历史最大绝对差 0 | 该小网格、单 rank、固定配置的轨迹和恢复兼容 |

交叉恢复使用同一 45 节点、96 单元分区：generalized-alpha 的 `rho_infinity=0.5`，步长为 `0.002, 0.002, 0.0015, 0.0025`，壁面支撑刚度/阻尼为 `200/15`，RCR 的 `Rp/Rd/C=4/16/0.005`。非线性容差维持 `rtol=1e-11`、`atol=1e-13`；字段/历史比较使用已有 `2e-9` 门槛，独立 RCR 关系使用 `2e-10` 门槛。837 个字段标量及 4×40 列历史一致；第 2 步检查点在两个方向恢复至第 4 步均一致。RCR 关系最大缺陷为 `1.214306433183765e-17`，12 个 checkpoint dataset 的布局和值相同。

### 远端实现资格

实现提交 `49a1b29` 的[增量数值 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47650572680)实际运行 95 项 Release CTest 和 124 项 Python 检查，全部通过，没有复用旧 head 的数值结果。[网站构建](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47650572683)和验证结果归档也通过。CI merge checkout 的 tree 与实现提交一致，精确 SHA、artifact ID 和测试计数见结构化记录。后续仅文档收尾使用这些已执行结果，保留原始来源。

## 结果、限制与审阅问题

五项架构任务已有实际实现与有界验证。代码审阅应集中检查对象所有权、统一状态接受、collective 顺序、公共依赖传播以及旧脚本入口。迁移后的增量 CI 和合并状态以 PR #94 的当前 head 为准；早先 head 的成功不能替代本次验证。

本次未运行 Debug、旧 PETSc 兼容矩阵、全量回归、生产长周期或性能实验。单 rank 交叉恢复不证明跨分区重启；小规模 MPI 测试不证明多节点扩展。现有 pipe_3D 精度与大规模性能研究继续按其独立任务验收。本文保留为草稿，未经人工审阅不进入网站正式栏目。

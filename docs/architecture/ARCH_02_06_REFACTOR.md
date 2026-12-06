# ARCH-02–06：求解、FSI、MG 与构建边界

基线为 `4d4fddd2e047c997e2cee6a02a28467bc145e553`（ARCH-01，PR #93）。2026-12-06 本地实现与下述定向验证已完成；继续通过 [PR #94](https://github.com/saitoasukakawaii/EONSim-new/pull/94) 交付，保留原分支提交历史。实现提交 [`49a1b29`](https://github.com/saitoasukakawaii/EONSim-new/commit/49a1b29fdf528056c729482eb30afe5bb3c5ed93) 已推送。该实现的远端增量 CI 已通过，PR 仍待人工审查合并。

本任务只改变职责、编译和脚本入口的归属。物理方程、离散格式、求解器默认选项、容差、DoF 排列和 checkpoint 协议保持原有约定；不以本次重构宣称性能提升或完成官方 pipe_3D 数值资格验证。

## 原 PR 的两次历史提交

| 提交（2026-12-04） | 当时完成的边界 | 当时仍未完成的内容 |
|---|---|---|
| [`6dd366630de97e6105789e9f22c8ce933da3c652`](https://github.com/saitoasukakawaii/EONSim-new/commit/6dd366630de97e6105789e9f22c8ce933da3c652) | 非线性验收/线性策略/迭代改进/adaptive PC；FSI 入口、RCR 枚举与装配计划；MG 粗空间与传递；配置 OBJECT target | SNES/KSP 回调及 workspace、FSI 状态/数值装配、MG hierarchy/cycle、细分模块依赖 |
| [`ee5ecea3027be76ea2bc15c727310389895729e6`](https://github.com/saitoasukakawaii/EONSim-new/commit/ee5ecea3027be76ea2bc15c727310389895729e6) | 3 个 benchmark 移到 `scripts/benchmarks/`，保留旧 CLI/import，并加入入口检查 | 其余研究/性能入口与前述 C++ 边界 |

这两次提交创建时只记录静态搬迁检查，没有该会话的 Release、CTest、MPI 或性能运行。本次保留历史说明、3 个兼容别名及入口测试，以完整模块替换旧根目录抽取文件；旧提交或其 CI 不计入下述本次运行结果。

## ARCH-02：非线性、线性与对象生命周期

公共入口仍为 `NonlinearSystem`；`src/algebra/nonlinear_system.cpp` 负责连接求解流程。实现头文件留在 `src/`，没有扩大 `include/eonsim/` 的公开接口。

| 私有模块 | 职责 |
|---|---|
| `nonlinear/field_acceptance.*` | 按物理场验收残量与阈值 |
| `nonlinear/snes_callbacks.*` | SNES 残量/切线/收敛回调及当前 solve 的借用上下文 |
| `nonlinear/matrix_free_operator.cpp` | 精确算子作用及 matrix-free 回调 |
| `nonlinear/nonlinear_workspace.*` | 可复用的 PETSc 对象、options/config 快照、setup 与失效判断 |
| `linear/krylov_convergence.*` | Krylov true-residual 判定与原收敛回调的恢复 |
| `linear/iterative_refinement.*` | 原始矩阵行测量及直接解的迭代改进 |
| `linear/linear_policy.*`、`linear/linear_callbacks.*` | 线性求解策略、诊断和 KSP 前后回调 |
| `preconditioner/adaptive_pc.*` | 自适应 PC 的观测、复用和重建状态 |

这些相对路径均位于 `src/algebra/`。`Workspace` 持有长期资源，`Context` 只借用一次 solve 所需数据；`ActiveContext.current` 在原有 solve scope 退出时清除。SNES 仍是 workspace 最后声明的成员，先于其借用的矩阵和回调状态销毁。原 KSP 收敛上下文的所有权与恢复顺序保持不变。抽取没有引入新的求解阶段、分配点或 collective。

## ARCH-03：物理核、装配、状态与 RCR

`src/physics/fsi.cpp` 保留时间步尝试、非线性求解、失败重试和接受状态提交。局部物理核仍在既有 `fsi_element.cpp`、`fluid_element.cpp`、`solid_element.cpp` 和 `hyperelastic.cpp`。新增 `src/physics/fsi/` 私有实现：

| 模块 | 所有权与边界 |
|---|---|
| `assembly_plan.*` | `FsiAssemblyPlan` 保存固定拓扑的贡献顺序、COO 映射和局部装配计划 |
| `assembly_workspace.cpp`、`assembly.hpp` | `FsiAssemblyWorkspace` 持有跨时间步的缓冲、worker scratch 和冻结的精确作用缓存 |
| `assembly.cpp` | `FsiStepAssembly<false/true>` 以具体类型借用一次试算阶段；分别编译刚体与弹性实例，提供残量、切线、精确作用 |
| `boundary.*` | 入口轮廓、带标签压力面和壁面支撑几何 |
| `rcr_coupling.*` | 既有 `RcrStage` 的 0D 时间阶段与 3D 出口通量/残量/切线连接；试算出口状态单独返回 |
| `state.*` | `FsiAcceptedState` 持有已接受场、RCR/刚体状态、积分历史及既有 checkpoint 读写 |

装配回调只借用阶段数据，不提交历史。PETSc 插入仍在主线程进行，worker 缓冲不共享写入。RCR 保持原出口排序、驻定/移动端口积分、阶段与端点恢复顺序；移动端口的端点压力仍由端点面积/速度恢复。出口流量的 MPI 归约条件和位置未变，`RcrTrial` 的状态只在原接受位置移入持久状态。checkpoint 的字段、签名参数顺序、历史有效性检查和文件协议保持原样。

## ARCH-04：monolithic MG 的独立编译边界

`src/algebra/monolithic_fsi_mg.cpp` 保留公共入口与 PETSc shell adapter，公开的 `monolithic_fsi_mg.hpp` 不变。`src/algebra/multigrid/` 提供 7 个独立翻译单元：

| 文件 | 职责 |
|---|---|
| `coarse_space.cpp` | 候选向量、谱/压力增强及尺度 |
| `transfer.cpp` | tentative transfer、分布式候选收集、能量/散度保持改进和压力配对审计 |
| `hierarchy.cpp` | 层级构造、数值签名、精确算子绑定、缩放、存储生命周期与刷新 |
| `coarse_solver.cpp` | 粗层求解器与原 options 默认值 |
| `solid_return.cpp` | 固体近零空间与返回修正 |
| `cycle.cpp` | 残量、平滑、V/W/K cycle、粗层残量最小化及 apply |
| `diagnostics.cpp` | 既有报告、探针、归档和失败诊断 |

`data.hpp`、`coarse_space.hpp`、`transfer.hpp`、`hierarchy.hpp` 只在实现层共享数据和声明。已有 smoother、分布式布局与 PC 模块继续复用。层级成员顺序、PETSc 资源销毁顺序、分配和归约调用、cycle 运算顺序保持原样，不增加一种 MG 算法或改变默认策略。

## ARCH-05：模块目标、依赖与原归档兼容性

[模块声明](../../cmake/EONSimModules.cmake) 提供 `EONSim::runtime`、`geometry`、`config`、`mesh`、`fem`、`algebra`、`kernels`、`io`、`physics`，完整 PUBLIC/PRIVATE 依赖见 [L1 模块边界](L1_LAYERS_AND_DEPENDENCIES.md)。共同公开要求为 `EONSim::headers`、C++17 和原构建选项；私有 `src/` 目录不作为 public include path。

每个源文件只由所属 OBJECT target 编译一次，细分 STATIC target 为独立消费者提供接口，`eonsim_core` 聚合相同对象。默认静态构建继续产生完整的 `libeonsim_core.a`，保留直接链接该归档的旧 replay 工具；它不是只有传递依赖的空 interface。当前 Release 归档的 **67 个对象**与全部细分模块的对象多重集相同。

FEM 所需的 `check_petsc` 原样下移到 `src/core/petsc_runtime.cpp`，使布局构造可以依赖 runtime，而不反向链接 algebra。几何与局部物理核不获得 PETSc/MPI/YAML/HDF5/METIS 依赖；config 的 YAML 依赖为 PRIVATE。并行 HDF5 的 interface 显式携带 MPI 的编译和链接要求。PRIVATE 表示实现依赖，静态库所需的这些链接依赖仍由 CMake 传给最终消费者。

`verify_*` 改为链接实际使用的细分目标；CTest 名称和数值断言保留。应用 `eonsim` 继续链接完整 core。此次消费者验证使用现有归档，没有重新编译第二份生产实现：

| 消费接口 | 实际强制引用 | 验证结论 |
|---|---|---|
| `EONSim::fem` | `make_rigid_fsi_layout` | 编译、链接、运行通过；仅需 fem/runtime/mesh/geometry，无 algebra/core |
| `EONSim::config` | `read_config` | 通过；最终链接和动态依赖无 PETSc/MPI |
| `EONSim::geometry` | `tet4_geometry` | 通过；最终链接和动态依赖无 PETSc/MPI |
| `EONSim::kernels` | `neo_hookean` | 通过；最终链接和动态依赖无 PETSc/MPI |
| `EONSimHDF5` | `H5Pset_fapl_mpio` | 通过；确认 parallel HDF5 声明及 MPI 传递依赖 |

## ARCH-06：生产、研究与性能入口

生产 C++ 保持在 `src/` 与 `include/eonsim/`；数值回归在 `tests/`，自动化在 `scripts/cloud/`。22 个脚本实现迁到有明确用途的目录：

| 位置 | 数量 | 内容 |
|---|---:|---|
| `benchmarks/kernels/` | 3 | fluid COO/element report、FSI assembly 测量 |
| `benchmarks/solvers/` | 6 | foundations、FSI、nonlinear setup、PC recipes、multistep/Schur profiles |
| `benchmarks/scaling/` | 1 | 有限范围的 FSI block scaling 驱动 |
| `research/experiments/` | 12 | 时间/空间/周期/场重放与 tube/wall 研究 |

[入口清单](../../research/entrypoints.json) 记录全部旧路径、唯一实现路径、保留工具职责和证据边界。旧 `scripts/benchmark_*.py`、`profile_*.py`、`study_*.py` 继续支持 CLI/import；原 PR 的 3 个 `scripts/benchmarks/` 路径继续作为别名。公共 metrics、archive、外部格式适配和独立审计留在 `scripts/`。

转发入口保留 argv、异常/退出码和函数所使用的模块 globals，使原有 monkeypatch 继续有效。`__file__` 指向真正执行的实现，新的 source hash/receipt 记录 canonical 文件；历史 receipt 不改写，既有的源码身份检查仍拒绝代码变化后的直接续跑。`benchmark_fsi` 的执行体进入 `main()`，导入不再启动参数解析或仿真。

默认生产配置、已有明确验证范围的可选算法、研究组合和性能证据分别见 [研究边界](../../research/README.md)。移动脚本不禁用求解器选项、不提升其验证等级，也不启动性能测量。

## 本次实际验证与限制

环境：Linux，锁定 PETSc **3.23.7**，实数双精度，Release。基线 main 和新实现均构建成功。精简结果及命令/二进制身份记录在 [ARCH-02–06 验证记录](../development/ARCH_02_06_VALIDATION.json)。

- **静态搬迁审计：**54 个非线性函数体、62 个 MG 函数体保持原 C++ token；14 段 FSI 抽取体在局部名称/成员访问归一后保持相同运算；22 个 Python 实现的 AST 在去除入口引导、根路径/source provenance 调整及 `main` guard 包装后一致。这些检查辅助确认搬迁范围，不替代运行验收。
- **定向 CTest：23/23 通过，0 failed、0 skipped。**覆盖见下表；含 MPI 1/2 rank，`domains_alpha_verification` 内部运行 4 rank。不把全部 CTest inventory 计为本次已运行。
- **Python：实际选中的 12 个模块共 124/124 项唯一测试通过，另有 19 项 FSI runner 测试通过。**包含新入口检查 6 项、保留的 package 检查 2 项、CI 选择/证据检查 34 项，以及完整的既有解析、画像和场指标测试；之前运行的 profile 子类不重复计数。入口检查在启动仿真前验证兼容性和源码哈希，不计作性能运行。
- **跨版本状态兼容：通过。**同一 MPI 1、45 节点/96 单元的四步 generalized-alpha＋壁面支撑＋RCR 算例，baseline/new 的 837 个场标量和 4×40 列历史差均为 0；第 2 步 checkpoint 两向恢复到第 4 步，场和历史差均为 0。12 个 dataset 的名称、形状、类型、整数 metadata、物理签名、manifest 和值一致。独立 RCR 缺陷最大值 `1.214306433183765e-17`，低于原检查阈值 `2e-10`。这是该算例的实测结果，不推广为所有配置逐位一致。
- **模块消费者：**上表 5 个外部消费者全部编译、链接、运行通过，完整 core 对象集合核对通过。

| 验证范围 | 本次 CTest 名称 |
|---|---|
| 锁定 ABI | `runtime_mpi` |
| 线性/非线性生命周期、验收和失败 | `solver_failures`、`solver_failures_mpi`、`nonlinear_acceptance`、`nonlinear_acceptance_mpi`、`adaptive_pc_mpi1`、`adaptive_pc_mpi2`、`matrix_free_mpi1`、`matrix_free_mpi2` |
| MG 与固体返回故障 | `monolithic_fsi_mg_mpi1`、`monolithic_fsi_mg_mpi2`、`monolithic_fsi_solid_status_mpi2` |
| checkpoint 与并行输出 | `checkpoint_publication`、`checkpoint_publication_mpi`、`parallel_hdf5`、`parallel_hdf5_mpi` |
| 几何、局部 FSI、时间映射 | `boundary_geometry`、`fsi_element_jacobian`、`time_integration` |
| 耦合与装配 | `fsi_moving_plane_rcr`、`domains_alpha_verification`、`fsi_coo_verification`、`time_retry_verification` |

### 本次实现提交的远端资格

[数值 CI 47650572680](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47650572680) 对 `49a1b29` 的实现实际执行 **95/95 Release CTest**，0 failed、0 skipped、0 reused；selection 实际执行 **124/124 Python**。验证结果归档成功，[网站构建](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47650572683)通过。CI checkout 为 merge commit `005a62f40e7637673446fbf3febd930b9cd34a24`，tree `8c98b19587b2404baa74564e8f026e0e0e660595` 与实现提交完全一致。plan、numerics 与 receipt 的 artifact ID 记录在结构化证据中。

后续文档提交只固定上述已执行证据，保留原始运行来源；最终 PR 检查与合并状态以 GitHub 为准。95 项属于改动路径选择的子集，本次未执行全量 CTest、Debug、PETSc 3.19.6 或性能 benchmark。CI 路径映射变更按 `AGENTS.md` 继续人工审查。

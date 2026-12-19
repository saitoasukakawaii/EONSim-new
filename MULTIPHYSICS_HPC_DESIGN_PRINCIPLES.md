# 多物理场 HPC：总原则与分层设计入口

状态：采用；2026-11-27 核对至 main `2463f717`（PR #65）。P0–P8、B0–B5、G0B/G0/G5/G1、G2A/B/C 及后续 FSI/HPC 优化已交付；合成曲管曾通过 8 本地 rank，尚无多节点生产验证。最新状态见 [当前能力矩阵](docs/development/CURRENT_STATUS.md)。具体支持组合与证据见 [集成验收](docs/development/FEM_INTEGRATION_VALIDATION.md)；G2/G4 已有必要子集及二维 P2 标量，其余 G 阶段仍按需求推进。

目标是尽快完成可信、可运行、能扩展的多物理场计算链。**先完成再完美；减少重复验证和无用框架；从第一版明确 Debug/Release。** 本文件是 L0 的长期方向和文档入口；具体约束各有唯一归属，不再把所有细节复制在同一长文件里。

当前产品目标明确为：独立流体与独立固体 → 单体刚体 FSI → 单体弹性体 FSI。分离式 FSI 排在单体主线交付之后。基础标量算例仅用于建立可复用离散与求解链。

## 十条总原则

1. **按算例交付。** 每次推进一个真实计算闭环，不以类数量、目录数量或抽象层数量衡量进展。
2. **默认单一路线。** 一个主要 FEM 路径、一个代数后端、一套当前需要的离散与时间格式。成熟库能满足目标时优先复用。
3. **职责分开，实现保持直接。** 物理公式、离散映射、代数求解、耦合驱动、执行后端可分别理解；首版可以同库编译，无需层层继承。
4. **先定高代价语义。** DoF/owner、单位与符号、约束、残量与增量、时间层和状态所有权从开始就明确。
5. **分布式是真实数据分布。** 单 rank 先跑通，紧接着使用本地 mesh/state；全量复制不能充当 MPI 求解完成的证据。
6. **求值不提交状态。** 时间步和整体耦合接受之后才推进材料及模型历史，保证重试和重复残量评价可解释。
7. **形式先于优化表示。** assembled 为首版；matrix-free、libCEED、Kokkos、GPU 在实际成本和预条件方案清楚后加入。
8. **Debug 与 Release 同一数学问题。** 诊断开销不同，不改变方程、边界和停止准则；性能结论来自优化构建和完整计算链。
9. **已验证的算例直接复用结果。** 只检查新增或实际受影响的行为。算例已通过验收且原证据仍适用时，后续任务、PR 和阶段交付直接引用原提交及验收记录，并注明“复用历史通过证据，本次未运行”。复核指标、绘图或与外部基准对比时，优先读取已保存的原始输出。仅在相关改动可能改变结论、出现具体回归疑点、现有输出无法回答新的验证问题，或用户明确要求复算时，才重新运行所需的最小算例范围。任务结束、提交或阶段交付不触发全量验证。全量仅在用户明确要求时运行。文档改动只检查内容与链接，具体选测规则见[构建与最小验证](docs/development/BUILD_AND_VALIDATION.md)。
10. **抽象跟随实际复用。** 第二个使用者出现后再提炼；不预建 DSL、全后端兼容、通用插件和恢复策略体系。

“先完成”允许先用简单算法和局部实现，不允许把不稳定离散、失败求解或不守恒的接口传递当作可用结果。检查在合适边界完成，热路径避免重复防御。

## 分层文档及生效范围

| 层级 | 文件 | 负责的决定 |
|---|---|---|
| 入口 | [AGENTS.md](AGENTS.md) | agent 高频规则、按任务读取路线 |
| L0 | 本文件 | 产品目标、总体取舍、当前默认 |
| L1 | [模块与依赖](docs/architecture/L1_LAYERS_AND_DEPENDENCIES.md) | 技术栈、目录、职责、库复用边界 |
| L2 | [离散与算子](docs/architecture/L2_DISCRETIZATION_AND_OPERATORS.md) | 方程实现顺序、约束、装配、J/P 与预条件 |
| L2 | [多物理场与状态](docs/architecture/L2_MULTIPHYSICS_AND_STATE.md) | 生命周期、材料、端口、耦合与 checkpoint |
| L2 | [单体 FSI 契约](docs/architecture/L2_MONOLITHIC_FSI.md) | 刚体/弹性体未知量、ALE、界面消元与完整耦合切线 |
| L2 | [并行与内存](docs/architecture/L2_PARALLEL_MEMORY_AND_BACKENDS.md) | owned/ghost、缓存、执行空间、同步和性能 |
| L3 | [构建与最小验证](docs/development/BUILD_AND_VALIDATION.md) | Debug/Release、错误处理、检查频率 |
| L3 | [Doxygen 与代码注释](docs/development/DOCUMENTATION_AND_COMMENTS.md) | API 契约、数学/并行说明、注释示例和按需文档生成 |
| 实施 | [开发路线](docs/development/ROADMAP.md) | P0–P8 的任务、算例、最小证据与实际工作循环 |
| 工具使用 | [AGENTS 与 skills](docs/development/AGENTS_AND_SKILLS.md) | 放置、编辑、发现规则与可选模板 |
| 依据 | [EONSim/PERIGEE 审查](docs/research/EONSIM_PERIGEE_REVIEW.md) | 本地已读取源码和局限 |
| 依据 | [九个上游项目研究](docs/research/UPSTREAM_ARCHITECTURE_REVIEW.md) | 固定源码引用、采用/延期理由 |
| 审查 | [当前实现审查](docs/research/EONSIM_ARCHITECTURE_AUDIT_2026-10-29.md) | 实现与验证边界、问题复现、共享工作区更新后的复核 |
| 后续设计 | [下一阶段详细设计](docs/architecture/EONSIM_NEXT_STAGE_DESIGN.md) | 十四个参考的职责边界、求解/状态/观测改造与验收；未来接口明确标识 |
| 扩展设计 | [通用 FEM 规划](docs/architecture/GENERAL_FEM_ARCHITECTURE_PLAN.md) | 网格/空间/边界/接口、DoF/预条件、稀疏图、时间格式、输出与 native 执行；G0/G5/G1 已交付，其余阶段及未实施子集 deferred |
| 学习路线 | [20 组上游项目](docs/research/FEM_FRAMEWORK_LEARNING_2026-10-30.md) | 官方阅读入口、具体迁移产物和不照搬的边界；非性能排名 |

文档中的“必须”只用于结果有效性、明确数据契约和必要构建行为；“默认”允许随当前任务修订；“延期/触发条件”不构成当前开发门禁。研究文件和 skill 模板不增加强制流程。分层用于职责划分，不改变 Codex 的实际指令优先级。

## 当前默认与改变条件

| 决定 | 当前默认 | 何时改变 |
|---|---|---|
| 产品路线 | 小型自有 FEM＋PETSc；先复用已有可用代码 | 首个业务问题由成熟库更快覆盖时，选择 MFEM/deal.II 或既有框架替换对应职责 |
| 语言 | C++17、CPU/MPI | Kokkos 成为近期选项时，按选定版本统一升级；研究版本要求 C++20 |
| 首个问题 | 标量基础 → 分布式 → 独立流体/固体 → 刚体/弹性体 FSI | 热输运和 CHT 为后续业务扩展，不占当前关键路径 |
| 耦合 | 从首个刚体 FSI 起使用 monolithic；先单轴运动，再弹性体 | 分离式在单体主线交付后开发，6-DoF 按业务需要加入 |
| 时间与界面 | 默认 BE；适用模型支持变步 BDF2 与两类 generalized-alpha；共形 ALE、界面消元与共同提交 | 非匹配、重网格和误差估计式自适应按需求加入；支持范围见时间契约 |
| 并行 | 每 rank 单线程、局部数据、一次性准备图结构 | 测量证明需线程/设备/子 communicator 时 |
| 日常验证 | 仅验证受影响行为，复用未受影响的历史通过证据 | 公式、通信、性能分别增加针对性证据；全量仅在用户明确要求时运行 |
| skill | 仓库已提供 eonsim-knowledge-capture；hpc-feature 仍为未安装模板 | 实质成果按 AGENTS.md 沉淀；新的重复流程再提炼 skill |

当前默认不要求修改 EONSim、PERIGEE 或任何上游代码；本工作区已包含实际的标量和分布式求解代码。已有工程采用本方案时，先适配其技术栈与有效模块，不因文档偏好整体重写。

## 如何维护约束

修改某个决定时，更新其所属主题文件；只有默认路线改变才同步本文件。可在该处追加一句“原因/影响/替代决定”，无需每次生成 ADR、审批单或新设计文档。不要在 AGENTS.md、skill 和多份架构文件中各维护一套相同规则。

下一步见 [开发路线](docs/development/ROADMAP.md)。独立流体/固体、单体刚体/弹性 FSI、有限变形与同分区重启已有运行基线；后续按实际算例扩展规模、精度和适用范围。GPU、高阶、AMR 和复杂插件不是启动前置条件。

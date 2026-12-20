# L3：构建模式与最小验证

启动服务器算例时遵循 [Slurm 算例启动与排队规则](SLURM_CASE_START.md)。独立算例在预算内可批量提交，资源暂时不足时由 Slurm 排队。

2026-11-13 策略更新：PR 默认 Release 增量数值验收；Debug 仅供故障定位，不重复运行相同数值测试。Debug 构建和断言保留，性能评估另使用 Release Benchmark。

状态：采用。适用范围：构建、诊断、错误传播和验证。实际入口为现有debug/release presets、eonsim及CTest目标；INFRA-01新增锁定云环境入口，复用原provider与测试。

## Debug / Release 的明确设计

### 编译模式与运行诊断分开

| 项目 | Debug | Release |
|---|---|---|
| 用途 | 开发、定位数值/内存问题 | 实际计算、扩展性与性能测量 |
| 优化/符号 | CMake 对应工具链的 Debug 默认值 | CMake Release 优化；需要采样时可另用 RelWithDebInfo |
| `MHPC_DEBUG` | `1` | `0` |
| 索引、尺寸、owner、稀疏图断言 | 开启 | 去掉重复内部断言 |
| 完整向量扫描、Jacobian 差分、矩阵导出 | 显式选择后运行 | 默认关闭；保留按需诊断入口 |
| 输入有效性、文件错误、求解失败 | 保留 | 保留 |
| 数学公式、边界条件、停止准则 | 同一实现 | 同一实现 |
| 日志 | 默认较详细，可降低 | 默认简洁，可提高 |

`-diagnostics basic|full` 是运行期开关，不改变编译模式。Release 开启详细日志不会自动变成 Debug；`RelWithDebInfo` 也不能代替 Debug。`NDEBUG` 与自定义宏统一由构建设置，禁止在不同源文件各自定义。

实际 CMake 目标包括 `eonsim_build_options`、`EONSim::runtime/geometry/config/mesh/fem/algebra/kernels/io/physics`、`eonsim_core`、`eonsim` 和 `verify_*`；模块声明在 `cmake/EONSimModules.cmake`，测试注册在 `cmake/EONSimTests.cmake`。每个实现由所属 OBJECT target 编译一次，细分静态库服务独立消费者，完整 core 聚合相同对象。默认静态构建保留原 `libeonsim_core.a`，应用仍链接 core，验证程序按实际使用链接细分目标。公开头为 `include/eonsim/`，私有 `src/` 实现头不导出；依赖方向见 [L1 模块边界](../architecture/L1_LAYERS_AND_DEPENDENCIES.md)。

`BUILD_TESTING=ON` 才注册验证。Debug/Release presets 分别使用 Ninja 独立目录，`MHPC_DEBUG` 由配置生成，不覆盖两种构建的数学模型。

`benchmarks/` 和 `research/experiments/` 分别持有显式执行的性能与研究驱动，不加入默认生产调用或 CTest。22 个旧 `scripts/` 入口和 3 个历史 `scripts/benchmarks/` 别名继续可用；完整归属与源码证据规则见 [入口清单](../../research/entrypoints.json)。入口兼容性测试不启动仿真，不将其通过数记为数值或性能验证。

```cpp
// 只把无副作用的内部不变量放在 Debug 断言中。
#if MHPC_DEBUG
assert(local_dofs_are_valid(cell_dofs, local_state_size));
#endif

// 必需调用不放进 assert：Release 也必须执行求解及错误传播。
PetscCall(KSPSolve(ksp, rhs, dx));
PetscCall(KSPGetConvergedReason(ksp, &reason));
// 由调用者把 reason <= 0 转为失败状态，统一决定作业退出或时间步策略。
```

上面的 PETSc 片段应位于遵循 PETSc 返回码约定的函数内。API 调用成功不等于数值收敛，必须读取 KSP/SNES 的停止原因；这项检查在 Release 保留。[PETSc 收敛原因](https://petsc.org/release/manualpages/KSP/KSPGetConvergedReason/)

初期不默认启用 `fast-math`，也不使用与目标节点不兼容的本机专用指令集。Debug 可在排查内存错误时使用 ASan/UBSan，不把 sanitizer 变成每次开发的强制环节。

### 构建与依赖配置

仓库提供 debug/release presets。常规数值验收使用 Release：

```sh
cmake --preset release -DBUILD_TESTING=ON
cmake --build --preset release --parallel 2
ctest --preset release -R 'solver_failures|nonlinear_acceptance' --output-on-failure
```

发生具体错误再用 Debug 最小复现和 debugger：

```sh
cmake --preset debug -DBUILD_TESTING=ON
cmake --build --preset debug --parallel 2
ctest --preset debug -R '^solver_failures$' --output-on-failure
# gdb --args ./build/debug/eonsim -case <故障算例.yaml>
```

手工并行度需按机器配额调整；云端优先使用下节自动配额入口。Debug 不承担与 Release 对称的默认回归套件。

PETSc 调试构建与优化构建分别记录。应用 Debug 可在 ABI 相容时使用优化依赖以降低环境成本；排查 PETSc 内部问题再切换其调试构建。正式性能数据使用优化 PETSc，不能只把应用设为 Release。[PETSc 性能文档](https://petsc.org/release/manual/performance/)

### 从干净云机恢复与验证

需要Linux x86_64云端主机、bash、curl、sha256sum、Git、系统CA，以及GitHub release和conda-forge下载权限。主锁要求x86-64-v3 CPU；建议至少4CPU、8GiB内存及12GiB可用磁盘。云端与本地环境的验证证据分开记录；PR #23 另有用户授权的 WSL2 运行记录，不代表原生 Windows 已验证。

```bash
git clone https://github.com/saitoasukakawaii/EONSim-new.git
cd EONSim-new
# 可指定任意可写的云端前缀；不依赖/workspace/.eonsim-tools。
scripts/cloud/restore.sh 3.23.7 /opt/eonsim-cloud
scripts/cloud/run.sh 3.23.7 release core /opt/eonsim-cloud
# 仅在诊断故障时执行 Debug 小检查
scripts/cloud/run.sh 3.23.7 debug core /opt/eonsim-cloud
# 全量仅在明确要求时运行
scripts/cloud/run.sh 3.23.7 release all /opt/eonsim-cloud
scripts/cloud/run.sh 3.23.7 debug all /opt/eonsim-cloud
# 仅当本次修改涉及 PETSc 3.19.6 兼容路径时，才按需运行旧版专项检查
scripts/cloud/restore.sh 3.19.6 /opt/eonsim-cloud
scripts/cloud/run.sh 3.19.6 release mpi-failure /opt/eonsim-cloud
```

`/opt/eonsim-cloud`必须由执行用户可写；省略最后参数使用仓库忽略的 `.cloud/`。
干净恢复验证使用新的空目录；再次执行同一restore命令验证包缓存复用，再实际执行run。
缓存不包含编译产物或测试结果。锁及来源见[依赖清单](../../environments/README.md)。

入口复用原preset但以 `-B build/cloud-版本-模式` 隔离ABI，显式开启原PETSc provider及OpenBLAS。
云入口同时显式设置 `EONSIM_VERIFY_LOCKED_RUNTIME=ON`，才注册仅适用于锁定 OpenMPI/32 位 PetscInt 的 `runtime_mpi` 探针。
该选项默认 OFF；普通 `BUILD_TESTING=ON` 不附带锁定环境的 ABI 限制。PR #23 检查点启用探针时为 60 项，普通配置少一个 runtime_mpi。数量随源码和配置变化，执行前使用 `ctest --test-dir <构建目录> -N` 读取实际 inventory，不硬编码测试总数。
清除编译器激活脚本的优化flags，让Debug/Release采用自身CMake标志；清除PYTHONOPTIMIZE以保留数值断言。
编译线程取CPU affinity、可见cgroup v2当前组/祖先配额、内存每任务2GiB预算及上限4的最小值。
当前未实现cgroup v1探测；这类部署应先迁移到v2或手工受控构建，不宣称已自动识别其配额。
CTest串行调度测试，各MPI rank的OMP/OpenBLAS/MKL线程均1；既有4rank小测试允许在较少CPU上oversubscribe，仅用于正确性，不作性能结论。

证据保存在 `build/cloud-版本-模式/evidence/`：

- `summary.json`：SHA/dirty、平台/配额、依赖版本/包源/锁哈希、构建模式、选择、命令退出码/超时、逐测试rank/通过/失败/跳过及日志位置。
- `junit.xml`：CTest实际结果及测试输出；`ctest.log`保留成功与失败的数值验证输出。
- `configure.log`、`build.log`、工具版本、runtime-preflight/linkage日志、petscconf.h与petscvariables。
- `Testing/`、CMakeCache及测试生成的原始日志随CI artifacts保留14天；长期引用需另归档精简结论。

```bash
cat build/cloud-3.23.7-release/evidence/summary.json
cat build/cloud-3.23.7-release/evidence/ctest.log
```

任何非预期跳过、空选择、不完整JUnit或非零CTest退出都判失败；预期错误由既有测试断言错误原因、状态和恢复后正常返回，与应用异常退出/超时区分。CTest沿用原超时；外层Linux子进程收养及进程组清理仅处理本次验证后代，不杀无关作业。

### PR 增量 CI 与精确清单

GitHub Actions `core-numerics.yml` 仅在面向 main 的 PR 自动运行；分支 Push 与合入 main 不重复触发数值 CI。PR 必需数值检查只保留 PETSc 3.23.7 Release；Debug 通过 workflow_dispatch 手动运行。纯文档/网站改动仍生成选测结果，但不恢复 PETSc、不编译、不执行数值检查；网站工作流独立且未修改。

`scripts/cloud/selection.json` 记录路径到 CTest 名称、构建目标及 rank 的显式映射。共享代码映射到受影响入口的代表性检查，不代表完整下游验证。新增生产文件、测试或 CMake 注册项须同步映射；未知非文档路径直接失败，禁止自动回退 `all`。重命名按旧路径删除和新路径新增分别判断。旧版锁变化不启动主锁数值检查，仍需开发者按兼容策略选择手动旧版专项。

首次按 PR base 与实际合并预览的差异选测。后续只复用同仓库、同 PR、相同 base SHA、相同规则/构建/依赖指纹、且旧 head 为当前 head 祖先的成功 workflow receipt。查询最近最多 90 个成功 PR runs；无可用凭据、artifact 缺失/过期、非祖先历史或基线变化时，重新选择当前完整 PR 差异涉及的项，仍不运行全量。当前不跨 PR 复用，也不缓存编译产物。

复用证据只要求每项 Release 的原 run/提交；新 head 的文档改动不会重跑这些数值项。受影响项重新运行，其他项标为历史证据复用；失败、取消、未知或不完整记录不参与复用。选测、实际运行、继承来源分别保存在 `incremental-plan`、`numerics-*`、`incremental-receipt` artifacts，保留 14 天；长期验收另存精简记录。

云入口支持第五参数传入 JSON 清单，形如 `{"tests": ["poisson_verification"]}`：

```bash
scripts/cloud/run.sh 3.23.7 release explicit .cloud build/ci/plan.json
```

执行器配置后读取真实 CTest inventory，核对映射完整性、名称唯一性及清单非空；只构建所选测试对应的目标和锁定运行时探针。细分目标使只依赖 geometry、kernels、io 或 algebra 的验证入口具有各自依赖闭包；构建应用 `eonsim` 仍需要完整 core 的全部模块。OBJECT 目标只消除同一次构建中重复编译实现，不代表跨 CI run 复用编译缓存。运行时探针按所选最大 rank 检查一次；若已选中 runtime_mpi，不额外执行同一探针。JUnit 必须与选择清单完全对应，缺失、重复、意外跳过或失败均拒绝通过。

`workflow_dispatch` 的 `selection` 提供 `incremental`（默认，比较 `base_ref`）、`explicit`（逗号/空白分隔的精确 `tests` 名称）、`all`（用户显式全量）。PR 不允许切换为 explicit/all。workflow_dispatch 的 mode 默认 release，针对故障可选择 debug 配合 selection=explicit 的精确测试名；Debug 只保存专项 evidence，不产生 PR receipt。手动全量仍经过精确 inventory 与结果核对；只有勾选 `run_legacy_petsc` 才运行 3.19.6 Release 的 mpi-failure 专项。手动运行不作为 PR 历史复用基线。

工作流不使用顶层 paths-ignore 跳过必需检查；选测失败时 Release 和 receipt 检查也失败，不能以依赖 job 被跳过掩盖错误。不修改仓库保护规则，不用 `[skip ci]` 作为跳过数值测试的实现。改造尚未合入 main 时，远程默认分支仍使用旧配置；实际 PR/验收状态见 CODEX_PROGRESS。



## 精简测试与不过度防御的执行规则

### 按影响范围选测，复用历史通过证据

默认不在每次开发结束、提交、PR、阶段交付或跨 Task 接续时运行全部测试。先用 diff 和调用/依赖关系确定受影响行为，再选择下面的最小检查。历史已通过且相关代码路径、依赖、配置和测试输入未受本次改动影响的测试，不重新运行；提交号变化或无关文件变化不使其证据自动失效。

| 改动类型 | 默认动作 |
|---|---|
| 文档、注释、排版 | 阅读/链接检查，不编译、不跑数值测试 |
| 普通功能、边界参数或 I/O | 编译受影响目标＋一个相关小算例 |
| 通信、编号、装配所有权 | 上述动作＋同算例 1/2 rank 对照 |
| 材料、稳定化、残量/切线公式 | 一个局部方向导数或解析/制造解检查＋相关算例 |
| 性能改动 | 同一代表算例在 Release 下对比耗时、迭代数和结果 |

不强制测试先行、全量 CTest、覆盖率指标、全平台矩阵或重复验收。普通小改动不新增只复述实现的单元测试。已通过的检查仅在后续修改实际影响该检查、出现失败或有具体回归疑点时重跑相关项，不能因为其他模块继续开发就重跑整套。

共享基础设施、公共接口或构建配置变更也只选择实际受影响的使用者、模式及兼容路径；不能仅以“基础设施大改”“版本交付”或“保险起见”为由运行全量。全量套件仅在用户明确要求全量验证时运行。不删除既有测试，不将历史通过视为被改动路径的当前验证。

复用证据时在现有任务记录中注明原提交、原命令/环境/结果（或其归档链接）、本次不受影响的理由，并写明“复用历史通过证据，本次未运行”。本次实际执行、历史证据复用、未验证、跳过、取消和失败分别报告；不能把未运行项计入当前提交通过数。不为选测新建审批流程或独立计划文档。

选测使用现有 `ctest -R` 或标签入口；执行前以 `ctest -N -R '<测试正则>'` 核对选中项，避免无过滤 CTest 或 `run.sh ... all` 意外扩大范围。相关检查通过后结束验证，不在本地、PR 和 main 之间主动重复相同检查；若后续合并实际改变了相关代码或配置，只补受影响项。

长期案例随当前路线逐个增加：标量基础、低 Re 通道、独立弹性体、给定运动 ALE、单轴刚体 FSI、弹性 FSI。同一几何的静态/动态或材料变化优先作为配置变体；案例兼作示例与回归，不另建几乎相同的三套数据。

### FSI 验收证据复用

**同一验收项通过一次即可。** 按“算例、求解路径、物理窗口、判据”逐项查证。某一项待补不影响其他项的有效结论。进入新阶段、更换会话或审查人、合并提交、重新生成报告均不触发复验。用户明确要求复算时仅执行指定范围。

1. **先查记录。** 以最新累计登记表、独立收据和任务记录为准，纳入后续签发结果。核对在途作业和提交回执，已排队、运行中或提交结果不明的同一任务只跟踪或对账，不重复提交。
2. **核对适用范围。** 按[证据判定器](../../scripts/workflow/fsi_evidence.py)核对相关源码、可执行文件、依赖、输入、网格与分区、并行布局、求解选项、初态、时间步、窗口和输出及验收协议。提交号单独变化不使证据失效。保留原提交、归档清单和独立收据的身份，不把原结果改记为新版本实测。
3. **只补缺项。** 在现有任务记录中列出原证据、覆盖范围、缺口及决定。复用项注明“复用历史通过证据，本次未运行”。无缺口即结束，不生成空批次，不补跑整套算例。

| 决定 | 适用情况 | 允许的动作 |
|---|---|---|
| `BLOCKED` | 同一身份和判据有未解决的失败，或必要的身份、依据、前置条件缺失 | 先诊断或补齐依据。不得挑选另一份通过记录覆盖失败，也不得反复重跑直至通过 |
| `REUSE` | 身份匹配，独立通过收据已覆盖所需判据 | 直接引用并停止。无需重复运行求解器、核验器或重新签发 |
| `REVERIFY` | 已有原件足以回答新增问题或补齐未覆盖的判据 | 仅离线核对缺项。保留其余通过项，不启动新的物理求解 |
| `RUN` | 相关变更产生新的运行身份，或已明确必须补采且原件无法提供所需数据 | 先写明影响、原件为何不足和最小范围。输入齐备且对应前置条件满足后，仅计算必要路径和窗口 |

将调度决定与验收结论分开记录。`REUSE` 引用原有 `PASS`，本次新增通过数为零。未运行、取消、失败、未知或阻断均不得计入通过数。新收据并入累计记录后再规划下一批，禁止从旧快照重复派发。出现具体回归疑点时只重审受影响的结论。保留既有阈值、独立验收要求和 PR 必需检查。

**按已有证据确定下一步**

- [DEV-01～12 决策表](FSI_DEV_12.md)中已通过的 Jv、材料切线、回滚和 MPI 检查，在原覆盖范围内直接复用。局部切线通过不能代替全局守恒验收。
- [官方管道](FSI_QUAL_01_PROTOCOL.md)已有九场对照时，新增质量或能量指标先查原始场与时间历史。只补缺失数据，按[接受步和检查点约束](ASYNC_19_22_FSI_QUAL_04.md)续接。保留[历史功率失败](ASYNC_18_946.md)，不得为此重做全部已通过的九场对照。
- [B416 与 C409](FSI_QUAL_02.md)按算例、路径和窗口分别判定。短窗通过不能外推到长窗。正式性能优化与计时只使用已满足相应物理资格的范围。性能配对按测量协议执行，直接引用既有资格，不重复整套物理验收。

### 少而有价值的数值检查

- 单纯“退出码为零”不足以判定成功：同时看求解收敛与该算例的一个主要物理量，例如质量平衡、热流或位移。
- 新离散项首次接入时，做一次小网格解析/制造解或加密比较；此后不在每次普通改动重做收敛研究。
- 新 Jacobian 做少量方向上的 `Jv` 与残量差分比较，优先覆盖边界/耦合项；不默认对完整大矩阵逐列差分。
- 首次加入单体 FSI 的接口或 ALE 导数，选择包含跨场扰动的整体方向；仅验证单场对角块不足以确认组合切线。Debug 按需检查即可，不在每步生产求解中重复执行。
- 并行与 Debug/Release 对比使用同一离散问题、规范及容差；允许浮点归约顺序导致的差异，不要求逐位相同。容差按量纲、离散误差和 solver tolerance 写入对应 case，不全工程统一一个数。
- 短算例用于日常反馈；长期稳定性、极端网格与实验验证随实际版本用途再做，不阻塞无关功能。

### 检查放对位置

配置、网格、分区包和依赖兼容性在读入/准备阶段检查一次；内部索引和结构不变量主要放 Debug。Release 保留会使结果无效的事件：不可逆文件失败、非法单元几何、非有限求解结果、线性/非线性/耦合未收敛。

利用已有几何计算及残量规约完成这些检查，不为每个数组访问附加分支，不每次迭代扫描整张稀疏图，不创建多层 bool/status/exception 的重复包装。未实现功能在配置阶段明确报错，不静默退化到另一种方程、时间格式或松弛容差。

默认 max_retries=0，失败停止并保留已接受状态；已实现可配置的有限缩步、G5 历史恢复与事件控制。错误是否可重试由具体驱动契约决定，不开发通用恢复策略管理器。

## 引入上游库时保持同一验证尺度

记录实际采用的发行版本/commit、标量精度、索引位宽、编译器和必要后端选项；不把研究快照默认分支当作已验证的依赖组合。使用 Kokkos 时，按所选版本同时更新语言标准和工具链，不能只添加链接库。

上游库自带的大型测试套件不成为每次应用开发的门禁。首次接入只确认目标配置和一个实际使用该能力的算例；后续依赖升级时验证本项目受影响路径。只有修改上游库自身实现或出现具体缺陷时，才运行相关上游测试。

增加某个 Debug 检查后，确认其副作用不会成为 Release 必需步骤；编译器优化后出现差异时，优先排查未初始化值、越界、共享状态和实际依赖配置，不以两套数学代码掩盖差异。

## 文档生成

Doxygen 是可选开发工具，单独生成 HTML；不加入默认 build，也不挂接数值测试。首次配置、文档语法批量变更或交接时生成一次，修正实际错误；普通注释变更按阅读和必要链接检查处理。没有注释覆盖率门禁，文档 warning 不默认阻断开发。

目前已提供可运行的 Doxyfile；顶层 CMake 在 `MHPC_BUILD_DOCS=ON` 时注册可选 `docs` target，默认关闭，也可以直接调用 Doxygen。具体命令、配置和源码契约写法见 [文档与注释规范](DOCUMENTATION_AND_COMMENTS.md)。Debug/Release 共享 API 文档，诊断差异在契约中说明。


## 已执行的阶段交付验证

历史 G0B/G0/G5/G1 功能交付见 [PR #23 集成验收](FEM_INTEGRATION_VALIDATION.md)：主锁 Debug/Release 各 60 项、兼容专项 13 项通过，最多 4 rank。这是归档结果，本次文档同步未重新运行。PR #24 后旧版不进入日常 CI；2026-11-13 起默认仅 Release 增量检查。历史 #59 源码 CI 实际选测 85/85 Release、54/54 Python；最新 #65 源码 CI 实际新执行 83/83 Release、54/54 Python，未新增全量、Debug 或旧版验证。见 [当前状态](CURRENT_STATUS.md)。以下为历史基线。

2026-10-29：Debug 和 Release 均通过 13 项 CTest，涵盖 Poisson、分布式布局、
流体/固体/ALE、刚体/弹性/超弹性 FSI 的局部与总系统导数、接受状态、失败退出和重启。
重启检查使用 1/2 rank；有限变形 FSI 的直接解/FGMRES 块解使用 1/2/4 rank。
`-solver_report` 输出有效 DoF、非零元、线性迭代、SNES 内部总耗时、装配和 ghost 更新时间。
Linux 下 `peak_rss_*` 使用 getrusage 的进程高水位值；`rss_*` 是求解后的驻留内存采样。
这些是诊断数据，不增加日常测试门禁。性能范围与限制见 PERFORMANCE_BASELINE.md。

## 语义 PC 分组（G0B）

独立流体与现有单体 FSI 可以显式选择 `solver: {pc_recipe: physics}`（也支持
`quantity`、`hybrid`），或使用 `-pc_recipe hybrid`。省略时默认求解和存储编号保持原状；
不能与 `-block_pc` / `-schur_pc` 同时使用。这不是生产存储重排功能。
`-pc_plan_report` 输出owned块大小与实际options prefix；`-linear_report` 继续使用原物理验收字段。

针对索引/故障的快速检查：激活仓库锁定环境后执行
`ctest --test-dir build/cloud-3.23.7-debug -R '^pc_plan_' --output-on-failure`。
真实算例选择 `-R '^pc_recipe_'`，包含三recipe对直接解、COO/重启以及hybrid真实缩步。
公共接口与最终集成只选择受影响的真实算例，不能用索引测试代替必要的数值验收，
也不因此默认运行 `all` 或双模式全套。索引/故障测试同时标记mpi-failure以供旧锁按需专项验证。
实现边界与证据见 [整体实施记录](FEM_INTEGRATION_VALIDATION.md)。

`-linear_report` 用实际的未缩放 KSP 算子重新计算 `A*x-b`。迭代次数用尽时，最后一个 Krylov 近似仍有定义。此时报告 `linear_iteration_limit_residual` 的 2-范数、右端 2-范数和独立标记的逐物理场残量，保留原 KSP 失败原因。正常收敛的修正继续输出 `linear_residual`。当 PETSc 启用内部对角缩放，或预条件器失败导致近似解无可靠含义时，程序记录无法测量的原因。默认执行路径无需额外的矩阵乘法。零次和一次迭代的 GMRES 制造解在一、两个 MPI 进程均核对了真实范数。

共享主机需要固定 MPI 核心时，可在同一个编译脚本前设置 `PRTE_MCA_rmaps_default_mapping_policy=core`、`PRTE_MCA_hwloc_default_binding_policy=core` 和符合实际 CPU 配额的 `PRTE_MCA_hwloc_default_cpu_list`。脚本会保留调用方指定的映射。未指定时使用 CI 原有的 oversubscribe 设置。

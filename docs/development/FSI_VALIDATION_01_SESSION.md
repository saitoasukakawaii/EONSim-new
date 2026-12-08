# FSI-VAL-01 · 执行与来源

启动时 GitHub 上的 `main` 和 `codex/fsi-validation-01` 同为 `aadcccc8a2ca415e7c3b23b6bab54e58d2612455`，开放 PR 数为零。工作树、构建、实验和 Slurm 作业各自隔离。2026 年 12 月 7 日再次 fetch 后，`origin/main` 仍在该提交。生产提交 `21b749d8` 先推送，回归测试提交 `a82ca9d8` 随后推送。当前算例计算锁定测试提交，同一生产代码的身份可由 Git 文件对照验证。[基线收据](../research/data/fsi-validation-01/baseline.json)

| 工作 | 实际调度模型与推理档位 | 工作范围 |
|---|---|---|
| 源码审计、数学推导、实现与代码复核 | GPT-6.2 Astra · Ultra | 两套实际源码、稳定本构、时间映射和混合 ALE 导数 |
| 远程构建和正式算例 | GPT-6.2 Sol · Low | 实际 Slurm 身份、直接法、检查点与运行收据 |
| Windows 本地回归 | GPT-6.2 Sol · Low | 同一 MSVC 环境下分别构建基线及候选 |
| 独立方程和停止判据 | GPT-6.2 Sol · Ultra | 原生 A、b、x、SNES 状态和字段映射、检查点、几何 |
| 独立物理场比较 | GPT-6.2 Sol · Ultra | 原生场解码、对齐、质量矩阵范数、截面与时间历程 |

协调器管理 Git 和数据交接。原始数值验收由独立核验者签发。一次生成临时差分时，本地任务分支出现了 `8ea8541` 临时提交。协调器保存该本地对象并仅恢复索引和引用，核对远端仍为 `aadcccc8`。随后生产提交直接以 `aadcccc8` 为父提交。

## 历史证据的可用范围

772 是固定版本的 svFSI 官方 80 步参考；779、780、785、790 是独立输入的容差或时间步试验。787、795 核对 EONSim 两次 Release 构建；788、789、792 和 794 保存了修复前的失败。796 是修复后默认启动的历史轨迹；827 采用后来独立分支的启动映射。两次历史轨迹都有 80 个接受端点。797 的历史后处理因精确比较浮点时间增量而失败。作业状态、源码、ELF、输入清单、失败理由及实际磁盘路径见[历史作业收据](../research/data/fsi-validation-01/historical-slurm.md)和[当前基线首步收据](../research/data/fsi-validation-01/baseline-845.md)。

## 构建与故障记录

| 作业 | 实际结果 |
|---|---|
| 841 | 缺少 METIS 路径，CMake 配置失败 |
| 842 | 显式使用锁定依赖路径后成功构建；4/5 项测试通过，MPI 子测试缺分配的 slot |
| 843 | 上游资源配置失败后取消 |
| 844 | 使用 4 个单核任务重新运行基线定向测试，5/5 通过 |
| 845 | 32 ranks、SuperLU_DIST，默认积分配置接受一步并保存三次实际校正 |
| 846 | 候选 `a82ca9d8` Release 编译和 6/6 项定向测试通过 |
| 847 | 正式第一条线性返回前，由原残量协议的配置检查拒绝 |
| 848 | 使用与 845 对齐的直接解协议和单独候选 YAML，三次真实校正，独立首步通过 |
| 849 | 接受重启后的物理步 2，随后收集器因固定文件名与实际 `_restart1` 后缀不匹配而失败；保留原件并按 PVD 重核 |
| 850 | 修正收集器后从 848 的检查点续算物理步 2–4；正式阶段独立验收通过 |
| 851 | 848 的首个冻结系统上，无预条件 FGMRES 达到 100 次迭代上限，作为负控制保留 |
| 852 | 从 850 的第 4 步续算至第 20 步，16 步共 48 次校正，独立阶段收据通过 |
| 853 | 同一冻结系统以现有 nodal Schur 预条件 FGMRES 回放，42 次达到相对门槛 |
| 854 | 由 852 的第 20 步独立收据放行，在相同分区和固定物理步长下接受第 21–80 步；终点 `0.008`，完整独立验收 PASS |

846 的候选可执行文件 SHA-256 为 `2589f97fbfe58ccb4bb32401854fc005f47fb2ce7262e3aa409b354f280819b2`。候选 YAML 的 SHA-256 为 `ea4b3625b427c1f6c47c1721cbf89e68d524b9e34a55758495f3451fe485b728`。[首步独立验收](../research/data/fsi-validation-01/848-independent.json)

## Windows 回归边界

MSVC x64 19.35 的优化构建在基线和候选上均通过超弹性、固体、流体及耦合单元检查。两版完整的 `time_integration` 均在原有 RCR 微小步长用例失败。$h=10^{-6},q=1$ 时流量绝对误差为 $4.64118\times10^{-12}$，容差为 $4\times10^{-12}$。新壁映射断言位于该用例之前，均已执行。[候选与基线对照](../research/data/fsi-validation-01/windows-regression.md)

本机 PETSc 3.25.5 缺少默认请求的 SuperLU_DIST。使用同一小型双域输入重编两版驱动，均通过界面通信，然后在 LU 请求处停止。另以单 rank 显式选择 PETSc 自带 LU，候选的原版双域集成脚本通过，包括两种启动、端点重启、错误签名拒收和实际拒步后的固定步长重放。最初在 `MPI_Alltoall` 处观测到的一次进程退出未能复现。[默认后端对照](../research/data/fsi-validation-01/windows-dual-domain.md) · [单 rank 原生 LU 控制](../research/data/fsi-validation-01/windows-native-lu.md)

## 原件与传输

服务器保存场输出、日志、输入、检查点和逐步清单。当前基线位于 `/home/shuoxing/workspace/EONSim-fsi-val-01-aadcccc8.F3PhGvvX`，候选位于 `/home/shuoxing/workspace/EONSim-fsi-val-01-production.DVN0v9sH`。后者的 `runs/a82ca9d839f7e8a780e71fabab9af6aae99dec7e` 包含运行目录，`handoff` 包含交接材料。原始矩阵流是 PETSc 大端 int32/real64，线性返回按同一物理步内的真实 KSP 校正顺序编号。

作业 845 的三个矩阵合计 728,663,616 字节。服务器持久盘实测约余 20.24 GiB，完整 80 步证据按实测压缩率约需 45 GiB。第二份持久归档位于 `D:/EONSim-validation-data/FSI-VAL-01/<source_sha>/step-NNN-job-JOB/`。归档分别验证压缩件与解压后原生流的 SHA-256。交接记录绑定实际物理步、作业和清单，数值验收另外绑定到对应运行。

归档结束时，80 个物理步的 240 个压缩流合计 39,892,880,306 字节。每个物理步保存三条流，流内按 Newton 校正连续存放三个相应对象。第 20 步正式签发 SHA-256 为 `300d3b129305cbbb779c96e9a346d2b37633f0bce7bc325d49fa2365f9cb6c34`，854 的完整独立签发为 `86903dab1145039a5caf8ea7210f1eac59aaf40f0669ca33a245005263f8802a`。第 61 步首次验证的日志精度误判与使用原始向量的复判分别保存。正式四阶段包保留提交命令、任务数、绑核、输入、作业退出原因和实测构建版本。[原始运行包索引](../research/data/fsi-validation-01/run-receipts/INDEX.md) · [轨迹和逐步清单](../research/data/fsi-validation-01/trajectory/index.json)

执行过程中发现另有通用 FEM 的 PR #109 以 `aadcccc8` 为基线推进。其分支独立保留。本阶段的实际运行源和 GitHub 最终合并预览通过不同 SHA 标识。

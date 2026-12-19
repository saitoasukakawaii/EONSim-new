# FSI-AUTO-01～12 · 2026-12-12

## 941 接续审查与首步功率补采 · 2026-12-12

本轮从 #119 合并提交 ee53e2d6 接续。现场在原检出 03143ae2 用 `python -B -m scripts.workflow resume ../batch` 恢复，核对 REVIEW.md、summary.json、jobs.json、三份 verdict 和事件覆盖的七份文件。先记录 REVIEWING，再由 ASYNC 在 ACCEPTED 前重查暂存输入和全量原件。**941 仅验收 restart 参数生效。** [独立收据](../research/data/fsi-auto-01-12/review-941.json) 由 GPT-6.2 Sol Ultra 根据封存的日志签出。GPT-6.3 Astra Ultra 负责功率读取器和诊断，GPT-6.2 Sol Low 复核站点资源，主会话负责计划、集成和交接。独立收据生成后另取回三组 stderr、PETSc profile、CSV 和检查点指针并核对哈希，每组 32 秩分别映射到 32 个物理核。

| restart | Krylov 次数 | 日志残差与门槛的最大比值 | 单秩峰值 MiB |
|---|---|---:|---:|
| 30 | 42 + 47 + 58 | 0.9822 | 130.55 |
| 60 | 38 + 41 + 54 | 0.9744 | 132.66 |
| 90 | 38 + 41 + 54 | 0.9744 | 132.68 |

逐项复核 9 次记录的真实残差，均满足原门槛。这些是原始日志标量，未从向量重新组装方程。60 和 90 均未达到第 60 次迭代，优先保留 60 作为后续候选。首步 30 到 60 的 PCApply 减少约 93 ms，正交增加约 60 ms，KSPSolve 减少约 21 ms。事件可能嵌套，不能按差值宣称整体加速。未改变默认项。

### 最小新增任务

R865 与 941 未采集首步带符号项，R916 的四向量无法还原原始乘积和规约次序。旧签发覆盖 13、51、64、80，保留这些结论。第一步 A−R 需要同一构建同一分片的两侧操作数。6b85831b 的 [生成器](../../scripts/workflow/examples/fsi_power_capture.py) 固定已登记 940 Release 和 941 的分区树，仅为 RUN 生成任务。使用已复核的累计登记表，后续收据须先并入该表再规划，不能用缺失本批记录的旧登记表重复发起。

```sh
python -B -m scripts.workflow.examples.fsi_power_capture "$ELF" "$MESH" "$RUNTIME" "$BUILD_INVENTORY" "$OUT" \
  --registry "$REGISTRY" --partition debug --partition-inventory-sha256 "$INVENTORY"
if test -f "$OUT/plan.json"; then
  python -B -m scripts.workflow plan "$BATCH" "$OUT/plan.json" --whole-node-memory-mib 49152
fi
```

现场源 6b85831b，核对生产源码清单与库后复用 ELF 6df1409e。三个旧探针均 REUSE。power-r-01 和 power-a-01 均 RUN，独立冷启动、同一套输入、每项 32×1、10 分钟，独占数组并发 1。R865 首步各秩峰值之和约 23.84 GiB，故每项预留 48 GiB。合计最多 10.67 任务核时、42.67 独占核时，输出预算 1536 MiB。每步限制由 `-stop_after 1` 实现，原 YAML 保留 80 步和 dt=1e-4。此处仅记录提交前预算，实际 ID 以服务器 jobs.json 为准。

[独立核验器](../../scripts/workflow/fsi_power_capture.py) 复用 QUAL-01，核对每侧 487962 项、32 秩遍历签名、阶段时刻、带符号乘积、普通或融合累加、补偿和、MPI 总值及历史 CSV。单臂 PASS 仅签发操作数一致性。收到事件后分别核对两臂，再按 QUAL-01 计算跨运行净功率差、固定与混合判据及交换尺度比值。不得用单次净功率替代。完整资格、2–4 步和正式计时均未获放行。

### 针对性回归

f1ee0daf 修复登记后替换可执行文件仍可暂存的问题。初次 Windows 回归在加载 fcntl 时失败，0042cad4 将其限制到调度路径。6b85831b 的 `python -B tests/test_async_planner.py` 在 Windows 和现场 Linux 各通过 28 项。另以旧 A13 的实际时钟只测 check_rank，32 秩遍历签名、双侧局部求和及补偿量吻合。没有把 A13 当成首步通过证据。现场 ASYNC 只启用已验证的文件回调，未启用模型自动唤醒。


## 首次交付记录

**阶段验收为部分通过，生产资格 BLOCKED。** #118 已合入 8d4276c5。在此基线上分批推送后复核。未变更 C++、物理参数、容差、默认求解器或 CI 规则。未做收敛研究。两批数组和构建都已结束，没有待 Agent 等待的求解。

本轮已调度 GPT-6.3 Astra Ultra 做驱动、功率与性能审查及复审，GPT-6.2 Sol Low 做现场部署、构建和收据回收，GPT-6.2 Sol Ultra 独立写原件核验程序并复查历史身份。主会话负责集成和回归。旧会话受配额影响后重新分工，旧收据保留当时实际模型。真实 CLI 自动唤醒未运行。

## 01～02 · 现场与接续

单节点 debug 分区，双路 EPYC 7763、128 核、两个 NUMA 域，内存约 251 GiB。现场曾观察约 121 GiB 可用，941 前 XFS 仅余 6593 MiB，noquota。只验证了同一节点上登录端与作业可见的数据。未确认多节点共享、独立 QOS、用户并发或更长时限，预检时已有 799/801 等待依赖，未操作。站点 Python 3.6 不适用，使用 Python 3.12.7、Open MPI 4.1.8、Release PETSc 3.23.7。已核对运行库身份，未宣称环境与整个依赖锁完全一致。

Slurm 20.02 使用 CR_CPU，RealMemory 仅登记 1 MiB。d5b6ada3 增加显式单节点模式，只在现场复测通过时使用整节点独占、固定节点、`--mem=0`。计划与执行时检查 MemAvailable，无法提供内核级内存硬限制。预算含核验，串行排队，无依赖的任务使用 %1 数组。

| 作业 | 用途及预算上限 | 实测与边界 |
|---|---|---|
| 938_0、938_1 | replay.json 两份历史数据，每项 1×1、256 MiB、5 分钟，共 2 MiB 输出、0.167 任务核时，独占最多 21.33 核时 | PASS 2/2，848 首步和 854 末步历史筛查 |
| 940 | 主线同源 Release 构建，4 线程 | COMPLETED 0:0，60 秒，ELF 6df1409e |
| 941_0～2 | 03143ae2，单步非计时，各 32×1、12 GiB、5 分钟，合计 768 MiB、8 任务核时，独占最多 32 核时 | 参数生效 PASS 3/3，各 3 次 Newton。restart 30/60/90 各 147/133/133 次 Krylov，单秩峰值 136892416/139108352/139120640 B |

938 控制器在第二次独立 SSH 中的 PPID 为 1、SID 与 PID 相同，证实登出后存活。旧版 sacct 拒绝 --array，最初控制器未能收尾。确认身份后终止旧控制器，以 a7f556c6 读取既有终态，保留提交时源码、计划和作业号，未重提。ea691366 加入有限记账错误重试。两批均有 READY_FOR_REVIEW、一次文件事件、重复通知 already claimed 和恢复摘要。941 核对事件清单、三个原始输出、命令、分片摘要和外部回执。峰值取自求解器 32 秩报告，记账中启动器 RSS 不适用。详见[现场收据](../research/data/fsi-auto-01-12/site.json)。

**未完成项**　真实失败数组的终态采集 NOT RUN。历史失败和控制器替身用于验证拒绝路径。站点缺 Codex CLI，本地无可用 CLI 认证，远端 Git 1.8.3.1 缺 worktree，真实只读唤醒和现场受限写入 BLOCKED。文件回调仅验证交付。在原批次对应的源码目录用 `python -B -m scripts.workflow resume ../batch` 读摘要。审查入口与 [ASYNC 约定](ASYNC_01_12.md) 相同。

## 03～04 · 科学验证能力矩阵

[登记表](../research/data/fsi-auto-01-12/registry.json) 记录原件、二进制、相关源码和依赖、输入、MPI、求解参数、协议及适用范围。工作流先核对臂、窗口和配置，再判定 REUSE、REVERIFY、RUN 或 BLOCKED。仅 RUN 产生物理任务。新提交本身不触发重算。b05ff71a 从同一份分片列表计算两种摘要，暂存和工作进程再校验。分区 manifest 仅含计数。四组各自的检查日志未保留逐文件清单，823 的参考清单不能补齐作业身份。[12 项严格历史判定](../research/data/fsi-auto-01-12/decisions.json) 均 BLOCKED。941 的三份参数回执可 REUSE，不应用于物理放行。

| 独立核验范围 | 结果及限制 |
|---|---|
| 原始线性方程 | 868/869/870 各重读 6 份四向量原件，最大门槛比约 0.98217，PASS。第四向量为生产算子动作。历史独立弱式重建另有每臂 18 次，共 54 次锚点 |
| 各场 RMS、几何 Jacobian、质量 | 实现终点重组、几何及体积通量检查。862 首步区间质量缺陷 −3.50717e−11，协议未登记该指标绝对限值。完整门禁 BLOCKED |
| 速度与位移连续、检查点 | 862 首步界面跳量为零。用 823 映射与独立分片读回 32 个 HDF5，288326 个全局自由度、含 ghost 的 347288 个局部值吻合，PASS 限该步 |
| 九场与六场 | 历史九场 4320 次比较零失败。重读 862 首步对 865 最大门槛比 0.003003。对 svFSI 772 的六场仅报告量差 |
| 功率、svFSI 冻结返回 | 见下文。保留失败项。原始数值超限为 FAIL，原件缺失为 BLOCKED |

[外部核验接口与输入规范](../research/data/fsi-auto-01-12/README.md) 及[重读结果](../research/data/fsi-auto-01-12/originals.json)。独立程序读取原始向量、网格、状态和带符号操作数，不调用生产单元核。4f6a8ea4 绑定正式 pipe 核验命令、算例、窗口及原件摘要，提交、报告和恢复均检查回执。诊断 PASS、CSV、退出码或 COMPLETED 不能单独放行。

## 05 · 跨运行净功率差

下表为候选净功率减参考净功率，单位为原记录的 10⁻⁹。固定绝对筛查 1e−7 与混合门槛 1e−7 + 1e−8 × |参考净功率| 均保留。单次净功率为独立指标。

| 轨迹 | 13 | 51 | 64 | 80 | 结论 |
|---|---:|---:|---:|---:|---|
| 原历史迭代减直接 | −128.523 | +119.209 | −166.707 | +104.308 | 两门槛均 FAIL 4 项 |
| 连续 32 秩 A−R | −3.725 | +2.794 | +1.863 | −13.504 | PASS 80/80，最大 2.608e−8 在第 32 步 |
| 单步重放 A−R | −2.794 | +10.245 | +1.863 | −7.451 | PASS 4/4 |

历史超限相对交换功率为 1.72e−14 至 3.96e−14。第 51 步重放同单位分解为反力 +2.407、速度约 4.3e−13、乘积 −0.047、局部求和 +4.937、MPI +2.948，末次相减为零。[逐项分解](../research/data/fsi-auto-01-12/power.json) 只覆盖原件齐全的轨迹。历史失败缺原始操作数及返回向量，无法唯一分离 Newton/KSP、时间层、构形及规约顺序贡献，重复新轨迹不能恢复旧操作数。

## 06～08 · 官方 pipe_3D

以下为同一历史 Release fb227117、32 MPI×1、dt=1e−4 连续 80 步至 0.008 的启动至退出时间，仅用于历史描述。原始线性判据为 ‖Jδ−b‖₂ ≤ max(1e−12, 1e−8‖b‖₂)，各场 RMS ≤ 1e−12 + 1e−8 initial_RMS。其余遵循 [QUAL-01](FSI_QUAL_01_PROTOCOL.md)。

| 组别 | 作业 | 秒 | 单秩峰值 B | 使用边界 |
|---|---:|---:|---:|---|
| R 组装 SuperLU_DIST | 865 | 4326.00 | 1058324480 | 小规模直接参考，先核对内存与时限 |
| A 组装 Physics Block PC + Nodal Schur | 862 | 191.88 | 140754944 | 固定迭代控制组 |
| B 精确无矩阵 + 完整 P | 863 | 285.11 | 152166400 | 隔离算子变化 |
| C 精确无矩阵 + 简化 P | 864 | 264.89 | 136589312 | 观察预条件内存与迭代代价 |

新资格 NOT RUN。生成器对每个 RUN 臂按 1 → 2–4 → 5–20 → 21–80 的检查点和数值依赖放行。首步缺同协议 R 带符号参考项、预登记质量限值，以及按物理步切分 SNES 流并生成 audit-index.json 与弱式输入包的生产端。重捕获和无重捕获的计时仍须分别建立完整数值证据。不得将分段时间相加或混入 940 数据。

## 09～11 · 性能与规模

[历史配对及资源记录](../research/data/fsi-auto-01-12/performance.json) 中 894 为唯一改变预测 0/1 的 80 步 AB、BA、AB。按控制/预测列为 192.63/188.59、194.01/188.77、194.18/189.33 秒。配对比中位 1.0256×，范围 1.0214–1.0278×。每次采纳 78/78，首末步未尝试，首校正真实初残差与 RHS 范数比中位 0.19864。Newton 240 不变，Krylov 与 PCApply 各 13858 → 13249，MPI 规约约 130.5 万 → 125.2 万，rank 0 策略 0.338–0.341 秒，单秩峰值 134.30 → 134.53 MiB。

879 四步 restart 30 → 60 或 90 均 612 → 546 次 Krylov，速度粗层容差试验仍为 612。912 的预分配、PIPEFGMRES 与自适应 PC 均为 612，回收 649，LSC 684，BFBt 578。deflation、PCD 的 B 退出 1，forcing 固定门槛比约 9.266e6，排除。929/930 局部速度逆历史配对次序 AB、AB、BA，Krylov 13858 → 15824，不能作为规定的正式试验。驱动按臂只运行一次，复制网格原件，配对由 ASYNC 串行独占。新 4 步一对、20 步候选、80 步 3 或 5 对交替计时均 NOT RUN。930 两对原件已有 19723880841 B，超过现场余量。未批准默认变更或新加速比。

大规模仅审查既有固定窗口。B416 作业 900 的 32×1 EONSim 20 步 125.73 秒，峰值 160411648 B。按 [QUAL-02](FSI_QUAL_02.md) 重读 752 原始返回，FS1 比值 0.999579 PASS，FS4 比值 1.141431 FAIL，原生失败保留。C409 作业 889 的 64×1 组装 20 步 1477.49 秒，峰值 427590000 B，890/891 为 1623.93/1496.47 秒。原生 920/921 保护超时 124:0，未得到 RCR 对照。无新合格候选，不提交大规模任务。

规划估算限单节点、单任务、物理核绑定，NUMA 先验证单插槽放置。沿用 dt=0.03125 的固定窗口。若候选通过，B416 每臂 32×1、12 GiB、10 分钟、4 GiB 输出、5.33 任务核时。C409 每臂 64×1、48 GiB、60 分钟、16 GiB 输出、64 任务核时。以上仅供预检，必须重测可用容量、核验开销和实际输出，确认后先 B 再 C。

## 12 · 恢复与复核

在已核实的 Linux 源码根目录使用新输出路径。下例沿用本次 32 秩清单。对相同 940 证据应得到三项 REUSE 且不生成 plan.json。只有真实新增工作且预算通过时才进入 [ASYNC 提交流程](ASYNC_01_12.md)。

```sh
python -B -m scripts.workflow.examples.fsi_restart_probe "$ELF" "$MESH" \
  docs/research/data/fsi-auto-01-12/registry.json "$RUNTIME" "$BUILD_INVENTORY" "$OUT" \
  --partition debug --partition-inventory-sha256 6a5dca4c040ea67c0c814ef47cd6f531db0dd5e129cd0ee23f1c964e49b003c5
if test -f "$OUT/plan.json"; then
  python -B -m scripts.workflow plan "$BATCH" "$OUT/plan.json" --whole-node-memory-mib 16384
fi
```

现场 941 使用上述规划参数和当时登记表。复用时 RUNTIME、BUILD_INVENTORY 保持原文件名 release-runtime.txt、main-source-blobs.txt。正式资格和预测使用 `python -B -m scripts.workflow.examples.fsi_auto --help`，按独立签署的原件规范准备每个窗口，禁止用探针替代。

- b05ff71a 的 `python -B tests/test_async_planner.py` 24 项通过，含换片与旧探针复用。独立核验 `python -B tests/test_async_fsi_external.py` 22 项通过。驱动目录 `python -B -m unittest -v test_run_pipe_screen.py` 25 项通过。
- 现场 a7f556c6 的 Linux 工作流测试 46 项中 45 项通过，test_directory_and_opt_in_review 受旧 Git 限制失败。Windows 原生封存受 POSIX 文件标志及文件占用限制。没有将替身验证等同现场结果。
- 运行 `replay_qual_originals.py` 的 registry、replay、power、fields 子命令及 `replay_reduced.py`，私有原件未提交。下一步先补证据生产端、核实存储和 CLI 条件，再按登记表裁决。未改动历史失败或收敛范围。

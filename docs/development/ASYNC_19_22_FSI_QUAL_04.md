# ASYNC-19～22 与 FSI-QUAL-04 · 2026-12-12

基线 a55d1b13。原始 [946 交接](ASYNC_18_946.md) 继续有效。开发和离线测试可独立进行，现场双轮验收 0/2，正式 pipe_3D 的 R、A、B、C 均 BLOCKED。无新增 Slurm 求解，不改默认算法和收敛阈值。

## 原线程与调度

- ASYNC-19 在 [本地适配器](../../scripts/workflow/codex_session.py) 仅保留 RPC 方法、整数错误码和固定类别。禁止记录 RPC 原文、账户、任意 data 或 prompt。历史 946 只有 rpc_rejected_thread_resume，未保存拒绝详情。不能从后来一次读数推断根因。
- ASYNC-20 在开发机从检出根执行 `python -B -m scripts.workflow.session_controller diagnose "$TICKET"`。只读查询固定账本以及账户和线程元数据。INSPECTED 只表明完成检查，实际结论见 observed、locked、expired、remaining。现场 0.153.4，原账户匹配。桌面当前轮 inProgress 时独立 stdio 对同一轮返回 notLoaded、interrupted，保护返回 BUSY。未尝试抢占桌面或调用 turn/start。
- ASYNC-21 明确在写入 turn/start 之前遭拒的新派发记录为 NOT_SENT。占用原预算和事件，不重发。同线程后续不同父轮仍受预算约束。发送存在不确定性时保留 UNKNOWN 和互斥。原账本上限 2，占位 1，当前可派发 0，不能靠重建账本完成双轮。旧事件只允许核账，禁止倒推 NOT_SENT。
- ASYNC-22 真实双轮 BLOCKED。验收还需完整的发送确认、两对父子轮、唯一事件、真实研发行为、空闲区间和独立回执。没有自动唤醒或后台等待。任何新试验先解决既有锁和授权容量，不能把新会话算成原会话。
- 首次 Slurm 作业名冲突时先保存观察值与预期值，在整份记账快照通过身份校验前不提交或放行。watch 沿用连续三次错误上限。旧版 Git 在显式选择旧只读 hook 时使用无硬链接本地副本并校验提交，写模式仍要求独立 worktree。该 hook 不接管原线程失败。

## 证据采集与独立检查

| 环节 | 当前能力 | 边界 |
| --- | --- | --- |
| 生产端 | d1b9385a 增加 `-fsi_weak_form_step`，0 关闭，-1 全步，正数选步。配合 `-linear_evidence_prefix` 保存每秩、步和尝试的 nodes、cells、faces、meta | 共形双域、svFSI generalized-alpha、nHK/M94、regular Tet、压力驱动。采集与性能计时分离 |
| 转包 | [转换器](../../scripts/workflow/fsi_weak_bundle.py) 读所有秩的前驱状态、五组历史、自由行和界面别名，重构弱式 NPZ | 仅固定步、首次尝试。材料、时间系数与载荷须匹配锁定设置。积分规则仍由既有独立弱式规定 |
| 接受步 | [索引](../../scripts/workflow/fsi_capture_index.py) 在归档前按接受步拆分 PETSc state/residual/update，与四向量、功率、原生场入口、检查点代和哈希关联 | 失败保留原件。封存清单包含原生场子分片。索引不是科学 PASS |
| 核验 | [审计器](../../scripts/workflow/fsi_pipe_audit.py) 从 CSV 重建并逐数组比对，核对有符号校正、阻尼步长、终点分场 RMS、物理场及历史 ghost。核实实际前驱清单、结果、判定及对应代 | Matrix-Free 必须走独立弱式，生产动作只作诊断。未在真实 32 秩窗口签发通过 |
| 守恒 | 在阶段构形分别积分三个边界的外向通量和 Tet4 体散度。分列端点通量、网格扫掠、体积增量、区间缺陷和漂移 | [登记表](../../scripts/workflow/fsi_limits.py) 暂无批准条目。正式规划及启动前阻断。不得以候选结果、单点历史缺陷或任意正数填入门槛 |

复用 944 的首步功率，保留 13、51、64、80 步历史筛查失败。862–865 及 868–870 仅按已有覆盖复核。不得因本次提交重算。当前未放行 1、2–4、5–20、21–80 的任何阶段。后续先审定质量判据，再核对原件空间与分片身份，最后只对登记为 RUN 的证据缺口计算。PERF 推迟。

## 运行收据

- 75ae599b Windows，逐个执行 `python -B tests/test_<name>.py`，async_planner 28、async_fsi_external 23、fsi_weak_bundle 7、async_codex_session 36、async_session_controller 13。另跑 `python -B tests/test_async_evidence.py Evidence.test_validation` 1 项，共 108 项通过。Windows 原归档套件涉及 POSIX 文件标志与创建链接权限，未在 Windows 全部通过。
- 75ae599b Linux，按同样命令执行 fsi_weak_bundle 7、async_evidence 8、async_review 12、async_controller 16 共 43 项通过。初次 Windows 归档带 CRLF，改用 LF 后暴露 Git 1.8.3.1 缺失 worktree，41a85379 修复并回归。调度与模型使用测试替身。
- d1b9385a Linux，PETSc 3.23.7、Open MPI 4.1.8、GCC 11.5、Release，执行 `cmake --build build --target src/physics/fsi.cpp.o src/physics/fsi/assembly_workspace.cpp.o --parallel 2` 成功。现场验证限对象编译。新增两秩小网格端到端回归在 `domains_alpha_verification`，以该测试实际执行为准。为遵循已有增量选测映射，fsi_weak_bundle 测试现名 test_async_fsi_weak_bundle.py。两秩生产端检查使用标准库读取所有秩和四向量，NumPy 转包另做独立测试。
- 主会话 GPT-6.3 Astra High。GPT-6.3 Astra Ultra 完成采集与转包实现，GPT-6.2 Sol Low 完成构建与历史收据预检，GPT-6.2 Sol Ultra 独立复核守恒反例、946 和代码。主会话执行上传、实际服务器编译和回归、修复审查发现。技术草稿见[区间与阶段](../../website/drafts/ale-interval-stage-audit.md)。

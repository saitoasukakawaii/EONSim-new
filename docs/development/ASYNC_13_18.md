# ASYNC-13～18 · 绑定原会话的事件接续

2026-12-12，从 #120 合入的 2e0bb5ed 开发。13～17 已实现，18 的真实两轮验收待证。部署前请先看 [原 ASYNC 协议](ASYNC_01_12.md)。本功能与原 codex_hook.py 独立，切勿对同一事件同时启用两个模型入口。

## 开发主机与计算主机

- 计算端照常生成 plan.yaml、resource_plan.json、jobs.json、source.json、summary.json、performance.csv 和 REVIEW.md。新计划包含绝对批次路径，防止同一规格在不同批次得到相同摘要。提交后保留原 Git 检出与计算原件。控制器只拉取小型凭据。检查点、场量和日志原件的独立再核验仍在受控环境进行。
- Windows 本地 [会话控制器](../../scripts/workflow/session_controller.py) 从原 Codex 环境读取 CODEX_THREAD_ID、CODEX_SESSION_ID，也接受显式 UUID。冲突、别名、空值均阻断。用原客户端的当前 turn ID 和实际模型、档位、cwd 登记，不能把机器默认档位当成实际档位。Git 分支、清洁工作树、开发和计算提交分别绑定。登记前核实目标计划摘要与任务 ID，保留可信本地票据，禁止从远端采用提示或账户配置。
- [接收器](../../scripts/workflow/session_event.py) 在本地目录或已登记 known_hosts 的 SFTP 上读取 READY_FOR_REVIEW。旧计划还须钉住 Slurm ID。逐项核对标记、事件、报告摘要、任务终态、父任务、资源和 worker 收据。重试以前的任务 ID 保留在日志中。校验后原子发布，单文件限制 16 MiB，合计 64 MiB。SFTP 依赖本地 Paramiko，优先使用现有密钥或 SSH agent，必要时仅向控制器进程注入 EONSIM_SFTP_PASSWORD。程序在任何 Codex 调用前取出该变量。不要把口令写入票据、脚本、Git 或命令行。
- [适配器](../../scripts/workflow/codex_session.py) 使用本机 app-server。仅在客户端支持且已有 daemon 时选择 proxy。独立 stdio 与桌面可能看到不同活动状态。只接受指定父轮明确 completed，恢复后再核对线程、模型、档位、权限和空闲状态。全程不创建替代线程，不按最近会话选择。控制器不批准权限请求，不自动放宽沙箱或数值判据。

## 登记、交付和恢复

从经核实的开发检出执行下列命令，示例变量均来自本地可信登记。票据文件必须在源码树外且尚不存在。批次结束前不必等待，事件监听由普通 Python 进程承担。

```sh
python -B -m scripts.workflow.session_controller bind "$TICKET" \
  --thread "$THREAD_UUID" --parent-turn "$ORIGINAL_TURN" --cwd "$ORIGINAL_CWD" \
  --model "$ACTUAL_MODEL" --effort "$ACTUAL_EFFORT" --transport stdio \
  --host "$HOST" --port "$PORT" --user "$USER_NAME" --batch "$REMOTE_BATCH" \
  --source "$BATCH_SOURCE" --plan "$PLAN_SHA256" --job "$SLURM_ID" \
  --goal "$GOAL" --remaining "$REMAINING" --hours 4 --budget 2
python -B -m scripts.workflow.session_controller consume "$TICKET"
python -B -m scripts.workflow.session_controller consume "$TICKET" --watch --live
python -B -m scripts.workflow.session_controller consume "$TICKET" --reconcile
```

省略 host 时从本地 spool 读取。第一条 consume 只验真并生成 .handoff.md，第二条属于显式授权的现场模式，第三条只对账，不能发起新轮。客户端使用桌面协议的 account/read、thread/read、thread/resume、turn/start 及事件通知。可用 --account-sha256 绑定账户邮箱规范化后摘要。默认采用只读、无网络、用户审批的上限。工作区模式仅用 --permissions 传入可信原权限快照，包含 approvalPolicy、approvalsReviewer、sandbox、runtimeWorkspaceRoots、activePermissionProfile。控制器不请求新增写权限或更改审核策略。allowNarrowerWorkspace 只允许内置工作区缩减可写范围，禁止扩大根目录或打开网络。新进程看不到原授权边界或返回权限不一致时停止。

Linux 侧可以使用原 ASYNC 文件钩子存档，开发端无需暴露监听端口。启动 Windows 常驻进程应由原用户运行，保留一致的 Python、Git、CLI、账户和工作目录。网络故障最多连续四次尝试。控制器重启可重新消费原票据。保留用户目录 .eonsim/async/delivery.sqlite、票据、事件缓存和旁边的 .events.jsonl、.receipt.json，不能清空后重发。计费边界为控制器发起的 turn/start 次数，首次设置的每线程总额不可由后续票据提高。默认 2 次，票据有效期默认 24 小时。该预算不限制单个 turn 内服务端内部推理、工具调用次数或实际费用。

独立 stdio 在新轮执行期间保持打开。记录 STARTED 需要目标线程、目标 turn、唯一用户标记及协议回执。COMPLETED 仅表示该轮正常结束。认证失败或入口缺失时先使用本地 .handoff.md 恢复到受控的新会话，重新核实任务和权限。该降级不计入原线程成功数。收到回复前断线保留 UNKNOWN 或 DISPATCHING，先 reconcile，只读对账，不盲目重发。独立进程无法给桌面输入加全局锁，避免并发人工发言。明确失败或中断的 turn 不计为成功。

## 实际证据

Windows CLI 0.153.4，原用户 ChatGPT 认证可用。当前版本 queue 的帮助未列出 resume 开关，daemon 生命周期提示仅 Unix，proxy 连接未成功。选择本机 stdio。实际主会话 GPT-6.3 Astra High。此前 GPT-6.2 Astra Ultra 起草适配器，用户调整分工后 GPT-6.3 Astra Ultra 完成架构复核和权限保护。GPT-6.2 Sol Low 负责现场原件回收，GPT-6.2 Sol Ultra 负责独立核验。协调会话负责集成、部署与测试。

- Windows 初次跨平台测试发现原子发布未关闭临时文件，4078fe88 修复 WinError 32。测试适配器替身遗漏并发通知字段，8c1d68e6 同步修正。583df16a 的 `python -B tests/test_async_codex_session.py` 34 项与 `python -B tests/test_async_session_controller.py` 11 项通过。27719f86 的 `python -B tests/test_async_planner.py` 28 项通过。模拟两次 turn、同一父轮互斥、错误 ID、并发丢包、进程重启、预算耗尽均属于离线验证。
- Linux 27719f86 上适配器 34 项、消费端 10 项和 `python -B tests/test_async_review.py` 12 项通过。Windows 实际 stdio 在桌面活跃时报告 notLoaded、末轮 interrupted，适配器正确返回 BUSY，没有提交消息。
- 944 原服务器与 Windows 两份回执通过 [独立验真](../research/data/fsi-auto-01-12/audit_async_event.py)。SFTP 收到事件 d51ecea8，未调用模型。用 [独立功率程序](../research/data/fsi-auto-01-12/audit_944_power.py) 核对 worker、原生与数组 ID、CSV 和已签发的 32 秩操作数收据。[首步 A−R 为 +1.1641532182693481e−10](../research/data/fsi-auto-01-12/verified-944.json)，固定和混合门槛通过，交换尺度比 4.213853078075259e−16。范围仅首步功率，不解除完整物理资格阻断。
- 现场第一轮采用 replay.json 中 848 已归档首步，单核拷贝与筛查，1 MiB 输出、256 MiB 内存、最多 5 分钟。按单节点独占模式保守计 0.0833 任务核时、10.67 独占核时。没有启动物理求解。后续一轮必须以实际恢复后的代码工作和新提交为前提，不能把两条历史记录或两次模拟启动记成两个原会话研发循环。

真正验收须保存两轮各自的父轮完成、新事件及时间戳、同 UUID 下唯一新 turn、独立核验、代码提交与受影响测试、后续任务及模型空闲区间。当前无双轮成功结论。

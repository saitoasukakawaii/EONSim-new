# ASYNC-01～12 · 在 Slurm 上分批运行与交接

启动服务器算例时遵循 [Slurm 算例启动与排队规则](SLURM_CASE_START.md)。独立算例在预算内可批量提交，资源暂时不足时由 Slurm 排队。

适用于单个 Slurm 集群、共享文件系统和已经构建的 Linux Release 工作树。入口为 [scripts/workflow](../../scripts/workflow)。提交进程安排首批作业后返回，普通 Python 控制进程随队列进度推进。可以在看到作业 ID 后结束当前 Agent 任务。等待期间这些脚本不调用模型。没有设置回调时，整批结束只产生本地文件。

## 先在服务器上试跑历史数据

要求 Python 3.10 或更新版本、Git、可用的 sinfo、sbatch、sacct（含数组和作业步记账），以及支持 flock、同文件系统原子改名、硬链接的共享目录。提交端和计算端以相同绝对路径访问干净的 Git 工作树、Python、求解器和批次目录。每批次独占一个新目录。保留专用工作树，其他代码开发使用另一份 worktree。计划和回调与手写作业脚本有相同执行权限，只运行已审查的本地内容。

在仓库根目录执行。示例使用 debug 分区，其他站点请在实验文件中替换分区名。先用两个历史时间点验证站点接入，不重新运行求解器。

```bash
BATCH="$HOME/eonsim-runs/replay-$(date +%Y%m%d-%H%M%S)"
python -m scripts.workflow plan "$BATCH" scripts/workflow/examples/replay.json
cat "$BATCH/resource_plan.json"
python -m scripts.workflow submit "$BATCH"
python -m scripts.workflow status "$BATCH"
```

确认 jobs.json 有实际作业号后即可停止 Agent。控制进程每 60 秒检查一次记账，可用 `submit --interval 120` 调整。**离线仅规划**时在 plan 后加 `--inventory scripts/workflow/examples/inventory.json`。样例容量为模拟值，实际提交前用真实探测重新生成批次。

若站点禁止登录节点后台程序或会在登出时清理进程，可由站点允许的服务管理器在提交主机前台执行 `python -m scripts.workflow watch "$BATCH"`，或定时执行 `python -m scripts.workflow tick "$BATCH"`。两者均可从已规划批次开始，也可接管中断的控制进程。一次只运行一个控制进程。定时方式终态后可停用，重复执行不会重复提交。必须保留相同的模块环境、工作树、用户和回调参数。后台模式日志在 controller.log。检查状态不需要常驻 Agent。

## 任务定义与资源分配

| 编号 | 入口 | 行为 |
| --- | --- | --- |
| 01 | [planner.py](../../scripts/workflow/planner.py) | JSON 或安全解析的 YAML，显式依赖，拒绝环、重复键、未知字段与缺失核验器 |
| 02～03 | [resources.py](../../scripts/workflow/resources.py) | 探测可调度节点容量、时间上限和磁盘，利用通过的历史记录选择 MPI 数，估计内存和时限 |
| 04～05 | [submit.py](../../scripts/workflow/submit.py)、[scheduler.py](../../scripts/workflow/scheduler.py) | 同规格任务组成数组，限制并发，数值核验通过才放行依赖 |
| 06 | [recovery.py](../../scripts/workflow/recovery.py) | 从已通过的前一段恢复，限制基础设施重试次数 |
| 07～08 | [worker.py](../../scripts/workflow/worker.py)、[archive.py](../../scripts/workflow/archive.py)、[verify.py](../../scripts/workflow/verify.py) | 记录实际命令、输入与输出，原地封存、验算和复核 |
| 09～10 | [performance.py](../../scripts/workflow/performance.py)、[report.py](../../scripts/workflow/report.py) | 同节点配对、失败原因、资源历史和简短审查报告 |
| 11～12 | [resume.py](../../scripts/workflow/resume.py)、[notify.py](../../scripts/workflow/notify.py)、[codex_hook.py](../../scripts/workflow/codex_hook.py) | 恢复上下文、签发结论、可选完成通知和新 Agent 任务 |

[回放样例](../../scripts/workflow/examples/replay.json) 是无需额外包的 JSON，常规 YAML 另需 PyYAML。下面演示配置字段，实际运行需要提供对应程序与输入。

```yaml
version: 1
partition: debug
max_parallel: 2
defaults: {nodes: 1, ranks: auto, threads: 1, mem_mb: 4096, minutes: 60}
cases:
  - id: seed
    inputs: [experiment/run.py, experiment/case.yaml]
    command: ["{python}", "{inputs}/run.py", "{inputs}/case.yaml", "{ranks}", "{work}"]
    checkpoint: accepted.dat
    disk_mb: 4096
    retries: 1
    verify: {kind: csv, path: history.csv, rows: 1, max_abs: {residual: 1.0e-8}}
  - id: next
    needs: [seed]
    restart_from: seed
    resources: {minutes: 120}
    inputs: [experiment/run.py, experiment/case.yaml]
    command: ["{python}", "{inputs}/run.py", "{inputs}/case.yaml", "{ranks}", "{work}", "{checkpoint}"]
    verify: {kind: csv, path: history.csv, rows: 3, max_abs: {residual: 1.0e-8}}
```

- `command` 是参数数组，不执行 shell 展开。按站点显式使用 mpirun 或 srun 和绑核参数。可替换 `{root}`、`{python}`、`{work}`、`{inputs}`、`{binary}`、`{ranks}`、`{threads}`、`{checkpoint}`。求解进程当前目录是本次尝试的 raw。所有输出写到该目录。Slurm 分配与命令实际启动的 MPI 进程数还应在求解日志中交叉核对。
- 输入、可执行文件路径相对仓库根目录或使用绝对路径。输入可含分区目录，顶层名称不得冲突。输入按文件名复制到批次内，相同输入列表只复制一次。二进制文件记录路径和 SHA-256。外部脚本、网格、分区、配置应放进 inputs。已跟踪的仓库脚本可由固定提交引用。环境、编译选项和运行库清单可作为附加输入保存。不要把口令、令牌、密钥写进命令、输入或公开仓库。
- `max_parallel` 默认 1。按最大普通作业对节点、CPU 和内存的需求向下限制并发。每个同规格数组最多 256 个元素，使用 % 限流。计算时保守计入所有未结束数组元素。实际可运行时刻由 Slurm 决定。配对任务独占节点，与本批其他任务错开。
- `plan --history 旧批次/summary.json` 可用同 ID、节点数、线程数的通过样本估计资源，也可传入历史列表。只应提供同环境、同物理规模的记录。自动方案取可容纳的历史配置中求解耗时中位数最低的 MPI 数。每节点内存按任务峰值 MaxRSS × 每节点最大 rank 数 × 1.25 向上取整，时限按最长分配或求解时间 × 1.5 向上取整至分钟。无样本默认每节点一 rank，无 RSS 默认每 rank 2048 MiB，无时长默认 60 分钟，均受分区容量限制。显式值优先。首次大算例建议显式指定，避免默认值过小。磁盘按每次尝试的 disk_mb 乘最大尝试次数求和，默认每次 1024 MiB。实际文件系统空闲量不代表用户配额，另行预留余量。
- 需要时间对照时，每个算例声明 `binary`，在 command 中使用 `{binary}`，并加 `pair: {group: pc, index: 1, arm: A, signature: pipe-window-v1}`。同组必须有 1、3 或 5 对，从索引 1 开始，自动串行 AB、BA 交替。signature 由实验设计者确认网格、窗口、物理量、容差和绑定相容。固定首臂节点，检查二进制摘要、资源和主机。仅统计求解进程启动至返回的墙钟时间，不计排队、核验或哈希。单对只筛选，多对报告 A/B 耗时比的中位数与范围。重试、失配、缺臂或失败排除整组。选项是否实际生效仍需专项核验。

## 官方 pipe_3D 的分段计算

[生成器](../../scripts/workflow/examples/pipe.py) 读取已有的 [FSI-VAL-01 配置](../../cases/fsi/official_pipe3d_validation_01.yaml)，使用已审核的 lumen.msh、wall.msh 和对应 rank 数的 part32 目录。需要 Release EONSim、Open MPI 和 SuperLU_DIST。生成器只输出计划。已有结果能回答问题时直接复用，只有新代码或实验确实需要重算时才提交。下面的资源和筛选阈值由使用者根据站点与试验协议提供。

```bash
python scripts/workflow/examples/pipe.py "$PIPE_INPUT" --partition "$PARTITION" \
  --ranks 32 --mem-mb "$MEM_MB" --minutes "$MINUTES" --disk-mb "$STAGE_DISK_MB" \
  --max-residual "$MAX_RESIDUAL" --max-power "$MAX_POWER" > "$PLAN"
python -m scripts.workflow plan "$BATCH" "$PLAN"
```

四段覆盖 1、2～4、5～20、21～80 步。每段的停止步为绝对步号。通过后，下一段读取上一段已发布的 v3 generation，检查 current、manifest、rank 文件、时钟与原件哈希。底层求解器负责 HDF5 内容、物理签名、分区兼容性和历史变量。单文件 checkpoint 仅适用于有独立内容核验的自定义驱动。请将读取的旧检查点和本段写出的新检查点分开。

### 核验与恢复

1. Slurm 父作业或数组元素必须 COMPLETED 且退出为 0:0。每次计算单独保存 cases/ID/尝试号/raw，内含 launch.json、run.exit、solver.stdout、solver.stderr、算例输出。正常返回后在旁边生成 manifest.json。核验后重新计算原件摘要，结果存入 result.json。异常中断可能只留下部分原件。
2. csv 检查数值列、行数、有限性和指定列的绝对上限。fsi 核对时间步、时钟、流体与固体 stage/endpoint 的最小 Jacobian、残差，以及两个功率分量之差与记录值。可选 max_mass 需要流量和移动壁面通量列。此筛选不能签发独立弱式、全部场或 svFSI 一致性结论。
3. 专项验收可用 `verify: {kind: external, command: ["{python}", "{inputs}/audit.py", "{work}", "{verdict}"], timeout_s: 600}`。独立程序从原件重建量，不调用生产单元核。将 verdict 写到新建的 audit-* 目录，JSON 如 `{"status":"PASS","reason":"matched","metrics":{"error":1e-12}}`，PASS、FAIL、BLOCKED 的退出码依次为 0、1、2。缺件、超时、矛盾或非有限值不能通过。外部验证程序与求解共用分配时限。资格标准见 [FSI-QUAL-01](FSI_QUAL_01_PROTOCOL.md)。
4. 仅 NODE_FAIL、BOOT_FAIL、PREEMPTED 且无终态收据时按 retries 重试，默认 0，至多 3 次。重做失败段，首段从初态开始，后续段重用已验收前驱。超时、内存不足、取消和数值失败保留现场，后继 BLOCKED，其他分支继续。挂起或记账延迟时等待可靠终态，必要时查看站点记账服务和控制日志。
5. jobs.json 在 sbatch 前写入唯一令牌。若接收成功与否不明，控制进程停止发新作业。按 token 在 squeue 和 sacct 核对，找到对应作业后执行 `python -m scripts.workflow reconcile "$BATCH" "$TOKEN" "$JOB_ID"`，数组填父号。确认没有仍在执行的作业且要放弃本次提交时，最后一项填 `abandon`，使相关任务 BLOCKED。再从 watch 或 tick 恢复，切勿直接重提整批。

## 结束后的 Agent 交接

全部终态后先写 summary.json、performance.csv、REVIEW.md 和 event.json，最后原子发布 READY_FOR_REVIEW。失败和缺件也需要审查。只看到 READY 不能判定算例通过。

```bash
python -m scripts.workflow resume "$BATCH"
python -m scripts.workflow decide "$BATCH" REVIEWING --note "开始复核源版本、窗口与原始收据"
```

复核后用同一 decide 命令写入 ACCEPTED 或 REVISE 及依据。只有整批通过且重新核对输入与原件哈希成功才能 ACCEPTED。保留旧批次，修改代码后按实际影响范围另建任务。

需要自动通知时，将受信任的绝对可执行路径作为 `submit --hook` 参数。回调只接收 event.json 路径，应在 60 秒内交接后退出。通知使用独占 claim，同一批次至多调用一次。崩溃、超时或非零退出需对账，检查 notification.claim、notification.json 和实际消费者，避免模型重复启动。完成后也可用 `notify "$BATCH" --hook "$HOOK"` 投递未认领的事件。

可选 [Codex CLI 消费者](../../scripts/workflow/codex_hook.py) 要求提交主机配置好 CLI、认证与模型访问。仅在允许将算例上下文交给该服务时启用。把回调参数加入原提交命令，例如

```bash
python -m scripts.workflow submit "$BATCH" --hook "$PWD/scripts/workflow/codex_hook.py"
```

回调在固定提交创建独立 detached worktree，默认只读。显式设置 `EONSIM_REVIEW_MODE=workspace-write` 才允许在该工作树内针对可复现缺陷修补和选测。它创建新的非交互任务，原 ChatGPT 对话不会自动恢复。查看 agent-request 中的 log、response.md、outcome.json 和 worktree。通知已投递只表示任务已交接，仍要核实 Agent 退出结果及补丁。脚本没有自动推送、合并、重算和验收步骤。使用后按站点规则保留补丁、归档和回收工作树。

参考 [Slurm sbatch](https://slurm.schedmd.com/sbatch.html)、[数组](https://slurm.schedmd.com/job_array.html)、[sacct](https://slurm.schedmd.com/sacct.html)、[作业状态](https://slurm.schedmd.com/job_state_codes.html) 和 [Codex 非交互执行](https://developers.openai.com/codex/noninteractive/)。

## 验证记录 · 2026-12-11

[PR #118](https://github.com/saitoasukakawaii/EONSim-new/pull/118) 从 f56e065 接续，先推送工作进程 00ce5f0、规划和证据 5de3b4f、调度 5a1bcde、CLI fc17679。第一次审查后上传 bb5f5d4，端到端测试 e746c68，分配与挂起修正 a774e30。相同文件树的本地提交与远端提交使用不同提交者时间，源码定位以远端为准。

| 命令或证据 | 实际结果 |
| --- | --- |
| `python -B tests/test_async_planner.py -v` | 10 项通过，预算、DAG、配对、跨段连续性 |
| `python -B tests/test_async_evidence.py -v` | 8 项通过，篡改、真实终点时钟、CSV 与外部核验 |
| `python -B tests/test_async_review.py -v` | 12 项通过，配对、交接、通知去重和签发 |
| `python -B tests/test_async_controller.py -v` | 12 项通过。临时 Git 仓库，真实子进程运行脚本，使用 Slurm 和 Codex 命令替身 |
| [GitHub 选测](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/48785621467/job/149985088559) | 上述 42 项与选测、证据基础设施的 48 项，共 90 项 Python 通过 |
| [GitHub Release](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/48785621467/job/149985388781) | a774e30 对应合并预览 537b95a，PETSc 3.23.7，选测规则改动触发 poisson_verification，1 项通过，0 失败或跳过 |

历史重放只读取 [FSI-VAL-01 的已存 CSV](../research/data/fsi-validation-01/trajectory/steps)。依次检查 80 个独立时间点，dt 为 0.0001，残差上限 1e-8，功率差绝对上限 1e-7。最小 J 为 0.9549021364375009，最大功率差绝对值 2.9802322387695312e-8，最大残差 7.708556989818621e-10。复现命令如下。

```bash
python -B - <<'PY'
import csv
from pathlib import Path
from scripts.workflow.verify import _fsi_row
root = Path("docs/research/data/fsi-validation-01/trajectory/steps")
spec = dict(first_step=1, last_step=80, dt=1e-4, start_time=0,
            max_residual=1e-8, max_power=1e-7)
metrics = {}
for index in range(1, 81):
    path, = root.glob(f"step-{index:03d}-job-*/*.csv")
    with path.open() as stream:
        row, = csv.DictReader(stream)
    _fsi_row(spec, {k: float(v) for k, v in row.items()}, index, metrics)
print(metrics)
PY
```

本次未运行真实 Slurm、跨节点求解、站点性能测试或实际 Codex 唤醒。未变动生产求解器与验收阈值。历史指标不能证明新集群的吞吐、额度节省比例或完整科学验收。

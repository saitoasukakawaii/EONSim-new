# PERSIST-01～18 · 本地持久研发监督器

启动服务器算例时遵循 [Slurm 算例启动与排队规则](SLURM_CASE_START.md)。独立算例在预算内可批量提交，资源暂时不足时由 Slurm 排队。

基线：cbdd32046c981a09a801713e79260285b0aa580a（PR #125）。本阶段不更改 C++ 数值模型、收敛阈值、已有 FSI 资格限制或既有 ASYNC 账本。946 UNKNOWN 保留；不把新任务、新会话或替身测试写成原线程双轮通过。

## 状态与边界

新的执行入口为本地 Linux/WSL 的 scripts.workflow.persist 和计算端 scripts.workflow.persist_server。SQLite 是任务事实来源；每一模型轮独立且可替换。旧 ASYNC 仍可单独使用，但同一计算批次只允许一个 ASYNC/PERSIST 控制器，不同时开启原 thread/resume、codex_hook 或模型事件消费者。

| 任务 | 本次交付 |
|---|---|
| PERSIST-01～03 | 严格任务字段、不可变任务规格、SQLite WAL/FULL 事务、DAG、事件与租约式操作意图 |
| PERSIST-04～06 | WSL 常驻控制、独立 codex exec、结构化结果、跨轮恢复、模型调用次数预算 |
| PERSIST-07～08 | 本地 worktree、显式修改路径、保护计划和核验脚本、只在本地 commit/push；Git tree 与 tar 逐文件核对、SSH 传送封存快照，服务器不使用 Git |
| PERSIST-09～12 | 服务端请求 spool、构建与 ASYNC tick、Slurm 依赖/核验复用、原件归档、只输出有界类型化审查收据 |
| PERSIST-13～15 | 固定错误类别、失败后新模型轮与有限修复、同 token 对账、正向 Slurm 身份核验、Draft PR 修复门禁 |
| PERSIST-16～17 | 任务旁路、活动批次上限、每次先占用预算、Slurm 预留核时和尝试磁盘上限 |
| PERSIST-18 | 新的定向集成测试使用真实临时 Git 和文件归档，Slurm/模型使用替身；真实 Windows/WSL、SSH、站点 Slurm 和两轮真实模型运行尚未执行 |

当前实现为首个受控纵向闭环，而非无人值守生产资格。仅支持一台 WSL/Linux 开发机、一套 SSH 认证、一套固定站点配置、串行模型调用；服务器可按配置交错多个批次。普通网络异常有限退避；未知 sbatch 回复必须通过正向唯一作业名和既有 ASYNC sacct 校验，不自动放弃或盲目重发。对于无权处理的资源、审批或证据缺口保留历史，其他 DAG 分支继续。没有修改旧 946 互斥或恢复预算。

## 本地安装

要求 Python >= 3.10、Git、gh CLI（仅 pr=true 的任务需要）、经授权的 Codex CLI 及 SSH 密钥/known_hosts。使用原用户 WSL 环境；禁止在服务器安装 GitHub 写入凭据或模型凭据。状态目录应位于本地 Linux 文件系统，不在源码树内，不用网络文件系统保存 SQLite WAL。配置由用户批准；整个配置摘要固定进账本，运行中不可静默换站点、模型或扩预算。先阅读当前 CLI help 并确认已授权模型和推理档位；程序只记录请求的值，不能以请求字段证明服务端实际路由。

本地可信检出包含本模块后：

```bash
python -B -m scripts.workflow.persist --config "$HOME/.eonsim/persist.json" deploy-source
python -B -m scripts.workflow.persist --config "$HOME/.eonsim/persist.json" add tasks.json
python -B -m scripts.workflow.persist --config "$HOME/.eonsim/persist.json" status
python -B -m scripts.workflow.persist --config "$HOME/.eonsim/persist.json" daemon
```

deploy-source 只部署锁定 service_commit 的源码快照，不启动计算或调用模型。先在服务器按下面说明建立常驻服务。tick 只领取一个到期动作；daemon 不断读取账本。pause 停止新变更和新模型调用，已有服务器计算继续，仅只读服务器 POLL 继续；PR_POLL 可能需要转草稿，因此暂停时不执行。resume 继续领取。retry TASK PHASE 只允许已记录的延后阶段，预算不清零。对账和历史意图不删除。若模型进程丢失，保留已占用的次数，锁释放后新轮根据原工作树与收据继续，不恢复桌面原线程。模型实际费用不由调用次数精确计量。

本地配置样例：scripts/workflow/examples/persist_local.json。所有 USER、MODEL、全零 SHA 和路径均须替换；service_commit 必须为包含当前程序的已审核固定提交，site_sha256 使用服务器 site.json 的实际字节摘要。服务器站点配置样例：scripts/workflow/examples/persist_site.json。示例的 build 为空，仅适用于 Python 小回放；真实 Release 构建需配置站点批准的 argv（例如 cmake -S {source} -B {build} -DCMAKE_BUILD_TYPE=Release，随后 cmake --build {build} --parallel 4，或站点批准的 srun/构建包装程序）。不得直接在禁止构建的登录节点执行。build_timeout_s 是每条构建命令的墙钟上限，不是 Slurm 核时上限。

## 服务器服务

部署源码快照后，从已验证的 service_commit 路径运行：

```bash
cd "$HOME/EONSim-HPC/sources/$SERVICE_COMMIT"
python -B -m scripts.workflow.persist_server \
  --root "$HOME/EONSim-HPC" --site "$HOME/EONSim-HPC/site.json" daemon
```

应由站点允许的 systemd user service / 管理器托管，或以相同用户定时执行 tick；服务锁防止两个同时管理。计算服务始终使用稳定 service_commit，候选求解器源码是另一个不可变快照。所有源码文件由本地 Git archive 得到，逐 blob 校验，拒绝符号链接、gitlink、LFS pointer、export-ignore 造成的遗漏和特殊文件。服务器完整重哈希会产生读取开销；大树须核对站点容量。编译输出必须在独立 build 目录中，禁止向快照写入字节码或生成文件。快照校验针对意外变动，不是对拥有同一服务器 UID 的恶意程序的安全隔离。执行用户、独立核验身份和数据存储权限仍须由现场配置。

本地请求通过已核对 SSH host key 的连接发送，服务器以确定性 token 对同一请求幂等。服务器的 sources、builds、requests、runs 使用不同目录，原件在 runs 下原地保留。site 固定最大每批 CPU 核时和磁盘预算，本地总预算均匀分配给允许的批次数。ASYNC 计划的 reserved_cpu_hours 和 attempts_disk_mib 必须满足该次预算才提交。模型额度以调用次数计数，服务器构建资源、累计磁盘占用、外部任务和系统配额仍需站点级限制；不自动删除任何原件。

服务端只输出固定状态、作业 ID、SHA-256、标量白名单及失败类别。完整日志、HDF5、VTU、向量、弱式输入、原始检查点和完整核验工件不回传。若需新指标，先在本地审查新的独立诊断代码，通过一个新获批任务的受保护外部核验器在服务器原地执行；不得直接下载原件。所有实际生产任务 require external verifier；allow_screening=true 仅用于明确的离线/站点小回放测试，不能作为完整物理资格。计划与所有独立核验器依赖文件要加入 protected 哈希列表；程序检查主入口和列出的依赖，不自动推断 Python/C++ 的全部传递依赖。现有 FSI 阈值、证据复用登记及资格门禁必须继续使用，不因新增提交自动启动历史计算。相同任务的同 token 不重复提交；跨任务科学证据仍依据现有 FSI registry / ASYNC 资格协议，不自动把所有历史算例视为可复用。

## 任务注册与发布

tasks.json 是一组不可变对象，见 examples/persist_task.json。spec 是候选快照中受保护的 JSON ASYNC 计划；可以在字符串中使用 @BUILD@ 和 @SOURCE@，以便引用本批构建目录或源码。示例 spec 是占位，必须替换成已审查、已提交的实际计划和 SHA-256。protected 中 spec 的哈希必须等于 spec_sha256；独立外部核验脚本及其辅助文件同样固定。allowed 为精确相对路径或末尾斜杠的路径前缀，不允许越界提交。DAG 的 needs 表示验收依赖；代码依赖需已进入 main 才能在新任务的实际基线出现。base 是用户批准的最低 main 祖先，worktree 初次创建时固定当时 origin/main；已领取任务不随主线变化漂移。

开发 Agent 只能在独立工作树写入，先本地 commit/push，再计算。审查 Agent 使用 read-only 和同一 commit；即使模型说 ACCEPT，也必须有服务器完整 PASS。pr=true 的普通 PR 在验收后创建，由现有受保护 head-lock squash 工作流处理；不执行管理员绕过或主动强制 merge。CI/AGENTS/权限/公开网站变更保留 draft 人工审查。CI 失败时普通 PR 先确认转为 draft 再进入修复，后续新的代码需重新经过相应资格。真实 GitHub PR 状态和 merge commit 必须从 gh 核对；pr=false 的 ACCEPTED 只表示本任务受限验收，不是代码已合并。

## 验收

本 PR 只采用对应增量 Python 检查。测试中服务器在本机临时目录，实际 Git commit/push 到临时 bare 仓库，不向真实站点提交。需按最终 CI 日志记录实际通过/失败/跳过。现场上线顺序：先配置一项现有小回放（不重算已验证物理算例），完成真实 SSH 和 Slurm 事件消费；再验证两个独立开发轮、机器重启、受控故障和后继任务旁路，最后领取 STABILIZE 受影响小算例。不得把本 PR 的代码、离线测试或 CI 绿灯写成真实现场双轮验收。

## systemd 示例（现场替换路径）

```ini
[Unit]
Description=EONSim local persistent supervisor
After=network-online.target

[Service]
Type=simple
WorkingDirectory=/home/USER/EONSim-new
ExecStart=/home/USER/.venvs/eonsim/bin/python -B -m scripts.workflow.persist --config /home/USER/.eonsim/persist.json daemon
Restart=on-failure
RestartSec=15
Environment=PYTHONDONTWRITEBYTECODE=1

[Install]
WantedBy=default.target
```

WSL 需用户自行启用 systemd，并用 Windows Task Scheduler 在开机/登录后启动 WSL 和该服务。服务器亦使用站点许可服务管理器。开发机离线时只要服务器仍在线，已排队任务与独立审查继续；本地上线后再恢复模型轮。本次未操作真实操作系统服务。

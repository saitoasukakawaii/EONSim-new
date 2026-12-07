# FEM-GEN-13 验证索引

基线为 GEN12 合并 `2057ba9ba775d8756970782d41e59980de8608b8`。
生产先上传 `a19a2a576829cf93c729ac572ad7587c52280922`；
原源码/测试为 `90365ad85baab0ebf9d0dd77221bd5356406906b`；
独立均匀衰减补充为 `8be34057b8945bf4cdd4f828b8d2a09d2d7c992a`。
最终合并与文档检查由 [PR #108](https://github.com/saitoasukakawaii/EONSim-new/pull/108) 记录。

## 公开的精简记录

- [原源码 CI 审计](ci-source/independent-audit.json)：111 项 Release、74 项 Python 的实际执行及多路名称、状态、来源核对。
- [补充 CI 审计](ci-supplement/audit-summary.json)：新版数值门槛完整 12 场景 / 24 命令、9 项 Python；110 个未受影响 CTest 保留原 run 来源。
- [独立均匀衰减补测](uniform-decay-supplement.json)：3 场景 / 6 命令，生产 source/tree/binary 及测试文件摘要、实际误差、连续与离散储量。
- [输入与运行说明](../../../development/FEM_GEN_13_TIME_REACTION.md)：完整表契约、stage、事件、零空间和恢复边界。
- [本轮会话记录](../../../development/FEM_GEN_13_SESSION.md)：实现与测试过程、失败及复用口径。
- [未发布算法草稿](../../../../website/drafts/time-dependent-reaction-stage-and-decay.md)：方程推导、装配与标量递推的独立性边界。

## Actions 原始来源

| 阶段 | Run | Head | 数值执行口径 |
|---|---|---|---|
| 原源码 | [47832196145](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47832196145) | `90365ad` | 111 新执行、0 复用；新反应 9 场景，恢复 79 条记录 |
| 独立衰减补充 | [47835241332](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47835241332) | `8be3405` | 1 新执行、110 复用；新反应门槛增为 12 场景 |

两次都使用锁定 PETSc 3.23.7 Release，运行时 lock SHA256 为
`4b83ceb31a805aab979b5f14fd6cb22ccf777659767f27b44c08ed73ac186892`。
选测指纹同为 `2b37ff9723f607498b6d0e1cd514afa42311cfdeffbd4f688d9ffd154510ad05`。
原 159 catalog entries 和 183 rules 全部保留，现为 161 entries / 188 rules。
最终文档 head 仍须独立通过四项必需检查；本索引不会预先把该检查或合并写成已完成。

原始 ZIP、完整日志与大清单保留在 Actions 附件及本地审计目录；这里仅公开
与该任务有关的数值、来源和核验结论，不再复制完整主机信息、环境清单或 stdout。
ZIP 字节数和 SHA256 均按 GitHub API 元数据核对。

## 统计边界

CTest 数量、Python unittest 数量、某个 gate 内场景数、外部命令数分别计数。
原数值 gate 与重启 gate 的完整通过来自首次源码 CI。补测本地仅新跑均匀衰减，
没有重跑原 9 场景；完整 12 场景通过来自第二次 CI。
复用项继续指向其原始 run 和 checkout，不计作新通过。

本轮没有默认 Debug、PETSc 3.19.6、完整 161 项 CTest 或多节点性能运行。
本任务的源 CI 因共享配置/标量路径改动选出 111 项，未将“选测”改为全量。

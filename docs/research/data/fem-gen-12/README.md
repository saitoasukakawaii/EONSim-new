# FEM-GEN-12 验证记录

主入口为 [validation.json](validation.json)，固定生产提交 `e369ad53b25b17967d00f0a3b9ca6999e37da7ea`、源码/测试提交 `15dea3e93bb9ab286ad62056c371a2c5521a52a3`，交付见 [PR #107](https://github.com/saitoasukakawaii/EONSim-new/pull/107)。

- `numeric.json`：首次完整 10 场景、20 命令，独立 GL5 和 endpoint 时间参考。
- `restart.json`：首次完整 106 记录、122 命令；4 条轨迹记录含 6 次恢复，另有 100 次预期拒绝和 2 条单 rank 溢出归因记录。
- `compatibility.json` / `compatibility-summary.json` / `baseline-audit.json`：实际 GEN11 二进制的两代表族、4 次双向恢复与字段/历史/HDF5 对照，不泛化为所有历史域。
- `example.json` 与 `verify-example.py`：真实 mixed 示例的首次运行与独立后处理。脚本来自原 `build/gen12-validation/example/verify_example.py`，仅替换本地绝对根路径；归档位置本身未另执行。
- `environment.json` / `input-manifest.json`：101 项公开依赖锁匹配、二进制 SHA256 与 12 个源码/测试/示例变更文件指纹。
- `validation.json`：保留首次过严浮点断言、旧选测预期集合未扩展的失败及定向修正经过；没有修改生产插值或 FE 容差。最终 39 项选测通过，156 旧 catalog/178 旧规则不变。

本轮过程与失败修正单独记录于[开发会话](../../../development/FEM_GEN_12_SESSION.md)，不重新上传整份历史总日志。

## 源码 CI

[run 47819882194](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47819882194) 已通过 **109/109 项 Release CTest 与 73/73 项 Python**；数值失败、跳过、超时与历史复用均为 0。实际 checkout `ea9c6c9b0d422a035d3b1928945d8faf80688bf7` 与源码/测试 head 同树。plan、summary、selected inventory、JUnit、dashboard 与 receipt 的 109 项名称集合完全一致；三个 artifact ZIP 的实际大小和 SHA256 均与 API 匹配。新增数值与恢复 gate 在该 CI 完整通过 10 场景/20 命令及 106 记录/122 命令。[CI 核验摘要](ci-source/audit-summary.json)保留来源和公开副本范围。

这是合并前归档；最终文档提交的四项必需检查、真实网站构建/草稿隔离及锁定 head 的 squash 合并以 PR #107 为准，不预写未执行阶段。

## 公开证据范围

公开归档仅包含结构化本地结果、验收摘要和 GitHub Actions 的简洁核验摘要。完整 CI 库存、命令投影、JUnit、dashboard 与收据仍以原 Actions run/artifacts 为来源，不重复加入仓库。完整本地 stdout、command-log bundles 和主机/构建原始日志留存本地，没有公开。结构化副本将本地绝对根路径替换为 `<REPO>`、`<GEN11_REPO>`、`<LOCKED_PREFIX>` 等占位符，并省略非必要主机和重复包清单；数值、返回码、失败记录与源码/二进制身份不变。[公开副本清单](publication-redaction.json)区分保留项与未公开项，公开副本不声称逐字节等同原始记录。

本地执行使用相同公开依赖锁；`original-environment.sh` 为去除私有安装根路径的可移植重建模板，使用前需设置 `EONSIM_DEPS_ROOT`。validation JSON 保存命令结构。没有本地全量、Debug、旧 PETSc、性能或多节点结果。GEN11 历史结构化证据单独存于相邻 fem-gen-11 目录，不计为本任务新执行。

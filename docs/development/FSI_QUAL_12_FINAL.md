# FSI-QUAL-12 阶段审查 · 2026-12-13

**未签发最终生产资格。** 本轮为开发侧复核，尚缺独立负责人终审。基线 aff38707，工具 a764ffb8。适用范围限于下表，未授予任何新性能许可。[机器可读索引](../research/data/fsi-auto-01-12/closure-review.json) 仅作审查记录，不作为签名收据或自动启动条件。

| 范围 | 审查结论 | 已核事实与下一道门槛 |
|---|---|---|
| A 基础数学 | INCOMPLETE | [基准汇总](FSI_QUAL_04_11_SUMMARY.md) 的 Poiseuille 流量、速度误差 0.546%、0.321%，Womersley α=2 幅值 0.755%、相位 0.210°，弹性管面积 0.568%。[1040](CLOSURE_05_06.md) 静压差 2.644% 超过 2%。移动 ALE 制造例及被动 RCR 999 仅原范围。Turek–Hron NOT RUN。 |
| B assembled | INCOMPLETE | A862 原接受轨迹可作离线审查。跨布局净功率固定门槛四步 FAIL，最坏绝对差 1.66707e−7。恢复原 8 秩证据后再归因。 |
| C matrix-free Full P | FAIL | B863 第 80 步第二次校正 [1038](CLOSURE_01_02.md) 超限 1.20416 倍。修复后独立查全行和实际接受态。 |
| D matrix-free Reduced P | INCOMPLETE | C864 原窗口只作诊断。缺逐步独立弱式、质量预算及可核对的分区身份。 |
| E 官方 pipe 1～80 | FAIL | R865、A862、B863、C864 对应直接法、组装、Full P、Reduced P。Job 985 几何峰值约 3.469e−17，原始区间峰值 8.065e−7，累计约 −3.720e−6。质量门槛未批准。B80 仍失败。 |
| F B416 | INCOMPLETE | [历史工程 B4/B20](FSI_QUAL_04_11_SUMMARY.md) 仅原协议复用。新四路径完整校正及重启证据不足。 |
| G C409 | INCOMPLETE | C4/C20 原协议复用。[C4 系数](CLOSURE_03_04.md) 已核。C20 九项加速度严格诊断 FAIL，最坏约 8.98 倍。先恢复缺失步骤和阻尼。 |
| H 原生跨软件 | BLOCKED | 752/759 B416 原生第四个接受步不完整，FS4、FS5 失败。C409 缺独立适用的原生窗口收据。 |
| I PERSIST 生产双轮 | NOT RUN | 1031 只验证单次筛查。缺现场绑定、真实双轮及延迟恢复。 |
| J 正式内部性能 | BLOCKED | 未签发同物理窗口、分区和求解路径资格。 |
| K 跨软件性能 | BLOCKED | 两端未同时获得同窗资格。 |

## 07、10 · 登记表与复用

保持 [schema 1 原表](../research/data/fsi-auto-01-12/registry.json)。以每行原始 identity、全部已登记作用域和 fresh_inputs_ready=false 调用 classify。四个 80 步任务均因缺 partition_tree 拒绝复用，不能据此重跑。三个 941 记录仅 effective_restart 可 REUSE。新增对重复 run_id、异常 schema 和已提供的调度终态冲突的拒绝。无终态的旧配置记录仍按原协议读取。历史收据不能外推到新源码。九字段、六场、逐次真线性残量和弱式仍按 [QUAL-01](FSI_QUAL_01_PROTOCOL.md) 逐项判定。

## 08 · 原生冻结系统

已在服务器通过 archive.sha256 核对 759 的 752 失败归档，摘要 b7803cdcd80f7e0b39b31eba53bd7fb50b1e8fdfad5bbd091b295c36c4ff973b。复用原审查，未重复计算。MS4 owner 残量 1.19756e−17，限值 1.84757e−17，仅覆盖原 MS 调用。FS4/FS5 为第一物理步内的第 4/5 次调用，耗尽 20424/17020 次。FS4 缩放 owner 残量 6.78068e−17 超过 5.94051e−17。680 单方程结论按原范围保留。仅三行接受 RCR。复核入口见 [原生协议](FSI_QUAL_02.md) 和 [历史诊断](FSI_SCALABLE_10_VALIDATION.md)。不能由残量反推缺失的成功标志。

## 09 · 现场边界

Ubuntu 24.04 WSL2、Git 2.43、SQLite 3.45.1、用户服务可用。WSL 默认环境未检出 gh、codex 或该地址端口的已知主机条目，未找到已批准的双轮服务配置、受保护核验器和调用预算。Windows CLI 0.153.4 不代表 WSL 现场已配置。未用模板值启动。保留 946 UNKNOWN，sacct COMPLETED 单独记录，未解锁或重提。

在 WSL 的 tests 目录执行 python3 -B -m unittest test_async_persist.State test_async_fsi_external.RegistryTests，18 项通过。临时 WAL 账本验证 A 延期时 C、D 依次完成，A 恢复后 B 才执行。使用测试收据，无模型或调度现场证明。1038～1040 由本地交互提交，使用 PERSIST 快照校验，未通过完整控制器执行。未验证服务重启、真实断线、模型空闲时间或端到端 exactly-once。

## 12 · KEEP DEFAULT

[组装分支](../../src/physics/fsi/assembly.cpp) 仅在 reduced_pc 且非 exact_tangent 时使用缩减单元核。[单元实现](../../src/physics/fsi_element.cpp) 在当前几何上冻结体积和梯度，保留流体速度导数、压力列和网格项，入口压力不装配该缩减切线。精确 Jv 另走完整作用。共享界面和约束消元后的全局块仍需逐块比对实际 KSP 树，不能把局部省略外推到全部全局块。

[894](FSI_AUTO_01_12.md) 为同一 assembled A 的预测关/开，AB、BA、AB。控制/候选秒数 192.63/188.59、194.01/188.77、194.18/189.33，中位比约 1.0256。941 仅配置。[954](FSI_DEV_12.md) 为两进程四步短窗，Jv 1.094、求解 1.012。无新正式配对，保留现有 PC、FGMRES 和 restart 30。下一步先处理 B80 稳定表达与端部解析残量，随后补质量预算和分区证据。

## 2026-12-13 追加复核

上表为 aff38707 的审查截面。之后的 [1043～1051](CLOSURE_01_02.md) 在 84dbf2ee 的 B79 至 B80 重启上确认相对历史方案的独立扩展精度全行检查通过，原 FP64 路径仍有两处超限，原 B863 证据与联合 FAIL 均保留。[1052](CLOSURE_02_INTERVALS.md) 新增四条历史路径 320 区间长双精度积分，仍未批准质量预算。[1053](CLOSURE_05_06.md) 支持原生牵引符号，端面静压差仍超限。以上均未改变 J/K 的性能禁入结论。

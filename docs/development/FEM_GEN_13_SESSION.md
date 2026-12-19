# FEM-GEN-13 会话记录 · 2026-12-07

## 目标、基线与交付次序

用户要求直接执行下一步开发，优先上传代码，最后 PR 合并。
从 GEN12 的 `main@2057ba9ba775d8756970782d41e59980de8608b8` 接续，
本阶段选择已知非负时程驱动的线性反应，服务现有二维标量空间中的吸收、衰减和散热。
生产 `a19a2a576829cf93c729ac572ad7587c52280922` 先上传，
原测试 `90365ad85baab0ebf9d0dd77221bd5356406906b` 随后进入 PR #108，
独立均匀衰减测试再追加为 `8be34057b8945bf4cdd4f828b8d2a09d2d7c992a`。
此记录是合并前的事实快照；最后检查和真实合并以 PR 元数据为准。

## 实现与审查

第二个真实消费者出现后，将载荷与反应共用的稳定分段线性插值抽到
`scalar_time_series.hpp`。空间反应基底保留在固定计划，当前 stage 的有效反应
保存在可丢弃工作区，矩阵、MMS 与诊断共同使用。质量历史仅含静态容量。
稳态零空间依据实际 t=0 系数全局决定，局部溢出在 PETSc 插入前共同失败。
新最高签名域保存完整未来表和未使用默认；无反应表仍保留所有旧域与算术。

独立生产审查未发现 YAML 用户路径的阻塞问题。表合法性属于 parser 的
一次性验证边界，原生 C++ 表指针调用必须满足其前置条件；没有声称任意原生
空表都由构造器自动拒绝。最终输入保留已上传的简写：含 time_series 时
gradient 可省为零；静态对象仍要求 constant 与 gradient。

核对远端同期提交时发现同一功能已追加测试及 PR。后续以最新远端为基线，
保留其代码与测试，以 expected-head 非强制更新追加补充提交；没有覆盖同期工作。
本地另一个实现草稿未进入远端分支，不能计作交付源码。

## 验证、失败与复用口径

固定 GEN12 基线和最终候选都用锁定 PETSc 3.23.7 Release 构建。
本次正式候选的 `eonsim`、`verify_runtime`、`verify_scalar_time_series` 构建成功，
`runtime_mpi` 和 `scalar_time_series_oracles` 两项通过。
正式候选 source 是 `90365ad`，binary SHA256 为
`324bda1565e9c773b74908bdee793da983617ee77723762635de01de0add8278`。

原 [PR 说明](https://github.com/saitoasukakawaii/EONSim-new/pull/108) 保留其本地
顶点溢出夹具构造失败、定向补测及旧选测期望集合修正；没有把失败前缀和补测
伪装成一次完整本地成功。最终源码 CI 则完整通过了恢复门槛的 79 条记录 / 96 命令，
其中 P1/P2 单 rank 乘积溢出和 P1 仅顶点溢出的日志均核对为 rank 1 的共同错误。

新增 3 项参考检查后，当前 9 项 reference unittest 首次全部通过。新增 Q1/MPI2 均匀衰减
三格式共 3 场景 / 6 命令 / 27 接受步首次通过；原 9 个生产场景未本地重复。
GL5 FE 参考之外另从标量率方程消元构造递推，并用独立 Fraction 代数核对
闭式系数；两者共享插值和事件辅助函数，该独立性边界明确保留。
previous-clock 和 reaction-in-history 的错误参考均与正确轨迹显著分离。
连续指数解的有限步误差单列，没有放宽场误差门槛或宣称新的收敛阶。

本地重复实施时还出现过 10 个选测精确集合断言失败，原因是新增消费者未加入
预期列表；修正后 40 项通过。该临时映射随后随远端同步被已上传版本替代，
没有进入最终分支，不与源码 CI 的独立 40 项重复累计。

首轮 [run 47832196145](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47832196145)
实际通过 111 Release CTest 与 74 Python，0 数值失败/跳过/超时/复用。
补充 [run 47835241332](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47835241332)
实际运行新版 `scalar_time_reaction` 的完整 12 场景 / 24 命令以及 9 项 Python，
其余 110 CTest 保留首轮来源。原计划、JUnit、CTest dashboard、摘要、清单与
收据逐项核对，构建 preview 的 tree 与 source head 一致。
这次补充仅修改测试和证据，不重复构建其它历史配置或执行完整 161 项套件。

完整来源与精简数值见[验证索引](../research/data/fem-gen-13/README.md)。
原始日志留在实际运行目录和 Actions 附件，公开归档只保存任务相关摘要。

## 知识沉淀与边界

按 `eonsim-knowledge-capture` 的 algorithm-note 形成
[共同 stage 与独立衰减验证草稿](../../website/drafts/time-dependent-reaction-stage-and-decay.md)，
分别标注推导、源码、实际数值证据和未测量的性能。
这是 prescribed coefficient，不新增材料历史，也不扩展到时变容量、扩散或 Robin 系数、
非线性反应、跳跃/周期表、新空间或多节点资格。
草稿继续留在 website/drafts，不晋升到正式网站栏目。

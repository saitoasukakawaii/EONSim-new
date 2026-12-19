---
title: "共享标量装配：非零约束与 MPI 错误边界"
description: "让 P1、Q1 和 P2 共用装配计划与试算工作区，保留时间层、整数身份和重启结果。"
contentStatus: draft
taskId: "FEM-GEN-03"
pullRequest: "https://github.com/saitoasukakawaii/EONSim-new/pull/97"
baseCommit: "3304fc5898063237de5c33d4d745bd0cb09ad26f"
resultCommit: "2852a887437292fe0f7ff2ed11cbae0c2cab9b9b"
date: "2026-12-07"
---

# 共享标量装配：非零约束与 MPI 错误边界

## 目标与开发前状态

本文面向维护分布式有限元求解器的开发者，说明怎样从两个真实调用者提取装配，
同时保留非零边界、时间层和失败语义。FEM-GEN-01/02 已让 P1/Q1 与直边 Tri3/P2
共用空间视图、局部算子和静态材料；两条驱动仍各自解析边界、组织贡献和约束。

基线 `3304fc5` 中，P2 在本地完成全部贡献与约束评价，再统一汇总错误并进入
PETSc；P1/Q1 在创建系统后边评价边插入。本阶段将前一种边界用于两个驱动，
减少重复实现，并让局部输入错误在数值插入前得到共同报告。这里没有构造一般
约束引擎，也没有将两个时间驱动合并。

## 理论：非零约束同时影响矩阵与右端项

固定网格标量问题为 `c*u_dot - div(K*grad(u)) = f`，其中 K 是物理 XY 坐标下
的静态 SPD 张量，c 是统一正标量。自然边界采用 `n·K·grad(u)+beta*u=g`。
令 D 表示已知 Dirichlet 行、F 表示自由行，将 `u_D=g_D` 代入离散方程得到

\[
A_{FF}u_F=b_F-A_{FD}g_D.
\]

只覆盖约束行而不修正自由右端项，会丢失非零边界的 lifting；只清约束行还可能
破坏 CG 所需的对称性。当前 `LinearSystem::constrain` 保留原来的对称行列消元，
共享装配只准备 owned 行和数值。一般仿射约束 `u=C*u_hat+g` 的缩减形式是
`C^T*A*C*u_hat=C^T*(b-A*g)`，这条推导不表示本阶段实现了任意 C。

一阶 generalized-alpha 以 stage 场为求解未知量时，必须区分自然载荷时刻与
物理端点条件。已有映射为

\[
u_{n+\alpha_f}=(1-\alpha_f)u_n+\alpha_f u_{n+1},\qquad
g_{n+\alpha_f}^{\rm solve}=(1-\alpha_f)u_n+\alpha_f g(t_{n+1}).
\]

因此源项/自然边界在 stage 时刻评价，Dirichlet 则先计算端点值再映射。
用 `g(t_stage)` 替代右式，一般不能恢复所规定的非线性时间函数端点值。
上述式子是约束代入和时间映射的直接推导；符号及支持范围见
[离散契约](../../docs/architecture/L2_DISCRETIZATION_AND_OPERATORS.md)与
[时间契约](../../docs/development/TIME_INTEGRATION.md)。

## 实现：把静态准备与试算数值分开

以下实现固定于 [2852a887](https://github.com/saitoasukakawaii/EONSim-new/commit/2852a887437292fe0f7ff2ed11cbae0c2cab9b9b)，
完整 tree 为 `ae7cd89b0e3396ba438afbb739e66b45fd78008d`。

| 实现位置 | 本次责任 | 保留的边界 |
|---|---|---|
| `src/physics/scalar_assembly.cpp` | 准备积分、行号、边邻接与 owned 约束；统一插入 | 使用现有空间与材料，不重编号 |
| `src/physics/scalar_assembly.hpp` | 本地错误同步、试算评价和可重用工作区 | 不持有或提交已接受历史 |
| `src/physics/scalar2d.cpp`、`scalar_p2.cpp` | 作为两个真实调用者提供具体数值评价 | 时间、签名、输出及各自诊断留在驱动 |
| `src/algebra/linear_system.cpp` | 既有对称 lifting、零空间和真残量验收 | 本次未修改 |

计划只保存值与索引，没有指向自身成员的引用。几何、分区、空间或配置改变时
重新准备；owned/ghost、P1/Q1 的 space=2、P2 的 space=3 和完整行图沿用。
工作区每次先清零局部矩阵/RHS，再覆盖约束值；失败的数值只留在可丢弃的缓冲中。

源项、自然载荷和本质边界由两个具体调用者以模板参数传入，没有积分点虚调用。
两条路径原有的乘法结合仍分别保留，尤其是 P2 的边向量通量与 P1/Q1 的单位
法向通量。插入严格保持原序体单元在前、原序自然边界在后。

仅稳态全 Neumann 问题设置常数零空间，相容性门槛仍为 `1e-11`；最终按 FE
体积积分减均值，不按节点算术平均。瞬态质量项保留常数模态的锚定作用。

## 可复用教训：错误同步也有所有权语义

本地阶段只能进行本地工作，结束后共同归约首个失败 rank 并广播其原因。
若没有失败，再进入标签存在性检查、PETSc 创建、装配或求解等集合操作。
把 collective 放进可能提前抛出的本地回调，会破坏这一前提。

审查还发现一个容易忽略的准备顺序：某外边归相邻单元 owner 积分，但该边端点
可能归另一 rank。若把缺失外边条件与 owned 端点标签查询放在同一阶段，后者
可能先抛出无明确物理意义的 map 查询错误。最终实现先同步几何/外边校验，
再检查配置标签全局存在性，最后独立准备 owned 约束支撑。

每次试算在插入前共同检查输入评价、矩阵、载荷、Dirichlet 值及 lifting 的
有限性。错误报告包含阶段、rank 和根因；普通输入错误直接终止，不触发时间
缩步。原有 `LinearSolveFailure` 的有限重试和接受后历史提交继续由驱动管理。
这次共享不把所有 I/O 失败协议扩展成新的统一事务框架。

## 验证：独立场检查与跨版本检查分别作证

实际使用锁定 PETSc 3.23.7 Release。全部命令参数、二进制摘要及原始结果汇总于
[FEM-GEN-03 验证记录](../../docs/research/data/fem-gen-03/validation.json)。
以下计数来自新执行，未把历史成功收据计为本次运行。

| 入口 | 实际结果 | 支持的结论 |
|---|---|---|
| CTest：`scalar2d_space`、`scalar_p2_verification`、`scalar_p2_failure`、`scalar_assembly` | 4/4 通过 | 相关空间、零空间、失败路径及新装配检查 |
| `tests/test_ci_selection.py` | 30/30 Python 检查通过 | 新路径同时选择两条驱动及失败夹具 |
| `tests/verify_scalar_assembly.py` | MPI2，12 个 case、15 条命令通过 | 3 个显式仿射张量 patch，9 个准确定位 rank 的拒绝例 |
| `tests/verify_scalar_assembly_compatibility.py` | 3 个场景、31 条命令通过 | 四步新旧轨迹及 6 次双向跨版本恢复 |

新失败夹具给单个真实外边单独标签，从成功输出确定外边和角点 owner。
三个空间均检查该边数据溢出、角点冲突和缺失边界条件；全部拒绝例没有发布
接受字段或 checkpoint，分区输入哈希不变。仿射场由独立五点积分重建验证，
不使用生产四点积分或内置 MMS 误差作为唯一 oracle。

跨版本对照具体为 P1/MPI1 区域张量 alpha、Q1/MPI2 统一张量 alpha、P2/MPI2
区域张量 BDF2，四个步长为 `[0.03,0.05,0.02,0.04]`。基线可执行程序来自
`574ac739a787342b015dcd117d0542de90e5882a` 的 FEM-GEN-02 生产实现；阶段 Git
基线则为已合并的 `3304fc5`，没有把旧二进制称为本次重新构建的主线程序。

共比较 1,810 对接受快照字段标量、340 对历史数值和 25 对 checkpoint dataset，
观测最大差均为零。检查点整型身份按整数逐值比较；双向恢复不修改输入检查点
及原已发布输出。非零端点边界和非平凡 alpha rate 另有检查。
区域场景用于数值轨迹兼容，不声称其完整场具有这里给出的分区域解析真解。
这些有限场景的零差不外推为任意 rank、平台或编译器逐位一致。

实现提交的[远端 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47735647385)
实际通过 89/89 Release CTest 和 58/58 Python，0 数值跳过与历史复用；六路测试
集合及三份归档摘要相符，merge checkout 与实现的文件树相同。远端新 gate
也实际报告 12 场景/15 命令；精细误差和跨版本对照仍引用本地新执行证据。
文档收尾不重跑未受影响的数值项；最终 head 检查及合并状态以 PR #97 为准。
Debug、PETSc 3.19.6、本地全量与性能试验未运行。

## 性能、限制与进一步阅读

性能未测量。P1/Q1 为先完成本地验证再插入，新增随本地单元/自然边界数量增长
的局部贡献暂存；P2 原有逐步临时贡献改为工作区复用。不能从少分配或代码减少
推断端到端加速、峰值内存下降或多节点扩展性。

当前仍限于既有二维标量空间与静态材料，不提供任意 MPC、悬挂节点、非匹配
界面或一般多物理形式。下一次扩展应由具体空间或材料问题驱动，保持独立 oracle。

进一步阅读：对照固定提交中的 `evaluate_scalar_assembly`、`insert_scalar_assembly`
与 `LinearSystem::constrain`；尝试从上面的 alpha 映射推导错误使用 `g(t_stage)`
时的端点偏差。审阅时重点检查 local-stage 的 collective 边界和证据适用范围。
本文保留在 `website/drafts/`，尚未发布到知识网站栏目。

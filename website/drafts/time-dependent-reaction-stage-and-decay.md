---
title: "算法说明：时变反应、共同 stage 与独立衰减验证"
description: "从有限元弱式和独立标量递推解释规定时程反应的求值时间、容量历史、事件、闭单元检查与重启身份。"
contentStatus: draft
algorithm: "Prescribed nonnegative time-dependent scalar reaction"
sourceReferences:
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/a19a2a576829cf93c729ac572ad7587c52280922/include/eonsim/scalar_material.hpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/a19a2a576829cf93c729ac572ad7587c52280922/src/physics/scalar_assembly.hpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/a19a2a576829cf93c729ac572ad7587c52280922/src/core/config.cpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/8be34057b8945bf4cdd4f828b8d2a09d2d7c992a/tests/verify_scalar_time_reaction.py"
  - "https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47832196145"
  - "https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47835241332"
eonsimCommit: "a19a2a576829cf93c729ac572ad7587c52280922"
---

# 算法说明：时变反应、共同 stage 与独立衰减验证

学习目标：理解已知反应系数如何改变当前有限元算子，辨别时间 stage、容量历史与连续解之间的关系，并建立不依赖 FE 矩阵的有限步验证。读者需了解标量弱式、一阶时间积分和 MPI 局部装配。下文将方程推导、指定提交的实现、实际数值证据和未测量的性能明确区分；这是待审核草稿。

## 1. 问题定义

在固定二维域上考虑

\[
c(x,y)\dot u-\nabla\cdot(K(x,y)\nabla u)+r(x,y,t)u=f(x,y,t),
\qquad r(x,y,t)=r_0(x,y)S(t)\geq0.
\]

现有扩散 K、正容量 c 和 Robin coefficient 保持静态。新增输入用于已知时间规律的线性吸收、衰减或体积散热，区域覆盖允许各材料区使用独立空间基底和时间表。未知场仍为 Tri3/P1、Quad4/Q1、相容混合一阶空间或直边 Tri3/P2；不增加非线性材料状态。完整 YAML 及运行命令见[输入说明](../../docs/development/FEM_GEN_13_TIME_REACTION.md)。

## 2. 数学定义

空间反应为物理 XY 坐标上的仿射函数

\[
r_0(x,y)=a+g_xx+g_yy.
\]

若 u 的单位为 U、c 的单位为 C、时间为 T、长度为 L，则 r 的单位为 C/T，a 同 r，梯度分量为 C/(T L)。可约定 S 为无量纲因子；程序不执行单位换算。每个区域自己的有限时间表从零开始、至少两行、时刻严格递增、因子非负，在节点间连续线性插值并在末节点后保持末值。零表有效，重复时刻不能表示跳跃。

采用外向 conormal 约定：自然边界为 \(n^TK\nabla u=g_N\)，Robin 为 \(n^TK\nabla u+\beta u=g_R\)。空间离散的未约束系统是

\[
M_c\dot{\boldsymbol u}+[K_h+R(t)+B_\beta]\boldsymbol u=\boldsymbol b(t),
\qquad R_{ij}(t)=\int_\Omega r_0(x,y)S(t)N_iN_j\,d\Omega.
\]

区域时程不同则逐单元使用对应 S，而非把整个反应矩阵乘一个全局因子。质量矩阵 \(M_c\) 与历史只来自静态容量。对 u 求导得到当前反应切线 R(t)，不出现 \(\dot r\,u\)：原模型是 \(c\dot u+ru\)，并未对乘积 ru 作时间导数。

## 3. 算法步骤

1. Parser 验证所有默认和区域表，包括未使用默认及未来样本，并创建不可变共享表。含表的 reaction map 必须给 constant，gradient 可省为零；无表的静态 map 保留 constant 与 gradient 均必填的旧契约。
2. 创建单元材料和几何计划，验证空间基底在闭单元顶点及积分点非负有限；零初始因子不能掩盖非法基底。把默认/区域反应和载荷表的内部时间节点并入原事件集合，initial 的未来节点排除。
3. 对每个候选步选择实际求值时刻：BE/BDF2 用端点，已启动 alpha 用共同 stage；稳态用 t=0。每单元求一次时间因子，在工作区计算有效反应并检查顶点和积分点乘积是否有限。
4. 通过 `local_stage` 同步局部错误后才进入 PETSc 插入。矩阵、MMS 和 P1/Q1 反应积分诊断使用同一组有效值。有限因子与有限基底的乘积溢出是配置/求值失败，不伪装成可缩步的线性失败。
5. 正常接受步后才提交场、算法率和时间历史。事件后的下一步按已有规则使用 BE 重新启动 BDF2/alpha；失败试算工作区可丢弃，表本身不前进。
6. 保存原检查点数据并使用新的完整配置签名。恢复先检查签名，再进入原状态恢复流程，没有新反应历史或额外 dataset。

稳态纯 Neumann 常数模态由实际分布单元的 \(r_0S(0)\) 决定。正空间基底乘零初始因子不构成反应锚定；任一 rank 的实际单元有正有效反应，则全局判断可锚定。未来会启动的反应不能替代 t=0 的判断。

## 4. 关键推导：独立标量递推与连续解

### 问题、符号与验证目标

这一补充用一个可直接推导的标量问题检查时变反应的时间层和历史项。取单位面积的绝热区域、常容量 \(c>0\)、空间均匀反应 \(r(t)=r_0T(t)\geq0\)、零体源和常初值 \(u_0\)。连续场以及能够表示常量的离散 FE 场均应保持空间均匀，方程简化为

\[
c\dot u+r(t)u=0,\qquad
\lambda(t)=\frac{r_0}{c}T(t),\qquad
E(t)=\int_\Omega cu\,d\Omega=cu(t).
\]

这里 \(T\) 是无量纲的已知连续分段线性因子，\(\lambda\) 的量纲为时间的倒数，\(E\) 表示容量加权储量。这个问题将空间组装与时间推进分开：实际输出必须同时符合 GL5 稠密 FE 参考和直接标量递推。下列公式是方程推导；生产实现和实际验证分别由后文固定提交与证据支持。

### 三个格式的离散递推

记一次接受步的起点为 \(t_n\)，步长为 \(h>0\)，端点为 \(t_{n+1}=t_n+h\)。BE 与 BDF2 在端点求值反应；进入正常 generalized-alpha 步后，反应和场使用同一个共同 stage。

**Backward Euler。** 端点方程为

\[
\frac{u_{n+1}-u_n}{h}+\lambda(t_{n+1})u_{n+1}=0,
\qquad
u_{n+1}=\frac{u_n}{1+h\lambda(t_{n+1})}.
\]

启动步的算法率为
\(\dot u_{n+1}=(u_{n+1}-u_n)/h=-\lambda(t_{n+1})u_{n+1}\)。
零反应因子给出 \(u_{n+1}=u_n\)，不需要另设反应活动阈值。

**变步 BDF2。** 上一个有效历史步长记为 \(h_{\mathrm{old}}\)，令
\(\eta=h/h_{\mathrm{old}}\)。将变步导数直接代入同一端点方程可得

\[
\frac{1+2\eta}{1+\eta}u_{n+1}
-(1+\eta)u_n+\frac{\eta^2}{1+\eta}u_{n-1}
+h\lambda(t_{n+1})u_{n+1}=0,
\]

\[
u_{n+1}=
\frac{(1+\eta)u_n-\dfrac{\eta^2}{1+\eta}u_{n-1}}
     {\dfrac{1+2\eta}{1+\eta}+h\lambda(t_{n+1})}.
\]

分子只来自容量对应的时间历史。反应进入当前算子，不作为额外质量混入 \(u_n\) 或 \(u_{n-1}\) 的历史载荷。

**一阶 generalized-alpha。** 沿用仓库的一阶参数约定，

\[
\alpha_m=\frac{3-\rho_\infty}{2(1+\rho_\infty)},\qquad
\alpha_f=\frac{1}{1+\rho_\infty},\qquad
\gamma=\frac12+\alpha_m-\alpha_f.
\]

定义

\[
t_f=t_n+\alpha_fh,\quad
u_f=(1-\alpha_f)u_n+\alpha_fu_{n+1},\quad
\lambda_f=\lambda(t_f).
\]

率方程和 endpoint 更新共同满足

\[
(1-\alpha_m)\dot u_n+\alpha_m\dot u_{n+1}
+\lambda_fu_f=0,
\qquad
u_{n+1}=u_n+h[(1-\gamma)\dot u_n+\gamma\dot u_{n+1}].
\]

先用第二式消去第一式中的 \(u_{n+1}\)，得到直接标量率更新

\[
\dot u_{n+1}=
\frac{-(1-\alpha_m)\dot u_n
      -\lambda_f[u_n+\alpha_fh(1-\gamma)\dot u_n]}
     {\alpha_m+\alpha_f\gamma h\lambda_f}.
\]

再代回运动学关系恢复端点。这样求解率的路径与稠密 FE 参考直接构造 endpoint 矩阵的路径分开，便于发现共同 stage 或历史系数的错误。两部分 \(u_n\) 与 \(u_{n+1}\) 都乘同一个 \(\lambda_f\)，不分别使用起点和端点的反应系数。生产中的源项、自然载荷和有效反应同样在共同 stage 求值；Dirichlet 仍先取端点值再作原有 lifting。本均匀案例没有 Dirichlet 或非零自然载荷，相关一般边界行为由 GEN13 的其他案例覆盖。

### 事件命中、状态更新与连续积分

参考先按配置独立生成时间网格，再推进标量递推，并与实际输出的接受时刻、步长、stage 时刻和时间阶标记比较。所有配置反应表和载荷表中满足 \(0<t<dt\times steps\) 的采样时刻与用户事件取并集，包括未使用默认表和进入 hold 尾段的末节点；initial 的未来节点不加入事件。到达事件并接受当前步之后，清除 BDF2 的有效历史步长及 alpha 的 ready 标记，下一步使用 BE 重新启动；清除标记不改变已经接受的 \(u_n\)，也不修改只读时序表。反应的时间变化不产生额外材料历史或 \(\dot r\,u\) 项。

连续解则是

\[
u_{\mathrm{cont}}(t)
=u_0\exp\!\left[-\frac{r_0}{c}\int_0^tT(s)\,ds\right].
\]

对表区间 \([a,b]\) 上的端值 \(T_a,T_b\)，若积分走过长度
\(\tau=\min(t,b)-a>0\)，该段的精确贡献为

\[
\int_a^{a+\tau}T(s)\,ds
=\tau T_a+\frac{T_b-T_a}{2(b-a)}\tau^2
=\frac{\tau}{2}[T_a+T(a+\tau)].
\]

逐段累加，越过末节点后再加末值乘尾段长度。分段积分在数学上精确，浮点实现仍有舍入误差；有限步 BE/BDF2/alpha 的端点仍会与连续指数解不同。本测试用每种格式自己的离散递推验收实际输出，另列
\(E_{\mathrm{discrete}}-E_{\mathrm{continuous}}\) 作为时间离散误差，不要求粗时间网格恰好给出连续解。

### 参考独立性与实现对应

[生产基线 90365ad85baab0ebf9d0dd77221bd5356406906b](https://github.com/saitoasukakawaii/EONSim-new/commit/90365ad85baab0ebf9d0dd77221bd5356406906b) 的
[scalar_assembly.hpp](https://github.com/saitoasukakawaii/EONSim-new/blob/90365ad85baab0ebf9d0dd77221bd5356406906b/src/physics/scalar_assembly.hpp) 在当前求解 stage 计算有效反应；P1/Q1 和 P2 驱动显式传入各自的求值时刻。补充测试固定于
[8be34057b8945bf4cdd4f828b8d2a09d2d7c992a](https://github.com/saitoasukakawaii/EONSim-new/commit/8be34057b8945bf4cdd4f828b8d2a09d2d7c992a)：
[verify_scalar_time_reaction.py](https://github.com/saitoasukakawaii/EONSim-new/blob/8be34057b8945bf4cdd4f828b8d2a09d2d7c992a/tests/verify_scalar_time_reaction.py) 的 `dense_system`/`advance` 使用 GL5 积分、独立稠密矩阵与 endpoint 方程，`uniform_reference` 使用上面的标量率消元及直接递推，`storage_balances` 只读取实际输出的端点/算法率来重构储量平衡。

这两套参考均不调用生产插值、装配或时间积分实现；它们共享测试侧的 `reaction_at`、`step_schedule` 等辅助函数。因此独立性限于 FE 矩阵、endpoint 方程及标量率消元，不能声称所有参考辅助实现都完全独立。
[test_scalar_time_reaction_reference.py](https://github.com/saitoasukakawaii/EONSim-new/blob/8be34057b8945bf4cdd4f828b8d2a09d2d7c992a/tests/test_scalar_time_reaction_reference.py) 以有理数闭式结果另行检查三种格式、变步系数和故障参考。例如 \(u'+tu=0\)、\(u(0)=1\)、两步 \(h=1/10\) 的 BE/BDF2/alpha 端点分别为
\(5000/5151\)、\(7475/7676\)、\(22355/22927\)，共同首步为 \(100/101\)。

新增的 `reaction_at_previous` 和 `reaction_in_history` 仅属于参考故障选项，分别故意在前一时间层取反应、将反应矩阵混入历史质量而保持当前矩阵不变。正确轨迹与这些错误轨迹必须有显著差异，用来证明夹具能够辨别相应错误；这些选项没有进入生产求解器，也没有代替实际生产命令。


## 5. 数据结构与并行映射

`ScalarReaction2D` 持有 `shared_ptr<const ScalarTimeSeries>`。Parser 是合法表的一次性验证边界，原生 C++ 表指针调用者也必须满足已验证表的前置条件。`ScalarAssemblyCell::reactions` 缓存静态空间基底；只有显式配置反应表时，`ScalarAssemblyWorkspace::reactions` 才保存当前试算的有效积分点值。无表路径继续使用原空间值和算术，不引入额外 stage 缓存。

单元副本共享时间样本，owned/ghost、自由度所有权、约束布局和 PETSc 稀疏结构保持。纯时间插值不做 MPI；可能出错的本地闭单元检查置于原同步错误边界内，所有 rank 共同决定是否继续装配。有效反应不是 accepted 状态，拒绝步和恢复都不需要回滚插值游标。

任何反应表都会启用 `scalar2d-time-reaction-v1-` 或 `scalar-p2-time-reaction-v1-`，包括全零/全一表。签名保留完整默认、规范化区域、空间反应与全部未来采样，以及 K/c/Robin、各函数、有效事件和步长序列。没有反应表时仍使用 GEN12 及更早的原签名域，不能通过有限次采样相等就折叠两份不同配置。

## 6. EONSim 实现

生产提交为 [a19a2a5](https://github.com/saitoasukakawaii/EONSim-new/commit/a19a2a576829cf93c729ac572ad7587c52280922)，原测试为 [90365ad](https://github.com/saitoasukakawaii/EONSim-new/commit/90365ad85baab0ebf9d0dd77221bd5356406906b)，独立衰减补充为 [8be3405](https://github.com/saitoasukakawaii/EONSim-new/commit/8be34057b8945bf4cdd4f828b8d2a09d2d7c992a)。调用链为配置解析、材料/装配计划、候选步有效反应、约束后的线性求解、接受后历史提交。

| 文件与入口 | 本阶段职责 |
|---|---|
| [scalar_time_series.hpp][series] | 第二个消费者出现后共享 GEN12 的稳定插值，保留旧算术 |
| [scalar_material.hpp][material]，`ScalarReaction2D` | 空间基底、不可变表和时间因子 |
| [config.cpp][parser] | 非负表校验、输入简写和事件收集 |
| [scalar_material_plan.cpp][plan] | 区域反应选择、t=0 锚定及完整反应签名 |
| [scalar_assembly.hpp][assembly] | 共同 stage 有效反应、闭单元验证和 MMS |
| [scalar2d.cpp][linear]、[scalar_p2.cpp][quadratic] | 显式传递求值时刻、矩阵使用及历史域选择 |
| [verify_scalar_time_reaction.py][numeric] | GL5 FE、标量递推、诊断、MPI 和负向参考 |
| [verify_scalar_time_reaction_restart.py][restart] | 事件恢复、配置身份、非法输入和同步失败 |

本文推导直接来自第 2、4 节方程和仓库既有一阶时间方法，不主张新时间算法，也不把教科书连续解当作所有有限步输出的期望值。

## 7. 复杂度和性能影响

设局部有 N 个单元，每单元 q 个积分点，一份表有 m 个节点。现有二分查找的时间因子求值为 O(log m)，每个单元每次试算只调用一次；有效值生成与检查为 O(q)，几何顶点数在当前空间固定。当前工作区按每单元最大 16 个积分点容量分配，增加 16N 个 double 的存储；实际 q 在当前空间中有界。共享只读表避免按单元复制 m 个样本。矩阵的非零结构不变，非零反应随时间仍可能影响条件数和迭代次数。

这些是代码结构的复杂度分析。此次未做性能或内存基准，没有加速比、规模或多节点结论；小算例的通过时间不能替代 profiling。

## 8. 验证策略与实际证据

实际本地补测使用 PETSc 3.23.7 Release、Q1、MPI 2 ranks、单位面积绝热区域，取
\(c=2\)、\(r_0=1.5\)、\(u_0=2\)，表为
\((0,0),(0.11,2),(0.23,0.25),(0.27,0.8)\)，终时 \(0.36\)。请求步长序列为
\(0.04,0.06,0.03,0.05\)，末项继续沿用，另有用户事件 \(0.19\)。三种格式各接受 9 步，共 **3 案例、6 条生产命令、27 个接受步**，同时首次通过 **9 项 Python reference checks**。命令、生产 source/tree、二进制 SHA256、两份测试 overlay 的 SHA256 以及完整数值指标见
[紧凑补充证据](https://github.com/saitoasukakawaii/EONSim-new/blob/8be34057b8945bf4cdd4f828b8d2a09d2d7c992a/docs/research/data/fem-gen-13/uniform-decay-supplement.json)。

| 实际核对项目 | 数量 | 最大绝对差或残差 |
|---|---:|---:|
| 输出场/率与 GL5 FE 参考 | 324 对 | `1.8074430840897548e-13` |
| 输出场/率与直接标量递推 | 324 对 | `2.3714363805993344e-13` |
| 输出诊断与独立 FE 参考 | 135 值 | `7.30526750203353e-14` |
| 实际输出重构的容量率 + 反应汇平衡 | 27 次 | `7.105427357601002e-14` |
| 实际储量与标量离散递推储量 | 27 次 | `1.7763568394002505e-15` |

本案例的表时间积分为 \(0.338\)，所以连续终时储量是
\(4\exp(-0.2535)=3.1043189797005475\)。各离散格式的实测结果如下；所有差值均按“实际离散储量减连续储量”计算。

| 时间格式 | 实际离散储量 | 与连续储量之差 |
|---|---:|---:|
| BE | `3.0697105304075665` | `-0.034608449292981014` |
| 变步 BDF2 | `3.112871221479894` | `0.008552241779346659` |
| generalized-alpha | `3.118682720580028` | `0.014363740879480336` |

三种方法的末段反应积分除以共同 stage 场值均恢复有效系数 \(1.2=1.5\times0.8\)，验证尾值保持。新增 uniform 比较采用原 Q1 门槛 `2e-9`；原 P1/Q1 `2e-9` 与 P2 `2e-8` 门槛均未放宽。另有 7 个原 transient 夹具、14 次新增故障参考比较，只重新运行了 Python 参考，没有增加生产命令；原 9 个生产案例不计作本次本地补测。

移除环境路径后的等价复现命令为：

```bash
python -m unittest discover -s tests -p test_scalar_time_reaction_reference.py
python tests/verify_scalar_time_reaction.py --executable build/gen13-release/eonsim --mpiexec mpiexec --work build/gen13-validation/time-reaction-uniform-run1 --checks uniform
```

本地参考 unittest 实际使用 `python tests/test_scalar_time_reaction_reference.py -v`，上面的 discover 形式选择相同 9 项检查。再次执行应选择新的空 `--work` 目录。脚本在创建 evidence 和夹具前拒绝非空目录，以保留原结果。默认 `--checks all` 包含原 7 个 transient、2 个 steady 及本次 3 个 uniform，共 12 个案例；`--checks uniform` 仅执行这 3 个补充案例。

源码 [CI run 47832196145](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47832196145) 已在 `90365ad` 同树 checkout 上实际通过 111 项 Release CTest，历史复用为 0。测试补充提交的 [run 47835241332](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47835241332) 也已完成并通过：实际重跑 `scalar_time_reaction` 这 1 项 CTest，完整执行默认 12 案例/24 命令，并通过 9 项 Python reference checks；收据中的其余 110 项复用上述源码 run，合计覆盖 111 项。新 run 的 1 项执行、110 项复用与原 run 的 111 项实际执行分开记录。后续纯文档 head 的必需检查和合并状态仍需独立核实。


## 9. 适用范围与失效模式

均匀递推要求常容量、空间均匀反应、常初值及绝热零源条件；一般异质材料、非均匀反应和混合边界必须回到相应 FE 参考。它验证本次三种时间格式的实际有限步轨迹、事件 restart、尾值保持及历史项归属，不由这一组步长推断时间收敛阶，也不对所有步长承诺离散单调性。生产时钟仍使用既有事件容差，任意接近节点的逐个命中没有新增保证。此次没有新增性能、加速比、规模或多节点测量，MPI2 的小算例结果不代表扩展性资格。本节留在既有 GEN13 算法草稿内，不构成网站发布。

## 10. 参考与进一步核查

本文的标量递推、变步导数和连续指数解由所列方程直接推导；实现参考固定到具体源码提交，执行证据固定到实际 Actions run 与[精简验证档案](../../docs/research/data/fem-gen-13/README.md)。原 CI 验证 111 项 Release CTest 与 74 项 Python，补充 CI 验证新版门槛与 9 项 Python；详细的来源集合、artifact digest 和历史复用边界见该档案。未附会外部论文的精度或性能结论。

建议复核：从率方程重新消去 alpha 的 endpoint，检查同一 stage 系数同时作用于起点和端点场；将某个未来表节点改变，确认重启身份必须变化；分别计算连续指数解与有限步离散储量，解释两者的差。审核通过前，本文继续留在 `website/drafts/`。

[series]: https://github.com/saitoasukakawaii/EONSim-new/blob/a19a2a576829cf93c729ac572ad7587c52280922/include/eonsim/scalar_time_series.hpp
[material]: https://github.com/saitoasukakawaii/EONSim-new/blob/a19a2a576829cf93c729ac572ad7587c52280922/include/eonsim/scalar_material.hpp
[parser]: https://github.com/saitoasukakawaii/EONSim-new/blob/a19a2a576829cf93c729ac572ad7587c52280922/src/core/config.cpp
[plan]: https://github.com/saitoasukakawaii/EONSim-new/blob/a19a2a576829cf93c729ac572ad7587c52280922/src/physics/scalar_material_plan.cpp
[assembly]: https://github.com/saitoasukakawaii/EONSim-new/blob/a19a2a576829cf93c729ac572ad7587c52280922/src/physics/scalar_assembly.hpp
[linear]: https://github.com/saitoasukakawaii/EONSim-new/blob/a19a2a576829cf93c729ac572ad7587c52280922/src/physics/scalar2d.cpp
[quadratic]: https://github.com/saitoasukakawaii/EONSim-new/blob/a19a2a576829cf93c729ac572ad7587c52280922/src/physics/scalar_p2.cpp
[numeric]: https://github.com/saitoasukakawaii/EONSim-new/blob/8be34057b8945bf4cdd4f828b8d2a09d2d7c992a/tests/verify_scalar_time_reaction.py
[restart]: https://github.com/saitoasukakawaii/EONSim-new/blob/90365ad85baab0ebf9d0dd77221bd5356406906b/tests/verify_scalar_time_reaction_restart.py

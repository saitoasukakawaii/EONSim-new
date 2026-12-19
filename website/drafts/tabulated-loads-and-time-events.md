---
title: "算法说明：时序载荷、事件与时间离散"
description: "说明连续分段线性载荷如何进入现有有限元时间算子，以及事件命中、端点约束、不可变样本和完整重启身份的关系。"
contentStatus: draft
algorithm: "Continuous piecewise-linear scalar loads with existing time events"
sourceReferences:
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/e369ad53b25b17967d00f0a3b9ca6999e37da7ea/include/eonsim/config.hpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/e369ad53b25b17967d00f0a3b9ca6999e37da7ea/src/core/config.cpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/e369ad53b25b17967d00f0a3b9ca6999e37da7ea/include/eonsim/time_step.hpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/e369ad53b25b17967d00f0a3b9ca6999e37da7ea/include/eonsim/time_integration.hpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/15dea3e93bb9ab286ad62056c371a2c5521a52a3/tests/verify_scalar_time_series.py"
eonsimCommit: "e369ad53b25b17967d00f0a3b9ca6999e37da7ea"
---

# 算法说明：时序载荷、事件与时间离散

学习目标：把已知载荷的时间插值、数值方法的求值时间和已接受状态的历史分开理解。本文沿 algorithm-note 模板，从方程推导说明 FEM-GEN-12 的有限增量，源码、执行证据与性能声明分别列出。读者需了解有限元弱式和一阶时间积分。

## 1. 问题定义

现有标量求解器在固定二维域上处理

\[
c(x,y)\dot u-\nabla\cdot(K(x,y)\nabla u)+r(x,y)u=f(x,y,t).
\]

K、c、r 以及 Robin 系数沿用已支持的静态定律，未知场仍为 P1/Q1、共形混合空间或直边 Tri3/P2。已知源项和边界值原本可写为空间多项式乘指数时间因子。连续升载、卸载和末值保持更适合直接给出若干时间样本；本增量增加这种输入，不增加有限元场的次数或新的时间方法。[函数类型][function]和[配置解析器][parser]定义其实际范围。

区域体源由已合并的 FEM-GEN-11 `source_regions` 选择：未覆盖单元回退全局 source，选择与材料区域映射独立。GEN12 允许这些函数分别带自己的时序表，也允许表和原指数函数同时出现在不同配置项中。这里的区域分界仍只选择体源，不产生界面载荷。

## 2. 数学定义

一份输入函数写作

\[
p(x,y,t)=P(x,y)T(t),\qquad
P=\sum_{i+j\le 3}a_{ij}x^iy^j.
\]

P 使用原六项或十项系数次序；六项形式省去三次项。x、y 是物理坐标，时间样本与 dt 使用同一单位。可将 T 约定为无量纲，此时若 p 的单位为 U、坐标单位为 L，则系数 aij 的单位为 U/L^(i+j)。输入程序不负责单位换算。

设表有 m≥2 个有限样本 `(τj,vj)`，要求 `τ0=0`，其后时间严格递增。对 `τj<t<τj+1`，定义

\[
\theta=\frac{t-\tau_j}{\tau_{j+1}-\tau_j},\qquad
T(t)=(1-\theta)v_j+\theta v_{j+1}.
\]

精确 knot 直接取对应样本，最后 knot 之后保持末值；求值器在首点之前同样取首值，但当前正常演化从 t=0 开始。因子允许正、零、负，表连续且斜率可跳变。重复时刻非法，因此不能借两份同时间样本表达载荷跳跃。

```yaml
source:
  polynomial: [1, 0, 0, 0, 0, 0]
  time_series: [[0, 0], [0.07, 2], [0.19, -1], [0.23, 0.5]]
```

`polynomial` 必填；`time_series` 与显式 `rate` 键互斥，包括 `rate: 0`。没有表时仍使用 `exp(rate*t)`，不改变原空间乘加次序。initial 接受同一格式，但只在 t=0 使用首值。完整配置、严格输入规则和可运行 mixed 案例见[输入文档](../../docs/development/SCALAR_2D.md#连续分段线性时序载荷fem-gen-12)。

## 3. 算法步骤

1. 解析并验证表的行数、每行两项、有限性和时间顺序，将新增时间和值的 signed zero 规范化。样本存为共享不可变对象。
2. 解析区域与边界，保留原单元、外边及材料准备。瞬态把所有已配置 source、source_regions 和边界表中满足 `0<t<final_time` 的 knots 与显式 events 合并、排序并精确去重；不收集 initial 的未来 knots。
3. TimeStepper 依原规则截断候选步以命中事件。体源与自然边界按共同 stage 时刻评价，Dirichlet 先在端点评价，再由既有 lifting 映射到 stage。
4. 求解候选场并执行原验收。失败不推进表或提交历史；可重试的线性失败缩步后重新取值，输入求值溢出则同步报错，不转成重试。
5. 接受后提交字段和时钟。如果时钟在事件上，清除 BDF2/alpha 的历史就绪状态，使下一步用 BE 启动。
6. 保存检查点时记录完整配置身份和原时间历史；恢复时先验证身份，再使用原字段与历史。表没有游标或额外 checkpoint dataset。[时钟][clock]与[两个驱动][linear]保留这些责任边界。

未被实际单元使用的默认 source 也提供事件。这个选择使事件集合由完整输入决定，不依赖某个 rank 的局部支撑。最后 knot 若处在终时之前，也作为进入常值尾段的事件；终时和未来 knots 不自动加入本次时钟。

## 4. 关键推导

### 4.1 时间因子只进入已知载荷

对满足齐次本质约束的检验函数，采用外向 conormal 约定

\[
\boldsymbol n^T K\nabla u=g_N,\qquad
\boldsymbol n^T K\nabla u+\alpha u=g_R.
\]

空间离散后，未消元系统为

\[
M_c\dot{\boldsymbol u}+A\boldsymbol u=\boldsymbol b(t),
\quad A=K_h+R_h+B_R.
\]

体载荷为 `bi=∫Ω Ni f`，自然边界载荷为 `∫ΓN Ni gN+∫ΓR Ni gR`。固定 t 时，T 是空间常量，不提高原多项式的空间次数，因此不需要修改现有体/边积分规则。Robin value 已是完整 gR，不能再乘 α 或 K。静态容量质量项和 Robin 矩阵不会因为 value 带表而成为时变材料。

### 4.2 求值时间与端点约束

令 h 是候选实际步长。BE/BDF2 的载荷在 `tn+h` 评价。变步 BDF2 记 `η=h/hprev`，原导数映射为

\[
\dot{\boldsymbol u}_{n+1}
=\frac{\boldsymbol u_{n+1}-\boldsymbol u_{\rm ref}}{q},\qquad
q=\frac{h(1+\eta)}{1+2\eta},\qquad
\boldsymbol u_{\rm ref}=\boldsymbol u_n+
\frac{\eta^2}{1+2\eta}(\boldsymbol u_n-\boldsymbol u_{n-1}).
\]

没有可用前步历史时，`q=h`、`uref=un`，即 BE。载荷表不改变这些系数。

generalized-alpha 沿用仓库的新时刻权重定义：

\[
t_f=t_n+\alpha_f h,\qquad
\boldsymbol u_f=(1-\alpha_f)\boldsymbol u_n+
\alpha_f\boldsymbol u_{n+1}.
\]

源和自然边界直接评价 `p(x,y,tf)`。Dirichlet 则先给出端点 `gD(tn+h)`，再施加 stage 约束 `(1−αf)un,D+αf gD(tn+h)`，求解后恢复端点场。初次或事件后无就绪历史时，该方法也先走 BE。这里复用[既有导数映射][integration]，没有引入新的时间格式或准确阶证明。

表在 knot 上连续，但斜率发生变化。步长命中 knot 后重新启动历史，使下一段使用当前已接受状态；这是一项明确的实现契约，不能仅凭载荷连续就略去事件，也不能由它推断整体任意阶精度。事件容差还限制极近 knots 的独立命中，见第 9 节。

### 4.3 连续储量与有限步长结果是两个参照

在静态 c、纯 Neumann 边界下，用常数检验函数得到

\[
\frac{d}{dt}\int_\Omega cu\,d\Omega
=\int_\Omega f\,d\Omega+\int_{\partial\Omega}g_N\,ds
-\int_\Omega ru\,d\Omega.
\]

完整示例在单位方形取 c=1、r=0、初值2、四边绝热和上述均匀源。连续解保持空间常量，因此

\[
E(t)=u(t)=2+\int_0^tT(s)\,ds,
\quad E(0.32)=2+0.07+0.06-0.01+0.045=2.165.
\]

每段线性 T 的积分可由梯形面积独立计算。不过 BE 第一步 h=0.04 使用端点 `T(0.04)=8/7`，增量是 `hT=8/175`；连续增量为它的一半。后续 BDF2 和事件后的 BE 也应按各自离散方程验证，不能把 2.165 当作有限步长精确结果。实际例子的离散末值约为 2.19411111111111，第 8 节分别报告这两种误差。

## 5. 数据结构与并行映射

`ScalarTimeSeries` 是时间/因子二元数组的 vector，`ScalarFunction` 持有 `shared_ptr<const ScalarTimeSeries>`。配置、解析后的区域图和 `ScalarMaterialPlan::cell_sources` 中的函数副本共享只读样本；每单元仍有原函数选择副本，但不深复制整张表。没有随试算时间移动的可变索引，拒绝与恢复因而无需回滚表状态。[定义][function]保留在配置层，载荷积分仍使用原局部数据与 owned/ghost 映射。

区间查找使用二分搜索。异号端值的插值采用加权和，避免有限异号端值的 `b−a` 产生无穷大；同号分支使用差值并保持区间界限。精确 knot、首端和常值尾段直接返回样本。这个保护仅涉及时间因子：有限的 P 和 T 相乘仍可能溢出，原本地求值阶段会同步错误，再结束所有 rank 的当前路径。

表内不增加 MPI 通信。区域存在性与错误同步沿用已有顺序；不能先让某个 rank 独自抛出，再让其他 rank 进入下一 collective。单 rank 源区溢出的执行证据专门覆盖了这个边界。

## 6. EONSim 实现

生产实现固定于 `e369ad53b25b17967d00f0a3b9ca6999e37da7ea`，测试与示例版本固定于 `15dea3e93bb9ab286ad62056c371a2c5521a52a3`。

| 文件与入口 | 职责 |
|---|---|
| `include/eonsim/config.hpp`，`ScalarFunction::time_factor/evaluate` | 共享样本、区间查找、稳定插值、旧指数路径 |
| `src/core/config.cpp`，标量函数解析及事件收集 | 严格表格式、rate 互斥、时间零规范化、有效事件并集 |
| `src/physics/scalar2d.cpp` / `scalar_p2.cpp` | 新配置身份；沿用原 stage/endpoint 求值与接受逻辑 |
| `include/eonsim/time_step.hpp` / `time_integration.hpp` | 已有事件容差、BE/BDF2/alpha 映射与历史协议 |

任意配置函数含表时，使用最高优先级 `scalar2d-time-series-v1-` 或 `scalar-p2-time-series-v1-`。每份函数编码十个空间系数、rate、样本数和完整样本；无表函数写零样本数。区域源数量即使为零也写入，再编码规范 tag、完整边界和默认/区域 K/c/r。时间参数、有效 events、step_sizes、网格及 P2 精确整数空间身份继续参与。[两个签名实现][quadratic]没有以网格采样值替代输入定义。

initial 的未来样本、未使用默认源及终时之外的 knots 也参与身份，因为改变它们仍是在改变配置。所有函数都无表时，保留 GEN11 及更早签名域与原参数次序，不添加新样本字段；数据集和同 rank/同分区恢复要求不变。

## 7. 复杂度和性能影响

对长度 m 的一张表，解析检查为 O(m)，每次内部时刻求值的二分搜索为 O(log m)，首尾保持为 O(1)。设所有配置表合计 S 个样本、候选事件 E 个，表数据占 O(S)，事件排序为 O(E log E)；原 per-cell 函数选择仍占 O(Ncell)。共享不可变表使样本存储不随采用它的单元数重复增长。

这描述数据结构的量级，不是实际性能结论。当前没有逐 stage 的时间因子预计算，没有测量二分搜索成本、引用计数开销、峰值内存或加速比，也没有新增强/弱扩展性资格。

## 8. 验证策略与已执行证据

本地来源使用锁定 PETSc 3.23.7 Release，生产代码在验证期间未变化。原始命令、输入/二进制摘要、输出与拒绝原因统一归档在 [GEN12 验证记录](../../docs/research/data/fem-gen-12/validation.json)；这里只列支持本文结论的范围。

| 已执行检查 | 观察与范围 |
|---|---|
| 独立数值 gate，10 场景/20 条应用命令 | 覆盖 P1/Q1/混合/P2、MPI1/2、BE/BDF2/alpha、稳态 t=0、区域混合时间函数、绝热储量及尾值保持；1,680 个瞬态场/率值最大差 `4.266740738501085e-9`，位于该 P2 场景既有 `2e-8` 门槛内；362 个诊断值最大差 `1.6358026044827056e-12` |
| 参考敏感性 | 独立 GL5 与端点方程参考故意改变 stage/endpoint 或漏掉事件历史重启，结果与正确参考可区分；没有复用生产插值函数生成期望 |
| 恢复 gate，106 条结果/122 条应用命令 | Q1/alpha、P2/BDF2 的原写法/规范等价写法及 initial-only 共 6 次恢复，字段/历史全零差；100 次输入、身份及溢出拒绝，另有两条单 rank 溢出 collective 核验记录 |
| GEN11 跨版本，2 代表族/22 条命令 | 4 次双向恢复；430 个快照、172 个末场、220 个历史值，以及 20 对 dataset 的 132 个值全零差；只证明所列无表代表族 |
| 实际 mixed 示例，MPI2 | 16 Tri3、8 Quad4、25 点、9 个接受端点；225 个场值对最大差 `3.0824232055692846e-11`，独立储量平衡最大差 `2.1760371282653068e-14` |

示例末步日志 E 为 `2.1941111111111136`，独立离散递推为 `2.1941111111111105`，连续解析值为 2.165。前两者之差核验实现，后者与有限步长结果之差反映时间离散。日志中 FE 梯度重建的边界通量也不能代替给定自然载荷的弱式储量关系。

`runtime_mpi` 与 `scalar_time_series_oracles` 两个不同 CTest 已通过。C++ 极值检查首次采用过严的精确等号失败，随后改为有舍入量级依据的误差界；生产未改，原失败保留在记录中。该修正不能写成首次全部通过，也不支持性能结论。

复现两个新应用 gate，从仓库根目录、已恢复依赖的环境运行；替换实际 binary 位置并为新运行选择独立输出目录：

```sh
python tests/verify_scalar_time_series.py --executable build/gen12-release/eonsim --mpiexec mpiexec --work build/recheck-time-series
python tests/verify_scalar_time_series_restart.py --executable build/gen12-release/eonsim --mpiexec mpiexec --work build/recheck-time-series-restart
```

[数值脚本][numeric-test]与[恢复脚本][restart-test]固定到测试提交。远端 CI、最终文档检查及合并状态应读取归档和 [PR #107](https://github.com/saitoasukakawaii/EONSim-new/pull/107)，不将本地证据冒充远端结果。

## 9. 适用范围与失效模式

- **连续且可分离的数据。** 每份函数只有一个 `P(x,y)*T(t)`；不表达载荷跳跃、周期延拓、任意表达式或一般空间时间不可分离函数。不同区域和边界可以各有一张表。
- **既有事件容差。** TimeStepper 用 `32*epsilon*final_time` 判断接近事件；任意接近的不同 knots 不保证分别命中。严格递增输入检查与时钟的浮点命中能力是两项约束。
- **完整配置的恢复。** 未来 knots 即使未参与本次求值也有身份。延长 steps 若使未来 knot 进入有效事件集合，会改变签名并拒绝旧 checkpoint；本增量不承诺任意延长终时后的恢复兼容。
- **输入错误与数值重试。** 有限样本不保证空间求值或乘积有限。此类错误同步后终止，不消耗缩步重试来掩盖非法数据。
- **验收边界。** 没有时变 K/c/r/Robin coefficient、材料历史、新网格拓扑、新场空间、新积分规则或新的时间收敛阶证明；现有小规模 MPI1/2 结果不代表多节点性能资格。

审阅时可检查三件事：把示例第一步的端点载荷换成区间平均会怎样改变离散递推；为什么 initial 的未来样本改变身份却不生成事件；一个末时之外的 knot 在延长运行后为何同时影响事件和恢复条件。它们分别检验时间方程、初态语义和完整配置身份，不能只看最终图像判断正确性。

源码 CI [run 47819882194](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47819882194) 已实际通过 109/109 Release CTest 与 73/73 Python；六路 109 项测试名和实际 checkout 同源 tree 已核对，0 数值失败/跳过/超时/历史复用。新增数值与恢复 gate 在远端完整通过 10 场景/20 命令及 106 记录/122 命令。公开证据见 [CI 核验摘要](../../docs/research/data/fem-gen-12/ci-source/audit-summary.json)。本地完整运行日志留存本地，公开归档为结构化结果与公开 CI 证据；该段不代替最终文档的真实网站构建与草稿隔离检查。

## 10. 参考与定位

本文的弱式、线性插值和均匀储量公式由已写出的方程直接推导；实现约定以固定源码为准，不引入未经核验的外部文献。验证仅引用实际执行记录，性能没有测量数据。

- [ScalarFunction 类型与求值][function]：`ScalarTimeSeries`、`time_factor`、`evaluate`。
- [输入解析与事件收集][parser]：标量函数的严格键集合、样本检查及最终事件并集。
- [P1/Q1 驱动][linear]、[P2 驱动][quadratic]：签名选择、stage/endpoint、接受后事件历史处理。
- [TimeStepper][clock]、[时间导数映射][integration]：事件容差、步长截断、BDF2 和 alpha 的已有定义。
- [独立数值 gate][numeric-test]、[恢复与拒绝 gate][restart-test]、[归档](../../docs/research/data/fem-gen-12/validation.json)：可复核的测试输入、参考与执行证据。

[function]: https://github.com/saitoasukakawaii/EONSim-new/blob/e369ad53b25b17967d00f0a3b9ca6999e37da7ea/include/eonsim/config.hpp
[parser]: https://github.com/saitoasukakawaii/EONSim-new/blob/e369ad53b25b17967d00f0a3b9ca6999e37da7ea/src/core/config.cpp
[linear]: https://github.com/saitoasukakawaii/EONSim-new/blob/e369ad53b25b17967d00f0a3b9ca6999e37da7ea/src/physics/scalar2d.cpp
[quadratic]: https://github.com/saitoasukakawaii/EONSim-new/blob/e369ad53b25b17967d00f0a3b9ca6999e37da7ea/src/physics/scalar_p2.cpp
[clock]: https://github.com/saitoasukakawaii/EONSim-new/blob/e369ad53b25b17967d00f0a3b9ca6999e37da7ea/include/eonsim/time_step.hpp
[integration]: https://github.com/saitoasukakawaii/EONSim-new/blob/e369ad53b25b17967d00f0a3b9ca6999e37da7ea/include/eonsim/time_integration.hpp
[numeric-test]: https://github.com/saitoasukakawaii/EONSim-new/blob/15dea3e93bb9ab286ad62056c371a2c5521a52a3/tests/verify_scalar_time_series.py
[restart-test]: https://github.com/saitoasukakawaii/EONSim-new/blob/15dea3e93bb9ab286ad62056c371a2c5521a52a3/tests/verify_scalar_time_series_restart.py

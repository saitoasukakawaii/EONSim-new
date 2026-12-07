---
title: "算法说明：仿射 Robin 边迹、定解与离散换热平衡"
description: "从闭边正性和弱式推导静态仿射 Robin 项，区分边界交换、重构梯度通量与时间历史，并记录独立参考和恢复身份的实际证据。"
contentStatus: draft
algorithm: "Static physical-XY affine Robin traces for P1/Q1/P2"
sourceReferences:
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/f25ed2da38282a302aac3b7beb47345913dcfac9/include/eonsim/scalar_material.hpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/f25ed2da38282a302aac3b7beb47345913dcfac9/src/physics/scalar_assembly.cpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/208f302b33c5c9ed89401b045e737b44aa6fe71d/tests/verify_scalar_affine_robin.py"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/208f302b33c5c9ed89401b045e737b44aa6fe71d/tests/test_scalar_affine_robin_reference.py"
eonsimCommit: "208f302b33c5c9ed89401b045e737b44aa6fe71d"
---

# 算法说明：仿射 Robin 边迹、定解与离散换热平衡

学习目标：理解边界系数应在哪个支撑上检查、空间变化的 Robin 项怎样进入有限元矩阵与制造解，以及怎样从实际输出区分弱式交换平衡和梯度通量诊断。适合了解有限元弱式、时间离散和 MPI 单元所有权的读者。本稿采用 algorithm-note 模板；理论结论给出推导，代码和测试引用固定提交，运行结果来自实际收据，性能未测量。

## 1. 问题定义

在固定连通二维域上求解

\[
c\dot u-\nabla\!\cdot(K\nabla u)+ru=f,
\]

并在选定的外边 ΓR 上规定

\[
\boldsymbol n^T K\nabla u+\alpha(x,y)u=g_R,
\qquad \alpha(x,y)=a_0+a_x x+a_y y.
\]

x、y 为物理 XY 坐标，n 为外法向。K、c、r 沿用已有的静态材料能力；本次只把 Robin 的正有限常量扩展为静态仿射函数。α 的量纲是 K 除以长度，ax、ay 的量纲是 α 除以长度；所有输入须使用自洽单位。

同一 `coefficient` 可使用正数或严格映射，例如

```yaml
- region: right
  type: robin
  coefficient: {constant: 2, gradient: [0.5, 1.25]}
  value: {polynomial: [7, 2.5, 5.25, 0.5, 2.25, 2.5]}
```

`value` 已是完整的 gR，不能再乘一次 α 或 K。支持空间为原有 Tri3/P1、Quad4/Q1、相容的 P1/Q1 混合网格与直边 Tri3/P2。`coefficient` 只允许用于 Robin 边；Neumann 的内部零哨兵没有变成用户可输入的零 Robin 系数。[解析器][config]和[系数类型][material]给出精确输入边界。

## 2. 数学定义：正性只约束实际 Robin 边

### 2.1 非正截距可以合法

α 在实际闭 Robin 边上必须严格正且有限。若 ax、ay 全为零，a0 就是实际常量，必须为正。若梯度非零，物理原点可能不在该边上，因此截距 a0 可以非正。

实际数值测试使用平移域 `[2,3]×[1,2]`，仅右边 `x=3` 为 Robin，并指定

\[
\alpha=-3+x+\tfrac12y.
\]

该 Robin 边两个端点的系数为 1/2 和 1；域内左下角 `(2,1)` 的系数为 -1/2，但那里不属于该 Robin 支撑。这是合法输入，不能把体材料的全单元正性检查搬到边界系数上。[平移支撑场景][numerical]验证了这一区别。

### 2.2 两端点为什么足够

对直边参数化 `x(t)=(1-t)x0+t*x1`、`0≤t≤1`，物理仿射函数满足

\[
\alpha(\boldsymbol x(t))=(1-t)\alpha(\boldsymbol x_0)+t\alpha(\boldsymbol x_1).
\]

两端点严格正便覆盖整条闭边。P2 在这里仍使用直边几何；它改变场的三节点二次边迹，不改变上面的几何凸组合。P2 场基函数局部取负，也不使这个几何论证失效。

程序仍逐边积分点复查有限性与正性，因为有限系数在浮点物理坐标求值时可能溢出。相反，只检查内部 Gauss 点会漏掉零或负端点。当前契约选择闭边严格正，零端点也被拒绝；这是一项明确的支持范围，不等价于宣称所有允许零端点的连续 Robin 问题都不适定。[准备阶段][assembly]与[端点拒绝测试][restart]共同落实该范围。

## 3. 算法步骤

1. **解析边界定律。** 读取正数或 `{constant, gradient: [ax, ay]}`，检查有限性、严格键集合和形状，规范 signed zero。全零梯度走旧常量验证与求值路径。
2. **准备边迹。** 为每条外边保留相邻单元、端点、DoF 和原四个积分点。只对 Robin 边检查两端点和积分点 α，并缓存四个点值；Dirichlet/Neumann 沿用内部零哨兵。
3. **同步错误再进入 collective。** 边支撑求值位于原 geometry `local_stage`。所有 rank 完成本地错误同步后，再检查配置标签的全局存在性；本地没有该 Robin 边的 rank 不能改变调用顺序。
4. **评价当前阶段。** `natural(edge, point, Kq, alpha_q)` 与边矩阵消费同一个缓存 αq。显式载荷直接使用 gR；制造解使用 `n·Kq·grad(u)+alpha_q*u`。
5. **求解并接受。** 试算贡献检查成功后才插入 PETSc，保留现有本质边界 lifting、时间映射、状态提交与 checkpoint 协议。输入或边支撑失败不发布字段、检查点或新的接受状态。

这些步骤由 [`ScalarRobinCoefficient2D`][material]、[`prepare_scalar_assembly`][assembly]与[`evaluate_scalar_assembly`][assembly-kernel]完成。没有新增边界状态变量，也没有新增积分点通信。

## 4. 关键推导

### 4.1 Robin 矩阵只乘当前阶段场

对本质边界上为零的检验函数 v，弱式包含

\[
\begin{aligned}
&\int_\Omega cv\dot u+\nabla v^TK\nabla u+rvu\,d\Omega
+\int_{\Gamma_R}\alpha vu\,d\Gamma\\
&\qquad=\int_\Omega vf\,d\Omega
+\int_{\Gamma_N}vg_N\,d\Gamma
+\int_{\Gamma_R}vg_R\,d\Gamma.
\end{aligned}
\]

所以边矩阵与载荷分别是

\[
B^e_{ij}=\int_{\Gamma_e}\alpha N_iN_j\,d\Gamma,
\qquad \ell^e_i=\int_{\Gamma_e}g_RN_i\,d\Gamma.
\]

α 是边界乘法系数，不产生 `grad(alpha)` 项。共享阶段方程可写成

\[
\left(A_K+R+B_\alpha+M_c/q\right)U_{\rm stage}
=F_{\rm stage}+(M_c/q)U_{\rm reference},
\]

其中 q 和 reference 来自原时间方法。Robin 项不增加容量历史载荷，不能额外加入 `B_alpha*U_reference`，也不需要保存 α 加权的历史场。

将 generalized-alpha 的阶段方程改写为端点方程时，阶段插值会产生包含旧 U 的空间算子项；这是原时间映射的代数结果，不是新边界历史。BDF2 继续保存 u 的历史，generalized-alpha 继续保存 u 的算法率。[共享装配][assembly-kernel]以及[P1/Q1][driver-linear]、[P2][driver-p2]驱动保留这些语义。

### 4.2 中心 α 对 P1 边矩阵通常也不精确

设边长为 L，两端点系数分别为 a、b。对 P1 边迹 `N0=1-t`、`N1=t` 精确积分可得

\[
B_{P1}=\frac{L}{12}
\begin{pmatrix}3a+b&a+b\\a+b&a+3b\end{pmatrix}.
\]

若把 α 固定为中心值 `(a+b)/2`，两个对角项会分别变成 `L*2(a+b)/12`。其误差为对角上的 `L(a-b)/12` 和 `L(b-a)/12`，只在 a=b 时消失。P1 的场值沿边变化，不能套用“P1 三角形扩散梯度恒定、仿射 K 的重心平均精确”的结论。

P2 边迹按端点、端点、中点顺序为

\[
N_0=1-3t+2t^2,\quad N_1=-t+2t^2,\quad N_2=4t(1-t).
\]

此时 αNiNj 的次数最高为 5。实际生产使用原四点边 Gauss，独立参考使用五点规则，再以 `Fraction` 精确积分校验每个矩阵和载荷条目。反向边采用排列 `[1,0]` 或 `[1,0,2]` 后应给出同一物理矩阵；参考测试也检查了这个关系。[有理边参考][rational]使用长度为 5 的斜边 `(2,1)→(5,5)`，避免只在水平／竖直单位边上验证物理坐标。

### 4.3 制造解必须把 α 点值用于完整 gR

取 `K=[[3,1],[1,2]]`、`c=2`、`r=1/2` 和

\[
u=(1+x+2y)e^{-t}.
\]

体源为 `f=-(3/2)(1+x+2y)e^{-t}`。右侧 α 为 `2+x/2+5y/4`，完整 Robin 数据为

\[
g_R=\left(7+\tfrac52x+\tfrac{21}{4}y+\tfrac12x^2
+\tfrac94xy+\tfrac52y^2\right)e^{-t}.
\]

该表达式仍能由现有二次 `ScalarFunction` 描述，因此可以对照显式输入与内置 affine MMS。若改用 quadratic MMS，αu 在边上可能是三次函数；独立参考直接积分它，不把它截断成二次显式数据。[有理源项／载荷检查][rational]与[端到端双路径比较][numerical]分别验证公式和实际求解路径。

### 4.4 一条正 Robin 边如何约束常数模态

考虑连通域上的稳态齐次差解 w，无本质边界且其余边为齐次 Neumann。其能量为

\[
\int_\Omega\nabla w^TK\nabla w+rw^2\,d\Omega
+\int_{\Gamma_R}\alpha w^2\,d\Gamma.
\]

SPD 扩散使零能量的 w 为常数；只要有一段正长度的 Robin 边且 α>0，该常数必须为零。因而同一边只属于一个 rank，并不意味着另一个 rank 应使用纯 Neumann 零空间。程序在共享配置与全局标签存在性检查下作一致决定；数值测试从实际输出核实边的唯一拥有者及两个 rank 均有单元。[单 rank Robin 正对照][numerical]不依赖每个 rank 都持有 Robin 边。

### 4.5 弱式换热平衡与梯度通量是不同诊断

在**没有 Dirichlet 边界**时，v=1 是合法检验函数，因此有

\[
\frac{d}{dt}\int_\Omega cu\,d\Omega
+\int_\Omega ru\,d\Omega
+\int_{\Gamma_R}\alpha u\,d\Gamma
=\int_\Omega f\,d\Omega
+\int_{\Gamma_N}g_N\,d\Gamma
+\int_{\Gamma_R}g_R\,d\Gamma.
\]

离散检查必须使用该时间方法的阶段场与容量率，而非把端点场直接代入所有项。本轮从真实接受场／算法率重构阶段值，以独立 GL5 边迹计算 `∫alpha*u`，并分别积分容量率、反应汇、体源和给定自然载荷。

现有 `stage_boundary_flux` 则积分输出 FE 梯度形成的 `n·K·grad(u_h)`。自然边界由弱式施加，一般有限网格上的梯度迹不逐点等于 `g_R-alpha*u_h`。因此 `stage_flux_balance` 不必等于上述弱式交换平衡，也不能用它替代后者。含 Dirichlet 边界时，还不能直接使用上式而漏掉约束反力／相应通量。

这个区别在实际全自然 generalized-alpha 场景中可见：四个接受步的弱式交换平衡最大绝对值为 `1.2878587085651816e-14`；对应重构梯度诊断最大绝对值约为 `1.07646665313188e-3`。两组数均保留，没有以修改门槛让它们“相等”。[输出阶段重构][numerical]与[验证收据](../../docs/research/data/fem-gen-09/validation.json)记录了每一项。

## 5. 数据结构、并行与完整恢复身份

`ScalarBoundary` 持有 `ScalarRobinCoefficient2D`，`ScalarAssemblyBoundary::robin_coefficients` 保存四个静态点值。默认构造的零哨兵只服务非 Robin 边；显式常量构造必须正有限。端点／积分点失败沿原 geometry 错误边界传播，不在可能抛错的局部回调中增加 MPI collective。[类型][material]、[准备][assembly]与[缓存消费][assembly-kernel]维持这一分工。

任一 Robin 梯度非零时，启用 `scalar2d-affine-robin-v1-` 或 `scalar-p2-affine-robin-v1-`，优先于仿射扩散域。边界数量、规范 tag、类型、完整 `(a0,ax,ay)`、载荷多项式和时间率均进入身份；K/c/r 的全部默认值和排序区域定律也完整保留，包括没有被实际单元使用的默认值。[两类驱动的身份构造][driver-linear]、[P2 空间身份][driver-p2]继续使用现有 checkpoint 格式。

身份描述配置定律，不只描述当前边上的采样。例如右边 x=1 上，把 a0 增加 δ、ax 减少 δ，会保持整条边的 α 不变，但配置中的物理 XY 定律已经改变。恢复 gate 显式确认边迹差为零后，仍要求这项配置变化被拒绝。[同迹、不同定律测试][restart]使这一策略可检查。

所有 Robin 梯度为零时，正标量与零梯度映射保留原常量算术及七类旧身份路径：uniform、material、capacity、reaction、affine-capacity、affine-reaction、affine-diffusion。名称／数字 tag、边界输入顺序及 signed zero 经规范化后等价。这里的七域兼容由同一候选二进制分别检查；跨 GEN08/GEN09 只运行 Q1 affine-diffusion 和 P2 uniform 两个代表，不能把后者称为七域全部跨版本验证。

## 6. EONSim 实现与来源

生产代码首先上传于 `f25ed2da38282a302aac3b7beb47345913dcfac9`；完整测试、示例与选测提交为 `208f302b33c5c9ed89401b045e737b44aa6fe71d`。本文生产链接固定前者，测试与示例链接固定后者。

| 文件与入口 | 对应责任 |
|---|---|
| [scalar_material.hpp][material] / `ScalarRobinCoefficient2D` | 三系数定律、常量正性、非 Robin 零哨兵 |
| [config.cpp][config] / `scalar_robin_coefficient` | 严格新旧输入、错误前缀、边界类型限制 |
| [scalar_assembly.cpp][assembly] / `prepare_scalar_assembly` | 实际闭边校验、四点缓存、共同错误边界 |
| [scalar_assembly.hpp][assembly-kernel] / `evaluate_scalar_assembly` | 同一 αq 进入边矩阵和自然载荷回调 |
| [scalar2d.cpp][driver-linear]、[scalar_p2.cpp][driver-p2] | MMS、既有时间协议、完整身份与旧域回退 |
| [verify_scalar_affine_robin.py][numerical]、[有理参考][rational] | 独立边矩阵／载荷、时间轨迹、实际输出交换平衡 |
| [verify_scalar_affine_robin_restart.py][restart] | 同迹身份、七域规范化、单 rank 端点失败与 GEN08 双向探针 |
| [affine_robin.yaml][example] | 可运行 mixed 补丁和两种仿射 Robin 定律 |

## 7. 复杂度和性能影响

固定边迹阶数和原积分规则下，准备与边装配随本地外边数线性增长。每条外边 trace 缓存四个 double 的 α 点值，定律保存三个系数；无新全局场收集、时间状态或 checkpoint dataset。这是源码结构的描述。本轮没有 timing、峰值内存、线程或多节点扩展测量，不作性能提升声明。

## 8. 实际验证与证据边界

本地验证日期为 2026-12-07，使用锁定 PETSc 3.23.7 Release、每 rank 单线程和 1/2 rank 小网格。候选二进制 SHA256 为 `406445d4108b081e005e7224d088e36a779b77d883c00e10883ce615df6dfb1c`。精确 argv、日志摘要、来源提交、补跑范围及失败记录见 [GEN09 归档](../../docs/research/data/fem-gen-09/validation.json)。下列 Python gate 直接运行，不重复计为本地 CTest。

### 8.1 独立参考与数值结果

新参考把既有 Python oracle 中的自然边矩阵／载荷清零，只复用未改变的体积分、稠密求解、端点时间方程与输出读取，再独立加入 GL5 边矩阵和完整 g 载荷。测试没有调用生产边界 kernel。四项 `Fraction` 检查进一步校验 P1/P2 的矩阵、载荷、反向边、显式 affine MMS 数据和 quadratic MMS 的边载荷。[数值实现][numerical]与[精确参考][rational]分开承担这两层验证。

目标集合为 12 场景：8 个瞬态场景共 32 接受步，以及 mixed 稳态、平移支撑、P1/P2 单 rank Robin 两个稳态场景。瞬态覆盖 P1 BE、Q1 generalized-alpha、P2 BDF2、非零 Dirichlet 与时间载荷、MPI1/2、显式／MMS 对照和全自然交换平衡。

| 比较对象 | 实测结果 |
|---|---|
| 四项有理参考 | 首次 4/4 通过，后续只改分区夹具，没有重跑局部参考 |
| 场值／算法率与稳态参考 | 724 个标量比较，最大差 `3.2473357336471054e-11`；其中瞬态 588、稳态解析场 68、稳态稠密参考 68 |
| 必需输出诊断 | 144 项，最大差 `1.6009416015094757e-12`；瞬态 132、稳态 12，缺少必需键即失败；P2 仍只检查已有 integral |
| 阶段 Robin 交换 | 32 项实际边迹重构与参考比较，最大差 `3.8898662069186685e-11` |
| P1 MPI1/2 | 36 对，最大差 `1.3322676295501878e-15` |
| Q1／P2 显式与 MMS | 分别 72／100 对，最大差 `2.0961010704922955e-13`／`1.3322676295501878e-15`；加上 P1 MPI 对照共 208 对同伴比较，未重复计入 724 |
| 错用中心 α 的参考对照 | 八场景都可分辨，轨迹最大差范围约 `0.0439–1.1422`，没有弱化 P1 边矩阵检查 |

P1/Q1 `2e-9`、P2 `2e-8` 的原场值门槛保持不变。这些是离散方程、解析补丁与恢复检查，没有新的空间／时间加密收敛阶结论。

### 8.2 首轮夹具失败与最小补跑

首轮完整数值脚本运行到第 11 个场景时，发现 `n=1` 的两个三角形都被分配给 rank 1。求解本身成功，但“两个 rank 都有单元，且只有一侧持有 Robin 边”的夹具前提不成立，断言正确地阻止了该场景计为通过。

修正仅改变两个 singleton 场景的网格构造：使用 n=2 的八个三角形，并把左上 `x=0、0.5≤y≤1` 的唯一外边标为独立 Robin tag；其余外边均为 Neumann。从实际输出再次检查两个 rank 均有单元、Robin 边只出现一次且只有一个 owner，随后验证精确常数场 u=1 的均值没有被纯 Neumann 规范化消除。

本地有效覆盖因此来自**首轮 10 个成功场景、20 条命令**与**补跑的 2 个场景、4 条命令**。首轮不合格 singleton 夹具还执行了 2 条成功的 prepare/solve 命令，它们保留在失败收据中，不进入有效覆盖的 24 条命令。本地数值实际执行总数为 26，不能把这两次调用写成一次完整的绿色运行。生产代码、积分公式、时间方程、门槛和前十个输入均未为该修正改变。[原始与补跑收据](../../docs/research/data/fem-gen-09/validation.json)保留了各自来源。

### 8.3 恢复、拒绝与 GEN08 双向探针

恢复 gate 首次完整运行通过 139 项结果、193 条命令。其中 72 条正常返回，121 条为预期拒绝：86 项身份变化、29 项语法／标签错误、6 项 rank 1 几何错误。新仿射 Robin 域四次恢复的 172 个场／率值和 92 个历史值零差；七类旧域的十四次同版恢复有 602 个场／率值和 316 个历史值，亦全零差。

端点反例仅作用于唯一 Robin 边的拥有者 rank 1：负端点、零端点和有限系数求值溢出均被共同拒绝；前两类内部 GL4／GL5 点仍为正。测试复用既有输出与 checkpoint 目的路径，确认拒绝不会覆盖旧字段、改变分区或发布新接受状态。[恢复与拒绝脚本][restart]明确检查了这些事实。

GEN08 跨版本探针另有两个代表、22 条命令和四次双向恢复，首次通过且未重跑。包含完整轨迹、部分轨迹和恢复在内的八组比较共有 602 个场／率值、230 个历史值零差；仅四次恢复子集为 258 个场／率值与 92 个历史值。另有 20 对 HDF5 dataset、132 个值以及 schema／整数元数据一致。该结果只支持所列两种跨版代表，不扩大为七域全覆盖。[双向探针来源](../../docs/research/data/fem-gen-09/validation.json)与同版结果分开归档。

### 8.4 实际 mixed 示例

[提交的示例][example]使用已有 16 个 Tri3、8 个 Quad4、25 节点的单位方形网格，MPI2，精确解 `u=1+x+2y`。右边系数为 `2+x/2+5y/4`，顶边为 `3/2+3x/4-y/4`；左边 Dirichlet、底边 Neumann。独立解析目标为

\[
\int_\Omega u=\frac52,\qquad
\int_{\Gamma_{\rm right}}\alpha u=\frac{115}{12},\qquad
\int_{\Gamma_{\rm top}}\alpha u=\frac{23}{4}.
\]

实际节点误差为 `1.0191625321454012e-11`；输出重构 `∫u=2.5000000000003832`，两个 Robin 交换积分之和为 `15.333333333326728`，解析值为 `46/3`。四侧 `n·K·grad(u_h)` 积分约为 `-5、5、-5、5`，总和 `1.4997780795056315e-11`。线性相对／绝对容差为 `1e-11`／`1e-12`。

示例 prepare 与 solve 两条命令首次成功。初次后处理误用了要求人工节点 ID 大于 `2^53` 的测试专用读取器，而提交网格使用普通整数 ID；失败记录保留。修正使用普通整数解析并继续检查原始 ID 集、唯一 owner、ghost 一致性和完整单元覆盖，只重读原输出；六个 VTU/PVTU 文件哈希保持不变，没有再次运行求解器。[示例收据](../../docs/research/data/fem-gen-09/validation.json)将求解成功与后处理修正分别记录。

### 8.5 复现入口

在仓库根目录、锁定依赖环境中，可使用下列入口；历史实际绝对 argv、最小补跑脚本和示例命令以收据为准。编写本稿未重新执行这些命令。

```sh
python -m unittest discover -s tests -p test_scalar_affine_robin_reference.py -v
python tests/verify_scalar_affine_robin.py --executable build/fem-gen-09-release/eonsim --mpiexec mpiexec --work build/fem-gen-09-release/scalar_affine_robin
python tests/verify_scalar_affine_robin_restart.py --executable build/fem-gen-09-release/eonsim --mpiexec mpiexec --work build/fem-gen-09-release/scalar_affine_robin_restart
```

上述为本地验证。固定测试提交的[源码 run 47773363736](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47773363736)随后实际通过 **102/102 项 Release 与 68 项 Python**，失败、跳过和旧数值复用均为零；最终修正后的数值脚本在该轮远端完整执行。计划与收据的 102 个名称、所有 Release 来源、合并预览 tree 和 parents 均已核验，原本地失败与补测记录继续保留。源码网站检查按路径规则跳过实际构建；最终文档 head 须另核对证据复用和完整网站/草稿隔离。最终检查及合并状态以 [PR #104](https://github.com/saitoasukakawaii/EONSim-new/pull/104) 为准，本稿仍保持未发布。

## 9. 适用范围与失效模式

实现支持固定二维空间中的静态物理 XY 仿射 Robin 系数；本轮数值验证限于已列小网格 MPI1/2。时变 α、依赖 u 的边界定律、辐射非线性、表面容量、边界独立状态、高次曲边几何、半正或负 Robin 系数没有由本次实现扩展。严格正的输入检查没有被热平衡诊断替代，也没有借本增量新增大规模、性能或多节点资格。

常见失效模式分别是：只看内部 Gauss 点而漏掉坏端点；在非 Robin 区域检验 α 而拒绝合法定律；在 MMS 中仍乘旧常量；给显式 gR 再乘 α；把 Bα 当作容量历史；根据本地边存在性误判全局零空间；以及仅以当前边迹代替完整配置身份。上述参考和拒绝测试对这些职责分别提供证据。

## 10. 来源与审阅练习

数学依据是本文的弱式、边插值和能量推导；实现依据是第 6 节固定源码，验证依据是第 8 节真实输出和[归档](../../docs/research/data/fem-gen-09/validation.json)。没有引用未经核查的外部文献。

可进一步审阅：若 α 变成二次空间函数，两端点为正为何不再足够？若 α 依赖 u，边界残量的一致切线会增加什么？如果边界有自己的容量或热惯性，为什么当前的“无新增边界历史”契约必须改变？对带 Dirichlet 边界的离散系统，怎样把约束反力加入全局交换平衡？这些问题均不属于本轮已验证能力。

[material]: https://github.com/saitoasukakawaii/EONSim-new/blob/f25ed2da38282a302aac3b7beb47345913dcfac9/include/eonsim/scalar_material.hpp
[config]: https://github.com/saitoasukakawaii/EONSim-new/blob/f25ed2da38282a302aac3b7beb47345913dcfac9/src/core/config.cpp
[assembly]: https://github.com/saitoasukakawaii/EONSim-new/blob/f25ed2da38282a302aac3b7beb47345913dcfac9/src/physics/scalar_assembly.cpp
[assembly-kernel]: https://github.com/saitoasukakawaii/EONSim-new/blob/f25ed2da38282a302aac3b7beb47345913dcfac9/src/physics/scalar_assembly.hpp
[driver-linear]: https://github.com/saitoasukakawaii/EONSim-new/blob/f25ed2da38282a302aac3b7beb47345913dcfac9/src/physics/scalar2d.cpp
[driver-p2]: https://github.com/saitoasukakawaii/EONSim-new/blob/f25ed2da38282a302aac3b7beb47345913dcfac9/src/physics/scalar_p2.cpp
[numerical]: https://github.com/saitoasukakawaii/EONSim-new/blob/208f302b33c5c9ed89401b045e737b44aa6fe71d/tests/verify_scalar_affine_robin.py
[rational]: https://github.com/saitoasukakawaii/EONSim-new/blob/208f302b33c5c9ed89401b045e737b44aa6fe71d/tests/test_scalar_affine_robin_reference.py
[restart]: https://github.com/saitoasukakawaii/EONSim-new/blob/208f302b33c5c9ed89401b045e737b44aa6fe71d/tests/verify_scalar_affine_robin_restart.py
[example]: https://github.com/saitoasukakawaii/EONSim-new/blob/208f302b33c5c9ed89401b045e737b44aa6fe71d/cases/scalar2d/affine_robin.yaml

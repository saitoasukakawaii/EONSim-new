---
title: "算法说明：三次输入数据、场次数与载荷积分"
description: "解释仿射材料和二次场如何产生三次载荷，推导既有积分规则的适用次数，并区分输入格式、有限元空间和检查点身份。"
contentStatus: draft
algorithm: "Explicit cubic scalar data on existing P1/Q1/P2 spaces"
sourceReferences:
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/6ba2d85c4ae385d8abeab9338df99f6dffe27240/include/eonsim/config.hpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/6ba2d85c4ae385d8abeab9338df99f6dffe27240/src/core/config.cpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/6ba2d85c4ae385d8abeab9338df99f6dffe27240/src/fem/scalar_element.cpp"
eonsimCommit: "6ba2d85c4ae385d8abeab9338df99f6dffe27240"
---

# 算法说明：三次输入数据、场次数与载荷积分

学习目标：理解已知数据的多项式次数为何可以高于未知场的离散次数，以及怎样判断扩展输入后是否需要改变积分规则。适合熟悉有限元形函数和弱式的读者。本稿采用 algorithm-note 模板：数学结论由下述方程与次数推导支持，实现固定到源码提交，验证与性能分别报告。

## 1. 问题定义

在固定连通二维域上，已有标量求解器处理

\[
c(x,y)\dot u-\nabla\cdot\left(K(x,y)\nabla u\right)+r(x,y)u=f(x,y,t),
\]

以及外边上的 Dirichlet、Neumann 或 Robin 条件。Robin 的符号约定为

\[
\boldsymbol n^T K\nabla u+\alpha u=g_R.
\]

其中 K、c、r 与 α 已支持各自适用支撑上的静态仿射定律，但原显式源项、初值和边界值只接受空间二次多项式。若取二次解析函数 u，则仿射 r 乘 u、仿射 α 乘 u 一般都含三次项。方程和局部积分算子已经能处理这种载荷，配置格式却无法完整表达它；FEM-GEN-10 补齐的就是这个明确缺口。[输入类型][function]与[两个求解驱动][linear]给出原有职责的延续。

## 2. 数学定义

为避免把材料与源项中的同名符号混淆，用 p 表示一份已知输入函数：

\[
p(x,y,t)=\left(\sum_{i+j\le3} a_{ij}x^iy^j\right)e^{\lambda t}.
\]

配置十项顺序固定为

\[
[a_{00},a_{10},a_{01},a_{20},a_{11},a_{02},a_{30},a_{21},a_{12},a_{03}].
\]

物理坐标原点不随单元或外边平移；rate 对应 λ，量纲为时间的倒数。若 p 的单位为 U、x/y 的单位为长度 L，则 aij 的单位为 U/L^(i+j)。源项、边界载荷与初值的 U 各由其物理含义决定，不能把同一数值数组无条件当作同一物理量。

标量输入与原六项形式继续接受；六项形式相当于后三次四项为零。六项或十项都必须完整，系数与 rate 必须有限。p 可以有正负系数，其合法性与 K 的正定性、c 的正性、r 的非负性、α 的闭边正性分开判断。[解析器][parser]没有添加任意表达式解释器或新的材料定律。

## 3. 算法步骤

1. 配置读取时区分标量、六项与十项多项式，检查字段、长度、有限性与重复键；只把新增四项中的 signed zero 规范化。
2. 保留原网格、空间、材料、边界及积分准备；已知输入函数留在配置中，不增加单元场或时间历史。
3. 在既有源项/自然边界 stage 时刻评价 p，在 Dirichlet 端点评价后执行原 lifting，在 t=0 评价初值。
4. 将体源项与自然边界值交给原局部算子；显式 Robin 值已是完整 gR，不再次乘 K 或 α。
5. 求值溢出由既有本地数据阶段同步报告。线性求解、接受/拒绝和状态提交沿用原协议。
6. 需要 checkpoint 时，以完整配置决定签名；全部三次项为零才回到旧域和旧参数序列。[P1/Q1 驱动][linear]与[P2 驱动][quadratic]分别保留其原错误诊断和时间路径。

## 4. 关键推导

### 4.1 二次解可以需要三次载荷

取单位方形、K=I、r=1+x+y，以及

\[
u=1+x^2+y^2.
\]

稳态方程要求

\[
f=-4+(1+x+y)(1+x^2+y^2)
=-3+x+y+x^2+y^2+x^3+x^2y+xy^2+y^3.
\]

右边 x=1 的外向法向量为 (1,0)。若 α=1+x+y，则

\[
g_R=2+(2+y)(2+y^2)=6+2y+2y^2+y^3.
\]

因此，给 P2 空间提供三次的 f 和 gR，与 P2 能表示这个二次 u 完全相容；它不要求将场升为 P3。[输入说明](../../docs/development/SCALAR_2D.md#三次显式输入函数fem-gen-10)给出对应配置片段。这里是方程推导，实际离散误差以验证收据为准。

### 4.2 直边积分不需要增加点数

局部源项与自然载荷分别为

\[
b_i=\int_{\Omega_e}N_i f\,d\Omega,
\qquad b_{\Gamma,i}=\int_{\Gamma_e}N_i g\,ds.
\]

直边上物理 x、y 对边参数 s 都是一次函数，所以三次 g 的边限制次数不超过 3。P1/Q1 边迹次数为 1，P2 边迹次数为 2，乘积最高为 4 或 5 次；边长 Jacobian 为常量。已有四点 Gauss-Legendre 规则的精确次数为 7，足以覆盖这些多项式。时间指数在固定求值时刻只提供空间常数因子，不增加边次数。[边积分实现][quadrature]没有因本次输入扩展而改变。

原仿射 Robin 矩阵项 αNiNj 在 P2 直边上最高也是五次。三次 g 进入右端，不应被错误地加入 α 的系数缓存，更不能把它变成质量历史。

### 4.3 三角形体积分需要计入 Duffy Jacobian

直边三角形的物理映射为仿射映射。三次 f 与 P2 形函数相乘后，在参考三角形上的总次数不超过 5。对参考单项式 r^a s^b，a+b≤5，现有 Duffy 映射为

\[
r=\xi,\qquad s=(1-\xi)\eta,\qquad dr\,ds=(1-\xi)d\xi d\eta.
\]

变换后的项为

\[
\xi^a(1-\xi)^{b+1}\eta^b.
\]

ξ 方向最高次数是 a+b+1≤6，η 方向最高次数是 b≤5，均未超过四点 Gauss 的 7 次能力。因此原 4×4 Duffy 规则足够。只数参考三角形上 Ni f 的次数、漏掉 Duffy Jacobian，会低估 ξ 方向的要求；本例虽仍有余量，也应完整计数。[体积分映射][quadrature]直接展示了该 Jacobian 因子。

### 4.4 Q1 的已知载荷与刚度必须分开判断

合法平面 Quad4 的物理坐标是参考坐标 ξ、η 的双线性函数。物理总次数不超过 3 的 f，复合该映射后每个参考轴的次数至多为 3；再乘 Q1 形函数后每轴至多为 4，乘仿射 detJ 后每轴至多为 5。原 Gauss4×Gauss4 因而也足以积分新增体载荷。

这一结论限于上述已知多项式载荷。畸变 Q1 的物理梯度含逆 Jacobian，扩散刚度一般是有理函数；不能由“载荷足够积分”推出“畸变 Q1 的所有矩阵都被精确积分”。三次初值和 Dirichlet 数据同样只是按现有 DoF 插值，离散场仍属于原空间。[空间与积分定义][element]区分了几何顶点数、场次数与积分点数。

## 5. 数据结构、并行映射与恢复身份

`ScalarFunction` 保留原 `polynomial[6]` 和 rate，再追加 `cubic[4]`；共享 `evaluate` 先按原次序求六项多项式，仅当某个三次系数非零时才加入高阶项。由此避免把一次格式扩展变成所有旧输入的算术重写。新增零系数不会额外计算坐标的高次幂，也不会仅因数组长度改变旧签名。[类型实现][function]同时保留旧聚合成员的前缀顺序。

当 source、initial 或任一边界 value 含非零三次项时，新签名域优先于仿射 Robin 域。它包括全部函数十项和 rate、规范边界计数与 tag/type、完整 Robin 梯度、全部默认和区域 K/c/r，以及原时间和空间身份。即使稳态不会使用 initial 的演化，配置仍保留其完整身份。

仅比较当前节点或积分点上的数值不足以定义恢复身份。例如边 x=1 上，增加 δ(x³−x²) 不改变任何边值，却改变了用户配置的物理 XY 函数；新域仍拒绝以变更后的配置读取原 checkpoint。新签名不增加 dataset、owned/ghost 布局、集体通信或全局场收集。全部三次项为零时，原八类签名按原条件和参数序列继续使用。[两个驱动][linear]保留原整数空间与时间历史扩展。

## 6. EONSim 实现

生产实现固定于 [`6ba2d85c4ae385d8abeab9338df99f6dffe27240`](https://github.com/saitoasukakawaii/EONSim-new/commit/6ba2d85c4ae385d8abeab9338df99f6dffe27240)。

| 文件与入口 | 对应责任 |
|---|---|
| [config.hpp][function] / `ScalarFunction` | 六项与四项存储、共用求值、三次项存在性 |
| [config.hpp][function] / `Scalar2DConfig::has_cubic_data` | 完整输入集合的新域选择 |
| [config.cpp][parser] / `scalar_function` | 六/十项解析、严格字段与有限性、保留原 rate |
| [scalar2d.cpp][linear] / `value`、`solve_scalar2d` | P1/Q1 求值、时间层和完整新身份 |
| [scalar_p2.cpp][quadratic] / `evaluate`、`solve_scalar_p2` | P2 求值、同一新身份与原精确空间身份 |
| [scalar_element.cpp][quadrature] | 未改变的 Gauss4 边积分及 4×4 体积分 |

## 7. 复杂度和性能影响

每份已知函数额外保存四个 double。一个积分点的求值只增加固定数量的乘加，渐近复杂度仍随本地已使用积分点数线性增长；没有新增逐点动态分配、通信或矩阵连接。以上是代码结构与运算数量的推论。本任务未提供计时、峰值内存或多节点扩展测量，不声明加速或大规模性能。

## 8. 实际验证与证据边界

生产语法检查和锁定 PETSc 3.23.7 Release 构建均通过，两个相关 CTest
`runtime_mpi`、`scalar_assembly` 通过；37 个选测 Python 检查与四个精确有理参考
检查通过。数值入口是 `tests/verify_scalar_cubic_data.py`，恢复入口是
`tests/verify_scalar_cubic_data_restart.py`；两者使用 `--executable`、`--mpiexec`、
`--work`，完整命令和证据归档于[FEM-GEN-10 验证记录](../../docs/research/data/fem-gen-10/validation.json)。

独立数值 gate 首次运行七个场景、十四条命令：用 GL5 稠密 FE 和端点时间方程
检验 P1/Q1/混合/P2 的 BE、BDF2、generalized-alpha 轨迹。480 个场与算法率值
最大差 `1.976062646846799e-09`，原 P2 门槛为 `2e-8`；88 个诊断值最大差
`6.483702463810914e-13`。删除全部三次项的错误参考至少相差
`0.2937656893708378`，证明夹具确实需要高阶数据；没有做每个单项式的独立消融。
P2 二次解析 patch 节点最大误差为 `4.440892098500626e-15`。

恢复验收保留了测试工程中的两次修正。旧 Python 值字典共享导致 zero-tail
构造失败，先逐槽复制后仅补未覆盖部分；另一个 PROFILE 列表别名使 initial
和左边值的十六次参数变更同时修改两槽，改为独立列表后只补受影响拒绝。
原失败、原耦合变更和单槽补测分开保存。本地原始一百二十条结果对应一百零四
个有效目标，含十二条正向轨迹记录（十四次恢复）与九十二个拒绝场景；这不是本地一次完整绿跑。
最终脚本的完整执行已由 [源码 run 47782258534](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47782258534) 核实：104 项 Release 与 69 项 Python
检查通过，无数值失败、跳过、超时或历史复用；其中恢复入口完整通过 104 场景/146
命令，数值入口通过 7 场景/14 命令。六路清单及来源已逐项核对，其资格与本地证据分列。

八种历史域各至少覆盖一个驱动，最旧和仿射 Robin 两端域额外覆盖另一驱动。
两个 GEN09 代表族的四次双向恢复中，快照、历史及 checkpoint dataset 对照全零差；
这些结果不外推为所有旧域的跨版本资格。真实 mixed 示例与独立 FE 差
`7.210676500335467e-12`，但积分 `3.777846512838877` 与连续解 `3.75` 的差是
现有 P1/Q1 空间的离散误差，和 P2 精确 patch 分开报告。没有性能或多节点证据。

## 9. 适用范围与失效模式

本增量适用于已有 Tri3/P1、Quad4/Q1、相容混合 P1/Q1 和直边 Tri3/P2；未知量的空间次数没有增加。输入仍是单一空间多项式乘单一指数时间因子，不能表达任意函数、独立时间系数、分区域源项表、分段时间表达式或非线性材料历史。

有限系数不保证任意坐标和时刻上的求值有限；溢出沿原错误同步处理。三次输入也不保证 P1/Q1/P2 能精确表示三次解析解，不证明新的收敛阶。曲边和新拓扑、时变材料、性能与多节点资格均未由此扩展。

## 10. 来源与审阅练习

本文理论依据是第 4 节给出的载荷次数与坐标映射推导；Gauss 点/权重见[固定积分定义][rules]，已有单项式积分检查见[quadrature 测试][moments]。实现依据是第 6 节固定源码，实际验收只以[本阶段收据](../../docs/research/data/fem-gen-10/validation.json)为准，没有引用未经核查的外部论文。

可继续推导：若输入扩展为四次多项式，直边 P2 的边载荷是否仍能由四点 Gauss 精确积分？三角形经过 Duffy 映射后，哪个方向先达到七次上限？若改成高阶曲边，为什么本稿的边 Jacobian 常量假设失效？若将 rate 改成空间函数，现有空间多项式次数分析为何不再成立？这些是进一步阅读和设计问题，未作为已实现能力。

[function]: https://github.com/saitoasukakawaii/EONSim-new/blob/6ba2d85c4ae385d8abeab9338df99f6dffe27240/include/eonsim/config.hpp
[parser]: https://github.com/saitoasukakawaii/EONSim-new/blob/6ba2d85c4ae385d8abeab9338df99f6dffe27240/src/core/config.cpp
[linear]: https://github.com/saitoasukakawaii/EONSim-new/blob/6ba2d85c4ae385d8abeab9338df99f6dffe27240/src/physics/scalar2d.cpp
[quadratic]: https://github.com/saitoasukakawaii/EONSim-new/blob/6ba2d85c4ae385d8abeab9338df99f6dffe27240/src/physics/scalar_p2.cpp
[quadrature]: https://github.com/saitoasukakawaii/EONSim-new/blob/6ba2d85c4ae385d8abeab9338df99f6dffe27240/src/fem/scalar_element.cpp
[element]: https://github.com/saitoasukakawaii/EONSim-new/blob/6ba2d85c4ae385d8abeab9338df99f6dffe27240/include/eonsim/scalar_element.hpp
[rules]: https://github.com/saitoasukakawaii/EONSim-new/blob/6ba2d85c4ae385d8abeab9338df99f6dffe27240/include/eonsim/quadrature.hpp
[moments]: https://github.com/saitoasukakawaii/EONSim-new/blob/6ba2d85c4ae385d8abeab9338df99f6dffe27240/tests/verify_quadrature.cpp

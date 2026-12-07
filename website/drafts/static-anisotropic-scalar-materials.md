---
title: "让二维标量扩散正确使用跳跃材料与各向异性张量"
description: "FEM-GEN-02：物理坐标下的正定材料、H1 界面、自然边界与原有数值和重启兼容。"
contentStatus: draft
taskId: "FEM-GEN-02"
pullRequest: "https://github.com/saitoasukakawaii/EONSim-new/pull/96"
baseCommit: "190ba7a2a0ce0f4351335a52b72b8bd06a58a44a"
resultCommit: "574ac739a787342b015dcd117d0542de90e5882a"
date: "2026-12-07"
---

# 让二维标量扩散正确使用跳跃材料与各向异性张量

## 目标与开发前状态

本文面向维护有限元材料、边界和恢复协议的开发者。目标是说明：把一个扩散
系数改为张量时，哪些数学和软件语义必须一起改变，哪些旧行为应当保留。

本次任务为 FEM-GEN-02，基线是
`190ba7a2a0ce0f4351335a52b72b8bd06a58a44a`，工作分支是
`codex/fem-gen-02-materials`。实现固定于提交
[`574ac73`](https://github.com/saitoasukakawaii/EONSim-new/commit/574ac739a787342b015dcd117d0542de90e5882a)，
通过 [PR #96](https://github.com/saitoasukakawaii/EONSim-new/pull/96) 接续开发时尚未合入的 PR #95（现已 squash 合入 main `ee3f75561c73d2749d1555b0146fc9707197b102`）；下文“实现”指该提交的源码。

FEM-GEN-01 已让 Tri3/P1、直边 Tri3/P2、Quad4/Q1 共用局部标量算子。
基线中的 P1/Q1 支持按区域设置正标量系数；P2 则明确拒绝区域覆盖，两条路径
均使用各向同性的 \(kI\)。本次新增静态、分区域常数的对称正定二维张量，并
让 P2 使用同一材料准备规则。网格、场次数、时间格式和输出拓扑继续使用现有
实现。这里的“静态”修饰材料：解 \(u\) 仍可随时间变化。

## 理论：材料属于物理 XY 坐标

考虑
\[
c\,\partial_t u-\nabla\cdot(K\nabla u)=f,\qquad
K=\begin{bmatrix}k_{xx}&k_{xy}\\k_{xy}&k_{yy}\end{bmatrix}.
\]

稳态时省略时间项。\(K\) 的分量给在物理 XY 坐标中，单位与原标量扩散系数
一致；它们不是参考单元上的系数，也不随单元局部节点顺序旋转。几何映射
负责得到物理梯度 \(J^{-T}\nabla_\xi N_i\)，局部核再计算
\[
A_{ij}^{K}=\int_{\Omega_e}\nabla N_i^T K\nabla N_j\,d\Omega.
\]

因此，真实张量计算不能用“取两个对角元的平均值”替代。若同时旋转整个物理
问题，\(x'=Rx\)、\(K'=RKR^T\)，则
\((R\nabla N_i)^T(RKR^T)(R\nabla N_j)=\nabla N_i^TK\nabla N_j\)；
这是后文共同旋转 oracle 的依据。

### 弱式与边界符号

约定外法向为 \(n\)，Neumann 数据为
\(g_N=n^TK\nabla u\)，Robin 条件为
\[
n^TK\nabla u+\alpha u=r.
\]
对在 Dirichlet 边界上为零的测试函数 \(v\)，残量为
\[
\begin{aligned}
R(u;v)={}&\int_\Omega c\,v\,\partial_tu
+\int_\Omega \nabla v^TK\nabla u
+\int_{\Gamma_R}\alpha vu\\
&-\int_\Omega vf-\int_{\Gamma_N}vg_N-\int_{\Gamma_R}vr.
\end{aligned}
\]

输入的 \(g_N\) 或 \(r\) 已是上述边界数据，装配时不能再乘一次材料。
若把问题解释为热传导，物理热流 \(q=-K\nabla u\) 的外向分量与这里的
\(g_N\) 相差一个负号。制造解生成边界时才从解析梯度计算 \(n^TK\nabla u\)。

现有质量项与时间映射继续负责 \(c\,\partial_tu\)。均匀张量制造解的空间项
必须使用
\[
\nabla\cdot(K\nabla u)=k_{xx}u_{xx}+2k_{xy}u_{xy}+k_{yy}u_{yy}.
\]
尤其对 \(\sin(\pi x)\sin(\pi y)\)，混合导数为
\(\pi^2\cos(\pi x)\cos(\pi y)\)；仅修改刚度而继续使用旧的
\(k\Delta u\) 会得到不相同的制造问题。边界和弱式依据见
[二维标量契约](../../docs/development/SCALAR_2D.md)与
[离散算子契约](../../docs/architecture/L2_DISCRETIZATION_AND_OPERATORS.md)。

### 跳跃材料与 H1 界面

本次材料界面与已有网格的单元边相容，场使用连续的 H1 空间。在没有界面源
或接触阻抗时，连续问题要求场值连续，并满足
\[
n_L^TK_L\nabla u_L+n_R^TK_R\nabla u_R=0,\qquad n_R=-n_L.
\]
两个材料的梯度可以不同；需要平衡的是法向通量。

共享场 DoF 保证离散场值的连续性，各侧单元使用自己的 \(K\) 进入体积分。
这一弱式不要求另建一套界面未知量。它也不意味着任意有限元近似的梯度通量
都逐点连续：通量重构仍需要独立检查。测试使用网格可精确表示的分片仿射解，
使界面两侧的通量有明确解析答案。本次不表达场值跳跃、接触热阻或非匹配界面。

## 实现：准备一次材料，再进入积分循环

`ScalarDiffusion2D` 保存三个独立分量。构造时检查有限性和严格正定性；
构造后没有修改单个分量的接口。正标量隐式构造成 \(kI\)，因此旧的
`c.diffusivity=2.0` 仍成立；材料不能隐式转回 double，避免丢失非对角项。

默认材料与 `regions` 的每个值接受同一种输入。例如，下列材料片段为 P2
指定两个区域，完整算例还需提供网格、源项及边界：

```yaml
scalar2d:
  degree: 2
  mode: poisson
  diffusivity: 1.0
  regions:
    "10": [[1.0, 0.0], [0.0, 4.0]]
    "20": [[2.0, 0.0], [0.0, 3.0]]
```

未覆盖的单元使用默认材料；区域名按 dimension=2 解析，数字标签和名字若
指向同一标签则拒绝重复。准备层检查区域全局存在性，允许某个 rank 没有该
区域的单元，并按已有本地单元顺序缓存材料。积分循环只读缓存，既不查区域
名字，也不重新检查正定性。制造解仍要求均匀材料，不能与区域覆盖同时使用。

| 已实现位置 | 本次职责 |
|---|---|
| [scalar_material.hpp](../../include/eonsim/scalar_material.hpp) | 已验证材料值、\(K\nabla u\) 与法向通量 |
| [config.hpp](../../include/eonsim/config.hpp)、[config.cpp](../../src/core/config.cpp) | 默认与区域共用类型；正数或对称正定 \(2\times2\) 输入 |
| [scalar_material_plan.hpp](../../src/physics/scalar_material_plan.hpp)、[实现](../../src/physics/scalar_material_plan.cpp) | 两个驱动共用的私有区域解析、单元缓存及材料签名 |
| [scalar_operators.cpp](../../src/physics/scalar_operators.cpp) | 固定容量局部数组中的张量收缩，保留原质量和载荷公式 |
| [scalar2d.cpp](../../src/physics/scalar2d.cpp)、[scalar_p2.cpp](../../src/physics/scalar_p2.cpp) | 单元材料消费、制造解 Hessian、边界通量与恢复身份 |

材料类型没有 MPI/PETSc 依赖。全局存在性检查属于准备层；时间状态提交仍由
原驱动负责。新增材料没有独立的 accepted/trial 历史。

## 实现：正定判定为何使用 frexp 与 FMA

对有限对称 \(2\times2\) 矩阵，正定条件是
\(k_{xx}>0\)、\(k_{yy}>0\)、\(k_{xx}k_{yy}>k_{xy}^2\)。
直接计算最后两个乘积有两个问题：合法的大尺度材料可能溢出，合法的小尺度
材料可能下溢；接近奇异时，两个不同的乘积也可能舍入成同一个 double。
开平方后的商比较还可能在精确奇异边界产生不同方向的舍入。

实现先用 `frexp` 写成
\[
a=m_a2^{e_a},\quad b=m_b2^{e_b},\quad |s|=m_s2^{e_s},
\qquad m_a,m_b,m_s\in[1/2,1),
\]
其中 \(a=k_{xx},b=k_{yy},s=k_{xy}\)；\(s=0\) 的情况直接由正对角元判定。
令 \(d=e_a+e_b-2e_s\)。两个尾数乘积都落在 \([1/4,1)\)，所以
\(d\ge2\) 时可直接判正，\(d\le-2\) 时可直接拒绝。

只有 \(d=-1,0,1\) 需要比较对齐指数后的乘积。这时参与乘法的量远离溢出和
下溢。如果两个舍入乘积相等，`fma(a,b,-rounded_product)` 给出各自的乘积
余项，继续比较余项就能判断严格大小。代码没有引入“足够接近零就当正定”
的容差，也没有悄悄增加对角线。

局部 oracle 包含精确奇异的 \(\begin{bmatrix}2&4\\4&8\end{bmatrix}\)，以及
\(10^{300}\)、\(10^{-300}\) 尺度和大小轴相差悬殊的正定材料。它还使用
\[
(1+2^{-52})(1-2^{-53})-1=2^{-53}-2^{-105}>0
\]
检验“舍入乘积相等，但精确余项为正”的分支。这里确认的是输入浮点系数
定义的矩阵是否严格正定；材料检查本身不为任意病态矩阵承诺求解收敛。

## 实现：保留 kI 的算术和恢复身份

数学上 \(kI\) 等于标量 \(k\)，但两种等价表达式的浮点乘法结合未必相同。
张量体贡献遇到 \(kI\) 时调用原 double 重载，而不是改写成两个方向的乘积
之和。两条驱动各自的等方性法向通量结合顺序也保留；旧 double 重载仍可用
\(k=0\) 计算纯质量贡献，这不放宽材料类型必须正定的要求。

checkpoint 的物理身份必须包括真实材料，但旧输入不能仅因为内部类型改变
而被拒绝恢复。实现采用以下边界：

| 输入范围 | 签名行为 |
|---|---|
| P1/Q1 的标量或 \(kI\)，包括原有区域覆盖 | 保留旧材料值与标签的签名序列 |
| P2 的均匀标量或 \(kI\) | 保留旧 `scalar-p2-v1-` 签名域 |
| 非各向同性材料，或新增的 P2 区域材料 | 使用材料版本签名域，包含默认张量、解析后标签及每个区域的全部独立分量 |

零非对角元的正负零被规范为同一材料。区域名字和数字别名先解析为标签；
恢复检查不能仅比较 \(k_{xx}\)，否则改变 \(k_{xy}\) 的问题也可能错误读取旧
历史。分区、整数实体身份、已有字段与时间历史的序列化协议保持原样。
跨版本兼容需要实际双向恢复来验证，不能仅从签名代码推断成功。

## 验证方法与实际记录

验证按不同失败原因分开组织，expected 不由生产张量核反算：

- [局部 C++ oracle](../../tests/verify_scalar_operators.cpp) 使用单项式解析积分，
  对 \(K=\begin{bmatrix}3&1\\1&2\end{bmatrix}\) 检查 P1/P2/Q1 完整刚度、
  能量、常数零空间、畸变 Q1 及共同旋转。单位直角三角形的 P1 参考矩阵为
  \(\frac12\begin{bmatrix}7&-4&-3\\-4&3&1\\-3&1&2\end{bmatrix}\)。
  P2 的 \(u=x^2+xy+2y^2\) 能量积分为 7；\(kI\) 与旧入口另作精确数组比较。
- [完整材料验证](../../tests/verify_scalar_materials.py) 从输出 VTU/PVTU 重构场与
  物理梯度，以外部 Gauss-5 规则计算误差和通量。显式 D/N/Robin patch 与
  quartic bubble 分别检查边界和收敛；对
  \(u=x(1-x)y(1-y)\)，独立源项为
  \(-2+8x+10y-4x^2-8xy-6y^2\)。
- 两材料测试使用 \(u=x\) 与 \(u=x/2+1/4\) 的相容分片场，使两侧
  \(+x\) 通量均为 1。输出身份按整数读取，覆盖超过 \(2^{53}\) 的原始 ID；
  并行检查实际单元覆盖、owned/ghost 与界面两侧的积分长度。
- 新材料的连续运行、停步恢复、材料修改拒绝和旧版本双向恢复分别检查。
  失败测试还检查未知／重复区域、非对称与非正定输入及失败后不发布结果。
  既有 P2 区域拒绝用例已改为
  [MPI2 非零仿射解验收](../../tests/verify_scalar_p2.py)。

<!-- FEM-GEN-02-RESULTS: 本区域由最终验收记录更新，其他章节不含未经执行的通过结论。 -->

锁定 PETSc 3.23.7 的 Release 构建及最后的 config 增量编译／链接已完成。
本地唯一 CTest 共 11 项通过：原有 7 项、扩展的局部算子 oracle，以及新增的
space、restart、failure 三项；受影响 Python 检查为 35/35。这里不把重复运行
计成额外通过项，也不把本地结果写成远端 CI 结论。

材料空间验证包含 27 个正例、54 条准备／求解命令，覆盖三种场空间及 MPI1/2。
独立 quartic bubble 测试使用 n=4、8、16，末档误差阶如下；H1 列指梯度误差
半范数，不包含 L2 项。

| 空间 | L2 阶，n=8→16 | H1 半范数阶，n=8→16 |
|---|---:|---:|
| Tri3/P1 | 1.981730 | 0.990590 |
| Quad4/Q1 | 2.022910 | 1.007031 |
| Tri3/P2 | 3.043895 | 2.040601 |

内建张量 sine 制造解另用外部积分核验，n=4→8 的 L2／H1 半范数阶分别为
Q1 的 2.044272／1.015957、P2 的 2.907933／1.924933。它检查非零混合导数
进入制造源项；不替代使用显式源项的独立 quartic 验证。

首次 space 运行在夹具覆盖断言处失败：METIS 当次分区没有让任一 rank 缺少
某种材料，因而不能宣称覆盖了“全局存在、局部为空”的情形。随后改用确定性
singleton 区域夹具，未修改生产代码或误差阈值。重跑记录中，rank 0、rank 1
各自的区域 10／20 单元数为 `[4,0]`、`[3,1]`，明确覆盖 rank 0 的空区域 20。

MPI2 的 Q1 张量 generalized-alpha 与 P2 分区域 BDF2 都完成停步恢复。
恢复后两个接受步的全部输出字段逐项比较最大差为 0；前者包含 algorithmic
rate。改变材料会拒绝恢复，原 checkpoint 与已有输出保持不变。另有 14 个
非法输入／区域拒绝用例通过。

旧版本兼容探针使用固定分区、MPI1 的四个四步场景：TriP1、畸变 QuadQ1、
TriP2 的 kI 输入及 P1 的 kI 区域输入。1,940 个快照字段标量对、460 个历史
数值对及 20 个 checkpoint dataset 对均为零差；8 次双向恢复成功且不修改
原 checkpoint。该证据限于这些版本、场景和固定分区，不推断跨分区恢复。
实际用户 YAML 的 MPI2、P2、n=4 配置也已完成求解。

原件为材料三个检查各自的 `evidence.json`，以及跨版本探针的 `summary.json`
与 `report.json`；完整命令、源码身份和结果汇总到本次
[FEM_GEN_02_VALIDATION.json](../../docs/development/FEM_GEN_02_VALIDATION.json)。实现已提交为 `574ac739a787342b015dcd117d0542de90e5882a`。
[PR #96 的远端 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47729778434) 实际通过 **91/91 Release CTest、57/57 Python**，
0 数值测试跳过、0 旧结果复用。plan、receipt、summary、JUnit、selected-inventory
和 CTest dashboard 的名称集合一致；实际 checkout `73c31d70a35fa03b61a8b488317e0a7ab60e9ff3`
与实现的 tree 相同，三份 ZIP 与 API digest 一致。远端材料 gate 的 case/command 数
来自 JUnit 输出；详细误差 JSON 没有被现有 artifact glob 收录，前表的精细数值
明确引用保留的本地原件。网站与草稿隔离检查通过，本文章仍是未发布草稿。

<!-- FEM-GEN-02-RESULTS:END -->

## 结果边界与后续任务

本次代码支持的材料是物理 XY 坐标下、静态且分区域常数的对称正定张量。
容量系数仍沿用原标量配置；不包含随时间或场变化的材料、非对称输运、
接触界面状态或新的三维空间。P2 仍为直边 Tri3 场，Quad4 仍为 Q1。

**性能未测量。** 构造期校验、积分循环无材料分配及共用缓存是可读代码事实，
不据此宣称加速、内存节省或大规模扩展性。实际收敛、兼容和失败传播的结论
以本次验收证据覆盖的算例、版本和 rank 为边界。

进一步审阅可围绕三个问题展开：显式边界数据是否只施加一次，界面通量是否
从求解场独立重构，修改非对角材料分量是否确实改变恢复身份。后续若引入
空间连续变化或依赖解的 \(K\)，需要再明确积分点求值、切线与材料历史责任；
本次静态值类型不能自动代表这些能力。文章保留为草稿，尚未发布。

# 二维标量有限元

本增量提供平面 Tri3/P1、Quad4/Q1 及共边相容混合网格上的 Poisson 与瞬态扩散，
FEM-GEN-05 增加可选的静态非负反应项。
它不是二维流体、曲面 PDE、非匹配接口或三维混合体网格支持。本二维标量路径的阶段验收最多 4 MPI rank；P2 支持限于下述直边三角形，不代表三维高阶或多节点资格认证。

## 共用空间与局部算子（FEM-GEN-01）

P1/Q1 与 P2 的两条生产求解路径共用下列接口，运行配置和文件格式保持原样：

| 接口 | 职责 | 支持边界 |
|---|---|---|
| `ScalarElementSpec`、`ScalarBasis2D` | 将几何顶点数与场次数分开，评价参考值和梯度 | Tri3/P1、直边 Tri3/P2、Quad4/Q1；其他组合明确拒绝 |
| `ScalarCellQuadrature`、`ScalarBoundaryQuadrature` | 固定体积分、物理梯度、直边 trace 及外法向 | 保留 16 个体积分点和 4 个边积分点，不改变积分精度声明 |
| `ScalarSpace2D` | 借用已有单元/边 DoF、坐标、边界标签及代数编号 | 不复制或重编号；P2 中点由既有 entity space 提供 |
| `make_scalar_layout` | 将上述空间适配为原有 `AlgebraLayout` | P1/Q1 的 space=2、P2 的 space=3，owned/ghost 和 CSR 保留 |
| `ScalarLocalSystem` | 累加扩散、质量、反应、源项与 Neumann/Robin 局部贡献 | 固定容量数组，无 MPI/PETSc；历史值及系数由驱动提供 |

空间视图只在原分区与 P2 存储保持有效且不变时有效。几何和边界积分在准备阶段
缓存；时间相关源项、自然载荷和非零 Dirichlet 仍在当前方法要求的阶段评价。
装配准备与试算错误汇总现由下述 FEM-GEN-03 实现共用；历史接受、检查点签名和
各自输出继续留在驱动，P2 的整数 entity 身份与 VTK 二次三角形类型不变。
该共享实现不增加新的单元种类、一般约束或物理模型。
验收方法及实际结果见 [FEM-GEN-01 验证记录](FEM_GEN_01_VALIDATION.json)。

## 共用装配与错误同步（FEM-GEN-03）

已有输入无需新增开关。P1/Q1 与 P2 均使用 `ScalarAssemblyPlan` 准备本地几何、
材料、边界和 owned 约束，使用 `ScalarAssemblyWorkspace` 重用当前试算的局部
贡献缓冲。每步保持体单元先、自然边界后的原插入顺序；非零 Dirichlet 由原
`LinearSystem` 作对称行列消元，纯 Neumann 继续使用下述相容性与物理均值规则。
固定计划不重新编号或复制全局场，几何、空间或配置改变后须重新准备。

局部输入评价在 PETSc 插入前完成。某 rank 的函数溢出、Dirichlet 角点冲突或
缺失外边条件会经共同错误同步报告阶段、首个出错 rank 和具体原因，例如
`Scalar assembly data failed on rank 1` 或 `P2 geometry failed on rank 1`。
几何/外边检查先于 owned 端点约束支撑准备，因为两者的 owner 不一定相同。
局部回调内不进行集合通信；所有 rank 均通过本地阶段后，才进入后续集合操作。
这些输入错误直接终止，不作为可缩步重试的 `LinearSolveFailure`。

源项与自然边界按时间方法的 stage 时刻评价，Dirichlet 按端点值插值到 stage。
工作区不保存已接受历史，试算失败不推进 accepted/history。两个驱动的检查点
签名和输出实现保留；本次没有将所有 I/O 的错误处理合并为一套新协议。
P1/Q1 为先验证再插入增加了随本地单元/自然边界数增长的数值暂存，未测量速度
或峰值内存。P2 原有逐步贡献暂存改为复用工作区。

`scalar_assembly` 用 MPI2 的 P1/Q1/P2 显式仿射张量 patch 及九个拒绝例检查
真实边/角点 owner、错误原因、无接受步和无字段/检查点发布。独立跨版本入口
`tests/verify_scalar_assembly_compatibility.py` 接受基线和候选两个可执行程序，
覆盖 P1/MPI1 区域 alpha、Q1/MPI2 张量 alpha、P2/MPI2 区域 BDF2 的四步轨迹和
双向重启；它不将候选与自身比较。运行命令、二进制身份、实际结果及远端检查
来源统一见 [FEM-GEN-03 验证记录](../research/data/fem-gen-03/validation.json)。

## 方程与局部离散

求解 `capacity*u_dot - div(K*grad(u)) + reaction*u = source`；
`mode: poisson` 删除时间项，保留配置的反应项；reaction 默认为零。
`K` 在物理 XY 坐标中给出，每个材料区域内为静态对称正定的 2×2 张量；
正数 `k` 等价于 `K=k I`。capacity 为静态正标量，FEM-GEN-04 支持按二维材料
区域覆盖；未覆盖区域采用统一默认值。
P1 使用参考三角形，Q1 使用参考正方形上的双线性几何和形函数；Quad4 不拆成三角形。
梯度和 Jacobian 在积分点评价。体积分使用四点 Gauss 的二维张量积，
Tri3 经过 Duffy 映射；边积分使用四点 Gauss。畸变 Q1 的刚度一般不是多项式，
该规则并不声称对任意畸变精确，实际加密与 patch 测试验证其误差。
平面双线性 Quad4 的 detJ 在参考坐标上为仿射函数，因此四角正值检查覆盖整个参考方形。

共享顶点只有一个 H1 标量 DoF；语义 space=2 表示该相容 P1/Q1 空间，
局部基函数由单元类型决定。owned/ghost、完整稀疏行图、AIJ 装配和约束消元复用既有代数层。
默认节点存储仍为 owner 连续、rank 内节点交错，没有实现新的全局内存排列。

## 区域与各向异性材料（FEM-GEN-02）

`scalar2d.diffusivity` 和 `scalar2d.regions` 的每个值支持两种等价形式：

```yaml
scalar2d:
  mode: poisson
  degree: 2
  diffusivity: [[3, 1], [1, 2]]
  regions:
    coating: 0.5
    "20": [[2, -0.25], [-0.25, 1]]
  # source、initial、boundaries 继续使用原来的输入格式。
```

这是材料字段示例，区域名称及标签必须与实际网格匹配。矩阵必须是 2×2 数组，
两个非对角项数值相同，全部元素有限且正定。解析器不自动对称化、不裁剪负特征值。
正定检查比较归一化乘积，避免直接 `Kxx*Kyy-Kxy*Kxy` 的溢出/下溢；
近奇异材料仍可能产生病态线性系统，输入正定不保证给定求解预算足够。

区域通过 dimension=2 的唯一 physical name 或正整数 tag 解析。同一个 tag 的
名称/数字重复指定会报错；指定但全局不存在的区域也会报错。某 rank 没有该区域的
单元是合法情况。未在 regions 中指定的单元使用 diffusivity，允许部分覆盖。
三种空间使用同一材料准备代码，按既有本地单元次序缓存系数；材料检查和名称查询
在准备阶段完成，积分点只读取数值。Tri3/P1 与 Quad4/Q1 仍允许共形混合网格；
Tri3/P2 只接受直边三角形。

局部扩散刚度为 `integral(grad(Ni)^T K grad(Nj))`。Neumann 的 value 已是
`n·K·grad(u)`；Robin 的 value 已是 `n·K·grad(u)+coefficient*u`，不会再次乘 K。
材料界面采用共形 H1 场的连续迹和分区域体积分；不额外添加内部边界载荷。
不存在接触热阻、跳跃未知量或非匹配界面模型。

内置 affine/quadratic/sine 制造解支持统一张量 K，源项使用完整的
`K:Hessian(u)`，包含 `2*Kxy*u_xy`。制造解仍禁止同时指定 regions；
分段扩散材料的解析界面条件应由用户显式给出 source 和边界数据。
K 或 capacity 随空间连续变化、随时间变化，以及非线性和材料历史均未实现；
分区域静态 capacity 的输入与制造源项规则见下文 FEM-GEN-04。

当 reaction 为零且容量/反应区域映射均为空时，旧各向同性配置继续走原标量局部算术及 checkpoint 签名；矩阵 `[[k,0],[0,k]]`
与正数 k 使用同一签名。P1/Q1 的旧标量区域签名也保留。
新的非各向同性材料或 P2 区域配置使用包含默认材料、全部区域 tag 及每个张量
独立分量的签名域；更改任何这些材料数据会拒绝重启。即使默认材料暂未被任何
单元使用，它仍是配置身份的一部分。分区、VTU、HDF5 dataset 和 accepted 历史协议不变。

`scalar_materials_space` 使用显式外部解析数据检查三种空间的 patch、分段材料
界面通量与真实空间加密；`scalar_materials_restart` 检查张量/区域瞬态历史及
材料变更拒绝；`scalar_materials_failure` 检查非法张量和区域配置。
执行结果及跨版本边界见 [FEM-GEN-02 验证记录](FEM_GEN_02_VALIDATION.json)。

### 可运行的各向异性 P2 示例

仓库提供 [anisotropic.yaml](../../cases/scalar2d/anisotropic.yaml)，对应单位正方形
上的精确二次场 `u=1+x+2y+x²+xy+2y²`、`K=[[3,1],[1,2]]` 和 `source=-16`。
边界显式给出 Dirichlet、Neumann 和 Robin 数据，不使用内置 manufactured 开关。
在已构建的 Release 环境中运行：

```sh
python cases/scalar2d/generate.py build/scalar-anisotropic --n 8 --topology tri
cp cases/scalar2d/anisotropic.yaml build/scalar-anisotropic/case.yaml
build/release/eonsim -case build/scalar-anisotropic/case.yaml -prepare build/scalar-anisotropic/part -parts 2
mpiexec -n 2 build/release/eonsim -case build/scalar-anisotropic/case.yaml -partition build/scalar-anisotropic/part
```

构建目录若不同，替换可执行文件路径。P2 分区准备与求解须使用同一份 degree=2 配置。

## 分区域静态容量（FEM-GEN-04）

P1/Q1、共形混合网格及直边 Tri3/P2 均可使用独立的 `scalar2d.capacity_regions`。
它只覆盖方程时间项中的 capacity；`regions` 继续只表示扩散系数，不改变原输入含义。

```yaml
scalar2d:
  mode: diffusion
  diffusivity: [[3, 1], [1, 2]]
  capacity: 2
  capacity_regions:
    right_material: 5
```

默认 capacity 和每个覆盖值都必须是正有限标量，不接受数组、函数或材料对象。
键按 dimension=2 的唯一 physical name 或正整数 tag 解析；名称与数字解析到
同一个 tag 时，在同一映射内重复指定会拒绝。扩散与容量两个映射可覆盖相同或
不同的 tag，各自独立回退默认值。指定但全局没有单元的 tag 会拒绝；某 rank
没有该区域单元是合法情况。名称解析后的规范整数 tag 用于签名，不依赖 YAML
映射顺序或名称/数字的等价写法。

`ScalarMaterialPlan` 在准备阶段按本地单元原序缓存 `cell_capacities`。
名称、重复项与系数检查先完成本地错误同步，再对两种系数配置 tag 的排序并集
逐项进行全局存在性检查；不能因本地没有该区域而跳过集合调用。每次试算用同一
`c_cell/effective_dt` 构造一致质量矩阵和历史载荷，保留原除法顺序；容量不进入
自然边界通量。试算产生的非有限局部矩阵或载荷沿 FEM-GEN-03 的装配数据阶段共同报告。

内置 manufactured 可与 `capacity_regions` 同用，K 仍须统一；无反应时源项在 stage
时刻按单元计算 `c_cell*manufactured_rate*u - K:Hessian(u)`。显式 `regions`
与 manufactured 的原禁止规则保持。P1/Q1 的 `stage_flux_balance` 使用同一
单元容量计算率项；P2 仍没有这项日志诊断。

容量在一次运行中静态不变，BDF2 保存的仍是 u 的接受历史，alpha 保存的仍是
u 的算法导数，不保存容量加权场。reaction 为零且 `reaction_regions` 为空时，
省略 `capacity_regions` 或写 `{}` 保留旧的
checkpoint 签名域、参数序列及统一容量算术。有非空覆盖时，P1/Q1 使用
`scalar2d-capacity-v1-`、P2 使用 `scalar-p2-capacity-v1-` 签名前缀；签名包含
默认 K、扩散区域、默认 capacity 和全部规范化容量覆盖。即使默认值未被实际
单元使用，或某个覆盖区域不在当前 rank 上，也记录其配置身份。修改这些系数
会拒绝原 checkpoint；非空覆盖即使都等于默认值，也采用新签名域。
checkpoint dataset、P2 整数空间身份、同分区恢复和 accepted/trial 协议沿用。
若同时启用下文的反应签名域，则在完整 K/c 身份之后继续记录反应配置。

### 可运行的分层容量示例

[layered_capacity.yaml](../../cases/scalar2d/layered_capacity.yaml) 与
[layered_capacity.msh](../../cases/scalar2d/layered_capacity.msh) 提供单位正方形
4×4 网格上的共形 Tri3/Quad4 混合算例：左半区使用默认 c=2，右半区覆盖为 c=5，
统一 K 为 `[[3,1],[1,2]]`。初值 u=2、source=1，四边零 Neumann。BDF2 从 BE
启动，四个请求步长为 `[0.03,0.05,0.02,0.04]`。配置使用 `dt: 0.035`、
`steps: 4`，终时由 `dt*steps=0.14` 决定；`time_control.step_sizes` 不延长终时，
请求步长仍可能被终时或事件截短。
在已构建的 Release 环境中，从仓库根目录运行：

```sh
mkdir -p build/scalar-capacity
cp cases/scalar2d/layered_capacity.yaml cases/scalar2d/layered_capacity.msh build/scalar-capacity/
build/release/eonsim -case build/scalar-capacity/layered_capacity.yaml -prepare build/scalar-capacity/part -parts 2
mpiexec -n 2 build/release/eonsim -case build/scalar-capacity/layered_capacity.yaml -partition build/scalar-capacity/part
```

可执行文件路径按实际 Release 构建目录替换。此示例网格不能直接用于 P2；
P2 需要全三角形网格并用 degree=2 重新 prepare。

本例 reaction 为零。对全 Neumann 方程取常数检验函数，静态容量满足
`d/dt integral(c*u) = integral(source) + integral(value)`。本例初始加权积分为
`2*(2/2+5/2)=7`，因此 `E(t)=integral(c*u)=7+t`，最终目标为 7.14。
这是方程给出的守恒参照，场 u 一般不再空间均匀。现有日志 `integral` 始终表示
`integral(u)`，没有改名为 E，也不能用一个统一容量乘它得到本例 E；应从输出的
有限元场和单元区域容量重新积分。纯 Neumann Poisson 的物理零均值仍不加容量权重。

实现固定于 [b9d61323](https://github.com/saitoasukakawaii/EONSim-new/commit/b9d61323ab0f6f70799334d03979fd14d0541811)。
本地 PETSc 3.23.7 Release 的四个不同 CTest 与 31 项 Python 选测检查通过。
`scalar_capacity` 最终覆盖 6 场景、12 条命令、24 个接受步；416 对独立 FE 场值/
算法率数值的最大差为 `7.423128778327737e-11`。P1 的 MPI1/2 对照有 36 对数值，
最大差 `2.220446049250313e-15`；两份绝热轨迹的 8 个 E 检查点最大误差为
`5.329070518200751e-15`。P2 BDF2 例同时配置 K 的 tag 10/20 与 c 的 tag 20，
覆盖两映射的 tag 并集和交集；首次成功与扩充后的成功记录均保留。

`scalar_capacity_restart` 的 20 项结果、29 条命令包含四次零差恢复、七个签名
变更拒绝及十个非法输入拒绝。旧配置跨版本检查的 1,810 对快照数值、340 对
历史数值及 25 对 HDF5 dataset 均零差，六次双向恢复成功。上述分层 mixed 示例
也在 MPI2 实际运行：端点为 `[0.03,0.08,0.10,0.14]`，独立五点积分得到最终
E=`7.140000000000011`，四个端点最大误差 `1.1546319456101628e-14`。
命令、二进制身份、首次示例终时配置错误及适用范围见
[FEM-GEN-04 验证记录](../research/data/fem-gen-04/validation.json)。
本地结果只覆盖所列网格和 1/2 rank；本轮没有空间/时间阶加密或性能测量。
实现提交的[远端源码 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47740298063)
已通过 92/92 Release CTest、59/59 Python，0 数值跳过、0 旧数值证据复用。
远端 JUnit 实际报告容量 gate 的 6 场景/12 命令及重启 gate 的 20 项/29 命令；
上述精细误差仍来自本地证据。最终文档 head 的检查及合并状态以
[PR #98](https://github.com/saitoasukakawaii/EONSim-new/pull/98) 为准。
连续/时变容量、非线性热容、焓或材料历史均不在本次支持范围。

## 静态非负反应（FEM-GEN-05）

P1/Q1、共形混合网格及直边 Tri3/P2 支持单元内常数的线性反应项 `r*u`。
`scalar2d.reaction` 是默认值，省略时为 0；`reaction_regions` 按二维材料区域
独立覆盖。下面只示出系数字段，源项、初态和边界仍使用已有输入格式：

```yaml
scalar2d:
  mode: diffusion
  diffusivity: [[3, 1], [1, 2]]
  capacity: 2
  reaction: 0.25
  reaction_regions:
    right_material: 0
```

默认值和覆盖值必须是有限非负标量，零覆盖合法；负数、NaN、无穷、数组和函数
均不接受。键为 dimension=2 的唯一 physical name 或正整数 tag。三个系数
映射分别回退默认值，可覆盖相同或不同的区域；同一映射内的名称/数字别名重复
会拒绝。即使覆盖值为零，其配置区域也必须全局存在。本地没有该区域单元合法。
`ScalarMaterialPlan::cell_reactions` 按单元原序缓存数值；准备阶段先同步局部
错误，再按 K/c/r 标签的排序并集共同检查存在性，积分点不解析名称或通信。

### 质量与反应有不同的历史语义

令 `M_e` 为未加容量权重的一致质量矩阵，`K_e` 为扩散刚度，`q=effective_dt`。
省略边界项时，瞬态局部系统为

\[
A_e=K_e+(c_e/q)M_e+r_eM_e,\qquad
b_e=f_e+(c_e/q)M_eu_{\mathrm{reference}}.
\]

反应只增加当前未知量的矩阵贡献，不能把 r 并入历史载荷系数。稳态没有质量
和历史项，仍保留 `r_e*M_e`。alpha 的反应作用于 stage 未知量，端点恢复与
非零 Dirichlet 的端点到 stage 映射沿用。BDF2 历史仍保存 u，alpha 历史仍保存
u 的算法导数；没有反应材料历史或新增 checkpoint dataset。

统一 K 的内置 manufactured 允许同时使用容量与反应区域，源项按单元在 stage
时刻取 `c_cell*manufactured_rate*u - K:Hessian(u) + r_cell*u`。
`regions` 与 manufactured 的原禁止组合保持。反应是体内零阶项，不改变
Neumann/Robin 的外向梯度通量定义，不引入内部边界载荷或 `grad(r)` 项。

### 零空间取决于实际单元系数

在现有连通域与 SPD 扩散假设下，任一实际单元的 r>0 就约束常数模态。稳态全
Neumann 问题此时不检查旧的零总载荷条件，不设置常数零空间，也不对求解结果
或制造解减去均值。比如统一 r=2、source=6、零 Neumann 的理论稳态解是 u=3。

只有所有实际单元的 r 都为零时，才保留下文的纯 Neumann 相容性和物理零均值。
正默认值可能被全部实际区域的零覆盖替代，不能仅凭配置默认值判断；正反应
也可能只在一个 rank 上。准备阶段仅对有反应配置的稳态全 Neumann 候选追加
一次实际 `any(cell_r>0)` 全局归约，位于局部错误同步及标签存在性检查之后。
没有反应配置的旧路径不增加这次 collective。判定不使用人为小量阈值；极小
正反应的条件数仍可能影响求解，不静默把它改成零反应问题。

### 零反应兼容与配置身份

reaction 省略或为 0，且 `reaction_regions` 省略或为 `{}` 时，矩阵和制造源项
跳过反应乘加，继续使用原 K/c 决定的签名域、参数序列与日志列。`+0` 与 `-0`
采用同一反应签名数值。

默认 reaction>0 或反应映射非空时，分别启用 `scalar2d-reaction-v1-` 和
`scalar-p2-reaction-v1-`。新域记录完整 K/c/r 默认值及三个规范化映射的数量、
排序 tag 与系数，包括本 rank 没有的区域和未被单元使用的默认值。非空全零
覆盖仍属于新配置身份；改变默认值、增删或修改覆盖都须拒绝原 checkpoint。
数值相同的名称/数字区域写法以及反应的两种带符号零保持同一规范身份。

P1/Q1 仅在上述反应签名配置下追加 `stage_reaction_integral=integral(r*u_stage)`，
已有 `stage_rate_integral` 仍仅表示容量率项，`integral` 仍为端点 `integral(u)`。
`stage_flux_balance` 增加反应积分；P2 没有新增这些 stage 积分日志。
对全 Neumann 问题，静态容量储量 `E=integral(c*u)` 满足
`dE/dt + integral(r*u) = integral(source) + integral(value)`；
无源绝热问题有反应时一般不再保持 E 恒定。

### 分层反应示例与验证范围

[layered_reaction.yaml](../../cases/scalar2d/layered_reaction.yaml) 复用上面的
[layered_capacity.msh](../../cases/scalar2d/layered_capacity.msh)，在单位方形的
共形 mixed P1/Q1 网格上取左 r=1、右 r=4、统一 K=`[[3,1],[1,2]]`、source=1，
四边零 Neumann，求解稳态问题。从仓库根目录运行：

```sh
mkdir -p build/scalar-reaction
cp cases/scalar2d/layered_reaction.yaml cases/scalar2d/layered_capacity.msh build/scalar-reaction/
build/release/eonsim -case build/scalar-reaction/layered_reaction.yaml -prepare build/scalar-reaction/part -parts 2
mpiexec -n 2 build/release/eonsim -case build/scalar-reaction/layered_reaction.yaml -partition build/scalar-reaction/part
```

可执行文件路径按实际 Release 构建目录替换。本例实际 MPI2 运行的 24 个单元、
25 个 owned 节点经独立重积分，得到 `integral(r*u)=1.0000000000000044`，
与源项积分 1 的差为 `4.440892098500626e-15`。`integral(u)=0.41016327065087216`，
节点最小/最大值为 `0.37351625673433947` / `0.44752922308757104`；反应保留
由方程决定的非零均值。

同一运行的 `stage_boundary_flux` 是 FE 梯度重建的 `integral(n·K·grad(u))`，
值为 `-0.005595450885184511`；对应 `stage_flux_balance=0.0055954508851889795`，
而代数 `true_residual=7.874822586412663e-13`。自然条件通过弱式载荷施加，
有限网格上的梯度迹无需逐点等于给定 g。因此这个诊断不能当作自然边界载荷的
弱式源汇差或 KSP 残量，也不能由本次单网格观测推断收敛阶。

实现固定于 [10bccaa4](https://github.com/saitoasukakawaii/EONSim-new/commit/10bccaa49642b9d48317e61ca80bbfdf9be4d396)。
本地 PETSc 3.23.7 Release 的六个不同 CTest 与 32 项 Python 选测检查通过。
`scalar_reaction` 覆盖 10 场景、22 条命令；484 对独立 FE 场值/算法率数值的
最大差为 `5.761169319384862e-11`。P1 的 36 对 MPI1/2 数值最大差为
`1.5543122344752192e-15`；88 个日志诊断值与独立积分的最大差为
`3.869793374633446e-12`，10 个输出源汇平衡点最大误差为
`9.636735853746359e-14`。正区域仅在一个 rank 上、正默认值被全部零覆盖及
实际零反应时的不相容载荷拒绝均有执行证据。

`scalar_reaction_restart` 的 26 项结果、37 条命令包括五次零差恢复、十个
签名变更拒绝与十三个非法输入拒绝。零反应旧配置的跨版本三场景、31 条新命令
比较 1,810 对快照和 340 对历史数值，六次双向恢复均零差；额外 GEN04 容量域
两场景、22 条新命令比较 602 对快照、308 对历史及 20 对 HDF5 dataset 的
132 对数值，四次双向恢复均零差。

固定源码 tree、二进制摘要、命令、独立 oracle 与适用边界见
[FEM-GEN-05 验证记录](../research/data/fem-gen-05/validation.json)。本地数值
结论限于所列固定网格和 1/2 rank；没有新增空间/时间阶、性能或多节点测量。
源码[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47745259936) 已实际通过 **94/94 Release CTest、60/60 Python**，0 数值跳过、0 历史复用；源网站构建按改动范围跳过。最终文档检查与合并状态以
[PR #99](https://github.com/saitoasukakawaii/EONSim-new/pull/99) 为准。
当前不支持负反应、连续或时变反应、非线性反应和材料历史；没有新增拓扑。

## 运行一个混合网格算例

在已恢复的 PETSc/MPI 环境中：

```sh
python cases/scalar2d/generate.py build/scalar-example --n 8 --topology mixed --distorted
build/cloud-3.23.7-debug/eonsim -case build/scalar-example/case.json -prepare build/scalar-example/part -parts 4
mpiexec -n 4 build/cloud-3.23.7-debug/eonsim -case build/scalar-example/case.json -partition build/scalar-example/part
```

生成器支持 `--topology tri|quad|mixed`、`--version 2.2|4.1` 和 `--permuted`。
默认算例为非零 Dirichlet、Neumann、Robin 混合边界的仿射场 patch test。
一般用户问题可用下面配置替换生成目录内的 `case.json`（保存为同目录 `case.yaml`）：

```yaml
mesh: mesh.msh
output: diffusion.vtu
scalar2d:
  mode: diffusion # poisson 为稳态
  diffusivity: 1
  capacity: 1
  dt: 0.02
  steps: 10 # 终止时间=dt*steps
  source: 1
  initial: 2
  boundaries:
    - {region: left, type: neumann, value: 0}
    - {region: right, type: neumann, value: 0}
    - {region: bottom, type: neumann, value: 0}
    - {region: top, type: neumann, value: 0}
time:
  scheme: bdf2 # be / bdf2 / generalized_alpha
solver:
  relative_tolerance: 1.0e-11
  absolute_tolerance: 1.0e-12
```

该绝热单位方形问题有精确解 `u=2+t`，积分随时间增加 t。
`source`、`initial` 和一般边界 `value` 可为常数，或：

```yaml
value:
  polynomial: [1, 2, 3, 0, 0, 0]
  rate: -1
```

其含义为 `(c0+c1*x+c2*y+c3*x²+c4*x*y+c5*y²)*exp(rate*t)`。
当前没有任意表达式解释器。区域系数可用 `regions: {domain: 1, '20': 2}` 指定；
键为二维 physical name 或正整数 tag，未列出的区域采用 diffusivity。capacity 是容量默认值，
可按上文用 `capacity_regions` 覆盖；两个映射独立。

## 边界与零空间

`region` 是一维 physical name 或正整数 tag。每个外边必须显式配置：

- `dirichlet`：`u=value`，支持非零消元；交角处冲突值明确拒绝。
- `neumann`：`n·K·grad(u)=value`，n 为外法向。
- `robin`：`n·K·grad(u)+coefficient*u=value`，coefficient 必须正且有限。

注意这里 Neumann 的 value 是扩散算子使用的外向梯度通量；若将物理扩散通量定义为
`j=-K*grad(u)`，则 `j.n=-value`。
纯 Neumann Poisson 在所有实际单元 reaction 为零时检查离散
`integral(source)+integral(value)=0`，
相容性门槛为 `1e-11*max(1,||assembled_rhs||_1)`；不相容载荷报错。
随后设置 PETSc 常数零空间，仅去除门槛内舍入分量，并将最终解归一为物理体积零均值。
为确保该单一零空间的含义，本实现明确拒绝不连通域；没有逐分量零空间功能。
瞬态质量矩阵或实际单元上的正反应约束常数模态，此时不施加稳态均值归一化。

## Gmsh 规范化与支持子集

文件适配器先生成无 DoF、无 MPI 所有权的 MeshImportData，再进行拓扑/几何/求解能力校验。
外部节点和单元 ID 保留，连接转为本地索引；非连续 ID 和记录顺序不影响物理解。
坐标始终三分量，拓扑维数独立；二维域当前必须位于同一常 z 的 XY 平面。
顺时针 Tri3/Quad4 规范化为逆时针，边界连接依照邻接单元定向，外法向为 `(dy,-dx)/length`。
检查重复顶点/单元、非流形边、外边标记完整性、连通性、退化和反转。
不提供任意几何重叠/自交网格的全局交叉检测，也不自动修补悬挂节点。

支持 Gmsh 2.2 与 4.1 ASCII、data-size=8；4.1 读取 Entities、PhysicalNames、Nodes 和 Elements。
4.1 实体的 physical groups 在规范化层完整保留；当前求解适配器要求每个域单元和外边
恰有一个正 physical group，多组归属明确拒绝。未使用的合法 0–3 维名称保留于分区文件。
拒绝二进制、4.0、参数化节点、周期、Gmsh 自带分区/ghost、高阶以及未支持拓扑。
2.2 仅接受最多两个单元 tags，额外分区 tags 不静默丢弃。

三维仍为原 Tet4 路径，现在也可由规范化 4.1 ASCII 输入；不增加 Hex/Prism/Pyramid 支持。
二维分区为 HDF5 元数据版本 3，三维保留版本 2，并能读取无新增名称/连接偏移数据集的旧 Tet4 文件。
二维文件不能交给旧三维求解器；入口检查物理模型与分区拓扑维数。

## 时间、重启与输出

复用 [G5 时间映射](TIME_INTEGRATION.md)：BE、实际历史步长 BDF2、
一阶 generalized-alpha；alpha 的 stage 标量为独立未知量，端点值和算法导数分别恢复。
Dirichlet 按端点值插值，源项及自然边界在共同 stage 评价；拒绝不提交历史。
checkpoint 保存格式所需完整历史、步长/ready、参数及二维拓扑/所有权签名。
缺字段、改变格式/物理参数/网格或不同分区明确拒绝，不静默改用 BE。
瞬态标量捕获 `LinearSolveFailure` 后由 TimeStepper 按配置有限缩步；稳态直接报错。输入、I/O 等普通异常不因此重试。这与三维非线性驱动将线性/PC 故障作为终止错误的策略不同。

每个接受步写 VTU（Tri=5、Quad=9、边=3）、并行 PVTU 及 PVD 时间序列。
`output.vtu` 为最终接受状态；`output_stepN.*` 为当前运行的各步。
恢复时新序列使用 `output_restartK.pvd` 及同前缀时间片，K 为 checkpoint 步号，
原 PVD 和原时间片不覆盖；`output.vtu` 更新为本次最新状态。
同一个 checkpoint 重复恢复到同一输出前缀会替换同名 restartK 片段；如需保留多条分支轨迹，
使用不同 `-output` 前缀。PVD 仅列本运行接受的步，不虚构未写出的初态/拒绝步。

`stage_boundary_flux` 独立积分有限元梯度；`stage_flux_balance` 为
`integral(capacity*u_dot)+integral(reaction*u_stage)-integral(source)-integral(n·K·grad(u))`。
其中 capacity 使用实际单元值；日志 `integral` 仍是未加权的 `integral(u)`。
P1/Q1 的 `stage_reaction_integral` 按上文反应配置规则输出；无反应时保留旧日志列。
连续 Galerkin 单元梯度通量不保证有限网格上局部守恒，非仿射解的该差值应随加密收敛，
不能把装配残量恒等式当独立通量证据。`l2_error/h1_error` 仅在 manufactured 模式输出。

## 验证入口

`verify_element2d` 对照独立解析质量/刚度矩阵并检查 Gauss 点不足以发现的角点反转。
`mesh_import_verification` 验证坏格式拒绝及 2.2/4.1 Tet4 的 1/2/4 rank 等价。
`scalar2d_space` 验证仿射 patch、畸变混合网格、空间加密、边界通量、纯 Neumann、双材料及并行。
`scalar2d_time` 验证三格式时间阶、事件/完整历史重启、绝热积分守恒及输出。
`scalar2d_failure` 验证真实 KSP 失败、accepted/checkpoint 不污染、缩步重放和旧 PVD/时间片保留。
最终 Debug/Release 与兼容锁结果记录于 [集成验证](FEM_INTEGRATION_VALIDATION.md)，
不将可编译接口或小型参考模型替代这些真实 PETSc/MPI 证据。


## P2 稳态三角形增量（FEM-G2A）

配置 `scalar2d.degree: 2` 选择直边 Tri3 上的二次 Lagrange 场；默认 1 保留 P1/Q1。当前支持稳态 Poisson 与瞬态扩散、Dirichlet、Neumann 与正系数 Robin。FEM-GEN-02 已将统一或按区域指定的标量/张量材料接入 P2，FEM-GEN-05 增加上文静态非负反应；Quad4/混合网格仍明确拒绝。几何仍为三顶点，场具有三个顶点和三个边中点 DoF，不支持高阶 Gmsh 几何输入。

沿用 `-prepare <目录> -parts 2` 和 `-partition <目录>`；准备时必须使用同一份 degree=2 配置。分区 HDF5 保留原几何格式，新增版本 1 的 scalar_p2 组；旧 P1 分区不能直接作 P2 求解，需重新 prepare。串行无 partition 入口使用同一空间构造。

边身份由排序后的原始端点 ID 对定义；owner 为邻接单元 owner 的最小值。求解只读取本 rank 数据，owned 行图包含远程单元贡献。P2 语义 space=3，vertex/edge 与代数编号分离。输出采用六节点二次三角形 VTU/PVTU，PointData 的 entity_first/entity_second 为 Int64 身份端点，顶点两个端点相同，另提供 owner 与 u；不把中点称为导入网格节点。

源码检查点 edfc73c，本地 Debug PETSc 3.23.7 实际 1/2 rank patch 与正弦加密通过；最细 L2/H1 阶为 2.9699/1.9711。证据见 ../research/data/p2-2026-11-01/。云端与主线合并状态以任务队列为准。本轮不构成完整 G2 或性能验证。

### FEM-G2B 边界扩展

Robin 使用同一约定 `n·K·grad(u) + coefficient*u = value`，coefficient 必须有限且正；三节点二次边迹同时生成载荷与对称边界矩阵。全 Robin 问题不要求额外 Dirichlet。

所有边界均为 Neumann 且实际单元反应全零时，先检查离散载荷相容性，再复用 PETSc 常数零空间；不固定任意节点，不修补超出相容性容差的载荷。求解后按实际 FE 体积积分去除常数，制造解也使用相同的物理零均值规范进行误差比较。P2 三角形顶点形函数的积分为零，不能用节点算术平均代替体积平均。实际正反应按 FEM-GEN-05 规则保留真实均值。已有限制为单个连通域；不增加多分量零空间。

实现 d6ec424，本地 Debug PETSc 3.23.7 的 scalar_p2_verification 通过，包含 1/2 rank 全 Robin、纯 Neumann、显式用户载荷与不相容载荷拒绝；云端与合并状态见队列。证据位于 ../research/data/p2-boundaries-2026-11-01/。


### FEM-G2C：P2 瞬态扩散

`degree: 2`、`mode: diffusion` 采用一致质量矩阵，支持 BE、变步 BDF2 和一阶 generalized-alpha。
几何、分区和边空间沿用 G2A；FEM-GEN-04 将 capacity 扩展为上文静态区域正标量，
FEM-GEN-02 中 diffusivity 采用上文静态区域材料契约。将上文统一容量绝热算例的
网格生成为 `--topology tri` 并添加 `degree: 2`，重新 prepare 后即可运行；边界、初态和源项
继续使用现有 polynomial/rate 数据格式。

BDF2 保存前一接受状态与实际步长；alpha 保存算法导数与 ready 标志。首步和事件后的第一步
使用 BE，后续按选定格式推进。alpha 的源项/自然边界在共同 stage 评价，Dirichlet 使用端点
数据的 alpha_f 插值，使恢复的端点满足边界值。`algorithmic_rate` 是算法历史，不等同于精确物理导数。

checkpoint 使用既有 v3 generation 发布协议，增加 P2 空间的整数实体身份、代数编号、owner、
连接及边界标签签名。恢复要求同 rank、同分区、同时间格式和物理数据；缺失/非法历史及空间错配
明确拒绝。线性数值失败按 time_control 有限缩步，重试不推进 accepted 历史；输入与 I/O 错误终止。
瞬态全 Neumann 问题由质量项约束常数模态，保留真实均值，不使用稳态零均值归一化。

每步输出六节点二次三角形 VTU/PVTU；PVD 只登记已接受且写入完成的时间片。
重启序列为 `solution_restartK.pvd` 和相同前缀的时间片，保留原序列；重复从相同 K 恢复到
同一输出前缀仍会替换该恢复分支，保留多个分支时应使用不同 `-output`。分片、索引与 PVD
写入错误集体传播，失败不发布新的全局索引；临时文件可能保留，不承诺整个输出目录的事务回滚。

日志报告端点 time、evaluation_time、accepted_dt、time_order 和物理积分；P2 当前未提供
P1/Q1 的 stage_boundary_flux/stage_flux_balance 诊断，不能据日志字段类比推断已有该功能。

源码 d19a03268577b33ddfb41177037d9bbc1f76d273；本地 PETSc 3.23.7 Debug 分项检查、Release 五项相关检查及 1/2 rank 验证通过。
时间阶使用可精确表示的二次空间制造解：最细级 BE 0.988、BDF2 2.157、alpha（rho=0/0.5/1）
2.157/2.006/1.997；变步 BDF2 另有加密检查。8 项双 rank HDF5 历史/空间故障补验通过。
原始结果、实际命令与 dirty/提交对应关系见 [G2C 证据](../research/data/p2-transient-2026-11-03/source.json)。
没有全量、PETSc 3.19.6、超过 2 rank 的新验收或性能测量。PR 云端验收另记，不把本地证据标为云端结果。


G2C 云端补验：[PR #29](https://github.com/saitoasukakawaii/EONSim-new/pull/29) 的
[run 41582475827](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/41582475827)
在 merge preview b8c1642 上通过 Debug/Release 各 15/15 相关检查；
[精简证据](../research/data/p2-transient-2026-11-03/cloud.json)。PR #29 已合入 main（dff9116）。

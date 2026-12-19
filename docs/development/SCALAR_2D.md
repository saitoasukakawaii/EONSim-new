# 二维标量有限元

本增量提供平面 Tri3/P1、Quad4/Q1 及共边相容混合网格上的 Poisson 与瞬态扩散，
FEM-GEN-05 增加可选的静态非负反应项，FEM-GEN-06 接入静态仿射容量，
FEM-GEN-07 将反应系数扩展为静态仿射函数，FEM-GEN-08 将扩散张量扩展为
静态物理 XY 仿射函数，FEM-GEN-09 为 Robin 系数增加同类空间定律，FEM-GEN-10
将显式源项、初值与边界值扩展到三次多项式，FEM-GEN-11 增加独立区域源项，
FEM-GEN-12 增加连续分段线性时序载荷；FEM-GEN-13 使规定时间表进入非负反应算子，
其[完整输入、运行、stage 与验证说明](FEM_GEN_13_TIME_REACTION.md)单独维护。其余阶段验收状态见对应小节。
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
`K` 在物理 XY 坐标中给出，每个材料区域内可为常量或仿射的对称 2×2 张量，
要求实际单元支撑上严格正定且有限；正数 `k` 等价于 `K=k I`。
capacity 为静态正系数，可按二维材料区域指定常数或
物理 XY 上的仿射函数；未覆盖区域采用默认容量函数。reaction 同样可按区域
指定常数或静态物理 XY 仿射函数，要求实际单元支撑上非负有限。
P1 使用参考三角形，Q1 使用参考正方形上的双线性几何和形函数；Quad4 不拆成三角形。
梯度和 Jacobian 在积分点评价。体积分使用四点 Gauss 的二维张量积，
Tri3 经过 Duffy 映射；边积分使用四点 Gauss。畸变 Q1 的刚度一般不是多项式，
该规则并不声称对任意畸变精确，实际加密与 patch 测试验证其误差。
平面双线性 Quad4 的 detJ 在参考坐标上为仿射函数，因此四角正值检查覆盖整个参考方形。

共享顶点只有一个 H1 标量 DoF；语义 space=2 表示该相容 P1/Q1 空间，
局部基函数由单元类型决定。owned/ghost、完整稀疏行图、AIJ 装配和约束消元复用既有代数层。
默认节点存储仍为 owner 连续、rank 内节点交错，没有实现新的全局内存排列。

## 区域与各向异性材料（FEM-GEN-02）

GEN02 为 `scalar2d.diffusivity` 和 `scalar2d.regions` 的每个值提供正标量或
常对称正定矩阵两种输入；静态仿射对象是下文 GEN08 的扩展：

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

GEN02 的内置 affine/quadratic/sine 制造解支持统一常张量 K，源项使用完整的
`K:Hessian(u)`，包含 `2*Kxy*u_xy`。制造解仍禁止同时指定 regions；
分段扩散材料的解析界面条件应由用户显式给出 source 和边界数据。
GEN02 不包含 K 的连续空间变化，静态仿射 K 及其制造解散度项见 GEN08。
系数随时间变化、非线性和材料历史仍未实现；分区域常容量见 FEM-GEN-04，
物理 XY 上的静态仿射容量见 FEM-GEN-06。

当 K 与 capacity 为常量、reaction 为零、容量/反应区域映射均为空且所有 Robin 梯度为零时，旧各向同性配置继续走原标量局部算术及 checkpoint 签名；矩阵 `[[k,0],[0,k]]`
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

本节常量形式的默认 capacity 和每个覆盖值都必须是正有限标量，不接受数组。
严格的静态仿射对象是 FEM-GEN-06 新增形式，规则见下文；不支持任意表达式或函数。
键按 dimension=2 的唯一 physical name 或正整数 tag 解析；名称与数字解析到
同一个 tag 时，在同一映射内重复指定会拒绝。扩散与容量两个映射可覆盖相同或
不同的 tag，各自独立回退默认值。指定但全局没有单元的 tag 会拒绝；某 rank
没有该区域单元是合法情况。名称解析后的规范整数 tag 用于签名，不依赖 YAML
映射顺序或名称/数字的等价写法。

`ScalarMaterialPlan` 在准备阶段按本地单元原序保存 `cell_capacities`。
名称、重复项与系数检查先完成本地错误同步，再对两种系数配置 tag 的排序并集
逐项进行全局存在性检查；不能因本地没有该区域而跳过集合调用。本节常量路径每次试算用同一
`c_cell/effective_dt` 构造一致质量矩阵和历史载荷，保留原除法顺序；容量不进入
自然边界通量。试算产生的非有限局部矩阵或载荷沿 FEM-GEN-03 的装配数据阶段共同报告。

GEN04 的内置 manufactured 可与 `capacity_regions` 同用，K 仍须统一常量；无反应时源项在 stage
时刻按单元计算 `c_cell*manufactured_rate*u - K:Hessian(u)`。显式 `regions`
与 manufactured 的原禁止规则保持；GEN08 的全域仿射 K 另加下文散度项。
P1/Q1 的 `stage_flux_balance` 使用同一
单元容量计算率项；P2 仍没有这项日志诊断。

容量在一次运行中静态不变，BDF2 保存的仍是 u 的接受历史，alpha 保存的仍是
u 的算法导数，不保存容量加权场。在本节常量 K 路径中，所有容量/Robin 梯度为零、reaction 为零且 `reaction_regions` 为空时，
省略 `capacity_regions` 或写 `{}` 保留旧的
checkpoint 签名域、参数序列及统一容量算术。有非空覆盖时，P1/Q1 使用
`scalar2d-capacity-v1-`、P2 使用 `scalar-p2-capacity-v1-` 签名前缀；签名包含
默认 K、扩散区域、默认 capacity 和全部规范化容量覆盖。即使默认值未被实际
单元使用，或某个覆盖区域不在当前 rank 上，也记录其配置身份。修改这些系数
会拒绝原 checkpoint；非空覆盖即使都等于默认值，也采用新签名域。
checkpoint dataset、P2 整数空间身份、同分区恢复和 accepted/trial 协议沿用。
若同时启用下文的反应签名域，则在完整 K/c 身份之后继续记录反应配置；
FEM-GEN-06 的非零容量梯度使用优先级更高的完整仿射容量域；FEM-GEN-07
的非零反应梯度再优先于该域，GEN08 的非零扩散梯度优先于上述材料域，
GEN09 的非零 Robin 梯度优先于上述材料域；GEN10 的非零三次输入再优先于这些域，
具体参数内容见各节。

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
FEM-GEN-04 的上述验收仅覆盖静态区域常容量；仿射扩展另见 FEM-GEN-06。
时变容量、非线性热容、焓或材料历史仍未实现。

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

本节常量形式的默认值和覆盖值必须是有限非负标量，零覆盖合法；负数、NaN、
无穷、数组和任意表达式均不接受。严格仿射对象由下文 FEM-GEN-07 扩展。
键为 dimension=2 的唯一 physical name 或正整数 tag。三个系数
映射分别回退默认值，可覆盖相同或不同的区域；同一映射内的名称/数字别名重复
会拒绝。即使覆盖值为零，其配置区域也必须全局存在。本地没有该区域单元合法。
`ScalarMaterialPlan::cell_reactions` 按单元原序缓存反应定律；准备阶段先同步局部
错误，再按 K/c/r 标签的排序并集共同检查存在性，积分点不解析名称或通信。

### 质量与反应有不同的历史语义

本节容量在单元内为常数时，令 `M_e` 为未加容量权重的一致质量矩阵，
`K_e` 为扩散刚度，`q=effective_dt`。
省略边界项时，瞬态局部系统为

\[
A_e=K_e+(c_e/q)M_e+r_eM_e,\qquad
b_e=f_e+(c_e/q)M_eu_{\mathrm{reference}}.
\]

反应只增加当前未知量的矩阵贡献，不能把 r 并入历史载荷系数。稳态没有质量
和历史项，仍保留 `r_e*M_e`。alpha 的反应作用于 stage 未知量，端点恢复与
非零 Dirichlet 的端点到 stage 映射沿用。BDF2 历史仍保存 u，alpha 历史仍保存
u 的算法导数；没有反应材料历史或新增 checkpoint dataset。

统一常 K 的内置 manufactured 允许同时使用容量与反应区域；单元常容量时，源项
在 stage 时刻取 `c_cell*manufactured_rate*u - K:Hessian(u) + r_cell*u`。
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
跳过反应乘加，保留旧日志列。未启用下文仿射容量/扩散/Robin 域时，继续使用原 K/c 决定的
签名域和参数序列。`+0` 与 `-0` 采用同一反应签名数值。

在 K、容量、反应与 Robin 的全部梯度为零时，默认 reaction>0 或反应映射非空则分别启用 `scalar2d-reaction-v1-` 和
`scalar-p2-reaction-v1-`。新域记录完整 K/c/r 默认值及三个规范化映射的数量、
排序 tag 与系数，包括本 rank 没有的区域和未被单元使用的默认值。非空全零
覆盖仍属于新配置身份；改变默认值、增删或修改覆盖都须拒绝原 checkpoint。
数值相同的名称/数字区域写法以及反应的两种带符号零保持同一规范身份。

P1/Q1 在默认常量 reaction>0、反应映射非空或 FEM-GEN-07 的任一反应梯度非零时
追加 `stage_reaction_integral=integral(r*u_stage)`，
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
FEM-GEN-05 的证据限于单元常反应，静态仿射反应见 FEM-GEN-07。
实际支撑上的负反应、时变或非线性反应和材料历史仍不支持；没有新增拓扑。

## 静态仿射容量（FEM-GEN-06）

现有 P1/Q1、共形混合网格和直边 Tri3/P2 可在物理 XY 坐标上使用
`c(x,y)=c0+gx*x+gy*y`。`capacity` 与 `capacity_regions` 使用同一种输入：

```yaml
scalar2d:
  mode: diffusion
  diffusivity: [[3, 1], [1, 2]]
  capacity: {constant: 1, gradient: [1, 2]}
  capacity_regions:
    right_material: {constant: 4, gradient: [-0.5, 1]}
```

仿射对象严格要求 `constant` 和长度为 2 的 `gradient`，两键均必填；未知键、
重复键、数组长度错误、非标量分量和非有限系数均拒绝。没有表达式、时间 rate、
z 分量或参考单元坐标含义。原正有限数值仍是合法容量。区域条目覆盖整套容量
函数，例如把 `right_material` 改为 `2` 就在该区域使用常量 2，不叠加默认梯度。
不同区域可连续，也可在共形界面跳跃；没有新增界面状态或通量项。

梯度非零时，截距可以为零或负数，只要实际支撑单元上的容量为正有限。例如
`{constant: -1, gradient: [1, 0]}` 在 `2<=x<=3` 的网格上取值为 1 到 2。
全部实际区域都有覆盖时，未使用的仿射 fallback 只检查系数合法性，不在无支撑
位置求值。名称、二维 tag、别名重复及全局区域存在性沿用；本地无区域仍合法。
梯度全零时规范为旧正常量，constant 必须为正有限；带符号零采用同一身份。

### 单元支撑正性与准备边界

求解准备检查每个实际单元的全部几何角点。Tri3 的三个重心形函数和 Q1 的
四个几何形函数在参考域内均非负且和为 1，物理坐标由它们插值得到；对仿射 c，
因此有 `c(x(xi))=sum_a N_geometry_a(xi)*c(x_a)`。所有角点严格为正即可保证
整个单元为正。P2 仍是三顶点直边几何，不能用其可能为负的二次场形函数替代
这个几何论证。角点为零也必须拒绝，不能仅因内部 Gauss 点为正而接受。

实现仍逐一验证实际积分点求值为正有限，防止浮点溢出或消减后的非法值进入
质量项。`-prepare` 对容量执行语法与系数合法性检查，不证明实际网格上的正性；
这项检查在 solve 的 `Scalar geometry` / `P2 geometry` 的 `local_stage` 中执行。
单 rank 出错先同步首个失败 rank 和原因，再终止；没有新增 collective。
K/c/r 标签存在性归约仍位于本地错误同步之后。

### 积分点容量、时间历史与配置身份

`ScalarCapacity2D` 保存一个截距和两个梯度分量；`ScalarAssemblyCell::capacities`
按原 16 个积分点的顺序缓存静态 c。令 `M_c,e=integral(c*N_i*N_j)`，
`R_e=integral(r*N_i*N_j)`，省略边界项的瞬态系统为

\[
A_e=K_e+M_{c,e}/q+R_e,\qquad
b_e=f_e+(M_{c,e}/q)u_{\mathrm{reference}},\quad q=\mathrm{effective\_dt}.
\]

每个积分点以同一 `c_q/q` 累加质量矩阵和历史载荷。常量单元仍在原单元循环位置
只做一次除法；仿射单元逐点除，保留既有局部乘加次序。两驱动通过
GEN06 的 `source(cell,point,c_q)` 使用同一缓存，统一常 K 的 MMS 为
`c_q*manufactured_rate*u-K:Hessian(u)+r_cell*u`；不新增 `grad(c)` 或 `partial_t(c)` 项。
P1/Q1 的 stage 容量率和制造源项诊断读取同一缓存，反应与边界通量定义不变。
容量静态不变，BDF2 继续保存 u，alpha 继续保存 u 的算法率；端点恢复、lifting、
接受/重试协议和 checkpoint dataset 均沿用。

K、反应与 Robin 的全部梯度为零且任一配置容量梯度非零时，使用 `scalar2d-affine-capacity-v1-` /
`scalar-p2-affine-capacity-v1-`。新域记录完整 K/c/r 默认值和排序后的规范映射，
容量记录截距及 XY 梯度，包括未使用 fallback 和本 rank 没有的区域。所有配置
梯度均为零时保留原各域与参数次序；`{constant: 2, gradient: [0, -0]}` 与 `2`
规范等价。新域不使用当前单元采样值代替完整配置身份。

缓存每本地单元增加 16 个 double，容量模型相较原单值增加两个梯度分量。
没有增加 DoF、稀疏图或时间历史；尚无速度、峰值内存或扩展性测量。

### 仿射容量示例与验证状态

[affine_capacity.yaml](../../cases/scalar2d/affine_capacity.yaml) 复用
[layered_capacity.msh](../../cases/scalar2d/layered_capacity.msh)：单位方形 mixed
P1/Q1、`c=1+x+2y`、K=`[[3,1],[1,2]]`、u0=2、source=1、reaction=0，四边零 Neumann。
配置 BDF2、`dt: 0.035`、`steps: 4` 和请求步长 `[0.03,0.05,0.02,0.04]`，
目标端点为 `[0.03,0.08,0.10,0.14]`；`dt*steps` 决定终时，请求步长不延长终时。

```sh
mkdir -p build/scalar-affine-capacity
cp cases/scalar2d/affine_capacity.yaml cases/scalar2d/layered_capacity.msh build/scalar-affine-capacity/
build/release/eonsim -case build/scalar-affine-capacity/affine_capacity.yaml -prepare build/scalar-affine-capacity/part -parts 2
mpiexec -n 2 build/release/eonsim -case build/scalar-affine-capacity/affine_capacity.yaml -partition build/scalar-affine-capacity/part
```

可执行文件路径按实际构建目录替换。静态 c 的全 Neumann 储量满足
`d/dt integral(c*u)+integral(r*u)=integral(source)+integral(value)`。
本例 `E(0)=2*(1+1/2+1)=5`，因此理论目标 `E(t)=5+t`，终值为 5.14；
场 u 一般不均匀，日志 `integral` 仍为 `integral(u)`。应重积分输出 FE 场检查 E，
不能把源项装配和作为独立守恒证据。

本例实际 MPI2 运行已完成四步，输出为 24 个单元、25 个 owned 节点；独立五点
积分得到最终 `E=5.139999999999994`，四端点最大储量误差为
`6.217248937900877e-15`，相应离散 BDF 储量率对 1 的最大差为
`4.598543767997398e-13`。末步日志的重建梯度 `stage_flux_balance` 为
`-0.002256073797067215`；它与给定自然载荷的弱式储量关系及代数残量含义不同。

本地 Release 构建及六项不同 CTest（`scalar_operator_oracles`、`scalar_capacity`、
`scalar_capacity_restart`、`scalar_reaction`、`scalar_affine_capacity`、
`scalar_affine_capacity_restart`）已通过，33 项 Python 选测检查通过。
新增数值 gate 首次执行 6 场景、12 条命令、24 个
接受步：416 对场/算法率数值最大差 `3.185229857649574e-11`，80 个诊断值最大差
`1.1022294188478554e-12`，8 个实际储量点最大误差 `1.7763568394002505e-15`，
36 对 MPI1/2 数值最大差 `3.1086244689504383e-15`。平移 P2 例的实际输出域为
`x=[2,3]`、`y=[1,2]`，负截距容量在有效角点上取值范围为 0.5 到 2.5。

对独立参考轨迹改用质心容量，六例的最大场差范围为
`[0.0037064997491391694,0.24470943483490615]`；忽略梯度的五例范围为
`[0.031773335369612354,1.22620230370908]`。这是独立参考的灵敏度检查，
没有修改生产可执行程序注入故障；负截距例不执行不合法的负常容量参照。
GEN05 零梯度跨版本对照的两场景、22 条新命令已通过：602 对快照、308 对历史、
20 对 HDF5 dataset 的 132 对数值均零差，四次双向恢复成功。

新增 `scalar_affine_capacity_restart` 有 33 项结果、43 条命令，其中 14 条
成功命令、29 条预期拒绝。Q1 alpha 与 P2 BDF2 的四次恢复比较 172 对场/率及
92 对历史数值，全部零差；断点前的 86 对场/率与 46 对历史数值也全部零差。
十二项签名变更拒绝覆盖完整 K/c/r 身份，包括未使用 fallback；十三项非法
配置拒绝覆盖格式、系数和区域身份。另有两个单例区域正对照及四项单 rank
几何拒绝：P1 零角点、P2 负角点和两空间的有限系数求值溢出均准确报告 rank 1。
零/负角点例的内部 Gauss4/Gauss5 采样仍为正，证明只查内部点会漏掉这些配置。
原检查点、输出和分区的保护检查通过，非法求解没有发布字段或新检查点。

远端实现固定于 [63cd861f73f98e9443d80d33f3537b45e81473f3](https://github.com/saitoasukakawaii/EONSim-new/commit/63cd861f73f98e9443d80d33f3537b45e81473f3)，
其 tree `c174320bbd45188854f826680511b5cbc6837d7d` 与原本地实现
`fdeef04685f63b743fa39c3450e2ad4eae7807da` 完全相同，基线为
`d8571036491501dc73b39cea4126320d5c1e6c3d`。已测二进制 SHA256 为
`73166911b873f6c07dc41c0227a0129446bbd263fc7faf26fe3419cd33f61989`。
本轮恢复工作区后核对源码与证据指纹一致，复用上述原本地通过证据，未重跑本地数值项。
此前自动审批曾阻止公开上传；用户随后明确批准将本次改动公开到
`saitoasukakawaii/EONSim-new`。[PR #100](https://github.com/saitoasukakawaii/EONSim-new/pull/100) 已由账户 `saitoasukakawaii` 于北京时间 2026-12-07 13:27:49 合并为 [9362bd2c2ab80f9400b73ad1d7a44b7afb69dd88](https://github.com/saitoasukakawaii/EONSim-new/commit/9362bd2c2ab80f9400b73ad1d7a44b7afb69dd88)，
合并 tree 仍为 `c174320bbd45188854f826680511b5cbc6837d7d`，父提交为上述开发基线；
源码分支已删除。
源码[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47754037574) 已实际通过
**96/96 Release CTest、61/61 Python**，0 数值跳过、0 历史复用。plan、summary、
selected-inventory、JUnit、CTest dashboard 和 receipt 六路 96 项名称集合一致，
全部来源指向本 run 与 checkout `70f53398abcbd68acfac6c892d1640a69656fad5`，
其 tree 与实现相同；三个 artifact ZIP 的字节数和 SHA256 已按 API 元数据核对。
远端 JUnit 报告新增数值 gate 为 6 场景/12 命令，恢复 gate 为 33 场景/43 命令；
上文精细误差继续引用原本地证据，不计为远端新增测量。

源码阶段的[网站任务](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47754037486) 仅执行改动判定，
网站构建和 Markdown/草稿隔离步骤按范围跳过。源码的 96 项 CTest、61 项 Python
及其来源已随 PR #100 冻结。后续记录基于 `main@9362bd2c2ab80f9400b73ad1d7a44b7afb69dd88`
通过独立纯文档补充 PR 交付；纯文档范围的 required/new numerical 均为 0，
不把源码的 96 项证据计作跨 PR 复用。完整网站构建、四项保护检查和文档合并结果
在对应补充 PR 的实际记录中归档。

原始新数值和恢复证据分别为 `build/fem-gen-06-release/scalar_affine_capacity/evidence.json`
和 `build/fem-gen-06-release/scalar_affine_capacity_restart/evidence.json`；源码身份、
命令、摘要与交付状态见 [FEM-GEN-06 验证记录](../research/data/fem-gen-06/validation.json)。已知数值范围是所列
固定小网格和 1/2 rank，没有新的空间/时间加密阶。时变/非线性容量、更高次空间
系数、连续 K、新拓扑及性能资格均未在 GEN06 扩展；静态仿射 r 见 GEN07，
静态仿射 K 见 GEN08。

## 静态仿射反应（FEM-GEN-07）

现有 Tri3/P1、Quad4/Q1、共形 P1/Q1 混合网格及直边 Tri3/P2 支持物理 XY 上的
静态反应定律 `r(x,y)=r0+gx*x+gy*y`。`reaction` 与 `reaction_regions` 接受
同一种严格输入，区域覆盖整套反应定律，独立于 K 与 capacity：

```yaml
scalar2d:
  mode: poisson
  reaction: {constant: 0, gradient: [1, 0]}
  reaction_regions:
    right_material: {constant: 2, gradient: [0, 0.5]}
```

`constant` 与两个分量的 `gradient` 均必填且逐项有限；未知键、重复键、缺字段、
错误维数和非标量分量均拒绝。不支持任意表达式、时间 rate、z 分量或参考坐标函数。
原有限非负标量仍有效，省略 reaction 仍为零。区域值 `0` 完整替换默认函数，
不会继承默认梯度；名称、数字别名、全局标签存在性及本地空区域规则沿用。

### 非负支撑、积分点装配与定解

零梯度要求截距非负。非零梯度允许负截距，只要实际使用它的单元上反应非负有限；
例如 `r=-2+x` 在 `2<=x<=3` 的网格上合法。未使用的仿射默认值仅做系数检查，
不在无支撑位置求值。零点、零边界和全零区域均合法，不能套用容量的严格正性。

求解准备检查实际单元全部几何角点及 16 个体积分点。仿射物理函数在 Tri3/Q1
几何中是角点值的凸组合，因此角点非负覆盖整个单元；P2 仍使用三顶点直边几何。
只检查内部 Gauss 点不足以排除负角点。实际积分点另作非负和有限检查，阻止
溢出或消减后的非法值进入装配。错误在现有 `Scalar geometry` / `P2 geometry`
本地阶段共同报告；`-prepare` 对反应只验证语法和系数，不证明实际域非负。

`ScalarAssemblyCell::reactions` 与原积分次序一致，源项回调变为
`source(cell,point,c_q,r_q)`。反应矩阵为 `R_e=integral(r*N_i*N_j)`，
质量/历史项仍只含 c；不将 r 并入 `effective_dt` 或 reference 历史载荷。
统一常 K 的 MMS 使用 `c_q*manufactured_rate*u-K:Hessian(u)+r_q*u`，
不新增 `grad(r)` 项；自然通量、lifting、BDF2 历史与 alpha 阶段语义保持。
P1/Q1 的阶段反应积分读取相同缓存；日志 `integral` 仍为端点 `integral(u)`。

稳态全 Neumann 在局部错误同步和标签检查之后，对实际缓存的 `any(r_q>0)`
作全局归约。任一 rank 上有实际正反应即可约束现有连通域的常数模态，即使
截距或整个边界上的 r 为零。所有实际 r 为零时保留原 `1e-11` 载荷相容性检查
和无容量权重的 FE 零均值规范；未使用默认值不能决定零空间。没有增加按连通
分量的多零空间支持，也没有把极小正反应裁剪为零。

### 配置身份与兼容范围

当全部扩散与 Robin 梯度为零而任一配置反应梯度非零时，包括未使用默认值，使用
`scalar2d-affine-reaction-v1-` / `scalar-p2-affine-reaction-v1-`。
该域优先于仿射容量域，记录完整 K、完整容量截距/XY 梯度三元组、完整反应
截距/XY 梯度三元组，以及各映射数量和排序后的规范 tag；容量为常量时也记录
其两个零梯度。默认值未被实际单元使用、某区域不在当前 rank 上，仍保留全部
配置身份。更改其中任一物理系数都必须拒绝原 checkpoint，不能以采样值代替配置。

K、反应与 Robin 的全部梯度为零时保留 GEN06 及更早版本的签名域、参数次序和常量算术；
`{constant: 2, gradient: [0, -0]}` 与 `2` 等价，所有带符号零规范化。
没有增加 checkpoint dataset、时间状态、DoF 或稀疏图。新增缓存每本地单元
占 16 个 double，反应定律比原单值多两个梯度分量；未测量速度或峰值内存。

### 仿射反应示例与验证状态

[affine_reaction.yaml](../../cases/scalar2d/affine_reaction.yaml) 复用
[layered_capacity.msh](../../cases/scalar2d/layered_capacity.msh) 的单位方形共形
P1/Q1 混合网格，取 `r=x` 于左半区、`r=2+0.5*y` 于右半区，统一
`K=[[3,1],[1,2]]`、source=1、四边零 Neumann。左外边界 r=0 合法，内部正反应
确定真实均值。取常数检验函数得到稳态参照 `integral(r*u)=1`；u 一般不均匀。

```sh
mkdir -p build/scalar-affine-reaction
cp cases/scalar2d/affine_reaction.yaml cases/scalar2d/layered_capacity.msh build/scalar-affine-reaction/
build/release/eonsim -case build/scalar-affine-reaction/affine_reaction.yaml -prepare build/scalar-affine-reaction/part -parts 2
mpiexec -n 2 build/release/eonsim -case build/scalar-affine-reaction/affine_reaction.yaml -partition build/scalar-affine-reaction/part
```

替换实际 Release 可执行文件路径。该混合网格示例不能直接用于 degree=2；P2
仍需全三角网格和对应分区。上述源汇关系应从实际输出场与 r 重新积分，不能把
重构边界梯度的 `stage_flux_balance` 或线性真残量当作同一个量。

实现固定于 [2ecfaec4](https://github.com/saitoasukakawaii/EONSim-new/commit/2ecfaec43ad14d0e794ff71c5d94362bef6244df)。
本地新增数值 gate 11 场景/24 命令、重启 gate 55 项结果/97 命令通过；同版/跨版恢复零差，mixed 示例实际 integral(r*u)=1.0000000000000033。独立误差、命令、原始身份与远端资格见[验证收据](../research/data/fem-gen-07/validation.json)。
GEN07 范围限于静态物理 XY 仿射反应和既有空间，未扩展连续 K；静态仿射 K
见 GEN08。时变、非线性、更高次反应、新拓扑及多连通分量零空间仍未实现，
没有新的收敛阶、性能或多节点资格声明。

## 静态仿射扩散（FEM-GEN-08）

Tri3/P1、Quad4/Q1、共形 P1/Q1 混合网格及直边 Tri3/P2 支持
`K(x,y)=K0+x*Gx+y*Gy`。坐标是网格的物理 XY 坐标，截距相对于原点定义，
不会按单元中心或区域中心平移。`diffusivity` 与 `regions` 的每个值均可使用
原正标量、原常 SPD 矩阵，或严格的仿射对象，例如以下材料配置片段：

```yaml
scalar2d:
  diffusivity:
    constant: [[3, 1], [1, 2]]
    gradient:
      - [[1, 0.2], [0.2, 0.5]]  # Gx = dK/dx
      - [[0.5, 0.1], [0.1, 1]]  # Gy = dK/dy
  regions:
    right_material:
      constant: 2
      gradient: [0.25, [[-0.2, 0], [0, -0.2]]]
```

`constant` 与 `gradient` 都必需，后者恰有两个系数。三个系数各自可为有限标量
或有限、严格对称的 2×2 数组；标量 a 表示 aI，因此导数标量允许零和负数。
`Gx/Gy` 无须正定。解析器拒绝缺字段、未知/重复键、错误维数、非有限值和
不对称矩阵，不自动对称化或裁剪特征值。没有任意表达式、时间 rate 或 z 梯度。
区域覆盖整套定律，写常量就清除该区域的默认梯度；三个材料映射独立，名称/数字
别名、全局 tag 存在性和某 rank 无该区域单元的规则沿用。

### 实际支撑上的严格 SPD 与缓存

零梯度对象必须像旧常材料一样在配置阶段通过 SPD 检查，包括未使用的默认值。
非零梯度允许非 SPD 的 K0，只要实际使用该定律的单元上 K 严格 SPD 且有限。
检查每个实际几何顶点，再检查体积分点和外边积分点；**奇异角点也拒绝**。
Tri3 及合法 Q1 的几何形函数非负且和为一，仿射 K 因而是角点张量的凸组合；
SPD 张量集合的凸性使角点检查覆盖整个闭单元。P2 的场基函数可取负值，
但其几何仍为 Tri3，不改变这一证明。只检查内部 Gauss 点不能排除非法角点。

`ScalarDiffusionLaw2D` 保存定律，`ScalarDiffusion2D` 继续表示已验证的点张量。
实际支撑检查在 solve 的既有 geometry `local_stage` 中完成，先同步局部错误
再进入后续集合操作；`-prepare` 对仿射 K 只做语法/系数检查，仍执行原网格和
分区准备。有限系数在实际坐标求值溢出也拒绝；未使用默认值不在无支撑位置求值。
正定判断复用归一化乘积和舍入余量比较，不用容差将非正定矩阵变为正定。

每个单元按原 16 点顺序缓存 K，每条外边按原 4 点顺序缓存相邻单元的 K。
刚度、MMS 和 P1/Q1 重构梯度通量诊断读取对应点值。导入把外边端点排成相邻
CCW 单元边方向，分区保留次序，因此边缓存与诊断的参考边积分点顺序一致。
这些采样缓冲分别保存 48 和 12 个 double 分量；另有每单元两个散度分量及
law 的常量点缓存，未测量总内存或运行速度，不据此声称加速。

### 弱式、制造解与自然边界

扩散刚度仍为 `A_K,ij=integral(grad(N_i)^T*K(x,y)*grad(N_j))`。
弱式内核直接使用积分点 K，不另加 `grad(K)` 项。制造解从强式构造源项，必须使用

\[
\nabla\!\cdot(K\nabla u)
=K_{xx}u_{xx}+2K_{xy}u_{xy}+K_{yy}u_{yy}
+(\partial_x K_{xx}+\partial_y K_{xy})u_x
+(\partial_x K_{xy}+\partial_y K_{yy})u_y.
\]

因此 MMS 源项是 `c*u_dot - K:Hessian(u) - div(K)·grad(u) + r*u`。
内置 affine/quadratic/sine 允许单一全域仿射 K；仍禁止同时指定 `regions`，
分段 K 必须显式给出 source 和边界数据。`div(K)` 只在 MMS 需要时计算并在
局部准备阶段检查有限性；显式 source 不因未使用的导数和溢出而被额外拒绝。
自然边界的 MMS 在实际边积分点使用 K；显式 Neumann value 已是 `n·K·grad(u)`，
Robin value 已是 `n·K·grad(u)+alpha*u`，不得再次乘 K。

K 在一次运行中静态不变，不引入 K 的时间导数、材料历史或加权未知量。
BE、变步 BDF2、generalized-alpha、端点恢复和 Dirichlet lifting 沿用；
历史载荷仍只由容量质量矩阵产生。既有连通域中 SPD 扩散的常数模态规则不变，
稳态全 Neumann 是否需要零空间仍由实际反应等既有条件决定。

### 完整身份与六类历史域

所有 Robin 梯度为零而任一配置扩散梯度非零时，包括未使用默认值，选择
`scalar2d-affine-diffusion-v1-` / `scalar-p2-affine-diffusion-v1-`。
新域记录默认 K 和所有规范 tag 排序的区域 K，每个 K 按 K0/Gx/Gy 各自的
`(xx,xy,yy)` 顺序写入九个系数；同时记录完整 c/r 截距与 XY 梯度三元组、
各映射数量和全部区域，不因常量或本 rank 未使用而省略。签名不依赖当前采样值。

当所有 K 与 Robin 梯度为零时，按原条件选择下面六类历史签名，参数次序和常量算术保留：

| 历史族 | P1/Q1 前缀 | P2 前缀 |
|---|---|---|
| 各向同性基线 | `scalar2d-` | `scalar-p2-v1-` |
| 张量/区域材料 | `scalar2d-material-v2-` | `scalar-p2-material-v2-` |
| 区域容量 | `scalar2d-capacity-v1-` | `scalar-p2-capacity-v1-` |
| 常反应 | `scalar2d-reaction-v1-` | `scalar-p2-reaction-v1-` |
| 仿射容量 | `scalar2d-affine-capacity-v1-` | `scalar-p2-affine-capacity-v1-` |
| 仿射反应 | `scalar2d-affine-reaction-v1-` | `scalar-p2-affine-reaction-v1-` |

P1/Q1 原各向同性区域特例与 P2 区域材料分支均保留。`k`、`[[k,0],[0,k]]`
及其零梯度对象的等价写法保持原身份，signed zero 在系数身份中规范化。
常量求值直接返回已验证点缓存，不引入坐标乘加或重复 SPD 检查。
没有新增 checkpoint dataset、DoF、稀疏图或跨分区恢复能力。

### 可运行混合网格示例与本地证据

[affine_diffusion.yaml](../../cases/scalar2d/affine_diffusion.yaml) 复用
[layered_capacity.msh](../../cases/scalar2d/layered_capacity.msh)，取精确稳态
`u=1+x+2*y`。使用上面默认 K，得到
`K*grad(u)=(5+1.4*x+0.7*y, 5+1.2*x+2.1*y)`，所以 source=-3.5。
左边给 Dirichlet，底/顶给外向 Neumann，右边给系数 0.75 的 Robin；其 value
为 `5.75+2.15*x+2.2*y`。在锁定 Release 环境中从仓库根目录运行：

```sh
mkdir -p build/scalar-affine-diffusion
cp cases/scalar2d/affine_diffusion.yaml cases/scalar2d/layered_capacity.msh build/scalar-affine-diffusion/
build/fem-gen-08-release/eonsim -case build/scalar-affine-diffusion/affine_diffusion.yaml -prepare build/scalar-affine-diffusion/part -parts 2
mpiexec -n 2 build/fem-gen-08-release/eonsim -case build/scalar-affine-diffusion/affine_diffusion.yaml -partition build/scalar-affine-diffusion/part
```

按实际构建目录替换可执行文件路径。此 mixed 网格不能用于 degree=2；P2 仍需
全三角形网格和对应分区。实际 MPI2 运行有 24 单元、25 个 owned 节点，最大
节点误差 `2.7342572650468355e-12`；独立输出积分 `integral(u)=2.5000000000000133`，
外向 conormal 积分 `3.50000000000089`。日志 `stage_flux_balance=-8.899547765395255e-13`，
线性真残量 `1.0793897281415803e-11`；两者是不同诊断量。

生产源码固定于 [6b2f2296](https://github.com/saitoasukakawaii/EONSim-new/commit/6b2f2296b9539828f53a6f433576d7dd7d333ee2)。
本地锁定 PETSc 3.23.7 Release 新数值 gate 13 场景/26 命令通过，覆盖 P1 BE、
Q1 alpha、P2 BDF2、显式源与 MMS 对照、移位非 SPD 截距、四种分层空间及
畸变 Q1 patch；场/算法率比较最大差 `2.141931076948822e-10`，保持原 P1/Q1
`2e-9`、P2 `2e-8` 门槛。恢复 gate 最终 95 项结果/143 命令通过，含 4 次新域
和 12 次六类历史域恢复，场/历史零差；52 项身份改变、21 项非法配置、6 项
单 rank 几何错误均预期拒绝。GEN07 双向探针另有 2 场景/22 命令、4 次恢复，
602 个场/率值、230 个历史值及 20 对 checkpoint dataset 的 132 个值均零差。

首次恢复 gate 在任何结果产生前因 OpenMP Error #15 启动失败；原失败收据已
保留，最小重放及随后顺序执行成功，源码、门槛、依赖与环境未为此修改，根因
尚未证实。完整命令、二进制哈希、原始收据和交付状态见
[GEN08 验证记录](../research/data/fem-gen-08/validation.json)。上述精细误差引用本地证据；
远端源码资格跟踪 [run 47765497815](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47765497815)，
最终检查与合并状态以 [PR #103](https://github.com/saitoasukakawaii/EONSim-new/pull/103) 为准。范围限于现有二维空间与静态仿射
SPD K；时变/非线性/更高次 K、半正定或不定扩散、新拓扑、性能和多节点资格未扩展。

## 静态仿射 Robin（FEM-GEN-09）

Tri3/P1、Quad4/Q1、共形 P1/Q1 混合网格及直边 Tri3/P2 的 Robin 条件支持
`n·K·grad(u)+alpha(x,y)*u=g`，其中 `alpha=a0+ax*x+ay*y`。坐标使用网格物理 XY，
截距相对于原点定义，不随边中心平移。`coefficient` 可继续写正有限标量，或使用
严格的仿射对象；以下为单位方形右边界的配置片段：

```yaml
scalar2d:
  boundaries:
    - region: right
      type: robin
      coefficient:
        constant: 2
        gradient: [0.5, 1.25]
      value: {polynomial: [7, 2.5, 5.25, 0.5, 2.25, 2.5]}
```

`constant` 和 `gradient` 均必填，gradient 必须恰含两个有限数；截距也须有限。
缺字段、未知/重复键、错误形状、NaN/Inf 均拒绝，不支持任意表达式、rate 或
z 梯度。每个 Robin 条件必须明确填写 coefficient；Dirichlet/Neumann 不允许
该字段。region 仍解析为 dimension=1 的规范 tag；名称/数字别名重复或全局
不存在的标签均拒绝，某 rank 没有该标签的边是合法情况。

`ScalarRobinCoefficient2D` 的默认构造仅给非 Robin 条件保存未使用的零 sentinel。
这不允许用户写 `coefficient: 0`：显式常量及零梯度对象必须严格正有限；
`{constant: 2, gradient: [0, -0]}` 与 `2` 等价，求值直接返回常量，不做坐标乘加。
三个系数中的 signed zero 均规范化。非零梯度对象允许零或负截距，实际合法性
由下面的边界支撑检查决定。

### 只在实际闭直边上要求正性

Robin 系数只作用于配置的外边，不要求它在原点、相邻单元内部或其他边界的
延拓为正。例如单位方形右边 `x=1` 上 `alpha=-1+2*x` 恒为 1，虽然左边延拓为负，
仍满足该 Robin 条件的支撑要求。对任意实际直边的端点 p0、p1，

\[
\alpha((1-s)p_0+s p_1)=(1-s)\alpha(p_0)+s\alpha(p_1),\qquad 0\le s\le1.
\]

因此两端严格正即可保证整个闭边为正。P2 的场迹基函数允许取负值，但几何仍是
直线段，不影响上述凸组合证明。**零端点也拒绝**，不能只靠内部 Gauss 点判断。
solve 的 geometry `local_stage` 检查 Robin 端点，并复验实际四个边积分点的
正有限性，捕获有限输入在物理坐标求值时的溢出；不会对非 Robin 的零缓存做
正性判断。局部错误同步后才进入全局标签存在性检查，不在可能抛错的本地
回调里增加 collective。`-prepare` 仍负责语法/系数与原网格、分区准备，
实际边支撑检查在 solve 时完成。

### 边矩阵、显式载荷与制造解时间层

Robin 的局部弱式项为

\[
B_{R,ij}=\int_{\Gamma_R}\alpha N_iN_j\,ds,\qquad
b_{R,i}=\int_{\Gamma_R}gN_i\,ds.
\]

`ScalarAssemblyBoundary::robin_coefficients` 按原四点顺序缓存 alpha，
`natural(edge,point,K_q,alpha_q)` 与边矩阵读取同一个点值。显式 value 已是完整
`g=n·K·grad(u)+alpha*u`，不会再次乘 K 或 alpha。内置制造解在原 stage 时刻
使用相同边点 K/alpha 计算 g；P1/Q1 的单位法向量算术和 P2 的边向量算术保留。
上面的 value 对应 `K=[[3,1],[1,2]]`、`u=1+x+2*y`，此时右边外向 conormal 为 5。
GEN09 交付时显式 value 限于二次 polynomial/rate 格式；仿射 alpha 与二次 u 的乘积
可能为三次。该输入缺口由下文 [FEM-GEN-10](#三次显式输入函数fem-gen-10) 补齐，
不改变 GEN09 的 Robin 系数、场空间或历史验收范围。

体 PDE 不变，不增加 `grad(alpha)`、Robin 历史载荷或新的时间状态。Robin
矩阵作用于当前求解的 stage 未知量，历史载荷仍只由容量质量矩阵产生。
BE、变步 BDF2、generalized-alpha、端点恢复、Dirichlet lifting、接受/重试和
checkpoint dataset 沿用。P1/Q1 的已有 `stage_flux_balance` 仍使用场梯度重构
的 conormal，不改成施加的 Robin 载荷积分；P2 不因此新增该诊断。

在现有连通域与 SPD 扩散下，任一实际正 Robin 边的能量项
`integral_R(alpha*v^2)` 约束常数模态，继续采用已有 anchoring 规则。配置标签
须全局实际存在，允许该边仅由一个 rank 持有。纯 Neumann、反应定解与体积
零均值规则保持；不支持零/负 Robin 的新零空间语义或多连通分量。

### 完整边界身份与七类历史域

未启用下文三次输入域且任一配置 Robin 梯度非零时，前缀为 `scalar2d-affine-robin-v1-` /
`scalar-p2-affine-robin-v1-`，优先于仿射扩散及其他材料域。新域记录边界数量，
按规范 tag 排序记录全部边界的 tag/type、alpha 截距/XY 梯度三元组以及完整
value 多项式和 rate，非 Robin 保留零三元组。随后记录完整默认及区域材料：
K 的 K0/Gx/Gy 九系数，c/r 的截距与 XY 梯度三系数，各映射数量及排序 tag。
常量、未使用材料默认值和本 rank 没有的边界/区域均不省略。即使更改截距与
法向梯度后在当前边上取值完全相同，完整 law 身份仍不同，须拒绝原 checkpoint。

未启用三次输入域且所有 Robin 梯度为零时保留原七类域和原参数次序：上节六类历史域，以及
`scalar2d-affine-diffusion-v1-` / `scalar-p2-affine-diffusion-v1-`。按原条件选择，
旧边界序列不追加边界数或梯度；正标量与等价零梯度对象保持相同身份和常量算术。
没有新增 DoF、稀疏图或恢复数据集，同 rank、同分区恢复要求不变。
缓存增加 4 double/外边，法则保存截距和两个梯度；尚无速度或总内存测量。

### 混合网格示例与验证状态

[affine_robin.yaml](../../cases/scalar2d/affine_robin.yaml) 复用
[layered_capacity.msh](../../cases/scalar2d/layered_capacity.msh)，取常张量
`K=[[3,1],[1,2]]`、source=0、精确稳态 `u=1+x+2*y`。左边 Dirichlet、底边
Neumann=-5，右边 `alpha=2+0.5*x+1.25*y`，顶边 `alpha=1.5+0.75*x-0.25*y`；
两个 Robin value 均显式给出完整二次多项式。解析参照为 `integral(u)=2.5`、
`integral_R(alpha*u)=46/3` 和全边界 conormal 积分为零。运行入口为：

```sh
mkdir -p build/scalar-affine-robin
cp cases/scalar2d/affine_robin.yaml cases/scalar2d/layered_capacity.msh build/scalar-affine-robin/
build/fem-gen-09-release/eonsim -case build/scalar-affine-robin/affine_robin.yaml -prepare build/scalar-affine-robin/part -parts 2
mpiexec -n 2 build/fem-gen-09-release/eonsim -case build/scalar-affine-robin/affine_robin.yaml -partition build/scalar-affine-robin/part
```

从仓库根目录、已恢复的 PETSc/MPI 环境运行，按实际构建目录替换可执行文件。
mixed 网格不能用于 degree=2；P2 仍须全三角形网格及对应分区。实际示例使用
16 Tri3+8 Quad4、25 节点、MPI2，节点最大误差 `1.0191625321454012e-11`。
独立读取原 FE 输出得到 `integral(u)=2.5000000000003832`、
`integral_R(alpha*u)=15.333333333326728`，分别对应 2.5 与 46/3；总外向 conormal
为 `1.4997780795056315e-11`，对照理论零。日志 `stage_flux_balance` 为
`-1.5001333508735115e-11`，线性真残量为 `7.329336738082881e-11`，两者分别记录。
示例 prepare/solve 首次成功；初次后处理误用高 ID 测试读取器，改用原整数 ID
只重读已有输出后通过，六个 VTU/PVTU 文件哈希不变，没有重跑求解。

生产实现固定于 [f25ed2da](https://github.com/saitoasukakawaii/EONSim-new/commit/f25ed2da38282a302aac3b7beb47345913dcfac9)。
已完成本地锁定 PETSc 3.23.7 Release 的 eonsim/verify_runtime 构建、
`runtime_mpi` / `scalar_p2_verification` / `scalar_affine_diffusion` 三个 CTest，
以及 standalone 局部算子执行和配置语法编译；36 项选测与 4 项 Fraction unittest
通过。数值目标 12 场景由首轮 10 项和 singleton 网格修复后 2 项补跑共同覆盖，
有效覆盖 24 命令、实际执行 26 命令；未将首轮失败覆盖为一次完整绿跑。
724 个场/率对最大差 `3.2473357336471054e-11`，144 个必需诊断值最大差
`1.6009416015094757e-12`。全自然 alpha 的实际输出弱式交换平衡最大差
`1.2878587085651816e-14`，既有梯度重构 flux_balance 最大约 `1.076e-3`；
它们采用不同边界通量定义，不能混计。

恢复 gate 首次通过 139 结果/193 命令：4 次新域和 14 次七旧域恢复全零差；
86 身份变化、29 严格输入、6 单 rank 几何错误预期拒绝。与既有 GEN08 binary
另做 Q1 仿射扩散、P2 统一系数两代表族的双向探针，2 场景/22 命令、4 次恢复，
完整对照组的 602 场/率、230 历史值与 20 对 HDF5 dataset 共 132 值全零差；
七域同版和两代表跨版范围分开。完整记录见
[GEN09 验证记录](../research/data/fem-gen-09/validation.json)。

远端[源码 run 47773363736](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47773363736)已实际通过 **102/102 项 Release 与 68 项 Python**，数值失败/跳过/旧复用均为零。选测、Release 和证据收据三个 job 均成功，102 个名称的计划与收据集合相同，所有来源指向本 run 的 Release。最终修正后的数值脚本由该次 CI 完整执行；本地分次覆盖和失败记录继续保留。 源码网站检查按路径规则跳过实际构建；最终文档 head 的网站/草稿隔离及数值来源复用、合并状态见 [PR #104](https://github.com/saitoasukakawaii/EONSim-new/pull/104)。
范围限于现有二维空间的静态物理 XY 仿射 Robin；时变、非线性、更高次系数、
曲边/新拓扑、新时间格式、性能与多节点资格未扩展。

## 三次显式输入函数（FEM-GEN-10）

`source`、`initial` 和 Dirichlet/Neumann/Robin 的 `value` 均接受有限标量，或
`{polynomial: [...], rate: ...}`。polynomial 允许恰好 **6 项或 10 项**；rate 可省略，
默认为 0。十项形式为

\[
f(x,y,t)=\left(c_0+c_1x+c_2y+c_3x^2+c_4xy+c_5y^2
+c_6x^3+c_7x^2y+c_8xy^2+c_9y^3\right)e^{\lambda t},
\qquad \lambda=\texttt{rate}.
\]

| 输入位置 | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|---|---|
| 对应单项式 | 1 | x | y | x² | xy | y² | x³ | x²y | xy² | y³ |

坐标是网格物理 XY，截距相对于物理原点定义。原六项次序完全保留，等价于
十项形式的最后四项为零。标量表示空间常量；不接受裸数组、7–9 项数组或
超过 10 项的数组。全部系数及 rate 必须有限，未知键、重复键与缺少 polynomial
均拒绝。载荷和初值允许正负系数，不套用 K/c/r/Robin 材料的正性约束。

`exp(rate*t)` 仍乘整个空间多项式，不是加到它上面的线性时间项。瞬态源项及自然边界
按已有 BE/BDF2/generalized-alpha 的共同 stage 时刻评价；Dirichlet 在端点评价后
作原 stage lifting；初值在 t=0 评价。稳态源项和边界也使用 t=0。三次数据不增加
时间状态，不改变接受/重试、历史恢复、输出或材料系数的静态性质。

### 一个直接写入三次载荷的配置片段

对单位方形的精确二次函数 `u=1+x²+y²`，取 `K=I`、`r=1+x+y`，稳态源项为
`f=-4+(1+x+y)*(1+x²+y²)`。右边取 `alpha=1+x+y`，其完整自然载荷为
`g=2+(2+y)*(2+y²)=6+2*y+2*y²+y³`。配置不依赖内置 manufactured 开关：

```yaml
scalar2d:
  mode: poisson
  degree: 2
  diffusivity: 1
  reaction: {constant: 1, gradient: [1, 1]}
  source: {polynomial: [-3, 1, 1, 1, 0, 1, 1, 1, 1, 1]}
  boundaries:
    - region: left
      type: dirichlet
      value: {polynomial: [1, 0, 0, 0, 0, 1]}
    - region: bottom
      type: dirichlet
      value: {polynomial: [1, 0, 0, 1, 0, 0]}
    - {region: top, type: neumann, value: 2}
    - region: right
      type: robin
      coefficient: {constant: 1, gradient: [1, 1]}
      value: {polynomial: [6, 0, 2, 0, 0, 2, 0, 0, 0, 1]}
```

这是输入及方程示例，须配合具有上述边界名称的直边三角网格和既有 mesh/output
顶层配置。三次项属于已知输入数据，`degree: 2` 仍只建立 P2 场；没有 P3 场、
Q2 场或三次几何。P1/Q1 和相容混合网格同样可接收三次数据，但不会因此精确
表示任意三次解。原 16 点体积分与 4 点直边积分不变；新增载荷的次数推导见
[未发布算法说明](../../website/drafts/cubic-input-data-and-quadrature.md)。畸变 Q1
扩散刚度仍含一般有理函数，本次没有提升其精确积分或收敛阶声明。

### 求值与检查点兼容

`ScalarFunction` 保留原六项 polynomial 与 rate，追加四项 cubic；两驱动共用
其物理坐标求值。当某函数的四个三次系数全为零时，跳过全部三次运算，沿用
原六项乘加次序。高阶 signed zero 在输入时规范化，原六项及 rate 的 signed-zero
处理保持。有限系数在坐标或指数求值时溢出，仍由既有本地数据阶段共同报错，
不发布失败试算的已接受状态。

未启用下述区域源项或时序输入域时，只要 source、initial 或任一配置边界值
存在非零三次项，启用
`scalar2d-cubic-data-v1-` / `scalar-p2-cubic-data-v1-`。该域记录：

- 所有输入函数的十个系数及 rate，包括不进入稳态方程的初值；
- 规范边界数量、排序 tag/type、每个 Robin 的完整截距/XY 梯度与边界函数；
- 完整 K/c/r 默认和分区域定律、映射数量与排序区域 tag，包括未使用默认值；
- 原时间参数、事件、步长序列、网格身份及 P2 的精确整数空间身份。

新域没有以节点或边积分点的样本替代配置身份。即使两种函数在当前边上的
取值相同，完整系数改变仍须拒绝重启。未启用后述扩展且所有三次项全零时，八类旧域
继续按原条件及原参数次序选择；十项零高阶写法不会仅因输入长度改变旧身份。
checkpoint dataset、同 rank/同分区限制和 BDF2/alpha 的历史语义保持。

### 可运行示例与实际验证

[cubic_data.yaml](../../cases/scalar2d/cubic_data.yaml) 复用已有混合网格，显式给出
仿射 K/r/Robin 对应的三次体源和边界值。使用已恢复的 PETSc/MPI 环境：

```sh
mkdir -p build/scalar-cubic-data
cp cases/scalar2d/cubic_data.yaml cases/scalar2d/layered_capacity.msh build/scalar-cubic-data/
build/release/eonsim -case build/scalar-cubic-data/cubic_data.yaml -prepare build/scalar-cubic-data/part -parts 2
mpiexec -n 2 build/release/eonsim -case build/scalar-cubic-data/cubic_data.yaml -partition build/scalar-cubic-data/part
```

按实际构建目录替换可执行文件。该例为 P1/Q1 混合空间，实际 16 Tri3、8 Quad4、
25 点、MPI2；独立稠密 FE 对照最大差 `7.210676500335467e-12`。积分
`3.777846512838877` 与连续二次解析解的 `3.75` 有空间离散差，不能称为精确 patch。
另一个全 Tri3/P2 独立解析测试使用同类显式三次数据，节点误差
`4.440892098500626e-15`，L2/H1 误差分别为 `1.6238910739425194e-15` /
`8.661946687805205e-15`，积分为 `3.7499999999999973`。

生产实现固定于 [6ba2d85c](https://github.com/saitoasukakawaii/EONSim-new/commit/6ba2d85c4ae385d8abeab9338df99f6dffe27240)。
锁定 PETSc 3.23.7 Release 构建、2 项相关 CTest、37 项选测与 4 项有理参考 Python
检查通过。新数值 gate 首次 7 场景/14 命令通过，独立 GL5/endpoint 参考检查
BE、变步 BDF2 和 generalized-alpha；480 个瞬态场/率值最大差
`1.976062646846799e-09`，处于该 P2 场景原有 `2e-8` 门槛内。

恢复本地为原运行及两次定向补测共同覆盖，原始 120 条结果/163 条应用命令留档。
有效目标包含 12 条正向轨迹记录（14 次恢复）与 92 个拒绝场景；八旧域各验证
至少一个驱动，uniform 和 affine-robin 另覆盖另一驱动。两个 GEN09 代表族还完成
4 次双向恢复，字段、历史和 checkpoint dataset 全零差。最终脚本的 [源码 run 47782258534](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47782258534)
实际通过 104 项 Release 与 69 项 Python，数值失败/跳过/超时/历史复用均为零；
其中恢复 gate 完整执行 104 场景/146 命令，数值 gate 执行 7 场景/14 命令。
最终文档网站、证据复用与合并结果跟踪 [PR #105](https://github.com/saitoasukakawaii/EONSim-new/pull/105)，
详细命令、原夹具失败与修正证据统一见
[FEM-GEN-10 验证记录](../research/data/fem-gen-10/validation.json)。
性能、多节点、新空间与新的收敛阶未在本增量验收。

## 独立区域源项（FEM-GEN-11）

`scalar2d.source_regions` 为现有 P1/Q1/共形混合/P2 空间提供独立体源覆盖。
键是 dimension=2 的唯一 physical name 或正整数 tag；值与 `source` 使用相同的
标量、六项/十项 polynomial 和时间函数格式。未列出的单元采用全局 `source`，
省略全局 source 时其默认值为 0。
源项映射与 `regions`、`capacity_regions`、`reaction_regions` 独立，不要求覆盖
相同区域，也不将源项再次乘 K、c 或 r。例如：

```yaml
scalar2d:
  source: 2
  source_regions:
    right_material: 6
```

此片段可替换完整案例中的对应字段；区域必须存在于实际网格。
[regional_source.yaml](../../cases/scalar2d/regional_source.yaml) 是完整的分层混合网格
稳态例，左/右 K 为 1/2、f 为 2/6，左右零 Dirichlet、上下零 Neumann。
其连续分段二次解与混合 P1/Q1 的离散近似不同，不能把该例称为二次精确 patch。

未知/歧义名称、名称与数字别名重复、非法函数以及全局不存在的配置 tag 均拒绝；
单 rank 没有该区域的单元是合法情况。材料和源项标签按排序并集做全局存在性检查，
本地解析错误先同步。manufactured 模式禁止 `source_regions` 键，包括空映射，
避免同时指定内置制造源和用户源。显式模式中省略或空映射沿用全局源路径。
源项在单元的共同 stage 时刻评价，P1/Q1 的 `stage_source_integral` 使用同一选择；
本阶段没有给 P2 添加 P1/Q1 的通量诊断。
源可以在与网格对齐的区域界面两侧跳变；这仍是单元体源，不创建界面、点或
节点载荷，也不提供区域 initial。

没有时序表时，任何非空源映射使用 `scalar2d-source-regions-v1-` /
`scalar-p2-source-regions-v1-`，优先于三次输入域。它记录全部源函数、区域数量和
排序规范 tag、完整初值/边界/K/c/r，包括未使用的默认值和本 rank 没有的区域。
空映射保持旧身份，非空但数值等于默认源的映射仍有自己的身份。
[PR #106](https://github.com/saitoasukakawaii/EONSim-new/pull/106) 已合入
[`008b580d`](https://github.com/saitoasukakawaii/EONSim-new/commit/008b580de52b711be246fd3cde7d1e78743e5f8e)；
以上是该提交已有输入契约，时序表属于下面 GEN12 的增量。

## 连续分段线性时序载荷（FEM-GEN-12）

`source`、每个 `source_regions` 值以及 Dirichlet/Neumann/Robin 的 `value` 可以
将原 `exp(rate*t)` 替换为 `time_series`。函数仍可分离为 `P(x,y)*T(t)`，
P 保留原六项/十项 polynomial，T 由至少两个 `[time, factor]` 样本定义。
time 与 dt 使用相同时间单位；factor 是乘在整个 P 上的时间因子，可取正、零、负。
首个时间必须为 0，后续时间严格递增，全部时间和值必须有限。区间内线性插值，
精确采样时刻直接取该值，最后样本之后保持末值，不外推斜率。

`polynomial` 仍必填，不能只写裸时序表。`time_series` 与 `rate` 键互斥，
即使显式 `rate: 0` 也拒绝；未知/重复键、空表、单点表、错误行长度和 NaN/Inf
均拒绝。没有表时直接保留原指数求值和空间乘加次序。

### 完整算例与不同输入的时间层

下面是随仓库提供的 [time_series.yaml](../../cases/scalar2d/time_series.yaml)。
将其与 [layered_capacity.msh](../../cases/scalar2d/layered_capacity.msh) 置于同一运行目录：

```yaml
mesh: layered_capacity.msh
output: time_series.vtu
scalar2d:
  mode: diffusion
  degree: 1
  diffusivity: 1
  capacity: 1
  dt: 0.04
  steps: 8
  initial: 2
  source:
    polynomial: [1, 0, 0, 0, 0, 0]
    time_series: [[0, 0], [0.07, 2], [0.19, -1], [0.23, 0.5]]
  boundaries:
    - {region: left, type: neumann, value: 0}
    - {region: right, type: neumann, value: 0}
    - {region: bottom, type: neumann, value: 0}
    - {region: top, type: neumann, value: 0}
time:
  scheme: bdf2
solver:
  relative_tolerance: 1.0e-11
  absolute_tolerance: 1.0e-12
```

终时为 `dt*steps=0.32`，自动插入的事件可使接受步数超过 steps。
这条均匀绝热问题满足连续关系 `u(t)=2+integral_0^t T(s) ds`，故连续终值
为 2.165；有限步长的 BDF2/BE 轨迹含时间离散误差，不应直接要求该终值精确成立。
从仓库根目录运行：

```sh
mkdir -p build/scalar-time-series
cp cases/scalar2d/time_series.yaml cases/scalar2d/layered_capacity.msh build/scalar-time-series/
build/gen12-release/eonsim -case build/scalar-time-series/time_series.yaml -prepare build/scalar-time-series/part -parts 2
mpiexec -n 2 build/gen12-release/eonsim -case build/scalar-time-series/time_series.yaml -partition build/scalar-time-series/part
```

按实际 Release 目录替换 binary。该 mixed 示例已在 MPI2 上实际运行，包含
16 Tri3、8 Quad4 和 25 点，共接受 9 步。225 个输出场值与独立离散递推的最大
差为 `3.0824232055692846e-11`；末步日志积分为 `2.1941111111111136`，独立
离散参照为 `2.1941111111111105`。它与连续值 2.165 的差是时间离散误差；
逐步独立 FE 重积分的储量平衡误差最大为 `2.1760371282653068e-14`。

| 输入位置 | 求值时间 | 事件来源 |
|---|---|---|
| source、source_regions | BE/BDF2 的端点，或 generalized-alpha 的共同 stage | 表中位于运行区间内部的所有 knots |
| Neumann/Robin value | 与体源相同的 stage | 同上；Robin value 已是完整自然载荷，不再乘 coefficient |
| Dirichlet value | 端点评价，再作原 alpha lifting | 同上 |
| initial | 只在 t=0 评价首个值 | 未来 knots 不加入事件 |
| 稳态 source/边界 | t=0 | 不自动加入事件 |

`initial` 接受相同函数格式以保持输入与身份一致，但其未来表内容不驱动演化。
Robin 的 coefficient 与 K/c/r 仍是既有静态定律；时变 value 不代表时变 Robin 系数。

### 事件、失败与完整检查点身份

配置读取时，把所有配置的 source、source_regions 和边界表中满足
`0<t<dt*steps` 的 knots 加入显式 `time_control.events`，排序并精确去重。
未被实际单元使用的默认 source 也参与。表的最后 knot 若小于终时，同样是
进入常值尾段的事件；终时之后的样本合法，只是不加入本次时钟。
现有 TimeStepper 使步长命中事件，接受到事件后将 BDF2/alpha 历史置为未就绪，
下一步以 BE 启动。显式重复声明同一自动事件不改变有效时钟或身份。

表评价无可变游标和历史。拒绝后沿既有重试机制以新的 stage/endpoint 时间重新
评价；输入求值溢出仍是同步报告的输入错误，不转换为可重试线性失败。
只有成功接受的步才提交字段、历史及检查点，数据集和同 rank/同分区要求不变。

任一输入函数有表时，最高优先级域是 `scalar2d-time-series-v1-` /
`scalar-p2-time-series-v1-`。每个函数记录十个空间系数、rate 和表长度，
无表函数的长度为 0，有表函数记录全部时间/因子对；随后记录区域源数量
（包括 0）、排序 tag、完整边界及默认/分区域 K/c/r。initial 的未来内容、
未使用默认源和终时之后的 knots 均参与身份，不能用实际采样值替代完整配置。
时间参数、有效事件、步长序列和网格/P2 整数身份沿用原编码。
没有表时原 GEN11 及更早域不追加这些参数。

表以 `shared_ptr<const ScalarTimeSeries>` 保存；配置、已解析区域图与 per-cell
函数副本共享不可变样本，不为每个单元复制整张表。内点查找为每次 O(log m)，
m 为该表的样本数；没有时序因子预计算或性能测量结论。

边界：表连续，不能用重复时刻表达跳跃；不提供周期、任意表达式、时变材料或
空间与时间不可分离的一般数据。TimeStepper 采用 `32*epsilon*final_time` 的
事件容差，任意接近的不同 knots 不保证分别命中。增大 steps 后，若未来 knot
进入有效事件集合，签名随之变化并拒绝原 checkpoint；本增量不保证任意延长
终时的恢复兼容，也不新增时间收敛阶或多节点资格。

### 实现与实际验证

生产实现固定于
[`e369ad53`](https://github.com/saitoasukakawaii/EONSim-new/commit/e369ad53b25b17967d00f0a3b9ca6999e37da7ea)。
锁定 PETSc 3.23.7 Release 的独立数值 gate 首次通过 **10 场景/20 条应用命令**：
P1/Q1/混合/P2、MPI1/2、BE/变步 BDF2/alpha、区域表与指数函数混用、稳态 t=0、
绝热储量和尾值保持均纳入。独立 GL5 与端点时间方程的 1,680 个瞬态场/率值
最大差为 `4.266740738501085e-9`，发生在原门槛 `2e-8` 的 P2 场景；362 个诊断值
最大差为 `1.6358026044827056e-12`。参考端还故意改变 stage/endpoint 或省略
事件历史重启，确认夹具对这些错误敏感。

恢复 gate 首次完整通过 **106 条结果/122 条应用命令**。Q1/alpha 与 P2/BDF2
各验证原写法及规范等价写法的恢复，加上两次 initial-only 恢复，共 6 次恢复的
字段和历史全零差。另有 100 次非法输入、身份变化及有限系数乘积溢出的预期
拒绝；其中两次单 rank 溢出还单独记录区域分布与 collective 错误核验。
initial-only 表不生成未来事件，未使用默认源的 knot 生成事件，均有实际轨迹对照。

与 GEN11 binary 的两代表族跨版本 gate 首次通过 22 条命令（14 次 EONSim、
8 次 h5dump）。四次双向恢复比较 430 个快照值、172 个末场值、220 个历史值，
以及 20 对 checkpoint dataset 的 132 个值，均零差；这验证无表旧路径，
不将两代表族扩大为全部旧域的跨版本覆盖。

复现入口（从已恢复的依赖环境、仓库根目录运行，按实际位置替换 binary）：

```sh
python tests/verify_scalar_time_series.py --executable build/gen12-release/eonsim --mpiexec mpiexec --work build/gen12-validation/time-series
python tests/verify_scalar_time_series_restart.py --executable build/gen12-release/eonsim --mpiexec mpiexec --work build/gen12-validation/time-series-restart
```

实际命令、构建/二进制身份、恢复/拒绝/跨版本及示例结果、原失败记录和远端 CI
均分别归档于 [GEN12 验证记录](../research/data/fem-gen-12/validation.json)。
上述数值属于本地已执行来源；未把后续远端检查或未完成项目提前记为通过。
算法推导及证据分级见[未发布草稿](../../website/drafts/tabulated-loads-and-time-events.md)。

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

六项形式的含义为 `(c0+c1*x+c2*y+c3*x²+c4*x*y+c5*y²)*exp(rate*t)`；
[FEM-GEN-10](#三次显式输入函数fem-gen-10) 另允许十项形式，顺次追加
`x³、x²*y、x*y²、y³` 四个系数。六项或十项必须完整，rate 的含义保持。
当前没有任意表达式解释器。区域系数可用 `regions: {domain: 1, '20': 2}` 指定；
键为二维 physical name 或正整数 tag，未列出的区域采用 diffusivity。capacity 是容量默认值，
可按上文用 `capacity_regions` 覆盖；两个映射独立。
独立源项使用 `source_regions`；连续分段线性时间因子使用上述 `time_series`，
与单个函数的 rate 互斥。

## 边界与零空间

`region` 是一维 physical name 或正整数 tag。每个外边必须显式配置：

- `dirichlet`：`u=value`，支持非零消元；交角处冲突值明确拒绝。
- `neumann`：`n·K·grad(u)=value`，n 为外法向。
- `robin`：`n·K·grad(u)+coefficient*u=value`，coefficient 为正有限常量或 GEN09 的静态仿射定律，实际闭边上必须严格正且有限。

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
其中 capacity 使用实际积分点值；日志 `integral` 仍是未加权的 `integral(u)`。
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

配置 `scalar2d.degree: 2` 选择直边 Tri3 上的二次 Lagrange 场；默认 1 保留 P1/Q1。当前支持稳态 Poisson 与瞬态扩散、Dirichlet、Neumann 与正系数 Robin。FEM-GEN-02 已将统一或按区域指定的标量/张量材料接入 P2，FEM-GEN-05 增加静态非负反应，FEM-GEN-07 支持上文静态仿射反应，FEM-GEN-08 支持静态仿射 SPD 扩散，FEM-GEN-09 支持静态仿射 Robin 系数；Quad4/混合网格仍明确拒绝。几何仍为三顶点，场具有三个顶点和三个边中点 DoF，不支持高阶 Gmsh 几何输入。

沿用 `-prepare <目录> -parts 2` 和 `-partition <目录>`；准备时必须使用同一份 degree=2 配置。分区 HDF5 保留原几何格式，新增版本 1 的 scalar_p2 组；旧 P1 分区不能直接作 P2 求解，需重新 prepare。串行无 partition 入口使用同一空间构造。

边身份由排序后的原始端点 ID 对定义；owner 为邻接单元 owner 的最小值。求解只读取本 rank 数据，owned 行图包含远程单元贡献。P2 语义 space=3，vertex/edge 与代数编号分离。输出采用六节点二次三角形 VTU/PVTU，PointData 的 entity_first/entity_second 为 Int64 身份端点，顶点两个端点相同，另提供 owner 与 u；不把中点称为导入网格节点。

源码检查点 edfc73c，本地 Debug PETSc 3.23.7 实际 1/2 rank patch 与正弦加密通过；最细 L2/H1 阶为 2.9699/1.9711。证据见 ../research/data/p2-2026-11-01/。云端与主线合并状态以任务队列为准。本轮不构成完整 G2 或性能验证。

### FEM-G2B 边界扩展

Robin 使用同一约定 `n·K·grad(u) + coefficient*u = value`，coefficient 在实际闭边上必须有限且正；G2B 的常系数由 GEN09 扩展为上文静态物理 XY 仿射定律。三节点二次边迹同时生成载荷与对称边界矩阵。全 Robin 问题不要求额外 Dirichlet。

所有边界均为 Neumann 且实际单元反应全零时，先检查离散载荷相容性，再复用 PETSc 常数零空间；不固定任意节点，不修补超出相容性容差的载荷。求解后按实际 FE 体积积分去除常数，制造解也使用相同的物理零均值规范进行误差比较。P2 三角形顶点形函数的积分为零，不能用节点算术平均代替体积平均。实际正反应按 FEM-GEN-05 规则保留真实均值。已有限制为单个连通域；不增加多分量零空间。

实现 d6ec424，本地 Debug PETSc 3.23.7 的 scalar_p2_verification 通过，包含 1/2 rank 全 Robin、纯 Neumann、显式用户载荷与不相容载荷拒绝；云端与合并状态见队列。证据位于 ../research/data/p2-boundaries-2026-11-01/。


### FEM-G2C：P2 瞬态扩散

`degree: 2`、`mode: diffusion` 采用一致质量矩阵，支持 BE、变步 BDF2 和一阶 generalized-alpha。
几何、分区和边空间沿用 G2A；FEM-GEN-04 支持静态区域正常量，FEM-GEN-06
将 capacity 扩展为上文静态仿射函数，其新增验收范围以对应小节为准；
diffusivity 从 FEM-GEN-02 的常区域材料扩展为 GEN08 的静态仿射 SPD 定律。
将上文统一容量绝热算例的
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

## FEM-GEN-14 时变 Robin 系数

在 Robin 边界中可给空间系数添加独立的 `time_series`，有效边界项为
`a(x,y,t) u`，其中 `a=(constant+gradient·[x,y]) S(t)`。表中时间从零开始并严格递增，非负倍率分段线性插值，末点以后保持末值。倍率为零可在一段时间内关闭该交换项。自然边界 `value` 给出完整载荷，可有自己的时程。

瞬态驱动将边界系数的表节点并入事件，系数按时间离散对应的 stage 求值。重启身份包含完整的未来表段；稳态求解使用初始时刻的实际系数。不同区域的表可分别指定。工作示例同时用到了两条 Robin 边、材料分区、BE/BDF2 共用的事件逻辑。[YAML 算例](../../cases/scalar2d/time_robin.yaml)及[验证记录](FEM_GEN_14_22.md)。

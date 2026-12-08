---
title: "真实 Hex/Prism 有限元：闭单元几何证书与独立诊断"
description: "从等参映射、完整 facet 邻接和闭式积分解释三维低阶标量 FEM 的可验证实现边界。"
contentStatus: draft
algorithm: "Tet4/P1、Hex8/Q1、Prism6 等参扩散与区间 Jacobian 证书"
sourceReferences:
  - "EONSim src/fem/scalar3d_element.cpp"
  - "EONSim src/mesh/gmsh3d.cpp"
  - "EONSim tests/verify_scalar3d.py"
eonsimCommit: "b47db77bb458d3838530de78ae14d804b0bf8c66"
---

# 真实 Hex/Prism 有限元：闭单元几何证书与独立诊断

本文面向实现等参有限元、分布式网格和数值验证的开发者。目标是把“支持一种单元”拆成可核对的几何、迹、代数和诊断契约，并解释两个容易混淆的问题：积分点正常不等于闭单元几何正常；线性系统收敛也不要求原始低阶梯度的边界通量精确守恒。

**证据范围。** 下文数学关系由所列方程推导；实现对应 FEM-GEN-17/18 的固定生产源码；数值结论来自[精简实验记录](../../docs/research/data/fem-gen-17-18/validation.json)。本文不包含性能测量，也不把这些 degree 1 结果推广到后续高阶 Hex 或任意畸变单元。

## 1. 问题定义

固定三维区域 \(\Omega\) 上，给定正的常量扩散率 \(k\)，求

\[
-\nabla\cdot(k\nabla u)=f.
\]

外边界分为 \(\Gamma_D,\Gamma_N,\Gamma_R\)。分别规定 \(u=g_D\)、\(k\nabla u\cdot n=g_N\)、\(k\nabla u\cdot n+\alpha u=g_R\)，其中 \(\alpha>0\)。量纲由具体标量问题决定；数学实现要求 \(f\)、conormal 与 Robin 数据使用同一方程量纲。

网格保留真实 Tet4、Hex8、Prism6。Hex 的四边形面可与 Prism 的四边形面相连；Prism 的三角形面也可与 Tet 相连。一个 quad 和它对角线上的两个 triangle 没有相同的 trace 自由度与 facet 拓扑，不能仅靠共享顶点就声称它们共形。

## 2. 数学定义

参考 Tet 上用重心坐标；参考 Hex \([0,1]^3\) 上用 Q1 张量积；参考 Prism 上令 \(r,s\ge0\)、\(r+s\le1\)、\(0\le t\le1\)，三角形重心坐标为 \(\lambda=(1-r-s,r,s)\)，则

\[
N_i=(1-t)\lambda_i,\qquad N_{i+3}=t\lambda_i,\qquad i=0,1,2.
\]

物理坐标、Jacobian 与梯度满足

\[
x(\xi)=\sum_a N_a(\xi)x_a,\quad
J=\frac{\partial x}{\partial\xi},\quad
\nabla_xN_a=J^{-T}\nabla_\xi N_a.
\]

Tet4 的 \(J\) 为常数；一般 Hex 和 Prism 的 \(J\) 随参考坐标变化。每个积分点都使用实际 \(J\)，不能只在中心求一次再用于整个单元。

对零 Dirichlet 迹测试函数 \(v\)，弱式为

\[
\int_\Omega k\nabla u\cdot\nabla v
+\int_{\Gamma_R}\alpha uv
=\int_\Omega fv+\int_{\Gamma_N}g_Nv+\int_{\Gamma_R}g_Rv.
\]

边界面参数化为 \(\xi(\eta_1,\eta_2)\)，有向面积向量来自

\[
a=(J\partial_{\eta_1}\xi)\times(J\partial_{\eta_2}\xi),\quad
dS=\|a\|\,d\eta,\quad n=a/\|a\|.
\]

因此边界法向、面度量和体梯度使用相邻体单元的同一几何映射。

## 3. 算法步骤

1. **导入和拓扑。** 统一 Gmsh 2.2／4.1 reader 保留每个单元的顶点数与 ID，按完整 facet 节点集合匹配相邻单元，同时验证相反定向、唯一边界生产者和连通性。显式拒绝 quad 对两个 triangle 的伪边界。
2. **几何准备。** 检查有限坐标和参考顶点，再对闭参考单元构造 Jacobian 区间证书。不能证明正性时细分，超过固定预算则拒绝。
3. **体和迹积分。** 使用实际映射形成扩散矩阵、源项以及 Neumann／Robin 贡献。低阶体规则为四点张量 Gauss，经 Duffy 变换处理三角形／四面体；共 64 个体点、16 个面点。
4. **分布式装配。** 本地贡献先全部检查，再同步失败状态；成功后进入 PETSc 插入和强边界消元。纯 Neumann 使用常量零空间，并检查右端相容性。
5. **求解与归一化。** 检查线性求解状态；纯 Neumann 解减去物理积分均值。稳态没有材料历史或时间提交。
6. **诊断与发布。** 在实际几何上重算积分，规约后再次检查有限性。场与整数身份通过公共采样写器发布；所有 pieces 成功后才替换 PVTU 索引。

## 4. 为什么需要闭单元 Jacobian 证书

对 Hex，\(J\) 的每个分量是两个参考坐标的双线性函数；对 Prism，各分量对 \(t\) 或 \((r,s)\) 是仿射的。因此在一个参考子盒或子 Prism 内，每个分量的极值可以由子区域顶点包围。

先用向外舍入算术形成分量区间 \([J_{ij}]\)，再对三阶行列式展开式做区间运算，得到

\[
\det J(\xi)\in[L,U]\qquad\forall\xi\in\widehat K_{\mathrm{sub}}.
\]

若 \(L>0\) 且上界有限，整个子区域获得正性证书。若 \(U\le0\)，拒绝该几何；其余情况继续细分。实现通过 `nextafter` 向两侧扩张算术结果；溢出或无法形成有限上界的情况不会被当成成功。

行列式区间会忽略不同分量间的相关性，所以它可以保守地包含零，即使真实行列式处处为正。细分缩小相关性损失，但不是无限过程：当前实现深度上限 7、区域预算 4096。达到上限仍无法证明时返回明确错误。该结果表示“本算法未能证明这份输入满足契约”，不能反推真实单元必定反转。

对应负例具有“所有使用的 Gauss 点均为正，但一个闭角点为负”的性质，能够揭露仅采样积分点的错误检查。闭单元证书证明局部映射方向与非奇异性；它没有替代对不相邻单元／边界的全局几何重叠检测。

## 5. 数据结构与并行映射

`MeshPartition::general3d`、`cells3`、`faces3` 与旧 Tet 路径并存。cell 记录固定容量八顶点及实际顶点数，face 记录固定容量四顶点及实际顶点数；单元类型不从分区 rank 或节点数猜测。

新增 partition v4 数据组保存真实连接和 face offsets。三维 dual graph 按完整 facets 建边；这避免将 Prism／Hex 的偶然三顶点接触误判成共享三角形面。每个单元、边界面只有一个 rank 生产，owned 行的支撑包含远程单元贡献所需的 ghost 节点。

局部失败先做 MPI 同步，再进入 PETSc 的集体步骤。整体体积、体源、物理均值和诊断均做全局规约后的有限性检查；有限局部数相加仍可能溢出，这不能由每个 rank 的局部检查排除。计数与标量规约不收集完整全局场。

degree 1 采样坐标与几何节点相同，仍区分 imported `sample_id` 和 `algebra_node_id`。VTK 的真实 Tet／Hex／Prism 类型分别为 10／12／13；整数 ID 不经 `double` 转换，测试专门使用超过 \(2^{53}\) 的输入 ID。

## 6. EONSim 实现

生产基准为 [`b47db77bb458d3838530de78ae14d804b0bf8c66`](https://github.com/saitoasukakawaii/EONSim-new/tree/b47db77bb458d3838530de78ae14d804b0bf8c66)，对应 tree `4ae873e90ca24dc7671f420d5fd64ef647d067a0`。

| 责任 | 文件／函数 |
|---|---|
| 参考基函数、真实映射、闭单元证书 | [`scalar3d_element.cpp`](../../src/fem/scalar3d_element.cpp)：`tabulate_scalar3d`、`validate_scalar3d_geometry`、`make_scalar3d_quadrature`、`make_scalar3d_trace_quadrature` |
| 完整 facet、输入版本和相容混合 | [`gmsh3d.cpp`](../../src/mesh/gmsh3d.cpp)：`read_gmsh3d` |
| 离线分区、owned／ghost、v4 数据 | [`partition.cpp`](../../src/mesh/partition.cpp) |
| 方程、边界、零空间、有限规约和采样输出 | [`scalar3d.cpp`](../../src/physics/scalar3d.cpp)：`solve_scalar3d` |
| 输入及运行示例 | [SCALAR_3D](../../docs/development/SCALAR_3D.md)、[Hex+Prism 配方](../../cases/scalar3d/hex_prism_patch.yaml) |

数学部分是上述有限元与区间包围的直接推导；本文没有引用或复刻一个外部通用 FEM 框架，也没有借此声明任意 p、过渡金字塔单元或自动网格修复已实现。

## 7. 复杂度和性能边界

低阶局部 DoF 数至多八个，单元矩阵使用稠密局部存储；装配贡献和坐标的本地内存量随本地单元数线性增长。积分点数据在需要的阶段构造，诊断重新计算积分，不把全部单元的积分点向量长期驻留。

区间细分有固定预算；强畸变几何可能比规则单元需要更多工作，也可能被保守拒绝。这些是算法结构和实现上界。本轮没有隔离测量几何 setup、分区、装配或输出的性能，所以没有速度、内存节约比例或大规模扩展结论。

## 8. 独立参考与闭式诊断

普通 patch 不能覆盖所有装配错误：如果只测试一个恰好能被空间精确表示的线性解，局部系数或源项索引的问题可能没有被充分激活。门控因此同时使用显式 D/N/Robin、非平凡二次体源的全 Robin 问题、纯 Neumann、真实非仿射映射和三层二次 manufactured 问题。

独立 Python 参考在指定仿射盒子上自行形成 GL5 体积分和精确矩形／三角形面质量阵，只复用通用稠密线性消元。它不调用生产形函数、几何、积分、装配或 mesh reader。畸变网格对照物理线性解和解析体积，不把仿射参考公式误用于非仿射单元。

在 \(\Omega=[0,2]\times[0,1]^2\)、规则步长 \(h=1/n\) 的测试网格上，令

\[
u_Q=1+x+2y+3z+x^2+y^2+z^2.
\]

该特定全 Dirichlet 测试使用节点插值 \(u_I=I_hu_Q\) 的闭式量作为独立目标，再核对实际求得的 \(u_h\)；这不假定一般有限元解都等于节点插值。这组 Hex／Prism 划分上的插值误差是三个一维误差之和：在每个坐标区间的局部坐标 \(\eta\in[0,1]\) 上，一维误差为 \(h^2\eta(1-\eta)\)。利用

\[
\int_0^1\eta(1-\eta)\,d\eta=\frac16,\qquad
\int_0^1\eta^2(1-\eta)^2\,d\eta=\frac1{30},
\]

可直接得到

\[
\int_\Omega u_I=13+h^2,\qquad
\|u_I-u_Q\|_{L^2}=\sqrt{\frac8{15}}h^2,\qquad
|u_I-u_Q|_{H^1}=\sqrt2h.
\]

边界单元的差商不是边界精确导数；对六个盒子面逐个相加得到

\[
\int_{\partial\Omega}k\nabla u_I\cdot n=k(12-10h),\quad
\int_\Omega f=-12k.
\]

因此这里报告的重建 `flux_balance` 恰为 \(-10kh\)。它随细化趋于零，但在粗网格上不为零。这与离散弱式残量收敛没有矛盾，不能通过把该诊断强制清零来“修复”求解器。

[记录](../../docs/research/data/fem-gen-17-18/validation.json) 支持以下实际结果：720 个独立场值最大误差 `2.787103881018993e-12`；924 个串行／MPI 2 场值最大差 `4.440892098500626e-15`；72 项原输出的闭式诊断离线核对最大差 `2.4279245280922623e-11`。两组网格的三层观测阶为 L2 约 2、梯度半范数约 1。

首次数值门控 15 records／44 commands 通过后，新增拒绝路径另做 7 records／10 commands 定向验证；闭式诊断来自同一批不可变原始输出，没有为了更新测试脚本重复求解。单独真实混合配方为 8 Hex+16 Prism、45 点、MPI 2，最大场误差 `2.007283228522283e-12`。这些是指定测试范围的结果，不是任意混合网格上的误差上界。

复现入口是 [`verify_scalar3d.py`](../../tests/verify_scalar3d.py)、[`test_scalar3d_reference.py`](../../tests/test_scalar3d_reference.py)、[`verify_scalar3d_element.cpp`](../../tests/verify_scalar3d_element.cpp) 和 [`verify_scalar3d_mesh.cpp`](../../tests/verify_scalar3d_mesh.cpp)。当前默认 Python native gate 包含 22 records／54 commands。

## 9. 适用范围与失效模式

本文实现限于固定网格、常量正扩散、稳态标量和已列拓扑。真实混合数值资格是 Hex+Prism；代码允许的 Tet+Prism 连接没有在本轮独立完成同类数值资格。固定 Gauss 规则不保证所有非仿射刚度积分精确；闭单元区间证书可能保守拒绝近奇异几何；没有任意多面体、自动过渡单元、重网格、时间推进或大规模性能验证。

诊断应同时阅读真实线性残量、制造解误差、源项积分和重建边界通量。只看节点误差可能漏掉积分／梯度错误；只看一个 `flux_balance` 也可能把正常低阶重建误差误判成求解失败。

练习：将上述二次 MMS 的扩散率从 \(k\) 改为 \(2k\)，先推导哪些诊断应保持、哪些应翻倍，再运行一个新的小目录核对。然后把规则 Hex 的一个角点移动到使闭角点 Jacobian 非正但内部 Gauss 点仍正的位置，比较“只检查积分点”和闭单元证书的结论。

## 10. 参考与证据

- 数学推导：本文第 2、4、8 节给出所用弱式、区间包围条件及测试专用闭式积分；没有新增外部文献结论。
- 实现：固定生产 commit [`b47db77`](https://github.com/saitoasukakawaii/EONSim-new/tree/b47db77bb458d3838530de78ae14d804b0bf8c66)，以及第 6 节所列路径和函数。
- 验证：[FEM-GEN-17/18 validation.json](../../docs/research/data/fem-gen-17-18/validation.json)；可执行文件 SHA-256 为 `c424c24ebd86986512a350cd3d1d2defa92d591ef9864c16681de958d221b9b1`。
- 性能：本轮未测量，不作性能或多节点扩展结论。本文留在 drafts，未经公开内容审核不发布。

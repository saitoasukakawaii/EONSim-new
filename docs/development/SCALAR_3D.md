# 三维标量：真实 Tet4、Hex8 与 Prism6

FEM-GEN-17/18 提供独立的 `scalar3d` 稳态扩散入口。degree 1 使用真实 Tet4/P1、Hex8/Q1、Prism6：导入、分区、体积分、边界积分和输出保留原单元，Hex 不会被静默拆成 Tet。Hex 与 Prism 可经完整四边形面相容连接；代码也允许 Tet 与 Prism 经完整三角形面连接，但本轮真实混合数值资格覆盖的是 Hex+Prism。这里描述的是已经通过 G3 数值门控的低阶实现；后续 Hex Q2/Q3 的输入范围见 [版本 1 schema](../schema/README.md)。

## 方程与输入

在固定三维区域上求解

\[
-\nabla\cdot(k\nabla u)=f,\qquad k>0.
\]

Dirichlet 指定 \(u=g_D\)；Neumann 指定完整外法向 conormal \(k\nabla u\cdot n=g_N\)；Robin 指定 \(k\nabla u\cdot n+\alpha u=g_R\)，其中 \(\alpha>0\)。`diffusivity` 与 Robin 系数都是空间、时间不变的标量。

显式数据可以是常数，或者物理坐标的十项多项式：

```yaml
schema_version: 1
mesh: hex_prism.msh
output: solution.vtu
scalar3d:
  diffusivity: 2
  source: 0
  boundaries:
    - region: x_min
      type: dirichlet
      value: {polynomial: [1, 1, 2, 3, 0, 0, 0, 0, 0, 0]}
    - region: x_max
      type: robin
      coefficient: 3
      value: {polynomial: [5, 3, 6, 9, 0, 0, 0, 0, 0, 0]}
    - {region: y_min, type: neumann, value: -4}
    - {region: y_max, type: neumann, value: 4}
    - {region: z_min, type: neumann, value: -6}
    - {region: z_max, type: neumann, value: 6}
solver:
  relative_tolerance: 1.0e-12
  absolute_tolerance: 1.0e-13
```

系数顺序是 `[1,x,y,z,x²,xy,xz,y²,yz,z²]`。上例在 `[0,2]×[0,1]²` 上的解是 `1+x+2y+3z`，体积为 `2`，解积分为 `9`。`x_max` 的 Robin 数据包含 conormal `2` 和 `3u`，所以常数项是 `5`。物理区域可写名字或正整数标签；实际 mesh 准备检查全局存在性、同义别名、重复覆盖和相交 Dirichlet 值的一致性。非 Robin 边界不能写 `coefficient`。

也可以设置 `manufactured: linear` 或 `quadratic`。低阶内置解分别为

\[
u_L=1+x+2y+3z,\qquad
u_Q=u_L+x^2+y^2+z^2.
\]

此时禁止显式 `source` 和边界 `value`，仍需列出每个边界的类型及 Robin 系数。原生入口生成 \(f_L=0\)、\(f_Q=-6k\) 和相应自然边界数据。省略或空 `manufactured` 使用显式输入。

## 网格和几何契约

统一 `MeshImportData` 接受 Gmsh 2.2／4.1 ASCII，识别体单元 Tet4、Hex8、Prism6 及其三角形／四边形边界面。相邻单元必须共享完整同类 facet，并采用相反的局部定向；同一外边界面只能有一个生产者。导入拒绝重复单元、非流形公共面、未配对内部面、缺失外边界和不连通的体域。

一个四边形面与其对角线上的两个三角形面不构成这里支持的共形连接，即使把三个面都标成外边界，也会被拒绝。因此 Hex+Tet 之间没有隐式转换或自动过渡单元。当前输入也不检测任意两个不相邻实体的几何重叠；局部正 Jacobian 证书不应被解读为完整碰撞检查。

每个积分点使用实际等参映射 \(x(\xi)=\sum_a N_a(\xi)x_a\)、\(J=\partial x/\partial\xi\) 和 \(\nabla_x N_a=J^{-T}\nabla_\xi N_a\)。Hex 为三线性几何，Prism 为三角形 P1 与轴向 P1 的张量乘积；它们不被假定为仿射。边界法向及面度量来自相邻体单元的同一映射。

几何有效性覆盖闭参考单元。实现先检查顶点，再对 Jacobian 分量做向外舍入区间界，并在必要时细分参考区域来证明 `det(J)>0`。最大深度为 `7`、区域预算为 `4096`；无法在预算内证明正性的近奇异或强畸变单元会明确拒绝。只在 Gauss 点为正不是通过条件。算法推导见[闭单元几何与独立诊断草稿](../../website/drafts/hex-prism-mapped-geometry-and-independent-diagnostics.md)。

低阶体积积分使用每方向四点 Gauss，经 Duffy 映射处理三角形／四面体；每单元共 `64` 点。边界用 `16` 点。一般非仿射单元的刚度被积函数不是多项式，这一固定规则不构成任意畸变几何上的精确积分承诺。

## 分区、代数与输出

`general3d` 存储在 partition v4 的可选数据组中，保存真实单元顶点数、连接和三角形／四边形面；旧 v2／v3 文件及无新特性的指纹路径保留。分区图按完整 facet 构造，不以“共享三个顶点”近似判定所有三维邻接。每个 rank 保存本地单元、owned／ghost 节点和完整 owned 稀疏行支撑；检查及诊断只规约计数与标量。

局部几何、系数和贡献的失败在进入 PETSc 插入前同步。对全局体积、源项积分、均值和诊断规约的结果再次检查有限性，覆盖“每个 rank 均有限，但求和溢出”的情况。

没有 Dirichlet 或 Robin 时，驱动器使用常量零空间并检查离散右端相容性，随后将解按物理体积分归一化到零均值。这个均值不是节点平均。纯 Neumann manufactured 误差也对照相同的物理零均值解。

场输出复用公共 `write_sampled_fields`。degree 1 的采样点就是几何节点；VTK 单元类型分别是 `10`、`12`、`13`。`sample_id`、单元身份和 `algebra_node_id` 是整数数组，超过 \(2^{53}\) 的输入 ID 仍能准确往返。MPI 写入独立 generation pieces，全部成功后才原子发布 PVTU 索引；用户应从 PVTU 的 `Piece Source` 读取实际文件。

## 诊断如何解释

控制台的 `scalar3d` 行报告单元／DoF 数、`volume`、`integral`、`source_integral`、`boundary_flux`、`flux_balance`、真实线性残量和零空间状态。manufactured 模式额外输出节点误差、`l2_error` 和 `h1_error`；其中 `h1_error` 是梯度误差的 \(H^1\) 半范数。

`boundary_flux` 积分重建梯度 \(k\nabla u_h\cdot n\)，`flux_balance` 是它与体源积分之和。有限元解满足离散弱式，不保证此重建通量在低阶粗网格上恰好抵消体源。因此不能用这两项替代线性残量或另一个已经证明局部守恒的通量恢复方法。

对门控使用的均匀盒子网格、全 Dirichlet \(u_Q\) 和 \(h=1/n\)，独立闭式结果为

\[
\int_\Omega u_h=13+h^2,\quad
\|u_h-u_Q\|_{L^2}=\sqrt{8/15}\,h^2,\quad
|u_h-u_Q|_{H^1}=\sqrt2\,h,
\]

\[
\int_\Omega f=-12k,\quad
\int_{\partial\Omega}k\nabla u_h\cdot n=k(12-10h),\quad
\texttt{flux_balance}=-10kh.
\]

这些公式只针对指定的规则 Hex／Prism 划分，不能推广成任意网格上的误差恒等式。

## 本轮验证和复现

[精简证据](../research/data/fem-gen-17-18/validation.json) 固定 production source `b47db77bb458d3838530de78ae14d804b0bf8c66`、tree `4ae873e90ca24dc7671f420d5fd64ef647d067a0` 和可执行文件 SHA-256。两份可下载的收据保留每次实际进程参数、退出码、日志散列与数值指标。[数值运行](../research/data/fem-gen-17-18/native-first/evidence.json) 和[定向拒绝](../research/data/fem-gen-17-18/invalid-first/evidence.json) 的 `EXE`、`MPIEXEC`、`WORK` 分别表示记录所对应的可执行文件、MPI 启动器和各自的工作目录。首次完整数值运行是 `15` records／`44` commands；随后新增拒绝路径用定向 `7` records／`10` commands 首次通过。最终默认门控的 `22` records／`54` commands 由这两次覆盖联合支持，普通数值场景没有因测试文件追加而重跑。

| 独立核对 | 实际结果 |
|---|---:|
| 解析 patch／GL5 稠密 FE 参考场，720 个值 | 最大绝对差 `2.787103881018993e-12` |
| 串行／MPI 2 场，924 个值 | 最大绝对差 `4.440892098500626e-15` |
| 原始输出的 72 项闭式积分／误差／通量离线审计 | 最大绝对差 `2.4279245280922623e-11` |
| Hex 与 Hex+Prism 三层二次 MMS | 观测 L2 阶约 `2`，梯度半范数阶约 `1` |
| 真实 8 Hex+16 Prism 配方，45 点／MPI 2 | 最大场误差 `2.007283228522283e-12` |

Python GL5 参考只复用旧测试中的通用稠密线性消元，不调用生产基函数、几何映射、积分、装配或 mesh reader。另有 C++ 单元矩／刚度／法向检查、分区与远程行支撑检查，以及 `7` 个 Python 参考资格测试。拒绝路径包括积分点均正常但闭角点反转、quad 对两个 triangle、非流形、重复单元、边界别名、角点冲突、局部有限算术失败和全局规约溢出。

相关入口：

```bash
python3 tests/test_scalar3d_reference.py
python3 tests/verify_scalar3d.py --exe build/eonsim --mpiexec mpiexec --work build/scalar3d-check
python3 tests/verify_scalar3d.py --exe build/eonsim --mpiexec mpiexec --work build/scalar3d-invalid --checks invalid
```

工作目录必须是新的；门控保留前次证据。真实配方是 [hex_prism_patch.yaml](../../cases/scalar3d/hex_prism_patch.yaml)，版本化生成器见 [recipes](../../cases/recipes/README.md)。这些小算例只支持正确性与范围结论，没有多节点扩展、性能提升或任意畸变网格收敛承诺。


### 外表面连接和划分顺序

Gmsh 边界单元可从任一合法顶点开始，顺时针或逆时针输入。导入时按体单元确定外向法向，同时检查四边形的四条边。旧版会把节点集相同的交叉四边形静默修正。改正后，同一份交叉输入在准备阶段报错。将相容 Hex+Prism 网格的原始节点 ID 反向映射、倒排单元和区域记录、循环置换各体单元的局部正向编号、翻转所有外表面绕序后，仍可在 MPI1/2 两种布局上重现线性场，最大逐点误差为 `2.50e-12`，两种布局的最大逐点差为 `3.55e-15`。四个内部四边形逐面对两侧计算的最大通量失衡为 `8.07e-13`。[重排算例、错误输入与命令收据](../research/data/fem-gen-17-18/topology-order.json)

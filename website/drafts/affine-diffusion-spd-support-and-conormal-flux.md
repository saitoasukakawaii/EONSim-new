---
title: "算法说明：仿射扩散的 SPD 支撑、强弱式与共法向通量"
description: "推导物理 XY 仿射扩散张量的闭单元正定条件，说明积分点装配、制造解、边界通量、重启身份与独立验证的联系。"
contentStatus: draft
algorithm: "Static physical-XY affine SPD diffusion for P1/Q1/P2"
sourceReferences:
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/f5514687500557061227dc81b49249959e449f2a/include/eonsim/scalar_material.hpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/f5514687500557061227dc81b49249959e449f2a/src/physics/scalar_assembly.cpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/f5514687500557061227dc81b49249959e449f2a/tests/verify_scalar_affine_diffusion.py"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/f5514687500557061227dc81b49249959e449f2a/tests/test_scalar_affine_diffusion_reference.py"
eonsimCommit: "f5514687500557061227dc81b49249959e449f2a"
---

# 算法说明：仿射扩散的 SPD 支撑、强弱式与共法向通量

学习目标：理解为什么仿射扩散的截距可以不正定、为什么顶点检查与积分点检查各有职责，以及为什么弱式装配与制造解源项对材料导数的需求不同。适合了解有限元弱式、二维单元映射与 MPI 分区的读者。本稿采用 algorithm-note 模板，保持未发布；数学结论给出推导，实现固定到所列源码提交，验证引用实际运行收据，性能未作测量。

## 1. 问题定义

在固定、连通的二维物理域上求解

\[
c(x,y)\,\dot u-\nabla\!\cdot\!\bigl(K(x,y)\nabla u\bigr)+r(x,y)u=f,
\qquad K(x,y)=K_0+xG_x+yG_y.
\]

这里的 x、y 是物理 XY 坐标。K、c、r 均与时间无关；每个材料区域可独立指定一个仿射定律，区域覆盖完整替换该系数的默认定律。c 在实际支撑上正有限，r 非负有限，K 在实际闭单元支撑上对称正定（SPD）。若长度单位为 L、时间单位为 T，则 K 与 `c*L²/T` 同量纲，Gx/Gy 与 `K/L` 同量纲，r 与 `c/T` 同量纲；程序要求输入单位自洽，并未在这一增量中引入单位转换。

支持空间沿用 Tri3/P1、Quad4/Q1、相容的 P1/Q1 混合网格和直边 Tri3/P2。新配置允许原来的正标量、常 SPD 矩阵，以及下面的定律：

```yaml
diffusivity:
  constant: [[3, 0.25], [0.25, 2]]
  gradient:
    - [[0.5, 0.25], [0.25, -0.25]]
    - [[-0.25, 0.125], [0.125, 0.75]]
```

`constant` 和两个 `gradient` 分量都可写成有限标量或有限对称 2×2 矩阵。标量 a 表示 aI，因此标量导数也可为负数。`regions` 使用相同语法；K、c、r 三个映射独立解析和回退。解析器没有把这些输入扩展成任意表达式、时变材料或非线性材料。[配置解析][config]与[材料类型][material]定义了这一边界。

## 2. 数学定义：材料正定性与自然边界

### 2.1 必须正定的是实际 K

K0、Gx、Gy 都是对称系数矩阵，只有实际 K(x,y) 需要 SPD。当所有梯度为零时，K0 就是实际常张量，必须沿用原 SPD 校验；存在非零梯度时，K0 可能对应域外的坐标原点，对它单独要求 SPD 会拒绝合法问题。

实际数值测试在平移域 `[2,3]×[1,2]` 使用

\[
K_0=\begin{pmatrix}-2&1/4\\1/4&-2\end{pmatrix},\quad
G_x=\begin{pmatrix}1&1/8\\1/8&1/2\end{pmatrix},\quad
G_y=\begin{pmatrix}1/2&-1/8\\-1/8&2\end{pmatrix}.
\]

K0 为负定矩阵，但在左下角 `(2,1)`，实际矩阵为 `[[1/2,3/8],[3/8,1]]`，行列式为 `23/64>0`；其他顶点也为 SPD。这个场景同时检查了默认定律可以拥有非 SPD 截距，以及材料取值确实使用平移后的物理坐标。[平移场景与有理参考][numerical-test]、[精确局部检查][rational-test]给出具体构造。

### 2.2 通量符号与弱式

本文使用代码中的外向共法向通量约定

\[
g=\boldsymbol n^T K\nabla u,
\qquad
\boldsymbol n^T K\nabla u+\beta u=g_R\quad\text{on }\Gamma_R.
\]

对本质边界上为零的检验函数 v 分部积分，得到

\[
\begin{aligned}
&\int_\Omega c v\dot u\,d\Omega
+\int_\Omega \nabla v^T K\nabla u\,d\Omega
+\int_\Omega rvu\,d\Omega
+\int_{\Gamma_R}\beta vu\,d\Gamma\\
&\hspace{1em}=\int_\Omega vf\,d\Omega
+\int_{\Gamma_N}vg\,d\Gamma
+\int_{\Gamma_R}vg_R\,d\Gamma.
\end{aligned}
\]

因此扩散单元矩阵为

\[
(A_K^e)_{ij}=\int_{\Omega_e}\nabla N_i^T K(x,y)\nabla N_j\,d\Omega.
\]

积分点刚度直接使用 K 的点值，不另加 `grad(K)` 项。用户给出的 Neumann/Robin `value` 已是完整 g 或 gR，不能再乘一次材料。[共享局部装配][assembly-kernel]、[P1/Q1 驱动][driver-linear]和[P2 驱动][driver-p2]遵循这个约定。

## 3. 算法步骤：从配置到接受状态

1. **解析定律。** 检查严格键集合、形状、有限性和对称性，规范 signed zero。常量输入保留原 SPD 检查和常量求值顺序；非零梯度先形成未在空间上求值的定律。
2. **准备本地几何与材料。** 解析每个本地单元的区域覆盖，在几何顶点、体积分点和外边积分点评价 K，并检查有限且 SPD。内置 MMS 额外需要 `div(K)`，在这个阶段检查其导数和是否有限；显式源项不评价未使用的导数和。
3. **完成共同错误边界。** 上述可抛错工作位于既有 geometry `local_stage` 内。所有 rank 同步本地失败后，才按排序后的配置标签检查全局存在性。只有一个 rank 拥有某区域也必须遵守相同 collective 顺序。
4. **装配当前试算。** 共享 kernel 消费缓存的 Kq、cq、rq；质量历史载荷仍只乘容量。source/natural 使用阶段时刻，本质边界使用端点时刻；静态 K 没有新增时间历史。
5. **求解与提交。** 本地贡献检查通过后才执行 PETSc 插入；沿原逻辑求解、恢复端点、接受时间步、输出和写 checkpoint。材料输入或几何检查失败不能发布试算字段或检查点。

`-prepare` 对仿射定律检查语法与系数，实际支撑校验在 solve 几何准备完成；已有网格有效性和分区校验仍保留。实现入口是 [`prepare_scalar_assembly`][assembly]、[`evaluate_scalar_assembly`][assembly-kernel]，材料区域计划见 [`prepare_scalar_materials`][plan]。

## 4. 关键推导

### 4.1 SPD 锥的凸性为什么适用

用几何形函数 φa 表示实际点：

\[
\boldsymbol x(\xi)=\sum_a\phi_a(\xi)\boldsymbol x_a,
\qquad \phi_a\ge0,\qquad\sum_a\phi_a=1.
\]

由于 K 对物理坐标仿射，

\[
K(\boldsymbol x(\xi))=\sum_a\phi_a(\xi)K(\boldsymbol x_a).
\]

对任意非零向量 z，若所有顶点矩阵 Ka 都严格 SPD，则

\[
z^T K(\boldsymbol x(\xi))z
=\sum_a\phi_a(\xi)\,z^T K_a z>0.
\]

这就是正定矩阵集合的凸性在本问题中的直接应用。Tri3 的重心几何形函数以及合法 Q1 映射的双线性几何形函数，在参考单元上均非负且和为一。即使 Q1 几何不是仿射映射，上式仍成立，因为它利用的是物理 K 的仿射性和几何插值的凸组合性质。

P2 在这里改变的是**场基函数**。几何仍由三个顶点的直边 Tri3 表示，所以 P2 场基函数可能取负不影响这个证明。不能把本论证直接推广到使用高次曲边几何、且几何形函数可能为负的实现。

严格正定还要求顶点处不能出现零特征值。内部 Gauss 点全部 SPD，不足以排除角点奇异或不定。[拒绝测试][restart-test]特意保持角点对角项为正，并构造角点行列式非正而内部四点、五点规则均为 SPD 的情形，从而区分行列式条件与单纯的正对角检查。

### 4.2 顶点足够，为什么还检查积分点

上一节是精确算术下的支撑论证。实现计算 `K0+x*Gx+y*Gy` 时，有限输入仍可能溢出，或在病态尺度下产生不可用的点值。因此顶点负责覆盖几何支撑，体／边积分点复验负责确保真正进入装配的数值有限且正定。

点值类型 `ScalarDiffusion2D` 采用缩放乘积与 FMA 余项比较行列式符号，避免直接计算 `Kxx*Kyy-Kxy²` 的溢出／下溢问题；新定律复用这一验证边界，没有把坏材料裁剪成正定，也没有引入正定容差放宽。[点值与定律的分离][material]使“有限对称系数”和“已验证 SPD 点值”具有不同类型语义。

### 4.3 弱式没有额外导数项，MMS 必须保留完整 div(K)

制造解从强式生成 f。展开散度得到

\[
\nabla\!\cdot(K\nabla u)=K:\nabla^2u+\boldsymbol b\cdot\nabla u,
\qquad
\boldsymbol b=
\begin{pmatrix}
G_{x,xx}+G_{y,xy}\\
G_{x,xy}+G_{y,yy}
\end{pmatrix}.
\]

所以

\[
f=c\dot u-K:\nabla^2u-\boldsymbol b\cdot\nabla u+ru.
\]

省略 b 会改变被验证的 PDE。只把常张量 MMS 中的 K 替换为 K(x,y)，不会自动补上这两个一阶导数贡献。

实际对照使用第 1 节的 K、`c=2+0.2x+0.3y`、`r=0.75+0.2x+0.3y` 和

\[
u=(1+x+2y+x^2+2y^2)e^{-t},\qquad \boldsymbol b=(5/8,1)^T.
\]

独立展开后，显式源项为

\[
f=(-143/8-5x/2-9y-5x^2/4-5y^2/2)e^{-t}.
\]

有理多项式测试逐项证明它与 MMS 相同，并检查 Robin/Neumann 数据。数值 gate 再把两种输入送入同一二进制比较实际输出；参考端另计算遗漏 b 的错误方程，确认夹具能分辨该错误。[源项与边界的有理检查][rational-test]、[Q1/P2 双路径对照][numerical-test]共同避免只比较两个共享遗漏的计算过程。

内置 MMS 目前允许单一全域仿射 K，仍禁止与 K 的 `regions` 同时使用。分段 K 的源项和边界由显式输入描述；这一限制见[配置解析][config]，并未由本次验证取消。

### 4.4 P1 的中心材料特例与畸变 Q1

直边 P1 三角形上的物理梯度为常数。若 xc 是物理三角形重心，则仿射 K 满足

\[
\int_{\Omega_e}\nabla N_i^T K\nabla N_j\,d\Omega
=|\Omega_e|\,\nabla N_i^T K(\boldsymbol x_c)\nabla N_j.
\]

因此 P1 局部刚度对“积分点 K”和“重心平均 K”的比较本来就应一致。这个恒等式只针对该扩散矩阵，不能推广到包含变化的检验函数、解梯度或边界数据的其他积分。P2 和一般 Q1 的梯度变化使材料与梯度乘积不能如此拆分；测试要求这些场景确实能分辨中心取值。[局部矩阵参考][numerical-test]中明确记录了这个区别。

畸变 Q1 还带来另一层问题：物理梯度包含 Jacobian 的逆，完整刚度被积函数一般是有理函数，四点与五点 Gauss 的结果不必相等。把两种积分结果的差直接判为装配错误，会把积分误差和实现错误混在一起。

本轮对畸变 Q1 使用解析补丁 `u=1+x+2y`。等参 Q1 能准确表示该物理仿射场；收缩到这个场后物理梯度恒定，相关积分中的逆 Jacobian 因子可以消去，源项和边界也有明确解析值。验收比较节点场、独立重构范数和外向通量，而不强求完整有理刚度矩阵的两种积分规则相等。[畸变补丁场景][numerical-test]另检查几何的双线性交叉项确实非零，避免意外退化为平行四边形。

## 5. 数据结构、边界缓存与重启身份

### 5.1 同一物理点使用同一材料

`ScalarMaterialPlan` 按本地单元顺序保存定律；`ScalarAssemblyCell::diffusivities` 缓存 16 个体积分点张量。外边计划记录唯一相邻单元，并在 4 个边积分点用该单元的定律生成 `ScalarAssemblyBoundary::diffusivities`。MMS 自然边界和 P1/Q1 重构梯度通量诊断都消费这些边点缓存。[准备阶段][assembly]与[缓存消费][assembly-kernel]没有引入新的 DoF 或积分点通信。

边界缓存还必须与积分点方向一致。[Gmsh 导入][gmsh]把外边端点重排为相邻 CCW 单元的边方向，[分区序列化][partition]保留端点顺序，因此驱动沿参考边使用的第 j 个积分点与第 j 个缓存张量对应。只使用相邻单元中心 K，或把反向边的缓存直接按正向索引消费，都会改变空间变化的自然通量。

区域接口测试使用连续分段场

\[
u=\begin{cases}x,&x\le1/2,\\x/2+1/4,&x>1/2,\end{cases}
\quad
K_L=\operatorname{diag}(1+y,4+x),\quad
K_R=\operatorname{diag}(2+2y,3+x/2).
\]

以共同法向 `(1,0)` 比较两侧，均有 `n·K∇u=1+y`，接口积分均为 `3/2`。若分别采用两个子域的外法向，两值应互为相反数。测试对实际输出单元的两侧边迹积分，同时检查两侧覆盖长度均为 1；共形弱式无需再向接口添加一个重复通量载荷。[接口构造与检查][numerical-test]覆盖 P1、Q1、P2 和混合空间。

### 5.2 配置身份包含完整定律

任何配置 K 的梯度非零，包括未使用的默认值，都启用最高优先级的新身份域：`scalar2d-affine-diffusion-v1-` 或 `scalar-p2-affine-diffusion-v1-`。每个 K 记录 K0/Gx/Gy 各自的 `(xx,xy,yy)`，共九个系数；默认值、区域数量、规范 tag 排序覆盖均完整保留。c/r 同样记录默认与区域的截距及两个梯度分量。当前单元采样值不足以代表配置身份，局部没有的区域和被完全覆盖的默认值也不能省略。[签名参数序列][plan]与[两类驱动的域选择][driver-p2]共同实施这个规则。

全部 K 梯度为零时，返回原常量点值并保留旧参数次序。已有的六类身份路径——uniform、material、capacity、reaction、affine-capacity、affine-reaction——按原规则选择；名称／数字 tag、标量／等价矩阵和 signed zero 规范一致。静态 K 不增加 checkpoint dataset，也不改变 BDF2 的 u 历史或 generalized-alpha 的算法率。

验证范围需要分开读：**同一候选二进制**测试 Q1/P2 各六类旧域，共 12 次零梯度输入兼容恢复；**跨 GEN07/GEN08 二进制**只选 Q1 affine-reaction 和 P2 affine-capacity 两个代表，执行四次双向恢复。后者没有声称覆盖全部六域。[恢复脚本][restart-test]显式区分两个入口。

## 6. EONSim 实现与源码定位

本文固定源码与测试提交为 `f5514687500557061227dc81b49249959e449f2a`。所有下列源码链接均指向该提交，不随 main 后续变化。

| 文件与入口 | 对应责任 |
|---|---|
| [scalar_material.hpp][material] / `ScalarDiffusionLaw2D`、`ScalarDiffusion2D` | 有限对称定律与 SPD 点值分离，常量快路径，完整导数 |
| [config.cpp][config] / `scalar_diffusivity` | 新旧语法、对称性和有限性检查、MMS 支持边界 |
| [scalar_material_plan.cpp][plan] | 区域回退、配置标志、完整 K/c/r 身份 |
| [scalar_assembly.cpp][assembly] / `prepare_scalar_assembly` | 顶点和体／边积分点验证，邻单元缓存，共同错误边界 |
| [scalar_assembly.hpp][assembly-kernel] / `evaluate_scalar_assembly` | 点值刚度与阶段回调，容量历史载荷保持 |
| [scalar2d.cpp][driver-linear]、[scalar_p2.cpp][driver-p2] | 完整强式 MMS、自然通量、旧常量算术和身份域 |
| [verify_scalar_affine_diffusion.py][numerical-test]、[有理参考][rational-test] | 稠密离散轨迹、显式源项对照、接口与畸变补丁 |
| [verify_scalar_affine_diffusion_restart.py][restart-test] | 规范化、完整身份、单 rank 拒绝与双向恢复 |

## 7. 复杂度和性能影响

固定空间、固定积分规则下，准备和装配随本地单元／边数量线性增长；每个体积分点仍计算固定大小的局部矩阵。扩散点缓存保存 48 个 double／单元、12 个 double／外边，另有每单元两个 MMS 散度分量和定律中的常量点缓存。这些数字描述源码中的数值分量，不是峰值内存实测。[缓存结构][assembly-kernel]未新增全局场收集。

静态缓存避免每次试算重复解释材料定律，但本轮没有计时、内存 profiling、强扩展或多节点测量，不能据此宣称性能提升。

## 8. 验证策略与实际本地证据

2026-12-07 的本地验证使用锁定 PETSc 3.23.7、Release、每 rank 单线程和 1/2 rank 小网格。候选二进制 SHA256 为 `600c8ad1d039e6a3d9c205c824fc6ce43a18f06c99501ce81c35dd27b2e140ab`。完整 argv、软件环境、结果和失败归档见 [GEN08 结构化收据](../../docs/research/data/fem-gen-08/validation.json)。本节只报告实际执行，不把直接 Python gate 重复计为本地 CTest。

### 8.1 数值参考具有哪些独立性

生产体积分沿用每轴四点 Gauss，三角形采用 Duffy 映射；测试使用独立 Python 每轴五点规则、稠密 FE 组装和端点形式的 BE、变步 BDF2、generalized-alpha 方程，再与输出字段比较。参考读取输出网格与节点身份，但不读取生产装配矩阵。四项单独的 `Fraction` 有理测试又通过精确多项式微分、乘法和积分，校验 P1/Q1/P2 的全部局部刚度条目，以及显式源项和共法向边界数据。[数值 gate][numerical-test]和[有理参考][rational-test]提供完整实现。

| 实际执行范围 | 结果 |
|---|---|
| 四项有理参考 | 4/4 通过；平移 P1、P2、Q1 刚度与显式 MMS／边界等式 |
| 新数值 gate | 首次通过 13 场景、26 命令；8 个瞬态场景共 32 接受步，另有 4 个区域补丁与 1 个畸变 Q1 补丁 |
| 场值／算法率及稳态双参考 | 681 个标量比较，最大绝对误差 `2.141931076948822e-10`；P1/Q1 `2e-9`、P2 `2e-8` 门槛保持 |
| 输出诊断 | P1/Q1 的 20 步各 5 项、P2 的 12 步各 1 项，共 112 项；最大误差 `7.918998790046317e-12` |
| P1 MPI1/2 对照 | 最大差 `2.220446049250313e-15` |
| Q1／P2 的 MMS 与显式输入对照 | 最大差分别 `2.4868995751603507e-14`、`3.552713678800501e-15` |
| 四空间接口 | 80 个两侧边迹点，最大共法向误差 `1.5765166949677223e-14`，两侧积分均为 1.5 |
| 畸变 Q1 | 几何交叉项最大约 0.02761，节点误差 `1.098676705169055e-12`；外向通量 `2.624999999995493`，解析值 2.625 |

P2 目前只输出该表使用的 `integral`，本轮没有新增 P2 阶段通量日志。数值 gate 执行后复核发现，按“字段存在才比较”会漏掉未来的诊断缺键；最终脚本增加了必需键断言。新增谓词已在原八份真实日志上核验全部 112 项，原日志和二进制不变，未重复执行 26 条生产命令。收据分别记录完整 gate 与这个后续谓词核验；四项有理测试也没有为了归档再次运行。

### 8.2 身份、恢复和单 rank 失败

恢复／拒绝 gate 最终通过 95 项结果、143 条命令，其中 79 条是预期拒绝：52 项签名改变、21 项非法输入和 6 项局部几何错误。新仿射域的四次恢复与六类旧域的十二次恢复，字段和历史比较均为零差。独立 GEN07 双向探针有 2 场景、22 命令、4 次双向恢复，602 个场／率值、230 个历史值和 20 对 checkpoint dataset 的 132 个值均为零差。[恢复脚本][restart-test]与[原始结果归档](../../docs/research/data/fem-gen-08/validation.json)区分这些计数。

局部失败夹具的 region 20 只有 rank 1 持有一个单元；rank 0 没有该区域，但仍参与共同错误协议。负角点例的最小顶点行列式约 `-0.002001`，内部 GL4／GL5 最小行列式仍约 `0.09725`／`0.06613`；奇异角点例同样保持内部 SPD。另检查有限系数在实际坐标求值时溢出，以及非 SPD 截距但实际支撑合法的正对照。拒绝后字段和 checkpoint 不发布，既有输出与分区快照保持不变。

首次恢复 gate 曾在第一条 prepare 启动时出现 OpenMP Error #15，尚未产生 gate 结果。失败日志保留；最小重放和随后串行执行的 gate 在源码、环境和容差不变时成功，没有使用 `KMP_DUPLICATE_LIB_OK`。重复运行时初始化的根因未确证，不能把“并发启动相关”的怀疑写成已定位原因。数值 gate 的首次 26 命令未遇到该错误。

### 8.3 可运行 mixed 示例

[affine_diffusion.yaml][example]在单位方形上使用 16 个 Tri3、8 个 Quad4、25 个唯一节点和 MPI2，精确场为 `u=1+x+2y`。示例张量给出

\[
K\nabla u=(5+1.4x+0.7y,\;5+1.2x+2.1y)^T,
\qquad f=-3.5.
\]

左侧 Dirichlet、上下 Neumann、右侧 Robin 共同检查边界符号与逐点 K。实际运行的线性相对／绝对容差为 `1e-11`／`1e-12`；输出节点场最大误差 `2.7342572650468355e-12`。独立五点积分重构得到 `∫u=2.5000000000000133`，左、右、下、上四侧外向通量依次为约 `-5.35、6.75、-5.6、7.7`，总和 `3.50000000000089`，与源项积分 `-3.5` 相抵。原始 `gen08-example/example.json`、输入哈希与检查脚本来源保存在[结构化收据](../../docs/research/data/fem-gen-08/validation.json)。这是一项补丁与通量验证，没有网格加密收敛阶或性能结论。

### 8.4 复现入口

下列以仓库根目录为工作目录展示命令入口；`mpiexec` 应来自锁定依赖环境。实际执行的绝对路径、环境文件及跨版本基线指纹均在上述收据中，以下命令不代表本次编写草稿又执行了一遍测试。

```sh
python -m unittest discover -s tests -p test_scalar_affine_diffusion_reference.py -v
python tests/verify_scalar_affine_diffusion.py --executable build/fem-gen-08-release/eonsim --mpiexec mpiexec --work build/fem-gen-08-release/scalar_affine_diffusion
python tests/verify_scalar_affine_diffusion_restart.py --executable build/fem-gen-08-release/eonsim --mpiexec mpiexec --work build/fem-gen-08-release/scalar_affine_diffusion_restart
python tests/verify_scalar_affine_diffusion_restart.py --executable build/fem-gen-08-release/eonsim --mpiexec mpiexec --work build/fem-gen-08-release/gen07_compatibility --baseline-executable ../EONSim-new/build/fem-gen-07-release/eonsim --baseline-commit f17d0f220a7c2092f3f501961d0264a1acd57b08
```

## 9. 适用范围与失效模式

本轮资格限于既有二维空间、固定几何、静态仿射物理 XY 材料和所列小网格 MPI1/2。SPD 扩散仍保留常数梯度为零的模态；纯 Neumann 定解继续取决于既有瞬态／实际反应规则，没有因材料空间变化而自动消除常数零空间。

更高次空间 K 不再由顶点值控制；曲边高次几何需要重新检查凸组合假设。时变 K、依赖 u 的非线性 K、半正定／不定扩散、新拓扑和更大规模没有由本增量实现或验证。没有新增空间／时间收敛阶结果，也没有 Debug、旧 PETSc、多节点或性能资格声明。

## 10. 来源与审阅练习

理论依据是本文给出的弱式、乘积求导与 SPD 凸性推导；实现依据是第 6 节固定提交的代码；验证依据是第 8 节真实输出和[归档收据](../../docs/research/data/fem-gen-08/validation.json)。本稿没有引用未核查的外部文献。

进一步审阅可以检查三个问题：把 K 改成二次空间函数后，怎样构造“所有顶点 SPD、内部却不定”的反例？如果加入曲边 P2 几何，哪些步骤不能继续依赖当前三顶点证明？如果改为 `K=K(u)`，线性化会在现有刚度之外增加哪项一致切线？这些问题说明下一扩展需要重新建立哪些契约，不属于本轮已交付能力。

本稿精细误差引用本地验证；源码 [run 47765497815](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47765497815) 已实际通过 100/100 项 Release 与 67 项 Python，失败、跳过和旧数值复用均为零。最终诊断必需键断言已由该次完整源码 CI 执行。文档提交仍须核对来源复用与完整网站检查，不据此提前宣称已合并或发布；最终状态以 [PR #103](https://github.com/saitoasukakawaii/EONSim-new/pull/103) 的实际记录为准。

[material]: https://github.com/saitoasukakawaii/EONSim-new/blob/f5514687500557061227dc81b49249959e449f2a/include/eonsim/scalar_material.hpp
[config]: https://github.com/saitoasukakawaii/EONSim-new/blob/f5514687500557061227dc81b49249959e449f2a/src/core/config.cpp
[plan]: https://github.com/saitoasukakawaii/EONSim-new/blob/f5514687500557061227dc81b49249959e449f2a/src/physics/scalar_material_plan.cpp
[assembly]: https://github.com/saitoasukakawaii/EONSim-new/blob/f5514687500557061227dc81b49249959e449f2a/src/physics/scalar_assembly.cpp
[assembly-kernel]: https://github.com/saitoasukakawaii/EONSim-new/blob/f5514687500557061227dc81b49249959e449f2a/src/physics/scalar_assembly.hpp
[driver-linear]: https://github.com/saitoasukakawaii/EONSim-new/blob/f5514687500557061227dc81b49249959e449f2a/src/physics/scalar2d.cpp
[driver-p2]: https://github.com/saitoasukakawaii/EONSim-new/blob/f5514687500557061227dc81b49249959e449f2a/src/physics/scalar_p2.cpp
[gmsh]: https://github.com/saitoasukakawaii/EONSim-new/blob/f5514687500557061227dc81b49249959e449f2a/src/mesh/gmsh.cpp
[partition]: https://github.com/saitoasukakawaii/EONSim-new/blob/f5514687500557061227dc81b49249959e449f2a/src/mesh/partition.cpp
[numerical-test]: https://github.com/saitoasukakawaii/EONSim-new/blob/f5514687500557061227dc81b49249959e449f2a/tests/verify_scalar_affine_diffusion.py
[rational-test]: https://github.com/saitoasukakawaii/EONSim-new/blob/f5514687500557061227dc81b49249959e449f2a/tests/test_scalar_affine_diffusion_reference.py
[restart-test]: https://github.com/saitoasukakawaii/EONSim-new/blob/f5514687500557061227dc81b49249959e449f2a/tests/verify_scalar_affine_diffusion_restart.py
[example]: https://github.com/saitoasukakawaii/EONSim-new/blob/f5514687500557061227dc81b49249959e449f2a/cases/scalar2d/affine_diffusion.yaml

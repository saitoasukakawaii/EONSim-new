---
title: "三维 NURBS 流固耦合中的矩阵自由切线"
description: "从张量积插值到移动构形的强残量，说明哪些导数必须进入一次方向作用。"
contentStatus: draft
algorithm: "Conforming NURBS ALE FSI"
sourceReferences:
  - "EONSim L2_MONOLITHIC_FSI.md"
  - "EONSim src/physics/fsi/mapped_law.hpp"
eonsimCommit: "a7245da1d0937b1d37929de8edaf4646225e1afa"
---

# 三维 NURBS 流固耦合中的矩阵自由切线

## 从一个界面自由度看耦合

本文面向实现 ALE 有限元的开发者。目标是从一个速度扰动追踪载荷、几何和网格速度的变化，并用独立差分检查遗漏项。以下推导限定在三维共形双体、后向欧拉、牛顿流体及可压缩 Neo-Hookean 族固体。

流体的 $w$ 上表面和固体的 $w$ 下表面按相同方向排列。两侧切向次数、结点向量、控制点相同，迹权重允许相差一个全局正比例。界面共用速度系数 $v$，本步位移为 $d_n+\Delta t\,v$。一次速度扰动同时产生 $\delta u=\delta v$、$\delta d=\Delta t\,\delta v$ 和 $\delta w_m=\delta v$。两侧动量残量相加。调和网格方程只返回流体网格内部行，否则改变网格刚度也会改变物理反力。

## 先插值，再施加转置

设参数坐标为 $\xi$，多项式张量积基为 $B_a$，正权重为 $w_a$。用三次一维收缩分别求分子 $A=\sum B_a w_a c_a$ 与分母 $D=\sum B_a w_a$ 及其导数。由 $A=D u$ 得到

$$
u_{,i}=\frac{A_{,i}-uD_{,i}}{D},\qquad
u_{,ij}=\frac{A_{,ij}-uD_{,ij}-u_{,i}D_{,j}-u_{,j}D_{,i}}{D}.
$$

积分时先把物理通量变成参数坐标下的值和梯度系数，乘一次积分权和行列式，再对商法则及三个一维收缩逆序施加转置。二阶导数进入强残量，测试函数只用到一阶导数。每方向 $p+1$ 个高斯点时，单个标量场的张量积求值随 $p$ 的理论工作量为 $O((p+1)^4)$。实际实现各轴只支持一至三次。该估计不包含几何认证、材料、通信或迭代次数。

## 移动曲面下的强残量

当前坐标映射的雅可比记作 $J=\partial x/\partial\xi$。将 $u_i(x(\xi))$ 求导两次，可得

$$
H_x(u_i)=J^{-T}\left[H_\xi(u_i)-\sum_k (\partial_{x_k} u_i) H_\xi(x_k)\right]J^{-1}.
$$

直接丢掉坐标曲率会使物理仿射速度在曲线参数化下产生伪黏性残量。将上式收缩为 $\Delta u+\nabla\mathrm{div}\,u$，送入原有的 SUPG/PSPG 或 VMS 点响应。几何、度量、稳定化参数、测试函数梯度及体积权一并通过单方向链式求导。固体侧使用参考梯度和已分解的第一 Piola 应力切线。

每个新区间构形用齐次 Bézier 控制网和带外向舍入的区间界判断局部正向。界不足时递归细分，每个结点区间最多访问 1023 个子域，深度上限 18。达到上限仍无法认证会保守拒绝。该检查无法排除远处表面自交。Krylov 方向无需作为实际构形认证。

## 控制系数与低阶预条件

把同一个控制编号直接当作低阶节点编号，在一次插值上能通过检查，却会高估高阶样条短波扰动的响应。以一维二次 Bernstein 基为例，控制系数 $(1,-1,1)$ 在中点的值为零。把它当作三节点折线，中点值会变成 $-1$。在四步曲管试算中直接使用 Q1 确实比对角缩放需要更多迭代。

[低阶算子](../../src/physics/nurbs_low_order.cpp)在相邻 Greville 点之间使用三线性基。物理系数取自已验证的高阶映射。对各轴的结点取相邻 $p$ 个结点的均值，形成配点 $g_i$。定义 $C_{ia}=B_a(g_i)w_a/\sum_b B_b(g_i)w_b$。同一场每个分量分别插值，固体首层直接引用流体共享速度。

对 ALE 内部行，记内部和界面下标为 $I$ 和 $T$。试增量的内部样本为 $C_{II}\delta d_I+\Delta t C_{IT}\delta v_T$，测试函数只用 $C_{II}$。保留完整有理分母。若遗漏壁速一项，即使所有速度相同、内部位移增量也匹配，靠壁配点的平移量仍会偏小。若在转置端也加同一项，网格反力就会进入物理动量。

因此[预条件矩阵](../../src/physics/nurbs_projection.cpp)用 $C_0^T P_{Q1} C_{\Delta t}$。按行计算稀疏乘积，保留符号图，时间步变化时更新数值。显式投影会扩大图。在两组独立小管段试算中，Q1 的 21658 和 51646 个结构项分别扩大到 81900 和 258804 项。选择时需要把分解存储与迭代数一起比较。

## 用三个一维带状求解代替三维投影

[Pazner](https://doi.org/10.1137/19M1282052)将高阶矩阵自由作用与细化低阶有限元预条件相结合。[Loli、Sangalli 和 Tani](https://arxiv.org/abs/2006.02313)用对角缩放与一维矩阵的 Kronecker 积构造等几何质量矩阵预条件，并讨论多块加性 Schwarz 方法。[Mika、Hiemstra 和 Schillinger](https://doi.org/10.1007/s10915-026-03253-4)研究了张量积离散中的矩阵自由近似预条件。这里借鉴低阶辅助空间与张量结构，把它们用于非对称单体 FSI 的传递步骤。上述椭圆问题或质量矩阵的收敛结论不能直接外推到当前流固耦合系统。

令 $B=B_w\otimes B_v\otimes B_u$，三因子分别为沿参数方向的一维 B 样条配点矩阵，$w$ 为全体权重。用 $D(a)$ 表示向量 $a$ 构成的对角矩阵。由有理基定义直接得到

$$
 C=D(Bw)^{-1} B D(w),\qquad
 C^{-1}=D(w)^{-1}(B_w^{-1}\otimes B_v^{-1}\otimes B_u^{-1})D(Bw).
$$

左右缩放保留完整的三维权重信息，不要求权重能按方向分离。一至三次的每个一维配点矩阵半带宽至多为二。构造时做带状 LU，应用时沿三轴原位代回。[逆传递](../../src/physics/nurbs_inverse.cpp)先求流体速度和压力，再从固体和网格内层样本中扣除已知壁面系数的贡献。对偶端反向执行，网格取零提升。

对于单对体块和保持约束子空间的传递，若低阶系统精确求解，在自由行上可按下式施加显式投影的逆。

$$
 (C_0^T P_{Q1} C_{\Delta t})^{-1}r
 =C_{\Delta t}^{-1}P_{Q1}^{-1}C_0^{-T}r .
$$

[分布式实现](../../src/physics/nurbs_tensor_pc.cpp)用 PETSc 的 PCShell 包装原有低阶预条件。若 $R_k$ 提取局部控制量，$M=\sum_k R_k^T R_k$ 对自由行记录共享次数，$D$ 投影到自由行，则原变量传递取 $T_s=D M^{-1}\sum_k R_k^T C_{s,k}^{-1}R_k D$。先应用 $T_0^T$，再调用低阶 PC，最后应用 $T_{\Delta t}$ 并恢复约束单位行。这样对偶载荷在散发前分摊，原变量在汇总后平均。若采用任意内部点约束、一般共享映射或不完全分解，这个组合只作为近似预条件。完整高阶残量和真实线性残量继续独立检查。

构造时选用 `FsiPreconditioner::tensor`，指定的 PETSc PC 作用于 Q1 矩阵。代码见 [a9de8c55](https://github.com/saitoasukakawaii/EONSim-new/commit/a9de8c559d64ef24196a00f84571ae35ac233a9a)。三个尺寸的[四步脉冲试算](../../docs/development/CODEX_SESSION_LOG.md)中，分方向施加的迭代次数与显式投影相同。小系统每次变换的代价可能超过减小分解填充的收益，应同时比较建图、刷新、回代、通信和总耗时。

如果存储预算只允许对角缩放，[269a3b4b](https://github.com/saitoasukakawaii/EONSim-new/commit/269a3b4be5d2d270d16f1e6d934bf53dd8b49da4) 提供 `FsiPreconditioner::vector_jacobi`。该模式仍用精确的 Jv。预条件只把原来的场缩放存入一个分布式向量，使用 PETSc 对角 Jacobi。没有投影图、Q1 图或对角 AIJ，代价是保留原对角缩放的迭代特性。

## 多体块的 Q1 分块多重网格

[7ec28709](https://github.com/saitoasukakawaii/EONSim-new/commit/7ec2870934ea4117637bd03c1778405c467afa93) 将 [Pazner 的低阶辅助空间思路](https://arxiv.org/abs/1908.07071)用于有理 Greville 网格。高阶算子始终施加当前构形的方向导数，低阶矩阵单独装配。这里借鉴 [Jodlbauer、Langer 和 Wick 的单体 FSI 分块求解](https://arxiv.org/abs/1801.05648)，针对本程序的界面消元重新选块。椭圆问题的谱等价结论不能直接推广到这个非对称系统。

令 $f$ 为内部流速，$s$ 为所有壁速度，含已合并的界面动量，$p$ 为流体压力，$m$ 为独立 ALE 位移。按这一顺序，低阶近似冻结流体几何，网格方程仍接收壁速度增量。记 $D_i$ 为压力行的速度列，$G_i$ 为动量行的压力列，$C$ 为压力稳定项。按 [SIMPLE 的对角近似](https://doi.org/10.1016/j.jcp.2007.09.026)构造

$$
\widehat S=C-\sum_{i\in\{f,s\}} D_i\,\mathrm{diag}(A_{ii})^{-1}G_i .
$$

保留两个独立耦合块可容纳 SUPG 和 PSPG。每次从零开始，按 $f,s,p,s,f,m$ 依次取当前低阶残量 $b-P_{Q1}z$，限制到对应场，施加一次子预条件并累加校正。原始图用于非对角耦合。约束行列对称消元限于各场私有矩阵。每个全局行按所有生产体块的槽位归类，共享行类别矛盾时集体报错。该划分与用户自定义的残量分组分离。

选用 `FsiPreconditioner::block_mg`、右预条件 FGMRES 和 `-pc_type none`。四场分别接受 `-nurbs_fluid_pc_type`、`-nurbs_solid_pc_type`、`-nurbs_pressure_pc_type`、`-nurbs_mesh_pc_type`。每块超过 32 行时默认 PETSc GAMG，粗层目标 24 行，否则用 Jacobi。层级随低阶 P 更新，实际层数由 FsiStepResult 报告。这是代数多重网格，尚未构建几何嵌套的结点插入层级。[源代码](../../src/physics/nurbs_block_pc.cpp)和[回归命令](../../docs/development/CODEX_SESSION_LOG.md)。

## 合成主动脉弓

[血管 NURBS 扫掠建模](https://pmc.ncbi.nlm.nih.gov/articles/PMC2839408/)启发了[算例几何](../../tests/nurbs_aorta.hpp)。沿两段直管和两段有理四分之一圆扫掠方形流体核心与四个环周流体块，在外侧配四个实体壁块。核心没有结构历史，全部网格位移参与 ALE。截面没有中空孔或坍缩轴。以管腔半径为一，弯曲半径 3、直段各 2、壁厚 0.15，截面积为 $\pi$，管腔体积为 $\pi(4+3\pi)$。流体三向二次，壁厚方向一次。9 个轴向控制层合计 1575 行，249 行固定。

[两步验证](../../tests/verify_nurbs_aorta.cpp)从静止开始，用默认无量纲参数和时间步 0.1。入口峰值 0.03、0.06，出口自然牵引，两端固定壁和网格。入口二次有理插值在 Greville 采样点满足抛物线，独立高阶积分得到单位峰值通量约 1.571813，比解析抛物线高约 0.065%。压力和位移通过有理基在入口中心和弓顶内壁插值。长度可按 12 mm 半径解释，材料和流量未作生理标定。无分支、无患者数据，两个时间步只验证数值实现。

## 插结、按场计算残量和固定端 RCR

[Hughes、Cottrell 与 Bazilevs](https://doi.org/10.1016/j.cma.2004.10.008)提出在几何表示不变的条件下细化等几何空间。[插结实现](../../src/fem/nurbs.cpp)沿每条张量积控制线处理排序后的内部结点。对相邻点以 $a=(1-\alpha)w_{i-1}$、$b=\alpha w_i$ 作[齐次插值](https://pages.mtu.edu/~shene/COURSES/cs3621/NOTES/spline/NURBS/NURBS-knot-insert.html)，新权重为 $a+b$，新坐标为 $aP_{i-1}/(a+b)+bP_i/(a+b)$。标量控制量按相同系数延拓。调用 `insert_knots(patch,axis,knots,&field)`，返回新体块，成功后替换标量场。相邻体块需同步细化迹空间。[四档轴向样例](https://github.com/saitoasukakawaii/EONSim-new/commit/d58fc6828c85d11ef7dfff6381a1d7b528f80890)保持入口、弓顶和出口位置，未改变横截面分辨率。

设 $R_i$ 提取场 $i$。利用 $R_i(b-Pz)=R_i b-(R_iP)z$，[分块路径](../../src/physics/nurbs_block_pc.cpp)只在当前场重算残量。四个行块保留完整列并占用约一份额外的低阶稀疏值与索引。若矩阵标识和非零图均未变，[复用子矩阵](https://petsc.org/release/manualpages/Mat/MatCreateSubMatrix/)并更新数值。设置 `-nurbs_q1_full_residual true` 回到整矩阵乘法。两者每次四场预条件分别做五次行块或五次整矩阵乘法，通信和耗时需实测。该修正只作用于预条件。

固定出口耦合参考 [Liu 等关于血流出口和分块求解的研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC7365595/)。在静止截面令 $g_{ai}=\int_\Gamma R_a n_i\,dA$，以流出为正，$Q=g^Tu$。用[面通量积分](../../src/physics/nurbs_port.cpp)获得局部权重，映射到同一端口进程上的本地槽并相加。后向欧拉消去电容压力后得到

$$
P_c=\frac{C P_c^n+\Delta t(Q+P_d/R_d)}{C+\Delta t/R_d},\qquad
P_b=P_c+R_pQ,\qquad Z=R_p+\frac{\Delta t}{C+\Delta t/R_d}.
$$

[端口实现](../../src/physics/nurbs_rcr.cpp)复用 RcrStage，往动量残量加 $g P_b$，往精确方向作用加 $g Z(g^T\delta u)$。相同的积分权重保证压力功为 $P_bQ$。每个端口标签只分配给一个进程，需预先把支持集加入其幽灵行。端口进程可不拥有相应代数行。该实现不组装端口稠密矩阵，初版低阶预条件省略阻抗项，下一节介绍新增的修正。初步工况取 $R_p=0.5,R_d=1.5,C=0.3$，下游压力和初始电容压力均为零。接受一步后将 `next_ports` 的电容压力用于下一步。仅适用固定端面。沿用有向流量，起步阶段的小幅负值未截断。

[代码](https://github.com/saitoasukakawaii/EONSim-new/commit/36d964f6eb86ec8f860bfc0b804b2de3276cd11b)及[四档网格和双进程 RCR 验证记录](../../docs/development/CODEX_SESSION_LOG.md)。观察非单调的入口压力和变号的弓顶位移时，应同时检查完整壁面响应和波传播时间。这里没有获得空间收敛阶。

## 多出口阻抗如何进入预条件

[Esmaily-Moghadam 等](https://doi.org/10.1007/s00466-013-0868-1)研究了隐式耦合边界对血流线性求解的影响。[这里的实现](https://github.com/saitoasukakawaii/EONSim-new/commit/b76585bd5e5a53f53307e6cc886bc7483182306e)将阻抗更新放在两次有理传递外侧。令 $B$ 表示一次张量体积预条件，包含物理约束投影和 Q1 近似求解。若 $D$ 将固定自由度置零，定义 $U_i=Dg_i\sqrt{Z_i}$，逐列构造 $W_i=BU_i$。对 $y=Br$ 施加

$$
y \gets y-W(I+U^TW)^{-1}U^Ty .
$$

即使两个端口支撑不重叠，$U_i^T W_j$ 也可非零。所有端口共用一个带尺度平衡和主元选择的稠密分解。只存按行分布的稀疏端口支撑和每个端口一条体积响应向量。低阶预条件刷新或新时间步使响应失效，首次应用重建。更新阶段附加一次短向量归约。小矩阵求解对于给定的线性 $B$ 是 Woodbury 公式，$B$ 本身仍近似高阶逆。对照开关为 `-nurbs_rcr_pc false`，仅关闭预条件修正。用两个相互影响的端口、非对称体积响应、一个钳制行和两个时间步长检查修正后的代数等式。

## 三向联合细化和三分支试验

[无分支弓](../../tests/nurbs_aorta.hpp)沿三个参数方向插结，实体壁同步细化厚度。入口给定速度按有理基精确延拓。轴向和截面分别取 0、1、2 级时，同级组合为 1575、5200、23772 行。用固定物理位置插值压力及位移。

[三分支模型](../../tests/nurbs_branched.hpp)参考[血管多块扫掠方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC2839408/)。主弓五个流体块，外弯侧通过重复结点分出三个互不重叠的开口，每处九个控制点与一条收缩支管共享速度、压力和网格系数。分支截面为合成四边形，默认支管和开口所在外弯壁面固定，两个刚柔交界边夹紧，其他三侧配可变形壁。在 [346aced2](https://github.com/saitoasukakawaii/EONSim-new/commit/346aced22756f2f3ecfdda3ab55f7f83715833f1) 中，`-nurbs_branch_level 1` 二分所有非空结点区间，主管、实体厚度和三条支管一起细化。支管根部保留主管对应面的齐次控制点。内弯位移以同一物理位置的有理基插值计算。

[脉动回归](https://github.com/saitoasukakawaii/EONSim-new/commit/c716e00d74503ef34f775f46a1a0b5a974c6a73f)中，时间步为 0.25，每周期 16 步，入口峰值系数 $0.015[1-0.5\cos(2\pi t/4)]$，固体杨氏模量为 200。降主动脉和沿血流依次排列的支管采用 $(R_p,R_d,C)$ 为 $(0.5,1.5,0.3)$、$(2,6,0.09)$、$(2.5,7.5,0.08)$、$(3,9,0.07)$ 的四个无量纲端口。起始与远端压力为零。

依据 [Pfaller 等的周期性分析](https://pmc.ncbi.nlm.nih.gov/articles/PMC9831274/)，逐相位核对所有出口流量、端压、电容压力及流体、结构、压力、网格和壁位移五组控制量。各组取相邻周期相对二范数。用该周期流量单独重放各个电容，若一期映射为 $c\mapsto a^N c+b$，则从 $b/(1-a^N)$ 出发求周期解，$a=1/(1+\Delta t/(R_d C))$。压力最大偏差以重放压力峰值归一化。各项均在 0.5% 以内为这一试验的周期判据。

另外计算一周期流入体积减去四个出口流出体积与管腔容积增量的差，除以流入体积。端点控制网线性插值时，面矢量随插值参数呈二次变化，用两点 Gauss 积分求壁面扫过的体积。周期判据并不保证这个差为零。[命令和独立复核](../../docs/development/CODEX_SESSION_LOG.md)。

## 控制点与积分点分开计数

[Hughes、Reali 和 Sangalli](https://doi.org/10.1016/j.cma.2008.12.004)讨论了 NURBS 求积效率与光滑性的关系。这里用提高 Gauss 点数的办法检验体积平衡对求积的敏感性。四点是本算例的对照选择，不是一般有理映射的精确积分规则。

[c4169202](https://github.com/saitoasukakawaii/EONSim-new/commit/c41692028f75215fec7563fd6261585e52f1b21f) 允许 `make_spans(patch, minimum_rule)` 与 `FsiPatch(fluid, solid, minimum_rule)` 指定每轴点数下限。各方向按 $m_d=\max(p_d+1, m_{\min})$ 求值，最高为 4 点。一个二次体单元可从 27 个控制量得到 64 个点值和导数，转置再收回 27 项。先收缩的维度用点数作步幅，尚未收缩的维度仍按控制量分组。Q1 的 Greville 间隔保持不变，近邻查找和冻结数据偏移按实际求积点数计算。固体积分、固定面通量和稳定化中的结点区间长度保持原定义。

第 8 周期同一组三点离散解上，用独立的 B 样条导数和每轴九点求积计算 $\int_T\int_{\Omega(t)} \nabla\cdot u\,dV\,dt$，结果占流入体积的 −0.7164%。在求解时改成四点后，重算得到 +0.0360%。后向欧拉使用步末构形，而容积核对使用端点间扫掠体积，两项存在时间离散差异。更高阶积分减小了这个算例的体积差，分支流量随步长变化仍明显。可设 `-nurbs_phase_trace true` 逐相位输出四个端口的流量、压力和电容压力，以及内弯三向位移。

## 时间细化中的稳定化项

[Jia 与 Esmaily](https://doi.org/10.1038/s41598-023-46316-4)讨论了时间步缩小时，传统稳定化参数随之变化的问题。[78ebd2a6](https://github.com/saitoasukakawaii/EONSim-new/commit/78ebd2a620d08702b038acf547c848612c4a764e) 通过 `FsiParameters::stabilization_dt` 对这个因素单独做对照。记该值为 $h_s$，零值回退到实际时间步。在稳定化的逆时间尺度平方中使用 $4/h_s^2$，同步更新 SUPG、PSPG、grad-div 和低阶近似。一次牛顿求解内保持 $h_s$ 不变。动量加速度、ALE 网格速度、实体步进和 RCR 电容仍使用实际时间步。

命令行选项 `-nurbs_stabilization_dt` 作用于三分支测试。固定尺度可以隔离参数变化引起的分流差异，不能据此选定真实血管模型的最佳尺度。

## 用已接受步估计流动频率

[b217b69e](https://github.com/saitoasukakawaii/EONSim-new/commit/b217b69efe2813321d6927a7fd00ee2726f5aa14) 采用上述文献式 10 的 ALE 范数比。对第 $n$ 步收敛解，在当前流体体积求积点取同一参数位置的速度差商和网格速度，计算

$$
A_n=\int_{\Omega_f^n}\left|\frac{u_n-u_{n-1}}{\Delta t_n}\right|^2\,dV,\qquad
U_n=\int_{\Omega_f^n}|u_n-w_n|^2\,dV,\qquad
\omega_{n+1}=\sqrt{A_n/U_n}.
$$

流固共享迹上 $u_n=w_n$。各块累加不含密度的积分，用一次 MPI 求和归约这两个量，再取比值。采用后向欧拉差商，下一步将 $4/h_s^2$ 取为 $\omega_{n+1}^2$。初始或相对流速为零时使用实际步长，非零稳态流取零频率。牛顿迭代和 Krylov 作用均不重新估计频率。

程序用 `p.lagged_flow.emplace()` 启动。仅在接受时随实体位移和端口电容状态一起更新 `p.lagged_flow = step.next_flow`。拒步重试保留原值。测试开关为 `-nurbs_flow_frequency true`，与正的 `-nurbs_stabilization_dt` 互斥。这个选择移除了稳定化项对当前步长的直接依赖，解仍有时间离散误差。

## 三块可动支管壁

[fa38b7e7](https://github.com/saitoasukakawaii/EONSim-new/commit/fa38b7e712fd641a6c3c637352ea5111bdeb5651) 在 `-nurbs_elastic_branches true` 下循环置换支管参数轴，把正 $y$ 侧映到共形流固界面。厚度 0.075，根部沿主管径向挤出以对合主管壁，末端沿正 $y$ 挤出。四边固定，内部 ALE 由调和延拓确定。其余三侧、开口边缘和出口截面保持固定。粗细网格都使用有理基在面板中心取位移。除原有判据外，逐相位检查每条支管中心的 $y$ 位移和启用时的稳定化频率，计算容积增量时包含全部活动面。

## 后向欧拉切线如何复用插值

[b5044cc1](https://github.com/saitoasukakawaii/EONSim-new/commit/b5044cc1ad7ac6fd4667e811055073763ae49537) 沿用[张量积求和分解](https://doi.org/10.1016/j.cma.2014.12.013)。设 $I$ 为当前结点区间的有理插值。对速度方向 $v$、独立网格位移方向 $d$，先在控制点上构造网格速度方向 $w'$。内部取 $d/\Delta t$，共享迹取 $v$。插值后，惯性项的增量为 $\rho I(v)/\Delta t$，相对速度增量为 $I(v)-I(w')$，网格位移的参数梯度和 Hessian 分别为 $\Delta t\,\nabla_\xi I(w')$ 和 $\Delta t\,\nabla_\xi^2 I(w')$。纯界面方向下两组速度插值相同。固体惯性和位移梯度也可以共用一次速度插值。

[切线实现](../../src/physics/nurbs_fsi.cpp)由此将每个流体区间的正向插值从 13 次减为 7 次，每个固体区间从 6 次减为 3 次。计数不含转置、积分点本构和并行通信。非线性残量仍在控制点先减去历史值，纯值通道使用 [Span::evaluate_values](../../src/fem/nurbs.cpp) 跳过导数。

## Q1 壁块残量校正

[7044992c](https://github.com/saitoasukakawaii/EONSim-new/commit/7044992cb62d10216515532139430697e0461d83) 为[分块预条件](../../src/physics/nurbs_block_pc.cpp)增加 `-nurbs_solid_sweeps`。每次访问固体块，先计算 $z=B_s r_s$，其后按[预条件 Richardson 迭代](https://petsc.org/release/manualpages/KSP/KSPRICHARDSON/)执行 $z\leftarrow z+B_s(r_s-A_{ss}z)$。这里 $A_{ss}$ 是施加齐次约束后的低阶实体子块，包含共享速度。残量 $r_s$ 已扣除其他场及本次访问前的解贡献。默认一次，最多四次。每次额外校正需要一个固体子块乘法和一次子预条件作用，计入 `solid_corrections`，包括四个阻抗响应的构造。单位松弛系数不保证改善所有问题。

## 分开核对厚度与轴向

[4dbab72c](https://github.com/saitoasukakawaii/EONSim-new/commit/4dbab72cb8ea5a8a3828268f960c40e9c606f6f4) 在原联合细化选项之外增加三个独立等级，[a7245da1](https://github.com/saitoasukakawaii/EONSim-new/commit/a7245da1d0937b1d37929de8edaf4646225e1afa) 进一步增加开口横向等级。省略或取 −1 时继承 `-nurbs_branch_level`。等级 $l$ 将原区间分为 $2^l$ 段。支管轴向插结同时更新相应面板，开口处保持共形。

| 测试参数 | 方向 | 等级 |
|---|---|---|
| `-nurbs_trunk_wall_level` | 主管实体壁厚 | 0–3 |
| `-nurbs_panel_level` | 弹性支管面板厚度 | 0–3 |
| `-nurbs_branch_axial_level` | 支管从开口到终端的流向 | 0–2 |
| `-nurbs_mouth_level` | 沿主动脉弓轴线的开口宽度方向 | 0–2 |

开口横向插结同时细分支管横截面和流固面板，并将相同的结点传给主管全部体块上对应的三个弓段。其余六段按主管等级处理。该对照会同时改变局部流体和实体空间。

[独立面板检查](../../tests/verify_nurbs_branched.cpp)用于隔离结构因素。在零位移、固定泊松比、时间步为 1 时，初始弹性切线正比于杨氏模量。对同一方向相减，$[J(2E)-J(E)]v=K_s(E)v$。惯性、流体和网格项相消。将作用限制到固定周边以外的固体行，在初始内表面施加单位法向压力，用共轭梯度法求解。静力柔度取面板中心的正 $y$ 位移。逐项比较独立组装参考的结果见[会话日志](../../docs/development/CODEX_SESSION_LOG.md)。

[Leonetti 等](https://doi.org/10.1016/j.cma.2017.11.025)分别讨论薄壁的厚度锁定及插值锁定。这里保持三维 Neo-Hookean 本构，未使用该文的壳体修正。固定入口、周期、端口和求积，逐个改变细化方向并比较同位置的中心位移。仅凭两级解之间的差异不能判定锁定类型或空间收敛阶。

## 调用路径与验证

预条件源码 [6f02f735](https://github.com/saitoasukakawaii/EONSim-new/commit/6f02f735dce065d3214186f54e409fd2532eb5ad)，基础版本 [474a9634](https://github.com/saitoasukakawaii/EONSim-new/commit/474a963494c97d10d2b8ebf22d51b6134a17de2d)。先用 `FsiPatch` 构造几何，通过 `rest()` 创建历史。求值使用 `residual()`，牛顿点调用 `linearize()`。后者同时计算残量、冻结点数据及对角场缩放。矩阵向量积调用 `apply(direction)`。全局接受后才用 `advance()` 构建新历史。

使用 `FsiSolver` 时，每对体块只在一个进程上积分。调用者给出各块控制变量到本地拥有行及幽灵行的映射，并对跨块相容性负责。外载按拥有行传一次。向量和矩阵由原有 `NonlinearSystem` 汇总。Krylov 算子是精确方向作用，默认预条件矩阵只存对角近似。构造时指定第四个参数 `FsiPreconditioner::greville` 启用投影，或用 `FsiPreconditioner::low_order` 比较未投影的 Q1。右预条件 FGMRES 可搭配单进程 LU 或分块 Jacobi 加局部 ILU。完整示例在 [verify_nurbs_fsi_solver.cpp](../../tests/verify_nurbs_fsi_solver.cpp)。

- [张量核](../../src/fem/nurbs.cpp)与[几何检查](../../src/fem/nurbs_orientation.cpp)分别对应直接递归基准和隐藏翻转测试。
- [物理核](../../src/physics/nurbs_fsi.cpp)与[方向导数测试](../../tests/verify_nurbs_fsi.cpp)覆盖五类独立扰动。四种本构的最大相对二范数误差为 $5.43\times10^{-10}$。六步剪切流以独立的 Bernstein 质量和刚度积分计算参考响应，再检查三维残量的层合力与位移历史。
- [求解适配](../../src/physics/nurbs_fsi_solver.cpp)注册 126 自由度制造解，单、双进程核对共享面反力。执行命令及证据边界见[会话日志](../../docs/development/CODEX_SESSION_LOG.md)。无大规模性能结论。

复核时可把速度扰动限制在界面，单独比较流体内部动量和 ALE 行的方向导数。进一步阅读见[单体 FSI 契约](../../docs/architecture/L2_MONOLITHIC_FSI.md)的界面消元章节和[点响应](../../src/physics/fsi/mapped_law.hpp)中的 `point_response`。

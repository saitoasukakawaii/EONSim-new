# VEMhub 的八组 MATLAB 示例与 EONSim 离散选择

2026-12-22 读取 [VEMhub 代码目录](https://www.vemhub.com/code)所列全部八组示例。下表固定了七个 GitHub 仓库的提交，热弹性 ZIP 以文中的 SHA-256 值标识。后文行号均以这些快照为准。EONSim 的对照对象是以 `9e0fa40d627bc93b255d7c9e2b54ed1ed0dcbcae` 为基线新增的[一阶多边形单元](../../src/fem/vem.cpp)。

| 网站说明 | 源码快照 | 脚本默认数据 | 顶点数 / 单元数 |
|---|---|---|---|
| [泊松](https://www.vemhub.com/266.html) | [VEM_Poisson · 99526cc4](https://github.com/Qinxiaoye/VEM_Poisson/tree/99526cc44d24b2dc58ec820b0cb2d4060d0aea39) | `meshdata32.mat` | 66 / 32 |
| [线弹性](https://www.vemhub.com/272.html) | [VEM_mechanics2D · 93b404ab](https://github.com/Qinxiaoye/VEM_mechanics2D/tree/93b404ab4f4130743ce1f9ce956b9a6eac96c0ad) | `cook.mat` | 121 / 60 |
| [时空动力学](https://www.vemhub.com/788.html) | [VEM-spcae-time-dynamic · 72c54469](https://github.com/Qinxiaoye/VEM-spcae-time-dynamic/tree/72c5446965b085002b201c5e450b4f8f915eb358) | `poly.mat` | 200 / 100，空间网格 |
| [Newmark 动力学](https://www.vemhub.com/965.html) | [VEMdynamic_Newmark · 726722b6](https://github.com/Qinxiaoye/VEMdynamic_Newmark/tree/726722b650a82fa30a2e7b1abc05cffe3a5c9d27) | `mesh.mat` | 505 / 256 |
| [压电](https://www.vemhub.com/1058.html) | [VEMpiezo · 27a6de8e](https://github.com/Qinxiaoye/VEMpiezo/tree/27a6de8e118417a2564b82e4e400d254524f5449) | `matlab.mat` | 121 / 60 |
| [拓扑优化](https://www.vemhub.com/1069.html) | [TOPvem · f63127b0](https://github.com/Qinxiaoye/TOPvem/tree/f63127b0465eeddf8b66312fa3c148ca9995c381) | `mesh2.mat`、`mesh_circular.mat` | 3979 / 2000、9913 / 5000 |
| [热弹性](https://www.vemhub.com/1098.html) | [VEM-thermoelastic.zip](https://www.vemhub.com/wp-content/uploads/2025/07/VEM-thermoelastic.zip) | `mesh1.mat` | 486 / 218 |
| [超弹性](https://www.vemhub.com/1436.html) | [VEM-Hyperelasticity-2D · e9e06b17](https://github.com/Qinxiaoye/VEM-Hyperelasticity-2D/tree/e9e06b17ee2f4bd81d44950fdbbcca8a0d0bf3f3) | `mesh.mat` | 401 / 200 |

核对了各组的主要 MATLAB 实现、相关 README、三份理论 PDF 和 MAT 中的 `node`、`elem` 数据，未执行第三方程序。泊松和线弹性 README 署名 Bingbing Xu、Peter Wriggers，入口还提及 [mVEM](https://github.com/Terenceyuyue/mVEM)。

## 1. 泊松方程和弹性共用的投影

设多边形有 $n$ 个有序顶点 $x_i$，正面积为 $A$，有向面积为 $A_s$，顶点算术平均位置为 $\bar x$。一阶协调 VEM 在每条直边上使用线性迹。对虚拟基函数用散度定理，只有与顶点相邻的两条边贡献通量。将两个半边法向积分合并得到投影梯度和节点投影

$$
g_j=\frac{1}{2A_s}\begin{bmatrix}y_{j+1}-y_{j-1}\\ x_{j-1}-x_{j+1}\end{bmatrix},
\qquad P_{ij}=\frac1n+(x_i-\bar x)\cdot g_j,\qquad R=I-P .
$$

这里 $x_i$ 在点积中指位置向量，分量公式里的 $x,y$ 指横、纵坐标。循环编号下，反转顶点顺序会同时反转分子和有向面积的符号。对任意仿射场的顶点采样 $d$，应有 $Pd=d$、$Rd=0$，且 $P^2=P$。三角形的仿射采样张成全部节点值，此时 $R=0$。多边形上 $P$ 通常不对称，因此稳定项必须按所选能量计算，不能把 $R^TR$ 直接化为 $R$。

### 泊松

[理论说明第 7–8 页，式 (58)–(65)](https://github.com/Qinxiaoye/VEM_Poisson/blob/99526cc44d24b2dc58ec820b0cb2d4060d0aea39/Basic%20theory.pdf)和 [elemK.m 第 14–32 行](https://github.com/Qinxiaoye/VEM_Poisson/blob/99526cc44d24b2dc58ec820b0cb2d4060d0aea39/elemK.m#L14-L32)采用缩放一次多项式的顶点评价矩阵 $D$、边界梯度矩阵 $B$ 与 $G=BD$。能量看不到常数，所以用顶点平均替换 $B$ 的首行得到 $\widetilde B$。由 $(\widetilde B D)P_*=\widetilde B$ 求系数，再取 $P=DP_*$。一致项用原 $G$，约束行只用于求投影。消去多项式基与缩放因子后，常数扩散率 $k>0$ 时

$$
K_{ij}=k\left(A g_i\cdot g_j+(R^TR)_{ij}\right).
$$

原例取单位扩散率。EONSim 的 `vem_poisson` 同时用 $k$ 缩放两项。`globalK.m:9–43` 先算几何与稀疏三元组容量，然后逐单元装配。`main.m:10–31` 读单位方形网格，源项为零，左右侧给定 0 和 1，其余边自然零通量。消元须保留 $-K_{fc}u_c$。理论材料另含 IKM 标志算例，当前脚本默认加载方形。

### 平面线弹性

[理论说明第 2–5 页，式 (17)–(42)](https://github.com/Qinxiaoye/VEM_mechanics2D/blob/93b404ab4f4130743ce1f9ce956b9a6eac96c0ad/Basic%20theory.pdf)、`myM_matrix.m:10–15` 和 [elemK.m 第 19–77 行](https://github.com/Qinxiaoye/VEM_mechanics2D/blob/93b404ab4f4130743ce1f9ce956b9a6eac96c0ad/elemK.m#L19-L77)给出六维向量仿射基。三种刚体运动的能量为零。脚本用位移在边界的切向环量固定平均旋转，用两分量的顶点和固定平均平移。其余三式确定常对称梯度。对常系数正定本构，环量经 Stokes 公式确定反对称梯度，因此该投影也能由逐分量平均梯度构造。

令 $B_i=\begin{bmatrix}g_{ix}&0\\0&g_{iy}\\g_{iy}&g_{ix}\end{bmatrix}$，应变顺序为 $(\varepsilon_{xx},\varepsilon_{yy},2\varepsilon_{xy})$。对单位厚度、按顶点交错的位移分量，一致块和稳定块分别为

$$
(K_c)_{ij}=A B_i^T C B_j,\qquad
(K_s)_{ij}=\alpha (R^T R)_{ij} I_2 .
$$

- 原脚本启用平面应力，取 $\alpha=\mathrm{tr}(K_c)/n$，按全部横向、全部纵向的顺序存储。`getForce.m:12–45` 按边积分，`main.m:11–48` 在 Cook 网格左端固支，右端给正 $y$ 向线载荷 100，$E=200000$、$\nu=0.3$。边长约 16，合力约 1600。该参数是沿边的载荷密度。
- EONSim 的 `vem_elasticity` 按顶点交错存放两分量，允许平面应力或平面应变，取 $\alpha=2\mu=E/(1+\nu)$。它在仿射场上不增加能量，且不把接近不可压时的体积模量引入稳定项。该选择不能消除位移法的体积锁定。两种系数会使一般非仿射解出现差异。
- `calculateStress.m:13–44` 先算分片常应力，再对相邻单元作节点算术平均，最后计算平面应力 von Mises 值。核对 `vem_stress` 时应先对比单元常应力，避免把平滑显示量当成单元原值。原脚本 `boundaryCondition.m:7–12` 只替换受限行，用对称求解器时应同时处理受限列和右端提升。

### 独立数据复核

仅用上表前两个固定快照的 MAT 数据，在单进程 NumPy 2.3.5、SciPy 1.17.0 下用上述公式另行稠密求解。复核步骤为以 `scipy.io.loadmat` 只读 `node`、`elem`，每个单元的 MATLAB 编号减一，按原环序装配，使用 `numpy.linalg.solve` 求自由块。泊松边界判据为 $x<0.001$ 与 $x>0.999$。Cook 左端判据为 $x<0.001$，对两端点都满足 $x>47.999$ 的边按长度各给一半外力。以下是独立数值参考，未运行 MATLAB，不计作 C++ 测试结果。

| 算例 | 测量 | 独立计算值 |
|---|---|---|
| 单位方形 | $\max_i\lvert u_i-x_i\rvert$ | $4.73\times10^{-10}$，边界坐标有微小扰动 |
| Cook，$2\mu$ | 距 $(48,60)$ 最近顶点的纵向位移，原编号 76 | 0.180466641275 |
| Cook，$\mathrm{tr}(K_c)/n$ | 同一顶点纵向位移 | 0.180650650775 |
| Cook，两种尺度 | 左端总纵向反力 | 约 −1600，与施加的总载荷平衡 |

## 2. 可扩展方向及各自的验证条件

以下区分了已接入的单向稳态热弹性与仍待开发的模型。

### 时空与逐步动力学

**时空法。** [论文 DOI](https://doi.org/10.1016/j.cma.2024.117683)见 `VEM-spcae-time-dynamic/readme.md`。`globalK.m:26–53` 缓存每个空间多边形的投影，连接相邻两层时刻，自由度按两分量动量和两分量位移组织。`elemK.m:18–91` 对空间投影乘积作三角积分，用两点高斯积分计算时间基和导数乘积，动量块带 $-1/\rho$，时间修正含 $\theta\Delta t$。空间弹性稳定化系数为 $0.15\,\mathrm{tr}(K_c)$。`main.m:2–55` 将 $5\times1$ 区域沿时间 $0:0.1:10$ 延拓，密度 10，$\theta=0.01$，约束左边和初始时间层，右端施加 −100 的纵向载荷。比较第 188 点位移历史时，速度应由动量除以密度得到。迁移前应明确整段时空系统的未知量规模和时间分块方式。

**Newmark 法。** `VEMdynamic_Newmark/elemK.m:70–93` 延用静力刚度，另取分量投影，把单项式乘积矩阵 $H$ 拉回节点空间。每个分量的质量矩阵为 $\rho(P_*^THP_*+A R^TR)$。`integralTriH.m:15–24` 使用形心扇形剖分与绝对面积，对凹单元应先证实分区无重叠或采用有向积分。`NewMark.m:11–33,53–66` 先求初始加速度，再使用有效刚度 $K+M/(\beta\Delta t^2)+\gamma C_d/(\beta\Delta t)$。`main.m:16–68` 取 $\beta=0.25250625$、$\gamma=0.505$、步长 $10^{-5}$、终时 $10^{-3}$，顶边固支，底边给纵向阶跃载荷 −100，输出第 5 点纵向位移。迁移时先检验刚体平动总质量、无阻尼自由振动和步长收敛性。全过程可复用固定几何投影，只有时间步接受后才提交状态。

### 压电与拓扑优化

**压电。** `VEMpiezo/elemKVEM.m:4–41` 将三分量工程应变和两分量电势梯度组成五维本构向量，材料块包括弹性、压电耦合及介电项。力学与电势块各用自身一致项的迹除以顶点数，耦合稳定项另用 $0.1\max(e)/n$。示例的介电块取负，不能直接假设整体正定。`main.m:5–46` 左端约束位移和电势，右端纵向牵引 100，显示电势。README 提到接触论文，实际入口未求解接触。建议先检验去耦极限、接地规范和两个交叉块的转置关系。

**拓扑优化。** `TOPvem/elemKVEM.m:17–31` 采用平面应力，稳定化系数为 $\mathrm{tr}(K_c)/(2n)$，随后置换为交错位移顺序。`main_exam1.m:5–71,106–117` 和 `main_exam2.m:5–76,111–122` 以三次密度惩罚、柔度灵敏度过滤和最优性准则更新设计。例一为矩形、左上角向下集中力、目标分数 0.5。例二为圆环、内缘固定、六个切向力、目标分数 0.7。源码以单元数归一化密度和，非等面积网格若要求实际材料占比，应同时按面积加权约束及其导数。`filterE.m:4–25` 将全部单元两两比较，扩大规模时可用空间邻域索引，先做灵敏度差分与面积守恒检查。

### 稳态热弹性

[热弹性示例](https://www.vemhub.com/1098.html)的 ZIP 归档 SHA-256 为 `b8e5b89a555927df73f2b06f18702402f820480a701b08a8f0d0d3660f572018`。以下路径相对于归档内的 `VEM thermoelastic/`。`main.m:3–31,41–74` 以四分之一圆环为例，先解稳态导热，再以温度产生的热应变求解平面应力。位移不反馈到温度方程。系数为 $h=20$、$\alpha_T=7.4\times10^{-6}$、$E=460000$、$\nu=0.3$。这里 $h$ 乘在域内温度梯度项上。两条对称轴分别约束法向位移，机械外载在默认入口中注释掉了。

**温度边界要沿调用链核实。** `main.m:13–22` 的表中外圈温度为 0、内圈为 500，但第 44 行只传了节点编号。`boundaryConditionT.m:7–16` 对第一组即外圈 $r>59.9$ 写入 500，对第二组即内圈 $r<20.01$ 写入 0。默认网格有 49 个外圈节点和 17 个内圈节点。按此实际赋值，理想半径 20 和 60 的圆环、两条径向边绝热时，解析温度为 $T(r)=500\ln(r/20)/\ln 3$。网格以直边近似圆弧，核对时应保留几何误差。另有 `mesh2.mat` 和 `mesh3.mat`，分别含 781 点、358 单元和 1745 点、822 单元。

`elemKVEMT.m:5–17` 与 `elemKVEMU.m:4–26` 共用 `calculatePi.m` 的标量投影。两者均以各自一致刚度迹的一半缩放稳定项。`calculateP0.m:24–34` 取单元顶点温度算术平均 $\bar T_E$，以零温度为参考，令 $\varepsilon_T=\alpha_T\bar T_E(1,1,0)^T$。热载荷为 $f_T=A B^T C\varepsilon_T$，其中 $B$ 是本单元所有 $B_i$ 的水平拼接。`calculateStress.m:32–55` 用 $\sigma=C(Bu-\varepsilon_T)$ 恢复应力，再经节点平均和 `convertStressToPolar.m:17–30` 得到径向与环向应力。EONSim 从输入读取边界值和参考温度，温度和位移稳定系数分别选 k 和 2μ。[自由膨胀](../../cases/vem/thermal.yaml)和全约束热应力测试分别检查热载荷与应力恢复。

### 有限变形

`VEM-Hyperelasticity-2D/theory.pdf` 第 1–2 页、`globalMes.m:12–37`、`neo_hooke.m:5–16` 和 [elemK_GN.m 第 22–68 行](https://github.com/Qinxiaoye/VEM-Hyperelasticity-2D/blob/e9e06b17ee2f4bd81d44950fdbbcca8a0d0bf3f3/elemK_GN.m#L22-L68)给出平面应变的总拉格朗日离散。投影梯度构造 $F=I+\nabla_X u$，嵌入三维并固定 $F_{33}=1$，要求 $J=\det F>0$。可压缩 neo-Hookean 能量含 $-\mu\ln J + \lambda(\ln J)^2/2$，切线同时包括材料与几何贡献。用未变形一致刚度选定 $\alpha=\|\mathrm{diag}(K_c^0)\|_2/(2n)$ 后保持不变，稳定力为 $K_s u$，导数即 $K_s$。

`main.m:15–51,57–103` 使用 $\mu=40$、$\lambda=100$，左端固定，右端法向参数 −20，按参考构形加载，逆时针时负值表示向外。共 10 个载荷增量，每步最多 100 次 Newton 迭代，位移更新判据为 $10^{-5}$。后续接入需要有限转动客观性、内力方向差分、残量收敛和无效 $J$ 下回退检查。此脚本未给出随动载荷的几何切线。

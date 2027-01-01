---
title: "三维无散度虚元与血管壁的变步长 BDF2"
description: "从相邻两段扫掠通量构造 ALE 输运，检查非均匀步长下的管壁运动学、机械功率与压力预条件。"
contentStatus: draft
algorithm: "P2/P1 VEM, variable-step BDF2, ALE, NURBS FSI, Schur"
sourceReferences: ["arXiv:2201.00527", "10.1016/S0045-7825(98)00207-2", "arXiv:2404.17661", "arXiv:1905.01579"]
eonsimCommit: "129ad7a2d74183adc50d797ad48c1d44be2cb8ad"
---

# 三维无散度虚元与血管壁的变步长 BDF2

[已有瞬态离散](vem-flow3d-transient-schur.md)把速度迹、NURBS 实体壁控制速度和单元压力均值放在同一个 Newton 系统。将流体从后向 Euler 改成 BDF2 时，若管壁仍按一步速度推进，流固界面位移的导数就与速度迹不一致。若只用最新一段扫掠通量，连常值流的几何收支也可能失配。这里从同一个离散导数构造各项。

## 时间导数和整体切线

记当前、前一、前二时刻为 $1,0,m$。相邻步长 $h=t_1-t_0$、$k=t_0-t_m$ 以秒计，$r=h/k$。设

$$
\beta=\frac{r}{1+r},\qquad \alpha=1+\beta,\qquad
q=\frac h\alpha,\qquad b=\frac{r^2}{1+2r}.
$$

同一个导数有两种写法

$$
D_t a=\alpha\frac{a_1-a_0}{h}-\beta\frac{a_0-a_m}{k}
     =\frac{a_1-a_0-b(a_0-a_m)}q .
$$

等步长时 $q=2h/3$、$b=1/3$。首步只用前一次状态，$q=h$、$b=0$。步长由用户指定。相邻增长不超过两倍是本实现的输入限制，不能由常微分方程稳定性结论推出本耦合问题的稳定性。

实体壁位移 $d$、速度 $v$ 满足

$$
d_1=d_0+b(d_0-d_m)+q v_1,\qquad
M_s D_t v+f_\mathrm{int}(d_1)=f_\mathrm{fluid}+f_\mathrm{ext}.
$$

因此 $\delta d_1=q\,\delta v_1$，固体速度块的作用为 $M_s/q+qK_s$，几何方向导数同样乘 $q$。两个夹持端面不动，开口内给定速度，内表面离散迹和反力用同一传递矩阵及其转置。流体双步惯性项用 $\rho M_1D_t u$，后向 Euler 仍用 $\rho M_0(u_1-u_0)/h$。双步的几何导数包含当前质量对网格位置的依赖。

## 扫掠通量与一次场再现

每个时间区间内按直线路径连接对应的扇形剖分顶点。令 $F_{01}$ 和 $F_{m0}$ 为两个区间的单位时间有向扫掠通量质量矩阵。面上两个二次迹与一次法向速度相乘需要五次积分矩。形成

$$
F=\alpha F_{01}-\beta F_{m0},\qquad H=D_t M-F.
$$

即使当前区间停网，历史扫掠仍可非零。每个单元同时检查单段体积差和双步体积导数。网格算子 $A$ 要满足 $A+A^T=H$，且常值试函数作用为零。仅满足功率恒等式仍可能扰动剪切流。

令 $S_0,L,Q$ 表示以当前单元中心为原点的二次投影中常数、一次、二次部分的自由度采样，$S=L+Q$，$N=I-S_0-S$。令 $C$ 为用 $-D_t x$ 输运的投影对流算子，$R=H-C-C^T$。采用

$$
A=S_0^T H S+ S^T C S
  +\tfrac12(L^T R S + S^T R Q)
  +\tfrac12(I+S_0+S)^T H N .
$$

$R$ 对称，因此上式中间两项与其转置之和为 $S^T H S$。在一次与二次交叉项中，把 $R$ 的贡献分配给二次试函数。轴向拉伸时，一次试函数与二次检验函数之间不再混入额外的对称修正。这样做保留了原有功率恒等式，代价是多计算一次 $H$、$C$ 和 $C^T$ 的一次场作用。一般非仿射变形的高阶再现仍须验证。

## 时间功率余项

令 $E$ 为流体动能、实体动能与应变能之和。在双步阶段，记 $\Delta_i=u_1-u_i$，$i=0,m$。流体时间余项直接由速度差计算

$$
P_i=u_1^T(M_1-M_i)\Delta_i+\tfrac12\Delta_i^T M_i\Delta_i,\qquad
R_f=\frac{\rho}{q}\big[(1+b)P_0-bP_m\big].
$$

固体对应项为

$$
R_s=\frac{(1+b)\|v_1-v_0\|_{M_s}^2-b\|v_1-v_m\|_{M_s}^2}{2q}
   +v_1^T f_\mathrm{int}-D_t E_\mathrm{strain}.
$$

两项量纲均为功率，符号不限。把 $D_t E+R_f+R_s$、黏性功率、含网格输运的对流功率和压力功相加，扣除 $\rho u_1^T(D_t M)u_1/2$ 及外部输入功率，得到 `energy_residual`。另用独立的扫掠边界功替代质量变化与网格功率之差进行交叉验证。小残差只说明代数收支闭合。

## 实现与预条件

[源码版本](https://github.com/saitoasukakawaii/EONSim-new/tree/129ad7a2d74183adc50d797ad48c1d44be2cb8ad)的主要入口如下。

- `include/eonsim/vem_flow3d_time.hpp` 的 `flow_time` 生成时间系数。`src/physics/vem_flow3d_transient2.cpp` 的 `prepare` 集体校验各进程的时间表。`solve_quadratic_transient` 只在残量与散度均收敛后轮换历史。线搜索和几何差分仅读取已接受的历史。
- `src/fem/vem_flow3d_ale2.cpp` 的 `mesh_transport2_bdf` 与 `MeshTransport2::apply` 使用两段扫掠。每个进程只为归属单元增加一层旧几何、二次投影与速度，单元拓扑及迹编号固定。结构状态在各进程复制，结构力只累加一次。
- `src/algebra/vem_flow3d_petsc.cpp` 中外层采用右预条件 FGMRES 和完整 Jacobian 的 MatShell。另行装配分块预条件矩阵。速度与壁速度共用 $A_{00}$ 上的 GAMG。压力块使用 $S_p=A_{11}-A_{10}\operatorname{diag}(A_{00})^{-1}A_{01}$。
- 默认以 Jacobi 近似 $S_p^{-1}$。可用 `--petsc-schur-gmres` 让 PCKSP 在显式 $S_p$ 上执行左 Jacobi 预条件 GMRES，预条件残量相对容差 0.01，上限 12 次。独立检查完整算子的未缩放残量。应同时记录内层和外层迭代，不能由外迭代推算加速比。

## 验证与限制

按[算例说明](../../cases/vem_flow3d/README.md)构建后运行

```sh
ctest --test-dir build/release -V -R '^vem_flow3d_(ale2|bdf2_mpi2|vessel2_mpi2|petsc_mpi2|cli)$'
```

下列结果来自 GCC 14.2、Open MPI 5.0.7、双进程原生求解。完整 CTest 可在 `build/release/Testing/Temporary/LastTest.log` 查看详细输出。

### 平移网格上的三维制造解

固定 8 个畸变单元，$X=x-0.4t$，$a=1+t^3$，取 $u=a(y^2,z^2,X^2)$、$p=a(X-0.5-2(y-0.5)+0.3(z-0.5))$。按方程给出体力和全边界速度。相邻时间步按 3 比 5 交替，总时长 0.24。`tests/verify_vem_flow3d_bdf2.cpp` 的 `refine` 比较末步速度迹分量与迹点处恢复压力的最大绝对误差。

| 步数 | 速度误差 | 时间阶 | 压力误差 | 时间阶 |
|---:|---:|---:|---:|---:|
| 4 | 6.81089e-5 | — | 3.17128e-3 | — |
| 8 | 1.62662e-5 | 2.066 | 7.91748e-4 | 2.002 |
| 16 | 3.94869e-6 | 2.042 | 1.97669e-4 | 2.002 |

另测 $z(t)=z(0)(1+0.3t+0.7t^2)$ 的拉伸。对带内点扰动的自由流，速度和压力最大误差为 4.39e-15。对固定畸变参考网格的横向剪切流，交叉项修正前后最大误差从 3.32e-6 降至 9.20e-12。`tests/verify_vem_flow3d_ale2.cpp` 的 `axial_stretch` 还把九个一次向量场逐行对照解析网格载荷。

### 整体耦合随时间加密

`refine_vessel` 在两个多面体和 48 个管壁自由度上保持空间离散不变。将直管端面的线性时间因子换成 $t^3/T^2$，$T=0.16$。从静止启动。非线性与线性容差分别为 1e-10 和 1e-12。逐次比较末态，表中列出管壁控制量和流体局部投影系数的最大绝对差。各级比较使用各自当前构形上的局部多项式基。

| 步数对 | 壁位移 | 壁速度 | 流速系数 | 压力系数 |
|---|---:|---:|---:|---:|
| 4 与 8 | 1.05953e-4 | 1.66921e-3 | 1.43203e-3 | 5.15425e-2 |
| 8 与 16 | 3.27980e-5 | 5.42643e-4 | 4.53538e-4 | 1.29814e-2 |
| 16 与 32 | 9.58515e-6 | 1.50957e-4 | 1.22078e-4 | 3.26778e-3 |
| 末两行差值比的以 2 为底对数 | 1.775 | 1.846 | 1.893 | 1.990 |

这里只得到时间自收敛证据。尤其壁位移仍低于二阶。没有解析流固解，也未检验空间收敛。另用 `verify_vem_flow3d_vessel2` 在 16 单元直管上取线性入口、步长 0.04、0.032、0.048 和线性容差 1e-11。离散散度 L² 最大值为 8.10e-12，独立复算的结构力残差最大值为 1.17e-12，机械功率收支残差最大值为 1.51e-13 W。该算例采用分片平面流体界面和可压缩 Neo-Hookean 管壁，尚不能推出患者几何、强变形或多节点性能结论。

## 文献及适用边界

- [Li 和 Liao，第 2 页式 (1.4)](https://arxiv.org/pdf/2201.00527#page=2)给出变步长双步公式。[Koobus 和 Farhat，1999，第 103 页摘要](https://doi.org/10.1016/S0045-7825(98)00207-2)讨论二阶隐式 ALE 的几何守恒条件。
- [Wells，摘要](https://arxiv.org/abs/2404.17661)研究二维对流扩散的高阶 ALE 虚元。[Beirão da Veiga、Dassi 和 Vacca，第 5.3 节](https://arxiv.org/pdf/1905.01579#page=19)给出三维散度矩约化。本文的三维双步扫掠及交叉项划分是针对本项目离散空间的构造。
- [Bazilevs 等，第 2.4 节式 (21)](https://www.oden.utexas.edu/media/reports/2006/0605.pdf#page=8)给出等几何血管流固耦合弱式。这里仅壁体使用 NURBS，网格运动由控制位移延拓。
- PETSc [PCFieldSplitSetSchurPre 的 selfp 条目](https://petsc.org/release/manualpages/PC/PCFieldSplitSetSchurPre/)与 [PCKSP 的 Options Database Key 和 Note](https://petsc.org/release/manualpages/PC/PCKSP/)说明显式 Schur 近似、内层算子的选择及灵活外迭代的必要性。

---
title: "三维流体虚元的二阶离散、无矩阵求解和弹性管壁"
description: "说明二阶速度与一次压力的局部消元、Newton 方向导数和 NURBS 实体壁的功率传递。"
contentStatus: draft
knowledgeType: theory
audience:
  - graduate-students
  - scientific-software-developers
tags:
  - numerical-methods
sourceCommit: "e77922e5ee67360fcab742e61bd51f2682ff2d78"
lastVerifiedCommit: "e77922e5ee67360fcab742e61bd51f2682ff2d78"
---

# 三维流体虚元的二阶离散、无矩阵求解和弹性管壁

[本次实现](https://github.com/saitoasukakawaii/EONSim-new/tree/e77922e5ee67360fcab742e61bd51f2682ff2d78)有两条可运行路径。固定域稳态流动用二阶虚元，瞬态流固耦合沿用低阶速度与单元常压力。两者共用 MPI 分布式 GMRES 的算子接口。下文区分离散空间、投影场和实际被检验的守恒量。

## 四个散度矩为什么只需要一个全局压力未知量

在多面体 $K$ 上把面心与各边连接，在每个三角片上取连续二次速度迹。三角片顶点和边中点共享三分量速度。体内采用局部 Stokes 提升的思路，散度属于一次多项式空间。二次向量多项式的拉普拉斯是常向量，可以由一次势函数的梯度平衡。

令 $X=(x-x_K)/h_K$，其中 $x_K$ 为体心，$h_K$ 为直径。常散度矩由表面通量给出。另取三个内部自由度

$$
d_i(v)=\frac{h_K}{|K|}\int_K X_i\,\nabla\cdot v,\qquad i=1,2,3.
$$

用分部积分可从边界迹和 $d_i$ 计算每个速度分量的体积均值，再计算任意 $q\in P_2(K)$ 的梯度内积。

$$
\bar v_i=\frac{h_K}{|K|}\int_{\partial K}X_i\,v\cdot n-d_i(v),
\qquad
(\nabla v_i,\nabla q)_K=\int_{\partial K}v_i\partial_n q-|K|\bar v_i\Delta q .
$$

以体积均值固定常数即可构造二次 $H^1$ 投影。压力基为 $1,X_1,X_2,X_3$，后面三条连续性方程精确给出 $d_i(u)=0$。以 $-B^Tp$ 表示动量方程中的压力项，内部动量行可在求解后直接恢复线性压力系数

$$
p_i=\frac{h_K}{|K|}\left[\mu A_K u+\rho C_K(u,u)-f_K\right]_{d_i}.
$$

全局方程只保留边界迹和每格常压力，固定一个压力基准，输出前归零体积均值。代码复核全部消元行、所有单元的通量和自由动量行。虚速度的散度由四个矩决定，二次投影场在单元内部的点值散度不享有相同保证。

## 二阶算子怎样作用于向量

令 $P$ 为投影系数映射，$D$ 为多项式自由度采样矩阵，$G$ 为全梯度 Gram 矩阵。对 $r=u-DPu$，单元黏性算子按下式作用。

$$
A_K u=h_K r + P^T\left(GPu-h_K D^T r\right).
$$

这保留了多项式一致性，并稳定投影核。固定域 Navier–Stokes 采用直接对流形式。以 $\Pi$ 表示上述 $H^1$ 投影，有

$$
v^T C_K(a,b)=\int_K ((\Pi a\cdot\nabla)\Pi b)\cdot\Pi v,\qquad
C_K'(u)[z]=C_K(z,u)+C_K(u,z).
$$

三个因子的多项式次数依次为 2、1、2。由单元核点和表面三角片形成积分子四面体，Duffy 变换后各轴用 4、4、3 个高斯点。缓存 $10\times4\times10$ 个几何矩，Krylov 迭代只做投影、张量收缩和转置作用。体力也与投影试函数配对。以上公式是本实现选用的近似。直接对流未强制动能零功，也没有继承低阶 BDM1 重构的压力鲁棒性。

单元归属进程取得当前向量所需的本地及远程分量，返回带全局方程号的贡献。行归属进程求和。对角缩放不直接除以鞍点系统中的零压力对角。GMRES 重启及退出时用原始量纲的残量验收。每个 Newton 方向都包含速度和压力，回溯时检查动量与连续性。

## 有厚度的管壁怎样与流体联立

固体参考几何为四段有理二次圆弧闭合的圆环，轴向二次、厚度方向一次。固定两端，周向 8 个控制点、轴向中间一排、厚度两层，每个控制点三分量，共 48 个自由度。实体采用可压缩 Neo-Hookean 应变能。令 $F=I+\nabla_X d$，$J=\det F$，$\lambda_s,\mu_s$ 为 Lamé 参数。

$$
W=\frac{\mu_s}{2}(F:F-3)-\mu_s\log J+\frac{\lambda_s}{2}(\log J)^2,\qquad
P_s=\mu_s F+(\lambda_s\log J-\mu_s)F^{-T}.
$$

内力对方向 $H=\nabla_X\delta d$ 的一致切线由下式给出。

$$
DP_s[H]=\mu_s H+\lambda_s(F^{-T}:H)F^{-T}
+(\mu_s-\lambda_s\log J)F^{-T}H^T F^{-T}.
$$

结构质量和切线均可直接作用于向量。预条件缩放所用的结构对角项由一次积分遍历计算。各有理跨按正权分母提取几何行列式的 Bernstein 分子，递归细分，拒绝检测到的翻转和未能判定为正的情况。这是局部定向检查，远处的材料点仍可能发生接触。

令 $T$ 为从内层控制速度到流体界面迹的几何插值。流体顶点采用圆周反参数化，面心取运动角点的均值，内点位移沿半径线性延拓。网格运动和界面速度均由结构未知量给出。以 $r_\Gamma$ 表示消元前流体界面动量残量，结构方程和运动学约束为

$$
M_s\frac{v_s^{n+1}-v_s^n}{\Delta t}
 + f_{\rm int}(d_s^{n+1})-f_{\rm ext}+T^Tr_\Gamma=0,\quad
d_s^{n+1}=d_s^n+\Delta t\,v_s^{n+1},\quad u_\Gamma=T v_s^{n+1}.
$$

因此流体对结构做功为 $-v_s^T T^Tr_\Gamma$。闭合能量收支时，非线性材料的端点功还要计入 $v_s^Tf_{\rm int}-\Delta E_s/\Delta t$，这里 $E_s$ 为应变能。对流体同时保留给定速度边界的约束反力功和[动压与扫掠通量之差](vem-flow3d-ale-energy.md)。端面给定速度、侧壁可动时，压力常数由流固方程确定。

低阶流体速度和压力方向用解析导数，结构方向对含运动学约束的完整流体残量取中心差分。Matrix-Free 每次只扰动一个组合方向。组装路径逐列求导，作为独立对照。结构积分由一个进程执行，各进程复制少量控制状态。低阶几何仍保留稠密单元算子，输入拓扑也有复制，尚无多节点性能结论。

## 验证与限制

按[算例说明](../../cases/vem_flow3d/README.md)构建后运行 `ctest --test-dir build/release -R '^vem_flow3d_' -V`。本地用等价的直接编译和 MPI 启动命令，见[会话记录](../../docs/development/CODEX_SESSION_LOG.md)。

对调和三次解 $u=(y^3-3yz^2,0,0)$、$p=0$，每轴单元数取 2、3、4。对投影与解析解之差使用每方向四点高斯积分。

| 每轴单元数 | 速度 L² 误差 | 速度分片 H¹ 半范误差 | 压力 L² 误差 |
|---|---|---|---|
| 2 | 0.00921528 | 0.148285 | 0.0194281 |
| 3 | 0.00272432 | 0.0658466 | 0.00538098 |
| 4 | 0.00114782 | 0.0370224 | 0.00231210 |

速度两种误差的观测阶约为 3 和 2。该对称算例的压力误差下降较快，不能据此推断一般网格的压力阶次。扭曲网格的稳态 Navier–Stokes 测试另取二次速度、一次压力和三次体力，同时检查非零对流功和每个恢复压力系数。

16 个三棱柱的直管采用两层轴向网格，流体两端给定不同速度，结构无外加载荷。壁刚度提高十倍后流体压力发生变化，外层控制点通过实体壁变形产生位移。单机 1、2、4 进程上，两步的组装与免组装结果最大绝对差低于 7.43e-11，界面顶点位置和速度误差均低于 1.10e-16。管壁试验采用验证参数，流体界面由平面三角片组成，不能代表患者血管或近不可压缩材料的验证。

## 方法出处与源码

- [Beirão da Veiga、Dassi 与 Vacca，§3.2、§5.1、§5.3](https://arxiv.org/pdf/1905.01579#page=19) 给出三维虚元散度矩和约化方法。本实现采用三角扇上的显式二次迹、全梯度黏性项和 H¹ 投影对流，未直接套用文献中的增强空间误差证明。
- [Huang 与 Wang，2026，摘要](https://doi.org/10.1016/j.cma.2026.119134) 提出在多面体各面使用辅助三角剖分的相容无散度虚元。
- [Knoll 与 Keyes，2004，第 357–397 页](https://doi.org/10.1016/j.jcp.2003.08.010) 讨论 Newton–Krylov 中的 Jacobian 方向作用。
- [Bazilevs 等，§2.4，式 (21)](https://www.oden.utexas.edu/media/reports/2006/0605.pdf#page=8) 给出等几何动脉流固耦合弱式。这里流体采用 VEM，固体采用有理基，网格运动通过显式延拓消元。
- 二阶投影与非线性积分见 `src/fem/vem_flow3d_quadratic.cpp`、`src/fem/vem_flow3d_transport2.cpp`，全局方程见 `src/physics/vem_flow3d_stokes2.cpp`。分布式算子见 `src/algebra/vem_flow3d_mpi.cpp`。管壁及整体耦合见 `src/physics/vem_flow3d_vessel.cpp`、`src/physics/vem_flow3d.cpp`。

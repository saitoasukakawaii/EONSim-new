---
title: "三维 NURBS 流固耦合中的矩阵自由切线"
description: "从张量积插值到移动构形的强残量，说明哪些导数必须进入一次方向作用。"
contentStatus: draft
algorithm: "Conforming NURBS ALE FSI"
sourceReferences:
  - "EONSim L2_MONOLITHIC_FSI.md"
  - "EONSim src/physics/fsi/mapped_law.hpp"
eonsimCommit: "6f02f735dce065d3214186f54e409fd2532eb5ad"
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

## 调用路径与验证

预条件源码 [6f02f735](https://github.com/saitoasukakawaii/EONSim-new/commit/6f02f735dce065d3214186f54e409fd2532eb5ad)，基础版本 [474a9634](https://github.com/saitoasukakawaii/EONSim-new/commit/474a963494c97d10d2b8ebf22d51b6134a17de2d)。先用 `FsiPatch` 构造几何，通过 `rest()` 创建历史。求值使用 `residual()`，牛顿点调用 `linearize()`。后者同时计算残量、冻结点数据及对角场缩放。矩阵向量积调用 `apply(direction)`。全局接受后才用 `advance()` 构建新历史。

使用 `FsiSolver` 时，每对体块只在一个进程上积分。调用者给出各块控制变量到本地拥有行及幽灵行的映射，并对跨块相容性负责。外载按拥有行传一次。向量和矩阵由原有 `NonlinearSystem` 汇总。Krylov 算子是精确方向作用，默认预条件矩阵只存对角近似。构造时指定第四个参数 `FsiPreconditioner::greville` 启用投影，或用 `FsiPreconditioner::low_order` 比较未投影的 Q1。右预条件 FGMRES 可搭配单进程 LU 或分块 Jacobi 加局部 ILU。完整示例在 [verify_nurbs_fsi_solver.cpp](../../tests/verify_nurbs_fsi_solver.cpp)。

- [张量核](../../src/fem/nurbs.cpp)与[几何检查](../../src/fem/nurbs_orientation.cpp)分别对应直接递归基准和隐藏翻转测试。
- [物理核](../../src/physics/nurbs_fsi.cpp)与[方向导数测试](../../tests/verify_nurbs_fsi.cpp)覆盖五类独立扰动。四种本构的最大相对二范数误差为 $5.43\times10^{-10}$。六步剪切流以独立的 Bernstein 质量和刚度积分计算参考响应，再检查三维残量的层合力与位移历史。
- [求解适配](../../src/physics/nurbs_fsi_solver.cpp)注册 126 自由度制造解，单、双进程核对共享面反力。执行命令及证据边界见[会话日志](../../docs/development/CODEX_SESSION_LOG.md)。无大规模性能结论。

复核时可把速度扰动限制在界面，单独比较流体内部动量和 ALE 行的方向导数。进一步阅读见[单体 FSI 契约](../../docs/architecture/L2_MONOLITHIC_FSI.md)的界面消元章节和[点响应](../../src/physics/fsi/mapped_law.hpp)中的 `point_response`。

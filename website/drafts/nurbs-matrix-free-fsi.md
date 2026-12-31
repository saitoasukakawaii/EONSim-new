---
title: "三维 NURBS 流固耦合中的矩阵自由切线"
description: "从张量积插值到移动构形的强残量，说明哪些导数必须进入一次方向作用。"
contentStatus: draft
algorithm: "Conforming NURBS ALE FSI"
sourceReferences:
  - "EONSim L2_MONOLITHIC_FSI.md"
  - "EONSim src/physics/fsi/mapped_law.hpp"
eonsimCommit: "474a963494c97d10d2b8ebf22d51b6134a17de2d"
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

## 调用路径与验证

源码版本 [474a9634](https://github.com/saitoasukakawaii/EONSim-new/commit/474a963494c97d10d2b8ebf22d51b6134a17de2d)。先用 `FsiPatch` 构造几何，通过 `rest()` 创建历史。求值使用 `residual()`，牛顿点调用 `linearize()`。后者同时计算残量、冻结点数据及对角场缩放。矩阵向量积调用 `apply(direction)`。全局接受后才用 `advance()` 构建新历史。

使用 `FsiSolver` 时，每对体块只在一个进程上积分。调用者给出各块控制变量到本地拥有行及幽灵行的映射，并对跨块相容性负责。外载按拥有行传一次。向量和矩阵由原有 `NonlinearSystem` 汇总。Krylov 算子是精确方向作用，预条件矩阵只存对角近似。建议从 FGMRES 和 Jacobi 开始。完整示例在 [verify_nurbs_fsi_solver.cpp](../../tests/verify_nurbs_fsi_solver.cpp)。

- [张量核](../../src/fem/nurbs.cpp)与[几何检查](../../src/fem/nurbs_orientation.cpp)分别对应直接递归基准和隐藏翻转测试。
- [物理核](../../src/physics/nurbs_fsi.cpp)与[方向导数测试](../../tests/verify_nurbs_fsi.cpp)覆盖五类独立扰动。四种本构的最大相对二范数误差为 $5.43\times10^{-10}$。六步剪切流以独立的 Bernstein 质量和刚度积分计算参考响应，再检查三维残量的层合力与位移历史。
- [求解适配](../../src/physics/nurbs_fsi_solver.cpp)注册 126 自由度制造解，单、双进程核对共享面反力。执行命令及证据边界见[会话日志](../../docs/development/CODEX_SESSION_LOG.md)。无大规模性能结论。

复核时可把速度扰动限制在界面，单独比较流体内部动量和 ALE 行的方向导数。进一步阅读见[单体 FSI 契约](../../docs/architecture/L2_MONOLITHIC_FSI.md)的界面消元章节和[点响应](../../src/physics/fsi/mapped_law.hpp)中的 `point_response`。

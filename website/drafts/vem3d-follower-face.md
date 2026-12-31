---
title: "让内面法向跟随转动，保留一个标量的压力耦合"
description: "从双四面体四分之一转到翘曲面，推导三维完全不可压缩 SFVEM 的随动面心、几何切线和压力谱。"
contentStatus: draft
algorithm: "Follower face normal for mixed finite-strain SFVEM"
sourceReferences: ["https://www.vemhub.com/167.html", "https://doi.org/10.1007/s00466-024-02501-4", "https://archive.nptel.ac.in/content/storage2/courses/112103167/module3/lec19.pdf"]
eonsimCommit: "4e9c038c4ac24e55c72f4f25ac103176b7e7bfe1"
---

# 让内面法向跟随转动，保留一个标量的压力耦合

[固定法向反例](vem3d-normal-finite-pressure.md)中，两个四面体的所有角点都给定刚体转动。内面从水平转成竖直，压力差对应的力也转了 90°。这时参考法向上的面心增量对体积没有一阶贡献。如何维持一个标量的成本，同时让面心增量能探测这个压力差？

## 当前方向

[Xu、Peng 与 Wriggers 的三维超弹性 SFVEM](https://www.vemhub.com/167.html)第 2、3 节给出有限变形运动学和高阶梯度投影。[Nanson 公式](https://archive.nptel.ac.in/content/storage2/courses/112103167/module3/lec19.pdf)给出仿射变形下的有向面积变换 $n\,da=\operatorname{cof}(F)N\,dA$。下述随动单标量约束、混合压力诊断和测试是 EONSim 的实现。

令 $y_i=X_i+u_i$，下标按内面边环循环。两侧从全局编号最小的角点出发，选它的两个邻点中编号较小者为下一点。仅按编号对全部点排序可能把四边形连成交叉折线。

$$
a=\tfrac12\sum_i(y_i-y_0)\times(y_{i+1}-y_0),\quad
n=a/\|a\|,\quad u_c=\bar u+q n .
$$

面心位移由 $m$ 个角点位移的均值和独立标量 $q$ 决定。叠加刚体转动 $Q$ 时，$a$ 变成 $Qa$，修正量 $q$ 保持不变。对非平面环，这一方向取决于合面积。若合面积接近零，试算必须拒绝。

## 切线与外力

设 $g$ 将角点、标量、压力还原为单元未知量，$T=Dg$，物理残量为 $r$。由虚功得到约化残量和方向导数

$$
R=T^T r,\qquad DR[v]=T^T K(Tv)+(DT[v])^T r,\qquad
Du_c[v]=\bar v+v_q n+q\frac{I-nn^T}{\|a\|}Da[v].
$$

面心标量平衡只要求 $n^T r_c=0$，切向的 $r_c$ 可以非零。即使 $q=0$，对角点和标量的混合二阶导也可能非零。`NormalKinematics::geometric` 在 `src/physics/vem3d_element.cpp` 中计算第二项，`src/physics/vem3d.cpp` 在面心所属进程的一个相邻单元中扣除该点总外载一次。无矩阵路径在每次 Newton 线性化时冻结法向、导数和面心净力。即便复用 GAMG 预条件器，也要重新冻结。线搜索另用独立试算状态。

## 数值判别

小网格压力谱用 $B(u)T$ 和 $T^TA_0T$，其中 $A_0$ 是参考位移度量。几何二阶导只用于实际 Newton 切线。参考度量会使 β 随刚体转动变化。`4e9c038` 的单元测试给出以下对照。

| 双四面体转过 90° | 每内面未知量 | β |
| --- | ---: | ---: |
| 固定法向 | 1 | 0 |
| 随动法向 | 1 | 0.522233 |
| 独立三分量 | 3 | 0.522671 |

另一个问题发生在极小面。64 单元截断 Voronoi 的一对相邻单元在四分之一转后，常压力通量的绝对残差约 $4.34\times10^{-18}$，与局部量级相比却达到 $4.86\times10^{-11}$。正交高阶梯度的舍入噪声足以造成误判。现在仅在 $\|H_{k>0}\|_2\le128\epsilon\|H_0\|_2$ 时对常压力检查使用常量余子式的解析通量。Schur 谱仍累计所有模态，常压力和零特征值阈值保持原值。`small_face_pressure` 在小截锥上检验旋转后常压力保留，并用外底面切向扰动检查非仿射通量仍能识别。

独立稠密 Newton 对两个相邻六面体施加体力，保留共享面上的一个自由角点。得到 $|q|=0.03864918114$ m，两个压力为 −24.02974008 和 33.80461392 Pa。`follower_patch` 还将支承位置、体力一起旋转 90°，逐点比较反力和 Cauchy 应力。以下命令运行单进程谱、组装解及含双进程 Matrix-Free/GAMG 和接触的回归。

```bash
exe=./build/release/eonsim-vem3d
$exe cases/vem3d/sfvem_follower.yaml results/turn.pvtu -pressure_history
python3 tests/verify_vem3d.py --executable "$exe" --mpiexec mpiexec
python3 tests/verify_vem3d_interfaces.py --executable "$exe" --mpiexec mpiexec
```

测试范围与结果见[会话记录](../../docs/development/CODEX_SESSION_LOG.md)及该次 PR 的 Release 记录。上述有限组数据不能保证任意非仿射网格族的 β 一致有下界。面严重翘曲或接近折叠时还需检查各步的体积约束、最小 Jacobian 以及与三分量解的偏差。

## 为什么强扩展基准要交替刚度

若给定均匀仿射剪切且各单元材料相同，内面两侧偏应力牵引抵消。即使让压力逐单元变化，留下的力也平行于当前法向。由于 $n^T Dn=0$，在 $q=0$ 的基态中该压力差对几何项没有贡献。`6b7eb1b` 采用两种交替刚度，保留切向力。此时几何项的虚功为 $2v_q r_c^TDn[v_u]$，可独立于转置回散核验。[测量与复现](../../benchmarks/vem3d/normal_action.md#随动法向强扩展)覆盖单机 1、2、4、8 个 MPI 进程。

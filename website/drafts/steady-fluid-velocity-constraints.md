---
title: "稳态流体的速度约束足够吗"
description: "用六列刚体运动矩阵识别分离腔体和部分速度约束下的非唯一解。"
contentStatus: draft
algorithm: "按流体域进行带主元的行正交化"
sourceReferences: ["src/physics/fluid_boundary.cpp", "tests/verify_tagged_fluid.py"]
eonsimCommit: "bf124938e1fa838419dc7179b9c2ee7d0fbbc158"
date: "2026-12-22"
---

# 稳态流体的速度约束足够吗

给两个彼此断开的流体腔分别设置静止壁和全表面等压条件。第二个腔的压力看起来合理，速度散度也接近零。为什么改变 MPI 进程数后速度明显不同？本文面向设置不可压稳态算例的使用者，说明如何在组装前发现这种欠约束。

## 理论与假设

考虑固定三维连通域、正黏度和采用对称速度梯度的 Stokes 黏性项。速度场 $u=t+\omega\times(x-x_0)$ 表示平移和刚体转动。其梯度是反对称矩阵，因此应变率和散度均为零。给已有解叠加满足齐次速度约束的这种运动，不会改变黏性应力、连续性方程或给定牵引。给压力加参考值也不能消除这些速度模态。

若 $x$ 的单位为米，取该域包围盒的最小角点为 $x_0$，最长边为 $L$。写 $r=(x-x_0)/L$，令 $w=L\omega$，则 $t,w$ 的单位都是米每秒。节点处固定第一个分量所对应的齐次条件是

$$
t_x+w_y r_z-w_z r_y=0.
$$

这一行是 $(1,0,0,0,r_z,-r_y)$，其余两行循环交换坐标即可。把实际固定的分量行组成矩阵 $B$。若 $\mathrm{rank}(B)=k$，则尚有 $6-k$ 个独立的刚体运动。这个推导同样适用于非零给定速度，因为两个解之差满足齐次约束。

## 实现与代价

在 `bf12493` 的 `src/physics/fluid_boundary.cpp` 中，`domain_boxes` 先按域规约坐标范围。`check_rigid_modes` 仅处理本进程拥有的约束分量，以免重复计入共享节点。

1. 每个候选行在已有正交基上投影两次，得到剩余方向。
2. 按域用 `MPI_MAXLOC` 选剩余范数最大的行。若其范数不超过 128 倍双精度机器精度，所有进程按同一顺序报告域最小节点 ID、当前秩和剩余模态数。
3. 胜出进程提交选中行，各进程通过求和获得同一方向。归一化后继续，至多选六行。最后一行只需确认独立性。

各域并行处理。若本地有 $N$ 个节点、全局有 $D$ 个域，固定列数下扫描工作量为 $O(N+D)$，额外存储为 $O(D)$。最多六次选主元、五次传递方向。这里给出操作次数，未测量多节点通信耗时。

## 验证与边界

在 `735d6a0` 的两个单 Hex8 复现中，第二腔全表面压力均为 1 Pa，单、双进程都报告收敛。两次散度 L² 均小于 $3\times10^{-15}$，按相同节点比较的最大速度分量差约为 8.655。奇异系统上具体数值取决于分区和因子分解。

`bf12493` 在 PETSc 3.23.7 Release 上执行 `ctest --test-dir build/release -R '^tagged_fluid_verification$' --output-on-failure` 对应的选测，覆盖 1、2 进程。`tests/verify_tagged_fluid.py` 中的 `check_fluid_rigid_modes` 将两个立方体平移 $2^{40}$，检查全自然边界秩为 0、只留一个旋转自由度时秩为 5、补齐约束后通过，以及瞬态全自然腔通过这一检查。

该检查用于独立稳态 Stokes 及 `steady` 的刚体约束筛查。瞬态方程有质量项，故跳过。通过六列检查不能证明离散系统整体满秩、非线性解唯一或网格质量达标。压力基准和各封闭腔的净通量仍需独立检查。

## 练习与参考

试把一个立方体的所有外表面只固定 $u_z$。写出余下两个平移和一个转动，再找一组分量条件使秩达到 6。可对照 `tests/verify_tagged_fluid.py` 中的 `check_fluid_rigid_modes` 函数如何构造局部坐标。

刚体零应变关系由上式直接推导。集合通信定义见 Open MPI 文档 [MPI_Reduce 中的 MINLOC 和 MAXLOC](https://docs.open-mpi.org/en/v5.0.x/man-openmpi/man3/MPI_Reduce.3.html) 及 [MPI_Allreduce](https://docs.open-mpi.org/en/v5.0.x/man-openmpi/man3/MPI_Allreduce.3.html)。

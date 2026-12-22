---
title: "两个密闭腔体为什么要分别定压"
description: "从净流量相抵和相邻面法向积分相消出发，说明如何识别独立的常压力模态。"
contentStatus: draft
algorithm: "按流体连通域校验通量并归一化压力"
sourceReferences: ["src/physics/fluid_boundary.cpp", "src/physics/fluid.cpp", "src/mesh/gmsh3d.cpp"]
eonsimCommit: "a32456d949e29b2dc400857bc71960817d9b7fef"
date: "2026-12-22"
---

# 两个密闭腔体为什么要分别定压

两个固定腔体之间没有流路。给第一个腔体规定净流出 $3$ m³/s，第二个规定净流入 $3$ m³/s。虽然两项相加为零，但无质量源的不可压流体无法满足任一腔体的边界条件。即使各自流量平衡，两个腔体的压力也可以独立加上常数。只减去一次全局均值还会剩下一个未定的相对压力。

## 离散方程怎样判定开口

设 $D$ 是一个连通域，$N_a$ 是节点 $a$ 的形函数，$n_c$ 是单位外法向的第 $c$ 个分量。固定网格上，每个域都有自己的连续性约束

$$
0=\int_D \nabla\cdot u\,dV
 =\sum_{a,c} u_{ac} B_{ac}, \qquad
 B_{ac}=\int_{\partial D} N_a n_c\,dA .
$$

在速度试函数 $N_a e_c$ 的动量方程中，压力增加常数 $k$ 会使残量改变 $-k B_{ac}$。因此只要有一条自由速度行的 $B_{ac}$ 非零，该行就能感受到常压变化。若所有自由行的系数均为零，给定速度必须自行满足净通量约束，且需要独立的压力基准。不同线性启动时间的速度贡献要分组检查，避免只在启动结束时相抵。

考虑顶点在 $(0,0,1)$、底面在 $z=0$ 的单位四面体。只放开顶点的 $x$ 速度，其形函数为 $z$。两个侧面的 $\int z n_x\,dA$ 分别是 $-1/6$ 和 $1/6$。逐面看都有法向分量，装配到同一行后却为零。这个例子说明为什么需要先在节点 owner 上合并相邻面贡献。

## 实现与代价

在 `a32456d` 中，[边界准备](../../src/physics/fluid_boundary.cpp)的 `fluid_domains` 先合并本地单元共享的压力节点，再用 PETSc SF 在分区间传播最小原始节点 ID，直到所有共享节点和本地连通分量的编号一致。只汇集各域代表 ID。材料和边界标签可以重复。见 PETSc 的 [SF 规约接口](https://petsc.org/release/manualpages/PetscSF/PetscSFReduceBegin/) 和 [SF 广播接口](https://petsc.org/release/manualpages/PetscSF/PetscSFBcastBegin/)。

`classify_domains` 分别处理每个速度分量。面投影相对该节点的面积权重小于等于 $128\epsilon$ 时按切向舍入处理。其余投影在节点 owner 汇总，按绝对贡献之和的 $128\epsilon$ 判断相消，$\epsilon$ 为双精度机器精度。这一数值判据对极近切向的几何需要单独复核。

[求解驱动](../../src/physics/fluid.cpp)为每个封闭域临时固定最小 ID 处的压力。接受步计算 $\bar p_D=\int_D p\,dV/|D|$，从该域压力减去它。动量反力同步加上 $\alpha_f\bar p_D\int_D\partial_c N_a\,dV$，其中 $\alpha_f$ 是当前端点在求值阶段的权重。开放域不平移。检查点保存平移后的状态。

存储量随本地节点数、域数和域数乘启动曲线数增长。连通标号可能经过多轮分区通信，归一化每个接受步只规约各域的压力积分和体积。未测多节点开销。

## 验证证据与边界

[会话记录](../../docs/development/CODEX_SESSION_LOG.md#2026-12-22--独立流体多域验证)列出 Release 命令。运行 `ctest --preset release -j 4 -R '^(tagged_fluid_verification|generic_fluid_verification)$' --output-on-failure`，原始场见构建树的 `tagged_fluid_verification/chambers*.vtu` 和通用流体测试日志指定的独立目录。

- [双腔测试](../../tests/verify_tagged_fluid.py)中密度为 1 kg/m³，速度为 $(2t,0,0)$ m/s，步长 0.05 s，计算两步。动量方程给出 $\partial_xp=-2$ Pa/m。两个长方体的中心横坐标分别为 0.5 m 和 3 m，压力解析解为 $2(\bar x_D-x)$ Pa。默认相对及绝对容差分别为 $10^{-10}$、$10^{-12}$。单机 1、2、4 进程最大节点压力误差均低于 $3.17\times10^{-11}$ Pa。1、2 进程另核对反力虚功及重启结果。
- 法向相消测试把上述四面体细分为 16 个单元，两个进程各持有 8 个。省略压力基准会被拒绝，零均压时恢复均匀流。
- [Hex8 测试](../../tests/verify_generic_fluid.py)中一域由面压力维持 2 Pa，另一域分别用均值归零和点值 3 Pa。两种策略均保留开口压力。

上述结果验证固定网格、连续节点压力和相互独立的腔体。不能据此推断一般矩阵的秩、全部速度刚体模态或 FSI 移动界面的相容性。审阅时应关注极近切向投影的阈值，以及大量微小腔体下的准备开销。

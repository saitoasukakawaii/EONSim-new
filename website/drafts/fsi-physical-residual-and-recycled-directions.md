---
title: "怎样验证 FSI 中复用的 Krylov 方向和粗空间"
description: "用原算子残量、有限维能量算例和已接受的时间步区分三种数值结论。"
contentStatus: draft
eonsimCommit: "102fe993b0095631f0fa75d12e4cf15cc6173f53"
---

# 怎样验证 FSI 中复用的 Krylov 方向和粗空间

同一张网格连续推进时，Newton 校正之间常出现相近的方向。对于维护 PETSc 多物理求解器的开发者，复用前一次的方向可以节省工作，但当前 Jacobian 的系数会随状态和时间变化。

## 投影需要当前线性算子

设上一轮保留方向组成列矩阵 $U$。当前系统为 $J\delta=b$。实现以当前的 $J$ 形成 $JU$，将其正交化得到 $C$，并将相同的列变换作用于 $U$，从而保有 $JU=C$。以 $UC^Tb$ 为初始增量后，再算一次原算子的残量。如果该初值降低残量就交给 FGMRES，其他情况从零启动。两遍正交化允许在每一遍把所有投影系数集中用一次组内积计算。

这一条件在实数 PETSc 环境中直接可测。同一 99 自由度瞬态在两进程上走 20 步，旧实现和批量实现都用了 397 次 Krylov 迭代。新的 840 个标量内积经 348 次组内积完成。这里的两组计数分别衡量标量内积个数和 API 调用数；追踪实际 MPI 通信要看具体后端和 PETSc 事件。[实现](https://github.com/saitoasukakawaii/EONSim-new/blob/3fe8bf7b06c41173841f228d1b30043a78178e8a/src/algebra/linear/linear_policy.cpp) · [实验数据](../../docs/research/data/fsi-opt-09-13/policy/results.json)

## 为什么从粗空间的正交补里选方向

已有物理候选为 $Q$、聚合局部行缩放块为 $B$ 时，一个新增低能方向可以写成 $\min\|Bz\|_2^2$，条件为 $Q^Tz=0$、$\|z\|_2=1$。先做 QR，把问题投到补空间，再对较小的对称矩阵求特征向量。耦合了压力类型的传递还需要把选择限定在正确的分量上。

在一个可手算的四行例子中，这个算法用一个槽位达到能量 0.50，原有先取局部谱向量再剔除物理分量的方法得到 1.01。换到 MPI2 的 5,367 自由度瞬态，直接法场量对照仍通过，但六次 Newton 校正合计的外层迭代从 204 变为 205。因此，选择生产默认值还需要整条求解轨迹上的数据。读者可在相同粗空间预算下改变聚合划分，再分别记录局部能量和外层迭代。[解析测试](https://github.com/saitoasukakawaii/EONSim-new/blob/52ad1d383080982ce85d3f29b12a2f5a2e1e6a86/tests/verify_monolithic_fsi_mg.cpp) · [三档网格](../../docs/research/data/fsi-opt-09-13/coarse/results.json)

## 原方程与已接受的场

当预条件矩阵采用简化表示时，线性校正仍检验当前完整算子的 $\|J\delta-b\|_2$。之后还要检验 velocity、pressure、mesh 和 structure 四组非线性残量，并在相同端点比较原生场。两种迭代策略可能都满足这些门槛，同时具有不同的迭代次数、预条件刷新次数与内存开销。计时采用相同的 rank 数和输出协议；代码及实验的覆盖范围见[开发记录](../../docs/development/FSI_OPT_09_13.md)。

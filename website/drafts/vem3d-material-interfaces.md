---
title: "多材料虚拟元怎样核对界面质量与纤维应力"
description: "用双层杆及受限拉伸检查材料映射、界面节点质量和纤维方向。"
contentStatus: draft
algorithm: "First-order solid VEM with piecewise constant materials"
sourceReferences: ["src/core/vem3d_case.cpp", "src/mesh/vem3d_partition.cpp", "tests/verify_vem3d.py"]
eonsimCommit: "0460aa99154d33f3ca87ae022c120473c71d028d"
---

# 多材料虚拟元怎样核对界面质量与纤维应力

对开发分布式固体求解器的读者，双层杆提供了一个很小的验证问题。调换两层次序时，总伸长量不变，界面位移却会改变。只检查末端位移会漏掉材料编号颠倒的错误。

## 界面上哪些量需要累加

考虑两个长度 1 m、截面 1 m² 的立方体。左端固支，右端拉力 40 N，泊松比均为零，左、右层的杨氏模量分别为 1000 和 4000 Pa。共形界面上两侧共享位移。静力平衡给出相同轴向应力 40 Pa，故界面位移为 0.04 m，总伸长为 0.05 m。交换材料后，界面位移会变成 0.01 m。

设单元参考体积为 \(V_e\)，密度为 \(\rho_e\)，节点体积权重满足 \(\sum_i w_{ei}=V_e\)。集总质量为

\[
m_i=\sum_{e\ni i}\rho_e w_{ei}.
\]

两层密度分别取 2 和 6 kg/m³。共享截面上的每个节点从两侧分别获得 0.25 和 0.75 kg。各截面作相同的轴向平移时，保留界面与自由端两个自由度可得

\[
M=\begin{bmatrix}4&0\\0&3\end{bmatrix},\qquad
K=\begin{bmatrix}5000&-4000\\-4000&4000\end{bmatrix}.
\]

质量单位为 kg，刚度单位为 N/m。对恒载下的无阻尼平均加速度 Newmark 离散，模态频率 \(\omega\) 对应每步相角 \(2\arctan(\omega\Delta t/2)\)。用这一离散相角比较时间历程，可以单独检查质量装配与积分实现。

## 用侧向反力检查方向

在第二个算例中固定横向位移，令 \(F=\mathrm{diag}(s,1,1)\)。第一层采用等容 Neo-Hookean 基质与二次体积能，第二层还含 HGO-MA 的两族纤维。取弥散系数为零，第一族朝 y，第二族朝 x，故只有第二族贡献纤维能。按仓库中的能量定义，

\[
W(s)=\tfrac{\mu}{2}[(s^2+2)s^{-2/3}-3]+\tfrac{K_b}{2}(s-1)^2+
\tfrac{a_6}{2b_6}\left[\exp\{b_6(s^2-1)^2\}-1\right].
\]

这里第一层令 \(a_6=0\)。轴向名义应力等于 \(W'(s)\)，按给定面力逐层二分反解。横向 Cauchy 应力为 \(K_b(s-1)-\mu(s^2-1)s^{-5/3}/3\)。在参考面上计算反力须乘以 \(s\) 转回第一 Piola 应力。界面节点还要累加两层的贡献。用这组量同时检查纤维方向、体积能选择和反力符号。

## 对应实现与验证边界

源码 `0460aa9` 中，`src/core/vem3d_case.cpp` 的 `prepare` 在网格分发前累加质量。`src/mesh/vem3d_partition.cpp` 的 `pack` 和 `unpack` 保留全局材料编号，每个进程只接收本地所需的材料条目。`src/physics/vem3d.cpp` 在构建单元投影时绑定材料，残量、切线与应力恢复共用这一选择。单元内力与切线分别见 `src/physics/vem3d_element.cpp` 和 `src/physics/hyperelastic.cpp`。

[运行说明](../../docs/development/VEM3D.md)列出双层杆及纤维层输入。[开发记录](../../docs/development/CODEX_SESSION_LOG.md#2026-12-31--三维-vem-分区材料)区分单元差分、MPI 分区及两自由度约化检查。受限拉伸在 120 Pa 下得到伸长比 1.094699900 和 1.054975131。完整分布式回归使用 `ctest --preset release -R '^vem3d_(element|solid|interfaces)$' -V`。这些小算例无法确认弯曲纤维场的网格收敛性、近不可压缩锁定程度或多节点性能。

可把第二族改为横向，第一族改为轴向，用第一族参数重新计算应力和反力。若只交换输入编号，观察界面位移先于总伸长量暴露错误的条件。

---
title: "压力 Nodal Schur 的界面消元与结构双侧校正"
description: "从单体 Jacobian 推导配对的压力算子和右端，分析速度回代缓存、界面误差和结构 HPDDM 的成本。"
contentStatus: draft
algorithm: "Nodal trace Schur reduction with balanced solid or PETSc HPDDM"
sourceReferences: ["8dab2aceba24eb7cb4c8d3bc15beaed8656ff4e5", "7acdc704ec3269c77b252d76591aee01415a7869"]
eonsimCommit: "8dab2aceba24eb7cb4c8d3bc15beaed8656ff4e5"
---

# 压力 Nodal Schur 的界面消元与结构双侧校正

## 1　压力方程需要哪部分壁面响应

共享速度自由度约化以后，壁面法向运动会改变连续性方程，压力牵引又会驱动壁面。只保留内部速度对压力的响应，外层 Krylov 空间就要表示这部分反馈。这里从约束处理后的单体矩阵提取两条独立的耦合路径。保留外层线性方程、残差判据和时间积分格式。

暂时略去 ALE 行列，按内部速度、压力、独立结构速度排列。结构切线已经包含时间离散与变量变换的系数。

$$
A=\begin{bmatrix}
U&G_u&F\\
D_u&C&D_s\\
T&G_s&K
\end{bmatrix},\quad x=(u,p,s)^T .
$$

令 $R$ 提取独立结构界面行，$G_\Gamma=R G_s$，$D_\Gamma=D_s R^T$。只使用实际的行列块，不要求 $D_\Gamma=G_\Gamma^T$，也不额外乘密度或时间步。用节点内有效分量组成的小块求逆构造 $H_u,H_\Gamma$，并记 $H_s=R^T H_\Gamma R$。这要求每个节点的独立分量同属一个进程。约束和别名不补成虚拟三元组。紧凑界面可有空分区，全局为空时拒绝。

## 2　配对消元

先取 $F=T=0$。把 $u\simeq u_0-H_uG_u p$ 和界面响应 $Rs\simeq H_\Gamma(Rb_s-G_\Gamma p)$ 代入第二行，得到

$$
W=H_uG_u,\quad L=D_\Gamma H_\Gamma,\quad
\widehat S=C-D_u W-LG_\Gamma,\qquad
g=b_p-D_u u_0-LRb_s .
$$

流体 LOWER 先算 $u_0=B_u b_u$，其中 $B_u$ 可为一次 AMG 应用。压力 PC 对 USER 矩阵应用近似逆 $B_p$ 得到 $\tilde p=B_p g$，再回代 $\tilde u=u_0-W\tilde p$。结构子块收到原始结构载荷减去已求流体贡献，接着按原顺序处理 ALE。若只修正矩阵而漏掉右端，即使节点块恰好可逆且压力求解精确，也会引入 $\widehat S^{-1}LRb_s$ 的偏差。

## 3　与结构粗空间的关系

令 $Z$ 为独立结构基，$E=Z^T KZ$ 非奇异，$Q=ZE^{-1}Z^T$。在线性基预条件器 $B$ 下，结构应用为

$$
B_s=Q+(I-QK)B(I-KQ).
$$

由 $QKZ=Z$ 得 $B_sKZ=Z$。在上节无交叉项模型下，若 $B_u=H_u=U^{-1}$，$D_sH_s K=D_s$，且压力逆精确，则对任意 $b=Ax$ 都能恢复 $u,p$。以 $M$ 表示完整的预条件应用，有

$$
MA=\operatorname{diag}(I,I,B_sK),\qquad
AM\,A[0,0,Z]^T=A[0,0,Z]^T .
$$

最后一式中的列块表示把 $Z$ 注入结构位置。右预条件保持这些列的矩阵像。结论限于给定线性模型，无法推出一般非正规系统的 FGMRES 步数。

把交叉项放回去，定义 $e=g-\widehat S p$，则

$$
e=[D_u(I-B_uU)-D_sH_s T]u+
[D_s(I-H_sK)-D_uB_uF]s+D_u(H_u-B_u)G_u p .
$$

对固定线性压力应用，$\tilde p-p=(B_p\widehat S-I)p+B_p e$。这个分解给出排查次序。若壁面内部弹性传递很强，先检查 $D_s(I-H_sK)$。若黏性耦合强，优先观察 $T,F$。若压力近似逆质量差，单独加大结构粗空间未必有收益。ALE 反馈、边界附加未知量及可变内层操作需要另行分析。没有对称正定假设或普遍加速保证。

## 4　实现与成本

- `src/algebra/pc_plan.cpp` 只在未包装的 physics 分裂上取独立 P1 结构界面行。累计偏移与 PETSc 子矩阵所有权一致。节点分量按语义标识分组。
- `src/algebra/preconditioner/pc_workspace.cpp` 保留 $W,L$，数值刷新时复用图并覆盖变零的系数。外层使用矩阵自由作用时，近似仍来自组装的 P。每次更新额外需要提取两个交叉块、节点求逆、两次稀疏矩阵乘积和矩阵相加。图或布局变化需要重建计划。
- `pc_factory.cpp` 的 nodal_correction 与 nodal_trace 共用 $W$。速度回代由两次 MatMult 减为一次，移除梯度临时向量。乘积可能更稠密，实际带宽代价需测量。
- `trace_load.hpp` 读取本地界面行，计算一次 $L Rb_s$。在流体子 KSP 的预处理回调中，只修改 FieldSplit 已散入的子向量压力分量。保留单体右端及压力 KSP 自身的监控回调。避免整向量复制，不增加结构求解。应用仍有一次额外稀疏乘积及相应的通信。
- 压力要求 PREONLY 和 USER 矩阵。若迭代求解流体隐式 Schur，目标算子不含新界面项。外层要求右预条件 FGMRES 或 PIPEFGMRES。新配置按需开启。

## 5　PETSc HPDDM 区域分解

结构子块可以直接选择 `-pc_plan_solid_modes hpddm`，也可以指定 `-pc_plan_solid_modes balanced`、`-fieldsplit_solid_balanced_pc_type hpddm` 和 `-fieldsplit_solid_balanced_packed false`。后者按次序作用左右投影，避免依赖固定线性基算子。速度、压力及网格 PC 仍可单独配置。

多进程时选取一层调和延拓重叠，默认请求每个子域 4 个局部谱向量，细层 ASM 配局部分解，粗校正使用 PETSc 的 balanced 选项。这组参数仅为试验起点。局部 LU 填充、特征问题、粗矩阵通信和因子内存均须计入总成本。单进程不生成跨进程粗层。EONSim 结构空间默认 12 列、上限 24 列，HPDDM 内部谱空间另计，可能随子域数增大。

参数依据为 PETSc 3.23.7 源码 `src/ksp/pc/impls/hpddm/pchpddm.cxx`、`src/ksp/ksp/tutorials/ex76.c` 的 harmonic_overlap_1，以及 `src/ksp/pc/impls/fieldsplit/fieldsplit.c` 和 `src/ksp/ksp/interface/itfunc.c` 的散射和回调顺序。部署需核验 HPDDM、配套 SLEPc 和分解后端。缺少 HPDDM 的构建在选择该路径时显式拒绝。

## 6　验证边界

在提交 `8dab2ac` 使用 `python -B docs/research/reproductions/trace_schur.py` 检查 16 组随机系数、每组三个状态。包括非对称耦合、部分约束的分量、界面重排、空切片和耦合变零。稠密逆、缓存回代、右侧粗空间像最大相对误差分别为 $2.2320\times10^{-16}$、$8.9148\times10^{-17}$ 和 $4.0167\times10^{-16}$。删去非零界面载荷的反例能检出差异。

以 `mpicxx -std=c++17 -O2 -DNDEBUG -fopenmp` 增量编译后，主程序和 `verify_pc_plan` 链接成功。新增 C++ 检查覆盖两次不同载荷、数值刷新、空界面拒绝和 HPDDM 配置限制。未执行这些二进制、MPI 回归、HPDDM 层次构造或物理算例。实际收敛与成本仍待验证。

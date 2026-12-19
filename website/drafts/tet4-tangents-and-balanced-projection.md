---
title: "从四面体单元切线到分块预条件的运算复用"
description: "推导固体切线投影、流体通量合并、节点消元和双侧粗校正，标明各自的验证范围。"
contentStatus: draft
algorithm: "Tet4 tangent factorization and balanced coarse correction"
sourceReferences: ["4f5d3a7edd35d518c98dfd3151c69c3507620bf9", "80640a668d2b53f2da72ac55b92b8b509d5e259d"]
eonsimCommit: "4f5d3a7edd35d518c98dfd3151c69c3507620bf9"
---

# 从四面体单元切线到分块预条件的运算复用

## 问题与范围

单体 FSI 每次更新 Newton 矩阵时都要把材料切线映射到节点自由度。分块预条件器还需从当前矩阵取出一批小的节点子块。两处都可以先确定下游真正需要哪些量，再组织乘加和消元。前三项改动已经进入 C++。末节的双侧粗校正只在独立代数程序中实现。

## 理论推导与实现

### 固体单元

对参考体积为 \(V_0\) 的仿射 Tet4，令 \(g_a=\nabla_X N_a\)，\(F=I+\nabla_X d\)，\(T=F^{-T}\)，并要求 \(\det F>0\)。坐标和位移以 m 计，速度以 m/s 计，应力和切线系数以 Pa 计。代码中的稠密材料切线可以写成

\[
A_{iJkL}=s\,\delta_{ik}\delta_{JL}+d_v T_{iJ}T_{kL}
-w T_{iL}T_{kJ}+c(F_{iJ}T_{kL}+T_{iJ}F_{kL}).
\]

四个系数分别对应 shear、volume_tangent、inverse_weight 和 cross_tangent。普通可压缩 Neo-Hookean 有 \(s=\mu,\ d_v=\lambda,\ w=\lambda\log J-\mu,\ c=0\)。M94 直接复用材料求值中的系数。对 \(J\) 接近 1 的情形，原有小梯度应力和能量表达式保持不变。

把 \(g_{aJ} A_{iJkL} g_{bL}\) 的求和先移入各乘积，记 \(u_a=Tg_a,\ v_a=cFg_a\)。节点块成为

\[
K_{ai,bk}=h V_0\left[
s\delta_{ik}(g_a\cdot g_b)+d_v u_{ai}u_{bk}
-w u_{bi}u_{ak}+v_{ai}u_{bk}+u_{ai}v_{bk}
\right]+\delta_{ik}m_{ab}.
\]

静态时 \(h=1,\ m_{ab}=0\)。动态时 \(h\) 是从速度到位移的链系数，取 displacement_dt 或回退到 dt，\(m_{ab}=\rho V_0(1+\delta_{ab})/(20\,dt)\)。两种时间系数不可混用。线弹性取 \(u_a=g_a,\ v_a=0,\ s=\mu,\ d_v=\lambda,\ w=-\mu\)。

交换 \((a,i)\) 与 \((b,k)\) 后式子不变。只计算 78 个独立条目并镜像填入 12×12 数组。旧非线性路径先写 81 项，再给 144 个条目各做 9 项收缩。新 M94 路径预计算 8 次三阶矩阵向量乘和 10 个梯度点积，无需构造稠密材料切线和 Cauchy 应力。这里的对称性只覆盖固体内部与一致质量。界面项、随动力和完整耦合矩阵没有使用此假设。

### 流体单元

在当前构形上，\(g_a=\nabla_x N_a\)，体积为 \(V\)。令 \(b=\rho(u-w_m)\)，\(w_m\) 为网格速度，\(r\) 为含压力梯度的强动量残量。以尖括号表示单元体积平均。仿射 P1 上测试函数梯度恒定，黏性、grad-div 及 SUPG 贡献可以写为

\[
\Phi_{ij}=V\big[\mu(\partial_j u_i+\partial_i u_j)
+\gamma(\nabla\cdot u)\delta_{ij}+\tau\langle b_j r_i\rangle\big],
\qquad R^{\Phi}_{ai}=\sum_j\Phi_{ij}g_{aj}.
\]

对流关闭时省去 SUPG。保留原 \( \langle N_aN_b\rangle=(1+\delta_{ab})/20 \) 二阶矩，不能将乘积平均替换为两个平均的乘积。Galerkin 压力和惯性项照原式保留。PSPG 先形成 \(\tau\langle r\rangle\)，再与各梯度相乘。三项全开时，对测试梯度的乘积累加从 \(36+12+36\) 项降为 36 项。这个计数未包含形成通量的代价。

体积、梯度、度量稳定参数及传输速度均保留在自动微分链上。高阶、曲边或单元内变系数需要重新核验积分公式。加法分组改变可能引起舍入差。

### Nodal Schur

对块矩阵 \(\left[\begin{smallmatrix}A&G\\D&C\end{smallmatrix}\right]\)，原代码用节点块逆 \(H\) 构造 \(S_H=C-DHG\)。对增广矩阵 \([A_i\mid I]\) 的第 \(k\) 次主元消元，读出当前列因子后，下一次选主元及更新只访问左侧 \(j>k\) 的列。右侧保留所有列。左侧工作数组不承诺最终为单位阵。

对 \(n\) 阶块，消元主循环的除法数由 \(2n^2\) 降到 \(n^2+n(n-1)/2\)，乘减次数为各自除法数的 \(n-1\) 倍。这个计数不含均衡、选主元和回缩。1 到 4 阶均保留原换行策略、无效输入判断和小主元阈值。改变的是数值刷新成本，矩阵乘法、分布式所有权和 COO 写入次序不变。

## 双侧粗校正的独立原型

设 \(A\) 是已施加约束的子块，\(B\) 是在当前代固定的线性近似逆。令 \(Z\) 为少量独立方向，\(E=Z^TAZ,\ Q=ZE^{-1}Z^T\)。要求 \(E\) 可逆且条件可接受。考虑

\[
M=Q+(I-QA)B(I-AQ).
\]

由 \(QAZ=Z\) 与 \(Z^TAQ=Z^T\)，可得 \(MAZ=Z\) 和 \(Z^TAM=Z^T\)。它们只说明所选粗空间上的一致性。其余方向的谱和非正规性仍会影响 FGMRES。

预计算 \(L=A^TZ,\ F_c=BAZ,\ R=F_c-ZE^{-1}L^TF_c\)。展开上式，给定右端 \(b\)，有

\[
y=Bb,\qquad m=Z^Tb,\quad t=L^Ty,\qquad
Mb=y+ZE^{-1}(m-t)-RE^{-1}m.
\]

这允许将两个矩同时在拥有的行上相加，一次合并归约只传输 \(2k\) 个标量，\(k\) 为基列数。这里仅计新增粗校正的通信，基础预条件器内部通信另计。每次应用无需另做大矩阵乘法。预存 \(Z,L,R\) 和小矩阵分解需约 \(3nk+k^2\) 个标量。分解随当前代更新。若 \(B\) 使用依赖右端的迭代停止、非线性截断或热启动，展开不再保证等价。缺秩或病态时必须明确拒绝或重选基。

## 源码与并行边界

以提交 4f5d3a7edd35d518c98dfd3151c69c3507620bf9 为准。推导直接来自这些表达式，未引用外部算例。

- src/physics/fsi/assembly.cpp 的单元分派进入 src/physics/solid_element.cpp 的 solid_element 和 assemble_solid_tangent。src/physics/hyperelastic.cpp 的 evaluate_piola 共用材料运动学。公开的稠密响应仍供材料输出及对照。
- src/physics/fsi_element.cpp 的 fsi_element 经 fluid_ale_residual 调用 include/eonsim/fluid_residual.hpp。速度和网格位移使用 24 个导数方向，压力列独立组装。
- src/algebra/preconditioner/pc_workspace.cpp 的 NodalSchur::update_inverse 调用 invert_small。节点分组、跨进程一致性检查及错误处理保持原状。
- docs/research/reproductions/balanced_projection.py 只检验代数关系。未接入 PETSc。前三项使用单元或节点的局部临时量，不改变边界条件、状态提交、KSP/SNES 停止条件和失败回滚逻辑。

## 验证证据

在 Windows x64 上用 MSVC 19.35 和 Clang 15，C++17、/O2、/fp:precise 分别编译局部核。以下为实际检查的摘要，未运行时间步或 MPI。

| 测试或命令 | 结果 |
|---|---|
| tests/verify_solid_element.cpp 无参数 | 7,776 个条目对照稠密收缩，最大缩放误差 3.07×10⁻¹⁵，精确对称 |
| tests/verify_hyperelastic_element.cpp 无参数 | 能量、应力、切线及牵引映射通过 |
| tests/verify_fluid_element.cpp 无参数 | 16 组独立积分和方向导数通过，另核对两列稳定系数导数 |
| python docs/research/reproductions/balanced_projection.py | 48 组代数恒等式验证，算子最大相对偏差 4.05×10⁻¹⁶，4 组相关列拒绝 |

固体误差用绝对误差除以 \(1+h V_0\sum_{JL}|g_{aJ} A_{iJkL} g_{bL}|+m_{ab}\)。Python 程序将行在内存中切分，包含空片和非对称矩阵。没有测量真实归约延迟。

## 性能证据与待审问题

以上运算计数不提供墙钟加速比。后续评审需检查编译器向量化、不同 MPI 划分下的真残差及物理量、预条件器更新与迭代总成本。粗空间原型还需确定候选基的来源、基础预条件器线性条件和失效时的处理方式。

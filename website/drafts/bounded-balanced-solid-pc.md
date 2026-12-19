---
title: "结构块双侧粗校正与有界误差空间"
description: "在单体 FSI 的结构子块中筛选刚体和慢衰减方向，说明直接与合并归约实现的条件及验证边界。"
contentStatus: draft
algorithm: "Two-sided balanced correction with bounded block error enrichment"
sourceReferences: ["7acdc704ec3269c77b252d76591aee01415a7869", "4f5d3a7edd35d518c98dfd3151c69c3507620bf9"]
eonsimCommit: "7acdc704ec3269c77b252d76591aee01415a7869"
---

# 结构块双侧粗校正与有界误差空间

## 1　问题与接口

单体 FSI 的结构子块包含约束和界面消元后保留的独立结构自由度。令 \(A\) 为本次预条件器构造所见的结构主块，\(b\) 为子块右端，\(B\) 为一次基础预条件器作用。结构子块采用与原离散一致的力和速度增量单位。矩阵及向量均为实双精度。外层仍解原始耦合系统，压力、流体速度和网格的子块配置不变。

在 physics 分块中指定 -pc_plan_solid_modes balanced。结构子求解器固定为 PREONLY 和 PCSHELL，默认基础为 hypre BoomerAMG，也可选 Jacobi。外层采用右预条件 FGMRES 或 PIPEFGMRES。旧的 rigid、aggregate 和 rigid_ras 路径继续独立存在。此功能默认关闭。

## 2　理论推导

取 \(Z\in\mathbb R^{n\times k}\) 满列秩，\(E=Z^TAZ\) 可逆，\(Q=ZE^{-1}Z^T\)。令

\[
M=Q+(I-QA)B(I-AQ).
\]

由 \(QAZ=Z,\ Z^TAQ=Z^T\)，得 \(Q A Q=Q\)。对固定线性 \(B\)，因此有

\[
MAZ=Z,\qquad Z^TAM=Z^T,\qquad
I-AM=(I-AQ)(I-AB)(I-AQ).
\]

最后一个恒等式针对右预条件残差。若 \(b\) 属于 \(AZ\) 的值域，一次该结构校正便恢复其对应的结构方向。它没有消除流体与结构之间的全部耦合。

当 \(A\) 对称正定时，令 \(H=A^{1/2}QA^{1/2}\)，其为正交投影。代入定义得

\[
I-A^{1/2}MA^{1/2}
=(I-H)(I-A^{1/2}BA^{1/2})(I-H).
\]

在固定 \(A,B\) 且子空间嵌套时，右侧算子二范数随子空间扩充不会增加。证明只需在较小子空间的式子两端再乘较大子空间的补投影，其范数至多为 1。这个界只适用于上述结构块和范数。一般非对称情形投影可能是斜投影，整体 FGMRES 的迭代数也不受此单调性保证。

## 3　有界粗空间如何选择

1. 在结构参考坐标上形成三个平移和三个转动候选。根据独立自由度投影，执行两遍正交化并剔除零向量和相关列。初始跨度不能超过给定预算。
2. 从最新接受的向量组 \(Z_j\) 构造 \(W_j=(I-BA)Z_j\)。每一层最多六个候选。去掉已有空间分量后，剩余长度给出基础预条件器未消除且尚未被粗空间表示的分量大小。
3. 每轮选剩余二范数最大的一列并归一化，对其他候选做两遍投影。剩余长度不超过 \(10^{-12}\max(1,\|w_{\rm raw}\|_2)\) 时丢弃该列。阈值只用于粗空间筛选。误差传播的有限层展开不等价于计算完整特征向量。
4. 达到列数上限、层数上限、无独立新列或只差一列便填满结构块时停止。设独立初始列数为 \(r\)，层数为 \(d\)，则 \(k\le \min(k_{\max},n-1,r(1+d))\)。预算与 MPI 进程数无关，基础 AMG 算子本身仍可能随分区变化。

## 4　两条应用路径

**直接组合**　存储 \(Z,AZ,L=A^TZ\)。先求 \(c=E^{-1}Z^Tb\)，再求 \(y=B(b-AZc)\)。输出 \(y+Z(c-E^{-1}L^Ty)\)。两组矩依次依赖，适合无法确定 \(B\) 线性的场合。对依赖右端的基础方法，该表达式表示逐步组合，线性算子恒等式需要另行核验。

**合并归约**　固定线性 \(B\) 下，构造时复用 \(F=BAZ\)，保留 \(R=F-ZE^{-1}L^TF\)。应用时

\[
y=Bb,\quad m=Z^Tb,\quad t=L^Ty,\quad
Mb=y+ZE^{-1}(m-t)-RE^{-1}m.
\]

两组矩与一个错误状态合并为一次全局求和。长向量点积只读取当前进程拥有的行，使用补偿求和。每次应用调用一次基础 PC，附加校正无需大矩阵乘法。归约计数仅覆盖附加校正，基础 PC 与外层正交化的通信另计。使用 \(A^TZ\) 保留非对称项。

## 5　PETSc 生命周期与开销

结构叶按当前分区拥有长向量。粗矩阵在各进程上以相同列主序存储，局部带主元 LU 求解。以逐列求解求得 \(\|E^{-1}\|_1\) 的估计，拒绝奇异、非有限或 \(\kappa_1(E)>10^{10}\) 的粗算子。每次数值 setup 先将旧状态标为不可用，刷新基础 PC、误差模态、投影和 LU，成功后才允许再次应用。结构行布局变化需要重建计划。

主要常驻开销为每个进程约 \(3n_{\rm local}k\) 个双精度数和 \(O(k^2)\) 小矩阵空间，另有工作向量与基础 PC 的内存。构造使用分批的点积和范数归约。在合并路径每个保留方向需要一次 \(A\)、一次 \(A^T\) 和一次 \(B\) 作用。每次应用的附加代价约为 \(O(n_{\rm local}k+k^2)\)。应同时评估 setup 的摊销和迭代次数。

## 6　实现与参数

提交 7acdc704ec3269c77b252d76591aee01415a7869 包含以下实现。

- src/algebra/preconditioner/pc_options.cpp 负责模式、参数一致性、基础预条件器限制和外层方法检查。
- src/algebra/pc_plan.cpp 按原有语义从结构块读取候选方向。src/algebra/preconditioner/pc_factory.cpp 中的 configure_solid_balanced 绑定 PETSc shell。
- src/algebra/preconditioner/solid_balanced.hpp 实现 State::build、factor、moments 及 setup、apply 和 destroy。源自 4f5d3a7 的独立公式见 docs/research/reproductions/balanced_projection.py。
- tests/verify_pc_plan.cpp 中的 verify_balanced_solid 覆盖直接与合并路径、非对称矩阵、退化初始候选、矩阵更新、空拥有者和错误配置。该检查已编译，尚未执行。

以未设置外层前缀的物理分块为例，结构基础选项放在 -fieldsplit_solid_balanced_ 下。外层结构 PC 保留 shell 类型。以下是新增开关的默认取值，只有在 balanced 模式启用后生效。

| 后缀 | 默认 | 约束 |
|---|---|---|
| max_modes | 12 | 1 至 24 且能容纳所有独立刚体方向 |
| degree | 2 | 0 至 3，0 仅使用刚体空间 |
| packed | true | 合并路径要求固定线性基础作用 |
| pc_type | hypre | boomeramg 或选用 jacobi |

合并路径的 BoomerAMG 只允许固定一次循环，内部 tol 为 0。该值用于固定预条件器工作量，不改变外层线性和非线性收敛判据。-pc_plan_report true 记录 setup 代号、基础类型、路径、实际维数、预算、层数上限和条件数。

## 7　验证与评审边界

**独立代数验证**　执行 python docs/research/reproductions/balanced_projection.py。NumPy 2.5.3 在内存中按行切片，初始 48 组检查的最大算子偏差为 4.05×10⁻¹⁶。新增 256 组覆盖不同上限、层数、空分片、矩阵更新及非对称性。最大算子偏差为 6.34×10⁻¹⁶，右预条件残差投影恒等式最大偏差为 3.04×10⁻¹⁵。误差以 Frobenius 范数除以参考范数与 1 中的较大者。SVD 用于独立参考的初始空间提取，实际 C++ 使用分布式正交化。

**编译验证**　GCC 11.5、Open MPI 4.1.8、PETSc 3.23.7 含 hypre，C++17。受影响对象编译后与已有核心库增量链接，主程序和 verify_pc_plan 均链接成功。未执行 PETSc 回调、MPI 回归或物理算例。

**待审问题**　单独验证刚体方向、误差传播一层和两层的边际收益。检查基础 AMG 对线性假设的符合程度、不同布局下的实际维数与粗条件数、外层真残差及整体求解时间。尚无实际迭代数或性能证据。

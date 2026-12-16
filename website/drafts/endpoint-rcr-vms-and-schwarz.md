---
title: "步末 RCR、残差 VMS 与结构块的迭代成本"
description: "给出固定出口的解析阻抗、流体压力列的一致线性化，以及通过真残量核验的结构块和 Krylov 对照。"
contentStatus: draft
benchmark: "Private transient Tet4 problems, 299930 and 2371026 unknowns, one CPU node"
sourceReference: "EONSim include/eonsim/fsi.hpp, src/physics/fsi_element.cpp, src/algebra/linear/linear_callbacks.cpp and src/algebra/preconditioner/solid_balanced.hpp"
eonsimCommit: "de0e4520553635e6ba8f2c88ae29ad32d4171fef"
---

# 步末 RCR、残差 VMS 与结构块的迭代成本

## 固定出口的离散关系

广义 α 阶段流量为 \(Q_s\)，令 \(a=\alpha_f\)。固定平面上 \(Q_1=Q_0+(Q_s-Q_0)/a\)。假设步内流量线性变化、远端压力 \(P_d\) 为常量，对电容方程 \(C\dot P_c=Q-(P_c-P_d)/R_d\) 做积分。取 \(z=\Delta t/(R_dC)\)，\(b=1-e^{-z}\)，\(w=1-b/z\)，得到

\[
 P_{c1}=P_{c0}+b(P_d-P_{c0})+R_d[(b-w)Q_0+wQ_1],\qquad P_1=P_{c1}+R_pQ_1 .
\]

因此步末牵引对阶段流量的导数为 \((R_p+R_dw)/a\)。小步长下计算 \(b\) 用 expm1，计算 \(w\) 用至四阶的级数。每次试步从已接受速度重算所有出口的 \(Q_0\)，只做一次向量归约。检查点区分两种闭合。启用后阶段施加压力列记录实际使用的步末牵引，阶段电容诊断按部分步长积分，末端速率由电容方程求得。

在弹性 generalized_alpha 配置内使用下列 fsi 片段。仍需定义固定 RCR 端口及材料、网格与时间步参数。

~~~json
{
  "svfsi_time_integration": true,
  "rcr_integration": "endpoint_linear",
  "stabilization_model": "svfsi_vms"
}
~~~

原模型仍为默认。两个选项可以分开使用。运动端口、时变远端压力不在步末公式适用范围内，历史灵敏度和弱式导出尚未支持这两个新选项。

## 为什么需要压力方向的完整切线

在常黏度、仿射 P1 四面体上，单元内黏性应力散度为零。每个四点积分位置上按 ALE 相对速度计算动量强残量和细尺度速度 \(u'=-\tau_M r_M\)。动量含 \((u'\cdot\nabla)u\)、交叉应力、细尺度自对流和细尺度方向稳定项。连续性含 \(-\nabla q\cdot u'\)。参考单纯形度量由前三个形函数梯度构造，第四个顶点为原点。跨求解器比对需保持局部顶点顺序，不能把这种度量当成正四面体度量。

压力梯度进入 \(u'\)，使细尺度应力对压力非线性。该分支对全部 28 个自由度做自动微分，保留 ALE 几何导数。常规模型沿用原有的压缩切线。缓存动作在 VMS 下分配完整单元矩阵，额外约 6272 字节每单元。大规模测试使用组装矩阵，尚未测试 VMS 稠密缓存的规模上限。

## 双侧校正和残量检查

令 \(E=Z^TAZ,\ Q=ZE^{-1}Z^T\)，双侧算子为 \(Q+(I-QA)B(I-AQ)\)。固定局部 LU 使重叠 Schwarz 动作可线性展开。预存 \(A^TZ\) 及 \((I-QA)BAZ\)，把两组矩归并到一次全局归约，再合并两个方向组的向量更新。刚体种子经 \(I-BA\) 扩充，保留现有的秩筛选、条件数检查和 24 维上限。该实现支持非对称块。下列参数用于已有 physics 预条件器中的结构叶节点，替代原结构叶的 PC 选项。

~~~text
-pc_plan_solid_modes balanced
-fieldsplit_solid_balanced_pc_type asm
-fieldsplit_solid_balanced_pc_asm_overlap 3
-fieldsplit_solid_balanced_sub_ksp_type preonly
-fieldsplit_solid_balanced_sub_pc_type lu
-fieldsplit_solid_balanced_sub_pc_factor_mat_solver_type mumps
-fieldsplit_solid_balanced_max_modes 12
-fieldsplit_solid_balanced_degree 1
~~~

右预条件、非缩放的组装系统可为 gmres、lgmres、dgmres 和 hpddm 同时启用 `-nonlinear_true_residual true` 和 `-nonlinear_verify_postsolve true`。在 SNES 接受修正前检查 \(\|b-Ax\|_2\le\max(a_{\rm tol},r_{\rm tol}\|b\|_2)\)。HPDDM 另可用 `-nonlinear_postsolve_refine true`，超限时用共享 PC 的独立双精度 FGMRES 修正一次，只使用原预算的剩余迭代并再次核验。总迭代包含额外修正。原有 FGMRES 和 PIPEFGMRES 保留迭代中核验。

## 证据与限制

在 PETSc 3.23.7、Open MPI 4.1.8、GCC 11.5，双精度 Release 环境运行 verify_solid_element、verify_fsi_element 和 mpirun -np N verify_pc_plan -skip_petscrc，N 为 1、2、4。新增四点核的全部切线列与独立方向动作、缓存动作及有限差分核对。两进程小管四步与中断续算的 49 个历史量和 17 个压力面量一致，改用阶段闭合的重启被拒绝。对应本地受控证据为 fix5.out、pct.out 和 tube6.out。Python 配置结构六项测试通过。

单节点 AMD EPYC 7763，128 个 MPI 进程，单线程，外层相对容差 1e-9，绝对容差 1e-12，非线性容差 1e-6 与 1e-10。墙钟从 MPI 启动到退出，包含逐步场输出，排除分区、排队和独立后处理。小问题十步的结构全局 LU 用 891 次迭代和 29.83 秒。三层重叠与子域 Cholesky 用 1081 次和约 19.55 秒。三层重叠与子域 LU 加 12 维双侧校正用 1080 次和 20.93 秒。细小时间差不能据此排序。大问题冷启动三步把重启长度由 90 缩到 64，迭代从 638 降至 600，时间从 59.35 降至 53.23 秒。进一步接入 18 维双侧粗校正后为 583 次和 53.32 秒，迭代节省尚未转化为额外墙钟收益。仅为短窗观察，需在长期仿真中重测。算例专用入口、初场和材料适配、原始网格、日志均留在私有工作区。见受控证据 runs.csv、steps.csv 和 fields.csv。

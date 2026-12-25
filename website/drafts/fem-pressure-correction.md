---
title: "有限元压力校正怎样与全耦合解对照"
description: "从同一稳定化切线得到 PISO、SIMPLE 与三种投影法，区分迭代误差与分裂误差。"
contentStatus: draft
algorithm: "FEM-PISO / SIMPLE / Chorin / IPCS / RIPCS"
sourceReferences: ["include/eonsim/fluid_pressure_correction.hpp", "include/eonsim/fluid_projection.hpp", "tests/verify_fluid_pressure_time.py"]
eonsimCommit: "5154235c467ebcc73fdf6b6d470c85dbae107df2"
date: "2026-12-22"
---

# 有限元压力校正怎样与全耦合解对照

一次压力求解的残量已经很小，为什么出口压降还与全耦合解有差距？对固定网格、不可压、等阶低阶有限元，先看收敛检查针对哪一组方程，再看时间步和离散算子。

## 从一个块方程得到两类算法

设速度 $u$ 的单位为 m/s，压力 $p$ 为 Pa，密度 $\rho$ 为 kg/m³，动力黏度 $\mu$ 为 Pa·s。记装配残量为 $(r_u,r_p)$。在已施加边界值的场上，取其自由行列导数

$$
J=\begin{bmatrix} A&G\\ B&C\end{bmatrix}.
$$

这里 $G$ 是动量行对压力的导数，$B$ 是连续性行对速度的导数。SUPG 和 PSPG 也参与求导，故不能直接代换 $G=-B^T$ 或丢弃 $C$。设未校正的速度增量为 $v$，用 $v-HG\phi$ 更新速度、用 $\phi$ 更新压力，代入线性化连续性方程，可得

$$
(C-BHG)\phi=-r_p-Bv.
$$

**迭代求解原方程。** 先求 $Av=-r_u$，取 $H=\operatorname{diag}(A)^{-1}$。SIMPLE 做一次上述校正，速度使用完整校正，压力增量乘松弛因子。PISO 在冻结的切线上继续校正。已累计速度、压力增量为 $d_u,d_p$ 时，将 $-H(r_u+Ad_u+Gd_p)$ 加到 $d_u$，以 $-r_p-Bd_u-Cd_p$ 为右端再求压力。一次外迭代只做一次动量求解。默认用六个压力增量差分方向进行重启 Anderson 加速，速度和压力采用同一组仿射系数。最终重新装配原方程并逐字段验收。

**投影推进时间。** 先在给定压力下迭代到预测动量方程收敛。在预测场 $u^*$ 上重算 $r_p,B,C,G$，此时上式中的 $v=0$。取 $H=M^{-1}$，其中 $M_{ij}=\int N_i N_j\rho/\Delta t_{eff}\,dV$，时间系数来自当前 BE 或变步 BDF2。只求一次压力方程。Chorin 清除旧压力梯度，IPCS 在旧压力上累加 $\phi$。RIPCS 还从压力中减去

$$
z_i=\frac{\int N_i\mu\,\nabla\cdot u^*\,dV}{\int N_i\,dV}.
$$

旋转项不再用于本步速度修正。这里选用上述标准黏度项，未额外抵消对称应力或 grad-div 产生的全部梯度项。预测动量与冻结投影方程都收敛时，校正后的完整动量仍可有非零残量。输出分别记录 `stage_residual` 与 `unsplit_residual`。

## 实现与边界

`5154235` 的 `src/physics/fluid.cpp` 组织步骤，`src/algebra/nonlinear_system.cpp` 的 `solve_blocks` 复用全耦合装配、跨进程同步和字段验收。每个时间步尝试使用独立工作场，成功后才推进历史。规定速度对应齐次增量，闭域对旧压力和旋转项逐域平移以保持基准。自然牵引保留在预测方程中。

`include/eonsim/fluid_pressure_correction.hpp` 用各进程拥有的行号提取分块。投影通过 PETSc 的 Schur 作用求解质量子问题，避免显式形成稠密逆。`include/eonsim/fluid_projection.hpp` 对本地单元积分，经 PETSc 归并远端行。集中质量构成稀疏压力预条件，旋转项采用节点加权平均。压力矩阵乘积会扩大稀疏图，多次质量求解也有成本。此处没有性能或扩展性结论。

## 两个验证问题

在 PETSc 3.23.7 Release 下运行下列命令。测试程序、网格生成及输入见 `tests/verify_generic_fluid.py`、`tests/verify_fluid_pressure_time.py` 与 `tests/verify_fluid.py`。数值选测明细见[会话记录](../../docs/development/CODEX_SESSION_LOG.md)。

```bash
ctest --test-dir build/release -V -R '^(generic_fluid_verification|fluid_pressure_time|fluid_verification)$'
```

1. **出口速度未知时，迭代解是否回到全耦合解？** 每边八等分，牵引出口，首步 0.05 s，速度入口线性爬升。Tet4 和混合网格的 PISO 分别用 16、15 次外迭代，SIMPLE 用 20、22 次。四组对照的最大节点速度差小于 $1.01\times10^{-11}$，最大压力差小于 $6.61\times10^{-10}$。关闭加速时两个网格的 PISO 都发散。迭代上限到达时应报失败，不能把最后一次修正当作收敛解。
2. **压力驱动时，缩小时间步能否减小分裂误差？** 单位立方体侧面滑移，正弦压力驱动，比较同一末时刻 0.407 s 下各自 BE 递推解的最大节点误差。每列使用独立的时间步参考。原始输出在 `build/release/fluid_pressure_time/run-*/summary.json`。

| 算法 | 速度误差，0.037 s | 速度误差，0.004625 s | 压力误差，0.037 s | 压力误差，0.004625 s |
| --- | ---: | ---: | ---: | ---: |
| Chorin | 6.51e-4 | 1.67e-4 | 1.73e-2 | 7.10e-3 |
| IPCS | 4.15e-3 | 1.47e-4 | 8.51e-2 | 7.29e-3 |
| RIPCS | 5.38e-3 | 1.30e-4 | 6.10e-2 | 4.91e-3 |

早期版本的 Chorin 投影直接使用集中质量逆，预测却用一致质量。缩步后速度误差从 4.74e-3 增到 7.56e-3。改成一致质量投影后，三法在四级时间步上的速度和压力误差都逐级下降。这个实验只检验给定问题的分裂误差，不能据此推断通用时间阶或某个算法总是更准。

## 复核与延伸阅读

可在 `cases/fluid/piso.yaml` 上分别改变时间步、黏度比和出口条件，观察体积散度、净流量和压力误差是否同时改善。变黏度界面上的旋转更新、高雷诺数和多节点成本仍需独立验证。

- [PETSc MatCreateSchurComplement](https://petsc.org/release/manualpages/KSP/MatCreateSchurComplement/) 的 Notes 给出虚拟 Schur 算子的符号约定。
- [PETSc MatZeroRowsColumns](https://petsc.org/release/manualpages/Mat/MatZeroRowsColumns/) 的参数及 Notes 说明约束列消元和跨进程参与要求。
- Guermond、Minev、Shen，[An overview of projection methods for incompressible flows](https://doi.org/10.1016/j.cma.2005.10.010)，压力校正方法一节。本文的稳定化分块和离散边界以代码和上述推导为准。

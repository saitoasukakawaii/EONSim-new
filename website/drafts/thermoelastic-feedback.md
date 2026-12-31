---
title: "如何验证热弹性双向耦合"
description: "从绝热升温、压缩和非均匀传热验证位移与温度的两个交叉导数。"
contentStatus: draft
algorithm: "Linear thermoelasticity, backward Euler"
sourceReferences: ["include/eonsim/thermoelastic_element.hpp", "src/physics/thermoelastic.cpp", "tests/verify_thermoelastic.py"]
eonsimCommit: "59bba324a5b1c7013703cfe915f0a9fb382c0757"
date: "2026-12-26"
---

# 如何验证热弹性双向耦合

均匀升温后的自由膨胀能验证热应变的方向，却无法单独验证力学变形对温度的反馈。开发热弹性有限元时，可先在绝热体上规定热源，再独立施加压力，最后检查非均匀温度场。

## 为什么两个交叉块的符号相反

在无应力绝对温度 $T_0$ 附近，取小应变 $\varepsilon=\mathrm{sym}\nabla u$、温差 $\theta=T-T_0$ 和 $\beta=(3\lambda+2\mu)\alpha$。$\alpha$ 为线膨胀系数，$\lambda,\mu$ 为拉梅常数。各向同性材料的应力与体积熵增量可由同一自由能中的 $-\beta\theta\,\mathrm{tr}\varepsilon$ 项得到。力学平衡忽略惯性，热平衡采用定应变体积热容 $c_\varepsilon$，单位为 J/(m³·K)。

$$
\sigma=2\mu\varepsilon+(\lambda\,\mathrm{div}\,u-\beta\theta)I,
\qquad
c_\varepsilon\dot\theta+T_0\beta\,\mathrm{div}\,\dot u-\nabla\cdot(k\nabla\theta)=Q.
$$

令 $G_{ai,b}=\int_\Omega \beta\,\partial_iN_a N_b\,dV$。用后向欧拉离散，在施加约束之前得到

$$
J=\begin{bmatrix}
K_u & -G\\
(T_0/\Delta t)G^T & M_c/\Delta t+K_k+H
\end{bmatrix}.
$$

其中 $M_c$ 为一致热容矩阵，$K_k$ 为热传导矩阵，$H$ 为对流换热面矩阵。稳态去掉两个含时间导数的项。Tet4 上常应变只需常梯度，热容项中的形函数乘积是二次多项式，需要相应精度的求积。

## 三个独立检查

1. 均匀无应力膨胀时 $\mathrm{div}\,u=3\alpha\theta$。绝热体加热的有效体积热容为 $c_\varepsilon+3T_0\beta\alpha$。示例中该值由 7 增至 7.864 J/(m³·K)，输入 15.728 J/m³ 恰好升温 2 K。
2. 绝热、无热源、均匀压缩时，设三个主应变都为 $e$，则 $c_\varepsilon\theta=-3T_0\beta e$。正膨胀系数材料压缩升温。保持压力不变后，下一步不应重复累积这一温升。
3. 侧向受限、轴向自由的规则 Hex8 板中，每层轴向应变由层平均温差决定。对厚度为 $l$、截面积为 1 的一层消去该应变，热容矩阵多出 $lT_0\beta^2/(4(\lambda+2\mu))$ 乘以全 1 的二阶方阵。按两层板的三个温度节点独立消元，就能检查三维程序是否把层平均量误作节点量。

## 实现与验证

提交 `59bba32` 中，`thermoelastic_element<T>` 逐积分点装配四个块。`solve_thermoelastic` 按节点交错排列三个平移分量和一个温差分量。面所属进程装配边界贡献，节点所属进程合并相交面的约束。热与力共同收敛且绝对温度有效后，下一步才读取新历史。使用 `-block_pc` 时，预条件器按 `structure`、`temperature` 分组，完整残量仍含交叉块。

按[算例说明](../../cases/thermoelastic/README.md)构建后执行 `ctest --test-dir build/release -R '^thermoelastic_' --output-on-failure`。本地 GCC 14.2、PETSc 3.22.5、Open MPI 5.0.7 的 Release 构建通过三项测试。`tests/verify_thermoelastic.py` 保存 `slab.vtu` 与 `slab-mpi_rank*.vtu`，并以独立递推计算温度、位移、应力和热流。双进程分块 FGMRES 与串行 LU 在该小例的温度差小于 $10^{-9}$ K。这里没有多节点性能数据。

限于常系数、小应变和准静态平衡。检验时可将线膨胀系数设为零，观察均匀升温斜率和绝热压缩温升如何变化。复核其他材料时，先确认输入热容的约束条件和单位，再决定能否使用相同的反馈项。

## 参考

[COMET-FEniCS，Thermo-elastic evolution problem，Variational formulation and time discretization](https://comet-fenics.readthedocs.io/en/latest/demo/thermoelasticity/thermoelasticity_transient.html#variational-formulation-and-time-discretization) 给出线性化熵关系及隐式热平衡。本文将其耦合系数记为 $\beta$，热容已含密度，并加入体热源和对流边界。

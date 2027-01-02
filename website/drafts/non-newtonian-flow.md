---
title: "三维广义牛顿流体的应力、稳定化与 ALE 切线"
description: "从剪切率与参数单位出发，在纯流体和动网格流固耦合中核对 Carreau–Yasuda 和截断 Casson。"
contentStatus: draft
algorithm: "Generalized Newtonian flow"
sourceReferences:
  - "https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/FLUID.f#L1690-L1739"
  - "https://simvascular.github.io/documentation/multi_physics.html"
eonsimCommit: "759b5a0bfc94b1e1162089c88c24cd1a81485682"
---

# 三维广义牛顿流体的应力、稳定化与 ALE 切线

## 1. 输入与适用范围

面向维护流体积分核和血流算例的开发者。目标是用相同的物理剪切率定义得到应力、稳定化强残量和 Newton 切线，并能区分本构校核、单元验证和跨求解器对照。模型假定不可压缩、各向同性、瞬时响应，不含黏弹性记忆或触变。

在现有 `fluid`、`fluid.regions[]` 或 `fsi` 节点中替换 `viscosity`。下面两组参数从上游测试按 CGS 转 SI，用于复现实验。它们未经个体血液数据标定。

```yaml
viscosity: {model: carreau_yasuda, mu0: 0.022, mu_inf: 0.0022, lambda: 0.11, a: 0.644, n: 0.392}
```

```yaml
viscosity: {model: casson, asymptotic_viscosity: 0.12500483590645603, yield_stress: 0.07210941748481955, shear_threshold: 0.5}
```

常黏度可沿用 `viscosity: 0.004`。纯流体选择 `coupling: monolithic`，通过带标签的 `boundaries` 给定边界条件。若使用分区材料，在每个分区指定黏度。全局非牛顿模型与分区材料并存会被拒绝。分区之间允许本构不同，体内梯度按单元计算，界面应力传递依赖弱式。

## 2. 剪切率与参数

令 $G=\\nabla_x u$、$S=G+G^T$，则 $D=S/2$，剪切率 $g=\\sqrt{S:S/2}$，黏性应力 $\\sigma_v=\\mu(g)S$。物理速度 $u$ 给出形变，网格速度 $w$ 进入对流项 $u-w$。刚体旋转的 $S$ 为零，简单剪切 $u=(s y,0,0)$ 给出 $g=|s|$。

Carreau–Yasuda 采用

$$
\\mu=\\mu_\\infty+(\\mu_0-\\mu_\\infty)[1+(\\lambda g)^a]^{(n-1)/a}.
$$

$\\mu_0\\ge\\mu_\\infty>0$，单位 Pa·s。$\\lambda\\ge0$ 的单位为 s，$a>0$、$0<n\\le1$ 为无量纲参数。$n=1$ 或 $\\lambda=0$ 退化到 $\\mu_0$。

截断 Casson 采用

$$
 t=B/\\sqrt{\\max(g,g_c)},\\quad \\mu=(A+t)^2.
$$

`asymptotic_viscosity` 是 $A$，单位为 $\\sqrt{\\mathrm{Pa}\\,\\mathrm{s}}$。`yield_stress` 是 $B$，单位为 $\\sqrt{\\mathrm{Pa}}$。若原始数据给的是高剪切黏度和屈服应力，先分别开平方。两项由 CGS 转 SI 均乘 $\\sqrt{0.1}$。默认 $g_c=0.5$ s⁻¹，必须为正。截断产生有限黏度平台，不能据此判定存在理想刚性塞区。

## 3. 积分与线性化

在当前构形计算速度梯度。每次残量调用重新评价黏度，按相同试探状态更新弱式、PSPG/SUPG 或 VMS 的强残量。用户指定的固定稳定化时间尺度按原约定使用。自动冻结的体积型稳定化用已接受状态的表观黏度，映射单元取体积加权均值。动态度量型稳定化对当前黏度同步求导。收敛前不提交新的物理时间状态。

当 $g>0$ 时，

$$
 \\delta g=(S:\\delta G)/g,\\qquad
 \\delta\\sigma_v=\\mu(\\delta G+\\delta G^T)+\\mu'\\delta g\\,S.
$$

在 $g=0$ 采用 $\\mu(0)\\delta S$。当 $0<a<1$ 时 CY 的标量导数可能发散，零点不能直接除以 $g$。Casson 在 $g>g_c$ 取 $\\mu'=-t(A+t)/g$，在平台和截断点取平台侧导数零。这里直接微分黏度公式，不照搬旧 Fortran 的 `mu_x` 中间量。截断点两侧的导数不同，跨点中心差分不适合作为单侧切线真值。

Tet4 单元内部的速度 Hessian 为零。对扭曲的 Hex8、Prism6 和 Pyramid5，令 $H_{ikj}=\\partial_j\\partial_k u_i$，需要保留

$$
 (\\nabla\\cdot\\sigma_v)_i
 =\\mu\\sum_j(H_{ijj}+H_{jij})+\\sum_j S_{ij}\\partial_j\\mu,
 \\qquad \\partial_j\\mu=\\frac{\\mu'}{g}\\sum_{ik} S_{ik}H_{ikj}.
$$

后项的线性化用到 $\\mu''$。零剪切处取黏度梯度贡献为零的分支，非光滑处不主张经典二阶可导。ALE 方向导数还包括物理 Hessian 的两个逆映射因子、积分权重与测试梯度。映射单元装配逐列调用方向导数，直接及缓存 Jv 采用相同表达式。

## 4. 代码与并行边界

对应 [759b5a0b](https://github.com/saitoasukakawaii/EONSim-new/commit/759b5a0bfc94b1e1162089c88c24cd1a81485682)。

| 环节 | 入口 | 核查重点 |
|---|---|---|
| 参数 | `src/core/config.cpp` 的 `read_viscosity`，`include/eonsim/rheology.hpp` | 参数有效性、平台和高剪切极限 |
| 固定网格 | `include/eonsim/fluid_residual.hpp`，`src/physics/fluid_element.cpp` | 物理剪切率、强残量、全列导数 |
| Tet4 ALE | `src/physics/fsi_element.cpp`，`fsi/volume_laws.hpp`，`fsi/vms_pack4.hpp` | 动态稳定化、历史偏导、批量动作 |
| 映射 ALE | `src/physics/fsi/mapped_law.hpp`，`mapped_element.cpp` | 几何导数、降低预条件开销时保留的列 |
| 输出与重启 | `src/physics/fsi/boundary.cpp`、`fsi/state.cpp`、`src/physics/fluid.cpp` | 压力面法向应力和重启材料签名 |

不增加全局未知量。分区按原来的 owned/ghost 自由度组装。非恒定本构参数进入各进程的一致性检查与重启签名，标量黏度保留历史签名。压力面诊断按当前局部黏度计算法向应力。

## 5. 验证证据与复现

本地 GCC 14.2，C++17。纯流体单元直接编译，FSI 从现有测试中提取无 PETSc 依赖的部分链接实际计算核。下表记录本地观察值，未用生产病例推断精度。

| 试验 | 结果 |
|---|---|
| 上游参数，$g=1$ s⁻¹ | CY 为 0.01834425203456858 Pa·s，Casson 为 0.03885402889 Pa·s，另校核一、二阶导数 |
| Tet4、Hex8、Prism6、Pyramid5 纯流体 | 全列中心差分相对 Frobenius 误差最大约 $4.04\\times10^{-11}$ |
| 三类映射 ALE 单元 | 全列最大归一化误差 $7.96\\times10^{-10}$ 以内，装配与 Jv 差低于 $3\\times10^{-15}$ |
| Tet4 ALE | 标量与 SIMD 分别通过复步方向导数、常规与 VMS 稳定化、历史和简化预条件矩阵检查 |
| 旋转剪切通道 | 64 节点、162 个 Tet4，独立稠密组装，两模型速度压力最大绝对误差均低于 $10^{-14}$ |

最小算例为斜置坐标系中的 $u'=s y'e_{x'}$、常压 $p$，出口牵引是 $\\mu(|s|)s e_{y'}-p e_{x'}$。改变流变参数时应同步改变解析牵引。集成版见 `tests/verify_tagged_fluid.py`，弹性壁的同高剪切极限对照见 `tests/verify_fsi_metric.py`。在已配置的 Release 构建目录运行以下检查，实际结果见该提交的 CI 和 `Testing/Temporary/LastTest.log`。

```sh
ctest --test-dir out --output-on-failure -R '^(fluid_element_jacobian|hex_fluid_element_jacobian|fsi_element_jacobian|fsi_mapped_jacobian|fluid_verification|tagged_fluid_verification|fsi_metric_stabilization)$'
```

## 6. 性能与限制

每个积分点增加常数阶标量计算。流变系数保存在配置对象中，单元只借用只读指针，空指针对应常黏度。独立调用单元核时，材料对象必须保持有效且不可变。本地 64 位 ABI 下，常规固定网格的材料表和时间参数表合并成 56 B/单元，原来两表合计 64 B/单元。仅比较结构体尺寸，不含额外 ALE 缓存和进程峰值内存。映射单元逐列求导也可能增加装配时间。尚无加速比、扩展效率或生产规模结论。

本版限定 CPU 单体求解。拒绝压力校正分裂、内置抛物线通道、非牛顿 CUDA 装配、PCD、仅支持常黏度的独立弱式导出与映射单元 SIMD 包。映射单元保留普通 Matrix-Free 与标量缓存路径。历史灵敏度观察器需要显式指定稳定化参数或选用当前度量型稳定化，自动冻结黏度的历史导数尚未接入。未验证与 svFSI 的整场一致性。建议用同网格、同入口、同时间步的脉动管分别比较流量、压降、壁面切应力与 Newton 迭代，单独报告时间积分和稳定化差异。

## 7. 资料与复核

- [svFSI FLUID.f 的 GETVISCOSITY](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/FLUID.f#L1690-L1739) 与[速度梯度处理](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/FLUID.f#L357-L390)。
- [svMultiPhysics 的 Carreau–Yasuda 算例](https://github.com/SimVascular/svMultiPhysics/blob/9baca56d0f7fcaf03ecb042254187481016738fd/tests/cases/fluid/carreau_yasuda/solver.xml) 和 [Casson 算例](https://github.com/SimVascular/svMultiPhysics/blob/9baca56d0f7fcaf03ecb042254187481016738fd/tests/cases/fluid/casson/solver.xml)。
- [SimVascular 多物理场输入说明](https://simvascular.github.io/documentation/multi_physics.html)，参见 Viscosity 模型参数。

复核练习是将 Casson 的 B 设为零，保持 A 不变，检查计算结果是否回到黏度为 A² 的牛顿解。另将网格运动改成刚体平移，在固定物理速度梯度下核查黏性应力。

---
title: "算法说明：仿射反应的非负支撑、定解与重启身份"
description: "从弱式推导静态仿射反应的逐点装配，说明几何非负性、全局 Neumann 定解与旧配置兼容的验证边界。"
contentStatus: draft
algorithm: "Static physical-XY affine reaction for P1/Q1/P2"
sourceReferences:
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/2a65ee6f806092f7306623921d86f12f79d5debc/src/physics/scalar_assembly.cpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/2a65ee6f806092f7306623921d86f12f79d5debc/tests/verify_scalar_affine_reaction.py"
eonsimCommit: "2a65ee6f806092f7306623921d86f12f79d5debc"
---

# 算法说明：仿射反应的非负支撑、定解与重启身份

学习目标：理解反应矩阵为何不带历史载荷、怎样检查实际单元非负性，以及如何在扩展配置时保留旧重启身份。适合了解有限元弱式与 MPI 分区的读者。本稿采用 algorithm-note 模板，保持未发布；理论推导、源码实现、本地验证和未测性能分别标明。

## 1. 问题定义

在固定连通二维域上求解 `c*u_dot-div(K*grad(u))+r*u=f`。K 是静态分区域 SPD 张量，c 是正有限的静态常量或仿射函数；本次扩展 `r(x,y)=r0+gx*x+gy*y`，要求实际单元支撑上 r≥0。坐标是物理 XY，gx、gy 的量纲是 r 除以长度，r 与 c/time 同量纲。采用 Tri3/P1、Quad4/Q1 或直边 Tri3/P2，区域声明完整替换默认函数。

## 2. 数学定义（理论）

对本质边界上为零的检验函数 v 分部积分，令外向梯度通量 `g=n·K·grad(u)`，得到

\[
\int_\Omega cv\dot u+\nabla v^T K\nabla u+rvu\,d\Omega
=\int_\Omega vf\,d\Omega+\int_{\Gamma_N}vg\,d\Gamma.
\]

反应项没有空间导数，因此不产生 `grad(r)` 或额外界面通量。共形场可跨越 r 的区域跳跃；弱式中各侧体积分足以表达该跳跃。Robin 项沿原约定另加，不改变本推导。

## 3. 算法步骤（实现）

1. 解析非负常量或严格 `{constant, gradient: [gx, gy]}`；检查有限系数、未知/重复键和二维区域别名。零梯度要求截距非负，非零梯度允许负截距。
2. 在既有 geometry 本地准备阶段，检查每个实际几何角点和积分点的 r 非负有限；按原 16 点顺序缓存 r。未使用默认值不在无支撑位置求值。
3. 所有 rank 同步本地错误后，再检查配置标签的全局存在性；全 Neumann 稳态候选归约实际 `any(r_q>0)`，据此选择是否保留常数零空间。
4. 每次试算共用 r_q 装配反应矩阵、MMS 与阶段诊断，局部贡献检查成功后才插入 PETSc。求解、时间接受与检查点发布沿用既有协议，输入、装配或线性求解失败不提交历史。

## 4. 关键推导（理论）

令 `M_c,ij=∫c*N_i*N_j`、`R_ij=∫r*N_i*N_j`，`q=effective_dt`。省略边界项后，时间映射得到

\[
A=K_h+M_c/q+R,\qquad b=f_h+(M_c/q)u_{\mathrm{reference}}.
\]

R 只乘当前 stage 未知量；若把 r 合入历史质量系数，就会额外引入 `R*u_reference`，改变原方程。BE、变步 BDF2 和 generalized-alpha 的 reference 仍由原时间映射构造，BDF2 保存 u，alpha 保存 u 的算法率。

对稳态齐次 Neumann 差解 w，能量为 `∫grad(w)^T*K*grad(w)+r*w²`。K 正定使零能量的 w 在连通域上为常数；当 `∫r>0` 时该常数必须为零。故 `r0=0` 或边界 r=0 不代表存在常数零空间。实际 r 全零时才保留旧载荷相容性检查和 FE 体积零均值规范；该推导不处理多个不连通分量。

仿射物理函数满足 `r(x(ξ))=ΣN_geometry,a(ξ)*r(x_a)`。Tri3/Q1 几何形函数非负且和为 1，因此角点非负覆盖整个单元。P2 的部分**场**形函数可为负，但它仍使用三顶点直边**几何**，不影响上述论证；这里也没有推导 P2 节点解的离散最大值原理。

## 5. 数据结构与并行映射（实现）

`ScalarReaction2D` 保存截距与两个梯度分量；`ScalarMaterialPlan::cell_reactions` 按本地单元原序保存定律，`ScalarAssemblyCell::reactions` 保存点值。没有新 DoF、全局场复制或积分点通信。角点/点值错误在已有 `local_stage` 同步，存在性及定解归约放在其外，防止单 rank 抛错后其他 rank 进入不同集合调用。

非零反应梯度启用 `scalar2d-affine-reaction-v1-` / `scalar-p2-affine-reaction-v1-`，优先于仿射容量域；完整记录 K、容量与反应的默认值和排序覆盖，c/r 均保存截距与梯度三元组。即使默认值未使用，也不能省略。全部反应梯度为零时保留 uniform/material/capacity/reaction/affine-capacity 五类旧域的相应空间前缀与参数次序；`+0/-0` 和名称/数字别名采用规范身份。

## 6. EONSim 实现

生产实现始于 `2ecfaec43ad14d0e794ff71c5d94362bef6244df`；本文源码与测试链接固定于已上传的 `2a65ee6f806092f7306623921d86f12f79d5debc`。

| 文件与入口 | 本次责任 |
|---|---|
| [scalar_material.hpp](https://github.com/saitoasukakawaii/EONSim-new/blob/2a65ee6f806092f7306623921d86f12f79d5debc/include/eonsim/scalar_material.hpp) / `ScalarReaction2D` | 有限系数、常量快路径、signed zero |
| [scalar_material_plan.cpp](https://github.com/saitoasukakawaii/EONSim-new/blob/2a65ee6f806092f7306623921d86f12f79d5debc/src/physics/scalar_material_plan.cpp) | 区域解析、完整签名参数 |
| [scalar_assembly.cpp](https://github.com/saitoasukakawaii/EONSim-new/blob/2a65ee6f806092f7306623921d86f12f79d5debc/src/physics/scalar_assembly.cpp) / `prepare_scalar_assembly` | 支撑校验、点值缓存、全局定解 |
| [scalar_assembly.hpp](https://github.com/saitoasukakawaii/EONSim-new/blob/2a65ee6f806092f7306623921d86f12f79d5debc/src/physics/scalar_assembly.hpp) / `evaluate_scalar_assembly` | 独立质量历史与当前反应矩阵 |

两个实际驱动 `scalar2d.cpp` 与 `scalar_p2.cpp` 提供 stage 源项并选择重启域。P1/Q1 另输出 `stage_reaction_integral`；P2 未新增该日志。实现没有更换时间方法、边界约定或收敛容差。

## 7. 复杂度和性能影响

准备与装配仍按本地单元和固定积分点线性增长；新增点值缓存为每本地单元 16 个 double，反应定律比单值多两个梯度分量。缓存避免每次试算重复评价系数，但没有计时、峰值内存或强扩展实测，不能据此宣称加速。

## 8. 验证策略与实际证据（本地）

2026-12-07，锁定 PETSc 3.23.7 Release 的四项 CTest（`runtime_mpi`、`scalar_operator_oracles`、`scalar_reaction`、`scalar_affine_capacity_restart`）及 37 项 Python 检查通过。新数值与恢复 gate 直接运行，不重复记为已执行 CTest；原始 argv、binary 指纹和结果见[本轮验证归档](../../docs/research/data/fem-gen-07/validation.json)。

| 实际执行 | 结果与边界 |
|---|---|
| 独立 FE 数值 gate | 11 场景、24 条命令；P1/Q1/P2、MPI1/2、BE/BDF2/alpha；最大场/率对照差 `3.1664448840729165e-11`，P1/Q1 `2e-9`、P2 `2e-8` 原门槛未变 |
| 重启与拒绝 gate | 55 项结果、97 条命令，41 次预期拒绝；14 次恢复字段/历史零差，含十组同 binary 的五类旧域零梯度输入等价检查 |
| GEN06 双向探针 | 两个 MPI2 场景、22 条命令、四次双向恢复；基线 binary 来自 `63cd861f73f98e9443d80d33f3537b45e81473f3`，字段、历史与 checkpoint 对照零差；不把十组同 binary 检查冒充跨版本 |
| mixed 示例 | 24 单元、25 节点、MPI2；左区 r=x、右区 r=2+0.5y、source=1、全零 Neumann，输出场独立五点积分得 `∫r*u=1.0000000000000033` |

数值 gate 的命令入口如下；锁定环境中的实际二进制路径及各子命令完整保存在证据中。

```sh
python tests/verify_scalar_affine_reaction.py --executable build/fem-gen-07-release/eonsim --mpiexec mpiexec --work build/fem-gen-07-release/scalar_affine_reaction
python tests/verify_scalar_affine_reaction_restart.py --executable build/fem-gen-07-release/eonsim --mpiexec mpiexec --work build/fem-gen-07-release/scalar_affine_reaction_restart
```

原始收据是上述两个 work 目录的 `evidence.json`、会话工作区 `gen07-compatibility/evidence.json` 与 `gen07-example/example.json`。示例的弱式汇项误差为 `3.3306690738754696e-15`；重构边界梯度的 `stage_flux_balance=-0.007608626901327353` 是另一诊断，不能要求与弱式恒等或线性真残量相同。以上误差数值来自本地收据。[PR #102](https://github.com/saitoasukakawaii/EONSim-new/pull/102) 的[远端源码 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47759771619) 另已通过 98/98 项 Release 与 65 项 Python；98 项全部本次实际执行，无失败、跳过或旧数值复用，选测名称及收据来源已逐项核实。源码网站 job 按路径规则跳过完整构建，本稿所在的最终文档 head 仍须通过完整网站与草稿隔离检查，交付状态以 PR 为准。

## 9. 适用范围与失效模式

拒绝例在只有 rank 1 持有的单例区域设置负角点，而内部四点/五点 Gauss 取值仍为正；两种三角场空间均报告真实失败 rank，不发布字段或 checkpoint。这说明内部采样不能替代闭域支撑检查。另一组对照证明零角点应接受，不能复用容量 `c>0` 的规则。有限系数在物理坐标求值溢出也须拒绝。

重启风险来自配置身份：相同当前采样值不代表相同定律，未使用默认值仍影响完整配置；signed zero 应规范化，非零梯度不能被常量转换丢弃。范围仍限静态仿射 XY、既有空间和所列小网格；无时变、非线性、更高次反应、新拓扑、分连通分量零空间、收敛阶或多节点性能资格。

## 10. 来源与审阅练习

数学结论由第 2、4 节弱式与能量推导给出；一次实现来源为第 6 节固定提交，数值来源为第 8 节实际收据。[输入契约](../../docs/development/SCALAR_2D.md#静态仿射反应fem-gen-07)与[离散层契约](../../docs/architecture/L2_DISCRETIZATION_AND_OPERATORS.md#fem-gen-07仿射反应积分点定解与重启身份)记录精确支持范围，没有引用未核查的外部文献。

审阅问题：若网格含两个不连通分量，只有一侧 r>0，全局一个布尔量为何不够？若反应改为二次空间函数，角点非负为何不再保证内部非负？若允许 `r=r(u)`，当前矩阵将缺少哪项一致切线？这些问题均未由本次实现回答。

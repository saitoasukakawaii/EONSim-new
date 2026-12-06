---
title: "让 P1、Q1 与 P2 共用有限元空间和局部算子"
description: "从两条已有二维标量求解路径抽取公共接口，并分别验证局部数学、分布式身份与时间历史。"
contentStatus: draft
taskId: "FEM-GEN-01"
pullRequest: "https://github.com/saitoasukakawaii/EONSim-new/pull/95"
baseCommit: "aa492c334b619259eec320a2801bbd6061f67f7f"
resultCommit: "063d2c5fba38bff5255e37dfda5a14f920885c5f"
date: "2026-12-06"
---

# 让 P1、Q1 与 P2 共用有限元空间和局部算子

## 目标与开发前状态

ARCH-02–06 已将几何、布局、局部物理核、代数求解器和物理驱动建立为具有明确
依赖方向的构建目标。随后需要让模块内部的共同数学真正成为共同代码。

基线 `aa492c334b619259eec320a2801bbd6061f67f7f` 已支持 Tri3/P1、Quad4/Q1
与直边 Tri3/P2 的二维标量稳态和瞬态问题。P2 的实体编号、分区和二次输出早已存在。
本次问题是 `src/physics/scalar2d.cpp` 与 `src/physics/scalar_p2.cpp` 分别维护
体/边积分数据与局部矩阵循环，相同扩散/质量公式有两份生产实现。

FEM-GEN-01 让这两条路径消费共用基础接口。几何、字段次数、DoF 身份、局部
算子和时间历史分别拥有清楚的责任；本次支持集仍限于已有的三个空间组合。

## 数学与设计依据

### 理论：几何与场插值分开

直边三角形的几何映射只需要三个顶点，P2 场插值需要六个 DoF。
设参考坐标为 \(\xi\)，几何为 \(x(\xi)\)，Jacobian 为 \(J\)，则
物理梯度满足 \(\nabla_x N_i=J^{-T}\nabla_\xi N_i\)。P2 中点是场实体，
并不使该三角形变成曲边几何。

对于标量扩散加质量的一个积分点，局部贡献为

\[
A_{ij}\mathrel{+}=w\left[k\nabla N_i\cdot\nabla N_j+mN_iN_j\right],
\qquad
b_i\mathrel{+}=wN_i\left[f+m\sum_jN_j u_j^{\mathrm{ref}}\right].
\]

这里 \(w\) 已包含几何行列式，\(m\) 由当前时间映射提供；稳态取零。
参考场和源项由调用者提供，因此局部核不需要知道 BE、BDF2 或 generalized-alpha
怎样保存和接受历史。边界 \(k\nabla u\cdot n+\alpha u=g\) 对应
\(A_{ij}\mathrel{+}=w\alpha N_iN_j\)、\(b_i\mathrel{+}=wN_i g\)。

这些式子是当前标量弱式的直接展开。项目约束见
[离散与算子契约](../../docs/architecture/L2_DISCRETIZATION_AND_OPERATORS.md)和
[二维标量方程与边界符号](../../docs/development/SCALAR_2D.md)。

### 实现：只共享具有相同责任的部分

| 实现位置 | 共同责任 | 保留在调用者的责任 |
|---|---|---|
| `include/eonsim/scalar_element.hpp`、`src/fem/scalar_element.cpp` | 三种 element spec、参考值/梯度、trace、物理积分缓存 | 几何存储、材料和时间相关函数 |
| `include/eonsim/scalar_space.hpp` | 借用已有 cell/edge DoF、场坐标、标签、代数 ID | 分区与实体空间的创建及寿命 |
| `src/fem/scalar_space.cpp`、`include/eonsim/field_layout.hpp` | 适配既有 AlgebraLayout、所有权和 CSR | PETSc 矩阵与求解生命周期 |
| `include/eonsim/scalar_operators.hpp`、`src/physics/scalar_operators.cpp` | 固定容量局部矩阵与载荷累加 | 全局装配、Dirichlet、零空间和历史提交 |
| `src/physics/scalar2d.cpp`、`src/physics/scalar_p2.cpp` | 真实调用上述共用实现 | 各自既有失败同步、配置和输出协议 |

`geometry` 和 `kernels` 不依赖 MPI/PETSc；`make_scalar_layout` 的通信适配属于
`fem`。固定积分点缓存和小矩阵数组避免在积分点循环中分配内存，但固定最大六个
DoF 的存储是当前支持子集的选择，不代表任意高阶所需的数据布局。

P1/Q1 继续使用原 vertex 布局和语义 space=2；P2 继续使用原 entity 布局和
space=3。相邻单元局部方向相反时，共享边仍由整数端点身份确定，不能通过
坐标或浮点化后的 ID 重新匹配。拥有某一行的 rank 仍需要跨远程单元的完整
邻接，局部 cell 列表不能替代 owned-row 图。

两条驱动的体积分点次序和各自的乘法结合、边界矩阵累加次序保留。P2 仍先在
`local_stage` 完成并汇总本地贡献，再进入 PETSc；accepted history、重试、
checkpoint 签名和二次三角形输出沿用原路径。共享数学不要求把不同驱动的
集合通信和事务顺序合并成一条新时间循环。

## 验证记录

验证分为三层，每层都有单独的失败判据：

1. **局部数学：** 以手写有理数矩阵、单项式积分和几何矩验证质量、刚度、源项、
   物理梯度及边界 trace。P2 顶点的常量载荷积分为零，可区分一致质量与错误的
   简单节点均分。畸变 Q1 的坐标能量和质量矩可解析检查；不把任意畸变刚度
   的 Gauss-4 积分宣称为多项式精确积分。
2. **空间与分布式身份：** 检查反向共享边、超过 \(2^{53}\) 的原始整数 ID、
   owned/ghost、完整远程行邻接和空本地单元。解析实体图与原 P1/Q1 布局
   分别作为独立对照。
3. **完整求解：** 使用原有空间/时间收敛、混合边界、纯 Neumann、MPI、重试与
   重启检查；另用保存的基线可执行程序进行字段及双向跨版本 checkpoint 对照。

实际执行命令、软件身份、测试清单和观测差值统一记入
[FEM-GEN-01 验证记录](../../docs/development/FEM_GEN_01_VALIDATION.json)。

本地锁定 PETSc 3.23.7 Release 的 **13/13 项唯一 CTest、35/35 项 Python**
通过；既有 scalar2d 脚本覆盖 1/2/4 rank，P2 脚本覆盖 1/2 rank，新空间 oracle
覆盖 1/2 rank。CTest 注册与选测目录同为 136 项。源码身份以验证记录中的
路径/摘要清单为准；构建复用既有 Release 目录的未变对象，不声称从零全量构建。

三组 `n=3` 四步 generalized-alpha（`rho_infinity=0.5`，步长
`[0.03,0.05,0.02,0.06]`）在同一旧版分区上完成新旧双臂和双向恢复，共
27 条命令成功。16/16/49 个场 DoF 的 `u` 与 `algorithmic_rate`、每步日志
及第 2 步检查点数据观察到零差；非零 Dirichlet 最大误差为
`5.2513549064769904e-11`，低于原 `2e-9` 门槛。这一兼容性追加探针仅为
MPI 1；不将单 rank 的零差外推为任意平台逐位相同。

实现提交 `063d2c5fba38bff5255e37dfda5a14f920885c5f` 的[远端 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47660000661)
实际通过 **88/88 Release CTest、57/57 Python**，0 跳过、0 旧数值复用。
GitHub checkout `904f9e0e88c81432710fc4e11e5b11ac3947a6fa` 的 tree 与实现
提交一致；plan、receipt、汇总和 JUnit 的 88 项唯一名称一致，三份归档的实际
SHA-256 与 API digest 一致。四项必需检查与网站构建成功。文档收尾继续引用
这次实际执行来源，未把其他 PR 的绿色记录计入本轮结果。

Debug、PETSc 3.19.6、本地完整 CTest、性能和多节点实验均未运行。
本 PR 补充了 CI 选测映射，自动合并按仓库规则保留人工审查；知识文章仍为草稿。

## 结果、限制与后续任务

此次实现把既有二维 H1 标量的空间访问、基函数/几何积分和局部算子接入共同
生产路径，为后续扩展提供两个实际消费者。它不增加二维流体、三维高阶、
一般混合空间、通用约束或任意多物理端口。P2 仍只允许已有的统一材料直边
三角形子集，Quad4 仍为 Q1。

未进行性能测量，不宣称加速、内存节省或多节点扩展性。后续扩展应由一个具体
新空间或物理问题驱动，并为新几何、约束和守恒量提供独立验收。

审阅重点是：公共空间是否保留了原始整数身份与完整 owned-row 邻接，局部核
是否只拥有数学累加责任，以及证据是否分别覆盖局部公式与真实时间/通信路径。
本文章保留为草稿，未发布到公开栏目。

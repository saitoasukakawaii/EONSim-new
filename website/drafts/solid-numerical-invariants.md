---
title: "弧长法收敛了，怎样确认走对了平衡路径"
description: "用载荷缩放、约束秩和刚体运动检验三维固体求解。"
contentStatus: draft
taskId: "solid-numerical-fixes"
baseCommit: "85c47ee"
resultCommit: "891bf7c"
date: "2026-12-22"
---

# 弧长法收敛了，怎样确认走对了平衡路径

同一根线弹性试件，将杨氏模量和牵引同乘常数，位移曲线应保持不变。这个简单试验能同时查出两类问题。预测点已经很接近平衡时，校正器可能耗尽重试。若支撑不足，即使残量很小，两个分区也可能给出不同的载荷因子。

## 从单位切线保留力尺度

取物理位移 u=w+λd，d 为指定位移提升。初始切线在自由行上满足 K₀w′=f₀−K₀d。右端二范数 F₀ 提供了一个无需额外单元装配的参考力。在线弹性问题上，沿该切线预测后的不平衡量主要来自舍入误差。以这个小量作为唯一相对基准，下一次校正很容易要求比浮点舍入更小的残量。

[弧长校正器](https://github.com/saitoasukakawaii/EONSim-new/blob/891bf7c/src/physics/solid.cpp)采用 F₀ 乘已接受和预测载荷因子绝对值的较大者作为这一轮的力尺度。退化为零时以 1 代替，也允许用户给出正的结构场尺度。一次校正内该量固定，因而切线只需按行除以同一数值，无需引入尺度导数。随动压力的载荷列、K d 和矩阵自由乘积都必须一起处理。无量纲球面方程保持原样，支座反力在输出前恢复为 N。

## 先检验参考系

在每个节点连通体上，刚体变化满足 δu=t+ω×x。对每个受约束的笛卡尔分量 c，取一个支撑点作为基准，其他同分量约束减去这行。若三个方向都有基准点，剩余的旋转行 (x−x₀)×e_c 必须张成三维空间。通过差量可消去坐标系的公共平移。

[分布式支撑检查](https://github.com/saitoasukakawaii/EONSim-new/blob/891bf7c/src/physics/solid_constraints.hpp)先在本地合并单元，通过共享节点传播最小编号。各进程对自己拥有的约束行做正交化，向对应连通体代表节点发送基准位置和旋转基。全局解向量无需集中。此判据可识别完全悬空的第二个物体，但无法识别所有内部机构。

## 让材料核接受同样的检验

对非分裂 Neo-Hookean，取 A=C−I，对等容形式取 A=C̄−I。令 m 为二阶主子式之和加上 det A，v=tr A+m。由三阶行列式展开可得

```text
tr A − ln det(I+A) = (v − log1p(v)) − m
```

刚转附近右侧只含二阶小量。[材料核](https://github.com/saitoasukakawaii/EONSim-new/blob/891bf7c/src/physics/hyperelastic.cpp)在 v 很小时直接计算余项级数。小位移梯度还需保留原始 H，用 H+Hᵀ+HᵀH 得到 C−I，避免 1+Hᵢᵢ 舍入到 1。对 HO 的受压纤维，将门函数和指数的乘积写为 exp(e(be+k))/(1+exp(ke))，同时用同一表达式求应力与切线。

## 验证和适用范围

在 PETSc 3.23.7 Release 下运行以下回归。原始输出由 CTest 记录，具体环境和相关选测见[会话日志](../../docs/development/CODEX_SESSION_LOG.md#2026-12-22--固体求解数值审查修复)。

```bash
ctest --test-dir build/release --output-on-failure -R '^(solid_verification|generic_solid_verification|solid_element_jacobian|hyperelastic_element_jacobian)$'
```

[路径测试](../../tests/verify_solid.py)令牵引为 −0.01E，ν=0.3，半径 0.05，禁用缩步。在单位立方体中，E 从 100 增至 2.1×10¹¹ Pa，组装及矩阵自由线弹性六步末点均为 λ≈0.299993363。[混合网格测试](../../tests/verify_generic_solid.py)在一、二进程分别拒绝秩 3、5、0 的支撑。[材料测试](../../tests/verify_hyperelastic_element.cpp)检查旋转叠加微小剪切、极小轴向应变及门函数高精度参考值。上述结论限于正确性。多节点成本、近机构模型的判秩阈值和分支切换需要单独研究。

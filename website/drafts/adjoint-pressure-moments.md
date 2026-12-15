---
title: "把压力投影的矩阵乘法移到数值刷新"
description: "非对称 USER 压力矩阵的伴随列、局部消减与操作计数"
contentStatus: draft
algorithm: "Adjoint pressure projection"
eonsimCommit: "c8af3250b4a013f0d6f02b9f4d8a8a4379b91ad4"
---

# 把压力投影的矩阵乘法移到数值刷新

## 数学与实现

单体 FSI 的 LOWER 分解在速度响应后调用压力 PREONLY ASM。这里的矩阵为节点速度块逆 H 定义的 USER 预条件矩阵 P = D − CHB。隐式 Schur 算子和外层真实残量检查均保持原样。

在实双精度和相同非空行列布局下，用非空拥有区指示列 Z 和一次局部 ASM 作用 M 构成 Q = [Z, Z − MPZ]。给定压力右端 r，先得到 y = Mr。因为 (PᵀQ)ᵀ = QᵀP，可在每次刷新先完成全部 Q，再计算 T = PᵀQ 和 E = TᵀQ。矩阵一般非对称。对 E 做带主元 LU，解 Ec = Qᵀr − Tᵀy，返回 y + Qc。这个推导不要求 P 具有常数零模。

在 c8af325 的 src/algebra/preconditioner/pc_factory.cpp 中，bind_pressure_projection 将状态绑定到压力 KSP。刷新置脏，首次作用执行 factor。每个平滑列在后续邻域交换前表决 PC 失败。moments 将本地拥有条目的补偿内积之差和错误标志一起归约。建立阶段一次归约全部粗矩条目。分离投影在 r 接近 Py 时可能损失粗右端相对精度，必须同时检查最终向量和绝对缺陷。

## 成本与边界

k 个拥有区、d = 2k ≤ 16、F 次刷新、N 次作用。显式版需要 F(k+d)+N 次 P，伴随版需要 Fk 次 P 和 Fd 次转置，额外持有 d 个分布式向量。N ≥ F(k+d) 才能把乘法总次数至少减半。转置通信、补偿累加和失败投票均有成本。关闭 -nodal_pressure_adjoint_projection 恢复原显式路径，关闭投影与增强恢复 ASM。

## 证据

Release PETSc 3.23.7，作业 1329 对 n=1,2,4 执行 mpirun --bind-to core -np n ./verify_pc_plan，覆盖非对称矩阵变化、否决、零右端及退化。作业 1330 的 work.csv、corrections.csv 和 fields.csv 对应 1027 自由度四步小例。启用 -nodal_pressure_projection true -nodal_pressure_enrich true 后比较显式和新增开关。右 FGMRES(30)，上限 100，相对 5e-11，绝对 5e-24。四秩原始、显式、伴随为 308、238、243。显式到伴随的全求解器 MatMult 从 6706 降至 6524，转置从 476 增至 550，归约约从 11740 增至 11890。1332 的 moments.csv 中 239 次伴随返回的最大独立作用相对差低于 1.67e-13。

两秩四块的第三次校正从 25 增至 34。首版 2b7fc16 共 209 对 199，超过 5% 目标。补偿版为 208 对 199，仍需关注重启附近的敏感性。没有证据可归因于单一舍入操作。只建议在同布局核验后选择启用。未测生产规模、GPU 或复杂材料切换，无运行时间收益结论。

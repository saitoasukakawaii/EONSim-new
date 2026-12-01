---
title: "用原方程验收 FSI 结构近零空间"
description: "在 ragged 结构主块上核验刚体候选、MPI 故障传播和冻结方程的实际残量。"
contentStatus: draft
taskId: "FSI-SCALABLE-09"
pullRequest: "89"
baseCommit: "56c215030c16097ce01b048f3277ffcc1f935ab3"
resultCommit: "96dad2fb20bb718a540cfb8d459663c8d42db939"
date: "2026-12-01"
---

# 用原方程验收 FSI 结构近零空间

面向使用 PETSc 分布式多重网格的 FSI 开发者。读完应能说明如何把物理刚体模态放入缩放结构子块，如何复算一个被拒绝的 MPI 子解。

## 理论

场缩放采用 Ahat = L A R，物理解为 x = R xhat。于是物理近零空间 Z 的向量在右坐标里是 R⁻¹Z。先限制到自由结构 IS，再分布式正交化，可保留独立候选并保持与实际子矩阵行列一致。由约束删去任意分量后仍使用标量 AIJ。结构真残量验收按物理坐标的 b_s − A_ss Δx_s 计算，阈值用该次入射 RHS 的范数。

## 实现

`src/algebra/monolithic_fsi_mg.cpp` 在 GAMG setup 前挂载近零空间，并在 KSP 返回后先统一 MPI 失败状态，再决定是否归还后退出或加回增量。前者允许 GAMG 构造插值，后者让空结构 owner 与其余进程走同一 collective 序列。结构首方向的独立复算先恢复约束行，再用物理坐标下的原始完整矩阵得到实际入射 RHS。失败方向保存 IS、RHS、增量和 L/R。[源码审计](../../docs/development/FSI_SCALABLE_09_CODE_AUDIT.md)

## 验证

Release 作业 689 的 1/2/4-rank MG、物理、单 rank 故障注入和 Python 回放检查均通过。增量作业 691 对二维夹具进一步要求恰好两个平移和一个旋转，生产 ELF 未改变。真实 B416 作业 690 在 32 ranks 上测到 0 和 6 个模态。两臂首个结构 RHS 相同，GMRES 步数为 161 和 23。基线第 9 个方向的相对真残量为 1.0325189e-3，超出 1e-3。候选的完整冻结外层真残量为 5.24043055e-15，门槛为 5.52652093e-15。[原始冻结数据及证据](../../docs/development/FSI_SCALABLE_09_B416_AB_REPORT.md)

## 性能

在节点独占、32 MPI ranks × 1 线程、PETSc 3.23.7 Release 环境记录了 setup、apply、RSS 和 wall 时间。冻结两臂接受状态不同。另设同分配的三对粗层试验，在相同近零空间与原始精度门槛下将粗层从 16 减至 4 ranks，中位耗时降幅 12.8866%。 随后的三组同分配配对以同一 16-rank 粗层配置为基准，单粗层 rank MUMPS 的中位耗时降幅为 22.2550%。[阶段计时](../../docs/development/FSI_SCALABLE_09_PERFORMANCE.md)

## 进一步核验

用原始布局中的 RCR 端口行筛选得到 bulk 布局，再验证两组首方向恢复约束后的物理结构 RHS。比较原始 FP64 CSR 复算与宽精度复算，保留二者数值及门槛。[冻结门与归档入口](../../docs/research/data/fsi-scalable-09/)

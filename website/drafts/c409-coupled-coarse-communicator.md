---
title: "C409 的整体流固耦合粗层通信域筛选"
description: "固定 C409 原方程和外层 MPI 布局，测量最粗层缩域的求解与通信代价。"
contentStatus: draft
benchmark: "C409 原始首校正"
sourceReference: "Slurm 707"
eonsimCommit: "96dad2fb20bb718a540cfb8d459663c8d42db939"
---

# C409 的整体流固耦合粗层通信域筛选

## 验证目标

面向编写多场预条件器和 MPI 计时脚本的研究人员。以 924,953 行 C409 真实首校正为例，确认整体终层缩域能否维持原坐标上的线性精度，并观察通信代价。原网格、64-rank 布局、RCR 耦合和初始解固定。

## 算法与实现

PETSc Telescope 将父通信域中的粗矩阵和残量映射到更小的通信域，求得的校正再分发回外层。候选布局须同时满足粒度、父域整除和内存约束。实际路径在 EONSim `src/algebra/monolithic_fsi_mg.cpp` 配置最粗的整体耦合 KSP。结构 GAMG 单独作用于结构子块。见 [PETSc 3.23.7 Telescope 源码](https://github.com/petsc/petsc/blob/v3.23.7/src/ksp/pc/impls/telescope/telescope.c)。

## 数值与性能证据

用原始 FP64 矩阵、右端和求解向量复算真残量，再用宽累加复核。C409 上限为 1.908493683383061e-15。全部候选维持 371 次外层迭代和六个结构近零模态。终层从 32 ranks 降到单 rank MUMPS 时，PETSc 终层最大 rank 累计时间从 10.70 秒降为 0.43 秒，整个冻结求解从 65.43 秒降为 55.48 秒。MUMPS 因子分配 515 MB。两 rank 迭代配置用时 57.19 秒。节点为 AMD EPYC 7763，64 个 rank 各占一核，PETSc 3.23.7、Open MPI 4.1.8、Release。

## 证据范围与复核

冻结方程先筛除未达到原式精度的配置。作业 727 在同一个 128 物理核 Release 和分区的完整 20 步轨迹上，以两次预热和 AB/BA/AB 正式配对复核了整体终层 64→1 rank 的方案，中位总耗时下降 38.53%。实际启动选择器以校准事件时间、可用粗层 rank 下限、父域整除、求解器能力、内存余量及候选收据作为入场条件。原式与独立直接法物理资格约束每个窗口。作为复核练习，从 `FSI_L6_Coarse` 的累计事件与同一 solve wall time 对照，再识别统计中哪些通信与正交化事件互相嵌套。各组的源构建、输入和原始收据见 [FSI-SCALABLE-10 性能记录](../../docs/development/FSI_SCALABLE_10_PERFORMANCE.md)。

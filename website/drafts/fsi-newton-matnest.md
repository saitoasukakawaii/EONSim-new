---
title: "FSI 的非精确 Newton 与 MatNest 验收"
description: "复算原始线性残差，用同一组约束和跨秩索引验证嵌套矩阵。"
contentStatus: draft
taskId: "FSI-NM-01"
pullRequest: ""
baseCommit: "0afe92d90c2a18eb724af716f6dd81ef800fe28a"
resultCommit: "689e5f2"
date: "2026-12-23"
---

# FSI 的非精确 Newton 与 MatNest 验收

## 目标与开发前状态

从 #223 开始。生产指标是同分区、同初值、同物理时间窗的整体耗时中位数。原先跨步 H4 和自有 EW 选项互斥，H4 在首次无历史、批量投影和超出历史序号时都会提前返回。顶层为一个 AIJ 切线、物理 IS 分裂和紧凑乘法扫描。

## 设计依据与实际修改

按用户关联材料《HPC技术建议》原文的小节定位。下表中的实施取舍由本轮验证范围决定。

|原文位置|已有实现|本轮处理|核验或待验证指标|
|---|---|---|---|
|一、二，NEST-01|消元后语义树与固定图|顶层按流体、结构、ALE，流体内按速度、压力。检查每一级本地所有行恰好出现一次|非连续、空所有者、维数、完整作用|
|三，NEST-02 至 04|MPI Vec，AIJ 子矩阵|3×3 中嵌 2×2，根 IS 保持交错顺序，内部 IS 采用父编号，非对称块双向独立提取|每块行列、nnz、额外存储估计，乘法、乘加、对角线|
|四，NEST-05、06|PCFieldSplit、压力 USER Schur、结构 ICC、压力与网格各自选定的 PC|M1 的 KSP 用 AIJ / Nest。压缩扫描向 Nest 借用结构对流体、ALE 对流体及适用的 ALE 对结构块。混合 ALE 列保留原来的有序 AIJ 提取。内层乘法分裂仍从 AIJ 建立对角子求解器|trace_setup 中的来源、刷新次数、子块耗时与真残差|
|五，NEST-07 至 09|整体 COO 与打包 SpMV|M2 从约束后 AIJ 转换为精确 Nest，每个切线更新，P 保留 AIJ。固定图复用子矩阵，图变时重新提取。没有原生分块 COO 或 BAIJ，M3 并入 M1|图建立、数值提取与发布、打包、RSS、总时间|
|六，NEST-10|独立的精确方向导数路径|本轮限定组装算子。M2 关闭整体打包及 AIJ 四列乘法，保留逐列当前 A 作用和 Gram|A/P 类型、H4 记录、原始 AIJ 残差。AD 另行验证|
|七，NEST-11|reduced_layout 和 nodal_trace|端口压力属于流体压力场，界面从分量约束与结构主自由度继承映射。固定位移分量不补行。其他不满足覆盖的布局拒绝接入|RCR、约束反力、自由界面力差、位移和速度连续性|
|八，NEST-12|两张真实分区|单节点 64 秩顺序交错。先在小系统验收再执行短、中、正式及诊断|逐组精度、内存及时间，禁止由两步数据选出最快方案|

PETSc 3.23.7 的 [MatNest 源码](https://github.com/petsc/petsc/blob/v3.23.7/src/mat/impls/nest/matnest.c) 对 MatMult 和 MatMultAdd 使用子向量。采用 [MatCreateNest](https://petsc.org/release/manualpages/Mat/MatCreateNest/) 与显式行列 IS，通过 MatNestGetSubMat 验证引用。用 [MatNestSetVecType](https://petsc.org/release/manualpages/Mat/MatNestSetVecType/) 保留标准向量。MatGetDiagonal 在这里要求两层方阵和匹配行列。该版本顶层 Nest 不提供 MatGetInfo，改从组成它的 AIJ 统计。每个 nnz 估计一个索引加一个标量，行指针、向量、MPI 和临时内存以整机采样补充。

[FieldSplit 源码](https://github.com/petsc/petsc/blob/v3.23.7/src/ksp/pc/impls/fieldsplit/fieldsplit.c) 的三场乘法模式会用空列 IS 请求整块行，不能假定与任意 Nest 子矩阵匹配。保留内层 AIJ，先配置物理树再用 [KSPSetOperators](https://petsc.org/release/manualpages/KSP/KSPSetOperators/) 绑定真实 A/P。M1 在父 PC 数值更新时提取，M2 的 A 每次更新。PC 独立局部刷新在本批禁用。切换配置、约束、工作区或分区须重新建立引用。真实残差独立使用当前完整 AIJ。

## Newton 验收

采用 [Eisenstat 与 Walker 的第二种选择](https://epubs.siam.org/doi/10.1137/0917003)，核对 [PETSc SNES 的 EW 回调](https://github.com/petsc/petsc/blob/v3.23.7/src/snes/interface/snes.c)。初值之后取 0.9 乘相邻原始右端二范数比的 1.5 次幂，沿用旧保护及上下界。H4 只更新初猜。独立禁止同时启用 PETSc EW。外层 eon_arnoldi 按非零初猜计算初始残差，使用当前 KSP 收敛测试和真实残差复核。

本批自定保护为相邻比不小于 0.9 时清空预测并收紧，第三次起严格，普通 EW 在右端降到初始的 2% 时提前严格。N6 第二次上限为 1e-4。重试和域错误恢复采用固定容差，时间系数变化清除历史。固定门槛 max(1e-12, 1e-9 ‖b‖)，自适应只改变中间相对项。末次请求宽松即单列探索。预算和原有分场、全局及物理验收保持不变。原始迭代序号、固定和动态比值、装配及搜索窗口可从 forcing.csv 回放。没有单独物理偏差阈值的分量只作敏感性报告。

## 验证记录与限制

本机 Release 与 PETSc 3.23.7 的 11 项 CTest 覆盖 1、2、4 秩 pc_plan 和 adaptive_pc、非线性验收、流量、FSI 单元方向导数及 COO。初次隔离构建缺少网格生成器，补齐算例依赖后重跑。首次直接把生产压力 AMG 用于极小通道，三条矩阵路径都耗尽 320 次迭代。小系统改用压力块 Jacobi 与局部 LU。对原始严格小算例还把线性绝对门槛收紧至 1e-15，以免分场验收触发线搜索失败。这个改动仅用于局部验证。

另在 300 自由度双秩移动端口 RCR 上从相同初始状态独立计算 5 步，沿用本批的 1e-9 与 1e-12 线性门槛。11 个组合完成，N6 宽松终步，只保留短测。M1、M2 的首次矩阵作用检查最大归一化差约 2.31e-16。M1/N0 末场速度、压力与 M0/N0 相同，M2/N0 末场相对 L2 分别约 1.46e-13、1.63e-12。小系统结果不能外推至生产网格。

## 性能数据与后续任务

本阶段不发布生产排名。批次脚本与配置见 [试验目录](../../benchmarks/kernels/fsi_server/) 的 newton_batch.py、newton.slurm 和 newton_report.py。完整生产数据、误差解释、是否保留候选与合并均留给后续审查。

---
title: "为什么重启后阶段时刻会相差一个浮点间隔"
description: "通过连续推进与中断推进的对照，检查补偿求和的隐藏状态。"
contentStatus: draft
algorithm: "Compensated summation"
sourceReferences: ["197fc91"]
---

# 把补偿量作为已接受的时间状态

在浮点运算中，令 y = dt − c，s = fl(t + y)，下一步的补偿量为
c′ = fl(fl(s − t) − y)。只保存时刻 t 和步长 dt 会丢失 c。
即使恢复瞬间两个时刻相等，之后的阶段载荷采样也可能落在不同的浮点数上。

## 存储和验证

提交 197fc91 的 include/eonsim/time_step.hpp 和 src/io/checkpoint.cpp
在非零时写入标量属性 time_correction，保留 v3 的两项 clock 数据集。
旧文件和中性导入从零补偿开始，无法反推丢失的历史。
所有进程在写入前和恢复后比较时钟，不能用容差掩盖进程间差别。

从 tests/verify_time_integration.cpp 单独提取 production_dt 所在代码块，
引入 eonsim/time_step.hpp，用 MSVC 2022 运行
`cl /EHsc /std:c++17 /Iinclude clock.cpp && clock.exe`，退出码为零。
步长为 2π/400，第 11600 步后从零补偿起算，第 12400 步再次恢复。
保留补偿的路径至第 12800 步与连续推进逐步相等，清零对照出现差异。
这项实验只检验时间算法。HDF5 读写和 MPI 一致性分别由
`ctest -R 'time_integration|checkpoint_publication' --output-on-failure`
覆盖，实际结果以对应提交的检查记录为准。未测量性能或长时物理误差。

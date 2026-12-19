---
title: "svFSI nHK/M94 的能量与一致切线"
description: "从参考构形应力到 Tet4 动量残量，并用纯体积和等容变形校验。"
contentStatus: draft
algorithm: "nHK/M94"
eonsimCommit: "44303022f25acec11efef46183c69d3e1b4d761c"
---

# svFSI nHK/M94 的能量与一致切线

本说明面向需要核对有限变形 FSI 材料等价性的有限元开发者。复现官方 pipe_3D 固体时，材料名字、杨氏模量、泊松比和一致切线都影响最终离散方程。

## 理论

取参考构形变形梯度 F 和 J=det F>0。等容部分由 J⁻²ᐟ³(F:F) 给出。M94 体积项是 κ(J−1−ln J)，其中 κ=E/[3(1−2ν)]。对 F 求导产生一阶 Piola 应力。再求导时必须保留等容缩放 J⁻²ᐟ³、迹 F:F 和逆转置 F⁻ᵀ 的变化。二阶 Piola 表达和 Cauchy 表达可由同一个 P 转换。 [推导与源代码对照](../../docs/development/FSI_BENCHMARK_01_CODE_AUDIT.md)

## 实现与验证

EONSim 的 `src/physics/hyperelastic.cpp` 用同一材料评价生成能量、P、Cauchy 应力和 dP/dF。`solid_element.cpp` 将应力积入参考 Tet4 动量项，并乘上时间积分的位移–速度链系数。assembled FSI 的单元核可以显式选择 `nhk_m94`。

优化编译的单元测试比较能量及应力的中心差分，验证刚体转动、参考牵引变换和动态 Tet4 切线。纯体积数据与 3D 静水应力 κ(1−1/J) 对照，简单剪切数据单独检查等容响应。完整算例的准确性及性能将由独立的物理轨迹和收敛参考验证。 [验证记录](../../docs/development/FSI_BENCHMARK_01_VALIDATION.md)

可用均匀体积伸缩从两个方向验证 κ。再保持 J=1，改变剪切量，并检查能量对应的剪切应力及零 Cauchy 迹。 [svFSI 的 nHK 和 M94](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MATMODELS.f#L136)

## 扩展精度下的独立壁面核验

参考四面体的形函数梯度之和为零。设 $d_a$ 为节点位移，计算位移梯度时，可在乘法前从每个节点减去同一个 $d_0$，避免把共同平移量带入点积。令 $F$ 的三行为 $x,y,z$，按行排列的 $y\times z,z\times x,x\times y$ 构成余子式矩阵，除以 $J$ 得到 $F^{-T}$。乘积不含共轭，因而可保留复步方向导数。

[独立核验器](../../docs/research/data/fsi-qual-01/weak-form/verify.py) 的 `--cofactor-wall` 恢复了 `b5b9c8c` 的材料核验算法。壁面历史、惯性、梯度及余子式在扩展精度中计算。既有四节点扩展精度对照在材料计算前转回双精度。两种核验保留相同的流体与 ALE 状态、全局双精度存储和验收阈值。

在 WSL 中运行 `python3 docs/research/data/fsi-qual-01/weak-form/test_verify.py -v`，四项测试通过。制造例覆盖平移、非对称变形、复步方向及错误算子作用拒绝。历史 B80 的逐行超限结论见[原始记录](../../docs/development/FSI_QUAL_04_11_SUMMARY.md)。本轮没有重算原始轨迹，也未测量性能。

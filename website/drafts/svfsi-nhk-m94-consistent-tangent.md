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

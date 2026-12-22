---
title: "三维被动超弹性材料的体积项与一致切线"
description: "用材料点、单元和流固耦合算例检查各向异性应力的导数。"
contentStatus: draft
algorithm: "total Lagrangian hyperelasticity"
sourceReferences:
  - "https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MATMODELS.f#L92-L564"
eonsimCommit: "3647726"
---

# 三维被动超弹性材料的体积项与一致切线

这篇草稿面向维护有限元材料和 Newton 求解器的开发者。目标是从同一应力表达式得到组装矩阵与单方向乘积，识别体积导数重复计入的问题。

## 理论与参考约定

设位移梯度为 H，F = I + H，J = det F > 0，C = FᵀF，C̄ = J⁻²ᐟ³ C。参考体积应变能 W 的单位为 Pa。对于分裂型材料，把能量写成 W = Wᵢ(C̄) + Wₐ(C) + U(J)。Wₐ 只放使用完整不变量的方向项。设 Sᵢ = 2 ∂Wᵢ/∂C̄，Sₐ = 2 ∂Wₐ/∂C，偏量 dev(X) = X − tr(X) I/3。对 F 求导得

```text
P = F Sₐ + F⁻ᵀ [dev(C̄ Sᵢ) + q I]
q = J U′(J)
δq = (dq/d ln J) (F⁻ᵀ : δF)
```

因此 M94、ST91、QUAD 对应的 dq/d ln J 分别为 KJ、KJ² 和 KJ(2J−1)。这里 K 是体积模量。HGO 参数 κ 是纤维弥散系数，两个量的单位不同。StVK 直接使用 Green 应变 G = (C−I)/2，能量为 λ tr(G)²/2 + μ G:G。修正型以 K ln²(J)/2 替换第一项，不再附加 U。

以 HGO 的一族纤维 u 为例，取 D = κI + (1−3κ)u⊗u，e = D:(X−I)，该族的能量为 a expm1(b e²)/(2b)。等容模型取 X = C̄，修正各向异性模型取 X = C。沿纯体胀路径 F = tI，前者的方向项为零，后者的方向项可以非零。这是区分两个分支的直接检验。

## 实现与排错

EONSim `3647726` 的 `src/physics/hyperelastic.cpp` 用 `tissue_stress` 计算材料项，再在 `passive_piola` 中统一投影。组装时用九个前向导数分量求 A = ∂P/∂F，矩阵自由乘法只传播一个方向。普通残量用双精度值。近刚体转动时，令 B = C̄−I，利用 det(I+B)=1 从二阶主子式和 det(B) 恢复 tr(B)，减少接近零的能量误差。

最初对照时，几种不同材料在同一 F 下的最大切线分量偏差都约为 355.21 Pa。共同来源是旧 nHK 的 `volume_tangent` 已含等容投影的导数。把它用作 dq/d ln J 又对 dev 项求导，便重复加入剪切贡献。现在 `dilation` 只返回纯体积项，`split_weights` 单独为原 nHK 路径组合系数。

HO 用 σ(e) = 1/(1+exp(−ke)) 平滑纤维拉压转换。应力使用 σ′ = kσ(1−σ)，切线还含 σ″ = k(1−2σ)σ′。原 svFSI 使用近似 σ′，刚度也省略了 σ″ 项。审查时应明确以哪一个能量及其导数为准。

`include/eonsim/solid_integrand.hpp` 在参考构形上组装单元，动态切线乘以阶段位移对速度的链系数并加入一致质量项。`src/physics/fsi/assembly.cpp` 为本地壁单元共享只读参数快照。新材料在批处理中逐单元传播方向，不计入 SIMD 批次数。材料无内部历史，非正 J 拒绝试算。独立固体和 FSI 都把方向与系数写入重启身份。固定有量纲系数求 Young 模量偏导时，MR、Guccione 和 HO 只对体积项求导，HGO 还要包括基质。

## 验证与边界

在 E = 1200 Pa、ν = 0.25 和下列一个混合变形下，单独编译 svFSI 被动材料子程序，将 S 转为 P = FS，材料弹性张量转为 A 时加入 δF S。分别对 9 个 P 分量和 81 个 A 分量取最大绝对差，再除以相应参考张量的最大绝对分量。

```text
F = [1.12   0.07  -0.04
     0.02   0.95   0.10
     0.03  -0.06   1.05]
```

| 对照 | 组合数 | P 最大归一化差 | A 最大归一化差 |
|---|---:|---:|---:|
| 两种 StVK、MR、两种 HGO、Guccione 与原版 | 14 | 1.30e−15 以内 | 8.45e−16 以内 |
| 三种分裂型 nHK 与原版 | 3 | 1.31e−15 以内 | 5.62e−16 以内 |
| 两种 HO 与原版 | 6 | 1.354e−4 以内 | 1.024e−3 以内 |
| 两种 HO 与换用精确开关导数的参考版本 | 6 | 8.27e−16 以内 | 8.88e−16 以内 |

可复查 `tests/verify_hyperelastic_element.cpp` 的 `verify_svfsi_samples`、独立复步能量导数、刚体转动、微小应变和 Young 偏导。Release 复现命令如下，输出见构建目录的 `Testing/Temporary/LastTest.log`。

```bash
cmake --preset release -DBUILD_TESTING=ON
cmake --build --preset release --target eonsim verify_solid_element verify_hex_solid_element verify_hyperelastic_element -j4
ctest --preset release -R '^(hyperelastic_element_jacobian|solid_element_jacobian|hex_solid_element_jacobian|hyperelastic_verification)$' -V
```

PETSc 3.23.7 的四项测试通过。对 `cases/fsi/hyperelastic.yaml` 改用 HGO-ma 的两步小算例，单进程组装和两进程缓存方向乘法的末步位移均约 0.0121781871011 m。两条路径的容许位移差为 2e−9 m。该结果未覆盖多节点规模、患者材料标定或完整 svFSI 求解器比较，也没有性能测量。

## 复核与延伸

建议先用纯体胀区分两种纤维不变量，再用叠加剪切检查 MR 的第二不变量。审查 HO 时，固定 F 并分别更换开关的一阶和二阶导数，观察应力与切线各自的变化。

- [svFSI 7bdb74c 材料应力与体积项，第 92–564 行](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MATMODELS.f#L92-L564)
- [svFSI 7bdb74c 参数读取，第 2657–2786 行](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/READFILES.f#L2657-L2786)
- [EONSim 参数与拉伸算例](../../README.md#三维固体材料)

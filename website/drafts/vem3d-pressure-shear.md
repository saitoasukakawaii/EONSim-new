---
title: "三维混合 SFVEM 的非仿射剪切与压力误差"
description: "从参考平衡方程推导仿射体力，区分独立压力的常数基准、P₀ 逼近误差和单元均值误差。"
contentStatus: draft
algorithm: "Manufactured finite shear with a volume-weighted pressure gauge"
sourceReferences: ["https://www.vemhub.com/167.html", "https://doi.org/10.1007/s00466-024-02501-4"]
eonsimCommit: "74b7081563ac3469a6c3b7e5589783d8a7464f20"
---

# 三维混合 SFVEM 的非仿射剪切与压力误差

本文面向验证不可压缩固体求解器的开发者。[前一组等容构形](vem3d-boundary-fan.md)仅检验给定位移的约束和压力谱。这里给出与解析位移相容的体力，在内部求解位移、内面法向标量和压力，再量化压力误差。

## 连续平衡方程

[Xu、Peng 和 Wriggers 的三维超弹性 SFVEM](https://www.vemhub.com/167.html)以参考构形平衡方程为起点，见[原文](https://www.vemhub.com/wp-content/uploads/2024/05/Stabilization-free-virtual-element-method-for-3D-hyperelastic-problems.pdf)式 (5)–(7) 及高阶梯度投影部分。下述制造解、压力误差分解与局部载荷积分是本项目的验证设计。

取边长 1 m 的立方体，坐标按米代入，压力按 Pa 计。全边界给定位移 $u=(Y^2/4,0,0)$。$F=I+(Y/2)e_x\otimes e_y$，$J=1$。取 $E=1200$ Pa、$\nu=0.5$，即 $\mu=400$ Pa。分裂 Neo-Hookean 的等容部分和独立压力在 $J=1$ 时满足

$$
P=\mu F-\left(\frac{\mu}{3}\operatorname{tr}(F^TF)+p\right)F^{-T}.
$$

选择 $p=100X+120Y^2+C$，得到参考体力

$$
b=-\operatorname{Div} P=(-100,\;770Y/3,\;0)\ {\rm N/m^3}.
$$

其中 $F^{-T}_{21}=-Y/2$ 产生 $-50Y$ 的横向贡献。若位移和体力同时乘载荷因子 $t$，对应的连续压力为 $100tX+t(385-25t)Y^2/3+C$。因此中间步的压力不能由终态直接等比缩放。`shear_equilibrium` 在 5 个载荷因子、3 个常数偏置和 15 个点上用四点中心差分求散度。沿每个方向，$P$ 至多三次，该差分可消去截断误差。

## 仿射体力的节点力

`body` 可以给出参考场 $b(X)=b_0+G(X-X_0)$。`src/core/vem3d_case.cpp` 在内面富集完成后、分区前积分一次。`src/physics/vem3d_element.cpp` 的 `affine_body_load` 使用与体积权重一致的几何分片。对每个面，用单元顶点均值、面顶点均值和相邻两点构造四面体 $T$。在该片上取线性插值，节点 $a$ 的贡献为

$$
f_a^T=\int_T\lambda_a b\,dV=\frac{|T|}{20}\left(b_a+\sum_{j=1}^4 b_j\right).
$$

两个辅助均值点的力按对应顶点数均分，等价于对均值插值作转置。仿射虚位移可以逐片精确重现，因此合力和一次矩精确。一般虚位移采用上述分片近似。这里没有增加刚度、质量矩阵或求解自由度。共享内面心属于富集后的真实节点，必须保留其物理力，随后由随动映射计算广义力和相应的几何切线。

## 压力基准与积分

`pressure_pin` 固定一个代数压力，全边界位移问题中的常数 $C$ 仍可任意选择。`src/physics/vem3d.cpp` 的 `report` 在能量归约中同时累加 $\sum_K V_Kp_K$ 和 $\sum_K V_K$。每个单元只出现一次，包含被固定的单元。原始压力继续用于反力和应力。CSV 的 `pressure_mean` 记录两者之比，VTU 的 `pressure_zero_mean` 记录 $q_K=p_K-\bar p_h$。该操作使用全域参考体积，多个独立压力基准需要分连通体处理。

解析零均值压力 $q=100X+120Y^2-90$。对每个挤出柱体，底面有向边和原点张成三角形，端点坐标记为 $(x,y)$ 与 $(x',y')$。其有向面积为 $(xy'-x'y)/2$，三角形上的 $X$ 和 $Y^2$ 均值分别为 $(x+x')/3$ 和 $(y^2+yy'+y'^2)/6$。按有向面积加权求单元均值 $m_K$。单位立方体上

$$
E_{\rm mean}^2=\sum_K V_K(q_K-m_K)^2,\qquad
\|q_h-q\|_{L^2}^2=E_{\rm mean}^2+\frac{6340}{3}-\sum_K V_Km_K^2.
$$

后两项的差是分片常数空间的最佳逼近误差。只比较单元中心会遗漏这部分。表中误差均除以总参考体积的平方根，单位为 Pa。

## 数值核验

单进程独立稠密 Newton 驱动使用生产单元核、随动映射和完整几何切线。计算中只固定边界角点与第一个单元压力。均匀网格每轴 $N$ 等分，非均匀网格的内部坐标为 $(i+0.15(-1)^i)/N$。每类各三档。下表给出回归参考，生产 PETSc 求解通过 `tests/verify_vem3d.py` 的 `pressure_refinement` 逐项核对。

| 网格 | N | 单元数 | 压力 L² 误差 | 单元均值误差 | 原始顶点最大分量误差 (m) |
|---|---:|---:|---:|---:|---:|
| 均匀 | 2 | 8 | 33.12256 | 22.55594 | 0.0194274 |
| 均匀 | 3 | 27 | 22.00843 | 14.76317 | 0.0036524 |
| 均匀 | 4 | 64 | 15.91895 | 10.12816 | 0.0026317 |
| 非均匀 | 2 | 8 | 34.56920 | 22.05920 | 0.0190584 |
| 非均匀 | 3 | 27 | 23.38624 | 16.10632 | 0.0058431 |
| 非均匀 | 4 | 64 | 17.26233 | 10.92024 | 0.0040822 |

表中位移误差取所有原始顶点和分量的最大绝对误差。回归日志另列各原始顶点误差向量二范数的最大值 `u_max`。按名义尺度 $1/N$，用 $\log_2(E_2/E_4)$ 计算的压力观测阶分别为 1.057 和 1.002。零内点初值下，一次施加完整边界位移会使部分均匀网格初始投影 $J$ 非正。把 27 和 64 单元分两步加载后可达同一终态。

混合柱体测试把正方形中心周围四个直角切去并填入菱形，沿厚度挤出两层。8 个五棱柱与 2 个菱形柱共享 21 个内面心，压力差在两层相同。独立求解的末态压力谱有一个常压力零模，无额外零模，$\beta=0.446405$。该单网格结果和两组小型加密结果尚不能给出任意多面体的统一稳定下界，也没有测量并行加速比。

## 复现与扩展

在仓库根目录使用 Release 构建和 PETSc 3.23.7。指定一个尚不存在的输出目录。可同时查看[双进程换基准算例](../../cases/vem3d/sfvem_pressure_shear.yaml)。

```bash
ctest --test-dir build/release -R '^vem3d_element$' --output-on-failure
python3 tests/verify_vem3d.py --executable build/release/eonsim-vem3d \
  --mpiexec mpiexec --pressure-study results/pressure-shear
```

组装对照使用无预条件 FGMRES，重启长度 320 覆盖最多 288 个自由未知量。每轮做两遍正交化，并按当前矩阵复核线性残差。这一配置仅用于小规模对照。换基准算例使用 MatShell 和 GAMG。程序保留生成的 YAML、分区 VTU、PVTU 和 CSV。可比较 `pressure_shear_0.15_2` 与 `sfvem_pressure_shear` 的终态。前者以首单元为基准，后者以末单元为基准并采用 Matrix-Free 和 GAMG。检查场值时按 `GlobalId` 对齐，位移与去均值压力应相同，支承反力允许随压力常数改变。进一步的验证可以保持体力和外边界不变，逐级加密混合柱体，分别研究两项压力误差。

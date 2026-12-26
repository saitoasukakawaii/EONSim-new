---
title: "三维结构拓扑优化中的密度滤波与梯度回传"
description: "从固定载荷下的应变能推导柔度梯度，核对跨分区的体积约束。"
contentStatus: draft
algorithm: "SIMP / OC"
sourceReferences: ["src/topopt/optimizer.cpp", "src/topopt/density.cpp", "src/topopt/halo.cpp"]
eonsimCommit: "5fcbb81087ca24260f4e2dcb43a5a7beea742554"
---

# 三维结构拓扑优化中的密度滤波与梯度回传

本文面向已有有限元基础的开发者，说明如何让分区后的梯度与串行离散目标一致。推导限于小应变线弹性、齐次位移约束和与设计无关的力。

## 从平衡方程得到柔度导数

对设计单元，设参考体积为 $V_i$，形心为 $c_i$，设计密度为 $x_i$。正半径 $r$ 下，定义

$$
w_{ij}=V_j\max(0,1-\lVert c_i-c_j\rVert/r),\quad
H_{ij}=w_{ij}/\sum_k w_{ik},\quad \rho_i=(Hx)_i.
$$

求和只遍历设计区。固定实心和空洞分别取常数 1 和 0。组装时保持泊松比不变，杨氏模量乘以 $s_i=\epsilon+(1-\epsilon)\rho_i^p$。对自由度上的平衡方程 $K u=f$ 求导，有 $K\,du=-(dK)u$。利用刚度矩阵的对称性，

$$
C=f^T u=2\sum_i U_i,\qquad
dC=-u^T(dK)u,\qquad
\frac{\partial C}{\partial \rho_i}=-2U_i\frac{s_i'}{s_i}.
$$

$U_i$ 是当前单元积分应变能，已包含体积与刚度倍率。再乘一次体积会使大小不同的单元获得系统性偏差。

## 为什么必须做转置通信

边界附近的归一化分母不同，通常 $H^T\ne H$。柔度和全域体积分数对设计变量的导数分别为 $H^T\nabla_\rho C$ 和 $H^T V/\sum_i V_i$，后一个分母包括固定区。固定区的导数为零。

每个进程只计算自己拥有的物理密度行。设 $E$ 将设计变量复制到需要它的进程，局部滤波为 $H_{loc}$，则反向过程为 $E^T H_{loc}^T$。同一个变量可能出现在多个进程，反向通信必须累加收到的贡献。漏掉这一步会同时改变优化方向和材料用量。

## 实现与验证

[计算源码](https://github.com/saitoasukakawaii/EONSim-new/tree/5fcbb81087ca24260f4e2dcb43a5a7beea742554/src/topopt) 中，`Halo` 根据分区包围盒交换候选邻居，`DensityFilter` 用 k-d 树构造局部稀疏行。`optimize` 从满足预算的均匀设计开始，调用 `solve_scaled_solid`，再计算梯度并按最优性准则更新。乘子二分用全局体积标量。邻域稀疏行和通信索引在迭代间复用。半径过大时，单元邻居数和跨分区通信量均会增加。

[验证脚本](https://github.com/saitoasukakawaii/EONSim-new/blob/5fcbb81087ca24260f4e2dcb43a5a7beea742554/tests/verify_topopt.py) 在非均匀设计上独立构造稠密滤波矩阵，用逐单元材料标签求解正负扰动的普通固体，并从受载面位移计算外力功。运行 `ctest --test-dir build/release -V -R '^topopt_verification$'`，步长 1e-5 时柔度方向导数和中心差分分别为 −1.12131722525 和 −1.12131722461。试验还比较了单进程和双进程下的密度、梯度和位移。未测量大规模扩展效率。

可复核的问题是把梯度误写成 $H\nabla_\rho C$ 时，边界单元的方向导数为何最先偏离独立差分。进一步可比较网格加密时固定物理半径和固定邻居层数的差异。

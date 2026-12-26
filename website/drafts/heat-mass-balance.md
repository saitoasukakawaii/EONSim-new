---
title: "反应热与溶质输运的守恒检验"
description: "用封闭域的解析递推检验双场反应项、时间离散和方程缩放。"
contentStatus: draft
algorithm: "Coupled Galerkin transport with backward Euler"
sourceReferences: ["src/physics/heat_mass3d_element.cpp", "tests/verify_heat_mass3d.py"]
eonsimCommit: "51d1b7a16ed070ec7a0779b6a76d133b8ab5f24f"
---

# 反应热与溶质输运的守恒检验

这篇草稿面向给有限元求解器增加输运方程的开发者。用一个封闭容器即可检查两个耦合块的符号、质量矩阵的时间因子和量纲差异对迭代误差的影响。

## 从反应方程构造验算量

取均匀的温度 $T$ 和浓度 $C$。令速度与外源为零，全部边界绝热且无物质交换。体积热容为 $c_v$，反应每消耗一摩尔溶质释放 $H$ 焦耳。线性反应 $R=\lambda(C-C_0-sT)$ 对应

$$
c_v\dot T=H R,\qquad \dot C=-R.
$$

因此 $I=T+qC$ 保持不变，其中 $q=H/c_v$。若以 $M$ 表示一致质量矩阵，反应项移到左侧后得到

$$
A_R=\lambda\begin{bmatrix}H s M&-H M\\-s M&M\end{bmatrix}.
$$

温度行与浓度行的 $H$ 倍相加为零，右侧常数偏移也应抵消。对空间非均匀的封闭扩散系统，守恒对象变为 $I$ 的体积分。用单元质量矩阵行和计算积分权重可以避免在非均匀网格上误用节点算术平均。

## 验证离散时间层

均匀初值下消去温度，平衡浓度为 $C_*=(C_0+sI)/(1+s q)$。后向欧拉递推给出

$$
C_n=C_*+(C_{\rm init}-C_*)[1+\Delta t\,\lambda(1+s q)]^{-n},\quad T_n=I-qC_n.
$$

把计算结果与此递推对照，可以单独检验离散方程求解误差。检验时间收敛阶还需要与连续指数衰减解比较。只有守恒量正确仍不足以证明反应速率正确。

## 装配、缩放与求解

[单元核](../../src/physics/heat_mass3d_element.cpp) 使用同一积分点的 $M$ 和两项反应导数。[驱动](../../src/physics/heat_mass3d.cpp) 以节点交错方式组装一套矩阵。各进程只积分本地单元，远端行由 PETSc 累加。求解成功、残差检验与 ghost 同步完成后，两个场一起成为后续时间步的历史。

当热容较大时，热方程的右端可能比浓度方程高出多个数量级。[线性求解器](../../src/algebra/linear_system.cpp) 在约束消元后按行最大绝对值归一化，再按每场首个右端的峰值缩放，峰值下限为 1。固定算子复用缩放因子。令 $D$ 表示对角缩放，使用 $DAx=Db$ 求解并检查 $r_s=DAx-Db$ 与 $D^{-1}r_s$，各自使用对应右端计算相对阈值。两项都是全局范数，仍需逐场对照解析解。缓存的边界消元列保留物理单位，新右端先扣除给定边界的贡献，再进行缩放。

## 实测与范围

源码 `51d1b7a` 的 [C++ 单元检验](../../tests/verify_heat_mass3d_element.cpp) 覆盖四类体单元。[双场算例检验](../../tests/verify_heat_mass3d.py) 在 8 个 Hex8 和 16 个 Prism6 上运行。PETSc 3.22.5 Release，1、2 个 MPI 进程，封闭反应的最大节点误差不超过 $2.72\times10^{-12}$。有量纲算例使用 $c_v=4.18\times10^6$ J/(m³·K)，$H=2\times10^5$ J/mol，4 步后双进程 FieldSplit 下温度与浓度的最大节点误差分别约为 $7.60\times10^{-11}$ K 和 $8.10\times10^{-13}$ mol/m³。

[输入与运行说明](../../docs/development/HEAT_MASS_3D.md)和[验证命令](../../docs/development/CODEX_SESSION_LOG.md)给出复现入口。该测试不验证对流占优稳定性或并行扩展性。可将初值改为空间非均匀分布，分别比较逐点不变量与加权积分的变化，检查是否正确处理扩散。

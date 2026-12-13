---
title: "大平移下的 Tet4 结构梯度与独立浮点核验"
description: "用一条真实的结构残量行说明时间映射的消减、相对位移重建和负对照。"
contentStatus: draft
algorithm: "generalized-alpha, Tet4, M94"
sourceReferences:
  - "src/physics/fsi/assembly.cpp"
  - "include/eonsim/time_integration.hpp"
  - "docs/development/CLOSURE_01_02.md"
eonsimCommit: "84dbf2eecae5791a6c5637cbcc16bfa44f120cd4"
---

# 为什么先减去节点运动能改善结构梯度

## 问题

四节点线性四面体近乎平移时，节点位移本身可能远大于决定应变的位移差。把一小段速度增量加到已有位移上，再把各节点的绝对位移乘以形函数梯度求和，会两次遇到消减。仅改最后的求和方式恢复不了时间映射中已丢失的低位。

## 从时间映射到梯度

在参考构形中取节点 i 的接受位移、速度和加速度分别为 $d_i,v_i,a_i$，单位为长度、长度每时间、长度每时间平方。当前未知量为阶段速度 $v_i^*$。记接受步长为 $h$，$q=\beta/\gamma$。消去端点加速度后，阶段位移为

$$
d_i^*=d_i+h(\alpha_f-q)v_i+\alpha_f h^2(1/2-q)a_i+qh v_i^*.
$$

由于 $\sum_i\nabla_X N_i=0$，无量纲位移梯度可以写成

$$
H=\sum_{i=1}^3(d_i^*-d_0^*)\otimes\nabla_X N_i.
$$

先对每项历史量取节点差，再计算右端。锚点 0 的阶段速度也参与求导，但其公共贡献与形函数梯度和相乘后消失。该恒等式依赖平移不变性。壁面弹簧相对固定支座的位移以及 ALE 界面位置仍需绝对值。

## 实现与验证

候选 84dbf2ee 在 FsiStepAssembly 的 gradient_reference 中借用接受历史，按本地 Tet4 连接顺序选锚点。组装与缓存、非缓存方向作用使用同一参考量。所有运算限于单元已有自由度，单元附加存储为常量。没有新增 MPI 归约。未取得正式计时证据。

[算例记录](../../docs/development/CLOSURE_01_02.md) 的 B80 由历史 B79 检查点重启，32 秩，Full P，三次 Newton 更新均为全步。第 2 次校正的 93410 行在旧捕获上的独立 60 位残量差约为正 7.34e−12，在新捕获上约为负 1.81e−14。两者的限值均约为 6.10e−12。新旧校正轨迹可能不同，故同状态下另用八个单元的生产材料核做对照。

独立复核先保留原 FP64 实现。它在新结果的同一行仍有两次超限。另一路保留绝对位移表达，用扩展精度计算阶段位移和梯度，再以原材料表达重建残量。在原件上此方法仍能定位旧失败行，在新一步上最大误差比为 0.0524。两条路径的联合判定仍为失败。不能依据其中一条路径替另一条签发通过。

## 适用范围

这组数据只支持指定的 generalized-alpha M94 单步。跨秩归约、不同编译器及完整新轨迹可能改变舍入。若添加依赖绝对位置的本构或体力项，应单独检查其平移不变性。局部切线、真实线性残量、所有接受态和历史失败负对照均应保留。

## 公式与实现出处

推导从仓库 time_integration.hpp 中 AlphaStep 的 reference、endpoint_rate、displacement_reference 和 displacement_dt 出发。单元应力与缓存方向作用见 src/physics/solid_element.cpp 的 solid_element、solid_prepare_action。独立对照见脚本 fsi_weak_row.py 和 closure_actual.py。

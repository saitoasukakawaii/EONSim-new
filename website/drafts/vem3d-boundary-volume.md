---
title: "非仿射剪切中的常压力为何丢失"
description: "在三维完全不可压缩 SFVEM 中，以共享面通量约束闭合几何体积，推导压力切线并核验变形压力谱。"
contentStatus: draft
algorithm: "Boundary volume for mixed finite-strain SFVEM"
sourceReferences: ["https://www.vemhub.com/167.html", "https://doi.org/10.1007/s00466-024-02501-4", "https://doi.org/10.1016/j.cma.2016.12.020"]
eonsimCommit: "4c178313f34b5bf36326bf439859c4e0bb10e857"
---

# 非仿射剪切中的常压力为何丢失

## 从一个非零的列和开始

[随动面法向](vem3d-follower-face.md)使内面位移修正能跟随角点转动。若外边界封闭且所有允许增量都不改变总体积，压力整体加一个常数应当不影响自由位移方程，即 $B^T\mathbf 1=0$。这里 $B$ 是所有单元体积残量对自由增量的导数。这个条件与单元内部的材料投影秩是两个不同的检查。

在 `tests/verify_vem3d_element.cpp` 的 `nonaffine_pressure_gauge` 中，单位正方形的一侧是截锥，另一侧为立方体。抬升一个角点 0.4 m，面心沿当前法向偏移 0.04 m。固定所有角点，仅允许面心标量改变。原来各单元独立积分投影梯度的行列式。两侧体积行约为 −0.34614006 和 0.34641016 m²，差异远超舍入量级。在该离散中，给全部压力加同一个数会改变面心的平衡。

[Xu、Peng 与 Wriggers 的三维 SFVEM](https://www.vemhub.com/167.html)第 2–3 节给出超弹性运动学和高阶梯度投影。[Chi、Beirão da Veiga 与 Paulino 的有限变形 VEM](https://doi.org/10.1016/j.cma.2016.12.020)在摘要及研究要点中讨论了单元体积变化的精确计算。下面的面扇体积、随动标量与独立压力组合由 EONSim 实现。精确性针对指定的分片线性边界。

## 边界变分与一致切线

对每个面取当前角点均值 $c$。按参考构形的外向绕序连接 $c,y_i,y_{i+1}$。令

$$
a_i=\tfrac12(y_i-c)\times(y_{i+1}-c),\qquad
w_i(v)=(\bar v+v_i+v_{i+1})/3 .
$$

封闭曲面的体积变分是 $DV[v]=\sum_i a_i\cdot w_i(v)$，求和遍历单元全部面扇。共享面两侧的面积向量相反，增量插值一致，因此内面通量成对抵消。随动标量的映射导数也由两侧共同使用。对前述四边形，两个压力行恰为 $\pm\sqrt{1+0.4^2/2}/3$，列和为零。

沿 $X+tu$ 积分 $DV[u]$，面积向量关于 $t$ 为二次多项式。取 $0,1/2,1$ 三点和 $1,4,1$ 权重后除以 6 得到精确几何增量。直接计算扫掠体积可以保留小于参考体积舍入尺度的增量。积分路径只用于代数求值，无须将中点解释为加载历史中的实物状态。

用压缩为正的压力，压力方程 $R_p=V_0-V$，位移残量增加 $-p\,DV$。混合切线的两块耦合互为转置，位移块另含 $-p\,D^2V$。对每片三角形有

$$
Da_i[v]=\tfrac12\big[(v_i-\bar v)\times(y_{i+1}-c)
             +(y_i-c)\times(v_{i+1}-\bar v)\big].
$$

`9b99baa` 在 `src/physics/vem3d_element.cpp` 的 `boundary_flux` 实现同一套几何残量、导数和组装 Hessian。`boundary_action` 按上式直接计算方向作用。全量空间计算后再加随动映射的力加权二阶导。材料偏应力、材料能量及投影积分点的 J 检查保留原定义。

## 验收证据

```bash
g++ -std=c++17 -O2 -DNDEBUG -Iinclude tests/verify_vem3d_element.cpp \
  src/physics/vem3d_element.cpp src/physics/hyperelastic.cpp -o check
./check
exe=./build/release/eonsim-vem3d
"$exe" cases/vem3d/sfvem_boundary_volume.yaml results/shear.pvtu -pressure_history
python3 tests/verify_vem3d.py --executable "$exe" --mpiexec mpiexec
```

`4c17831` 的单元回归中，双块反例恢复一个常压力，额外零模为零，β 约 0.364148。五棱柱试验用 Neo-Hookean 和 HGO-MA 比较组装切线、无矩阵作用和残量中心差分。

[三步剪切](../../cases/vem3d/sfvem_boundary_volume.yaml)以另一组立方体和扩张截锥组成体积为 10/3 m³ 的试件。固定外部运动后，共享角点仅保留沿棱线的滑动。独立消去几何体积约束，再对一个标量求平衡得到下表。切换压力基准应保持压力差与位移，支承反力随基准改变。

| 加载步 | 两单元压力差 (Pa) | 截锥投影 J | 几何体积比 | β |
|---:|---:|---:|---:|---:|
| 1 | 134.22803 | 1.00000131 | 1 | 0.389354 |
| 2 | 275.23774 | 1.00000843 | 1 | 0.405868 |
| 3 | 425.72298 | 1.00002038 | 1 | 0.432128 |

另用单进程临时驱动给定 $u_x=\gamma(Y^2+Z^2)/2$、$u_y=u_z=0$，$\gamma$ 取 0.3、0.6、1。面心修正取解析面心位移与角点均值之差沿随动法向的投影。9 组裁剪 Voronoi、3 组六面体、1 组四面体共 39 个状态，几何约束下均为一个常压力、零额外模态，β 落在 0.268262–0.439336。原投影约束在这组状态中失去常压力，因此其最小正特征值与排除常压力后的结果不属于同一商空间。这些给定位移诊断不证明任意网格族的稳定下界。

## 并行边界与复核

`a42100d` 在 `src/physics/vem3d.cpp` 中按增量所需的完整节点集划分单元和面心。拥有面心不一定拥有全部角点。通信期间仅使用已到齐的增量，跨分区单元及接触待同步完成后各计算一次。压力由本地单元拥有。线性化基态和预条件器刷新相互独立。

[单机基准](../../benchmarks/vem3d/normal_action.md#同步与重叠通信)比较了逐分量结果和时间，未见稳定加速。复核应关注严重翘曲面是否自交、几何体积与材料投影 J 的差异随加密如何变化，以及实际网格的分区等待。当前实现不自动检测所有自交，未测多机整体求解耗时。

---
title: "Taylor–Hood 层级边自由度如何施加边界并写出物理速度"
description: "从一次非零速度边界计算追踪到 MPI 输出和压力稳定性检验。"
contentStatus: draft
algorithm: "Tri3 P2/P1 Taylor–Hood"
eonsimCommit: "9f7ba4c83fe4dd12bcc858480fe7555d97f1b9cc"
---

# Taylor–Hood 层级边自由度如何施加边界并写出物理速度

在二维直边三角形上，用 P2 速度和 P1 压力求解稳态不可压缩 Stokes 方程。速度有顶点、边两类系数，压力仅有顶点系数。求解器按各自空间建立布局，输出时才在同一组可视化点上对两个场求值。

## 一条边上的换基

取端点的重心坐标为 $L_i,L_j$，层级基使用顶点函数 $L_i,L_j$ 和边泡函数 $4L_iL_j$。记端点速度为 $u_i,u_j$，边模式系数为 $b_{ij}$。在边中点有

$$
u_m=\tfrac12(u_i+u_j)+b_{ij}.
$$

对于给定非零的 Dirichlet 速度迹 $g$，先求端点值，再令 $b_{ij}=g(m)-(g(i)+g(j))/2$。写出速度时反向使用同一关系。若直接把边系数标成中点速度，常值速度在边中点就会被错误显示为零。P1 压力则直接由两端压力线性插值。

把层级系数到节点值的变换记为 $T$。弱式对试探和检验函数同时线性，换基后系统为 $T^T A T$，体力向量为 $T^T f$。压力使用相同的顶点基；改变速度表示时，压力规范和离散解的物理含义保持一致。

## 用物理样本检查代数实现

本例先用独立 GL5 积分和稠密方程求解重建速度、压力及边系数，再读取实际 VTU/PVTU 对照。节点基与层级基的物理场最大差为 $4.03\times10^{-14}$ 以内。在一个双进程算例中，两个进程各有速度自由度，压力所有权为 9 和 0。层级边系数与中点速度最大相差 3.5，重建场与独立参考相差 $2.56\times10^{-14}$ 以内。这个布局同时检验本地空字段与远程压力交换。

在线性系统收敛以外，独立检查还计算离散压力 Schur 补相对于压力质量矩阵的广义特征值。在此处三层网格上，每层均仅有一个常数压力零模态，最小正特征值平方根为 0.2831、0.2845、0.2841。以未稳定化的等阶 P1/P1 为负对照，同一检查检测出八个零模态。数值范围限定于这些网格与边界条件。

从仓库根目录运行下列检查；BUILD 表示已经配置的 Release 构建目录。

```sh
ctest --test-dir BUILD -R '^stokes2d_(verification|layout|element)$' --output-on-failure
python tests/test_stokes2d_reference.py
```

速度表示和采样分别在 `src/physics/stokes2d_element.cpp` 和 `src/fem/taylor_hood_space.cpp`。生产算例见 `cases/recipes/generate.py stokes_patch`；实际命令、场差、谱和收敛结果见 `docs/research/data/fem-gen-15-16/`。可以将非零边界改为常值，预测对应边系数，然后用输出中的速度和速度系数两组数组分别核对。

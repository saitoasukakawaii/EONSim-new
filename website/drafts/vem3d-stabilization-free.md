---
title: "三维固体虚拟元怎样识别额外零能模态"
description: "从立方体的混合面矩、投影应变的秩和非仿射剪切解检查无稳定项离散。"
contentStatus: draft
algorithm: "First-order solid SFVEM with piecewise linear face traces"
sourceReferences: ["https://doi.org/10.1016/j.cma.2024.116826", "https://doi.org/10.1007/s00466-024-02501-4"]
eonsimCommit: "14b8d5b606977a0546b42deeb7c5b217df467c33"
---

# 三维固体虚拟元怎样识别额外零能模态

令立方体为 $[-1,1]^3$，给顶点施加 $u_x=a xyz$，其余分量为零。各面平均位移都为零，常梯度看不到这个变形。直接删除低阶 VEM 的稳定能会让它成为非物理零能模态。一次梯度投影也缺少表征 $yz$ 的自由度。这个例子能区分三种只用顶点位移的离散，也说明为什么通过均匀拉伸测试仍需检查非仿射模式。

## 从边界矩得到二次梯度

设 $E$ 为参考单元，$V$ 为其体积，$n$ 为外法向。仿射投影 $\Pi u$ 保持顶点平均位移，梯度取边界通量除以 $V$。令 $r=u-\Pi u$。采用增强空间矩条件 $(r,p)_E=0$，其中 $p\in P_1(E)$。对任一 $q\in P_2(E)$，分部积分给出

$$
(\partial_j u,q)_E=(\partial_j\Pi u,q)_E+
\int_{\partial E} r q n_j\,dS.
$$

这里 $(r,\partial_j q)_E$ 因矩条件消失。实现参考 Xu 等关于三维线弹性与超弹性的梯度投影。与两篇论文中整面一次投影的处理不同，EONSim 令面顶点平均点的位移等于顶点位移均值，再在相邻边与该点形成的每个三角形上作线性插值。共形共享面使用相同的迹。面上三次求积可精确计算右端。面心与单元顶点平均点只用于积分。

例如在 $x=1$ 面，$r_x/a$ 的插值为 $\operatorname{sgn}(yz)\min(|y|,|z|)$。它与 $yz$ 的积分是 $8/15$。两端贡献相加，除以 $\int_E y^2z^2\,dV=8/9$，得到投影的 $\partial_x u_x=(6a/5)yz$。另两项由轮换坐标得到。各向同性线弹性应变能为 $16a^2(\lambda+4\mu)/25$。这个数值检验的是离散面矩，不代表三次位移精确再现。

## 何时拒绝一个单元

在平移和尺度归一化的坐标上取十个单项式组成列向量 $m$，通过 $G=V^{-1}\int_E mm^T\,dV=LL^T$ 得到正交归一基 $\phi=L^{-1}m$。第一个模态单独保留已知的平均梯度。其余九个模态应消去所有仿射场。每个模态的对称梯度有六个独立分量，剪切分量乘 $\sqrt{2}$ 以保持张量内积。拼接得到 $60\times 3n_v$ 的应变矩阵 $B$。

参考构形必须有且仅有六个刚体模态，即 $\operatorname{rank}B=3n_v-6$。$n_v\le22$ 只是一项必要条件。正八棱柱只有 16 个顶点，交替变化仍可能被二次矩消掉。代码用列选主元、二次正交化的 Gram–Schmidt 直接检查无量纲 $B$，以首个主元范数的 $10^{-10}$ 为相对阈值。病态矩矩阵、仿射再现失败或秩不符都会在组装前报告单元编号。各进程同步错误，包括空分区。

## 能量、残量与一致切线

令 $b_a(X)$ 为第 $a$ 个顶点形函数的投影梯度，$F=I+\sum_a u_a\otimes b_a$。超弹性通过参考体积求积计算

$$
U=\sum_s w_s\Psi(F_s),\qquad
f_{ai}=\sum_s w_s P_{iJ}(F_s)b_{aJ}(X_s),\qquad
K_{ai,bk}=\sum_s w_s b_{aJ}(X_s)
\frac{\partial P_{iJ}}{\partial F_{kL}}(F_s)b_{bL}(X_s).
$$

重复的空间指标求和，$w_s$ 含参考体积。由于 $b_a$ 固定，能量、内力和切线采用同一积分规则即可对离散能量一致求导。线弹性借助十个模态的正交性逐模态累加刚度。有限变形的 $J$ 必须在还原物理梯度后计算。每个积分子四面体用 14 个正权点，五次多项式精度足以积分四次的 Gram 矩阵。一般的超弹性能量及最高六次的 $J$ 仍为近似积分。最小采样 $J$ 不能证明整个单元处处正定向。

## 实现与代价

主线 `14b8d5b` 中 `src/physics/vem3d.cpp` 的 `solve` 在拥有该单元的进程调用 `project`。`src/physics/vem3d_element.cpp` 中 `quadratic_projection` 构建几何缓存，`check_strain_rank` 核对秩。`evaluate` 经 `projected_response` 计算各积分点的响应。试步出现非正 $J$ 时全部进程一起拒绝，收敛后 `report` 才写入应力和行列式统计。顶点映射和共享节点装配沿用原有分区。

记面环边数之和为 $s$，积分点数为 $14s$。每单元缓存十组顶点梯度、积分几何以及原有仿射补矩阵，空间为 $O(10n_v+s+n_v^2)$。超弹性显式生成局部切线的代价为 $O(14s\,n_v^2)$，不跨迭代保存材料四阶张量。普通六面体有 336 个采样点。尚无大网格吞吐量对比。

## 非仿射验算

[单元回归](../../tests/verify_vem3d_element.cpp)检查上述 $xyz$ 模式、六个刚体模态、四面体等价性、纤维材料方向导数和局部翻转。主线实现对应的 [Release 选测](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/52914758953) 通过 7 项。两单元扭转的 1、2 进程应变能均为 0.2 J。这是离散扭转补丁，不用于推断任意方截面杆的自由翘曲。

后续提交 `9f1b66f` 在 $[0,2]\times[0,1]^2$ 上给出[非仿射剪切](../../cases/vem3d/sfvem_shear.yaml)。取 $u_z=a xy$，$a=0.1\,\mathrm{m}^{-1}$，$\mu=480$ Pa，$g=a(y,x,0)$。此时 $J=1$，对数体积项的 Neo-Hookean 模型有

$$
P=\mu(e_z\otimes g+g\otimes e_z),\quad
\operatorname{Div}P=0,\quad
\sigma=P+\mu|g|^2e_z\otimes e_z .
$$

固定 $x=0$，其余表面按 $PN$ 的一次矩给节点力。总应变能为 $\mu a^2(10/3)/2=8$ J。两个单位立方体的平均 $\sigma_{zz}$ 分别为 3.2 和 12.8 Pa。若先平均梯度再算应力，会漏掉梯度的方差。此例可检验非线性应力恢复的积分顺序。运行命令见[求解器说明](../../docs/development/VEM3D.md)，验证范围见[会话日志](../../docs/development/CODEX_SESSION_LOG.md#2026-12-31--三维固体-sfvem)。两组补丁还需要网格加密试验补充。

## 畸变网格上的制造解

在单位立方体上取 $u=(a|X|^2,0,0)$，$a=0.01$ m⁻¹，$\lambda=\mu=480$ Pa。给全部边界指定解析位移，体力为 $-2a(\lambda+4\mu)e_x$。四边形网格的内部点沿两个方向交错偏移 $0.12h$，再沿第三方向等距挤出。`sfvem_refinement` 独立使用底面多边形的面积矩求体积和形心。解析应力是一次场，故单元常应力与解析应力的内积可在形心精确积分，解析应力模方则在整个立方体上解析积分。这样计算的 L² 误差包含单元内应力变化。自由节点位移采用离散欧氏范数。两者的误差均以各自的解析解范数归一化。单一挤出网格族不能说明一般多面体的稳定性或近不可压缩行为。

## 参考文献

1. B.-B. Xu, P. Wriggers. [3D stabilization-free virtual element method for linear elastic analysis](https://doi.org/10.1016/j.cma.2024.116826). 重点参照式 (51)–(59) 和第 6.1 节。[VEMHub 入口](https://www.vemhub.com/90.html)。
2. B.-B. Xu, F. Peng, P. Wriggers. [Stabilization-free virtual element method for 3D hyperelastic problems](https://doi.org/10.1007/s00466-024-02501-4). 重点参照式 (41)–(52)、(75)–(77)。[VEMHub 入口](https://www.vemhub.com/167.html)。

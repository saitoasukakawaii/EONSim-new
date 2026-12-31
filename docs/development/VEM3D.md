# 三维多面体固体 VEM

`eonsim-vem3d` 是与独立固体 FEM 并列的 C++ 求解器。`EONSim::vem3d` 使用自己的多面体网格、边界积分、单元投影和时间驱动，共用 `hyperelastic.hpp`、PETSc 及 `NonlinearSystem`。原有 `eonsim -case …` 和固体 FEM 输入口保持不变。代码从 `85c47ee` 主线独立开发，无需二维 VEM 分支或第三方 VEM 代码。

## 运行

按仓库[环境说明](../../README.md#环境与构建)恢复 PETSc 3.23.7 和 MPI。以下命令从仓库根目录运行。

```bash
cmake --preset release -DBUILD_TESTING=ON
cmake --build --preset release --target eonsim-vem3d verify_vem3d_element verify_vem3d_contact verify_vem3d_scaling
mpiexec -n 2 ./build/release/eonsim-vem3d cases/vem3d/fiber_layers.yaml results/fiber_layers.pvtu
mpiexec -n 2 ./build/release/eonsim-vem3d cases/vem3d/sfvem_twist.yaml results/twist.pvtu
mpiexec -n 2 ./build/release/eonsim-vem3d cases/vem3d/sfvem_shear.yaml results/shear.pvtu
mpiexec -n 2 ./build/release/eonsim-vem3d cases/vem3d/oblique.yaml results/oblique.pvtu
mpiexec -n 2 ./build/release/eonsim-vem3d cases/vem3d/sliding_impact.yaml results/slide.pvtu
ctest --preset release -R '^vem3d_.*$' -V
```

在 ParaView 中打开 `results/oblique.pvd`，用 `Warp By Vector` 选取 `displacement`，缩放因子设为 1。刚性平面的单位法向为 (0, 0.6, 0.8)，可用平面上的点 (0, −0.0072, −0.0096) 定位。平面不写入实体网格。`results/oblique.csv` 包含 30 个收敛步，峰值接触合力约为 127.199 N，出现在 0.04 s。命令末尾可加 `-snes_monitor`。默认解法沿用仓库的 SNES 回溯 Newton 和 SuperLU_DIST。

## 输入契约

采用单文档 YAML，统一使用 SI 单位。键名区分大小写。输入网格需预先共形，几何检查覆盖单元及共享拓扑，不进行任意单元之间的几何相交检测。

| 顶层字段 | 约定 |
|---|---|
| `points`、`cells` | 坐标为 `[X,Y,Z]`。每个单元是面环数组，面环为全局顶点整数编号，从 0 开始，首点不重复。每个面可独立选取绕向。支持闭合凸多面体、平面凸多边形和一致的共线分段。共面相邻单元须共享同一整面和节点编号。 |
| `formulation` | 整个网格统一取 `standard`（默认）或 `sfvem`。两者均只有顶点位移自由度。 |
| `model`、`young`、`poisson`、`material_parameters` | 均匀材料在顶层给定。E > 0，−1 < ν < 0.5。模型及参数见下表。 |
| `materials`、`cell_materials` | 多材料时同时给出非空材料表和编号数组。按 `cells` 顺序每单元一个零基材料编号。禁止混用顶层模型、模量、泊松比、密度或本构参数。 |
| `steps`、`max_iterations` | 正整数，默认分别为 1 和 40。静力步 s 的位移和外力乘以 s/steps；罚面固定。SNES 绝对和相对容差均为 10⁻¹⁰，另做物理场验收。 |
| `dt`、`density`、`velocity` | 省略 dt 表示静力。正 dt 选择固定步长的隐式 Newmark 法，必须给正密度 (kg/m³)。初始位移为零，初速按 `[节点,vx,vy,vz]` 给定，省略为零。动力学外力从初始时刻起保持全值，按节点质量和初值净力计算初加速度。 |
| `dirichlet` | 每行 `[节点,分量,位移]`。分量 0/1/2 表示 X/Y/Z，不可重复。动力学约束分量位移、初速必须为零。静力每个连通实体须由位移约束消除六个刚体模态，不依赖接触消除奇异性。 |
| `loads`、`body`、`traction` | 分别为 `[节点,Fx,Fy,Fz]` 行数组 (N)、常体力向量 (N/m³)、`{face: [节点…], value: [tx,ty,tz]}` 数组 (Pa)。体力不会再乘密度。面力方向固定，按参考面积积分，重复加载会叠加。 |
| `contact` | 可选单组接触。`type` 为 `plane`（默认）、`deformable` 或 `self`。`penalty` 是每单位参考面积的正刚度 (N/m³)，`faces` 选取若干不重复的从面，用节点集合指定完整外表面。 |
| `output_interval` | 0 为默认，只输出终态和 CSV。正整数按间隔采样并总是保留最后一步，额外生成 PVD 索引。 |

## 分层固体与纤维材料

[双层杆](../../cases/vem3d/layered.yaml)从左到右为软层和硬层。编号顺序可与单元顺序不同。两层共享界面节点，界面位移连续。把 `dt: 0.01` 加到算例顶层可改为阶跃加载，动力学要求每条材料均有正密度。异质接触双体仍须按接触类型分别定义主、从面。

```yaml
materials:
  - {model: linear, young: 4000, poisson: 0, density: 6}
  - {model: linear, young: 1000, poisson: 0, density: 2}
cell_materials: [1, 0]
```

材料表每行与均匀输入共用下列字段。各模型的能量和系数单位见[三维固体材料](../../README.md#三维固体材料)。有参数的模型允许在 `material_parameters` 中另给 `volume`，取 `st91`（默认）、`m94` 或 `quad`。其余模型不接受该映射。

| `model` | `material_parameters` 必填键 |
|---|---|
| `linear`、`neo_hookean`、`nhk_m94`、`nhk_st91`、`nhk_quad`、`stvk`、`modified_stvk` | 无 |
| `mooney_rivlin` | `c1, c2` |
| `hgo`、`hgo_ma` | `fiber, sheet, a4, b4, a6, b6, kappa` |
| `guccione` | `fiber, sheet, c, bf, bs, bfs` |
| `ho`、`ho_ma` | `fiber, sheet, a, b, a4f, b4f, a4s, b4s, afs, bfs, k` |

`fiber`、`sheet` 是参考构形中以全局 XYZ 表示的单位向量。HGO 两族可不正交，弥散系数范围为 [0, 1/3]。Guccione 和 HO 要求正交。方向在每条材料内固定。可通过不同条目为不同单元指定方向。[受限拉伸算例](../../cases/vem3d/fiber_layers.yaml)中第二层的 `sheet` 沿拉伸方向。输入数值仅用于验证。

默认 `standard` 对所有模型采用 E/(1+ν) × V^(1/3) 作为非仿射稳定项的刚度。对于由独立参数定义剪切响应的本构，仍须给出 E 和 ν 以确定体积响应和默认算法的稳定尺度。应对具体问题检查网格敏感性。体力按参考体积施加，材料分区只影响质量和本构，不改变给定体力的单位。

## 无稳定项梯度投影

在算例顶层设置 `formulation: sfvem`。C++ 调用者可用 `Options::formulation` 或向 `project` 传入第三个参数 `Formulation::sfvem`。不改变网格、节点数、质量、载荷或材料表。原有算例默认采用常梯度加稳定项。

本实现参考 VEMHub 收录的[三维线弹性](https://www.vemhub.com/90.html)和[三维超弹性](https://www.vemhub.com/167.html)工作。位移仍为一阶，参考梯度投影到三维二次多项式空间 P₂。面迹采用 EONSim 的分片线性三角扇，面心位置和位移都取该面顶点的算术平均值。该处理保留四边形面上的混合矩，与论文采用的整面一次投影有区别。无额外代数稳定能，也不引入内部未知量。

- 十个正交梯度模态各有六个独立应变分量。顶点数 n 须满足 3n−6 ≤ 60。初始化还要求每个单元的无量纲投影应变矩阵数值秩恰为 3n−6。即使 n ≤ 22，正八棱柱等构形也会失败。错误带有单元编号。请检查网格分割或显式改用 `standard`，求解器不会静默切换。
- 线弹性按正交模态计算刚度。超弹性在参考构形的每个积分点计算能量、一阶 Piola 应力和一致切线。积分子四面体采用 14 点五次精度公式，普通六面体有 336 个积分点。非线性响应为数值积分近似，计算量高于常梯度公式。
- 试算时任一积分点 J ≤ 0 就拒绝该次评价。正的采样最小值无法排除积分点之间的翻转。秩检验只针对参考构形的小应变算子，不保证有限变形下的切线正定或近不可压缩时无锁定。

## 接触和摩擦

[平面压入](../../cases/vem3d/contact.yaml)沿用 `normal` 和 `offset`。法向归一化后指向允许区域，间隙为 `g = n·(X+u) − offset`，距离单位为 m。以下是[自由双体斜撞](../../cases/vem3d/sliding_impact.yaml)的接触段。

```yaml
contact:
  type: deformable
  faces: [[8,9,13,12]]
  master_faces: [[3,7,6,2]]
  search_distance: 1
  penalty: 4000
  friction: 0.3
  tangential_penalty: 1000
```

1. `deformable` 的两片外表面分属不同连通实体。`self` 的两片表面属于同一连通实体，不能共用顶点，也不能同时接触同一单元。每侧只选一个实体。选择初始相对、没有相互穿透的面片，令较细的一侧做从面，主面应覆盖预计滑动范围。法向从实体外表面的真实绕向确定。
2. `search_distance` 为正，单位 m。按参考构形的包围盒建立候选。每步从面最大位移无穷范数与主面最大位移无穷范数之和不得超过该值，包含两体共同平移。越界会拒绝试算或终止该步。过大的值会增加候选、通信和矩阵空间。
3. 变形后的多边形主面按顶点平均点分成三角形。每个从节点选取包含正交投影且绝对间隙最小的一个扇区，共边上只计一次。无有效投影时脱开。法向力大小为 `N = penalty × A × max(−g,0)`，A 为从节点分摊的参考面积。罚法允许有限穿透，冲击需检查时间步、刚度和网格敏感性。
4. 默认无摩擦。有摩擦时同时指定正的 `friction`（无量纲）和 `tangential_penalty` (N/m³)。切向弹簧随主面转动，切向力限制为 `friction × N`。首次闭合只计该增量的闭合部分。每次 Newton 试算从上次收敛状态出发，脱开后清空弹簧。粘滑切换处切线可不连续，避免强制使用对称线性解法。
5. 这是单向点到面的离散接触。没有全表面自动自碰撞、边对边或连续碰撞检测。时间步过大可能漏碰。主面扇区折叠及持续摩擦时跳到非相邻主面会触发拒绝。面内大滑移和尖角处须细化并核查步长。

## 输出与接口

- `.pvtu` 引用每个进程的 ASCII `.vtu`，VTK 类型 42，保留参考坐标及向外的原始多面体面环。`GlobalId` 对应输入的节点或单元编号。共享节点会在多个分片出现，跨片求和须按原始编号去重。每个单元只在一个分片出现。`material_id` 保留原始材料编号，均匀材料为 0。
- 节点场为 `displacement`、`velocity`、`acceleration`、`reaction`、`contact_force`。约束反力是消元前的内力加惯性力减外载和接触力，自由分量记零。单元场 `J` 和 `cauchy` 分别为投影变形梯度行列式、行主序 9 分量材料 Cauchy 应力 (Pa) 的参考体积加权平均值。应力不含稳定力。`J_min` 是该单元积分点的最小 J，`standard` 下等于 `J`。
- CSV 的 `time` 是静力载荷因子或动力学时间 (s)。`residual` 是约束替换后的残量二范数。`min_J` 是全局各单元 `J_min` 的最小值。`strain_energy` 在 `standard` 下含稳定能，`kinetic_energy`、`contact_energy` 单独列出 (J)。接触储能包括法向和弹性切向部分。`domain_rejections` 记录拒绝的试探评价。失败返回非零，重复运行请用不同的输出名。
- CSV 的 `contact_force` 和 `friction_force` 分别将从节点的法向和切向力大小相加 (N)。VTU 的 `contact_force` 是实际节点力向量，含主面的反力。两体合计应平衡。`active_nodes`、`sliding_nodes` 只计从节点。`friction_dissipation` 是本步库仑滑移耗散 (J)，求和得到累计值。
- C++ 接口见 [vem3d.hpp](../../include/eonsim/vem3d.hpp)。PETSc 初始化后集体调用 `read_case`，再调用 `solve` 读取收敛步或 `run` 写文件。`solve` 的回调仅访问本进程数据，不得包含通信。根进程读入、预处理并散发网格，求解阶段各进程只保存本地单元、所用材料、拥有节点和共享副本。C++ 均匀材料使用 `Options`。有显式材料表时从 `Partition::materials` 按 `Cell::material_id` 读取。自建分区需自行完成节点质量集总。

## 回归与限制

| 算例 | 核对量 |
|---|---|
| [无稳定项扭转](../../cases/vem3d/sfvem_twist.yaml) | 两个单位立方体的离散扭转补丁，末态力矩 4 N·m、应变能 0.2 J。1、2 进程核对反力、平均 J 和积分点最小 J |
| [无稳定项剪切](../../cases/vem3d/sfvem_shear.yaml) | Neo-Hookean 非仿射解 u_z = 0.1xy，J = 1。末态应变能 8 J，两个单元的平均 σ_zz 分别为 3.2、12.8 Pa。1、2 进程比较位移、反力及完整应力 |
| [畸变网格加密](../../tests/verify_vem3d.py) | `sfvem_refinement` 用交错偏移 0.12h 的四边形沿 z 挤出 8、64、512 个六面体。双进程计算二次制造解，检查自由节点相对位移误差、分片常应力的相对 L² 误差和全局最小 J |
| [双层杆](../../cases/vem3d/layered.yaml) | 静力界面与端部位移 0.04、0.05 m，反力 −40 N。动力学按两个截面自由度的 Newmark 离散解核对 |
| [纤维层受限拉伸](../../cases/vem3d/fiber_layers.yaml) | NHK-QUAD 与 HGO-MA 串联，按轴向平衡独立反解伸长比，检查横向支反力和应变能 |
| [四单元拉伸](../../cases/vem3d/tension.yaml) | Neo-Hookean，末态 J = 1.25，支座反力 −225 N |
| [双单元压入](../../cases/vem3d/contact.yaml) | StVK，J = 0.9，接触合力 171 N，检查共享接触节点和空分区 |
| [五棱柱](../../cases/vem3d/prism.yaml) | M94，各向均匀伸长 1.1 倍，J = 1.331 |
| [杆振动](../../cases/vem3d/vibration.yaml) | 初速、体力和节点力，逐步对比单自由度 Newmark 离散解 |
| [垂直冲击](../../cases/vem3d/impact.yaml) | 线弹性体与罚平面，逐步检查开闭、反弹及能量 |
| [斜面冲击](../../cases/vem3d/oblique.yaml) | 自由超弹性体，检查三维法向、接触冲量、动量、应力与串并行一致性 |
| [平面摩擦](../../cases/vem3d/friction.yaml) | 法向 50 N，切向从 10 N 升至 15 N，累计耗散 0.375 J |
| [双体受压](../../cases/vem3d/bodies.yaml) | 两柔性层与罚弹簧串联，接触合力 100 N，1/2/4 进程。另测两侧模量比 1∶2 的双体受压 |
| [U 形体自接触](../../cases/vem3d/self_contact.yaml) | 两臂闭合 0.11 m，初始缝宽 0.10 m，最终 50 N。另用等效载荷释放两侧共 8 个法向自由度 |
| [双体斜撞](../../cases/vem3d/sliding_impact.yaml) | 30 步 Neo-Hookean 自由碰撞，核对逐步力矩、冲量、摩擦限、材料应力、能量和脱离 |

[固体测试](../../tests/verify_vem3d.py)还生成四层正五棱柱，体力使第一层首次 Newton 试算出现非正 J，检验共同回溯。[接触测试](../../tests/verify_vem3d_interfaces.py)另含线弹性自由碰撞、力控自接触和非法输入。计算采用一阶位移型投影和正的集总质量。近不可压缩时可能锁定。投影 J 为正不能保证任意局部面始终无翻转。暂未实现变步长重试、重启或 FSI。普通 YAML 路径仍按输入顺序均分单元。分布式规则网格基准及实际并行边界见[扩展测试](VEM3D_SCALING.md)。

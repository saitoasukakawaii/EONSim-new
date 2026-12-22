# 三维多面体固体 VEM

`eonsim-vem3d` 是与独立固体 FEM 并列的 C++ 求解器。`EONSim::vem3d` 使用自己的多面体网格、边界积分、单元投影和时间驱动，共用 `hyperelastic.hpp`、PETSc 及 `NonlinearSystem`。原有 `eonsim -case …` 和固体 FEM 输入口保持不变。代码从 `85c47ee` 主线独立开发，无需二维 VEM 分支或第三方 VEM 代码。

## 运行

按仓库[环境说明](../../README.md#环境与构建)恢复 PETSc 3.23.7 和 MPI。以下命令从仓库根目录运行。

```bash
cmake --preset release -DBUILD_TESTING=ON
cmake --build --preset release --target eonsim-vem3d verify_vem3d_element
mpiexec -n 2 ./build/release/eonsim-vem3d cases/vem3d/oblique.yaml results/oblique.pvtu
ctest --preset release -R '^vem3d_(element|solid)$' -V
```

在 ParaView 中打开 `results/oblique.pvd`，用 `Warp By Vector` 选取 `displacement`，缩放因子设为 1。刚性平面的单位法向为 (0, 0.6, 0.8)，可用平面上的点 (0, −0.0072, −0.0096) 定位。平面不写入实体网格。`results/oblique.csv` 包含 30 个收敛步，峰值接触合力约为 127.199 N，出现在 0.04 s。命令末尾可加 `-snes_monitor`。默认解法沿用仓库的 SNES 回溯 Newton 和 SuperLU_DIST。

## 输入契约

采用单文档 YAML，统一使用 SI 单位。键名区分大小写。输入网格需预先共形，几何检查覆盖单元及共享拓扑，不进行任意单元之间的几何相交检测。

| 顶层字段 | 约定 |
|---|---|
| `points`、`cells` | 坐标为 `[X,Y,Z]`。每个单元是面环数组，面环为全局顶点整数编号，从 0 开始，首点不重复。每个面可独立选取绕向。支持闭合凸多面体、平面凸多边形和一致的共线分段。共面相邻单元须共享同一整面和节点编号。 |
| `model`、`young`、`poisson` | 单种均匀材料。`linear` 为小应变线弹性，`neo_hookean`、`nhk_m94`、`stvk` 为有限变形模型。E > 0，−1 < ν < 0.5。材料能量与[固体模型](../../README.md#三维固体材料)一致。 |
| `steps`、`max_iterations` | 正整数，默认分别为 1 和 40。静力步 s 的位移和外力乘以 s/steps；罚面固定。SNES 绝对和相对容差均为 10⁻¹⁰，另做物理场验收。 |
| `dt`、`density`、`velocity` | 省略 dt 表示静力。正 dt 选择固定步长的隐式 Newmark 法，必须给正密度 (kg/m³)。初始位移为零，初速按 `[节点,vx,vy,vz]` 给定，省略为零。动力学外力从初始时刻起保持全值，按节点质量和初值净力计算初加速度。 |
| `dirichlet` | 每行 `[节点,分量,位移]`。分量 0/1/2 表示 X/Y/Z，不可重复。动力学约束分量位移、初速必须为零。静力每个连通实体须由位移约束消除六个刚体模态，不依赖接触消除奇异性。 |
| `loads`、`body`、`traction` | 分别为 `[节点,Fx,Fy,Fz]` 行数组 (N)、常体力向量 (N/m³)、`{face: [节点…], value: [tx,ty,tz]}` 数组 (Pa)。体力不会再乘密度。面力方向固定，按参考面积积分，重复加载会叠加。 |
| `contact` | 可选单个刚性平面，见[压入算例](../../cases/vem3d/contact.yaml)。`normal` 归一化后使用，`offset` 是沿该单位法向的有符号距离 (m)，`penalty` 是每单位参考面积的正刚度 (N/m³)，`faces` 选取若干不重复的外表面。面选择用节点集合，顺序不影响积分。 |
| `output_interval` | 0 为默认，只输出终态和 CSV。正整数按间隔采样并总是保留最后一步，额外生成 PVD 索引。 |

设 `n` 是允许区域一侧的单位法向，节点间隙为 `g = n·(X+u) − offset`。仅 g < 0 时施加 `−penalty × A × g × n` 的接触力，A 是所选各面分摊给该节点的参考面积之和。罚法允许有限穿透。增大罚刚度通常减小穿透，也增大线性系统条件数和接触频率。冲击需要检查时间步、罚刚度及网格敏感性。

## 输出与接口

- `.pvtu` 引用每个进程的 ASCII `.vtu`，VTK 类型 42，保留参考坐标及向外的原始多面体面环。`GlobalId` 对应输入的节点或单元编号。共享节点会在多个分片出现，跨片求和须按原始编号去重。每个单元只在一个分片出现。
- 节点场为 `displacement`、`velocity`、`acceleration`、`reaction`、`contact_force`。约束反力是消元前的内力加惯性力减外载和接触力，自由分量记零。单元场 `J` 是投影变形梯度的行列式，`cauchy` 为行主序 9 分量材料应力 (Pa)，不含稳定力。
- CSV 的 `time` 是静力载荷因子或动力学时间 (s)。`residual` 是约束替换后的残量二范数。`strain_energy` 含稳定能，`kinetic_energy`、`contact_energy` 单独列出 (J)。`contact_force` 为正的法向合力 (N)，`active_nodes` 不重复计数。`domain_rejections` 记录拒绝的试探评价。失败返回非零，重复运行请用不同的输出名。
- C++ 接口见 [vem3d.hpp](../../include/eonsim/vem3d.hpp)。PETSc 初始化后集体调用 `read_case`，再调用 `solve` 读取收敛步或 `run` 写文件。`solve` 的回调仅访问本进程数据，不得包含通信。根进程读入、预处理并散发网格，求解阶段各进程只保存本地单元、拥有节点和共享副本。

## 回归与限制

| 算例 | 核对量 |
|---|---|
| [四单元拉伸](../../cases/vem3d/tension.yaml) | Neo-Hookean，末态 J = 1.25，支座反力 −225 N |
| [双单元压入](../../cases/vem3d/contact.yaml) | StVK，J = 0.9，接触合力 171 N，检查共享接触节点和空分区 |
| [五棱柱](../../cases/vem3d/prism.yaml) | M94，各向均匀伸长 1.1 倍，J = 1.331 |
| [杆振动](../../cases/vem3d/vibration.yaml) | 初速、体力和节点力，逐步对比单自由度 Newmark 离散解 |
| [垂直冲击](../../cases/vem3d/impact.yaml) | 线弹性体与罚平面，逐步检查开闭、反弹及能量 |
| [斜面冲击](../../cases/vem3d/oblique.yaml) | 自由超弹性体，检查三维法向、接触冲量、动量、应力与串并行一致性 |

[集成测试](../../tests/verify_vem3d.py)还生成四层正五棱柱，体力使第一层首次 Newton 试算出现非正 J，检验共同回溯。计算采用一阶位移型投影和正的集总质量。近不可压缩时可能锁定。只约束投影 J，不能保证每个局部面始终无翻转。仅支持预选面节点与固定无摩擦平面接触。暂未实现摩擦、自接触、可变形体相互接触、变步长重试、重启或 FSI。MPI 按输入顺序均分单元，未做图划分优化或多节点性能验证。详见[验证记录](CODEX_SESSION_LOG.md#2026-12-22--三维多面体固体-vem)。

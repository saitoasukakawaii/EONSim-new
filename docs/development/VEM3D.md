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
mpiexec -n 2 ./build/release/eonsim-vem3d cases/vem3d/sfvem_mixed.yaml results/mixed.pvtu
mpiexec -n 2 ./build/release/eonsim-vem3d cases/vem3d/sfvem_fiber_layers.yaml results/sf_fiber.pvtu
mpiexec -n 2 ./build/release/eonsim-vem3d cases/vem3d/sfvem_star.yaml results/star.pvtu
mpiexec -n 2 ./build/release/eonsim-vem3d cases/vem3d/oblique.yaml results/oblique.pvtu
mpiexec -n 2 ./build/release/eonsim-vem3d cases/vem3d/sliding_impact.yaml results/slide.pvtu
ctest --preset release -R '^vem3d_.*$' -V
```

在 ParaView 中打开 `results/oblique.pvd`，用 `Warp By Vector` 选取 `displacement`，缩放因子设为 1。刚性平面的单位法向为 (0, 0.6, 0.8)，可用平面上的点 (0, −0.0072, −0.0096) 定位。平面不写入实体网格。`results/oblique.csv` 包含 30 个收敛步，峰值接触合力约为 127.199 N，出现在 0.04 s。命令末尾可加 `-snes_monitor`。默认解法沿用仓库的 SNES 回溯 Newton 和 SuperLU_DIST。

## 输入契约

采用单文档 YAML，统一使用 SI 单位。键名区分大小写。输入网格需预先共形，几何检查覆盖单元及共享拓扑，不进行任意单元之间的几何相交检测。

| 顶层字段 | 约定 |
|---|---|
| `points`、`cells` | 坐标为 `[X,Y,Z]`。每个单元是面环数组，面环为全局顶点整数编号，从 0 开始，首点不重复。每个面可独立选取绕向。支持闭合凸多面体、平面凸多边形和一致的共线分段。`sfvem_adaptive` 还允许下述星形凹单元和凹面。共面相邻单元须共享同一整面和节点编号。 |
| `formulation` | 整个网格统一取 `standard`（默认）、`sfvem`（固定 P₂）或 `sfvem_adaptive`（逐单元选阶）。全局未知量为顶点位移或加速度，完全不可压缩静力另含每单元一个压力。 |
| `max_order` | 仅限 `sfvem_adaptive`，整数 1 至 6，默认 6。控制梯度投影的最高次数。 |
| `mixed_pressure` | 默认 false。两种 SFVEM 均可开启单元 P₀ 压力静态凝聚，支持 `linear`、`nhk_quad`、`nhk_m94`、`nhk_st91` 和下表中全部六种带参数模型。材料表中的每一项都须符合此条件。 |
| `incompressible` | 默认 false。true 时自动启用 `mixed_pressure`，每种材料必须有 ν=0.5。限静力 SFVEM，可与接触和 Matrix-Free 联用。 |
| `enrich_internal_faces` | 默认 false。仅限 `sfvem_adaptive` 且 `incompressible: true`。`true` 为每个内面增加三个独立位移分量，`normal` 沿参考法向、`follower` 沿随动法向各增加一个标量。后者仅用于有限变形材料。原单元压力和外表面均保留。 |
| `boundary_volume` | 默认 false。有限变形静力 `incompressible: true` 与 `sfvem_adaptive` 可启用，约束闭合面扇包围的体积。 |
| `min_fan_jacobian` | 仅限 `boundary_volume: true`。省略时只记录局部有向体积比。设为 [0,1) 内的数时，拒绝比值不高于阈值或数值退化的试步。 |
| `pressure_pin` | 仅完全不可压缩时可选，指定置零的单元压力，输入原始单元编号，从 0 开始。 |
| `matrix_free_overlap` | 默认 false。要求独立压力与 `matrix_free: true`。在同步增量时先计算纯本地单元。 |
| `matrix_free` | 默认 false。两种 SFVEM 的位移系统支持静力和 Newmark 的切线作用，含接触。 |
| `matrix_free_pc` | 仅在 `matrix_free: true` 时设置。`assembled`（默认）组装预条件矩阵，`jacobi` 只归并分布式切线对角，`gamg` 使用位移多重网格，含接触时要求独立压力。独立压力不支持标量 `jacobi`。 |
| `model`、`young`、`poisson`、`material_parameters` | 均匀材料在顶层给定。E > 0，通常 −1 < ν < 0.5。模型及参数见下表。 |
| `materials`、`cell_materials` | 多材料时同时给出非空材料表和编号数组。按 `cells` 顺序每单元一个零基材料编号。禁止混用顶层模型、模量、泊松比、密度或本构参数。 |
| `steps`、`max_iterations` | 正整数，默认分别为 1 和 40。静力步 s 的位移和外力乘以 s/steps；罚面固定。SNES 绝对和相对容差均为 10⁻¹⁰，另做物理场验收。 |
| `dt`、`density`、`velocity` | 省略 dt 表示静力。正 dt 选择固定步长的隐式 Newmark 法，必须给正密度 (kg/m³)。初始位移为零，初速按 `[节点,vx,vy,vz]` 给定，省略为零。动力学外力从初始时刻起保持全值，按节点质量和初值净力计算初加速度。 |
| `dirichlet` | 每行 `[节点,分量,位移]`。分量 0/1/2 表示 X/Y/Z，不可重复。动力学约束分量位移、初速必须为零。静力每个连通实体须由位移约束消除六个刚体模态，不依赖接触消除奇异性。 |
| `loads`、`body`、`traction` | 分别为 `[节点,Fx,Fy,Fz]` 行数组 (N)、常体力向量或仿射体力映射 (N/m³)、`{face: [节点…], value: [tx,ty,tz]}` 数组 (Pa)。体力不会再乘密度。面力方向固定，按参考面积积分，重复加载会叠加。 |
| `contact` | 可选单组接触。`type` 为 `plane`（默认）、`deformable` 或 `self`。`penalty` 是每单位参考面积的正刚度 (N/m³)，`faces` 选取若干不重复的从面，用节点集合指定完整外表面。 |
| `output_interval` | 0 为默认，只输出终态和 CSV。正整数按间隔采样并总是保留最后一步，额外生成 PVD 索引。 |

## 仿射体力与非仿射剪切

`body: [bx, by, bz]` 沿用常体力积分。参考构形中的空间变化体力可按 $b(X)=b_0+G(X-X_0)$ 给定。`value` 为 $b_0$（N/m³），`gradient` 为三行三列的 $G$（N/m⁴），行号是力分量，列号是参考坐标。可选 `origin` 为 $X_0$（m），省略时取零。它是参考体力，不随当前构形旋转。富集面心在分区前参与积分，随后由求解器处理随动法向约束。

```yaml
body:
  origin: [0, 0.5, 0]
  value: [-100, 128.33333333333334, 0]
  gradient: [[0,0,0], [0,256.6666666666667,0], [0,0,0]]
```

[完全不可压缩剪切算例](../../cases/vem3d/sfvem_pressure_shear.yaml)在单位立方体上施加边界位移 $u_x=Y^2/4$，其余分量为零。内点和随动面心自由。连续终态的压力为 $100X+120Y^2+C$。有 `pressure_pin` 时，CSV 另存所有单元按参考体积加权的 `pressure_mean`，VTU 和 PVTU 输出 `pressure_zero_mean`。原 `pressure`、应力及支承反力保留求解使用的压力基准。全域去均值适用于单个常数基准。

```bash
exe=./build/release/eonsim-vem3d
mpiexec -n 2 "$exe" cases/vem3d/sfvem_pressure_shear.yaml results/shear.pvtu -solver_report
python3 tests/verify_vem3d.py --executable "$exe" --mpiexec mpiexec --pressure-study results/shear-study
```

第二条验证命令要求输出目录尚不存在。它保留 8、27、64 单元的均匀和非均匀网格、换基准对照及 10 单元混合棱柱的输入和场数据。见[体力、压力误差和测量结果](../../website/drafts/vem3d-pressure-shear.md)。

`--pressure-study` 会为组装小算例附加以下参数，以独立于分布式 LU 分解的方式核对解和真实残差。单独重跑生成的组装算例时应使用相同参数。它们不改变通用求解器的默认配置，也不适合直接用于大规模问题。换基准的 Matrix-Free 算例仍使用 GAMG 和压力质量块。

```bash
-ksp_type fgmres -pc_type none -ksp_pc_side right -ksp_norm_type unpreconditioned \
  -ksp_gmres_restart 320 -ksp_gmres_cgs_refinement_type refine_always \
  -ksp_rtol 1e-11 -ksp_atol 1e-13 -nonlinear_true_residual true
```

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

[凹棱柱算例](../../cases/vem3d/sfvem_star.yaml)同时启用三个选项。以下是等价的求解选项，几何和载荷另见算例。

```yaml
formulation: sfvem_adaptive
max_order: 6
mixed_pressure: true
matrix_free: true
model: linear
young: 1200
poisson: 0.25
```

本实现参考 VEMHub 收录的[三维线弹性](https://www.vemhub.com/90.html)和[三维超弹性](https://www.vemhub.com/167.html)工作，保留一阶顶点位移。面上用分片线性三角扇保留混合矩，面心位置和位移均取该面顶点算术平均。该面迹、自适应秩检验和凝聚压力是本实现的选择。两种 SFVEM 均无附加代数稳定能。

- 固定 `sfvem` 使用 P₂。自适应模式从 P₁ 开始，选取满足数值秩条件的最低阶梯度。若顶点数为 n，阶次为 p，令 m=(p+1)(p+2)(p+3)/6。可用应变系数数量为 6m，启用常压力后为 5m+1。先跳过维数小于 3n−6 的阶次，再对无量纲应变算子做带列选主元的正交化。混合时非常数模态只保留偏应变。要求秩恰为 3n−6。固定 P₂ 纯位移至多 22 个顶点、混合至多 19 个。数量条件只用于排除。到上限仍秩亏会报告单元编号，不会静默切换算法。
- 自适应模式要求单元及每个平面面片分别对自身顶点均值严格星形。面扇必须同向且绕行一周，单元须满足闭合定向拓扑及立体角总和 4π。允许满足这些条件的凹多面体。含孔洞、顶点均值落在星核外、非平面面片及退化网格不在支持范围内。
- 线弹性按正交模态计算刚度。超弹性逐点计算能量、一阶 Piola 应力与一致切线。P₁、P₂ 沿用每子四面体 14 点五次精度规则；更高阶用正权 Gauss 积分，保证 2p 次精度。P₆ 时每个子四面体有 392 个积分点。一般非线性能量和最高 3p 次的 J 是数值积分近似。每次试算要求全部积分点 J > 0，无法排除积分点之间的翻转。
- C++ 调用 `project(vertices,faces,Formulation::sfvem_adaptive,6,true)` 在参考构形上准备混合投影，`evaluate` 和 `apply_tangent` 共用此投影。预分区调用 `cell_geometry` 取得载荷和质量权重，投影只在单元所属进程构建一次。

### 单元压力和矩阵自由算子

有限体积模量的凝聚压力取压缩为正，体积模量 K = E/[3(1−2ν)] 须有限且为正。小应变恢复 p = −K〈div u〉，有限变形令 t = 〈J〉，恢复 p = −U′(t)，尖括号表示参考体积平均。每个单元的常压力由局部方程消去，不增加全局压力行。此法只约束平均体积变化，不保证任意网格满足混合稳定性条件或完全消除锁定，不适用于 ν = 0.5。

| 体积律 | U(t)/K | p/K | U″(t)/K |
|---|---|---|---|
| `quad` | (t−1)²/2 | 1−t | 1 |
| `m94` | t−1−ln t | 1/t−1 | 1/t² |
| `st91` | (t²−1−2 ln t)/4 | (1/t−t)/2 | (1+1/t²)/2 |

仅把单独的体积势替换为 U(t)。其余本构项仍在各积分点计算，`hgo_ma` 和 `ho_ma` 保留原有完整不变量。此时 `pressure` 只代表体积势的贡献，不能直接用 −tr(σ)/3 代替。令 b = ∂t/∂u，凝聚后在固定压力切线上加 V U″(t) b bᵀ。推导与验证见[混合纤维材料说明](../../website/drafts/vem3d-mixed-fiber-pressure.md)。

`matrix_free: true` 令 PETSc MatShell 在冻结的 Newton 状态上计算精确 Jv，非线性混合计算包含余子式导数与凝聚压力的变化。纤维材料和 Mooney–Rivlin 的切线作用直接用单方向自动微分计算，无需形成积分点 9×9 本构切线。Newmark 加速度方程使用 Mv + Δt² Kv/4。接触项按当前扇区和粘滑分支收缩，摩擦历史只在接受步提交。

默认采用 FGMRES 和组装预条件矩阵，配合 SuperLU_DIST。对不含独立压力的系统，要省去单元刚度矩阵与全局 AIJ 矩阵，在算例中设置以下两项。

```yaml
matrix_free: true
matrix_free_pc: jacobi
```

Jacobi 使用第二个 MatShell 提供分布式对角。单元直接收缩积分点材料切线或线性模态，有限变形混合模式再加 V U″(t) bᵢ²。Newmark 的对角为 Mᵢ + Δt² Kᵢᵢ/4，约束行统一为 1。`-nonlinear_matrix_free_pc_interval` 控制同一次求解内的刷新间隔，默认 1，复用期间仍用当前状态计算 Jv。无须指定 `-pc_type`。该模式要求 Jacobi 对角缩放，不支持额外 KSP 对角缩放、矩阵置换或分块预条件。投影、通信和 Krylov 基仍需内存，近不可压缩或高材料反差下可能需要更多迭代。

可在[双层受限拉伸](../../cases/vem3d/sfvem_fiber_layers.yaml)运行命令后追加 `-solver_report`，检查 `nnz_allocated=0`、`jacobian_assemblies=0` 和 `diagonal_entries=36`。见[对角推导](../../website/drafts/vem3d-vector-jacobi.md)。

### 独立压力与完全不可压缩

[双单元拉伸](../../cases/vem3d/sfvem_incompressible.yaml)用 `incompressible: true` 和 `poisson: 0.5` 保留 P₀ 独立压力。默认施加单元平均 div u = 0（小应变）或平均 J = 1（超弹性）。每步所有单元的最大约束误差须不超过 10⁻⁹。CSV 的 `pressure_dofs` 为全局独立压力个数，`volume_constraint` 为最大绝对约束误差。仅凝聚压力时这两列均为零。

```bash
mpiexec -n 2 ./build/release/eonsim-vem3d cases/vem3d/sfvem_incompressible.yaml results/iso.pvtu
```

自由表面或已知牵引能确定压力时保留全部压力方程。仅在压力差唯一、压力常数不定时指定 `pressure_pin`。所有单元包括指定单元都要通过约束复核。网格、支承必须允许独立压力约束。若出现多余的压力零模态，检查边界条件和内面富集方式。尚无任意网格上的一致稳定性证明。

### 联合求解与压力谱

[两单元刚性挡板压缩](../../cases/vem3d/sfvem_incompressible_contact.yaml)同时启用 `incompressible: true`、`matrix_free: true`、`matrix_free_pc: gamg`。加载三步，第一步保留间隙。末步单轴解析接触合力为 40.483287 N，压缩压力为 20.399252 Pa。

```bash
mpiexec -n 2 ./build/release/eonsim-vem3d cases/vem3d/sfvem_incompressible_contact.yaml results/stop.pvtu -solver_report
./build/release/verify_vem3d_element
```

FGMRES 对精确混合 MatShell 迭代。方向作用保留压力及其几何切线、当前接触和粘滑分支。组装的 P 仅含参考弹性位移块和按 E·V^(1/3) 缩放的压力质量，分别由 GAMG 和对角逆处理。`pressure_mass=1` 表示本步实际使用质量块。去掉 `matrix_free_pc` 可改用完整组装切线预条件。两项一起去掉可用直接组装解进行核对。独立压力模式暂不支持动力学。

#### 检查自有网格的压力谱

```bash
./build/release/eonsim-vem3d cases/vem3d/sfvem_incompressible_voronoi.yaml --pressure-spectrum
```

把算例路径换成待检查的 `incompressible: true` 算例。此命令按 YAML 的投影方式、顶点约束分量和富集选项计算参考构形压力谱，不启动 Newton，也不写解文件。仅限单进程、最多 128 个单元、8192 个顶点和 1200 个自由位移分量。诊断采用单位剪切模量和未变形线性切线，忽略载荷、接触活动集及 `pressure_pin`，用于检查离散空间。它不能判定加载后材料是否稳定。

- `constant_modes` 逐个连通体检查常压力是否确为零模态，自由面可能使压力唯一。
- `extra_null` 为扣除上述基准后的数值零模态数，按质量归一化特征值 ≤10⁻¹⁰ 判定。大于 0 时退出码为 3，`beta=0`。不会自动添加压力稳定项。
- `beta` 为商空间最小特征值的平方根。商空间为空时输出 `undefined`。`eigenvalues` 按升序给出全谱。若位移应变范数奇异，先检查刚体约束。

[Voronoi 剪切算例](../../cases/vem3d/sfvem_incompressible_voronoi.yaml)有八个单元，每个单元 8 至 16 个顶点。自适应选取 P₁ 和 P₂，β 约 0.352236。外边界给定 uₓ=0.02 y，解析剪应力 8 Pa、应变能 0.08 J。单元 0 的基准只在求解时使用。

对同一非均匀 27 单元网格，三面对称约束下 β 约 0.434252，全边界固定位移时有一个常压力和 7 个额外零模态。三档全约束边界规则六面体有 4、7、10 个额外零模态，相同单元数的内面分片星形多面体未发现额外零模态。见[离散范数和压力谱](../../website/drafts/vem3d-saddle-contact-spectrum.md)。

### 内面富集与压力秩

[封闭立方体剪切](../../cases/vem3d/sfvem_enriched.yaml)在原 8 个六面体上启用 `enrich_internal_faces: true`。原有单元和节点编号保持不变，按排序后的顶点编号集合字典序追加 12 个共享面心。每个面心有三个独立位移自由度，参考位置取面顶点平均。两侧共用同一个三角扇。外部位移、节点载荷、牵引和接触面仍按原始编号输入。VTU 的 `internal_face_node` 为 1 表示新增点，仅在有新增点时写出。

```bash
./build/release/eonsim-vem3d cases/vem3d/sfvem_enriched.yaml --pressure-spectrum
./build/release/eonsim-vem3d cases/vem3d/sfvem_enriched.yaml --pressure-rank
mpiexec -n 2 ./build/release/eonsim-vem3d cases/vem3d/sfvem_enriched.yaml results/enriched.pvtu -solver_report
```

单进程 `--pressure-rank` 用于至少有一个富集内面的算例。它逐单元检查投影和共享面心的成对反向通量，按位移约束检查每个连通体的常压力核，不需要全局稠密矩阵。输出 `components`、`constant_modes` 和压力耦合块的 `rank`。该算例预期秩为 7，保留一个常压力，求解时固定单元 0 的压力。非富集网格和小网格的 β 指标请用 `--pressure-spectrum`。

全约束 8、27、64 单元的规则六面体网格在富集后均无额外压力零模态。该处理保留每个单元的体积约束，也保留材料界面上真实的压力跳跃。新增节点可能提高投影阶次，富集后的几何也须满足星形条件。两种诊断只检查参考状态，不能据此推断大变形全过程的稳定性。详见[内面富集推导](../../website/drafts/vem3d-enriched-face-pressure.md)。

### 法向富集与加载后的压力谱

[Neo-Hookean 大剪切](../../cases/vem3d/sfvem_normal.yaml)采用 `enrich_internal_faces: normal`。面心位移等于角点平均位移加一个标量乘参考单位法向。面心仍按 xyz 输出。代数系统每个内面只保留一行，8 个单元和 12 个内面的例子共 101 个未知量。混合 GAMG 在该位移块使用标量聚合，`gamg_block_size=1`。

```bash
./build/release/eonsim-vem3d cases/vem3d/sfvem_normal.yaml --pressure-spectrum
./build/release/eonsim-vem3d cases/vem3d/sfvem_normal.yaml results/shear.pvtu -pressure_history
mpiexec -n 2 ./build/release/eonsim-vem3d cases/vem3d/sfvem_normal.yaml results/shear_mpi.pvtu -solver_report
```

`-pressure_history` 用于单进程不可压缩求解，规模限制与 `--pressure-spectrum` 相同。每个接受步输出 `sfvem_pressure_history`，与可视化输出频率无关。若 `extra_null` 为正则报错停止。未开启时不增加谱计算。压力量度和位移量度沿用参考构形，耦合块取当前所选体积约束的导数。检查在施加压力基准之前进行，不包括接触刚度。线性材料仍用参考散度。

**大转动注意事项**　参考法向固定不变。两个相邻四面体转动 90° 的反例中，标量方案会丢失一个压力约束。大转动时可选 `follower`，用 `true` 的三分量解作对照，并核验各步。见[算法及反例](../../website/drafts/vem3d-normal-finite-pressure.md)和[独立 MPI 算子测试](../../benchmarks/vem3d/normal_action.md)。

### 随动面法向

[双四面体四分之一转](../../cases/vem3d/sfvem_follower.yaml)使用 `enrich_internal_faces: follower`。仅支持静力、`formulation: sfvem_adaptive`、`incompressible: true` 和支持等容分拆的有限变形材料。默认仍不加面心。外表面接触输入保持原编号。

```bash
./build/release/eonsim-vem3d cases/vem3d/sfvem_follower.yaml --pressure-rank
./build/release/eonsim-vem3d cases/vem3d/sfvem_follower.yaml results/turn.pvtu -pressure_history
```

前一命令检查参考态的连通性和内面通量。后一命令在单进程收敛态检查实际耦合，预期 `constant_modes=1`、`extra_null=0`、β 约为 0.522233。算例给定全部角点位移，保留面心标量和压力差。不要把这个刚体解用作迭代性能基准。

随动方向由当前角点环的有向面积向量归一化得到。面心位移为角点位移均值加上沿随动方向的修正，幅值单位 m。若有向面积不超过 `128 ε L²`，试算会被拒绝。ε 为双精度机器精度，L 取参考和当前两种构形中各角点距环首点的最大值。法向可连续转过 90°，不按与参考法向的夹角翻转。对翘曲面，这一方向是整个面的平均方向。

可结合 `matrix_free: true` 与 `matrix_free_pc: gamg`。两种切线都包含法向变化引起的几何项。压力谱使用当前增量映射限制参考位移度量和变形体积导数。参考度量固定，因此转动前后 β 可以不同。详见[推导、微扰检验与限制](../../website/drafts/vem3d-follower-face.md)。

### 闭合边界体积与混合算子通信

[立方体与截锥的三步剪切](../../cases/vem3d/sfvem_boundary_volume.yaml)同时使用 `boundary_volume: true` 和 `enrich_internal_faces: follower`。每个单元直接约束变形后边界包围的体积。每个多边形由其顶点均值和相邻顶点组成三角扇，共享面两侧采用同一分片和相反外向。单元压力残量为参考体积减去当前有向体积。该约束不改变材料积分和投影阶次。适用前提是变形后的边界仍是无自交的闭合曲面。边界总体积非正或任一投影积分点 J 非正时拒绝试算。正体积本身不能排除局部折叠。

```bash
exe=./build/release/eonsim-vem3d
casefile=cases/vem3d/sfvem_boundary_volume.yaml
"$exe" "$casefile" results/boundary.pvtu -pressure_history
mkdir -p results
cp "$casefile" results/boundary_mpi.yaml
printf '\nmatrix_free: true\nmatrix_free_pc: gamg\nmatrix_free_overlap: true\n' >> results/boundary_mpi.yaml
mpiexec -n 2 "$exe" results/boundary_mpi.yaml results/boundary_mpi.pvtu -solver_report
```

- `J_fan_min` 为单元内所有面扇有向体积比的最小值，CSV 的 `min_J_fan` 取全部进程的最小值。这两个字段仅在 `boundary_volume: true` 时输出。每扇从单元顶点均值连至面均值和相邻两点，富集后的网格也计入面心节点。仿射变形时各比值都等于 det F。
- 上述算例用 `min_fan_jacobian: 0.0` 要求正向且远离舍入退化，三步全局最小值约为 0.834229、0.630693、0.422542。若省略此项，局部负值仍可写出。强变形可能让均值离开星形核，即使曲面未自交也会触发拒步。此项不检查全局自交或跨单元碰撞。见[折叠反例及回退验证](../../website/drafts/vem3d-boundary-fan.md)和[等容面心加密基准](../../benchmarks/vem3d/feasible_trace.md)。
- `J_boundary` 只在开启几何约束时写入 VTU 和 PVTU，表示当前与参考几何体积之比。CSV 的 `volume_constraint` 此时为所有单元中最大的 $|J_{boundary}-1|$，仍检查被压力基准替换的单元方程。`J` 和 `J_min` 始终按材料投影积分计算。截锥末态的 `J_boundary` 为 1，投影 `J` 约 1.0000203762。
- `pressure_pin` 只适用于压力差确定、常压力未定的情况。示例改用另一侧为基准时，位移和压力差不变，支承反力随压力基准改变。自由边界问题应先检查常压力是否确实为零模态。
- `matrix_free_overlap` 对独立压力系统单独生效，可与两种体积约束和 GAMG 联用。PETSc 前向 ghost 更新期间，仅计算本进程拥有全部角点、面心和压力的单元。远端增量到齐后再计算跨分区单元和接触。通过 `-solver_report` 的 `matrix_free_overlapped_actions` 核对调用次数。`matrix_free_overlap_seconds_rank0` 记录 rank 0 的本地计算时间，不能直接解释为节约时间。

见[压力通量与切线推导](../../website/drafts/vem3d-boundary-volume.md)和[独立 MPI 通信基准](../../benchmarks/vem3d/normal_action.md#同步与重叠通信)。

### GAMG 和接触切线

无接触 SFVEM 可用 `matrix_free: true`、`matrix_free_pc: gamg`。预条件矩阵按每节点三分量分块，提供扣除约束和线性相关项后的刚体近零空间。`-solver_report` 输出 `gamg_levels`、`gamg_modes` 和 `gamg_block_size`。小网格可能只有一层，选项本身不能证明层数或加速。

给 [双体受压](../../cases/vem3d/bodies.yaml)或[斜撞](../../cases/vem3d/sliding_impact.yaml)增加 `formulation: sfvem`、`matrix_free: true` 和 `matrix_free_pc: jacobi` 可使用接触方向导数与对角。保留平面或三角形的固定局部导数，免去整个多边形接触矩阵和全局 AIJ。`assembled` 仍可用。细节见[独立压力、GAMG 与接触推导](../../website/drafts/vem3d-pressure-gamg-contact.md)。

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
- 单元场 `projection_order` 是实际梯度阶次，`standard` 为 0。`pressure` 为凝聚或独立压力 (Pa)，未启用常压力时输出 0。CSV 的 `matrix_free_actions` 为该步实际切线作用次数。`diagonal_updates` 为该步成功刷新向量对角的次数，未启用时为 0。
- 单元场 `fiber_stretch`、`sheet_stretch` 是两条参考单位方向的物理伸长比。分别在积分点求 ‖F f₀‖ 和 ‖F s₀‖，按参考体积加权平均。未变形纤维取 1，无方向的材料取 0。
- 节点场为 `displacement`、`velocity`、`acceleration`、`reaction`、`contact_force`。约束反力是消元前的内力加惯性力减外载和接触力，自由分量记零。单元场 `J` 和 `cauchy` 分别为投影变形梯度行列式、行主序 9 分量材料 Cauchy 应力 (Pa) 的参考体积加权平均值。应力不含稳定力。`J_min` 是该单元积分点的最小 J，`standard` 下等于 `J`。
- CSV 的 `time` 是静力载荷因子或动力学时间 (s)。`residual` 是约束替换后的残量二范数。`min_J` 是全局各单元 `J_min` 的最小值。`strain_energy` 在 `standard` 下含稳定能，`kinetic_energy`、`contact_energy` 单独列出 (J)。接触储能包括法向和弹性切向部分。`domain_rejections` 记录拒绝的试探评价。失败返回非零，重复运行请用不同的输出名。
- CSV 的 `contact_force` 和 `friction_force` 分别将从节点的法向和切向力大小相加 (N)。VTU 的 `contact_force` 是实际节点力向量，含主面的反力。两体合计应平衡。`active_nodes`、`sliding_nodes` 只计从节点。`friction_dissipation` 是本步库仑滑移耗散 (J)，求和得到累计值。
- C++ 接口见 [vem3d.hpp](../../include/eonsim/vem3d.hpp)。PETSc 初始化后集体调用 `read_case`，再调用 `solve` 读取收敛步或 `run` 写文件。`solve` 的回调仅访问本进程数据，不得包含通信。根进程读入、预处理并散发网格，求解阶段各进程只保存本地单元、所用材料、拥有节点和共享副本。C++ 均匀材料使用 `Options`。有显式材料表时从 `Partition::materials` 按 `Cell::material_id` 读取。自建分区需自行完成节点质量集总。

## 回归与限制

| 算例 | 核对量 |
|---|---|
| [混合纤维双层拉伸](../../cases/vem3d/sfvem_fiber_layers.yaml) | HGO 配 ST91，HGO-MA 配 M94。逐步核对单进程组装、双进程 MatShell 与 2/4 进程向量 Jacobi 的轴向平衡、应力、压力、反力、两族伸长比与总能。末步两层压力约 −223.714 和 −169.526 Pa，总能 27.0991 J |
| [完全不可压缩拉伸](../../cases/vem3d/sfvem_incompressible.yaml) | 三步解析平衡。180 Pa 时轴向伸长比 1.17469089，压力 −70.48145 Pa，总能 32.98970 J。另测线性散度约束、压力基准和不相容位移拒绝 |
| [近不可压弯曲与压缩](../../cases/vem3d/sfvem_mixed.yaml) | ν = 0.4999。两单元压力均为 14.999 Pa，能量 0.39015003 J。对照组装与 MatShell，再在相同位移场下核对逐点体积能 |
| [凹棱柱受限压缩](../../cases/vem3d/sfvem_star.yaml) | 面积 8 m²，反力合计 576 N，压力 40 Pa，能量 14.4 J。两进程同时启用自适应、常压力与 MatShell |
| 正八棱柱 | `tests/verify_vem3d.py` 生成，固定 P₂ 秩亏，自适应选 P₄。`nhk_quad` 受限压缩后 J = 0.99、压力 200 Pa。比较单进程组装与双进程 MatShell |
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

[固体测试](../../tests/verify_vem3d.py)还生成四层正五棱柱，体力使第一层首次 Newton 试算出现非正 J，检验共同回溯。[接触测试](../../tests/verify_vem3d_interfaces.py)另含线弹性自由碰撞、力控自接触和非法输入。计算采用一阶顶点位移，动力学使用正的集总质量。近不可压缩时可能锁定。投影 J 为正不能保证任意局部面始终无翻转。暂未实现变步长重试、重启或 FSI。普通 YAML 路径仍按输入顺序均分单元。分布式规则网格基准及实际并行边界见[扩展测试](VEM3D_SCALING.md)。

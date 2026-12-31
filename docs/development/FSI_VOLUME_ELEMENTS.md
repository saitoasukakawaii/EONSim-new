# 共形体单元单体 FSI

单体求解器直接使用 Gmsh 一阶体单元。流体、网格移动和实体壁共享同一次 Newton 迭代，收敛后一起推进。已有纯 Tet4 算例保留原来的仿射内核。新算例通过网格文件选择单元，无须增加材料名或切换求解器。

[圆管实测数据](../research/data/fsi-volumes/README.md) · [推导与性能报告草稿](../../website/drafts/conforming-fsi-volume-benchmark.md) · [单体耦合约定](../architecture/L2_MONOLITHIC_FSI.md)

## 从小圆管开始

在仓库根目录执行。这里假定 `PETSC_DIR` 指向带 MPI、HDF5 和 MUMPS 的 PETSc 3.23.7 环境，编译器、运行库与 `mpiexec` 来自同一套环境。已有 Release 构建时可直接指定 `B`。

```bash
B=build/fsi-vol
cmake -S . -B "$B" -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DEONSIM_ENABLE_PETSC=ON -DCMAKE_PREFIX_PATH="$PETSC_DIR" -DBUILD_TESTING=ON
cmake --build "$B" --target eonsim verify_fsi_mapped
D=build/example-hybrid
python3 cases/fsi/generate_mixed_tube.py --output "$D" --kind hybrid \
  --side 2 --radial 3 --layers 1 --wall 3 --axial 3 --steps 2
"$B/eonsim" -case "$D/case.json" -prepare "$D/parts2" -parts 2
mpiexec -n 2 "$B/eonsim" -case "$D/case.json" -partition "$D/parts2" -inspect
mpiexec -n 2 "$B/eonsim" -case "$D/case.json" -partition "$D/parts2" \
  -fsi_coo -fsi_threads 2 -fsi_overlap -fsi_assembly_report \
  -ksp_type preonly -pc_type lu -pc_factor_mat_solver_type mumps \
  -output "$D/solution.vtu"
```

`-fsi_threads 2` 需要启用 OpenMP。小管用直接解作校验，大网格的迭代设置见下文。生成目录内有两份网格、`case.json` 和含真实单元清单的 `geometry.json`。上例流体 372 个、壁 240 个，共 612 个。`-inspect` 只建计划，可核对每个场的基函数、约束与图大小。计算时看 `volume_cells`、`fsi_step` 和末尾的 `status=success`，并查 `solution.csv` 及 `solution_pressure_faces.csv`。

| 用途 | 生成参数 | 流体 | 实体壁与界面 |
|---|---|---|---|
| P0 基准 | `--kind tet` | Tet4 | Tet4，Tri3 界面 |
| P1 径向边界层 | `--kind tet-prism` | Tet4 内区和径向 Prism6 | Prism6，Tri3 界面。加 `--tet-wall` 可换成 Tet4 壁 |
| P2 规则管 | `--kind hex` | Hex8 | Hex8，Quad4 界面 |
| P3 共形过渡 | `--kind hybrid --wall 3` | Hex8 核心、Pyramid5 过渡、Tet4 带、Prism6 边界层 | 反向过渡，四类单元，Tri3 界面 |
| 面型混用 | `--kind mixed-trace` | 沿轴向交替布置 | 同一界面同时含 Tri3 和 Quad4 |
| 单族核验 | `--kind prism` 或 `--kind pyramid` | 单一体类型 | 两域同型 |

[网格生成器](../../cases/fsi/generate_mixed_tube.py)使用沿 x 轴的 O 形网格。`side` 为内方形每边分段数，周向有 `4 × side` 段。`radial` 是从方形外缘到内壁的径向层数，其中最外 `layers` 层默认覆盖半径的 80% 至 100%。`wall` 是实体壁厚方向层数。`radial >= layers + 2`。`tet-prism` 把轴向和周向平面上的三角形沿径向拉伸。`hybrid` 用四棱锥底面衔接四边形邻居，侧面与三角形邻居逐面匹配。所有拓扑选择都在制网时完成，求解时保留原始单元。

## 弯管和非平面四边形

[弯管生成器](../../cases/fsi/generate_bent_mixed_tube.py)沿圆弧放置截面，还可绕中心线旋转网格。`--direction` 是入口内法向，`--origin` 是入口中心。下例的半径、壁厚与流量波形沿用直管，可用上面的分区与求解命令。把 `kind` 换成 `mixed-trace` 可生成既有三角面又有非平面四边形的界面。

```bash
D=build/example-bent
python3 cases/fsi/generate_bent_mixed_tube.py --output "$D" \
  --kind tet-prism --radial 4 --layers 2 --axial 6 --wall 2 \
  --bend-degrees 75 --twist-degrees 18 --steps 2
```

`geometry.json` 中的 `fluid_volume` 和 `solid_volume` 是对实际离散外表面应用散度定理得到的体积，`warped_quads` 统计参考界面内非共面的四边形。大弯角、大扭转或过疏网格可能引起单元反转，仍需通过 `-prepare` 的映射检查。该算例为合成几何。

## 接入已有双域网格

1. `mesh` 指定流体网格，`fsi.domains.solid_mesh` 指定实体壁网格。设置两域的 `fluid_region`、`solid_region`、`fluid_interface` 和 `solid_interface` 物理标签。两域的边界标签集合要互不相交，每份网格中的体标签应与对应区域一致。更换拓扑或分区数后重新生成分区。
2. 接口两侧应具有一一对应的节点、完整的同型面和相反的外向循环。一个 Quad4 对两个 Tri3、悬挂节点、重叠或缺面都不满足共形条件。节点匹配并归并后会再检查体映射。网格无效时先修网格。
3. 速度、压力、网格位移和壁运动按各自域的节点支持建图，接口通过约束消元和对偶回传参与同一个耦合系统。刚体活塞另用单轴运动自由度。可用 `-vtu_format binary` 输出原生 VTU，或用支持并行 HDF5 的构建加 `-vtu_format hdf5 -vtu_boundary true` 输出两域及边界的 XDMF Mixed。拓扑编码按 [XDMF 规范的 Topology 表](https://www.xdmf.org/index.php/XDMF_Model_and_Format#Topology)。
4. 用 `-checkpoint` 与 `-restart` 在同一网格、同一分区和相容物理设置上续算。映射流体的积分规则属于重启签名。`endpoint_min_fluid_j` 与 `endpoint_min_solid_j` 在映射单元上报告各单元当前体积与参考体积之比的最小值。单元内部的映射正性另作检查，不能把这些列读作点态 Jacobian 下界。

## 装配与求解选项

| 场景 | 选项与作用 |
|---|---|
| 直接装配 | AIJ 与 `-fsi_coo` 都按每个单元实际节点数建图。COO 复用行列、残量归并和分块插入计划。`-fsi_threads N -fsi_overlap` 用于线程装配和通信重叠。 |
| CPU 高性能 | `-fsi_direct_vms` 选择 Tet4 的 AVX2 解析残量型 VMS 快路径，要求相容的 SIMD 构建和显式 Jacobian。映射单元按拓扑特化，解析切线在可用时自动向量化。`-fsi_matnest 5` 用四场原生分块矩阵，基准选项由脚本加载。 |
| 精确矩阵自由 | `-fsi_matrix_free -fsi_reduced_pc -fsi_partial_assembly -fsi_matrix_free_simd -fsi_matrix_free_overlap` 配合迭代解。用方向导数计算完整作用，近似只用于预条件器。`-fsi_assembly_report` 中的 `mapped_point_batches` 统计映射积分点向量批。使用这组设置时去掉 `-fsi_direct_vms`。 |
| 积分敏感性 | 默认映射流体规则分别为 Prism6 的 3×2 点、Hex8 的 2×2×2 点、Pyramid5 的 2×2×3 点。`-fsi_mapped_high_order` 分别切换到 16×4、4×4×4、4×4×4 点。Tet4 规则不变。此选项改变体积分精度，形函数仍为一阶。 |
| CUDA | [CUDA 构建](CUDA_COMPUTE.md)加 `-fsi_gpu_assembly -fsi_threads 1`。双精度流体体残量和解析切线在设备计算，几何检查、面、固体、网格方程及全局插入在 CPU。与 `-fsi_direct_vms`、矩阵自由和 `-fsi_fd_tangent` 互斥。 |
| 核验 | `-fsi_fd_tangent` 可作小算例交叉检查。`-linear_report -nonlinear_true_residual -fsi_step_timing -fsi_assembly_report` 记录线性真残量、时间和计划。 |

物理实体壁支持线弹性与已有被动超弹性材料，算例覆盖 `nhk_m94` 和 `nhk_st91`。映射网格的 ALE 延拓可用参考扩散或按已接受构型更新的线弹性。非共形投影、`mesh_hyperelastic` 的四面体质量保护、`-fsi_weak_form_step` 和阶段及历史灵敏度观察接口仍限原生 Tet4。上述限制与实体壁本构选择相互独立。通过测试的三角面和四边形面包括移动平面 RCR、压力牵引、回流、壁外支撑和通量统计。

## 等自由度圆管和压力预条件器

新对照在[等自由度圆管数据](../research/data/fsi-hex8/README.md)，含[算法与测量草稿](../../website/drafts/fsi-hex8-equal-dofs.md)。输入沿用基础 O 形网格的 80 个轴向区间。纯 Tet4 和纯 Hex8 都有 35,073 个节点和 213,390 个独立未知量。`aligned-hex` 表示 33,280 个六面体。上一次约 20 万体单元的 `hex` 网格有更多自由度，两套数据分开保存。

### 实际求解路径

1. 原生 Tet4 复用仿射几何、固定尺寸解析切线、残量型 VMS 的单元间 SIMD、COO 行列及残量归并计划。Hex8 按映射积分点算几何与切线，保留一阶等参形函数的混合二阶导数。两者都能直接生成 M5 的当前和冻结两组 4×4 分块稀疏矩阵，场顺序为流速、压力、管壁和 ALE。
2. 基准组合为 [34.opts](../../benchmarks/kernels/fsi_server/34.opts) 和 [native-split.opts](../../benchmarks/kernels/fsi_server/native-split.opts)。该组合使用单次合并 halo、右预条件 FGMRES、真残量检查、Krylov 历史、批量预测、按漂移更新子块、速度块 Jacobi 加局部 ILU(0)、压力 BoomerAMG、壁和 ALE 的重叠 Schwarz 加局部 ICC。旧基准 `-eon_fsi_accel 5120` 选择单元连续段及 COO 连续段。
3. 对装配式 M5，在上述选项之后追加 `-options_file benchmarks/kernels/fsi_server/native-tube.opts`。这个[圆管预设](../../benchmarks/kernels/fsi_server/native-tube.opts)启用共享列分块乘法和稀疏压力近似，采用速度块行和混合、预分配、前三次修正的历史预测和压力 AMG 参数。掩码 39947 在 5120 上增加历史乘法、真残量乘法、固定通信、Arnoldi 分段及归一化更新。该组合是针对本例的选择，未修改默认值。

| 独立选项 | 作用与适用范围 |
|---|---|
| `-eon_nest_block_spmv true` | 在 M5 完成物理排列和远端重编号后匹配共享列的三行或四行。支持偏移三分量，未匹配行逐行乘，批量 SpMM 保留原路径。`-fsi_matnest_report` 输出 rank 0 的本地和远端覆盖。 |
| `-eon_pressure_low_order a` | 取有限正数启用 M5 的低阶压力辅助矩阵，零关闭。用 `a D` 和对角行和修正替代扩展的流体 Schur 乘积，保留界面项。需有合适的压力稳定项，参数 1.35 仅对本次圆管作过筛选。检查 `nest_pressure`、外层迭代数和真残量。 |
| `-eon_pressure_gmg_levels L -eon_pressure_gmg_axis 0` | 仅在 M5 中启用轴向几何半粗化，`L` 包含细层，0 关闭，启用时至少 2。轴 0、1、2 对应 x、y、z。需要参考坐标构成完整等距直列、压力行为顶点，层级过深或缺列会报错。采用 Galerkin 粗化，原压力选项用于粗层。四类混合过渡点和弯管通常不满足这个要求。 |
| `-fsi_matrix_free -fsi_reduced_pc -fsi_partial_assembly -fsi_matrix_free_simd -fsi_matrix_free_overlap` | 独立矩阵自由分支。Hex8 采用 Q1 张量积正向和转置作用，保留形状导数和边界积分。去掉 M5、`-fsi_direct_vms` 和装配式自适应 PC，实际命令见驱动的 `hex-mf`。 |

### 复现步骤

在上文的 Release 环境运行[驱动](../../benchmarks/solvers/benchmark_fsi_hex8.py)。它对每个变体执行四个物理步，轮次交替正序和倒序，记录每轮逐步数据。下列各组使用独立输出目录，脚本可自行生成输入。

```bash
D="$B/hex-opt"
driver=benchmarks/solvers/benchmark_fsi_hex8.py
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cmake --build "$B" --target eonsim verify_nest_simd verify_bipn_product \
  verify_fsi_mapped verify_pressure_gmg verify_pressure_low_order benchmark_fsi_mapped
ctest --test-dir "$B" --output-on-failure \
  -R '^(nest_simd|bipn_product_mpi[124]|pressure_(low_order|gmg)_mpi[124]|fsi_mapped_jacobian|fsi_volume_verification)$'
"$B/benchmark_fsi_mapped"
python3 "$driver" --exe "$B/eonsim" --out "$D/main" --repeat 4
python3 "$driver" --exe "$B/eonsim" --out "$D/extra" --repeat 1 --warmup 0 \
  --only tet tet-prism hybrid hex-base hex-block hex-low hex-gmg
python3 "$driver" --exe "$B/eonsim" --out "$D/action" --repeat 1 --warmup 0 \
  --only hex-mf --inputs "$D/main/inputs" --reuse-inputs
python3 "$driver" --exe "$B/eonsim" --out "$D/strict-pairs" --strict --repeat 4 --warmup 0 \
  --only tet hex --inputs "$D/main/inputs" --reuse-inputs
python3 "$driver" --exe "$B/eonsim" --out "$D/action-check" --strict --repeat 1 --warmup 0 \
  --only hex-mf --inputs "$D/main/inputs" --reuse-inputs
```

`--strict` 将线性容差从 `1e-9 / 1e-13` 收紧至 `1e-12 / 1e-16`。有同网格对照且首轮最大场差超过 `2e-9` 时，驱动保留 `first_trial_fields` 和未通过的标志，用相同分区另起 `precision` 子目录复核两组，严格复核仍超线则报错。网格加速度对两次时间差分敏感，关注该量时应读取独立精度结果。

本次各组均指定同一个 `--inputs "$B/m5-study/inputs" --reuse-inputs`，复用前次圆管的网格和分区。复用时校验形状和时间设置，记录网格与分区摘要。中断后可用相同参数附加 `--resume`。首轮同一网格的优化前后输出由脚本进行去重节点对照。跨组使用 `compare_fsi_volume_fields.py`，只允许完全相同的网格、分区和算例。

### 速度、网格和 MatNest 的联合优化

在 `native-tube.opts` 之后加载 [native-tube-blocks.opts](../../benchmarks/kernels/fsi_server/native-tube-blocks.opts)。以下三个开关默认关闭，适用于 CPU 四场 M5。速度和网格专用 PC 固定下表所列算法。与 `34.opts` 的相应设置相容，若显式指定了冲突的排序、填充或重叠，初始化会报错。若需自定义，关闭对应开关。

| 开关 | 实现与限制 |
|---|---|
| `-eon_velocity_block_ilu true` | 将每个进程的速度对角块打包为节点主序的 SeqBAIJ(3)，对完整 3×3 块采用自然序 ILU(0)。每次刷新重新填充系数和数值分解。块不完整或结构变化会报错。 |
| `-eon_ale_components true` | 限制型加性 Schwarz，重叠一层，RCM 排序。三个方向共用一个标量 ICC(1) 因子，合并交换三个右端。向预条件器发布新网格矩阵时检查有限值、跨方向耦合及方向间差异。跨方向值必须严格为零，同向系数差最多为所在三行最大绝对值的 `32ε`。不适用于有分量耦合的网格弹性算子。 |
| `-eon_nest_borrow true` | 从 PETSc 当前叶矩阵获取只读系数，作用后立即归还。保留列置换和行块计划，关闭需要重排数值的乘法流。`nest_borrow` 只列 0 号进程少存的系数字节。 |

该预设保持原精度、积分和真残量要求。`-nonlinear_krylov_ordinals 3` 沿用前一版的历史预测范围，避免仅在首轮修正中使用历史时的网格加速度偏差。`-eon_fsi_accel 39946` 保留单向量与宽度 4 的对照。改回 `39947` 可额外检查宽度 1、2、3、5、6。`nest_validation` 单列参考乘法数、比较次数与最大进程时间。该时间已计入 `assembly_finalize_seconds` 和 `assembly_seconds`。详见[装配分解和等自由度复测](../research/data/fsi-hex8-blocks/README.md)。

`tet` 是原设置纯 Tet4，`tet-blocks` 和 `hex-blocks` 使用推荐的联合预设。`hex-full` 额外恢复全部宽度检查。`hex-fast` 和 `tet-fast` 是仅对第一次修正做预测的实验组，常规容差的网格加速度差超过统一检查线。`hex-previous` 需用 `--previous` 指定前一版可执行文件，和 `hex-blocks` 同跑时要在原容差下通过 `2e-9` 场差检查。在上述环境可直接生成两组等自由度输入并复测。

```bash
cmake --build "$B" --target verify_velocity_block_ilu verify_ale_components
ctest --test-dir "$B" --output-on-failure -R '^(velocity_block_ilu|ale_components)_mpi[124]$'
python3 "$driver" --exe "$B/eonsim" --out "$B/blocks-pairs" --repeat 4 \
  --only tet hex-blocks tet-blocks
```

### 压缩 SpMV 和耦合交换

按顺序加载 `34.opts`、`native-split.opts`、`native-tube.opts`、`native-tube-blocks.opts` 和 [native-tube-spmv.opts](../../benchmarks/kernels/fsi_server/native-tube-spmv.opts)。沿用上文时间积分、双精度、前三次修正预测和真残量验收，新增开关默认关闭。

- `-eon_nest_compact true` 需要 M5、`-eon_nest_borrow true` 和 `-eon_nest_block_spmv true`。按实际 CSR 列号匹配行，连续 xyz 三项仅存首列，分别为本地和远程列选择 16 位或原宽度。标量乘法、历史向量组和 BIPN 共用压缩图。无可压缩行时保留原面板。若加速掩码包含 16 或 64，下三角乘法或探针仍需完整列号。物理 PETSc AIJ 始终完整保留。
- 每次发布后重新判定严格为零的网格到流体耦合行块、逐位相等的偏移行系数。没有阈值截断或系数量化。网格到流体耦合进入非零状态后恢复全部乘加。
- `-eon_coupling_halo true` 将预条件器四次乘法中的远端输入交换配成两组，继续使用原有 PETSc 局部乘法和加减顺序，启动时对照四个独立 `MatMult`。与掩码位 16 互斥。单进程无须交换，沿用原乘法。
- `nest_traffic` 中 `compact_index_bytes` 与 `retained_index_bytes` 合计为额外乘法计划的列索引负载。`scalar_index_bytes` 是同一标量图的未压缩列号字节数。`calls` 按步计数。`skipped_bytes` 和 `shared_bytes` 分别是该步单向量乘法省去的逻辑系数读取，按所有进程求和。`local_max`、`wait_max` 和 `remote_max` 独立取最慢进程，不能相加求总时间。

[圆管测速驱动](../../benchmarks/solvers/benchmark_fsi_hex8.py)可使用同一构建对照旧新选项，无须保存旧程序。要测完整跨版本差异，以 `--previous` 指定前一版程序，并将下面的 `*-blocks` 换为 `*-before`。每轮都检查固定网格的场差。`hex-index` 只使用索引压缩及系数复用，`hex-halo` 只合并耦合通信。

```bash
python3 benchmarks/solvers/benchmark_fsi_hex8.py --exe "$B/eonsim" \
  --out "$B/compact-study" --repeat 4 --only hex-blocks hex-spmv tet-spmv tet-blocks
```

详见[同预设复测、分项和精度](../research/data/fsi-spmv/README.md)。

## 原生 Tet4 + Prism6 薄层与非结构化弓形

`--kind tet-prism` 保留 Tet4 仿射内核。六节点流体单元在 CPU 的七分量显式残量和完整切线上自动使用 Prism6 专用路径。每次试探构形计算一次几何混合导数和节点增量，默认六个积分点共享这些数据，各点重新计算当前映射、梯度、稳定化量和物理 Hessian。常规和高阶积分点数均不变。十槽布局、方向作用、约化预条件和设备装配保留各自路径。

`--layer-fraction` 是流体最外 `layers` 层的总厚度与内半径之比。默认 0.2，保持原 O 形网格。下例将外层压缩到半径的 1%，保持壁厚不变，生成同节点的纯 Tet4 和混合网格并依次分区。两种拓扑都采用同一求解选项。`--reuse-inputs` 仅用于几何、分区、层厚和步数已经匹配的目录。

```bash
B=build/fsi-vol
python3 benchmarks/solvers/benchmark_fsi_hex8.py --exe "$B/eonsim" \
  --out "$B/layer-ab" --repeat 4 --layer-fraction .01 \
  --only prism-layer tet-layer tet-base prism-base
```

`*-base` 在新程序上保留上一节预设。`prism-ale` 和 `tet-ale` 仅追加 `-eon_ale_fused_rhs true`，便于单独核对速度块的收益。`*-layer` 再加载 [native-tube-layer.opts](../../benchmarks/kernels/fsi_server/native-tube-layer.opts)。若需要包含 Prism6 新内核的跨版本对照，将两项 `*-base` 改成 `*-prior` 并加 `--previous <上一版程序>`。`results.json` 中的 `phase_pairs` 保留各轮的分项时间比。每次输出核验均在相同拓扑、相同分区上对比。若只提供两种新拓扑，则仅核查求解条件、真残量、守恒和计时，无法提供优化前后场差。

- `-eon_velocity_fused_ilu true` 要求启用 `-eon_velocity_block_ilu true`。使用原 PETSc 速度块 ILU(0) 的自然节点序因子，三个分量一起前代和逆代。仅内部私有副本有额外的向量读取空间。
- `-eon_ale_fused_rhs true` 要求启用 `-eon_ale_components true`。在原 RAS(1)、RCM 和标量 ICC(1) 下同时推进三个右端。原有 ALE 三分量等价性检查仍生效，分量耦合的弹性网格不适用。
- 两项默认关闭。因子重建后逐点对照 PETSc 参考作用。布局不匹配或探针结果不相等时，该进程使用原生 PETSc 代入。查看 `velocity_fused_ilu` 和 `ale_fused_rhs` 的 `active`、`owners` 和 `native`。测速驱动要求参与计算的所有进程实际启用，以免把回退结果当成优化路径。

[非结构化弓形生成器](../../cases/fsi/generate_unstructured_arch.py)使用 NumPy 和 SciPy 构造三维散点 Delaunay Tet4 核心、径向两层 Prism6 和 Prism6 壁。该合成几何有弯曲和渐缩，不含分支或患者数据。[独立检查](../../tests/verify_fsi_arch.py)覆盖单元方向、内部完整共面、两侧界面反向环序、原生 VTU 单元清单、串并行场差和末态通量。已生成的目录可用 `--input` 在无 SciPy 的计算机上校验。

```bash
python3 cases/fsi/generate_unstructured_arch.py --output "$B/arch-input"
python3 tests/verify_fsi_arch.py --input "$B/arch-input" --executable "$B/eonsim" \
  --mpiexec "$PETSC_DIR/bin/mpiexec" --work "$B/arch-check" --m5
```

详见[常规与薄层圆管实测及精度记录](../research/data/fsi-prism6/README.md)。

## 复核与计时

```bash
ctest --test-dir "$B" --output-on-failure -R '^(fsi_mapped_jacobian|fsi_volume_verification)$'
cmake --build "$B" --target benchmark_fsi_mapped
taskset -c 4 "$B/benchmark_fsi_mapped"
```

[局部测试](../../tests/verify_fsi_mapped.cpp)检查扭曲单元的几何矩、仿射场、逐列差分、方向作用及移动四边形出口。[集成测试](../../tests/verify_fsi_volumes.py)比较 1/2 rank，包含重启、时间积分、预条件、两域输出和故意不匹配的界面。

以下命令使用 Linux 的 `/proc` 与支持 `--bind-to core` 的 Open MPI，要求 AVX2 及相容的 PETSc 依赖。先保留修改前可执行文件并把 `OLD` 设为其路径。没有历史文件时可省略主组的 `--baseline "$OLD"` 并跳过新旧配对组，仍能与当前纯 Tet4 对比。输出目录应为新目录。

```bash
D=build/tube-study
driver=benchmarks/solvers/benchmark_fsi_volumes.py
common=(--exe "$B/eonsim" --size medium --ranks 8 --steps 4 --warmup 1 \
        --backend m5 --inputs "$D/inputs")
python3 "$driver" "${common[@]}" --out "$D/main" --baseline "$OLD" --aligned --repeat 4
python3 "$driver" "${common[@]}" --out "$D/pairs" --baseline "$OLD" --only tet --repeat 8 --reuse-inputs
python3 "$driver" "${common[@]}" --out "$D/gauss4" --only tet hex --mapped-high-order --repeat 3 --reuse-inputs
fields=benchmarks/solvers/compare_fsi_volume_fields.py
for i in 1 2 3 4; do
  python3 "$fields" "$D/main/run-$i/legacy" "$D/main/run-$i/tet" \
    --max-abs 2e-9 --out "$D/fields-tet-$i.json"
done
python3 "$fields" "$D/gauss4/run-1/hex" "$D/main/run-1/hex" --out "$D/fields-hex.json"
python3 benchmarks/solvers/compare_fsi_aligned_nodes.py "$D/main" --trial 1 --out "$D/aligned.json"
```

`--aligned` 增加相同基础 O 形网格的对照。最后一条命令用末态坐标减位移还原参考节点，逐域检查每个 Tet4 参考节点都有唯一对应，单列四类混合网格额外的过渡节点。不同离散的场差仅表示敏感性。重复启动时用 `--reuse-inputs --resume`，驱动会核对可执行文件、源码、脚本、选项、网格、分区及其他元数据。每组的 `results.json` 保存每次运行的逐步数据和摘要，`summary.csv` 适合制表。输入准备时间单列。约 20 万指流体和管壁的体单元总数。不同配置的未知量、非零元、积分工作量与几何分辨率均可能不同，比较时应同时读取这些列和计时范围。

## 分开考察流体与管壁离散

完成 `--aligned` 主组后，可以在相同基础网格上只改变管壁。下面的[管壁对照](../../benchmarks/solvers/study_fsi_volume_wall.py)读取第一轮的原始输出。它核对流体文件的 SHA-256、时间步、算例、构建与求解选项，再计算尚缺的五个组合，不把这组单次计算并入性能中位数。

```bash
python3 benchmarks/solvers/study_fsi_volume_wall.py --study "$D/main" \
  --inputs "$D/inputs" --exe "$B/eonsim" --out "$D/wall" --extra-wall 4 8
```

`wall/results.json` 中 `fluid_only` 表示固定两层 Tet4 壁后替换流体近壁区，`wall_only_N` 表示固定含三棱柱的流体网格后替换 N 层实体壁。`*_refine_N_M` 比较同一壁单元从 N 层到 M 层时的流体场和管腔界面位移。新增壁内节点不参加跨层数的界面对照。

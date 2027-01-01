# EONSim

[三维热弹性](cases/thermoelastic/README.md)支持稳态热应力和瞬态双向耦合。位移与温度共同求解，可用 `-block_pc` 分块预条件。随仓库提供自由升温、完全约束和非均匀换热三个可直接运行的算例。

[三维结构拓扑优化](cases/topopt/README.md)可直接运行 `./build/release/eonsim -case cases/topopt/cantilever.yaml`。在静力线弹性固体中按指定材料用量优化柔度，输出密度场、灵敏度和迭代历史。

[二维多边形虚拟元](cases/vem/README.md)提供独立的 C++17 入口 `eonsim-vem`，支持一阶泊松、平面应力、平面应变与稳态导热驱动的平面应力。附[研究资料与示例核对](docs/research/VEMHUB.md)。

[跨算例调参与精度回归](benchmarks/portable/README.md)提供独立流体、超弹性固体和 FSI 的配置示例，说明如何切换线程、校验原方程残差、按同轮实测成本筛选参数。

可选的 [NVIDIA GPU 计算路径](docs/development/CUDA_COMPUTE.md)支持双精度 CG、FGMRES、Q2/Q3 六面体部分装配和单体 FSI 的四类一阶流体体积分。用 `release-cuda` 构建，求解时加 `-eon_gpu -eon_gpu_report`。默认构建及运行仍使用 CPU。

单体流体及刚体、弹性 FSI 可以用 `-schur_pc -eon_gpu -eon_gpu_schur` 将 Schur 预条件的迭代应用放到设备上。弹性管道基准另加 `-schur_local_ilu -schur_fsi_sweep -fsi_coo -fsi_gpu_assembly`。PETSc 在主机建立预条件器，原方程和物理验收保留。见 [GPU Schur 运行与大网格对照](docs/development/CUDA_SCHUR.md)。

已装配算子可以用 `-eon_gpu -eon_gpu_sell` 开启 [SELL-C-σ](docs/development/CUDA_SELL.md)。与 `-eon_gpu_schur` 组合时，主矩阵和预条件内的稀疏乘法一起切换。用 `-eon_gpu_sell_c` 和 `-eon_gpu_sell_sigma` 指定每片行数与排序窗口。

独立流体、固体、给定运动的 ALE、共形单体 FSI、Poisson 和一阶三维标量可直接读取 Tet4、Pyramid5、Prism6、Hex8 纯网格或共形混合网格。方程和边界条件由算例指定，单元类型从 Gmsh 文件自动识别。见[同一混合网格的四个算例](docs/development/VOLUME_FE.md)和[六面体直管与受拉直杆](docs/development/HEX8_MECHANICS.md)。[混合网格 FSI 圆管](docs/development/FSI_VOLUME_ELEMENTS.md)给出三棱柱边界层、纯 Hex8 和四类单元共形过渡的生成与对比命令。

长算例可用 [Slurm 批量运行与 Agent 交接](docs/development/ASYNC_01_12.md)规划计算、分段恢复和核验。首次接入可先回放历史 CSV。

通用 FEM 的时变 Robin、P2/P1 Stokes、Hex/Prism、非匹配单体 FSI 和高阶 Hex 已提供原生算例。配置和适用范围见[阶段验收表](docs/development/FEM_GEN_14_22.md)与[运行配方](cases/recipes/README.md)。

真实管 B、C 的固定 physics/FGMRES 可以按各场实际 GAMG 粗矩阵的行数、所有权与预算缩减通信域。终版在 B20 的 32×1、C20 的 128×1 上通过了同版独立 LU 配对；终版 C20 在相同 128 核分配上较最快未缩域基线缩短 10.01%（441.720 → 397.516 s）；B/C 整体 pressure-MG 的冻结首系统仍未通过原方程门槛。[第六阶段报告、配置与运行入口](docs/development/FSI_SCALABLE_06.md)

外部 svFSI B 对照已用原生矩阵和返回向量定位网格求解停滞。调整网格 CG 后，B4 在 780 s 内推进 3 步，仍有 FS 和 MS 校正超限，外部 B20 加速比尚缺合格样本。[原生 B 验证](docs/research/data/fsi-scalable-05/native-ms.md)

真实管 B 的 20 步窗口经独立 LU 和 physics/FGMRES 校准。固定容差从 `1e-8` 调到 `1e-6`，三对正式样本的中位耗时从 67.377 s 降至 53.450 s；实测 inexact forcing 在同一窗口慢 20.47%。[第五阶段验证](docs/development/FSI_SCALABLE_05.md)

同一固定精度下，将 physics 粗层缩至单 rank 使真实管 A20、B20 和 C20 的正式中位时间分别下降 22.20%、30.02% 和 4.26%。A20 的整体 pressure-MG 开启 Braess owner 本地读写后，耗时从 6.334 s 降至 2.974 s。[A/B/C 同精度通信样本](docs/development/FSI_SCALABLE_05.md#c20-的固定精度粗层通信)

真实管 C（924,953 DoF）在 64 MPI 上完成 224 步七周期。独立 LU 与固定迭代通过 56 个保存相位的全场比较、完整历史、质量、界面及 RCR 检查。两种轨迹的末两周期均达到归一化 1e-3 稳态标准。固定迭代累计用时 6967.30 秒。[C 管数值结果](docs/development/FSI_SCALABLE_05.md#c-的连续时间轨迹)

弹性管第四阶段增加了逐校正的直接法精化和严格参考轨迹检查。B 首系统的写回精度和合成网格的配对计时见[第四阶段收据](docs/development/FSI_SCALABLE_04.md)。

C++17 / PETSc 多物理场求解器，包含独立流体、独立固体、单体刚体 FSI 和单体弹性 FSI 的可运行基线。
使用 Tet4 多物理场、Tri3/P1、Quad4/Q1 及直边 Tri3/P2 二维标量、MPI owned/ghost 分区、METIS/HDF5 预处理和 PETSc KSP/SNES。
时间格式包含BE、变步BDF2及适用的一阶/二阶generalized-alpha；具体支持矩阵见[时间离散](docs/development/TIME_INTEGRATION.md)。
[三维固体材料](#三维固体材料)包含各向同性和纤维增强超弹性。耦合流体、结构/刚体和 ALE 同时收敛后提交状态。

当前验证包括随仓库提供的立方体/旋转通道、弹性块和活塞算例；流体/固体支持区域材料与分量约束，弹性 FSI 支持独立共形双网格。尚不包含通用表达式、非匹配界面、重网格或大规模扩展性保证。
**截至 PR #65 的功能（2026-11-27）**：固定 AIJ/可选 FSI Jacobian COO、默认残量 COO、合资格 SNES/KSP/PC 复用、可选 ghost overlap、SIMD、自适应 PC、collective HDF5/XDMF 输出；可选联合速度 field AMG/GAMG/BoomerAMG、LSC/BFBt/物理 PCD、RCR 端口 Schur、界面 mixed patch 及局部 FP32。后续 #61–#65 增加可选整体 FSI MG、精确 matrix-free、reduced P、partial assembly、native FP32、逐层鞍点/散度增强、colored Vanka 与 deflated FGMRES。默认求解配置不因新选项自动改变。

各阶段的实际结果、使用入口、最新证据及未达目标见 [当前能力矩阵](docs/development/CURRENT_STATUS.md) 和 [开发路线](docs/development/ROADMAP.md)。尚未证明网格无关收敛、多节点生产扩展或全局混合精度收益。

2026-10-30 新增 [通用 FEM 架构规划](docs/architecture/GENERAL_FEM_ARCHITECTURE_PLAN.md) 与
[20 组上游学习矩阵](docs/research/FEM_FRAMEWORK_LEARNING_2026-10-30.md)，覆盖多拓扑/空间、边界与非匹配接口、时间格式、DoF/预条件及并行输出。它们提供总体路线；本次G0/G5/G1实现范围见[集成验证](docs/development/FEM_INTEGRATION_VALIDATION.md)，其他阶段不随之完成。

2026-10-31：G0B/G0/G5/G1 已通过 PR #23 合入 main；主锁 Debug/Release 各 60 项及旧锁专项 13 项是该检查点的通过记录，后续运行应读取实际 inventory。PR #24 已将日常 CI 固定为 PETSc 3.23.7 Debug/Release；后续增量 CI 按 PR 改动选测、复用同 PR 成功证据，数值 Push 触发移除，详见[构建与验证](docs/development/BUILD_AND_VALIDATION.md)。下文 P/B 阶段数值与环境保留历史口径，不代表本次重新测试。

## 新增能力与说明

- [三维传热传质](docs/development/HEAT_MASS_3D.md) 支持给定速度下的稳态或瞬态温度、浓度联立求解，含线性反应热、两场独立边界和 MPI 分区。[稳态算例](cases/heat_mass3d/steady_patch.yaml)和[封闭反应算例](cases/heat_mass3d/closed_reaction.yaml)可直接运行。

- [FEM-GEN-13：规定时程的非负反应](docs/development/FEM_GEN_13_TIME_REACTION.md)：既有 P1/Q1/mixed/P2 支持共同 stage 反应矩阵、区域时程、自动事件与完整恢复身份；[PR #108](https://github.com/saitoasukakawaii/EONSim-new/pull/108) 跟踪最终交付。

- 20 mm 弹性直管提供两套可直接运行的网格、80 Pa 升压输入、PETSc 场分块选项和各步真实线性残量。[输入、运行命令与对照结果](docs/research/data/fsi-linear-transient-2026-11-24/arterial-solvers.md)
- [2026-11-24 开源 HPC 调研与 EONSim 开发报告](docs/research/HPC_UPSTREAM_REVIEW_2026-11-24.md) 汇总 50 个项目、Tet4 黏性核配对测量与血管 FSI 后续验收。

- [DoF语义与三种预条件分组](docs/development/DOF_AND_PC_GROUPING.md)：物理验收字段与PC分组分开，默认存储不变。
- [时间离散、支持矩阵与checkpoint迁移](docs/development/TIME_INTEGRATION.md)：共同stage的单体FSI、完整accepted历史、失败重试。
- [二维Poisson/扩散](docs/development/SCALAR_2D.md)：Tri3、原生Quad4、相容混合网格，命名边界/材料、Neumann零空间、MPI与PVD输出。

## 环境与构建

需要 CMake ≥ 3.21、Ninja、C/C++17 编译器、实数双精度 PETSc、匹配的 MPI、
BLAS/LAPACK、METIS、HDF5 和 yaml-cpp（当前验证版本 0.8.0）。运行已保存的算例不需要 Gmsh 或 Python；
重新生成网格及可选验证脚本需要 Python 3。

### 编译期 SIMD 选择

`EONSIM_SIMD` 默认为 `AUTO`。本机 x86 构建时，CMake 检查配置主机的 CPU、操作系统和编译器，按 AVX-512F、AVX2、工具链默认目标的顺序选择。交叉编译时 AUTO 保留工具链目标。`PORTABLE` 不追加 ISA 参数，已有的 `-march` 等参数仍有效。构建后没有运行时分派。登录节点和计算节点型号不同时，请显式指定所有运行节点都支持的指令集。依赖库也必须兼容这些节点。

```bash
cmake -S . -B build/avx2 -DCMAKE_BUILD_TYPE=Release -DEONSIM_SIMD=AVX2
cmake -S . -B build/avx512 -DCMAKE_BUILD_TYPE=Release -DEONSIM_SIMD=AVX512
cmake --build build/avx2 --target eonsim --parallel 2
cmake --build build/avx512 --target eonsim --parallel 2
```

配置输出中的 `EONSim C++ SIMD` 显示最终选择。指令集不会自动改变求解算法。跨单元作用需要 `-fsi_matrix_free -fsi_partial_assembly -fsi_matrix_free_simd`，用 `-fsi_assembly_report` 核对满批数。M5 的跨场乘法需要四场 MatNest 及 `-eon_fsi_accel` 的位值 4，配合 `-fsi_matnest_report` 核对乘法计数。外层分块 Arnoldi 通过 `-eon_outer_report` 查看向量宽度。M5 与 Matrix-free 需分开测试。单元内的 28 列 VMS Pack4 仍为四列路径。

云端主验证环境固定PETSc 3.23.7、OpenMPI 5.0.8及GCC15.3，另保留PETSc3.19.6手动故障兼容专项，不进入日常CI。
完整版本/来源见[依赖锁](environments/README.md)，干净恢复及证据查看见[构建与验证](docs/development/BUILD_AND_VALIDATION.md)。

```bash
scripts/cloud/restore.sh 3.23.7
scripts/cloud/run.sh 3.23.7 debug core
scripts/cloud/run.sh 3.23.7 release core
```

已有匹配依赖的手工环境仍可使用原presets（编译并行度按实际CPU/内存配额设置）：

```bash
cmake --preset debug
cmake --build --preset debug --parallel 2
cmake --preset release
cmake --build --preset release --parallel 2
./build/release/eonsim -case cases/poisson/case.yaml
```

预设生成 `build/debug` 和 `build/release`。Debug 设置 `MHPC_DEBUG=1`，Release 设置为 `0`；
两者使用相同方程、约束和停止准则。输入/几何有效性、非有限值、KSP 不收敛和真实残量检查
在 Release 中保留。应用将未设置的 `OMP_NUM_THREADS`、`OPENBLAS_NUM_THREADS`、
`MKL_NUM_THREADS` 设为 `1`，保留已有设置。启用 OpenMP 的构建还会在未指定
`OMP_NUM_THREADS` 时将运行时默认值设为 1。简表中的 `OMP default` 显示 rank 0 的
OpenMP 默认团队大小上限。显式的 `-fsi_threads` 仍控制 FSI 单元装配。

复现实验时建议在启动进程前设置线程数，部分数学库会在进入 `main` 前读取环境。
Poisson 的 `kv` 摘要记录环境变量，实际进程还可能有 MPI 等库的辅助线程。

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  ./build/release/eonsim -case cases/fsi/elastic.yaml -log_format table -log_interval 4
```

P0–B5 历史验证环境使用 GCC 13.3、PETSc 3.23.2（优化构建、实数双精度、32 位 PetscInt）、
OpenMPI 4.1.6、OpenBLAS 0.3.26。应用网格 ID 使用 64 位，进入 PETSc 前检查代数编号范围。
当时的 Debug 应用也链接这套优化 PETSc；它不等同于 PETSc 自身的调试构建。

## 求解日志

直接在终端启动 `eonsim` 时，默认显示简表。管道、文件重定向、MPI 多进程以及识别到的 MPI 或 Slurm 启动作业默认保留全精度的 `key=value` 日志。需要在作业日志中看简表时，用 `-log_format table` 明确指定。MPI 简表只由 rank 0 输出。

```bash
# 每四步显示一次，保留本次运行的首末步
./build/release/eonsim -case cases/fsi/elastic.yaml -log_format table -log_interval 4

# 脚本需要原始字段和 status=success
./build/release/eonsim -case cases/fluid/transient.yaml -log_format kv > flow.log
```

弹性 FSI 的进度行示例（耗时随机器和负载变化）

```text
 Step       Time        dt SNES  KSP   Residual     Mean dx    Fluid Fx Wall (s)
--------------------------------------------------------------------------------
    1       0.02      0.02    2    2  4.925e-12  3.0900e-04  2.2743e-01    0.003
    4       0.08      0.02    2    2  3.769e-13  1.9933e-03  1.0677e+00    0.007
    8       0.16      0.02    2    2  3.641e-13  2.7382e-03  1.4374e+00    0.013
   10        0.2      0.02    2    2  7.114e-14  2.2329e-03  1.1866e+00    0.017
```

- `Time` 和 `dt` 是已接受的物理时间和实际步长。小步长时，时间列会增加有效数字。`SNES`、`KSP` 是本次成功求解的非线性与累计线性迭代次数。ALE 的 `KSP` 只计流体，`MeshKSP` 单列本步网格延拓的迭代次数。
- `Residual` 是施加约束后的非线性残差二范数。线性问题显示真实残差。弹性 FSI 的 `Mean dx` 表示步末界面平均 x 向位移，`Fluid Fx` 表示带符号的流体力 x 分量。广义 α 方法用 `Stage Fx` 标记积分阶段评价的力。
- `Wall (s)` 是 rank 0 进入时间循环以来的累计秒数。末行耗时从读取算例前计到最终输出，排除 PETSc 初始化和收尾。若 `-stop_after` 提前结束，简表会注明停步位置。
- `-log_interval N` 取正整数，默认 1。它只控制简表中的进度行，保留重启后首步、步号为 N 倍数的步和实际末步（含 `-stop_after`）。缩步重试、失败信息、显式诊断和结果文件不受采样影响。
- `-log_format auto` 恢复默认选择。用于定量分析时请选 `kv`，简表对显示值做了舍入。`-schema`、`-prepare`、`-inspect` 和 `-dry_run` 保持原输出。
- 求解成功标记 `[OK]` 或 `status=success` 在 PETSc 收尾成功后写出。批处理请同时检查进程退出码。重试耗尽时，可从标准错误查看失败步号、最后接受的时间、本次尝试的步长和重试次数。

### 流体和 FSI 的分阶段统计

```bash
# 看装配、预条件器、线性求解和总耗时，显示第 1、4、8、10 步
./build/release/eonsim -case cases/fluid/transient.yaml -log_format table -log_interval 4 -log_phases

# 同时生成每步记录。使用新文件，父目录须已存在
./build/release/eonsim -case cases/fsi/elastic.yaml -log_format table -log_interval 4 \
  -log_phases -log_physics -log_heartbeat 15 -log_file elastic-run.log
```

| 选项 | 作用 |
|---|---|
| `-log_phases` | 显示采样步的毫秒数、SNES 末次与首次范数之比，以及全程分项秒数。单进程列出各项占比。MPI 列出每项的最小值、均值、最大值和最慢进程编号。 |
| `-log_convergence` | 逐次显示 SNES 范数、相对首个范数的比值和增长提示。独立于步采样，可与 PETSc 的 `-snes_monitor` 同用。 |
| `-log_heartbeat S` | 按墙钟时间向标准错误提示当前步、阶段和最近一次 SNES 状态。分阶段模式默认 30 秒，其他模式默认关闭。用 0 关闭，非零范围为 0.001 至 86400 秒。MPI 仅支持单线程时，在阶段切换和迭代边界检查时间。 |
| `-log_physics` | FSI 的界面面积加权位移、步末最小流体与固体体积比，以及积分阶段的有符号净流入体积流量。刚体无固体体积比。 |
| `-log_file PATH` | rank 0 另写全步键值文件，含收敛、接受步、拒绝尝试、分项耗时、各进程总计和求解状态。自动采集分阶段数据与适用的 FSI 物理量。使用独立的新路径，不覆盖已有文件。PETSc 自身的输出仍由对应 viewer 控制。 |

`phase_step` 给出各项跨进程最大值，同一步的缩步重试计入耗时。`phase_total` 先在本地累积，再分别取最大值。`phase_rank` 给出每个进程的本地总计。表中的 `Run` 从读取算例计到写完结果，排除 PETSc 启动、收尾和最后的统计汇总。定量分析使用文件中的秒数字段。

**各计时区间存在重叠，不能相加。** `Assembly` 包含 Jacobian 和纯残差装配，融合计算归到 Jacobian。单元内核和单元写入还覆盖最终验收回调。多线程 FSI 以含写入的 `Thread batch` 代替单元内核分计。`Linear (hooks)` 是 KSP 前后回调间隔，常含预条件器建立。`PC setup` 和 `KSP solve` 分别来自 PETSc 主阶段事件。开启统计会引入计时开销，日常批处理可保持默认设置。

FSI 的 `stage_mass_residual` 以流入为正、单位为体积每时间。指定入口流量时由入口减出口及壁面通量得到，另列流体体积差商的平衡检查。其余算例使用阶段速度散度体积分的相反数。该全局量可能因局部误差抵消而接近零。广义 α 的积分阶段与步末时刻可分别从 `evaluation_time` 和 `time` 读取。

## 算例与运行

`cases/poisson/case.yaml` 配置单位立方体上的问题：

```text
-div(k grad u) = f,   k = 2
u_exact = 1 + x + 2y + 3z + x² + 2y² + 3z²
f = -12k
全部外边界：u = u_exact
```

`exact_solution: affine` 可选择 `u_exact = 1+x+2y+3z`、`f=0`，用于 patch test。
这两种制造解是明确支持的配置，不提供运行时表达式语言。坐标采用 SI 单位，标量场为本阶段验证量。

默认网格包含 125 个节点、384 个正定向 Tet4、192 个边界三角形，存在 27 个自由内部未知量。
边界 physical tags `1..6` 分别为 `x_min/x_max/y_min/y_max/z_min/z_max`，体区域 tag 为 `10`。
支持 Gmsh **2.2/4.1 ASCII** 的明确子集，Tet4（type 4）和边界三角形（type 2）；一阶点/线实体可读但不参与体积分。
高阶单元、其他三维体单元、4.0/binary、参数化和分区Gmsh输入会明确拒绝。每个外表面必须有标签三角形，
当前制造解要求所有外表面均施加 Dirichlet 条件。

YAML 中的路径相对 YAML 文件；命令行覆盖路径相对当前目录：

```bash
./build/debug/eonsim -case cases/poisson/case.yaml -diagnostics full
./build/release/eonsim -case cases/poisson/case.yaml \
  -output results/custom/solution.vtu -ksp_rtol 1e-12
```

`-diagnostics full` 额外检查约束后矩阵的对称性。默认求解器为 CG/Jacobi；
`-ksp_*`、`-pc_*` 通过 PETSc options 覆盖默认设置。`kv` 摘要显示实际求解器、容差、停止原因、
迭代数和真实残量 `||Au-b||₂`。收敛失败返回非零退出码，不输出新的结果文件。

输出文件可直接在 ParaView 打开：

- `results/poisson/solution.vtu`：Tet4 网格、`u`、`u_exact`、节点误差、原始 64 位 mesh ID 和体标签。
- `results/poisson/solution_boundary.vtu`：带 physical tags 的边界三角形及相同节点场。

节点误差与 FEM 场的 L2 误差不同：二次函数在 P1 单元内部仍有插值误差，即使某些节点值精确。
L2 和 H1 半范误差使用单元内积分计算。`kv` 摘要还包含体积、解的积分以及输入、准备、装配、
求解、误差评价和输出耗时。该小算例的耗时不代表 HPC 性能结果。

## 验证与网格加密

```bash
cmake --preset debug -DBUILD_TESTING=ON
cmake --build --preset debug --parallel 2
ctest --preset debug
```

Release 同理使用 `release` preset。可选验证仅使用 Python 标准库，包含：

- 同一二次制造解的 `4³` / `8³` 立方网格，每个小立方体分成 6 个 Tet4；检查 L2 二阶、H1 半范一阶。
- 内部节点扰动后的仿射 patch test，检查非零 lifting、体积和解积分，以及大于 32 位的原始网格 ID。
- VTU 场和 physical tags；KSP 达到迭代上限、倒置单元的明确失败。

本机 Debug/Release 均通过，三种成功算例的节点解模式间最大差为 `0`：

| 算例 | Tet4 数 | L2 误差 | H1 半范误差 |
| --- | ---: | ---: | ---: |
| 二次制造解，4 等分 | 384 | 0.06488504793 | 0.5400617249 |
| 二次制造解，8 等分 | 3072 | 0.01622126198 | 0.2700308624 |
| 畸变网格仿射解，4 等分 | 384 | 1.06e-11 | 1.80e-10 |

默认算例真实残量约 `1.67e-14`，7 次 CG 迭代。验证日志、VTU 和 `metrics.json`
保存在对应构建目录的 `verification/`。P1 另验证真实的 1/2 rank 分布式对照，见下节。

重新生成加密网格：

```bash
python3 cases/poisson/generate_mesh.py --subdivisions 8 --output results/cube8.msh
./build/release/eonsim -case cases/poisson/case.yaml \
  -mesh results/cube8.msh -output results/poisson8/solution.vtu
```

## P1 分布式运行

预处理是单进程离线操作。METIS 按体单元的完整共享面分区，每个 HDF5 文件保存本 rank 单元、
owned/ghost 节点、边界标签和 owned 行完整邻接。求解时不读取原始 Gmsh 文件，不收集全局场。

```bash
./build/release/eonsim -case cases/poisson/case.yaml -prepare results/partition2 -parts 2
/usr/bin/mpiexec -n 2 ./build/release/eonsim -case cases/poisson/case.yaml \
  -partition results/partition2 -output results/poisson2/solution.vtu
```

`solution.pvtu` 引用各 rank 的 VTU；边界有独立 `solution_boundary.pvtu`。
本机两个分区含 188/196 个单元，owned 节点 74/51，ghost 节点 0/25，全局仅 125 个节点。
标量仍采用相同局部核；PETSc 完成远程装配累加及解的 owner→ghost 同步。
`poisson_parallel` 自动检查 1/2 rank 解与积分（容差 1e-10）、PVTU、field IS 和分区缺失的失败退出。
预处理新增依赖 METIS/HDF5，优先复用当前 PETSc 安装中的头文件和库，避免混合 HDF5 ABI。

## 依赖与代码结构

项目继续使用现有 `cmake` 模块：

| 模块 | 用途 | 目标 |
| --- | --- | --- |
| `EONSimBlasLapackProvider.cmake` | 选择 BLAS/LAPACK，默认 AUTO | `EONSimBLAS::BLASLAPACK` |
| `EONSimPETScProvider.cmake` | 使用 CMake 配置包或 pkg-config 查找 PETSc | `PETSc::PETSc` |
| `FindMPI.cmake` | MPI C/C++ 探测；Linux 转交 CMake 实现 | `MPI::MPI_C`、`MPI::MPI_CXX` |

Poisson 应用现在必须有 PETSc；`OFF` 或 `AUTO` 未找到时配置失败，不再构建无求解能力的 Hello 程序。
Provider 自动读取 `PETSC_DIR`、`PETSC_ARCH`；也可用 `EONSIM_PETSC_ROOT`、
`EONSIM_PETSC_ARCH`、`EONSIM_PETSC_PKG_CONFIG_PATH` 覆盖提示。环境中的 `PETSC_ARCH`
在显式架构为空时仍会被 Provider 采用；切换到无架构安装前缀时，需同时取消该环境变量。

按 CPU 或发行目标选择数学库，见 [BLAS 与 LAPACK 后端选型](docs/architecture/L1_LAYERS_AND_DEPENDENCIES.md#blas-与-lapack-后端选型)。
CMake 默认的 `AUTO` 不区分 CPU 品牌，在 macOS 上使用 Accelerate，在其他平台优先查找 OpenBLAS。

构建通用发行版时，请显式指定 `-DEONSIM_BLAS_LAPACK_PROVIDER=OPENBLAS`。用户可将该值改为
`MKL`（Intel oneMKL）、`BLIS_FLAME`、`SYSTEM` 或 `ACCELERATE`（仅 macOS）。
测试 AMD AOCL 时，选择 `BLIS_FLAME`，将 `EONSIM_BLIS_LIBRARY` 和 `EONSIM_FLAME_LIBRARY`
分别指向同一套 AOCL 中的 BLIS 和 libFLAME 库文件。切换后端只影响 EONSim 直接链接的数学库，不会改变已安装 PETSc 的 BLAS 配置。

机器路径用本地命令或忽略的 `CMakeUserPresets.json` 设置。历史本地环境曾在 PATH 中混入 ParaView 的 MPICH 启动器；本项目验证使用 OpenMPI。手工环境可通过 `-DMPIEXEC_EXECUTABLE=/usr/bin/mpiexec`
设置匹配的启动器，多 rank 求解必须传入匹配的分区目录。

```text
include/eonsim/       配置、网格、有限元、DoF/PC、时间积分与求解接口
src/core/            YAML 解析与强类型配置
src/mesh/            Gmsh 输入、拓扑/标签检查
src/fem/             Tet4/Tri3/Quad4 几何、场布局、有效编号与界面消元
src/algebra/         PETSc 生命周期、装配、约束、KSP/SNES 与分块求解
src/physics/         Poisson、二维标量扩散、流体/固体、刚体、ALE 与单体 FSI
src/io/              VTU/PVTU、二维 PVD 序列、accepted 历史 HDF5 checkpoint
src/main.cpp         初始化、配置、运行与摘要
cases/               poisson/scalar2d/fluid/solid/motion/fsi 可运行 YAML 和网格
```

一个 `eonsim_core` library 和一个 `eonsim` 应用；所有模式通过 `-case` 选择。
设计约束入口为 [AGENTS.md](AGENTS.md) 与 [总原则](MULTIPHYSICS_HPC_DESIGN_PRINCIPLES.md)。

## 非线性字段验收

独立流体/固体、ALE 流体及单体 FSI 在返回接受状态前，逐字段检查非约束方程行的残量，
并单独检查 Dirichlet 替换行的约束误差。显式配置示例见 `cases/fsi/domains/case.yaml`：

```yaml
solver:
  relative_tolerance: 1e-10
  absolute_tolerance: 1e-12
  maximum_iterations: 30
  fields:
    velocity:  {residual_scale: 1}
    pressure:  {residual_scale: 0.01}
    mesh:      {residual_scale: 0.01}
    structure: {residual_scale: 1}
```

`residual_scale` 是**已装配方程行**的尺度：本双域例的动量取 1 N、连续性取 0.01 m³/s、
人工网格取 0.01 m²；`pressure` 的尺度不是压力未知量的 Pa。尺度由算例确定，不自动推断。
每字段还可指定 `absolute_tolerance`、`relative_tolerance`、`constraint_scale` 和 `constraint_tolerance`。
物理方程按 `rms(R/residual_scale) <= atol + rtol*initial_rms` 接受；约束按
`max(abs(x-prescribed)/constraint_scale) <= constraint_tolerance` 接受，原始反力不参与这两个范数。
初始范数取本次求解施加边界值后的状态；缩步、重启后的新求解重新计算。

`solver.fields` 非空时必须覆盖实际非线性字段，遗漏或未知名称报错；省略时各尺度为 1，
物理容差及约束绝对容差继承外层 solver。字段内未写的物理容差也继承外层；
`constraint_scale` 默认 1，`constraint_tolerance` 默认外层绝对容差，`relative_tolerance` 可为 0。
独立流体为 velocity/pressure，独立固体为 structure，FSI 再含 mesh 和 structure 或 rigid。
显式配置后，`kv` 日志会输出每字段的行数、初始和最终范数、阈值与接受状态。简表默认仅在字段未通过时展开详情。两种模式都可用 `-solver_report` 查看完整报告。

独立流体入口可显式启用 `-fluid_element_report`，按 rank/步输出单元 kernel 与 Vec/Mat 插入时间及残量/Jacobian 单元计数；默认关闭。它包含最终验收/反力回调，与 `solver_report` 的累计区间不同，不能直接相减。详见[计时契约](docs/architecture/L2_DISCRETIZATION_AND_OPERATORS.md)。

`-linear_report` 额外重新计算每次顶层线性求解的 `A*x-b`，输出原始 L2 范数、逐字段缩放 RMS 和约束最大值，并启用 `-solver_report`。该诊断增加一次矩阵乘法和全局规约。收敛时记录 `linear_residual`。耗尽 Krylov 迭代次数时，`linear_iteration_limit_residual` 记录最后一次迭代的真实残量，求解仍以失败退出。其他发散原因或启用 PETSc 对角缩放时，日志会说明残量不可用。阶段计时区分初始化、显式 Schur 配置、顶层 KSP、额外线性诊断和最终验收；计时存在嵌套，不能相加作为总耗时。

`-solver_report` 还输出按 rank 排列的 `solver_node`：可定位 FieldSplit、ASM/BJacobi 和 GAMG 粗层/下平滑器的 options prefix、KSP/PC 原因及最后一次迭代数。主 KSP 未收敛时本地输出原因树并抛出带 rank/phase/reason 的异常；失败诊断不新增 collective；即使只有一个 rank 的局部 LU 零主元，也保留具体原因。`reported_norm` 是 PETSc 记录值，`norm_type=0` 时没有范数判据，不能把零值当作物理块残量已收敛；完整含义与遍历范围见[离散与算子契约](docs/architecture/L2_DISCRETIZATION_AND_OPERATORS.md#求解-operator-与预条件器各有职责)。

默认 SNES 收敛回调要求 PETSc 默认停止条件和字段条件均通过。PETSc options 可以替换回调，
但任何正停止原因仍须通过最终重新装配后的字段验收；失败进入既有有限缩步流程，不能提交状态。
当前尺度用于接受检查，尚未对 Newton 方程、未知量或线搜索实施对角缩放，也不保证网格无关误差。

### 数值 LU 分解复用

多步流体和单体 FSI 可以显式使用 `-nonlinear_lu_reuse`。下面两条命令均使用 MUMPS，便于在 PETSc 日志中分别检查符号和数值分解次数。

```bash
./build/release/eonsim -case cases/fluid/transient.yaml -pc_factor_mat_solver_type mumps -nonlinear_lu_reuse -log_phases -solver_report
./build/release/eonsim -case cases/fsi/domains/case.yaml -fsi_coo -pc_factor_mat_solver_type mumps -nonlinear_lu_reuse -log_phases -solver_report
```

默认仍按原配置进行线性求解。启用复用时，每次 Newton 校正都重新组装 Jacobian，用先前的 LU 因子做 FGMRES 右预条件，并以当前算子的真实残差核验收敛。线性相对、绝对容差默认分别为 `1e-11`、`1e-14`，可用 PETSc 选项指定。非线性和物理验收阈值沿用算例配置。

每个因子默认最多复用 16 次，可用 `-nonlinear_pc_max_reuse N` 限制。矩阵变化、时间系数改变或迭代次数增长会提前触发重建。查看 `solver_report` 的 `pc_refreshes`、`pc_reuses` 和 `true_residual_checks`，并结合 `-log_view` 检查后端实际分解次数。限已装配的整体 LU，不与 `-ksp_type preonly`、分块预条件、手动滞后、对角缩放或关闭真实残差检查混用。小问题或快速变化的系统应按实际总耗时选择。

## 稀疏矩阵的装配与乘法

现有逐项装配、COO 和流体 Block COO 均先生成 PETSc AIJ。边界约束处理完成后，`-eon_matrix_format` 决定线性求解和 Newton 校正中用哪个矩阵做乘法。预条件器继续使用 AIJ，装配开关保持原义。

| 参数 | 块的划分 | 推荐用法 |
| --- | --- | --- |
| `csr`（默认） | 保留原 AIJ | 现有算例、标量问题和内存受限的运行 |
| `bsr` | PETSc BAIJ 固定方块 | 规则节点布局自动使用每节点分量数，如三维位移 3、速度和压力 4。也可显式给出 `-eon_block_size N` |
| `vbr` | 连续同域、同顶点、同空间和模态的分量成组 | 混合 FSI、约化界面、刚体标量。缺少语义时按已知节点宽度分组，宽度未知时逐行存储 |

```bash
./build/release/eonsim -case cases/solid/static.yaml -eon_matrix_format bsr -eon_block_size 3 -ksp_type fgmres -eon_matrix_report
./build/release/eonsim -case cases/fluid/rotated_channel.yaml -fluid_coo -eon_matrix_format bsr -ksp_type fgmres -eon_matrix_report
./build/release/eonsim -case cases/fsi/domains/case.yaml -fsi_coo -eon_matrix_format vbr -ksp_type fgmres -eon_matrix_report
```

`-eon_matrix_report` 报告格式和固定块宽，VBR 的 `block_size=0` 表示宽度可变。用 `-fluid_coo false` 或 `-fsi_coo false` 可单独切换装配。`coo` 是装配选项，不能用作 `-eon_matrix_format` 的值。纯 `preonly` 求解可能只应用预条件器，比较乘法时应使用迭代法并查看 `-solver_report`。

两种块格式都额外存储一份算子，CPU 实双精度 AIJ 保留。BSR 要求块宽整除全局行数和各进程的本地行数，且起始行对齐。块布局不合法、跨进程选项不一致、与 matrix-free、有限差分 Jacobian、`-ksp_diagonal_scale` 或 `-eon_outer_spmv` 同时启用时会报错。要求求解算子和预条件矩阵是同一对象的 LU 精化，以及需要逐行读取 VBR 的算子导出，均应切回默认格式。

## P2 独立流体

### 速度与压力如何求解

省略 `fluid.coupling` 即用原全耦合算法。运行[牵引出口示例](cases/fluid/piso.yaml)可先检查 PISO，再只改 `coupling` 复算同一问题。用不同的 `-output` 文件保存各次结果。

```bash
./build/release/eonsim -case cases/fluid/piso.yaml -output results/fluid/piso.vtu
```

| `fluid.coupling` | `fluid.mode` | 每次迭代或时间步的处理 |
| --- | --- | --- |
| `monolithic` | stokes、steady、transient | SNES 同时求速度和压力，保留现有预条件与时间积分选项 |
| `piso` | transient | 每次动量预测后做多次压力与速度校正，`fluid.piso_correctors` 为 2 到 10，默认 2 |
| `simple` | stokes、steady、transient | 外迭代每次校正一次，`fluid.pressure_relaxation` 取 (0, 1]，默认 0.3 |
| `chorin` | transient | 预测时清除旧压力梯度，投影后得到新压力 |
| `ipcs` | transient | 预测时保留上一步压力，投影求压力增量 |
| `ripcs` | transient | 在 IPCS 压力更新中减去预测速度散度乘动力黏度的节点投影 |

五个选项限三维独立固定网格流体。瞬态支持 BE 与变步 BDF2，BDF2 首步采用 BE。切换算法请从初始条件重新算，检查点需匹配方法、PISO 校正次数和 SIMPLE 松弛因子。广义 α、`solver.pc_recipe`、`-schur_pc` 和 `-block_pc` 请用全耦合路径。

PISO、SIMPLE 逐字段检查原方程残量，`solver.maximum_iterations` 限制外迭代次数。默认对外迭代做深度 6 的 Anderson 加速，`-fluid_anderson_depth 0` 可关闭，允许 0 到 12。投影法每步求一次压力，迭代上限用于动量预测。`stage_residual` 检查预测和校正方程，`unsplit_residual` 另报校正后原方程的残量。后者含分裂误差，应结合流量、散度和时间步细化判断。VTU 中的 `momentum_residual` 始终取最终场重新装配的结果。

分块子求解使用 PETSc 前缀 `-fluid_momentum_`、`-fluid_pressure_`，投影另有 `-fluid_mass_`。例如 `-fluid_pressure_ksp_monitor` 可观察压力迭代。动量、质量以及 PISO/SIMPLE 压力默认直接求解。投影的压力算子用一致质量逆作用，FGMRES 用集中质量近似构成预条件。实现和量化对照见[算法记录](website/drafts/fem-pressure-correction.md)。

### 固定网格流动传热

在三维独立流体的 `fluid` 内添加 `heat`，求解不可压流驱动的温度对流扩散方程。省略时沿用原流场、输出和检查点。输入示例有[壁面加热通道](cases/fluid/heated_channel.yaml)、[瞬态启动](cases/fluid/heated_startup.yaml)和[线性温度解析解](cases/fluid/flow_heat.yaml)。

```bash
./build/release/eonsim -case cases/fluid/heated_channel.yaml -log_format kv
./build/release/eonsim -case cases/fluid/heated_startup.yaml -heat_ksp_monitor
```

`fluid.heat` 内的 `specific_heat` 和 `conductivity` 分别为全域比热容 [J/(kg·K)] 和导热系数 [W/(m·K)]，均须为正。密度取每个流体单元的材料值。可选体热源 `source` [W/m³] 与初温 `initial_temperature` [K] 默认为 0，初始定温节点按边界赋值。默认 `supg: true`。瞬态可选 `lump_capacity: true` 对 Galerkin 热容做行和集中，默认用一致热容。集中热容会改变时间离散的数值响应，不能保证所有网格或工况下温度无振荡。

在 `fluid.heat.boundaries` 下按物理面标签选择一种条件。正热流指向流体。未列出的面为零导热通量，出口仍可随流动带走热量。流入面宜给定温度。每个稳态连通域至少有一个定温或对流换热面，相交的定温面须取相同温度。

| 配置示例 | 含义 |
| --- | --- |
| `1: {temperature: 300}` | 定温 300 K |
| `3: {heat_flux: 1}` | 向流体输入 1 W/m² |
| `4: {coefficient: 0.2, ambient_temperature: 300}` | 换热系数 0.2 W/(m²·K)，环境温度 300 K |

温度使用本步收敛的速度，支持现有固定网格流体方法及其允许的时间格式。瞬态跟随 BE、变步长 BDF2 或 generalized-α，流动与温度都通过验收后再推进并写同分区检查点。温度单独使用 GMRES/Jacobi，默认沿用 `solver` 的迭代上限与容差，可通过 `-heat_ksp_*`、`-heat_pc_*` 调整。温度不参与流动的 `solver.fields`。

在 ParaView 中查看节点场 `temperature` [K]。每步的 `heat_storage`、`heat_advection`、`heat_source`、`heat_natural_in` 和 `heat_dirichlet_in` 均以 W 计，取方程评价时刻。前两项之和减去后三项之和为 `heat_balance_error`。其中对流项为体积分，定温面输入由消元前的离散反力计算。此功能限固定网格单向强制对流，未加入温度反馈、固体域或流固传热界面。

### 固定网格装配

固定网格独立流体有三种 Jacobian 写入方式。

```bash
./build/release/eonsim -case cases/fluid/transient.yaml -fluid_element_report
```

多步瞬态默认按节点对合并 4×4 速度与压力块，复用压缩 COO 图。应用层持久数值和槽位缓存的预算默认为每个 rank 64 MiB，可用 `-fluid_matrix_cache_mb N` 调整，不含建图临时数组及 PETSc 内部开销。任一 rank 超出预算时全体回退到逐单元写入。稳态和单步问题默认逐单元写入。

大规模迭代求解可按需组合以下选项。先在目标网格上比较总时间和峰值 RSS，再决定是否采用。

| 选项 | 生效范围 |
| --- | --- |
| `-schur_pc -schur_local_ilu` | 速度、网格和结构块使用局部 ILU(0)，多 rank 采用每进程块 Jacobi。压力保留 SELFP 和 GAMG。不与 `-schur_velocity_block3` 共用。 |
| `-schur_pc -schur_local_ilu -schur_fsi_sweep` | 弹性 FSI 在多个 MPI 进程上仅给结构块增加一层 ASM 重叠，单进程保持 ILU。显式子求解器选项优先。 |
| `-nonlinear_krylov_predict` | 仅用于新鲜装配的 FGMRES 和原方程残差校验。可配合 Schur 或 `-nonlinear_lu_reuse`。前两个 Newton 序号各保留两次修正，可加 `-nonlinear_krylov_history 1..6` 改变深度，重算当前矩阵作用。不与其它初猜、回收或非精确 Newton 策略混用。 |
| `-fluid_aij_slots` | 单 MPI 进程固定网格流体，校验图后把贡献直接写入 CPU SeqAIJ。沿用 `-fluid_matrix_cache_mb` 限制槽位表。与显式 `-fluid_coo` 互斥，超预算会报错。 |
| `-fluid_threads 4` | 固定网格流体分批并行求值，按原顺序写入。默认 1，多线程要求 OpenMP。 |
| `-fsi_coo -fsi_threads 4` | 合资格的共形 FSI 用连续段映射写入，可用 `-fsi_coo_runs false` 对照原标量映射。非匹配投影保留加权路径。 |

用 `-log_format kv -log_phases -solver_report -linear_report` 复核阶段计时、迭代和真实残差。[十万到近百万单元对照](benchmarks/kernels/benchmark_million_flow.py)在 Linux 上同时采集末场和峰值内存。[三角求解对照](benchmarks/kernels/benchmark_flow_fsi_reuse.py)可加 `--triangular-only`，保持 LU 复用策略一致并记录 PETSc 的 MatSolve 次数和时间。

复现 32 步长时程对照可用 [Linux 驱动](benchmarks/kernels/run_long_flow.py) 和[结果核验](benchmarks/kernels/benchmark_long_flow.py)。下列命令要求独立工作目录、PETSc Release 新旧两个程序以及可用的四个 CPU。默认逻辑 CPU 为 2、4、6、8，可在第二行用 `--cores` 指定。

```bash
python3 benchmarks/kernels/run_long_flow.py --prepare --work "$WORK" --archive "$LOG" --exe "$OLD"
python3 benchmarks/kernels/run_long_flow.py --study --work "$WORK" --archive "$LOG" --exe "$OLD" --candidate "$NEW"
python3 benchmarks/kernels/benchmark_long_flow.py --work "$WORK" --archive "$LOG" --old-tag ref --new-tag opt
```

显式 `-fluid_coo false` 选择逐单元 `MatSetValues`，`-fluid_coo` 选择原有未压缩的全贡献 COO。
COO 在每个 `NonlinearSystem` 生命周期开始时准备一次
本地单元贡献图，后续 Newton、时间步及重试只更新数值；PETSc 汇总重复坐标和远程行贡献。
残量、边界载荷、约束、字段验收及原始反力使用原路径。此选项仅用于独立固定网格流体，
FSI、给定运动 ALE 和其它物理入口会明确拒绝。装配方式不改变同分区 checkpoint 的结构。

`-fluid_element_report` 显示 `matrix_mode=block_coo|coo|values`、条目数、缓存字节数和一次性准备耗时。每步重复的 `matrix_setup_seconds` 只计一次。局部写入耗时不含后续 COO 集体更新，比较性能时请同时查看总装配与整体耗时。

显式全贡献模式下每 rank 的 `fluid_coo_plan` 报告贡献条目、持久数值缓冲字节数及一次性准备耗时；
`value_bytes` 不含 PETSc 内部图/通信缓存及准备阶段的临时索引数组。该路径需要额外内存，
是否更快取决于规模、分区和后端；[HPC-02 记录](docs/research/FLUID_COO_ASSEMBLY_2026-10-30.md)
给出实际验证、配对测量与限制，不承诺 GPU 或大规模扩展性。

`cases/fluid/{stokes,steady,transient,traction}.yaml` 可直接通过 `-case` 运行；
MPI 运行复用 P1 的 `-prepare` / `-partition`。速度/压力节点交错，
SNES + SuperLU_DIST 为当前小算例基线，PETSc `-snes_*`、`-ksp_*`、`-pc_*` 可覆盖默认值。

可先运行 `./build/release/eonsim -case cases/fluid/transient.yaml -inspect`。程序检查网格、材料、边界、压力定标、字段容差和重启状态，输出[原生执行计划](docs/schema/README.md#独立三维流体)，不迭代或写场文件。
`stokes` 和 `steady` 模式不接受非空的 `time_control.step_sizes` 或 `time_control.events`。

单位立方体的平面 Poiseuille 基准：x 方向流动、y 无滑移、z 对称。
默认两端给定抛物线速度并在原点固定压力；`outlet: traction` 改用出口解析牵引并取消压力点约束。
参考解 `u_x=pressure_drop*y*(1-y)/(2*viscosity)`。配置 `regions` 时，入口、出口和误差基准使用各区域共同的黏度。若各区黏度不同，请显式设置 `fluid.boundaries`。
仿射 Tet4 的 SUPG/PSPG 残量与解析切线采用解析矩积分。默认 tau 由上一步已接受速度与当前有效时间步长确定，
整个 Newton 求解中保持不变，稳态初值为零。BE 每步收敛后才提交速度历史。

VTU 包含 velocity、pressure 和约束替换前的 momentum_residual；后者为离散节点动量残量，
不是逐点 Cauchy 应力，只有受约束分量应解释为支座/壁面反力。
固定几何核接收独立网格速度输入；尚未把这一步报告为 ALE 或 FSI。

实际验证：Debug/Release 三模式 1/2 rank 节点结果差小于 2e-10；
局部解析 Jv 相对误差小于 5e-11；强制 SNES 不收敛正确失败退出。
4³→8³ 网格 Stokes 速度 L2 四点积分估计 0.01421→0.004598，散度 0.03225→0.01260，
压降 0.5022→0.7641（参考值 1）。粗网格压降仍偏低，不能作为高精度流动基准。
瞬态 tau 含 dt，因此其长时间离散平衡与稳态 tau 的平衡并不完全相同；
测试将 BE 第 10/20 步相比较，不把这种空间稳定化差异误报为时间推进失败。

## P3 独立线弹性

运行 `-case cases/solid/static.yaml` 或 `-case cases/solid/unload.yaml`。
单位块 x=0/y=0/z=0 各约束对应法向位移，其余切向分量自由；x=1 施加参考面均布牵引。
这是可解析的单轴拉伸验证，不是悬臂全夹持边界。
静力未知量为位移；撤载模式先求静载位移，再从零速度开始 BE，
`d=d_n+dt*v`，使用一致质量矩阵。无材料阻尼。
输出 displacement、velocity、acceleration、约束替换前 momentum_residual。

E=100、nu=0.3、牵引=1 时，静载 x 端位移 0.01、反力 -1、应变能 0.005，
位移最大误差约 3e-17。撤载 dt=0.01、20 步后端位移 -0.00589688，
总能量从 0.005 单调降至 0.00270248；这一衰减包含 BE 算法耗散。
Debug/Release 材料与 BE 链式 Jv、刚体平移、静载/撤载 1/2 rank 对照通过。

## P4 刚体与给定运动 ALE

`cases/motion/rigid.yaml` 输出单轴刚体 BE 时间历程；质量/阻尼/弹簧/外力可配置。
`uniform.yaml` 固定外边界、驱动中心网格节点，由向量 Laplace 扩展内部位移；
在移动网格上保持常量速度。`shear.yaml` 使上壁以恒速沿 x 运动、底壁静止，
侧边给兼容解析速度与位移，检查 `u_x=V*y`、`d_m,x=V*t*y`。
当前几何、网格速度与流体速度/压力写入 VTU；流体收敛后才接受时间历史。

实际 Debug/Release、1/2 rank：5 步非零网格运动的速度误差为零（到输出精度），
剪切网格位移最大误差小于 1e-15；内部网格大幅运动导致反转正确失败退出。
均匀流测试针对当前非守恒 advective ALE 的常量保持，不等同于高阶守恒几何定律证明。
刚体 ODE 与 ALE 在本阶段独立运行，尚不构成双向 FSI。

## P5 单体刚体 FSI

`cases/fsi/rigid.yaml`：单位截面流体活塞，x=0 给压力，x=1 为弹簧/阻尼/质量活塞，
y/z 壁面无穿透、切向自由。活塞速度和位置由流体力驱动，不是给定轨迹。
流体、刚体速度和网格内部位移使用同一 SNES；界面速度直接映射到刚体速度，
网格界面位移为 `q_n+dt*V`，压力规范来自入口牵引。
网格平滑残量不进入刚体动量；流体力使用施加约束前的界面动量残量。

首版用局部中心差分验证了完整耦合切线；B5 已改为解析几何导数与固定宽度前向链式传播，
包括几何、当前面积、网格速度及全部跨场块。`-fsi_fd_tangent` 保留原差分对照路径。
27 节点/48 四面体，dt=0.02，5 步后位移 0.00198413352、速度 0.03297023486、
流体力 0.67283868180。独立参考 `(m+rho*(1+q))*a+c*V+k*q=P` 与离散结果吻合。
Debug/Release 的 1/2 rank、局部/总系统导数、零压力无运动和动量平衡检查通过。

## P6 单体弹性 FSI

`cases/fsi/elastic.yaml` 在流体 x=1 处连接厚 0.25 的弹性块，固体背面固定、
y/z 侧面滚动约束。两域采用匹配的逻辑网格，固体物理参考 x=1+thickness*(1-X)，
因此界面共形；此旧入口保留作回归。B3 的 `fsi.domains` 可导入独立共形双网格，见下文。
独立固体单元直接复用于同一 FSI SNES。
界面流体速度与结构速度共享有效编号，网格界面位移按当前积分格式从结构运动学恢复，默认BE。
输出主 VTU 为流体当前网格，伴随 `_solid.vtu` 为固体当前网格，均包含位移/速度。

E=100、nu=.3、入口压力 1：dt=.02 的 10 步后界面平均位移 0.00223293，
最大瞬态位移约 0.00282，界面力平衡误差约 1e-12。
1D 动态模型只作近似参考（3D Tet4 存在其未描述的横向自由度），静态解析位移
`P*thickness/(lambda+2*mu)=0.001857142857` 则在 200 步后以 1e-8 误差阈值验证。
Debug/Release 的共享界面几何/速度、全局 Jacobian、1/2 rank、零压力与刚体回归通过。

## 三维多面体流体 VEM

[三维流体算例](cases/vem_flow3d/README.md)提供独立入口 `eonsim-vem-flow3d`，包括 MPI 分布式速度压力求解、给定 ALE 运动和单位立方体顶面 NURBS 张力膜的双向耦合。示例分别检查剪切流、匀速流保持及界面功率传递。

## 三维多面体固体 VEM

独立的 `eonsim-vem3d` 与下文固体 FEM 并列。支持凸多面体上的一阶虚拟元、超弹性和隐式 Newmark 动力学。单组接触可选刚性平面、两个可变形体或同一物体的两个分离面片，均可启用库仑摩擦。MPI 按单元分区，输出 PVTU、时间序列和 CSV。

```bash
cmake --build --preset release --target eonsim-vem3d
mpiexec -n 2 ./build/release/eonsim-vem3d cases/vem3d/sliding_impact.yaml results/slide.pvtu
```

[双体斜撞](cases/vem3d/sliding_impact.yaml)包含两个自由运动的 Neo-Hookean 块。打开 `results/slide.pvd`，按 `displacement` 显示变形。接触面选择和输出字段见[三维 VEM 手册](docs/development/VEM3D.md)，强弱扩展测试见[MPI 基准](docs/development/VEM3D_SCALING.md)。

## 独立固体求解与应力输出

[随动压力算例](cases/solid/follower_pressure.yaml)把单位立方体沿三个方向均匀压缩。用下列命令运行，检查输出的三个 `support_reaction` 分量。压强为 10 Pa 时，变形后每个受压面的面积约为 0.927231 m²，对应反力约为 9.27231 N。

```bash
./build/release/eonsim -case cases/solid/follower_pressure.yaml -solver_report
```

`solid` 下的三个选项可以独立使用，默认均关闭。

| 选项 | 用法 |
|---|---|
| `load_control: {}` | 先尝试满载，非线性迭代或试探构形失败后减小增量。也可设置 `initial_increment: 0.25` 主动分级加载。 |
| `matrix_free: true` | 使用精确切线向量积和 PETSc FGMRES，仍组装预条件矩阵。默认 PC 为 LU，可用 `-pc_type jacobi` 试算。用 `-solver_report` 检查 `matrix_free_actions`，用 `-nonlinear_matrix_free_pc_interval 2` 在一次求解中间隔更新预条件矩阵。 |
| `cell_fields: true` | 在末次接受状态的体网格写六个单元场，支持 ASCII、二进制 VTU 和并行 PVTU。与 `-vtu_format hdf5` 同用时报错。 |

`load_control` 的 `minimum_increment`、`initial_increment`、`maximum_increment` 默认分别为 0.0001、1、1，要求按此顺序非递减且都在 (0,1]。每次成功后按 `growth` 放大增量，失败后按 `reduction` 缩小，默认分别为 1.5 和 0.5。每个增量最多重试 `max_retries` 次，默认 8 次。最多接受 `max_increments` 个增量，默认 1000 个。最后一步截到满载。在普通日志中检查 `solid_load_step`、`load_factor` 和 `solid_load_retry`。未配置时保持一次满载求解。

初始静力求解用同一载荷因子缩放非零指定位移、参考牵引、压力与随动压力。原有 `type: pressure` 在参考面上积分。新增 `type: follower_pressure` 在当前 Tri3 或 Quad4 面上积分，`value` 单位 Pa，正值向内，只接受 `tag`、`type` 和 `value`。大变形请选有限应变材料。线弹性只适合小应变。撤载模式在满载平衡后移除面载荷、保持位移约束，从零速度开始推进。部分加载不计入时间步，不写检查点，重启直接读取物理状态。该选项适用于比例加载，无法追踪载荷极限点后的回折路径。

单元场采用参考体积加权，按原网格单元顺序输出。`cauchy_stress`（Pa）和 `strain` 是行优先 3×3 张量，剪切分量采用张量约定。线弹性用小应变，有限应变材料用 Green–Lagrange 应变。`von_mises`（Pa）先在各积分点计算再平均。`jacobian` 与 `min_jacobian` 为 det(F) 的积分平均值与积分点最小值，后者不能证明整个单元处处有效。`strain_energy_density` 为每单位参考体积的应变能（J/m³）。这些选项仅适用于独立三维固体。

## 静力弧长法

[StVK 压缩算例](cases/solid/arc_length.yaml)用位移和载荷因子共同追踪平衡路径。进入下降段后，载荷可以减小，位移仍可继续增大。运行以下命令可得到末态 `arc_length.vtu` 和逐步曲线 `arc_length_arc.csv`。

```bash
./build/release/eonsim -case cases/solid/arc_length.yaml -solver_report
```

在 `solid.mode: static` 下增加以下配置。可同时启用 `matrix_free` 和 `cell_fields`。省略整个 `arc_length` 时保留原有求解方式。

```yaml
solid:
  mode: static
  material: stvk
  young: 100
  poisson: 0
  traction: -40
  arc_length:
    radius: 0.05
    maximum_radius: 0.075
    growth: 1.2
    load_scale: 1
    steps: 10
```

弧长满足 `sum_nodes(|Δu|²)/N + (load_scale × Δλ)² = radius²`，N 为全局节点数。λ 从 0 起步，同时缩放参考牵引、参考压力、随动压力和非零指定位移。首步解单位载荷切线，其后沿上次接受的割线预测，再用增广 Newton 方程校正。λ 可以超过 1 或下降。终点由接受步数决定。需要恰好施加给定满载时，使用 `load_control`。两种控制方式互斥，弧长法也不能与 `solid.steps` 或 `unload` 并用。

| `solid.arc_length` 参数 | 默认值 | 意义 |
|---|---:|---|
| `radius` | 0.05 | 首个增量的弧长，单位与位移相同 |
| `minimum_radius`、`maximum_radius` | 0.00001、0.1 | 正的弧长上下限，初始值须在范围内 |
| `load_scale` | 1 | 单位载荷因子对应的正位移尺度，可按典型位移选取 |
| `growth`、`reduction` | 1.2、0.5 | 成功后放大，拒绝后缩小。前者至少为 1，后者在 (0,1) 内 |
| `steps`、`max_retries` | 20、8 | 接受点数和每个点的重试上限 |

校正前从单位切线起点的自由结构行计算参考力二范数，含指定位移的刚度贡献。乘上已接受与预测载荷因子绝对值中的较大者，作为本次校正的力尺度。零尺度退回 1。也可显式设置 `solver.fields.structure.residual_scale` 替代自动值。结构残量、切线和矩阵向量积用同一尺度归一化，线搜索和 `solid_arc_step` 中的 `residual` 使用归一化后的增广方程。输出的支座反力和 VTU 动量残量仍用 N。

结构残量和无量纲弧长残量分别验收。后者默认绝对容差为 `min(solver.absolute_tolerance, 1e-10)`，可用 `solver.fields.arc_length` 与 `solver.fields.structure` 指定各场尺度和容差。拒绝试探点时保留上一平衡和方向。达到重试上限或无法继续缩小时报错，不发布本次部分曲线。线性求解、配置和 I/O 故障直接报告。

`<输出文件主名>_arc.csv` 按接受顺序记录载荷因子、半径、总位移的节点均方根、相对半径误差、应变能、残量、迭代数与重试数。无标签单位块还包含 `tip_displacement` 和 `reaction_x`。示例在第 8 至第 9 步跨过极限点，随后继续压缩。该算例用于检验平衡路径，不能据此判断物理稳定性。当前没有自动分支切换、弧长中途重启或大规模性能验证。

## 三维固体材料

在 `solid`、每个 `solid.regions[]` 条目或 `fsi` 下指定 `material`。弹性 FSI 还需 `body: elastic`。省略材料名时使用 `linear`。配置区域后每个体标签都要有对应条目，各条目独立给出 `young`、`poisson`、`density` 和本构参数。独立固体和共形单体 FSI 的实体壁支持 Tet4、Hex8、Prism6、Pyramid5 和共形混合网格。

[双纤维拉伸算例](cases/solid/hgo.yaml)可用 `./build/release/eonsim -case cases/solid/hgo.yaml` 运行。以下为其材料部分。方向在参考构形下给定，数值仅用于演示。

```yaml
material: hgo
young: 1200
poisson: 0.25
material_parameters:
  volume: st91
  fiber: [0.8, 0.6, 0]
  sheet: [0.8, -0.6, 0]
  a4: 60
  b4: 3
  a6: 60
  b6: 3
  kappa: 0.15
```

| `material` | 模型 | `material_parameters` 必填字段 |
|---|---|---|
| `linear` | 小应变各向同性线弹性 | 不使用该映射 |
| `neo_hookean` | 原有对数型可压缩 Neo-Hookean | 不使用该映射 |
| `nhk_st91`、`nhk_m94`、`nhk_quad` | 等容 Neo-Hookean 与指定体积能 | 不使用该映射 |
| `stvk`、`modified_stvk` | Saint-Venant–Kirchhoff 及其修正型 | 不使用该映射 |
| `mooney_rivlin` | 两参数 Mooney–Rivlin | `c1, c2` |
| `hgo`、`hgo_ma` | 双纤维族 Holzapfel–Gasser–Ogden | `fiber, sheet, a4, b4, a6, b6, kappa` |
| `guccione` | 横观各向同性心肌 | `fiber, sheet, c, bf, bs, bfs` |
| `ho`、`ho_ma` | Holzapfel–Ogden 心肌 | `fiber, sheet, a, b, a4f, b4f, a4s, b4s, afs, bfs, k` |

- `young` 为正，`-1 < poisson < 0.5`。体积模量 K = E / [3(1−2ν)]，剪切模量 μ = E / [2(1+ν)]。MR、Guccione、HO 的 E、ν 只决定 K，HGO 的基质另用 μ。两种 StVK 有各自的体积响应。
- 表中后四行还可在 `material_parameters` 下指定 `volume`。令 J 为变形梯度行列式，默认 `st91` 使用 K(J²−1−2 ln J)/4，`m94` 使用 K(J−1−ln J)，`quad` 使用 K(J−1)²/2。
- SI 下 `young`、`c1, c2, c, a, a4, a6, a4f, a4s, afs` 用 Pa。其余材料系数无量纲。`c1,c2` 非负且不同时为零，纤维弥散参数 `kappa` 在 [0,1/3]，其余标量系数为正。
- `fiber` 和 `sheet` 都是单位向量，HGO 允许两族斜交，Guccione 和 HO 要求正交。`hgo`、`ho` 的方向项使用等容张量，`_ma` 变体使用完整张量。HO 使用平滑开关的精确导数，与 [svFSI 7bdb74c 的近似导数](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MATMODELS.f#L348-L518) 有数值差异。
- 当前支持三维被动响应，方向按区域恒定，FSI 全壁共用方向。严格不可压缩混合格式、空间变化的纤维场、主动收缩和壳材料未接入。更换模型、系数或方向后须重新初始化。C++ 的 `SolidConfig`、`SolidMaterial` 改用 `law` 枚举，既有 YAML 和原有材料的重启签名保留。

## P7 有限变形 Neo-Hookean

独立入口 `cases/solid/hyperelastic.yaml`，耦合入口 `cases/fsi/hyperelastic.yaml`。
选择 `material: neo_hookean`，使用可压缩能量
`W=mu/2*(tr(F^T*F)-3)-mu*ln(J)+lambda/2*ln(J)^2`；
局部 P、dP/dF 为解析公式，BE 切线包括位移对速度的 dt 系数。
Cauchy 应力按 `sigma=P*F^T/J` 映射，测试同时核对 Nanson 面积牵引关系。
材料切线为解析；FSI 流体几何块现采用 B5 的解析几何与前向链式切线。

独立牵引 20、E=100、nu=.3 时，轴向/横向伸长比 1.2329893744/0.9376077659，
反力 -20；静态与撤载、刚体旋转、能量导数、材料/BE 切线均验证。
同一弹性 FSI 将压力提高到 20，界面最大位移约 0.04728（厚度的 19%）。
0.2 秒位移：2³ 网格/dt=.02 为 0.03299019，4³ 网格为 0.03299158，
dt=.01 为 0.02840273；同载荷线弹性为 0.04579049。
网格差异小，但时间步影响仍明显，当前结果不能称为时间步收敛解。
Debug/Release、1/2 rank、全局 Jacobian 和界面力平衡检查通过。

## P8 分块求解与 checkpoint

四种入口分别为 `cases/fluid/transient.yaml`、`cases/solid/unload.yaml`、
`cases/fsi/rigid.yaml`、`cases/fsi/elastic.yaml`（有限变形用 `hyperelastic.yaml`）。
增加 `-block_pc` 使用 FGMRES 和乘法 field-split：速度/压力合为 flow，
内部网格为 mesh，刚体或结构为 rigid/structure。各分布式块用 ASM＋局部 ILU，
单自由度刚体块用 Jacobi。保留完整耦合 Jacobian，未改变物理方程和 SNES 容差。
不加该选项仍使用单个 SuperLU_DIST 直接解作为小算例基线。

```bash
./build/release/eonsim -case cases/fsi/hyperelastic.yaml -prepare results/part2 -parts 2
/usr/bin/mpiexec -n 2 ./build/release/eonsim -case cases/fsi/hyperelastic.yaml \
  -partition results/part2 -block_pc -solver_report \
  -checkpoint results/checkpoint2 -stop_after 3 -output results/partial.vtu
/usr/bin/mpiexec -n 2 ./build/release/eonsim -case cases/fsi/hyperelastic.yaml \
  -partition results/part2 -block_pc -restart results/checkpoint2 -output results/resumed.vtu
```

每步整体接受后写独立 `generation_*` 目录中的本 rank HDF5，全部文件 flush/close 成功后
写该代 manifest，最后以同目录 rename 替换根目录 `current` 指针。发布失败保留上一完整代；
不扫描或自动选用未发布目录。`-restart` 可以指定检查点根目录，也可以指定某个完整 generation。
当前格式为 v3，旧 v1/v2 文件明确拒绝。保留全部历史代及失败遗留目录，暂不自动清理；
同一根目录只允许一个写入作业，重启时需读取稳定指针或显式代目录。
这里保证进程/I/O 失败下的发布顺序，尚未实现文件系统断电持久性协议。
恢复要求相同 rank 数、网格/分区、物理参数和 dt；可以延长总步数或更换求解器选项。
流体保存 accepted 场；固体保存位移/速度/加速度与能量；FSI 还保存有效未知量、
原始物理场、固体位移、刚体位置/速度和网格历史；BDF2与generalized-alpha保存各自完整历史，
时间事件按当前时刻与局部步长判断，延长结束时间不会改变已有事件的二阶历史重置。独立固体从检查点恢复时验证事件历史和支座位移、速度，BDF2 同时验证有效的前一步支座数据。旧检查点若保留了与事件冲突的历史，请从更早的有效检查点重算。

格式/启动/事件及兼容规则见[时间离散](docs/development/TIME_INTEGRATION.md)。无额外不可逆材料内部变量。
缺失文件、参数/分区不匹配或非有限字段会失败退出；不支持跨 rank 重分区恢复。
`-stop_after N` 按累计 accepted 步数主动结束本次运行，恢复的物理时间必须早于请求的结束时间。

历史本地 PETSc 3.23.2 / SuperLU_DIST 9.1.0 的多个 LU 子块同时存在时，
销毁路径出现 communicator 重复释放，Valgrind 已复现；因此分块默认不使用多个 SuperLU_DIST 子因子。
单个整体直接解保持可用。修复外部依赖前，不建议手动把各分块同时改回该 LU 后端。
ASM 路径在 CPU 下的针对性 Valgrind 检查报告 0 个内存访问错误；此结果不代表全依赖库无内存泄漏。

P8 交付时 Debug/Release 的 13 项 CTest 全部通过，包含五类 transient/FSI 配置的 1/2 rank 重启对照，
以及有限变形 FSI 的直接解与分块解 1/2/4 rank 对照。
性能复现脚本为 `scripts/benchmark_fsi.py`；实际规模和数字见
[性能基线](docs/development/PERFORMANCE_BASELINE.md)，不把这些小网格运行解释为大规模扩展性证明。

FSI 默认使用按物理依赖生成的精确 AIJ 图，缓存固定单元映射，并在解析切线评价中同时得到残量。
参考网格线性项和压力面积导数直接计算；流体/ALE 的完整几何和稳定化导数保持在 Newton 切线内。
残量默认使用固定 COO 批量更新，可用 `-fsi_residual_coo false` 选择逐项插入对照。
显式 `-fsi_coo` 另选择 Jacobian 批量更新；同 rank 重复坐标预先合并，跨 rank 贡献仍由 PETSc 累加。
默认矩阵更新保持 `MatSetValues`，两种矩阵模式覆盖刚体、共享逻辑网格、独立双域和固定／可动平面 RCR。

支持 OpenMP 的构建可指定 `-fsi_threads N`，默认 1。线程只算局部单元并写私有或不相交缓冲；
最多暂存 64 个单元的切线，PETSc/MPI 由主线程执行。每 rank 的 BLAS 线程仍应保持 1，
并为 rank × 单元线程数提供足够 CPU；运行时不应把多线程 rank 绑定在一个核上。
CMake `EONSIM_ENABLE_OPENMP=OFF` 可关闭这一可选能力；未启用 OpenMP 时请求多个线程会明确报错。

固定布局的 `NonlinearSystem` 可复用 SNES/KSP/PC 会话与辅助存储；配置、完整 PETSc options 或约束行改变、
以及失败退出后，重建会话。每次求解仍重算数值 Jacobian 并更新预条件器；`-nonlinear_reuse false` 可用于 fresh-session 对照。
`-fsi_assembly_report` 输出图／计划／系统准备、COO 值和 scatter 缓冲、线程请求与批次容量；
`-solver_report` 输出矩阵 `nnz_allocated/nnz_unneeded/matrix_mallocs` 及 solver reuse/generation。
前后版本对照入口为 `scripts/benchmark_fsi_assembly.py --help`；
[装配和计时契约](docs/architecture/L2_DISCRETIZATION_AND_OPERATORS.md#fsi-固定图贡献计划与数值更新)
说明界面链系数、失败同步、重启和统计范围。
[PR #51 的前一阶段实测](docs/research/data/fsi-assembly-2026-11-25/README.md)保留其原实现、计时范围和内存代价；
不能将该历史结果作为本轮新增优化已经通过的证据。

[第二轮性能与验证闭环](docs/research/data/fsi-performance-2026-11-25/README.md)记录精确默认图、局部 COO 行分桶、残量批量更新和会话复用的实测结果；
默认装配中位数下降 9.47%–20.34%，最终 COO 初始化下降 20.17%–47.72%，并完整列出 wall 波动、内存代价和适用范围。

可选 API 文档：`cmake --preset debug -DMHPC_BUILD_DOCS=ON`，随后
`cmake --build build/debug --target docs`；入口为 `build/docs/html/index.html`。

结构常量由 [discretization.hpp](include/eonsim/discretization.hpp) 的拓扑/场布局模板推导；高斯积分点与权重由独立的 [quadrature.hpp](include/eonsim/quadrature.hpp) 静态模板维护。三维多物理场使用 Tet4，二维标量另有原生 Tri3/P1 与 Quad4/Q1；模板定义和积分规则选择见 [离散算子说明](docs/architecture/L2_DISCRETIZATION_AND_OPERATORS.md#编译期拓扑布局与积分规则)。

## 基础完善：几何与标签边界

推进顺序和阶段验收见 [基础完善路线 B0–B5](docs/development/ROADMAP.md)。
B0 统一了外表面与相邻 Tet4 的关系、三维面积/外法向和静态三角形积分规则，并接入流体、固体和 FSI。

B1 固定网格流体现在可使用任意正 physical tag 配置边界；不需要单位立方体坐标。运行：

```bash
./build/release/eonsim -case cases/fluid/rotated_channel.yaml
./build/release/eonsim -case cases/fluid/rotated_channel.yaml -prepare results/rotated2 -parts 2
/usr/bin/mpiexec -n 2 ./build/release/eonsim -case cases/fluid/rotated_channel.yaml -partition results/rotated2
```

该案例是旋转、平移后的 2×1.5×0.7 m 通道：线性剪切速度、出口牵引、常压力 2 Pa。
入口/出口外向流量应分别为 -0.105/+0.105 m³/s，所有边界净通量应接近零。
如需重新生成网格：`python3 cases/fluid/generate_rotated_channel.py`。

`fluid.boundaries` 是条件列表，每条包含 `tag`、`type`、`value`。支持：

- `type: velocity`：三分量速度，`value: [ux,uy,uz]`。
- `type: traction`：三分量牵引 `sigma*n`，`value: [tx,ty,tz]`。
- `type: pressure`：法向压力载荷，标量 `value: p`，按外法向施加 `-p*n`。

前两类可增加 `origin: [x0,y0,z0]` 和三行 `gradient`，表示 `value + gradient*(x-origin)`。
瞬态可在每条条件中配置 `ramp_time`，全局 `dt/steps` 用法不变。标签模式不接受旧通道专用的
`pressure_drop/outlet/ramp_time` 顶层参数；省略 `boundaries` 时继续运行原有通道基准。
标签模式允许多个互不共享节点的流体域。纯 Tet4 网格会拒绝仅通过点或边连接的腔体和共享面同侧重叠的相邻单元。用 `-inspect` 查看连通域总数 `fluid_domains` 和法向速度封闭的域数 `closed_fluid_domains`。
只有一个封闭域时，可用 `fluid.pressure_gauge: {node: 原始网格ID, value: 压力}` 指定该域内的点，也可选零均压。
多个封闭域请用 `fluid.pressure_normalization: mean`。所有域都开放时应省略这两项。
对 `stokes` 和 `steady`，每个域的速度约束还需消除三种平移和三种刚体转动。若报 `Underconstrained steady fluid velocity`，请按 `domain_min_node` 找到对应腔体，核实壁面和分量条件。`rigid_mode_rank=5/6` 表示仍有一个自由刚体模态。
程序对每个封闭域按 `ramp_time` 分组检查净通量。出现 `Incompatible prescribed net boundary flux` 时，`domain_min_node` 是出错域的最小原始节点 ID。可结合启动时间、净通量和各分量通量绝对值之和检查边界数据。

每个标签输出 `area`、`outward_flow` 和 `mean_pressure`，另输出整体 `net_outward_flow` 与 `divergence_l2`。
当不同腔体复用同一标签时，加 `-fluid_domain_report` 可分别查看各域的边界量、体积 `volume`、封闭状态 `closed`、净流量和散度 L2 范数。
域标识 `fluid_domain_min_node` 取该域最小原始节点 ID。流量以向外为正，压力按面积平均。原全局汇总保留。
瞬态可同时加 `-fluid_boundary_history`，逐个接受步输出带 `fluid_domain_step` 和 `time` 的记录。重启后只报告新增步，最后仍打印不带步号的最终摘要。
这两个开关适用于显式标签边界。检查模式不生成流场报告。

通用边界模式没有预设解析解，因此不打印旧通道的速度误差。`tagged_fluid_verification` 验证旋转通道
的三种边界配置、仿射牵引、1/2 rank、瞬态 ramp、同分区重启和错误输入。

## B2 区域材料与分量约束

`fluid.regions` 按体标签指定 `density/viscosity`，`solid.regions` 指定 `young/poisson/density/material`；
设置后必须覆盖所有实际体标签，遗漏、多余、重复和非法材料参数会报错。省略时沿用全域材料。例如：

```yaml
solid:
  mode: static
  regions:
    - {tag: 10, young: 100, poisson: 0, density: 1, material: linear}
    - {tag: 20, young: 200, poisson: 0, density: 1, material: linear}
```

速度/位移边界可加 `components: [0, 2]`，仅约束全局笛卡尔 x/z 分量；默认约束全部分量。
固体用 `type: displacement` 和三分量 `value`，牵引用 `type: traction`。每个标签仍只有一条条件；
共享节点按分量合并，冲突报错。未约束的分量为自然条件；不提供任意方向的多点约束。
独立固体的初始静力求解按节点连通体检查六个刚体模态。约束不足会报告代表节点及约束秩，多个不连通的固体需要各自支撑。该检查不能排除机构运动或材料失稳。采用显式 `solid.boundaries` 时，删除内置算例的标量 `solid.traction`，把实际面力写到对应标签。以前误用的 `type: velocity` 应改为 `type: displacement`，数值单位为 m。

固体当前支持静载与撤载，边界不接受时间 ramp。显式标签模式为每个标签输出
`solid_boundary_tag`、`reference_area`、`mean_displacement_x/y/z` 和 `mean_velocity_x/y/z`。
均值按参考面积积分，单位依次为 m²、m、m/s；每个面的贡献只由相邻单元 owner 积分。
位移边界仅对其指定分量输出 `reaction_x/y/z`，从节点 owner 的约束前残量求和，表示支座对固体的力 (N)。
相交标签可能重复包含同一约束自由度的反力，不能直接把各标签反力相加；
`support_reaction_x/y/z` 使用已合并的约束，每个自由度只计一次。
旧 `tip_displacement/reaction_x` 摘要仅在省略标签边界的单位块基准中输出。

`fluid.pressure_normalization: mean` 在每个封闭域分别临时点定标，再减去各自的体积平均压力，同时修正约束反力。开放域保留原压力基准。
该选项与 `pressure_gauge` 互斥。旧版多域流场需要重新生成检查点。
双材料精确杆、平移/旋转标签观测、重叠约束反力、混合分量流体及压力归一化见 `tests/verify_regions.py`。

两层 Couette 案例使黏度跳跃直接参与速度梯度和界面牵引：下/上层黏度为 1/4 Pa·s，
顶部速度 1 m/s，压力 2 Pa，解析剪应力 1.6 Pa，出口流量 0.65 m³/s。
`verify_regions.py` 另交换两层黏度，流量变为 0.35 m³/s；两组均检查 1/2 rank 的场、剪应力与壁面反力。
这是共形 P1 分段线性精确例，不是一般流动的网格收敛研究。

```bash
python3 cases/fluid/generate_layered_channel.py
./build/release/eonsim -case cases/fluid/layered_channel.yaml
```

## B3 独立共形流固网格

```bash
./build/release/eonsim -case cases/fsi/domains/case.yaml -prepare results/domains2 -parts 2
/usr/bin/mpiexec -n 2 ./build/release/eonsim -case cases/fsi/domains/case.yaml \
  -partition results/domains2 -schur_pc -output results/domains.vtu
```

该算例实际读取 48 个流体单元和 51 个固体单元，两域节点编号、顺序和内部划分不同，共享 9 个界面节点。
`fsi.domains` 指定 `solid_mesh`、两域体标签、界面标签、`match_tolerance`、压力入口标签及三组齐次分量约束。
界面节点和三角面必须一一匹配，两侧外法向相反；外边界标签须跨域互不重复。
当前每个 FSI 域仍使用一套材料参数；B2 的多材料列表用于独立流体/固体。

预处理合并界面节点后统一 METIS 分区；求解阶段各 rank 只读自己的 HDF5。
两域输出分别为主文件和 `_solid` 文件，共用本地点表；未被该域单元引用的点没有该域物理场含义。
分区格式升级为 v2，旧分区必须重新 `-prepare`。非匹配界面、重网格和在线重分区尚未实现。

## B4 时间步失败恢复

在 YAML 根节点添加：

```yaml
time_control: {max_retries: 6, minimum_dt: 0.0005, reduction: 0.5}
```

`dt*steps` 定义终止物理时间。Newton trial 越出几何/材料定义域时使用 PETSc domain-error 协议，
默认回溯线搜索先尝试较小 Newton 步；最终非线性不收敛才从上一 accepted 状态缩 dt 重算。
输入、线性求解/PC、通信和 I/O 错误不重试；线性失败报告 SNES/KSP/PC reason。
成功后保持缩小的步长，不自动增长；默认 `max_retries: 0`。
这是失败恢复策略，尚无局部截断误差估计。缩步后 accepted 步数可能多于配置 `steps`。

checkpoint v3 按 generation 保存实际 `time/next_dt`；同 rank、同分区恢复可继续缩步后的时间轨迹。
旧 v1/v2 checkpoint 明确拒绝。当前字段验收下，测试使用真实 Neo-Hookean FSI Newton 失败触发 dt=0.04→0.00125，
验证与从头使用小步长的计算及 1/2 rank 重启结果一致。

## B5 导数、Schur 与精度记录

`-schur_pc` 启用速度—压力 Schur/GAMG，可用于独立流体与单体 FSI；与 `-block_pc` 互斥。
FSI 外层仍按 flow/mesh/structure（或 rigid）分块，flow 内部再分速度/压力。
近似 Schur 为 `D−C diag(A)⁻¹B`；速度、压力、网格和弹性块采用 GAMG，刚体块用 Jacobi。
默认粗层为 GMRES/Jacobi，避免多个 SuperLU_DIST 子因子；完整耦合算子和非线性容差保持一致。
子块 PETSc 选项可通过 `-fieldsplit_velocity_*`、`-fieldsplit_pressure_*` 覆盖；FSI 流体子块再加 `fieldsplit_flow_` 前缀。

默认 FSI 切线使用解析体积/形函数梯度导数与固定宽度前向链式传播；积分仍由静态模板维护。
`-fsi_fd_tangent` 只用于差分参考。单元导数、1/2/4 rank 的完整场及整体直接解对照均有自动检查。

[实际精度与性能记录](docs/development/B5_ACCURACY_AND_PERFORMANCE.md) 包含 4³/8³/12³ 通道压力和速度收敛、
5 组 FSI 时间步、703/2299 有效未知量的直接解/Schur/差分切线耗时及内存。
当前测试覆盖低 Re 小规模问题；尚未证明网格无关迭代、高 Re 或大规模生产性能。

## 圆形流量入口与实体壁圆管

`python cases/fsi/generate_tube.py --output build/tube` 生成独立、共形的流体
圆管与固体环壁。`fsi.inlet.flow_rate.profile: circle` 指定圆形抛物线速度
形状，以离散面积积分归一化实际流量。仍限定固定、轴对齐入口。
此合成算例用于小规模 MPI 实现验证；不代表生理精度或生产级规模已验收。
[配置与运行](docs/development/FSI_CIRCULAR_TUBE.md) ·
[生产化阶段](docs/development/FSI_PRODUCTION_ROADMAP.md) ·
[验证证据](docs/research/data/fsi-tube-2026-11-06/README.md)。

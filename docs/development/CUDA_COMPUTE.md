# EONSim 的 CUDA 计算路径

从仓库根目录运行。默认构建和默认命令都走 CPU。需要 NVIDIA GPU 时先构建 `release-cuda`，再选择求解、FSI 体积分或两者。

| 目标 | 运行参数 | GPU 上执行的工作 |
|---|---|---|
| 已装配的标量方程、结构、流体或单体 FSI | `-eon_gpu` | FP64 CG 或 FGMRES、AIJ 矩阵向量乘法、Krylov 向量运算 |
| Q2/Q3 标量 Hex 部分装配 | `-eon_gpu`，算例保留 `assembly: partial_assembly` | 体积分的张量收缩、Robin 面项、按行求和与 Krylov 迭代 |
| 单体 FSI 保留原求解器 | `-fsi_gpu_assembly` | 四类一阶体单元的流体残差和对每节点 7 个流体、压力、网格自由度的导数 |
| 单体 FSI 同时使用两条路径 | `-fsi_gpu_assembly -eon_gpu` | 上述 FSI 体积分及已装配方程的 FGMRES |
| 单体流体或 FSI 的 [Schur 预条件](CUDA_SCHUR.md) | `-eon_gpu -schur_pc -eon_gpu_schur` | FULL 速度与压力修正、SELFP 的 GAMG V 循环、FSI 的 ALE 和刚体或弹性结构修正 |
| [SELL-C-σ 稀疏存储](CUDA_SELL.md) | `-eon_gpu -eon_gpu_sell` | 已装配主矩阵和设备 Schur 内各稀疏矩阵的切片乘法、选行残差 |

## 构建

使用项目现有的 [Release 环境](BUILD_AND_VALIDATION.md)。本次实测使用 Linux/WSL2、PETSc 3.23.7 实双精度、32 位索引、Open MPI 5.0.8、OpenBLAS、CUDA Toolkit 12.9.86、NVCC 和 NVIDIA 驱动 576.02。PETSc 本身可以是 CPU 构建。GPU KSP 依赖 PETSc 3.23 起的私有扩展头，需要与该安装的库匹配。CMake 要求 CUDA Toolkit 至少 11.4，其他版本组合尚未实测。

先激活同一套 PETSc、MPI 和编译器环境，使 `nvcc`、`cmake`、`ninja`、`mpiexec` 和 `python3` 可用。下例假定 `PETSC_DIR` 指向锁定环境的安装前缀，`89` 对应本次使用的 RTX 4060 Ti。其他 GPU 按本机编译目标调整架构号。

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cmake --preset release-cuda \
  -DCMAKE_PREFIX_PATH="$PETSC_DIR" -DEONSIM_PETSC_ROOT="$PETSC_DIR" \
  -DEONSIM_BLAS_LAPACK_PROVIDER=OPENBLAS \
  -DCMAKE_CUDA_ARCHITECTURES=89 -DCMAKE_CUDA_HOST_COMPILER=/usr/bin/g++
cmake --build --preset release-cuda --parallel 8
ctest --preset release-cuda -V
```

本机工程的 C/C++ 编译器是锁定前缀下的 `bin/cc`、`bin/c++`，GCC 15.3。NVCC 单独使用系统 GCC 13.3。若有多套环境，在首次配置时同时传入 `-DCMAKE_C_COMPILER=...`、`-DCMAKE_CXX_COMPILER=...`、`-DCMAKE_CUDA_COMPILER=...` 和 `-DMPIEXEC_EXECUTABLE=...`。常规 `release` 预设不需要 CUDA。手工配置时开关为 `-DEONSIM_ENABLE_CUDA=ON`，需要测试时另设 `-DBUILD_TESTING=ON`。

## 试跑与复核

```bash
exe=build/release-cuda/eonsim
out=build/release-cuda/examples
mkdir -p "$out"

"$exe" -case cases/poisson/case.yaml -output "$out/poisson.vtu" \
  -eon_gpu -eon_gpu_report -log_format kv -ksp_monitor_true_residual

"$exe" -case cases/scalar3d/high_order_q3.yaml -output "$out/q3.vtu" \
  -eon_gpu -hex_ksp_type cg -hex_pc_type jacobi -eon_gpu_report -log_format kv

"$exe" -case cases/fsi/elastic.yaml -output "$out/elastic.vtu" \
  -fsi_gpu_assembly -fsi_coo -eon_gpu -eon_gpu_report \
  -stop_after 3 -linear_report -log_format kv
```

只测装配时删去 FSI 命令中的 `-eon_gpu`。只测求解时删去 `-fsi_gpu_assembly`。`-fsi_coo` 为可选的主机插入方式。小型算例主要用于核对设备和结果，初始化成本可能超过整次 CPU 求解。

分区生成是主机操作。下例使用两进程，在只有一张可见卡时共享该卡。

```bash
"$exe" -case cases/poisson/case.yaml -prepare "$out/p2" -parts 2
mpiexec -n 2 "$exe" -case cases/poisson/case.yaml -partition "$out/p2" \
  -output "$out/poisson2.vtu" -eon_gpu -eon_gpu_report -log_format kv
```

- 默认按共享内存通信域内的 `local_rank % 可见卡数` 分配。`-eon_gpu_device 0` 指定进程可见列表中的第一张卡。调度器为每个进程限制 `CUDA_VISIBLE_DEVICES` 时编号仍从零开始。
- `-eon_gpu_report` 输出设备、实际算法和字节计数。核对 `gpu_device`、`gpu_solve` 或 `gpu_fsi_volume`，再检查最终的 `status=success`、原方程残差和时间步验收结果。某个内层 KSP 返回正原因码并不能单独证明物理解有效。
- 没有 CUDA 支持、设备不可见、序号越界或显式指定不兼容的求解方式时会报错。`-inspect`、`-dry_run` 和 `-prepare` 不接受执行开关。只加报告或设备选择参数也会报错。

## 计算边界与判据

已装配算子要求主机 PETSc `SeqAIJ` 或 `MPIAIJ`，行列和向量有相同的本地所有权范围。本地索引、非零元数量和 MPI 计数受 32 位上限约束。每个 KSP 维护自己的流、设备数组和库句柄。图、远列映射或矩阵对象变化时集体重建，值状态变化时更新系数。默认 CSR 的自有列由 cuSPARSE 计算，远列由设备核按行累加。选择 `-eon_gpu_sell` 后两个列块分别切片，乘法及选行残差均由本项目的 CUDA 核处理。MPI 通过主机交换所需边界向量，无需 CUDA-aware MPI。

CG 使用左预条件，要求正定方程和正定预条件器。FGMRES 采用右预条件、两遍经典 Gram-Schmidt 正交化和主机小规模 QR，重启长度范围为 1 到 512。两者均使用未预条件的残差范数，只支持正向求解。PETSc 原生算法的特定正交化和归约调优选项不控制 CUDA 内核。若显存紧张，FGMRES 的两组基向量约占 `8 × 本地行数 × (2 × restart + 1)` 字节，可先降低 `-ksp_gmres_restart`。Hex 和 Stokes 使用各自的 `-hex_`、`-stokes_` 前缀。

- `pc_path=none` 和 `pc_path=jacobi` 在设备上应用预条件。Jacobi 先用 PETSc 对全一向量施加实际 PC，取得本次求解的乘子。显式 `-eon_gpu_schur` 对受支持的 FieldSplit 使用 `pc_path=schur`。其余复杂 PC 和需要左侧零空间投影的 CG 走 `pc_path=host`，每次调用都要取回向量、执行 PETSc PC 并传回结果。默认高阶 Hex 保留主机 Q1 粗解与高阶 Jacobi，显式选择 Jacobi 则跳过 Q1 和插值矩阵。
- 显式开启 GPU 的单体非线性求解默认切换到 FGMRES(100) 和 Jacobi，线性默认相对容差 `1e-9`、绝对容差 `1e-13`、上限 500 次。可用现有 PC 配方，例如 `-block_pc`，或 `-schur_pc -schur_local_ilu -schur_fsi_sweep`。大型鞍点问题的预条件选择需单独验证。CPU 默认策略不变。
- 非线性 GPU 求解保留真实残差检查、字段与约束验收、拒步和重试逻辑。`-eon_outer`、MatNest、显式 deflation、禁用真实残差检查、对角缩放、仅直接解、非线性矩阵自由模式、SNES 差分替换和指定的后验修正策略不与此求解器组合。分离式流体、无方程的刚体运动也不走此路径。
- FSI 体积分使用两个不超过 2,048 个单元的流式批次，支持普通流体、regular Tet 和残差型 VMS。CPU 检查几何，处理固体、网格方程、面力、回流、接口与全局插入。要求解析装配和 `-fsi_threads 1`，不能配合 `-fsi_fd_tangent` 或 `-fsi_matrix_free`。[FSI 映射单元](FSI_VOLUME_ELEMENTS.md)每单元由两个 warp 处理，各批仅传节点数据和系数。参考积分表在设备端复用，局部切线按实际的 4n 行和 7n 列回传。日志中的 `mapped_cells` 为该批非 Tet4 的流体单元数，传输字节不含一次性积分表。部分装配的 Hex 是另一个独立的标量算子。

标量线性解最终在主机原算子上检查 $\lVert b-Ax\rVert_2 \leq \max(a_{\rm tol}, r_{\rm tol}\lVert b\rVert_2)$。监视器和非线性真实残差检查可请求当前迭代解。单体非线性方程还需通过各自的物理验收，失败时不放宽原有门槛。

## 读日志

| 字段 | 含义 |
|---|---|
| `operator`、`matvec`、`spmv` | `aij` 或 `hex_partial`。`matvec` 统计算子应用，`spmv` 只统计 AIJ。重启和非零初值可能产生额外算子应用 |
| `pc`、`pc_path`、`pc_calls` | 实际 PETSc 类型、执行位置和迭代中的应用次数 |
| `graph_upload`、`values_upload` | 本次是否重建图、是否传入系数。Hex 首次传入连通表和积分数据 |
| `buffer_bytes` | 本 rank 显式分配的设备缓冲容量，不含 CUDA 上下文、库内部工作区和页锁定主机内存 |
| `h2d_bytes`、`d2h_bytes` | 显式上传和下载量，包含相应的 halo 与主机 PC 往返。库内部标量返回不单独计入 |
| `halo_bytes`、`host_pc_bytes` | 交换向量与主机 PC 专项字节数，和方向统计存在重叠，不应再相加 |
| `prepare_s`、`host_pc_s`、`total_s` | KSP 回调内的准备、主机 PC 往返和总时间。后者包含前两项，程序整体耗时需看外部计时 |
| `gpu_fsi_volume` | `tangent`、流体单元数、非空批次数、方向字节数。`batch_s` 包括主机整理、等待、局部补项与插入，不等于纯 GPU 核时间 |
| `gpu_schur` | 分场大小、向量块类型、GAMG 层数、结构重叠、应用次数、设备缓冲、应用期传输及计时。`-eon_gpu_schur_check` 单独增加一次 CPU 与 GPU 对照，计时试验关闭 |

## 可复现实验

在两个不同的新目录中运行。`--cpu` 可指定同源码、同编译设置的 CPU 可执行文件。若省略该参数，脚本使用 GPU 构建并关闭运行时开关来做 CPU 对照。

```bash
mkdir -p build/cuda-bench
python3 cases/poisson/generate_mesh.py --warp --subdivisions 72 \
  --output build/cuda-bench/n72.msh
python3 benchmarks/solvers/benchmark_gpu.py --gpu build/release-cuda/eonsim \
  --mesh build/cuda-bench/n72.msh --work build/cuda-bench/aij --pairs 3
python3 benchmarks/solvers/benchmark_gpu.py --gpu build/release-cuda/eonsim \
  --hex-subdivisions 16 --work build/cuda-bench/q3 --pairs 3
```

脚本每组交替先跑 CPU 或 GPU。每次独立启动，检查收敛、原方程残差和每个节点的标量解。保留每次日志及 `summary.json`，临时 VTU 在比较后释放。`solve_s` 取程序输出的求解阶段时间，`wall_s` 从启动进程前计至进程退出，含读网格、装配、输出和设备初始化。Linux 峰值 RSS 由 `wait4` 按子进程采集。

### 单机测量

2026-12-26，基于 `00a6d8718490079c248eca85e2240fc59910ba73` 的本地工作树。WSL2 Ubuntu 24.04，i9-12900K，WSL 可用内存约 31 GiB，RTX 4060 Ti 8 GiB，Release，单进程，CPU/OpenBLAS 单线程。使用独立 CPU 构建和 CUDA 构建，均为 CG + Jacobi。

| 算例 | CPU / GPU 求解中位秒 | CPU / GPU 进程中位秒 | 整次耗时比 CPU/GPU | 迭代次数 | 节点最大绝对差 |
|---|---:|---:|---:|---:|---:|
| 2,239,488 个 Tet4，389,017 个未知量，5,708,233 个非零元 | 4.199 / 0.678 | 14.978 / 11.557 | 1.30 | 各 295 | 3.55e-14 |
| 4,096 个曲网格 Hex8，Q3 共 117,649 个未知量 | 2.129 / 0.298 | 3.739 / 1.962 | 1.91 | 各 344 | 1.56e-13 |

| 算例 | CPU 进程时间三次实测（秒） | GPU 进程时间三次实测（秒） | CPU / GPU 最大主机 RSS（MiB） | 显式设备缓冲（MiB） |
|---|---|---|---:|---:|
| Tet4 | 14.776、14.978、30.295 | 11.557、10.739、20.913 | 1,121.3 / 1,384.3 | 87.7 |
| Q3 | 3.544、3.739、4.067 | 1.962、1.926、1.987 | 184.4 / 467.6 | 22.8 |

Tet4 使用相对/绝对容差 `1e-11 / 1e-12`，两端原方程残差均约 `1.152e-8`，限值 `1.222e-8`。Q3 使用 `2e-12 / 1e-12`，保持已有 KSP 内层容差为外层的十分之一。两端真实残差均约 `9.757e-11`，未装配高阶矩阵，也未分配 Q1 粗矩阵或插值矩阵。Q3 的内层计时中位数含设备操作前后的主机工作。

WSL 和共享桌面负载会影响实测。125 节点 Poisson 的一次启动对照中，CPU 用 0.098 秒，GPU 用 0.402 秒。以上结果只说明本机、这些网格和同一迭代配置的表现，不外推到多线程 CPU、多卡、多节点或 FSI 生产算例。

### 流固耦合的四路对照

[FSI 基准脚本](../../benchmarks/solvers/benchmark_gpu_fsi.py)生成独立流体和固体网格，采用共形界面、Neo-Hookean 固体、弹性 ALE、残差型 VMS 和 generalized-alpha。固定两个物理步，每步 `0.002`，使用相同 Schur/局部 ILU 配置。默认在主机 FGMRES 中设置 `-ksp_gmres_cgs_refinement_type refine_always`，使 CPU 和 CUDA 都做两遍经典 Gram-Schmidt。每轮轮换先后顺序，下列命令用四轮覆盖每种运行位置。

```bash
python3 benchmarks/solvers/benchmark_gpu_fsi.py --gpu build/release-cuda/eonsim \
  --sectors 48 --radial 8 --axial 40 --rounds 4 --work build/cuda-bench/fsi
```

可传入 `--cpu` 指定独立 CPU 构建。小规模功能试跑可用 `--sectors 12 --radial 4 --axial 9 --rounds 1`，另换工作目录。脚本核对流体与固体的每步输出、原方程检查、几何和力平衡，再把各步迭代数、传输字节及进程时间写入 `summary.json`。`--native-orthogonalization` 用于诊断 CPU 默认算法与 GPU 算法的差异。

测试网格含 86,400 个流体单元和 11,520 个固体单元，共 106,886 个未知量、7,865,959 个矩阵非零元。非线性相对/绝对容差为 `1e-11 / 1e-13`，上限 30。线性 FGMRES(100) 相对/绝对容差为 `1e-9 / 1e-13`，上限 500。四种配置均保留相同的字段分裂 Schur 预条件器。

四轮中每次都完成 2+2 次牛顿迭代和 201+188 次线性迭代，每步各有 2 次真实残差检查。所有 GPU 配置的场和坐标最大绝对差不超过 `1.67e-15`，最大阶段力不平衡绝对值不超过 `7.11e-15`。

| 配置 | 非线性求解中位秒 | 整次进程中位秒 | 进程时间范围（秒） | 峰值主机 RSS（MiB） | 相对 CPU 整次耗时比（CPU/本配置） |
|---|---:|---:|---:|---:|---:|
| CPU | 38.178 | 41.569 | 34.54–71.84 | 1,286.7 | 1.00 |
| `-fsi_gpu_assembly` | 45.208 | 48.877 | 38.17–59.85 | 1,583.4 | 0.85 |
| `-eon_gpu` | 25.193 | 28.805 | 18.67–31.70 | 1,482.2 | 1.44 |
| 两项同时开启 | 21.241 | 25.396 | 18.66–37.26 | 1,509.5 | 1.64 |

同时开启时，两步共 389 次主机 PC 应用，往返 `665,258,464` 字节，PC 阶段中位时间 13.42 秒。体积分路径显式传输 `1,892,507,492` 字节，设备缓冲约 16.7 MiB，求解器另用约 257.8 MiB。以上传输量按两步累加，缓冲容量按单次占用记录。仅开装配在该网格上耗时更长。小网格建议先用默认 CPU，较大网格先保留原有 PC 测 `-eon_gpu`，再单独判断同时开启体积分有没有收益。

初测若保留 PETSc 默认的单遍正交化，两个时间步的累计线性迭代分别为 489（CPU）、468（仅 GPU 装配）和 389（两项同时开启）。这组数据可用于排查迭代行为，无法单独说明硬件速度。较小的 7,882 自由度管道上，三种配置均为 119 次，整次进程时间的三轮中位数分别为 1.020、2.129 和 1.482 秒。

逐次测量见 [标量原始读数](../research/data/cuda-2026-12-26/scalar.csv)和 [FSI 原始读数](../research/data/cuda-2026-12-26/fsi.csv)。`cpu_cgs_passes` 指对应组的主机正交化遍数，`mesh` 按周向、径向、轴向排列，`order` 是该轮的执行顺序。`nonlinear_s` 是两个物理步内非线性求解的累计时间。CPU 基线没有与自身的对照误差，表中留空。不同遍数或不同网格的轮次分开统计。

### 验证范围

- `ctest --preset release-cuda -V` 验证 1/2 进程 GPU 求解、空分区、非零初值、零右端、失败原因、KSP 重置、图和系数刷新、真实残差监视器以及拒绝不兼容选项。`mpiexec -n 4 build/release-cuda/verify_gpu_krylov -eon_gpu` 另测四进程共用一张卡。
- Q2/Q3 混合 Dirichlet、Neumann 和 Robin 边界与独立五点 Gauss 张量积分和稠密消元的最大节点差为 `6.41e-13`。Q3 另有曲网格三次场和纯 Neumann 体积零均值检查。
- 137 个混合参数 Tet4 上按 `|a-b|/(1+|b|)` 计算的残差、完整局部切线及中心差分方向导数最大差分别为 `3.08e-16`、`1.81e-15` 和 `2.91e-9`。对反转单元、非有限值和批次重用也有检查。
- 弹性单体 FSI 前三步的 1/2/4 进程对照中，流体、固体和坐标的最大绝对差为 `2.47e-12`。另测单进程关闭 COO。双进程保持同一分区，第一步在 CPU 写检查点后用 GPU 续算到第三步，与连续 CPU 结果的最大差为 `2.48e-12`，反向续算为 `2.75e-14`。
- 在单进程多批次 VMS 两步测试中，只启用 GPU 装配相对 CPU 的最大差为 `2.23e-15`，加上 GPU 求解和主机 Schur 后为 `1.25e-13`。独立固体、瞬态流体与二维 Stokes 验证的是求解路径。
- 无 CUDA 的构建也有同名测试，此时仅检查显式请求的拒绝行为。复核 GPU 数值必须使用实卡和 CUDA 预设。

实现入口见 [GPU Krylov](../../src/algebra/linear/gpu_krylov.cpp)、[AIJ](../../src/algebra/linear/gpu_aij.hpp)、[Hex](../../src/physics/scalar_hex_gpu.cu)、[FSI 体积分](../../src/physics/fsi/gpu_volume.cu)和[实卡测试](../../tests/verify_gpu_solver.py)。

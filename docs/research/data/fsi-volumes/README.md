# 共形单体 FSI 圆管实验记录

2026-12-28，单机 8 个 MPI 进程。[操作命令](../../../development/FSI_VOLUME_ELEMENTS.md) · [方法、范围及解读](../../../../website/drafts/conforming-fsi-volume-benchmark.md) · [计时程序](../../../../benchmarks/solvers/benchmark_fsi_volumes.py) · [终点场核验](../../../../benchmarks/solvers/compare_fsi_volume_fields.py)

## 数据清单

| 文件 | 内容 |
|---|---|
| [main.csv](main.csv) · [main.json](main.json) | 8 组 × 4 次。原版和新版 Tet4、三组约 20 万体单元以及三组同基础网格对照 |
| [pairs.csv](pairs.csv) · [pairs.json](pairs.json) | 单独交替运行 8 对新旧 Tet4，用 `tet4_pairs` 获取成对比值 |
| [gauss4.csv](gauss4.csv) · [gauss4.json](gauss4.json) | 3 次 Tet4 对照和 3 次纯 Hex8 映射流体 64 点积分 |
| [fields-tet-1](fields-tet-1.json) · [2](fields-tet-2.json) · [3](fields-tet-3.json) · [4](fields-tet-4.json) | 同一分区的原版和新版 Tet4，四轮逐域逐场的终点差异 |
| [fields-hex.json](fields-hex.json) | 纯 Hex8 同一网格和分区，64 点为参考，默认 8 点为比较项。取各自第一轮 |
| [aligned.json](aligned.json) | 第一轮四种离散在相同 O 形网格节点上的场差。以 Tet4 为参照 |
| [wall.json](wall.json) | 固定流体网格，分别使用 2、4、8 层 Tet4 与 Prism6 壁。复用主组两份输出，另算五个组合 |
| [audit.json](audit.json) | 源码及可执行文件摘要、配对区间、计时轮及预热轮检查数、守恒与几何量 |
| [verification.json](verification.json) | 分阶段 Release 选测清单、局部误差、端到端场差、CUDA 与热缓存微测量 |

`*.csv` 是驱动输出的 `summary.csv`，三份计时试验 JSON 对应各组 `results.json`。JSON 中 `metadata` 包含运行参数、选项文件摘要、版本与启动方式，`case` 是实际算例，`meshes` 含拓扑、分区哈希及准备时间。`order` 为实测顺序，`warmup` 不参与统计。`runs` 含逐步时间、接受指标、迭代数和原始日志及主历史的 SHA-256。`summary` 内的 `*_vs_tet` 均以**同一组**的当前 Tet4 中位数作分母。`tet4_pairs` 以每对的原版作分母。文件名中的 `gauss4` 指六面体每个方向 4 点，形函数仍是一阶。

## 固定输入与体单元计数

下表中的划分参数依次为 `side / radial / layers / wall / axial`。流体和壁分别按 `Tet4 / Prism6 / Pyramid5 / Hex8` 顺序列数。节点数在两域界面去重。`legacy` 直接使用 `tet` 的网格和分区。

| 网格 | 划分 | 流体分型 | 壁分型 | 体单元 | 节点 |
|---|---|---|---|---:|---:|
| tet | 8 / 9 / 2 / 2 / 80 | 168960 / 0 / 0 / 0 | 30720 / 0 / 0 / 0 | 199680 | 35073 |
| tet-prism | 9 / 10 / 3 / 2 / 85 | 169830 / 18360 / 0 / 0 | 0 / 12240 / 0 / 0 | 200430 | 45752 |
| hex | 16 / 17 / 4 / 4 / 125 | 0 / 0 / 0 / 168000 | 0 / 0 / 0 / 32000 | 200000 | 205758 |
| hybrid | 10 / 11 / 3 / 3 / 133 | 42560 / 31920 / 26600 / 45220 | 10640 / 10640 / 26600 / 5320 | 199500 | 101894 |
| aligned-tet-prism | 8 / 9 / 2 / 2 / 80 | 138240 / 10240 / 0 / 0 | 0 / 10240 / 0 / 0 | 158720 | 35073 |
| aligned-hex | 8 / 9 / 2 / 2 / 80 | 0 / 0 / 0 / 28160 | 0 / 0 / 0 / 5120 | 33280 | 35073 |
| aligned-hybrid | 8 / 9 / 2 / 2 / 80 | 20480 / 10240 / 12800 / 17920 | 0 / 10240 / 0 / 0 | 71680 | 37633 |

## 采样方法

在 WSL2 的 Ubuntu 24.04 上使用 i9-12900K、GCC 15.3、CMake 4.4.5、Ninja、Release、PETSc 3.23.7、Open MPI 5.0.8。CPU 构建启用 AVX2 和 OpenMP，`-O3 -DNDEBUG -mavx2 -mno-avx512f -mprefer-vector-width=256 -ffp-contract=off`。每进程一个线程，`mpiexec --bind-to core -n 8`。有 31 GiB 可见内存。

- 每组单步预热一次。每个正式样本重新启动，接受四步且每步输出。测量期间没有同时编译或运行其他求解作业。首组及后两组复用此前制备的分区，`prepare` 时间仅作参考。
- `step_s` 是每次四步平均时间的跨次中位数，`steady_step_s` 排除每次首步。`assembly_s` 和 `linear_s` 为每步装配及线性阶段的同口径统计，各按最慢 rank 报告。`wall_s` 含进程启停和输入输出。`rss_gib` 为启动进程及子进程的最大聚合 RSS 采样，采样间隔 0.25 秒，未扣共享页。
- `newton`、`iterations` 和 `matrices` 是每次四步总数的中位数。`per_million_dofs_s` 与 `per_million_nnz_s` 是每步装配分别除以百万自由度数和百万非零元数。`per_million_fluid_points_s` 的分子也包括壁、面及全局装配，不能作为单个积分点的内核计时。
- 每次检查 4 个物理场的接受状态、线性原方程真残量、无新增矩阵分配、双图各 16 个 MatNest 块以及每次 Jacobian 的原生 COO 更新。每步核对入口目标、出口面流量、非零界面功率、质量、界面力和功率平衡、映射有效性和接受步长。
- 入口标量是体积流量，规定入口为正，出口及壁面向外为正。`stage_mass_residual` 等于阶段入口减出口减壁面通量。`secant_mass_residual` 用两端点体积之差除以步长代替壁面通量，两者对应不同的时间采样。`min_fluid_j` 和 `min_solid_j` 是最小端点体积比。

## 版本与留档

使用分支 `codex/fsi-newton-matnest`，基线提交 `80e77a6d2bc3770876f7caa900aa88450aed1157`。原版从本次开发前的本地工作树构建，含已有的代数层和周期 RCR 改动。保留同一编译目录、同一编译器与依赖。两份源码快照中的 `src/algebra` 内容相同。

| 项目 | SHA-256 |
|---|---|
| 开始时的源码树 | `a2233600a009ea7fe6c7f44836ff3e15baa4b87c9f561f8cfd2fe11c1d2aad3c` |
| 本次计时的源码树 | `8e5207a413e7cbb7312253814456e33b79a629d56d02496b6a9f69f40872c326` |
| 原版可执行文件 | `d5deaa54148ab060e99f9483f11db26b384406b70c4d158745a50c4272c136c1` |
| 新版可执行文件 | `722919b53298e05c0e37dff6454a1b405782c704d02b9b39489c114c0ac704f8` |

源码树标识由计时程序的 `source_id()` 计算，覆盖 `CMakeLists.txt`、`CMakePresets.json`、`cmake`、`apps`、`src`、`include`。它与 Git 提交号及 tar 包校验和分别记录。原始日志、MPI 分片和完整输出保存在测量机本地的 `build/fsi-vol/cylinder/<组名>/run-<序号>/<网格>/`，输入在 `build/fsi-vol/m5-study/inputs/`，新增管壁对照在 `build/fsi-vol/cylinder/wall/`，原版快照在 `build/fsi-vol/baseline/`。这些大文件不随此数据目录分发。在另一台机器上构建相同提交不能恢复未提交的原始工作树。复现实测原版配对需要另有这份基线，新程序的四种拓扑可单独重测。

## 独立分辨率对照

[固定流体换管壁](wall.json)之外，另将轴向 80 段改成 [160 段](surface-8-160.json)，或把内方形每边从 8 段改成 [16 段](surface-16-80.json)，后者同时改变方核分辨率与周向面数。每组沿用径向 9 层、外侧 2 层 Prism6、管壁 2 层和同一输入波形。每次仅对比同一组内文件哈希相同的流体网格，管壁分别使用 Tet4 与 Prism6。[界面分布](interface.json)以参考半径为 1 的节点为准。`ring_share` 是每圈位移差平方和占全部界面节点位移差平方和的比例，`first_ring_share` 取入口后第一个内部截面。

这些补充计算只用于检查空间离散的影响，未加入计时中位数。两份随数据保存的 Python 文件是测量时实际使用的脚本，路径固定在仓库根目录的 `build/fsi-vol/cylinder`。在新目录复现时，先用[主组和管壁命令](../../../development/FSI_VOLUME_ELEMENTS.md)将 `D` 设为该路径，把主组同一可执行文件的副本放在 `$D/candidate`，保留 `main/run-1` 和 `wall/run-1` 的输出。运行时使用与主组相同的 PETSc、MPI、线程设置。

```bash
R=docs/research/data/fsi-volumes
python3 "$R/surface-check.py" 8 160
python3 "$R/surface-check.py" 16 80
python3 "$R/ringreport.py"
```

前两条命令各自准备一对新网格，路径已存在时不要覆盖原有分区。最后一条命令从实体壁输出读取界面节点，独立重算相对位移差、径向分量及每圈占比，并核对原始日志与文件摘要。`verification.json` 另记计时后补充的弯管与场比较源文件校验值，求解器编译输入未变化。

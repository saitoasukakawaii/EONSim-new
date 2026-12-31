# 213,390 自由度弹性圆管 FSI

2026-12-28。单机 i9-12900K，WSL2 Ubuntu 24.04，Release AVX2，GCC 15.3.0，PETSc 3.23.7，Open MPI 5.0.8。每次启动 8 个 MPI 进程，绑定到核，OpenMP、OpenBLAS 和 MKL 均为单线程。[操作步骤](../../../development/FSI_VOLUME_ELEMENTS.md) · [原理与结果草稿](../../../../website/drafts/fsi-hex8-equal-dofs.md) · [运行驱动](../../../../benchmarks/solvers/benchmark_fsi_hex8.py) · [圆管预设](../../../../benchmarks/kernels/fsi_server/native-tube.opts)

## 数据

| 文件 | 实际运行与用途 |
|---|---|
| [main.json](main.json) | 每种配置预热一步，再正序、倒序交替四轮。每轮四种配置各从静止计算四步。`tet` 和 `hex-base` 为基准，`tet-opt` 和 `hex` 使用圆管预设。 |
| [extra.json](extra.json) | 七组四步计算各一次。包括三棱柱边界层、四类混合网格、单独开启分块乘法、单独切换压力近似、预设叠加两层 GMG。 |
| [action.json](action.json) | 一次精确 Hex8 矩阵自由作用和约化预条件矩阵计算。`nnz` 仅指约化矩阵。 |
| [precision.json](precision.json) | 六组严格容差复算，用于检查同一网格的首轮终点场差。 |
| [strict-pairs.json](strict-pairs.json) | 严格容差下，原 Tet4 与优化 Hex8 另做四轮正反序配对。 |
| [action-check.json](action-check.json) | 精确矩阵自由作用的严格容差复算。 |
| [audit.json](audit.json) | 按日志复查六组共 39 次四步求解、312 次原方程残量。含矩阵自由与相同容差的装配式 Hex8 终点场对照。 |
| [kernels.txt](kernels.txt) | [单进程微测量](../../../../benchmarks/kernels/benchmark_fsi_mapped.cpp)，热缓存及 8,192 份缓存遍历。 |

所有计时使用同一版程序。原配置关闭新增算法，`tet` 网格含 199,680 个 Tet4，`aligned-hex` 含 33,280 个 Hex8。三棱柱边界层组也有 213,390 个自由度，四类混合组因过渡顶点增至 231,310 个。各自复用[前次基准](../fsi-volumes/main.json)相同的输入分区。只在相同网格内要求节点输出一致。

## 如何读数

- `step_s` 为每次四步平均时间的跨轮中位数，包含首步及每步输出。`steady_step_s` 仅取第 2–4 步，仍在入口启动段。`wall_s` 还计入进程启动、读入和退出。`paired` 先计算同轮时间比，再取中位数。WSL 的日历时钟在运行中有校正，`started_utc` 仅作记录，实际顺序见 `order`，耗时采用求解器计时和 `perf_counter`，未用日历时间相减。
- `spmv_s` 与 `pressure_s` 分别来自 `nest_cost` 和 `nest_apply`。慢进程可随阶段变化，阶段计时不可直接相加。`block_rank0` 的覆盖计数只对应 0 号进程。`rss_gib` 为每 0.25 秒采样进程树 RSS 的最大值，可能重复统计共享页。
- 主组 Hex8 相对自身的配对耗时比中位数为 0.815，相对原 Tet4 为 1.287，相对同预设 Tet4 为 1.186。严格配对中位数为 1.171。单次分项数据不能用于推断稳定速度排名。
- 常规线性容差为相对 `1e-9`、绝对 `1e-13`，精度组为 `1e-12`、`1e-16`。`max_true_residual_fraction` 始终以常规门槛归一化。严格组另有 `strict_fraction`。所有值不超过 1。网格算法加速度的最大绝对差在常规容差下超过 `2e-9`，`first_trial_fields` 保留了未通过标记。严格复算时所有比较均低于同一对照线。
- 主组和分项组用最初驱动完整计时，结束后的场比较因上述加速度差异报错。保留原始运行、时间、脚本摘要和日志摘要，使用更新后的字段检查重新读取同一批 VTU，补入 `first_trial_fields` 和 `field_checker_sha256`。新版驱动会在超线时自动单独复算。此次将两组需要复核的配置合并为一次 `precision` 运行，不与主组时间混合。

## 复核

先按[构建与使用说明](../../../development/FSI_VOLUME_ELEMENTS.md)准备输入。实际工作区输入目录为 `build/fsi-vol/m5-study/inputs`，输出目录为 `build/fsi-vol/hex-opt`。以下命令记载单独精度复算与跨组终点比较，需使用新输出目录或与摘要一致的 `--resume`。

```bash
B=build/fsi-vol
D="$B/hex-opt"
python3 benchmarks/solvers/benchmark_fsi_hex8.py --exe "$B/eonsim" \
  --out "$D/precision" --inputs "$B/m5-study/inputs" --reuse-inputs \
  --strict --warmup 0 --repeat 1 --only hex-base hex tet tet-opt hex-low hex-gmg
python3 benchmarks/solvers/compare_fsi_volume_fields.py \
  "$D/main/run-1/hex-base" "$D/action/run-1/hex-mf" --out "$D/action-fields.json"
python3 benchmarks/solvers/compare_fsi_volume_fields.py \
  "$D/precision/run-1/hex-base" "$D/action-check/run-1/hex-mf" \
  --max-abs 2e-9 --out "$D/action-strict-fields.json"
```

基线提交 `80e77a6d2bc3770876f7caa900aa88450aed1157`，包含本地工作树改动。Linux 编译输入 SHA-256 为 `b70bfb6c0f5f2ce6e926708f487190b86f00f62e74896e0a503fff106fb7181d`，Release 求解器 SHA-256 为 `4a502ff80134a339084c6cf9640c45d648db7a3d5260df80944c3e7775e777a7`。编译输入按 `benchmark_fsi_volumes.source_id` 在 Linux 路径顺序下计算，脚本及选项另列。

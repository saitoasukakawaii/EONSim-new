# Hex8 速度块、ALE 和矩阵访存复核

[开发与使用说明](../../../development/FSI_VOLUME_ELEMENTS.md) · [分析草稿](../../../../website/drafts/fsi-hex8-block-costs.md) · [计时驱动](../../../../benchmarks/solvers/benchmark_fsi_hex8.py) · [新增预设](../../../../benchmarks/kernels/fsi_server/native-tube-blocks.opts)

2026-12-28。在单机 i9-12900K、WSL2 Ubuntu 24.04、GCC 15.3、PETSc 3.23.7 和 Open MPI 5.0.8 上进行。Ninja Release，AVX2，启用 OpenMP 和 VMS pack4。运行时每次 8 个 MPI 进程绑定至核，OpenMP、OpenBLAS、MKL 各 1 线程。沿用[上一轮](../fsi-hex8/README.md)的 `tet` 和 `aligned-hex`，均为 35,073 个节点、213,390 个全局未知量。两种拓扑各自复用原分区。`case`、各自输入摘要和选项见各 JSON。

## 原容差推荐组

各分项以秒每步为单位，列出每次四步均值的跨轮中位数。

| 配置 | 四步迭代 | 速度 | ALE | 矩阵乘法 | 装配 | 线性求解 | 完整步 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 原参数 Tet4 | 165 | 0.202 | 0.150 | 0.705 | 0.625 | 2.216 | 3.565 |
| 前版 Hex8 | 147 | 0.302 | 0.263 | 0.932 | 0.911 | 2.595 | 4.337 |
| 推荐 Hex8 | 147 | 0.200 | 0.145 | 0.920 | 0.622 | 2.394 | 3.772 |
| 同预设 Tet4 | 167 | 0.131 | 0.077 | 0.601 | 0.583 | 1.650 | 2.813 |

同轮配对再取中位数，推荐 Hex8 相对上一版完整步节时 10.3%，速度和 ALE 应用分别节时 31.5% 和 43.7%。首步装配从 1.898 降至 0.839 s，第 2–4 步装配从 0.558 降至 0.552 s。第 2–4 步完整步配对节时仅 1.8%。启动收益在四步短测中占比较高。

缓存刷新从 64.23 ms/步降至 0.063 ms/步，最大采样 RSS 从 3.676 降至 3.467 GiB。矩阵乘法配对耗时比为 1.003，未观察到稳定的乘法提速。消除副本后仍需读取 2,420 万项，较 Tet4 多 79.2%。

相对原参数 Tet4，完整步配对比值为 1.037、1.104、1.080 和 1.060，中位数 1.070。第 2–4 步为 1.026，四步墙钟比为 1.061。相对同预设 Tet4，整步比为 1.375。与原参数 Tet4 相比，速度、ALE 和装配比值分别为 1.004、0.966 和 1.007，全矩阵乘法为 1.320。

推荐组沿用原线性容差和前三次修正预测。新旧 Hex8 四轮同网格末态全场最大差均为 `1.45e-14`，四轮各有 147 次线性迭代。新旧同压力设置的 Tet4 差不超过 `1.32e-14`。若直接对比原参数 Tet4 和新预设 Tet4，历史与压力近似一并改变，最大场差 `1.84e-7`，单独收紧千倍后为 `3.13e-10`。全部批次共 63 次正式四步计算、504 次线性真残量检查，未计预热与单开关筛选。

## 证据与程序版本

基于 `80e77a6d2bc3770876f7caa900aa88450aed1157` 和本地工作树。`metadata.source_sha256` 覆盖构建输入源码，`exe_sha256` 为当次程序，`previous_sha256` 为旧版，`files_sha256` 覆盖驱动、生成器及求解选项。表中的前缀用于区分版本，完整值可在 JSON 中读取。

| 记录 | 用途 |
|---|---|
| [装配分解](assembly.json) | `previous_main` 对照前次四轮日志摘要，补充逐步计时。`switch_previous` 仅更改扩展自检位，各两步。`screen_candidate` 为单次四步预筛选。 |
| [原容差推荐组](preserve.json) | 采用最终程序，保持前三轮预测。`hex-blocks` 直接与 `hex-previous` 对照，`tet-blocks` 是相同新预设下的纯 Tet4。 |
| [单轮预测主对照](main.json) | 主测源码 `fd02bfbb`，程序 `c837ddb3`。`hex-previous` 使用上一轮程序 `4a502ff8` 与原 `native-tube.opts`，编译输入见[上轮数据](../fsi-hex8/main.json)。`hex-fast` 和 `tet-fast` 仅对第一轮修正做历史预测。`tet` 保留纯 Tet4 基准参数。 |
| [主对照精度复核](precision.json) | 主对照中同网格首轮最大场差超过 `2e-9` 的两对配置，同一对的两端各收紧千倍复算。 |
| [严格容差配对](strict.json) | 在主测程序上对 `tet` 和 `hex-fast` 独立配对四轮。 |
| [最终版连续对照](matched.json) | 最终源码 `06c69044`，程序 `3e428892`。在主测后增加首次建因子保护、子求解器选项校验和借用失败时的通信收尾。两组 Tet4 紧邻单轮预测 Hex8，四轮正反序交替。 |
| [连续对照精度复核](matched-precision.json) | 复核基准和单轮预测的 Tet4。 |
| [严格容差扩展检查](validation.json) | 同一 Hex8 网格上的旧版、新版和恢复全部 22 项检查及前三轮预测的 `hex-full`。仅一次，核验输出，不作性能排名。 |
| [推荐组 Tet4 对照](preserve-precision.json) | 原参数 Tet4 和联合预设 Tet4 还存在压力近似差异，两端独立收紧千倍复算。 |
| [逐轮场对照](fields.json) | `hex` 对照同轮上一版 Hex8，`tet` 对照上轮研究中使用相同压力近似的 `tet-opt`，`prediction` 只改变历史预测次数。记录相对 `build/fsi-vol` 的输出路径。 |
| [记录审计](audit.json) | 各批次原方程残量、物理约束、矩阵作用误差、日志摘要复核以及前后构建相同输出对照。 |

## 计时解释

- `step_s` 取每次四步的步均时间，再取各轮中位数。含首步、自检、观测、提交和每步输出。`steady_step_s` 仅指第 2–4 步，流动尚未进入周期稳态。`wall_s` 包括 MPI 启停、读入和初始化。`paired` 为同轮四步时间总和之比的中位数，和两组中位数相除有差异。WSL 时钟存在校正，日历时间仅用于记载启动，实际顺序见 `order`。
- `velocity_s` 和 `ale_s` 来自 `nest_apply`。`spmv_s` 包含单向量交换等待，`cache_s` 为刷新时间。两者会重叠。`assembly_finalize_s` 包含首次矩阵自检，`insert_s` 每次 Jacobian 更新记录一项。不同阶段的最慢进程可能不同，不能将这些列相加或单独从总时间中扣除。
- `rss_gib` 是每 0.25 秒采样进程树 RSS 的最大值，共享页可能重复计算。`nest_borrow` 为 0 号进程避免复制的本地数值数组字节数。全局逻辑缓存按 `nnz × 8` 估算，没有用硬件计数器测量访存带宽。
- `switch_previous` 中 `full` 为 39947，`short` 为 39946，历史配置相同。`screen_candidate` 中 `full2` 对应 `hex-fast`，`mask2` 恢复三轮预测，对应 `hex-blocks`，`old2` 还恢复全部宽度自检，`base2` 对应 `tet`。`ordinals` 为空表示日志未单列默认值 2。预筛选和正式重复组分别记录。
- 真实线性残量按 $\lVert b-J\Delta x\rVert_2/\max(a,r\lVert b\rVert_2)$ 检查。`max_true_residual_fraction` 总以常规 $(a,r)=(10^{-13},10^{-9})$ 归一化，严格组另以 $(10^{-16},10^{-12})$ 报 `strict_fraction`。两者要求不超过 1。场比较为末时刻各域去重节点的最大绝对差，原参考压力出口固定为零。保留常规容差未通过统一场差门槛的原始结果，不将严格复算时间并入常规组。

## 复现

按[开发说明](../../../development/FSI_VOLUME_ELEMENTS.md)配置 Release 和依赖。工作目录是仓库根目录，`B=build/fsi-vol`，`D="$B/hex-fast"`。旧版程序保存为 `$D/prior`，主测版在最终重编译前另存为 `$D/candidate`。完整的跨版本配对需要保留相应二进制，单独运行 `matched` 只需最终程序。以下命令重用前次分区。若从零开始，在首次运行中去掉 `--reuse-inputs` 让驱动生成输入，并使用全新的输出目录。

```bash
B=build/fsi-vol
D="$B/hex-fast"
export TMPDIR=/tmp OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMPI_MCA_rmaps_default_mapping_policy=slot OMPI_MCA_hwloc_base_binding_policy=none
cmake --build "$B" --target eonsim verify_nest_simd verify_bipn_product \
  verify_velocity_block_ilu verify_ale_components verify_fsi_mapped -j 10
ctest --test-dir "$B" --output-on-failure \
  -R '^(nest_simd|bipn_product_mpi[124]|velocity_block_ilu_mpi[124]|ale_components_mpi[124]|fsi_mapped_jacobian)$'
/usr/bin/python3 -u tests/verify_fsi_volumes.py --executable "$B/eonsim" \
  --mpiexec "$PETSC_DIR/bin/mpiexec" --work "$D/verify" --threads 2 --kinds hybrid hex tet-prism
python tests/test_ci_selection.py

study() {
  local program=$1 name=$2
  shift 2
  /usr/bin/python3 -u benchmarks/solvers/benchmark_fsi_hex8.py --exe "$program" \
    --previous "$D/prior" --inputs "$B/m5-study/inputs" --reuse-inputs --out "$D/$name" "$@"
}
study "$D/candidate" main --repeat 4 --only tet hex-fast hex-previous tet-fast
study "$D/candidate" strict --strict --repeat 4 --warmup 0 --only tet hex-fast
study "$B/eonsim" matched --repeat 4 --only tet hex-fast tet-fast
study "$B/eonsim" validation --strict --repeat 1 --warmup 0 --only hex-previous hex-fast hex-full
study "$B/eonsim" preserve --repeat 4 --only tet hex-blocks tet-blocks hex-previous
```

`--resume` 会核对元数据。`preserve` 之前的驱动和选项文件在初筛时将预测次数直接设为 1，`hex-full` 显式恢复 3。当前驱动在 `*-fast` 标签上显式设为 1，预设保留 3。有效选项和历史结果可复现，脚本摘要已变化，历史结果应使用新目录复跑。驱动默认各预热一步，正式每次均从静止起算。超线时自动生成 `precision` 子组。各次 `solver.log`、`tube.csv` 和 VTU 位于 `$D/<组名>/run-<轮次>/<标签>`。仓库只保留摘要、数值记录和复核数据。跨组检查可用 `python3 benchmarks/solvers/compare_fsi_volume_fields.py "$D/main/run-1/hex-fast" "$D/matched/run-1/hex-fast" --max-abs 2e-9 --out "$D/build-parity.json"`。CI 选择器在 Windows 执行，求解器、CTest、三种网格集成检查均在 WSL 执行。

前次程序的两步分项可将 `benchmarks/solvers` 加入 Python 模块搜索路径后，从仓库根目录复现，`rows` 从日志提取 `solver_report`、`nest_coo` 和 `linear_residual` 行。输出使用新目录。

```bash
PYTHONPATH=benchmarks/solvers /usr/bin/python3 - <<'PY'
from pathlib import Path
import subprocess
import benchmark_fsi_hex8 as h
base = Path("build/fsi-vol")
mesh = base/"m5-study/inputs/aligned-hex"
for mask in (39947, 39946):
    work = base/"switch-replay"/str(mask)
    work.mkdir(parents=True)
    with (work/"solver.log").open("w") as log:
        subprocess.run(["mpiexec", "--bind-to", "core", "-n", "8", base/"hex-fast/prior",
                        "-case", mesh/"case.json", "-partition", mesh/"parts8",
                        *h.options("hex"), "-eon_fsi_accel", str(mask),
                        "-output", work/"tube.vtu", "-stop_after", "2"],
                       stdout=log, stderr=subprocess.STDOUT, check=True)
PY
```

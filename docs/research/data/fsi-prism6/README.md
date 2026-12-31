# 薄层圆管的原生 Tet4 + Prism6 单体 FSI

[操作说明](../../../development/FSI_VOLUME_ELEMENTS.md) · [技术草稿](../../../../website/drafts/fsi-prism6-layers.md) · [配对计时驱动](../../../../benchmarks/solvers/benchmark_fsi_hex8.py) · [联合预设](../../../../benchmarks/kernels/fsi_server/native-tube-layer.opts)

2026-12-28。单机 i9-12900K，WSL2 Ubuntu 24.04，GCC 15.3，Open MPI 5.0.8，PETSc 3.23.7，Release，AVX2，关闭浮点收缩。8 个 MPI 进程按核绑定，OpenMP、MKL 和 OpenBLAS 各 1 线程。

两组圆管均为长 6、内半径 1、壁厚 0.2。生成参数 `side=8 radial=9 layers=2 wall=2 axial=80`，两层近壁网格合计占半径的 20% 或 1%。每组逐个核对两域网格中的节点编号和坐标。相同的 35,073 个节点对应 213,390 个全局未知量。混合网格由 138,240 个流体 Tet4、10,240 个流体 Prism6 和 10,240 个壁 Prism6 组成。对照网格有 199,680 个 Tet4。流固界面均为 Tri3。每种拓扑的分区在各版本之间复用。

每批四个配置，各预热一步，然后交替正序和逆序运行四轮。每次从静止独立推进四步。`*-prior` 为上次 SpMV 版本，`*-layer` 为本轮程序，增加节点速度块和 ALE 三分量代入选项。两种拓扑的物理配置、时间积分和各自版本的求解选项完全相同。保留全积分、原时间步 0.002、Newton 相对及绝对容差 `1e-9` 和 `1e-12`、FGMRES(80) 真残量门槛 `max(1e-13, 1e-9 × ||b||₂)` 和前三次修正预测。

## 计时口径

- 单位为秒/步。先算一次运行四步的均值，再取四轮中位数。完整步含首步自检与每步输出。`wall_s` 以秒计，包括读入、初始化和 MPI 启停。`rss_gib` 取每 0.25 秒采样的进程树 RSS 峰值，再取中位数，共享页可能重复计数。
- 比值来自 `phase_pairs`，每轮先将两次四步时间总和相除，再取四轮中位数，保留每轮比值。小于 1 表示分子耗时较少。独立时间中位数相除与这一配对统计可以不同。分项按各自最慢进程统计，不能直接加总。
- `velocity_s` 和 `ale_s` 对应 M5 分块求解器应用时间。`assembly_s` 含回调、失败同步、矩阵发布和约束，单元核的变化仅影响其中一部分。`after_first_s` 仅比较第 2–4 步。这三步仍在启动段，末时刻 0.008 小于入口启动时间 0.01。

## 结果与核验

| 层厚 | 配置 | 四步迭代 | 装配 | 速度 | ALE | SpMV | 线性 | 完整步 | 墙钟 s | RSS GiB |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1% | prism-prior | 191 | 0.4664 | 0.1144 | 0.0600 | 0.4343 | 1.3638 | 2.3131 | 11.5084 | 2.9888 |
| 1% | prism-layer | 191 | 0.4444 | 0.1173 | 0.0432 | 0.4242 | 1.3196 | 2.2440 | 11.2520 | 3.0264 |
| 1% | tet-prior | 216 | 0.4467 | 0.1182 | 0.0631 | 0.4373 | 1.3575 | 2.2826 | 11.3445 | 2.9385 |
| 1% | tet-layer | 216 | 0.4578 | 0.1349 | 0.0502 | 0.4570 | 1.4448 | 2.4223 | 11.9312 | 2.9729 |
| 20% | prism-prior | 168 | 0.5416 | 0.1200 | 0.0636 | 0.4609 | 1.4355 | 2.4713 | 12.2529 | 2.9879 |
| 20% | prism-layer | 168 | 0.5175 | 0.1268 | 0.0470 | 0.4573 | 1.4027 | 2.4267 | 12.0962 | 3.0238 |
| 20% | tet-prior | 167 | 0.5525 | 0.1258 | 0.0664 | 0.4433 | 1.4250 | 2.5117 | 12.4716 | 2.9364 |
| 20% | tet-layer | 167 | 0.5557 | 0.1245 | 0.0445 | 0.4341 | 1.3327 | 2.4052 | 12.0514 | 2.9726 |

| 层厚 | 配对分子 / 分母 | 装配 | 速度 | ALE | 线性 | 完整步 | 第 2–4 步 | 墙钟 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1% | prism-layer / tet-layer | 0.9727 | 0.9115 | 0.9305 | 0.9423 | 0.9610 | 0.9687 | 0.9740 |
| 1% | prism-layer / prism-prior | 0.9572 | 1.0198 | 0.7229 | 0.9672 | 0.9587 | 0.9994 | 0.9676 |
| 1% | tet-layer / tet-prior | 1.0295 | 1.1148 | 0.7680 | 1.0435 | 1.0351 | 1.0310 | 1.0270 |
| 1% | prism-prior / tet-prior | 1.0285 | 0.9709 | 0.9854 | 1.0036 | 1.0232 | 0.9732 | 1.0187 |
| 20% | prism-layer / tet-layer | 0.9227 | 1.0203 | 1.0261 | 1.0502 | 0.9923 | 1.0212 | 0.9913 |
| 20% | prism-layer / prism-prior | 0.9446 | 1.0171 | 0.6622 | 0.9217 | 0.9389 | 0.9290 | 0.9466 |
| 20% | tet-layer / tet-prior | 0.9721 | 0.9640 | 0.6504 | 0.9108 | 0.9331 | 0.9108 | 0.9489 |
| 20% | prism-prior / tet-prior | 0.9890 | 0.9419 | 0.9182 | 0.9871 | 0.9896 | 0.9810 | 0.9788 |

薄层的混合/纯 Tet4 整步配对比依次为 0.950、0.972、0.856、1.002。常规组为 1.127、0.995、0.935、0.989。高长宽比时，混合每轮少做 25 次 Krylov 迭代。常规组仅相差一次迭代，组间中位数差小于 1%，不能断言有稳定领先。纯 Tet4 在薄层组跨版本的整步用时增加 3.5%，因此同时保留了两种拓扑对前版的各自比值。

首版自动向量化的混合/纯 Tet4 整步比分别为 1.027 和 1.045。薄层候选相对前版速度块耗时增加 15.9%，经反汇编确认其逆代的非对角块是标量指令。显式 AVX2 后两个方向均有向量乘法和减法。最终两种层厚的混合配置对前版，速度块用时仍增加 2.0% 和 1.7%。新方案额外存储局部因子和遍历计划，进程树采样 RSS 在两种层厚下均约增加 0.04 GiB。

每组每步两次 Newton 修正。薄层混合与纯 Tet4 的线性迭代序列分别为 45、48、50、48 和 53、54、56、53。常规组分别为 41、41、44、42 和 40、41、44、42。每轮核对相同拓扑、相同分区的新旧输出，按每域节点去重后取所有末态分量的最大绝对差，含网格加速度。两批最终对照混合组均为 0，纯 Tet4 最大 `4.89e-15`，小于 `2e-9`。这里没有将不同拓扑的解视为相同。

首版和最终对照共 64 次正式四步运行，512 次原方程线性真残量复核全部通过。相对容许上限最大为 0.98534，独立 MatNest 作用最大误差 `2.72e-16`。阶段质量残量、力平衡和功率平衡绝对值上界分别为 `2.30e-14`、`4.44e-13` 和 `2.72e-16`。

## 速度与网格代入的独立检查

[单次代入检查](block-probe.json)是诊断性补充。在本地构建目录复制 PC 工作区，在 `SplitSweep::sweep` 第一次进入第 2 次预条件作用时，分别对速度和 ALE 的原 `KSPSolve` 位置插入重复求解。保持同一矩阵因子和同一右端，在每组重复前同步，取 8 个进程中最长的 64 次总时间除以 64。预热一对，随后交替顺序测 8 对，每对输出经 `VecEqual` 核对。该插桩只用于临时程序，计时未并入完整步。重复读取同一因子时缓存条件与正常 Krylov 迭代不同。

混合网格的 ALE 配对比为 0.542，速度为 1.103，后者各轮比值分布在 0.53 到 2.14。纯 Tet4 的 ALE 比为 0.521，速度比为 0.828。实测无法支持两个拓扑的速度代入都能稳定提速。

[同构建单开关组](velocity.json)使用 `8bcce783` 输入和 `74bcf41e` 程序。相对主对照仅在非法选项检查中补充两项开关的 M5 约束，计算路径不变。驱动增加 `*-ale` 标签，保留原速度 ILU 代入，只开启 ALE 三列代入。四个配置全程使用同一程序，近壁层总厚度为半径 1%。可用下列命令复核。

```bash
python3 benchmarks/solvers/benchmark_fsi_hex8.py --exe "$B/eonsim" \
  --layer-fraction .01 --inputs "$B/prism/thin-inputs" --reuse-inputs \
  --out "$B/velocity-replay" --repeat 4 --only prism-layer prism-ale tet-ale tet-layer
```

仅切换速度块时，混合方案的速度块配对用时增加 2.6%，整步节时 2.1%。纯 Tet4 的速度块用时增加 5.3%，整步节时 1.4%。同期未改动的装配也有波动，不能认定单独启用速度路径有稳定收益。两项均开启时混合/纯 Tet4 整步比 0.963，仅开启 ALE 新代入时为 1.015。优先保留 ALE 优化，速度块是否启用可在目标机器上做单独对照。

本组另有 16 次正式四步运行、128 次真残量验收，均通过。逐轮比较同网格的两项开启与仅 ALE 开启，混合场差均为 0，纯 Tet4 最大差 `4.89e-15`。[新增 M5 约束前后的首轮对照](guard-fields.json)在两种拓扑上也均通过。加上两批首版和两批主对照，共 80 次正式计算、640 次线性真残量检查。测试期间给驱动补充了 `*-ale` 选项，前四批的驱动摘要与该批不同。主对照的求解选项未改变。

## 版本与证据

以 `80e77a6d2bc3770876f7caa900aa88450aed1157` 加本地工作树为基础。`metadata.source_sha256` 指构建输入源码摘要，`exe_sha256` 和 `previous_sha256` 区分实际程序。`files_sha256` 覆盖驱动、生成器和选项。原始日志及 VTU 保留于构建目录，记录中的 `log_sha256` 和 `history_sha256` 可对照原件。

| 文件 | 用途 |
|---|---|
| [薄层最终对照](thin-final.json) · [常规最终对照](normal-final.json) | 最终构建输入 `96ec5b95`，程序 `f09fe8f8`。显式 AVX2 处理两次速度三角代入，新增的两条路径须在所有非空进程激活。 |
| [薄层首版](thin.json) · [常规首版](normal.json) | 首版输入 `9388087e`，程序 `60d88ad1`。编译器自动向量化，速度块逆代的非对角项仍为标量。两批单独记录，不与最终样本混算。 |
| [旧程序记录](../fsi-spmv/main.json) | 前版输入 `341c38da`，程序 `aec407c7`。本轮均重新运行同一旧程序取得同期基线。 |
| [精度与分项核对](audit.json) | 对照两批正式组和两批首版组的可执行文件、驱动与预设、分区、日志、迭代序列、误差及字段。 |
| [局部与弓形验证](verification.json) | 局部显式核计时、单元对照、三角代入专项检查、合成弓形输入摘要及 MPI 回归。 |

[单核计时程序](../../../../benchmarks/kernels/benchmark_fsi_mapped.cpp)的 `--prism` 仅计扭曲单元及其第三坐标压缩至 2.5% 的版本。每个测点预热一轮，再取七轮中位数，每轮 2,000 次完整局部装配。四组进程正反交替，每次绑定逻辑 CPU 2。旧核由本轮修改前的 `mapped_element.cpp` 单独编译并优先链接，使用同一测试源和同一组 Release 编译选项。普通扭曲单元中位数从 5,178 降到 4,715 ns，配对节时 9.7%。压薄后从 5,684 降到 4,836 ns，配对节时 15.8%。

## 复现

按[构建说明](../../../development/BUILD_AND_VALIDATION.md)准备 PETSc 3.23.7 Release 构建。`prior` 是前版程序的独立副本，事先保留。`inputs` 目录包含两种拓扑的分区。若直接从当前工作树开始，可用新目录，去掉 `--reuse-inputs` 和 `--previous`，将 `*-prior` 改成 `*-base`。此时只对照速度与 ALE 选项，两个配置均含新 Prism6 装配。

```bash
B=build/fsi-vol
D="$B/prism"
export TMPDIR=/tmp OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMPI_MCA_rmaps_default_mapping_policy=slot OMPI_MCA_hwloc_base_binding_policy=none
cmake --build "$B" --target eonsim verify_fsi_mapped benchmark_fsi_mapped \
  verify_velocity_block_ilu verify_ale_components -j 10
ctest --test-dir "$B" --output-on-failure \
  -R '^(fsi_mapped_jacobian|velocity_block_ilu_mpi[124]|ale_components_mpi[124])$'
taskset -c 2 "$B/benchmark_fsi_mapped" --prism
python3 tests/verify_fsi_volumes.py --executable "$B/eonsim" --mpiexec "$PETSC_DIR/bin/mpiexec" \
  --work "$D/check" --threads 2 --kinds arch tet-prism hybrid
driver=benchmarks/solvers/benchmark_fsi_hex8.py
python3 "$driver" --exe "$B/eonsim" --previous "$D/prior" --layer-fraction .01 \
  --inputs "$D/thin-inputs" --reuse-inputs --out "$D/replay-thin" --repeat 4 \
  --only prism-layer tet-layer tet-prior prism-prior
python3 "$driver" --exe "$B/eonsim" --previous "$D/prior" --layer-fraction .2 \
  --inputs "$B/m5-study/inputs" --reuse-inputs --out "$D/replay-normal" --repeat 4 \
  --only tet-layer prism-layer prism-prior tet-prior
```

合成弓形的生成需要 NumPy 和 SciPy。`--kinds arch` 显式请求时必须能导入两者。也可在另一环境中生成后按[操作说明](../../../development/FSI_VOLUME_ELEMENTS.md)使用 `--input` 核验。单机短测不覆盖完整周期、分叉或夹层、临床数据、多机及 GPU，不能由这些计时判断空间收敛阶。

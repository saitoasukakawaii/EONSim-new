# 双域 FSI 单节点复现实验

[压力局部刷新与独立复用](selective_schur.md) 说明压力矩阵、结构分解和 ALE 层次的独立更新条件、低秩增量、回退、分项诊断和离线报告。默认求解路径保持关闭这些试验选项。

本目录把四轮试验的生产候选与可选实验分开。两套选项对应同一台双路 EPYC 7763、16 组 L3、Open MPI 4.1.8、PETSc 3.23.7 实双精度和 hypre。其他拓扑要重新核对绑核、分区以及收敛情况。运行前为整个作业分配足够的核和内存，节点上同一个二进制一次只跑一组。

| 来源 | 在当前代码中的入口 |
| --- | --- |
| A，界面压力修正与 PC 复用 | `-pc_recipe physics -pc_plan_schur_approx nodal_trace`，自适应 PC 和真实残差校验 |
| B，ALE/VMS 与结构子解 | AVX2 目标的四列切线、COO 连续段及无网格迹的直接写入，结构 ASM、局部 RCM 和 ICC |
| C，流体和 ALE | 速度局部 ILU(0)、压力 BoomerAMG，34 万网格运动用 ASM + ICC(1)，257 万用三分量 BoomerAMG |
| D，结构、正交化和绑核 | `34.opts` 和 `257.opts` 保留服务器最终选项，结构 ICC(3)，原生 FGMRES，重启长度分别为 90 和 64 |

## 输入与构建

`prepare_server_fsi.py` 检查四个原始文件的 SHA-256、网格规模和自由度，生成新的算例目录。原始数据由使用者保管。准备环境建议用 Python 3.10 以上，重建 VTU 需要 NumPy。已有原始 Gmsh 网格、初值表和配置时执行下列命令，换用 `257` 可准备另一算例。

```bash
python3 benchmarks/kernels/prepare_server_fsi.py --case 34 --source "$INPUT34" --out build/34
```

`fsi.initial_field_file` 相对于配置文件解析。每个流体节点恰好一行，格式为 `x y z u v w p profile`，坐标应以双精度精确回读，顺序任意。第八列为非负入口权重，结合 `inlet.flow_rate` 按离散通量归一化。初始流速、压力与参考坐标绑定，入口按初始波形覆盖，界面与齐次约束速度须为零。启动时由一个进程读取，再按节点坐标分配到本地含重叠的数组。分区重启检查初值和材料签名。与中性状态转移互斥。

34 万使用 `nhk_st91`，257 万使用 `nhk_quad`。它们和原有 `nhk_m94` 共享等体积剪切项。设体积模量为 K，体积比为 J。三者的体积能分别为 K(J²−1−2 ln J)/4、K(J−1)²/2、K(J−1−ln J)。历史试验把不同体积能临时编入同一枚举，旧试验检查点不应跨模型沿用。

在已配置好 MPI、PETSc、OpenBLAS、yaml-cpp 的构建环境中执行。仓库的普通可移植构建保留通用路径。下面的目标指令集适用于 Zen 3，交叉检查构建不得用于计时。

```bash
cmake -S . -B build/zen3 -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE='-O3 -DNDEBUG -march=znver3 -mprefer-vector-width=256 -ffp-contract=off' \
  -DEONSIM_ENABLE_VMS_PACK4=ON -DEONSIM_VMS_CROSSCHECK=OFF
cmake --build build/zen3 --target eonsim -j 16
exe=$PWD/build/zen3/eonsim
"$exe" -case build/34/metric.json -prepare build/34/parts32 -parts 32
```

已有原始分区时两版直接指向同一目录。对照基线取 `22a203c`，即主线 `5c2ea10` 加入同物理模型适配，保持相同编译选项并省略新 CMake 开关。仅隔离四列切线时可在新版本另建 `-DEONSIM_ENABLE_VMS_PACK4=OFF` 的构建。核对全部 28 列时在独立目录开 `-DBUILD_TESTING=ON -DEONSIM_VMS_CROSSCHECK=ON`，构建并运行 `verify_fsi_element`。

## 同分区计时

下列命令在 Linux 单节点计算作业内执行。每个输出目录须为新目录。默认 34 万用 32 个进程、每 L3 两进程，257 万用 128 个进程、按物理核绑定。每进程一个 OpenMP 线程，BLAS 也为单线程。

```bash
tools=benchmarks/kernels/fsi_server
python3 "$tools/run.py" 34 "$BASE_EXE" build/34/metric.json build/34/parts32 build/before --steps 100
python3 "$tools/run.py" 34 "$exe" build/34/metric.json build/34/parts32 build/after \
  --steps 100 --history 4 --retain --overlap 2 --reuse 12
python3 "$tools/summarize.py" build/before build/after > build/timing.csv
python3 "$tools/compare_fields.py" build/before build/after --ranks 32 --steps 100 --interval 100 > build/fields.json
```

在这台机器上复现 64 进程的 34 万单元组与 128 进程的 257 万单元组时，先按 `-parts 64` 和 `-parts 128` 准备对应分区。已有相应原始分区时直接复用。每条命令在独占节点上顺序执行。

```bash
python3 "$tools/run.py" 34 "$exe" build/34/metric.json build/34/parts64 build/h4-64 \
  --steps 100 --ranks 64 --history 4 --retain --overlap 2 --reuse 12
python3 "$tools/run.py" 257 "$exe" build/257/metric.json build/257/parts128 build/h4-128 \
  --steps 100 --ranks 128 --history 4 --retain --overlap 1 --reuse 12
python3 "$tools/run.py" 257 "$exe" build/257/metric.json build/257/parts128 build/h6-128 \
  --steps 100 --ranks 128 --history 6 --overlap 1 --reuse 12
```

- `--history 0` 禁用预测，深度可选 1 至 6。`--retain` 在 PC 仅刷新数值时保留历史方向。每次重新计算当前 J 下的像，原残差没有严格下降就回到零初猜。跨步重试、故障、时间系数变化与缺失的 Newton 序号仍会使历史失效。
- `--overlap` 只调整结构 ASM。`--reuse` 同时设定 PC 复用次数上限和探测间隔。`--growth` 调整触发 PC 重建的迭代增长比例。计算保持当前 Newton 矩阵，复用首次回调、固定图、工作向量及受控的预条件器。不要叠加手动 KSP 复用或 SNES lag。
- `--inspect-pc` 用于另开短作业，核对实际嵌套 PC、重建和投影计数。正常计时保存分阶段统计、原始线性残差、每步动力学和压力面历史、末步双域场。时间取 `phase_total` 中各项的最慢进程累计值，各列最大值可能来自不同进程。线性时间含 PC 建立。进程时间另含启动和退出。峰值内存约每 0.25 秒采样一次，按所有同一可执行文件进程的 RSS 同时求和，共享页可能重复计入。
- 场比较检查所有快照、边界、拓扑、节点编号和有限性，对各域实际引用的节点去重。相对 L2 为离散数组差范数除以基准范数，零基准非零差另看最大绝对差。跨进程数时先按新分区生成对应基线。用 `--ranks 32 --candidate-ranks 64` 可另查跨布局差异，脚本将按原始网格点、单元 ID 排序并核对连接关系和区域标签。

## 子块对照与局部投影

本轮基线采用前一轮 H4 保留配置。对同一分区、同一输入、相同绑核及相同诊断开关执行下列操作。两版编译选项均包含四列切线。基线程序使用上轮版本，计时脚本使用本目录的新版本。每次运行单独分配节点，设置 `base_exe` 和 `exe` 指向两个可执行文件。

```bash
d=benchmarks/kernels/fsi_server
for size in 34 257; do
  if [ "$size" = 34 ]; then np=64; ov=2; else np=128; ov=1; fi
  case_file="build/$size/metric.json"
  parts="build/$size/parts$np"
  flags=(--steps 100 --ranks "$np" --history 4 --retain --overlap "$ov" --reuse 12 --block-trace)
  python3 "$d/run.py" "$size" "$base_exe" "$case_file" "$parts" "build/base$size" "${flags[@]}"
  python3 "$d/run.py" "$size" "$exe" "$case_file" "$parts" "build/fast$size" "${flags[@]}" \
    --tuning "$d/$size-blocks.opts"
  python3 "$d/blocks.py" "build/base$size" "build/fast$size" --steps-csv "build/steps$size.csv" > "build/blocks$size.csv"
  python3 "$d/compare_fields.py" "build/base$size" "build/fast$size" --ranks "$np" --steps 100 --interval 100 > "build/errors$size.json"
done
```

`--tuning` 覆盖原 profile 的同名键，历史深度、结构重叠和复用周期仍由显式命令行参数控制。上例选用小网格 B 和大网格 A。去掉 `34-blocks.opts` 副本中的 `-nonlinear_krylov_ordinals 3` 即可复现小网格 A。大网格 B 改用 `--tuning "$d/257-trunc.opts"`，同时选择另一输出目录。大网格 A 对压力和 ALE 都做两层激进粗化，B 对压力做两层激进粗化、ALE 保持一层，两块均设 0.15 插值截断。每种都需与同分区基线核对离散解。

生产运行可移除 `--block-trace`，此时用 `summarize.py` 汇总。分块计时需要启用日志的 PETSc 3.23 以上版本和 Open MPI。每个进程独立写入 `rank.N.log`，发生错误时也检查该文件。

- `-nonlinear_krylov_batched true` 用当前 Jacobian 计算历史向量的像，批量归约、两遍正交并解小型三角系统。仅采用严格降低原残差的初猜。`-nonlinear_krylov_ordinals 1..4` 控制保留几组不同 Newton 序号的修正，默认 2。
- `-pc_trace_compact true` 用于 `nodal_trace` 三块乘法分解和固定非零图。在结构和 ALE 更新时仅使用已有解分量对应的两块矩形矩阵，数值随 P 刷新，保留每个子求解的失败检查。
- `-fieldsplit_solid_sub_pc_factor_mat_solver_type eon_icc` 用于 PETSc 3.23 以上的实双精度 CPU 局部 ICC，34 万的网格块也可用 `-fieldsplit_mesh_sub_pc_factor_mat_solver_type eon_icc`。每次刷新用原生解验证重排和系数。局部行数超过 65,535、布局不支持或验证超差时使用原生三角求解。保留原始因子并额外存储紧凑系数和索引。
- `blocks.py` 只接受这里的三块乘法加流体 LOWER 配置。核对每步牛顿修正、每次迭代的四个子解及事件自耗时之和。所有 `*_mean_s` 是进程累计时间的平均值，包含通信等待。速度与压力已计入流体，流体、结构和网格已计入 PCApply。外层 FGMRES 除 PCApply 外还包括正交化、矩阵乘和其他操作。各阶段最大进程时间不可直接相加。

固定一步的子块投影对照使用共同的紧凑传递和 GMRES 预分配，关闭整体历史。原来的子块 PREONLY 无法使用非零初猜。下列命令测试 ALE 的 Fischer 模型 1，最多保留四个方向。可换成 `--recycle-block solid` 或 `--inner-step richardson`。单步预算仅作用于外层灵活 GMRES 内部的一次近似逆，仍需通过未预条件原方程的残差门槛。

```bash
printf '%s\n' '-pc_trace_compact true' '-ksp_gmres_preallocate true' > build/compact.opts
python3 "$d/run.py" 34 "$exe" build/34/metric.json build/34/parts64 build/recycle34 \
  --steps 14 --ranks 64 --history 0 --overlap 2 --tuning build/compact.opts \
  --recycle-block mesh --inner-step gmres --block-trace
```

对子块投影做消融时，将 `-fieldsplit_mesh_ksp_type gmres`、`-fieldsplit_mesh_ksp_max_it 1`、`-fieldsplit_mesh_ksp_norm_type none` 和 `-fieldsplit_mesh_ksp_convergence_test skip` 各写一行追加到新的紧凑配置副本，去掉 `--recycle-block` 和 `--inner-step`。这样只关闭局部历史，保留相同的一步内层求解。压力块使用用户指定的 Schur 近似，要求 PREONLY，本试验未切换压力 KSP。

## 通信、批量投影和分块传递试验

本轮从 `6debe7d` 的 H4 配置出发，对照使用 `34-blocks.opts`、`257-blocks.opts`。分别用 `34-ca.opts`、`257-ca.opts` 作为 `--tuning` 即可复现实测推荐组合。它们包含需要保留的 blocks 设置，均叠加在同网格原始 `.opts` 上。使用同一分区、独立目录，每条命令单独占用节点。

| 输入 | 推荐配置 | 压力 BoomerAMG | ALE | 100 步整体均值 |
| --- | --- | --- | --- | ---: |
| 336,428 单元 | 64 进程，`34-ca.opts` | 关闭 CF 松弛排序，最粗层大小上限 32 | ASM + ICC(1) | 36.60 s |
| 2,575,978 单元 | 128 进程，`257-ca.opts` | 关闭 CF 松弛排序，激进粗化 3 层 | 三分量 AMG，激进粗化 2 层 | 346.34 s |

这两套配置均保留普通 FGMRES、H4 和每进程一个线程。目标是缩短相同精度要求下的百步总时间。流水线和 ICC 层调度可单独试验，当前两套配置均未启用。数据、误差和逐轮波动见[试验记录](../../../website/drafts/fsi-communication-kernels.md)。

```bash
d=benchmarks/kernels/fsi_server
python3 "$d/run.py" 34 "$exe" build/34/metric.json build/34/parts64 build/ca34 \
  --steps 100 --ranks 64 --history 4 --retain --overlap 2 --reuse 12 --block-trace --tuning "$d/34-ca.opts"
python3 "$d/run.py" 257 "$exe" build/257/metric.json build/257/parts128 build/ca257 \
  --steps 100 --ranks 128 --history 4 --retain --overlap 1 --reuse 12 --block-trace --tuning "$d/257-ca.opts"
python3 "$d/blocks.py" build/ca34 build/ca257 --steps-csv build/ca-steps.csv > build/ca-times.csv
```

若两套基线目录分别为 `build/base34` 和 `build/base257`，核对 100 步的出口时程和末步完整场可执行

```bash
python3 "$d/compare_fields.py" build/base34 build/ca34 --ranks 64 --steps 100 --interval 100 > build/check34.json
python3 "$d/compare_fields.py" build/base257 build/ca257 --ranks 128 --steps 100 --interval 100 > build/check257.json
```

下列开关可分开在各网格的调参文件副本中设置。所有新算法默认关闭。

| 选项 | 语义与边界 |
| --- | --- |
| `-ksp_type pipefgmres` | 在真残差校验下允许流水线 FGMRES 使用 H4。使用右预条件，保持未预条件残差范数。可用 `-ksp_pipefgmres_shift` 指定偏移量，默认 1。外层 `-nonlinear_krylov_deflation` 仍要求普通 FGMRES。 |
| `-nonlinear_krylov_spmm true` | 在批量预测下，四个已填满的方向共同读取当次 CPU AIJ 数值，用一次 PetscSF 广播发送四列远程分量。列数或布局不符就回到逐列 MatMult。 |
| `-nonlinear_krylov_gram true` | 在批量预测下，将方向像与右端项的 Gram 内积合并归约。对角归一化后求解小型 Cholesky 系统。退化、非有限或验证不改善则回退到两遍正交化。最终仍要独立核对原方程真残差。 |
| `-pc_trace_sparse true` | 要求紧凑 nodal_trace。在每次预条件器刷新时精确检查 ALE 行与流体列间的耦合。零块可直接读结构解，出现非零则恢复完整乘法。 |
| `-eon_icc_threads N` | 对所有使用 eon_icc 的局部因子启用并行层调度。线程数大于 1 需要 OpenMP，且 MPI 线程等级至少为 `MPI_THREAD_FUNNELED`。可用 `-eon_icc_report true` 在诊断轮核对线程组、层数及与原生回代的偏差。 |

`run.py --icc-threads 2` 为每个进程保留两个物理核，适合 64 进程、128 核的节点。也可使用 32 进程、每进程 4 核。128 进程占满物理核时每进程只用一个线程。BLAS 和单元装配在这些实验中仍为单线程。多线程会增加转置存储和层间同步，应按实际因子宽度复测。

开启求解报告时，`krylov_spmm_calls` 只计真正融合的四列乘法，`krylov_gram_batches` 和 `krylov_gram_fallbacks` 分别记录 Gram 批次和回退数。流水线每个周期需要预先应用预条件器，因此 `blocks.py` 按实测 `outer_pc_calls` 核对子块调用次数，分别保留外层迭代与预条件器工作量。

## 外层 FGMRES、整体切线乘法和 NUMA

双路 EPYC 7763 单节点的百步生产复测中，默认绑核、H4 和复用间隔 12，配合单步分块 Arnoldi 与打包切线乘法的平均用时最短。两种网格均保留固定重启上限与直接范数。显式启用 `-eon_outer true` 和 `-eon_outer_spmv true` 才走此路径。

| 单元数 | 进程 | 结构重叠 | Restart | 推荐配置 | 原版 → 推荐的整体均值 | 峰值 RSS 均值 |
| ---: | ---: | ---: | ---: | --- | ---: | ---: |
| 336,428 | 64 | 2 | 90 | `34-outer.opts` | 36.470 → 34.651 s，3 轮 | 5.936 → 6.041 GiB |
| 2,575,978 | 128 | 1 | 64 | `257-outer.opts` | 345.275 → 338.602 s，2 轮 | 33.946 → 35.054 GiB |

[外层操作试验](../../../website/drafts/fsi-outer-arnoldi.md)中的 `34-outer.opts` 和 `257-outer.opts` 包含对应的 `-ca.opts` 设置。生产配置不启用分块或外层诊断。先按上文准备输入、按进程数生成分区，运行时将补充配置作为 `--tuning` 叠加到原始 `34.opts` 或 `257.opts` 上。下例在单节点复现两组带计时的对照，每次运行都需要独占计算资源和独立的输出目录。

```bash
d=benchmarks/kernels/fsi_server
exe=$PWD/build/zen3/eonsim
for size in 34 257; do
  if [ "$size" = 34 ]; then np=64; ov=2; else np=128; ov=1; fi
  input=("build/$size/metric.json" "build/$size/parts$np")
  flags=(--steps 100 --ranks "$np" --history 4 --retain --overlap "$ov" --reuse 12)
  for profile in ca outer; do
    tuned="build/$size-$profile-trace.opts"
    cp "$d/$size-$profile.opts" "$tuned"
    echo '-pc_outer_trace true' >> "$tuned"
    if [ "$profile" = outer ]; then echo '-eon_outer_report true' >> "$tuned"; fi
    python3 "$d/run.py" "$size" "$exe" "${input[@]}" "build/$size-$profile-run" \
      "${flags[@]}" --block-trace --tuning "$tuned"
  done
  python3 "$d/blocks.py" "build/$size-ca-run" "build/$size-outer-run" \
    --steps-csv "build/$size-steps.csv" > "build/$size-outer.csv"
  python3 "$d/compare_fields.py" "build/$size-ca-run" "build/$size-outer-run" \
    --ranks "$np" --steps 100 --interval 100 > "build/$size-outer-errors.json"
done
```

生产计时直接使用 `--tuning "$d/$size-outer.opts"`，移除 `--block-trace` 和上面两项诊断，调用 `summarize.py`。原始精度参照使用提交 `6f1f94a`、同分区和对应的 `-ca.opts`，不添加外层诊断。两种网格的 100 步分别覆盖 0.2 和 0.0125 秒。

| 设置 | 行为和限制 |
| --- | --- |
| `-pc_outer_trace true` | 配合 `--block-trace` 记录 KSPSolve 内 PCApply 以外的操作，支持原生对照。 `outer_traced=0` 时缺少细分数据，不能把占位值当作实测耗时。 |
| `-eon_outer true` | 启用分块 Arnoldi，保留原 FGMRES 的右预条件、实际预条件方向及原方程残差验收。需 PETSc 3.23+ 实双精度和 KSP 实现头文件、组装矩阵、无对角缩放及 2 至 512 的重启上限。 |
| `-eon_outer_spmv true` | 用当前切线的 AIJ 数据打包连续行并重叠远程向量通信。不支持的布局回退到原矩阵乘法。附加 `-eon_outer_trim true` 时，每次刷新重新剔除完全为零的列项。 |
| `-eon_outer_single true` | 单步延迟归一化，近相关时回退到再正交与直接范数。与两步、四步模式互斥。 |
| `-eon_outer_batch 2` 或 `4` | 通信规避实验，按实际 PC 次数占用迭代预算，在面板边界检查收敛。可加 `-eon_outer_block_qr true`，增加一次归约并再正交。默认单步。 |
| `-eon_outer_adaptive true` | 在 `-ksp_gmres_restart` 上限内按前次周期调整，仍预分配上限所需的空间。 |
| `-eon_outer_report true` | 输出 `outer_cycle`，其中 used 为本周期 PC 调用数，retained 为参与解重建的列数，projection_batches 和 fallback 在每次线性求解内累计。 |
| `--placement local`、`compact`、`spread` | 双 NUMA 域 Open MPI 试验，需 numactl 和每秩一核。local 仅请求本地页分配，后两者另请求每域各半进程及连续或交错编号。默认不附加内存策略。 |

原生内积和范数已包含内部通信，比较时应将 `outer_dot_mean_s`、`outer_norm_mean_s` 和 `outer_reduce_mean_s` 合计。整体切线乘法包括外层内部的残差检验。解重建和基向量写入计入更新。剩余时间包括工作区准备、矩阵打包、Hessenberg 与旋转等。各子项按秩求均值，和最大秩的阶段时间分别报告。所有扩展选项均默认关闭，移除 `-eon_outer` 时要同时去掉对应的扩展参数。

## ALE 层计时、结构响应和打包复用

按上节准备两个输入和相应分区。在同一节点分开跑诊断与关闭跟踪的百步复测。基线可执行文件从 `ecc1882` 构建，候选从当前版本构建。输出目录每次使用新路径。算例使用磁盘，`--retain` 保留双域末场，存储需求见前文。

```bash
d=benchmarks/kernels/fsi_server
for s in 34 257; do
  np=128
  ov=1
  if [ "$s" = 34 ]; then np=64; ov=2; fi
  common=(--steps 100 --ranks "$np" --history 4 --retain --overlap "$ov" --reuse 12)
  for cfg in outer interface; do
    exe="$NEW_EXE"
    if [ "$cfg" = outer ]; then exe="$BASE_EXE"; fi
    a=("build/$s/metric.json" "build/$s/parts$np")
    opts="$d/$s-$cfg.opts"
    run="build/$s-$cfg-case"
    python3 "$d/run.py" "$s" "$exe" "${a[@]}" "$run" "${common[@]}" --tuning "$opts"
    cp "$opts" "$run.opts"
    printf '\n-pc_outer_trace true\n-eon_outer_report true\n' >> "$run.opts"
    python3 "$d/run.py" "$s" "$exe" "${a[@]}" "$run-trace" "${common[@]}" --block-trace --tuning "$run.opts"
  done
  python3 "$d/blocks.py" "build/$s-outer-case-trace" "build/$s-interface-case-trace" --steps-csv "build/$s-detail.csv"
  python3 "$d/compare_fields.py" "build/$s-outer-case" "build/$s-interface-case" --ranks "$np" --steps 100 --interval 100
done
```

下表选项供单项对照，除推荐文件显式启用的项外，无须添加。相同 MPI 作业中所有秩使用相同选项。不可把写出矩阵、测量探针或打开分层剖析的额外耗时计入生产排名。

| 选项 | 范围 |
| --- | --- |
| `-eon_icc_tiles true` | 单线程 eon_icc 的三行公共列按四列打包，保留尾项及索引不一致路径。可用 `-eon_icc_report true` 查看命中块数与试向量误差。 |
| `-eon_outer_reuse true` | 配合 `-eon_outer_spmv true`，结构和数值状态均通过集体检查时跳过数值打包，初始或重启的残差也可用打包乘法。最终验收保持原矩阵。 |
| `-pc_trace_direct true` | 紧凑下三角预条件器按本地所有权偏移收集、写回向量。 |
| `-pc_trace_pack true` | 打包矩形耦合乘法，使用额外存储，不支持时回到 PETSc。 |
| `-pc_trace_response impedance -pc_trace_impedance 0.08` | 界面逆除以正阻抗倍率，示例值依赖尺度。 |
| `-pc_trace_response coarse` | 由常量压力激励训练单个全局结构响应，刷新时重建低秩校正。 |
| `-pc_trace_response_report true` | 额外求解独立方向，核对 `reason`、`solve_rel` 及 `schur_rel`。默认辅助容差将从 1e−4 收紧到 1e−9，报告模式要求真相对残差至多 1e−8。 |
| `-pc_trace_solid_audit true -pc_trace_solid_view binary:solid.petsc` | 在独立试验的首次配置时导出结构块，另报转置差的相对 Frobenius 范数。 |

复现高精度探针时，在启用报告的选项文件末尾追加以下参数。关闭报告后仅做低秩计时，将第一行容差改为 1e−4。

```text
-trace_response_ksp_rtol 1e-9
-trace_response_ksp_max_it 300
-trace_response_ksp_gmres_restart 90
-trace_response_pc_type asm
-trace_response_pc_asm_overlap 2
-trace_response_sub_ksp_type preonly
-trace_response_sub_pc_type icc
-trace_response_sub_pc_factor_levels 3
-trace_response_sub_pc_factor_mat_ordering_type rcm
```

分层测量用单独的 Linux 构建目录，配置时加 `-DEONSIM_PROFILE_ALE=ON`。要求单线程 CPU、实数、动态链接的 hypre 2.32.0、可用内部头文件和可拦截的动态符号。只在三分量 BoomerAMG 唯一对应 ALE 时使用。按上面的诊断命令运行 257 万算例，取 `blocks.py` 报告的 `ale_pc_calls` 作为 `cycles`，再执行 `python3 "$d/ale_levels.py" "$run-trace" --ranks 128 --cycles "$cycles"`。循环次数或层次校验不符时丢弃本次读数。Waitall 和 Allgatherv 嵌套在分层操作中。

结构独立试验需要同一套带 MUMPS 的 PETSc。除了二进制矩阵，再用完全相同的初始状态、分区和秩数，将 `-pc_trace_solid_view` 的值换为 `ascii:solid.detail:ascii_info_detail`，获取各秩行数。重载二进制矩阵时用 `-ownership` 保留原所有权，否则 PETSc 会重新分配。本试验要求行数文件按秩排序，每行一个非负整数，元素个数与秩数相同。34 万改用 64 进程和 `ppr:4:l3cache`。

```bash
mpicxx -std=c++17 -O3 "$d/solid_cost.cpp" $(pkg-config --cflags --libs PETSc) -o build/solid_cost
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
awk '/ Local rows / { if ($1 != "[" (k+0) "]") exit 1; print $4; k++ }' solid.detail > counts.txt
mpirun -np 128 --map-by core --bind-to core build/solid_cost -matrix solid.petsc -ownership counts.txt \
  -repeats 40 -sub_schurs_mat_mumps_icntl_14 240 -show_pc -options_left
```

`solid_cost` 测量原结构块 S 的 ASM 和对称正定代理 P 上的两种 PC。独立重复同一个确定性右端的单次校正。需同时检查 P 对 S 的偏差、局部正定性修补、在 S 上的残差、建立和应用成本。该程序未接入 FSI 求解循环。详细结果见[试验记录](../../../website/drafts/fsi-ale-interface.md)。

## 自适应界面响应和冻结校正

以当前目录中的 `34-interface.opts` 和 `257-interface.opts` 为固定阻抗基线。新路径仅在物理分块的 nodal_trace 模式下启用，使用同一物理 FSI 方程。每个算例需要原始网格、初值和对应分区，输出使用独立目录。下列示例复现 257 万单元温和分区试验。34 万改用 64 秩、重叠 2 和 `34-adaptive.opts`，该文件采用混频训练。两个文件的倍率都是拟合前的先验。

```bash
d=benchmarks/kernels/fsi_server
s=257
n=128
overlap=1
args=("$s" "$NEW_EXE" "build/$s/metric.json" "build/$s/parts$n")
flags=(--ranks "$n" --history 4 --retain --overlap "$overlap" --steps 100 --reuse 12)
opts="$d/$s-adaptive.opts"
python3 "$d/run.py" "${args[@]}" "build/$s-fit" "${flags[@]}" --tuning "$opts"

# Use a separate output directory for pressure reference solves.
cp "$opts" "build/$s-sample.opts"
printf '\n-pc_trace_response_report true\n-pc_trace_spectrum 8\n' >> "build/$s-sample.opts"
python3 "$d/run.py" "${args[@]}" "build/$s-sample" "${flags[@]}" --block-trace --tuning "build/$s-sample.opts"
python3 "$d/trace_samples.py" "build/$s-sample/run.log" "build/$s-diagnostics"
```

以下命令对应百步生产复测中各网格的最低均值，以及 257 万单元内存较低的近似同速配置。沿用前面的 `d` 和 `NEW_EXE`，另将 `BASE_EXE` 设为 #212 基线可执行文件，按各自网格绑定 MPI 秩。两套旧程序基线均使用对应的 `*-interface.opts` 和复用上限 12。

```bash
python3 "$d/run.py" 34 "$BASE_EXE" build/34/metric.json build/34/parts64 build/34-fixed12 \
  --ranks 64 --history 4 --retain --overlap 2 --steps 100 --reuse 12 --tuning "$d/34-interface.opts"
python3 "$d/run.py" 257 "$NEW_EXE" build/257/metric.json build/257/parts128 build/257-fit240 \
  --ranks 128 --history 4 --retain --overlap 1 --steps 100 --reuse 240 --tuning "$d/257-adaptive.opts"
python3 "$d/run.py" 257 "$NEW_EXE" build/257/metric.json build/257/parts128 build/257-fixed48 \
  --ranks 128 --history 4 --retain --overlap 1 --steps 100 --reuse 48 --tuning "$d/257-interface.opts"
```

- `--reuse` 同时控制 PC 最大复用次数和探测间隔，默认 12。更长复用只是上限，实际重建还取决于自适应判断。与界面模型的重训代数分开。使用 `--history 0` 并去掉 `--retain` 可作无 H4 对照。
- `-pc_trace_response adaptive` 启用有界拟合。`-pc_trace_response subspace` 启用多向量 Woodbury 更新。附加 `-pc_trace_fit true` 同时训练阻抗。两套 `*-trace-pod.opts` 演示三分区、法切向和四列取秩二的组合。
- `-pc_trace_samples` 为 1 至 12 的训练列数。`-pc_trace_rank` 为子空间保留列数，至多为样本数，秩亏时自动截断。`-pc_trace_rough` 指末尾几列改用确定性高频正弦载荷，至少保留常量方向。固定分区做对照，不能假设压力编号在重分区后不变。
- `-pc_trace_regions` 为 1 至 4，按界面最长参考轴等分。多分区需要有效参考坐标。`-pc_trace_directional true` 按常量压力诱导的近似法向和切向对响应分量分开处理。编号 2r 和 2r+1 分别对应区域 r 的法向和切向。它们不代表材料分区。
- `-pc_trace_blend` 是拟合增益相对先验的混合权重，范围 0 至 1。`-pc_trace_ridge` 为正则化比例，默认 0.01。`-pc_trace_bound` 为相对先验的增益倍率上下界参数，默认 4。
- `-pc_trace_period 0` 在首次拟合后冻结。正数表示每隔指定次数的 PC 数值刷新重训。`-pc_trace_history true` 要求正周期、至少两列且不使用高频训练，保留上代第一个压力右端用于核验，后续右端供训练。每次刷新均按当前矩阵重新建立压力投影。
- 对照固定倍率时，在 `*-interface.opts` 副本中追加与拟合配置相同的 `-trace_response_*` 结构求解选项，再追加上述报告选项。`-pc_trace_spectrum 1` 用于低成本跟踪，8 用于采样谱。参考解通过独立真残差门槛，训练解仍用显式设置的容差。完整误差轮不进入生产排名。
- 逐步计时使用本节以外的独立输出目录，按前文开启 `--block-trace`、`-pc_outer_trace true` 和 `-eon_outer_report true`。生产计时关闭全部诊断。使用 `blocks.py`、`compare_fields.py` 和 `summarize.py` 做同分区对照。见[结果及适用范围](../../../website/drafts/fsi-adaptive-trace.md)。

## 真实压力历史、按需重训和复用期误差

200 步生产复测的最低均值配置如下。大网格若要在保留更多刷新机会的同时接近最低均值，可把复用上限和探测间隔共同改为 240。大网格选项文件中的 `agg_nl 1` 指一层激进粗化，V 循环仍为四层。默认参数保持原状。

```bash
d=benchmarks/kernels/fsi_server
python3 "$d/run.py" 34 "$NEW_EXE" build/34/metric.json build/34/parts64 build/34-drift12 \
  --ranks 64 --history 4 --retain --overlap 2 --steps 200 --reuse 12 --tuning "$d/34-drift.opts"
python3 "$d/run.py" 257 "$NEW_EXE" build/257/metric.json build/257/parts128 build/257-drift480 \
  --ranks 128 --history 4 --retain --overlap 1 --steps 200 --reuse 480 --tuning "$d/257-drift.opts"
```

本节比较 #213 的两个获选配置与新内核。34 万取 `34-interface.opts`、64 秩、结构重叠 2、复用 12。257 万取 `257-adaptive.opts`、128 秩、重叠 1、复用 240。保留 H4。下列历史试验使用 257 万复用 48，增加可观察的数值代数。用独立输出目录重复，不要把诊断轮计入生产用时。

```bash
d=benchmarks/kernels/fsi_server
s=257
flags=(--history 4 --retain --ranks 128 --overlap 1 --steps 200 --reuse 48)
args=("$s" "$NEW_EXE" "build/$s/metric.json" "build/$s/parts128")
python3 "$d/run.py" "${args[@]}" "build/$s-history" "${flags[@]}" --tuning "$d/$s-history.opts"

# Measure the retained matrix against the current tangent every 17 corrections.
cp "$d/$s-history.opts" "build/$s-monitor.opts"
printf '\n-pc_trace_audit_interval 17\n-pc_trace_adapt_report true\n' >> "build/$s-monitor.opts"
printf '%s\n' '-pc_outer_trace true' '-eon_outer_report true' >> "build/$s-monitor.opts"
python3 "$d/run.py" "${args[@]}" "build/$s-monitor" "${flags[@]}" --block-trace --tuning "build/$s-monitor.opts"
python3 "$d/trace_samples.py" "build/$s-monitor/run.log" "build/$s-trace-csv"
python3 -B -m unittest discover -s "$d" -p test_inner.py
```

- `-pc_trace_energy` 取 0 固定秩。正值不超过 1，按真实训练载荷的压力误差能量选取 POD 模态，`-pc_trace_rank` 为上限。无可用历史时按奇异值平方排序。实际覆盖率可能受秩上限限制。
- `-pc_trace_drift` 取 0 保留周期重训。正值不超过 1，要求历史开启，在每个指定检查代用最近收集的训练载荷计算对旧训练空间的投影遗漏。首次有历史时重训，后续超过阈值才重训。检查间隔 `-pc_trace_period` 按 PC 数值代计。对比固定秩二、每代重训时同时设 energy 和 drift 为 0，rank 为 2。
- `-pc_trace_adapt_report true` 输出 `trace_adapt`。每代记录检查、重训、有效历史列数、漂移、加权状态、秩与能量。没有重训时，能量与加权状态沿用上次训练。每代的第一个压力基准右端留作验证，后续右端用于训练。
- `-pc_trace_audit_interval N` 为 0 时关闭。正值按受约束的牛顿切线计数，从 1 开始，每 N 次采样。当前支持组装切线的 physics / nodal_trace（不与 coarse 或压力投影合用）。独立存储和求解参考问题，输出 `trace_drift`。固定倍率对照也要复制对应历史配置的 `-trace_response_*` 结构辅助求解参数。age 为当前数值代已复用的修正次数。interface_schur_rel 只比较界面项，schur_rel 还包括压力和速度节点项，分母相同。载荷过小、首个时刻无历史或右端将用于训练时会缺测。诊断对收敛的结构参考解复核真残差，计时包含额外开销。
- `-eon_outer_stream true` 启用连续列段读取和重复系数共享，需配合现有 `-eon_outer true -eon_outer_spmv true`，与 `-eon_outer_trim true` 互斥。保留 `-eon_outer_reuse true`。
- `-eon_icc_compact true` 在允许的紧凑三分量局部因子上启用单线程求解。保留 `-eon_icc_tiles true`。`-eon_icc_stream true` 可单独对照补齐尾段，两者同时设置时优先紧凑布局。核实实际路径时临时加 `-eon_icc_report true`。生产计时关闭诊断。

见[原理与 200 步对照](../../../website/drafts/fsi-pressure-refresh.md)。

## 多步内层和冻结谐 Ritz 子空间

以 `34.opts` 叠加 `34-blocks.opts`、`257.opts` 叠加 `257-blocks.opts` 为本轮 H4 对照。下例仅指定新子块选项，仍由右预条件外层 FGMRES 和原方程真残差决定是否接受修正。每次启动写到新目录。两套固定分区均使用单线程计算。

```bash
d=benchmarks/kernels/fsi_server
python3 "$d/run.py" 34 "$exe" build/34/metric.json build/34/parts64 build/ale-seed \
  --tuning "$d/34-blocks.opts" --steps 100 --ranks 64 --overlap 2 --reuse 12 \
  --history 4 --retain --block-trace --ale-inner seed:1:3
python3 "$d/run.py" 257 "$exe" build/257/metric.json build/257/parts128 build/solid-seed \
  --tuning "$d/257-blocks.opts" --steps 100 --ranks 128 --overlap 1 --reuse 12 \
  --history 4 --retain --block-trace --solid-inner seed:1:3
python3 "$d/blocks.py" build/ale-seed build/solid-seed --steps-csv build/inner-steps.csv
python3 -B -m unittest discover -s "$d" -p test_inner.py
```

去掉两个子块开关得到 H4 对照。用 `--history 0` 替换 `--history 4 --retain` 可关闭外层历史。两个子块可分别选择以下方式，同一块不能同时指定 Fischer 初猜。压力 Schur 仍用 PREONLY。

| 子块参数 | 含义 |
| --- | --- |
| `gmres:2` 或 `fgmres:2` | 每个右端项最多两步，使用现有的块预条件器 |
| `hpddm:3` | HPDDM 灵活 GMRES，无回收 |
| `gcrodr:3:1` | HPDDM 灵活 GCRO-DR，每次最多 3 步，保留 1 个方向，目标 SM |
| `frozen:2:4` | 对本代最早 4 次普通预条件器输出做成对正交化，最多保留 2 个谐 Ritz 方向 |
| `fused:2:4` | 预计算线性基算子对粗向量像的作用，重叠投影归约和物理预条件器 |
| `seed:1:3` | 每次数值刷新后以两个非微小右端项训练最多 3 步的 GCRO-DR，取回至多 1 列，随后冻结并融合 |

内层预算为上限，内层相对容差 1e−12，允许精确收敛时提前结束。达到预算按一次近似逆处理，外层线性和非线性精度门槛保持原值。HPDDM 路径需要启用对应 PETSc 组件。短测可附加 `--inspect-pc` 核对 HPDDM 回收空间和 SM 目标，日志开销会影响计时。仅筛选时才用 `--screen-only`，保留日志和时程，自动清理该次运行的临时可视化文件，不能据此比较末步场。

冻结选项仅用于 PETSc 3.23+ 实双精度、紧凑 nodal_trace 和外层 FGMRES。子块前缀为 `-fieldsplit_solid_` 或 `-fieldsplit_mesh_`，选项为 `frozen_ritz k`、`frozen_samples m`、`frozen_fused true` 和 `frozen_gcrodr true`。默认关闭。启用时 1 ≤ k ≤ 8，k ≤ m ≤ 16。GCRO-DR 训练要求 PREONLY 子块、k < m、全局行数大于 m、每秩至少 k 行。融合版限 NONE、ASM 下 PREONLY + ICC 或受支持的单个 BoomerAMG V 循环。普通版也可组合 GMRES / FGMRES，在下次子求解开始时启用已冻结的校正。

`-pc_frozen_report true` 在建立时记录样本预算、独立列和有效列，`projections` 是截至该次建立的累计次数。`blocks.py` 单独列出结构与 ALE 的子 KSP 迭代数、底层 PCApply 次数、训练调用数及训练迭代数。PREONLY 的一次调用记为一次子迭代。训练已经计入所属子块时间。计数来自各进程嵌套事件，不用预算乘以外层迭代数推算。

## 仅用于复现实验的正交化

`experimental/callback.patch` 和 `experimental/fused_cgs.cpp` 依赖 PETSc 3.23.7 的 FGMRES 内部结构，限该版实双精度 CPU、单遍经典 Gram–Schmidt 和不超过 128 的重启长度。只在独立源码副本中应用补丁，编译器需能找到 PETSc 源码树的私有头文件。运行时显式加入 `-eon_simd_cgs true` 和 `-log_view :profile.txt`，核对 `EONFusedCGS` 事件。两个生产配置均沿用 PETSc 原生正交化。

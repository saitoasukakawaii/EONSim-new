# 双域 FSI 单节点复现实验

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

## 仅用于复现实验的正交化

`experimental/callback.patch` 和 `experimental/fused_cgs.cpp` 依赖 PETSc 3.23.7 的 FGMRES 内部结构，限该版实双精度 CPU、单遍经典 Gram–Schmidt 和不超过 128 的重启长度。只在独立源码副本中应用补丁，编译器需能找到 PETSc 源码树的私有头文件。运行时显式加入 `-eon_simd_cgs true` 和 `-log_view :profile.txt`，核对 `EONFusedCGS` 事件。两个生产配置均沿用 PETSc 原生正交化。

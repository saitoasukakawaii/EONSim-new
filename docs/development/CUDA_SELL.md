# GPU 稀疏矩阵存储与 SELL-C-σ

在已装配的 PETSc AIJ 求解中，`-eon_gpu_sell` 将设备稀疏矩阵乘法切换为 Sliced ELLPACK-C-σ。只加 `-eon_gpu` 时继续使用 CSR。两种格式共用 Krylov 求解器、全局行列编号、收敛条件与 PETSc 原方程复核。

## 运行示例

按 [CUDA 构建说明](CUDA_COMPUTE.md) 配置后，在仓库根目录运行以下命令。

```bash
cmake --build build/release-cuda -j 6 --target eonsim verify_gpu_sell verify_gpu_spmv
mkdir -p build/sell-demo
build/release-cuda/eonsim -case cases/fsi/elastic.yaml -stop_after 2 \
  -output build/sell-demo/elastic.vtu -log_format kv -linear_report -nonlinear_true_residual \
  -eon_gpu -eon_gpu_report -eon_gpu_sell -eon_gpu_sell_c 32 -eon_gpu_sell_sigma 256 \
  -fsi_coo -schur_pc -schur_local_ilu -schur_fsi_sweep -eon_gpu_schur -eon_gpu_schur_check
```

| 参数 | 取值与作用 |
|---|---|
| `-eon_gpu_sell` | 开启 SELL-C-σ，需要 `-eon_gpu` 和已装配的 AIJ。支持 CG 与 FGMRES |
| `-eon_gpu_sell_c` | 每片行数 \(C\)，默认 32，允许 1 至 256 |
| `-eon_gpu_sell_sigma` | 排序窗口 \(\sigma\)，默认 256，允许正的 32 位有符号整数。设为 1 保持行顺序 |
| `-eon_gpu_schur` | 按 [Schur 方案](CUDA_SCHUR.md) 在设备执行预条件。与 SELL 开关正交 |
| `-eon_gpu_schur_check` | 额外做一次稠密右端的 CPU 和 GPU 预条件对照。正式计时中关闭 |

切换回 CSR 时同时删除三个 SELL 选项。只有选择 SELL 才能提供切片与排序参数。各 MPI 进程的格式和参数必须一致。无矩阵的 Hex 部分装配没有 AIJ 行供转换，显式要求 SELL 会报错。

## 布局及算子

在每个 MPI 进程内，PETSc 的自有列块和远端列块独立处理。记原始行 \(r\) 的存储长度为 \(l_r\)，包括显式存储的零值。每 \(\sigma\) 个连续行内按 \(l_r\) 稳定降序排列，得到 \(r=\pi(i)\)。窗口末尾允许不足 \(\sigma\) 行，\(\sigma\) 不要求是 \(C\) 的倍数。

将排序后的行每 \(C\) 行切为一片。第 \(s\) 片宽度 \(w_s\) 为该片实际行的最大行长，片起点 \(o_s=C\sum_{k<s} w_k\)。对打包行 \(i\)，第 \(j\) 项的存储位置为

\[
s=\lfloor i/C\rfloor,\qquad o_s+(i\bmod C)+j C,\quad 0\le j<l_{\pi(i)}.
\]

片内相邻行在同一列位置连续存储。末片也补齐 \(C\) 行。主机打包时填充列号为 \(-1\)，数值为零。核函数只读取各行的有效条目。通常一个线程处理一个打包行。`C=16` 的完整乘法用一个 warp 的两个半 warp 分别读偶数和奇数位置，再将两部分相加。行内存储顺序保持不变，浮点求和次序可能不同。结果写入原行 \(y_{\pi(i)}\)，向量编号不变。远端列映射到原有 MPI 接收缓冲区，收到后按原行累加。

### 列索引的无损压缩

在排序和远端列重映射之后，逐片取有效列号的最小值 \(b_s\) 与最大值 \(e_s\)。若 \(e_s-b_s\le65535\)，该片可用 16 位无符号数存放每个列号与 \(b_s\) 的差。即使全局列号超过 65535，设备仍能准确恢复。跨度更大时保留 32 位绝对列号。一个稀疏块可以同时含有两种切片。

每片的描述符记录列数组的起点和基值，共 8 字节。若节省的字节数不足以抵消描述符开销，整个块沿用连续的 32 位列号。数值数组始终为双精度，物理矩阵的显式零也参与模式复用。压缩片的填充偏移为零，核函数不会读取它。

[Schur 的选行残差](../../src/algebra/linear/gpu_aij.hpp)使用两个块各自的 \(\pi^{-1}\) 定位同一个物理行，只写出当前 ALE 或结构所需的结果。速度与压力的矩形耦合块、各非粗层的 \(A\)、\(P\)、\(P^T\) 也使用所选格式。ILU 三角因子保持自身依赖次序，最粗层的小型稠密算子保持原有存储。主机上的 PETSc 矩阵不变，设备上每个块只保存选中的一种数值布局。

同一矩阵仅系数更新时复用切片、行序和列映射，按原 CSR 行起点重新打包数值。主机保留的重排索引规模与行数成正比。非零模式、矩阵身份或 MPI 远端列映射变化时重建。索引及补齐后的单块总槽数限制在 32 位有符号整数范围内，超限时报告错误。

## 看懂报告

`gpu_sparse` 按进程和本次求解输出。`format=csr` 对应默认路径，`format=sell_c_sigma` 对应切片路径。`c` 和 `sigma` 记录实际设置，`blocks` 只计含非零条目的本地稀疏块。

- `nnz` 为主算子的原始存储条目数，`slots` 含补齐。储存利用率为 \(\beta=\mathrm{nnz}/\mathrm{slots}\)，相对填充开销为 \(\mathrm{slots}/\mathrm{nnz}-1\)。空块单独跳过。
- `narrow_slots` 为使用 16 位偏移的槽数，包含该片填充。`column_bytes` 统计列号及其压缩描述符，不含数值数组、切片起点及行置换。若启用混合编码，单个非空块的列存储为 \(4\,\mathrm{slots}-2\,\mathrm{narrow\_slots}+8\lceil n/C\rceil\) 字节。未压缩时为 \(4\,\mathrm{slots}\) 字节。
- `permuted_rows` 为物理行号发生移动的条数，分别按自有列块和远端列块统计。`pc_` 前缀只汇总设备预条件内部矩阵，排除主算子、三角因子和稠密粗解。
- `gpu_solve buffer_bytes` 计入切片元数据、补齐项、Krylov 基和预条件器的显式设备缓冲。库和上下文内部开销另计。`gpu_solve operator=aij` 仍表示主机算子的来源。
- 完整进程耗时包含重排、数值更新、上传和输出。单次 SpMV 耗时只反映设备上复用同一稀疏图和系数时的乘法。两者应分别报告。

## 如何复核

```bash
ctest --test-dir build/release-cuda --no-tests=error -R '^gpu_(sell_layout|solver_contract|schur_contract)$' -V
build/release-cuda/verify_gpu_spmv -eon_gpu -eon_gpu_sell -eon_gpu_sell_c 16 -eon_gpu_sell_sigma 57
python3 tests/verify_gpu_schur.py --cuda --extended --sell --executable build/release-cuda/eonsim \
  --mpiexec mpiexec --work build/release-cuda/sell-extended
```

[布局测试](../../tests/verify_gpu_sell.cpp) 不依赖 CUDA。它枚举空行、尾片、不同窗口、重排与更新，并拒绝错误或溢出的输入。[设备测试](../../tests/verify_gpu_spmv.cpp) 在矩形矩阵上用 PETSc `MatMult` 独立核对完整乘积与选行残差，并复核图复用和仅系数更新。也可以用 `-matrix_file` 加载单进程 PETSc 二进制 AIJ。设备预热后，按批次交换 CSR 与 SELL 的先后顺序，计时区间内不复制主机向量。

矩形对照包括一张 `531 × 131072` 矩阵。除第 0 行外，各非空行的列号都在 65536 到 131071 之间。第 0 行自身跨度 65536，必须保留 32 位。这能在同一次乘法中检查最大可压缩跨度、首个不可压缩跨度、非零基值、空行和尾片。

[成对 FSI 基准](../../benchmarks/solvers/benchmark_gpu_fsi_sell.py) 复用此前 `--schur --keep-fields` 的网格和 CPU 参考解，并重新核对输入文件摘要。同一 CUDA 程序用相同的 FGMRES、预条件与流体装配设置运行两种格式。默认用主机体积分，`--gpu-assembly` 将两组都切换到设备体积分。每轮对照 CPU 的每步和终态全部场、边界与历史量，再对照本轮 CSR 输出。

```bash
python3 benchmarks/solvers/benchmark_gpu_fsi_sell.py --gpu build/release-cuda/eonsim \
  --reference build/bench-schur-1028 --work build/sell-1028 --rounds 4 --sell 32 256 --keep-fields
```

实现见 [主机布局](../../src/algebra/linear/gpu_sell_layout.hpp)、[AIJ 接入](../../src/algebra/linear/gpu_aij.hpp)与 [CUDA 核](../../src/algebra/linear/gpu_sell.cu)。格式与排序窗口的定义参见 Kreutzer 等人的[论文](https://doi.org/10.1137/130930352)，[公开稿第 3.3、3.4 节及图 3.2](https://arxiv.org/pdf/1307.6209#page=9)。参数和性能结论以本项目实测为准。

## 在真实 FSI 矩阵上复现

先按 [Schur 基准](CUDA_SCHUR.md#大网格实验)生成 `build/bench-schur-1028` 并保留两步参考场。用同一个算例导出首个时间步的矩阵。诊断单独运行，不计入进程耗时对照。

```bash
mkdir -p build/sell-probe
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
build/release-cuda/eonsim -case build/bench-schur-1028/svfsi_vms.json \
  -output build/sell-probe/one.vtu -vtu_format binary -stop_after 1 -log_format kv \
  -eon_gpu -eon_gpu_report -eon_gpu_sell -eon_gpu_schur -eon_gpu_schur_check \
  -fsi_coo -schur_pc -schur_local_ilu -schur_fsi_sweep -linear_report -nonlinear_true_residual \
  -ksp_type fgmres -ksp_gmres_restart 100 -ksp_max_it 1100 -ksp_rtol 1e-9 -ksp_atol 1e-13 \
  -ksp_monitor -fsi_step_timing -ksp_view_mat binary:build/sell-probe/one.petsc

for layout in '32 1' '8 128' '16 256' '32 256' '32 1024' '64 256' '32 4096'; do
    read -r c sigma <<< "$layout"
    build/release-cuda/verify_gpu_spmv -eon_gpu -eon_gpu_report -eon_gpu_sell \
      -eon_gpu_sell_c "$c" -eon_gpu_sell_sigma "$sigma" \
      -matrix_file build/sell-probe/one.petsc -pairs 8 -repeats 24
done
```

首步有两次 Newton 线性化，PETSc 顺序写入两个矩阵。`verify_gpu_spmv` 只读第一个，分别将 CPU 的 `MatMult` 与两种设备乘法对照，再核对按逆序选择约三分之二行的残差。每种格式预热 5 次，随后交替执行八对批次，每批 24 次。CUDA 事件对每批计时，除以 24 再取八批的中位数。基准中两个矩阵同时驻留，正式求解只需其中一个。

导出文件的两个算子都有 1,028,142 行、77,931,759 个条目，最短一行 9 项，最长 1,141 项。从原行长独立重排后，`C=32, σ=256` 均得到 84,240,480 个存储槽和 994,686 个移动行，和程序的 `gpu_sparse` 一致。对应 11 个预条件稀疏块合计 24,330,127 项、28,425,056 个槽。

按实际列号重新核对，主矩阵的 32,130 片中 30,212 片可用短偏移。79,867,296 个槽使用 16 位偏移，4,373,184 个槽保留 32 位。含描述符的主矩阵列存储由 336,961,920 降为 177,484,368 字节。11 个 Schur 稀疏块的 28,425,056 个槽在该次设置中均可用短偏移。求解器显式设备缓冲从未压缩 SELL 的 3,577,008,364 字节降到 3,360,891,108 字节。同规模 CSR 为 3,439,778,600 字节。默认布局下，压缩前后的首步全场和原始 CSV 历程逐项一致。

在这个有额外诊断的首步，两个系统分别迭代 735 和 262 次，Schur 应用相对误差分别为 `6.01e-16` 和 `1.34e-15`，四个分场中最大归一化误差为 `2.56e-15`。对比同一输入的 CPU 首步，22 组场的最大绝对差为 `1.245e-16`，历史量最大绝对差为 `1.03e-18`。见[设备预条件对照记录](../research/data/cuda-2026-12-27/sell_probes.csv)。

### 百万自由度首矩阵的乘法实测

同一张共享 RTX 4060 Ti，单进程双精度。主机、编译器和求解设置见 [Schur 实验](CUDA_SCHUR.md)。表内的 CSR 是紧邻该参数组合测得的基线。设备矩阵大小含显式索引、数值和乘法工作区，单位 MB 为 \(10^6\) 字节。CSR 为 941.43 MB。时间比是各自八批中位时间之比。大于 1 表示 SELL 更快。

| \(C\) | \(\sigma\) | 有效占比 | SELL 矩阵 MB | CSR ms | SELL ms | CSR / SELL | SELL 更快的批次对 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 1 | 74.06% | 1080.26 | 9.188 | 13.579 | 0.677 | 0/8 |
| 8 | 128 | 97.07% | 823.14 | 10.007 | 14.093 | 0.710 | 0/8 |
| 16 | 256 | 94.81% | 842.13 | 9.290 | 9.804 | 0.948 | 2/8 |
| 32 | 256 | 92.51% | 863.87 | 11.096 | 12.586 | 0.882 | 2/8 |
| 32 | 1024 | 94.67% | 842.93 | 9.895 | 10.657 | 0.928 | 2/8 |
| 32 | 4096 | 95.81% | 832.85 | 11.032 | 11.920 | 0.926 | 1/8 |
| 64 | 256 | 82.09% | 976.64 | 9.862 | 10.574 | 0.933 | 1/8 |

七种布局相对 PETSc 的完整乘法最大归一化无穷范数差为 `7.99e-16`，选行残差为 `5.56e-16`。从二进制列号和行长分别重建窗口、切片宽度、列跨度、压缩槽数和总设备字节，与每一项设备报告一致。详见[配对读数](../research/data/cuda-2026-12-27/spmv.csv)和[中位值](../research/data/cuda-2026-12-27/spmv_median.csv)。

`C=8、σ=128` 的填充最少，却没有最快的乘法。`C=16、σ=256` 的中位时间最接近其配对 CSR，仍多耗时 5.5%。不同参数组的 CSR 中位数从 9.19 到 11.10 ms，有共享负载波动。这个矩阵上的数据支持把压缩 SELL 作为显存和布局选项，不能据此声称其乘法普遍快于 cuSPARSE CSR。

# 213,390 自由度圆管的全矩阵 SpMV

[选项与适用范围](../../../development/FSI_VOLUME_ELEMENTS.md) · [技术草稿](../../../../website/drafts/fsi-compact-spmv.md) · [计时驱动](../../../../benchmarks/solvers/benchmark_fsi_hex8.py) · [预设](../../../../benchmarks/kernels/fsi_server/native-tube-spmv.opts)

2026-12-28。在同一台 i9-12900K 的 WSL2 Ubuntu 24.04 上运行，单机 8 个 MPI 进程，`--bind-to core`，OpenMP、OpenBLAS、MKL 各 1 线程。GCC 15.3，PETSc 3.23.7，Open MPI 5.0.8，Ninja Release，AVX2，`-ffp-contract=off`，OpenMP 和 VMS pack4 开启。两组各有 35,073 个节点。纯 Hex8 有 33,280 个单元，纯 Tet4 有 199,680 个单元。物理输入、各自分区摘要和求解器选项保存在数据的 `case`、`meshes` 和 `metadata`。

## 跨版本主对照

[主对照](main.json)在同一时段交替运行上一版和本次程序。`*-before` 使用[上一版原容差组](../fsi-hex8-blocks/preserve.json)的程序和 `native-tube-blocks.opts`，`*-spmv` 追加同一份 `native-tube-spmv.opts`。各预热一步，随后每次从静止计算四步，四轮正反序交替。

| 配置 | 迭代总数 | SpMV | 其中等待 | 耦合 | 装配 | 线性 | 完整步 | 第 2–4 步 | 四步墙钟 | RSS GiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Hex8 前版 | 147 | 0.7121 | 0.1695 | 0.2211 | 0.4592 | 1.7504 | 2.8425 | 2.4813 | 13.582 | 3.467 |
| Hex8 新版 | 147 | 0.5840 | 0.1255 | 0.2263 | 0.4707 | 1.6550 | 2.7492 | 2.4122 | 13.160 | 3.385 |
| Tet4 前版 | 167 | 0.4604 | 0.1057 | 0.1589 | 0.4642 | 1.2142 | 2.1093 | 1.9492 | 10.645 | 2.982 |
| Tet4 新版 | 167 | 0.4024 | 0.0911 | 0.1725 | 0.4986 | 1.2451 | 2.2684 | 2.0293 | 11.283 | 2.935 |

分项与完整步为秒/步，每轮取步均值，再取跨轮中位数。完整步含首步自检和每步输出，四步墙钟单位为秒，包含读入、初始化和 MPI 启停。各段分别取最慢进程，存在重叠，不能加总。RSS 为每 0.25 秒采样的进程树峰值再取中位数，可能重复计算共享页。

下表的比值先在同一轮内用四步总时长相除，再取中位数，因此与上表两列中位数之比略有差异。小于 1 表示分子耗时较少。

| 分子 / 分母 | SpMV | 耦合 | 线性 | 完整步 | 第 2–4 步 | 四步墙钟 |
|---|---:|---:|---:|---:|---:|---:|
| 新 Hex8 / 前版 Hex8 | 0.809 | 1.011 | 0.939 | 0.947 | 0.940 | 0.945 |
| 新 Tet4 / 前版 Tet4 | 0.856 | 1.048 | 1.002 | 1.071 | 1.075 | 1.044 |
| 新 Hex8 / 新 Tet4 | 1.463 | 1.368 | 1.353 | 1.215 | 1.159 | 1.174 |

新版 Hex8 与新版 Tet4 完整步的四个比值为 1.162、1.268、1.058、1.313。同批前版 Hex8 / 前版 Tet4 中位数为 1.294。Tet4 跨版本配对的完整步耗时增加 7.1%，SpMV 节时 14.4%，同期装配增加 3.4%，线性时间接近持平。各组运行波动明显，不能把完整步的所有差异归结于 SpMV。

## 访存与通信

| 新版 | 矩阵存储项 | 原列号 B | 压缩列号 B | 四步单向量乘法 | 系数原始 GB | 跳过全零 GB | 共享相同行 GB | 剩余 GB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Hex8 | 24,196,813 | 96,787,252 | 6,405,366 | 153 | 29.617 | 1.767 | 1.739 | 26.111 |
| Tet4 | 13,500,925 | 54,003,700 | 3,640,458 | 173 | 18.685 | 1.133 | 1.095 | 16.457 |

- 原列号与压缩列号只计额外乘法计划的列号数组，均为全局求和。两种网格在 8 进程的本地和远程两侧共 16 份均可用 16 位，`retained_index_bytes=0`。块描述符、行指针、向量和完整 PETSc AIJ 不在列号统计中。
- 按 `8 × nnz × calls` 计算四步的 FP64 系数逻辑字节，再扣去 `skipped_bytes` 和 `shared_bytes`。前者仅首步非零。后者按相同系数只需一份计算。实际指令、缓存行传输和内存控制器流量可能不同。该估算没有计入重新分类、索引解码与向量访存。
- Hex8 主对照每次 SpMV 用时从 18.62 降为 15.27 ms，Tet4 从 10.64 降为 9.30 ms。以原矩阵每次 `8 × nnz` 除以完整乘法用时，等效系数吞吐量分别从 10.40 增至 12.68 GB/s 和从 10.15 增至 11.61 GB/s。该量含通信时间，不能据此推断硬件带宽利用率。
- 新 Hex8 的本地计算、等待和远端计算各自最大进程的时间中位数分别为 0.4822、0.1255、0.0407 s/步。Tet4 为 0.3407、0.0911、0.0210 s/步。这里统计主矩阵乘法。预条件器配对通信计入另列的耦合时间。

## 同一程序的开关对照

[单项试验](isolated.json)在主对照后按相反顺序各跑一次，共两轮，不额外预热。

| Hex8 配置 | SpMV 秒/步 | 耦合秒/步 | 完整秒/步 | 配对完整步 / 两项关闭 |
|---|---:|---:|---:|---:|
| 两项关闭 `hex-blocks` | 0.7384 | 0.2334 | 2.9651 | 1.000 |
| 压缩和系数复用 `hex-index` | 0.5459 | 0.2115 | 2.6078 | 0.880 |
| 合并交换 `hex-halo` | 0.6581 | 0.1957 | 2.5624 | 0.866 |
| 两项开启 `hex-spmv` | 0.5222 | 0.2005 | 2.4923 | 0.841 |

仅启用压缩及复用时，配对 SpMV 节时 26.0%。在此基础上合并交换，耦合用时降低 5.2%，但未改动的装配用时也降低了 7.7%。主对照中耦合反而增加 1.1%。不能据两轮短测认定通信合并有稳定的净收益。两项可分别关闭。

[同构建复测](matched.json)独立预热后，调换两种拓扑的运行顺序，仅切换新增选项，正反交替四轮。下表中开启/关闭为同拓扑配对比值。

| 网格 | 关闭 SpMV 秒/步 | 开启 SpMV 秒/步 | SpMV 开启/关闭 | 关闭完整秒/步 | 开启完整秒/步 | 完整步开启/关闭 | 墙钟开启/关闭 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Hex8 | 0.6195 | 0.5376 | 0.818 | 2.4017 | 2.4473 | 0.976 | 1.016 |
| Tet4 | 0.4763 | 0.3444 | 0.720 | 2.1995 | 2.0228 | 0.914 | 0.952 |

Hex8 的 SpMV 四轮均加快。整步配对比为 1.031、0.921、0.872、1.108，中位数节时 2.4%，独立时间中位数和四步墙钟反而增加。Tet4 整步四轮均加快，中位数节时 8.6%，没有重现跨版本的回退。两组均开启时，Hex8 / Tet4 完整步配对中位数 1.204，四步墙钟 1.136。两批结果各自报告，未混合样本。

## 精度与复现

各组使用双精度，Newton 相对/绝对容差为 `1e-9` / `1e-12`，FGMRES(80) 真残量限为 `max(1e-13, 1e-9 × ||b||₂)`。沿用前三次修正预测、速度块 ILU、ALE 分量因子和压力近似。4 步的线性迭代序列始终为 Hex8 的 36、37、38、36 和 Tet4 的 40、41、44、42。每步两次 Newton 修正。主对照同拓扑新旧末态全场最大绝对差为 Hex8 `4.885e-15`、Tet4 `3.886e-15`，包含 ALE 加速度。对照阈值为 `2e-9`。两种离散之间没有做解的等价性假设。

[核验汇总](audit.json)保留每个配置的误差上界、逐轮计数和分项配对比。共 40 次正式四步运行和 320 次线性真残量验收，不计预热和筛选。按每条 `solver.log`、`tube.csv` 复查文件 SHA-256，核对程序、驱动和选项摘要。运行记录包含逐步数据和每轮同网格场差。原始日志、VTU 和可执行文件保留在本地构建目录，未纳入仓库。

本次基于 `80e77a6d2bc3770876f7caa900aa88450aed1157` 和未提交工作树，源码 SHA-256 为 `341c38da8bdbb4b7490d317a6a9f90a681e49297fa97853dccca16453a95052d`。程序摘要前缀为 `aec407c7`，前版为 `3e428892`。前版源码摘要见[前版记录](../fsi-hex8-blocks/preserve.json)。按[构建说明](../../../development/BUILD_AND_VALIDATION.md)准备启用 PETSc 的 Release 构建，在仓库根目录运行。`D` 使用新的输出目录。

```bash
B=build/fsi-vol
D="$B/spmv-replay"
export TMPDIR=/tmp OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMPI_MCA_rmaps_default_mapping_policy=slot OMPI_MCA_hwloc_base_binding_policy=none
cmake --build "$B" --target eonsim verify_nest_simd verify_bipn_product -j 10
ctest --test-dir "$B" --output-on-failure -R '^(nest_simd|bipn_product_mpi[124])$'
python3 tests/verify_fsi_volumes.py --executable "$B/eonsim" \
  --mpiexec "$PETSC_DIR/bin/mpiexec" --work "$D/verify" --threads 2 --kinds hybrid
driver=benchmarks/solvers/benchmark_fsi_hex8.py
inputs="$B/m5-study/inputs"
study_spmv() {
  local name=$1
  shift
  python3 -u "$driver" --exe "$B/eonsim" --inputs "$inputs" --reuse-inputs \
    --out "$D/$name" "$@"
}
study_spmv main --previous "$B/spmv/prior" --repeat 4 --only hex-before hex-spmv tet-spmv tet-before
study_spmv isolated --warmup 0 --repeat 2 --only hex-blocks hex-index hex-spmv hex-halo
study_spmv matched --repeat 4 --only tet-blocks tet-spmv hex-spmv hex-blocks
```

`main` 依赖保留的前版程序。没有前版程序时可直接运行 `matched` 和 `isolated`。首次生成网格与分区时，使用新输入目录并在首次完整两拓扑运行中去掉 `--reuse-inputs`。每次运行的 `results.json` 对应本目录同名批次。可用[场差工具](../../../../benchmarks/solvers/compare_fsi_volume_fields.py)单独复核 `$D/批次/run-轮次/标签` 下的两个同网格结果。

这里覆盖单机 CPU 启动段，步长 0.002，末时刻 0.008，入口启动时间 0.01。第 2–4 步仍处于启动期。没有测完整周期、多机、GPU、不同 MPI 绑定和硬件性能计数器。

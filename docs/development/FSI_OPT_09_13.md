# FSI OPT-09～13 开发与验证

本轮从 PR #111 的合并提交 `3f8bfe9fc2b550f3c3197657c2bbaaa517e12367` 接续。开发分支先收到[分段计时](https://github.com/saitoasukakawaii/EONSim-new/commit/5e3d785405b031ce72a8a20a85c9af3c074543f8)、[代数层优化](https://github.com/saitoasukakawaii/EONSim-new/commit/3fe8bf7b06c41173841f228d1b30043a78178e8a)和[精确切线](https://github.com/saitoasukakawaii/EONSim-new/commit/102fe993b0095631f0fa75d12e4cf15cc6173f53)，随后补充对照试验、[回流分支和缓存计量修正](https://github.com/saitoasukakawaii/EONSim-new/commit/eb871c6bffb35f866cca83556624ddbaf80f84e8)及验证收据。[PR #112](https://github.com/saitoasukakawaii/EONSim-new/pull/112)

## 五项改动

| 编号 | 源码和使用方式 | 验证结果 |
|---|---|---|
| OPT-09 | FSI 驱动在已有 `-fsi_step_timing` 下记录准备、非线性求解、观测与提交、检查点、输出及报告。六个 rank 0 区间覆盖相邻接受步间隔，包括开始当前尝试前的耗时。关闭时不读取新增时钟，无新增 MPI 规约。配对驱动读取 PETSc 事件的各 rank 时间、消息和规约计数。 | 两个本地 rank、99 DoF 的直接法和迭代法各从静止运行 1/4/20/80 步，逐步核对九个物理场、四个非线性场判据和全部线性残量。另从 80 份经 SHA-256 核对的官方直接法历史 stdout 汇总出线性求解 3074.45 s、求解器 3159.15 s。历史作业逐步重启并导出诊断，两个时间均是逐步 rank 最大值之和。[配对结果](../research/data/fsi-opt-09-13/profile/fixture.json) · [历史剖析](../research/data/fsi-opt-09-13/profile/archived-direct.json) |
| OPT-10 | 已有 `-nonlinear_krylov_recycle 4` 现在按两遍经典 Gram–Schmidt 批量调用 `VecMDot` / `VecMAXPY`。每次从当前 Jacobian 重新计算保留方向的像。仅在重算的初始残量下降时接受投影。持久化配对工作向量，并在候选相关时保留原基。 | 同一 20 步生成算例，优化前后均为 41 次 Newton 校正、397 次 KSP 迭代、40 次投影。840 个标量内积合入 348 次向量组内积调用，候选和工作空间累计创建 13 个分布式向量。九个场对直接法最大相对 L2 差为 8.34e-10。[五组对照](../research/data/fsi-opt-09-13/policy/results.json) |
| OPT-11 | `-monolithic_mg_complement_spectral true` 配合正数 `-monolithic_mg_spectral_modes`。在每个聚合上用 Householder QR 限定到物理候选空间的正交补，在其中求解最低局部能量方向。支持整个耦合块及保留压力类型的传递算子。 | 一个新增方向的解析算例由 1.01 降为最小能量 0.50。物理算例覆盖 19 次求解。MPI2 在 703 / 2299 / 5367 DoF 的压力分型问题上，原迭代为 104 / 151 / 204，新迭代为 103 / 155 / 205。改善局部能量没有带来一致的外层收益；此选项保持显式启用。[粗空间试验](../research/data/fsi-opt-09-13/coarse/results.json) |
| OPT-12 | `-fsi_matrix_free` 支持 nHK/M94 结构、接受几何上的网格弹性和压力面回流项，含壁面与内部不同的速度映射。可组合 `-fsi_partial_assembly`、SIMD、通信重叠和 `-fsi_reduced_pc`。简化预条件矩阵时，Krylov 使用完整物理线性化。 | 流体/ALE 单元的 28 列及结构材料方向导数与 assembled 切线对照。生成算例的两个矩阵无关路径各接受 80 步、161 次 Newton 和 1704 次 Krylov；每步比较流体、网格和管壁共九个原生场。对直接法最大相对 L2 差分别为 1.578e-9 和 1.587e-9。[算子与端点结果](../research/data/fsi-opt-09-13/operator/results.json) |
| OPT-13 | 对已启用 `-nonlinear_adaptive_pc` 的求解，`-nonlinear_pc_probe_interval N` 可推迟矩阵对角与行绝对和采样，默认 1。各 rank 共同决定是否采样。时间系数变化、达到复用年龄、迭代恶化及失败重建仍优先处理。 | 同一 20 步生成算例，从每次检查改为间隔 4，采样 41→11，刷新 40→11，KSP 431→433。两者全部真实残量通过同一门槛。1/2/4 rank 单元测试包括仅一个 rank 的上下文失效及失败后按原预算重建。[监测和数值对照](../research/data/fsi-opt-09-13/policy/results.json) |

官方 8-rank 分区共有 204,705 个流体单元和 85,220 个结构单元。矩阵无关的部分组装现在先给每个材料域编号，再一次分配所需缓存。用这八个真实分区和生产 C++ 类型对照，两组外层向量的分配容量从 330,301,440 B 降到 252,857,080 B，减少 77,444,360 B（73.86 MiB，23.45%）。这个统计只覆盖两个向量的元素容量，另外记录的进程 RSS 还包含矩阵、求解器、网格和面缓存。[复现源码](../research/data/fsi-opt-09-13/operator/capacity.cpp) · [逐 rank 数据](../research/data/fsi-opt-09-13/operator/cache-capacity.json)

## 官方 pipe_3D

固定原网格重新转换后，`lumen.msh` 和 `wall.msh` 的 SHA-256 与历史官方输入一致。当前使用 8 个本地 MPI 进程、288,326 个约简自由度、20,144,546 个 assembled 非零元。已从静止独立完成首步和连续 80 步两次组装 FGMRES 运行。连续运行在 `t=0.008` 接受最后一步，240 次 Newton 校正共 13,946 次 Krylov 迭代（每次校正 43～69 次），320 次分场检查全部通过。真实残量同门槛的最大比为 0.99986015。末步采用二进制浮点下到达终点的剩余步长，检查程序按照积分器实际使用的终点裁剪复核调度。

80 步 rank 0 循环耗时 696.657 s，非线性求解区间合计 682.373 s。单进程最大 RSS 为 433,672,192 B，各步进程峰值之和的最大值为 3,162,488,832 B。实际每步写了原生 VTU，这一次运行没有指定检查点输出前缀。历史 32-rank SuperLU_DIST 的分区规模、输出和逐步重启方式不同。本机另尝试同分区的 SuperLU_DIST，首步分解期间系统可用内存降至 1,283,731,456 B，内存保护停止了该次试验。因此这里没有给出同机直接法对迭代法的端到端加速比。[80 步收据](../research/data/fsi-opt-09-13/official/eighty.json) · [逐校正记录](../research/data/fsi-opt-09-13/official/eighty-corrections.csv) · [直接法尝试](../research/data/fsi-opt-09-13/official/direct-attempt.json)

在历史 32-rank 直接解存档中，每步可复核的 61 个原生物理观测量均通过对照；三个截面共 330,018 个压力采样的最大绝对差为 1.630e-9。两次运行中 Z=1、5、9 的截面平均压力首次达到 1000 的步号均为 1、21、35。全部 7,294 个界面匹配节点的三种跳量全程为零。

跨运行比较另设了 19 个 CSV 诊断量的筛查。第 13、51、64、80 步的净功率差超过预设的 1e-7 绝对阈值，整体筛查保留为 **failed**。最大差 1.6670674e-7 出现在第 64 步，当步交换功率约 4.205405e6。该差约为交换功率的 3.964e-14，其余 18 项诊断通过。完整历史节点场没有随历史存档提供，九个完整原生场的直接求解器对照范围见生成算例，相同官方网格上的矩阵无关对照使用当前的组装迭代解。[逐步观测](../research/data/fsi-opt-09-13/official-comparison/results.json) · [四处超限的原始操作数](../research/data/fsi-opt-09-13/official-comparison/csv-exceedances.json)

为追溯首个净功率超限，使用 #111 的原始可执行文件、同一 8-rank 分区和相同选项，从静止推进了 13 步。第 13 步历史直接解记录为 0，#111 为 −1.2293458e-7，本轮为 −1.2852252e-7。前后两个迭代版本之差为 5.59e-9，两者均超过同一历史对照阈值。六个原生场在该步按一致质量矩阵计算的最大相对 L2 差为 4.43e-15。这次归因只覆盖第 1～13 步。[基线重放收据](../research/data/fsi-opt-09-13/official-comparison/baseline-attribution.json)

在相同 8-rank 分区上，精确矩阵无关加完整 P、精确矩阵无关加简化 P 各完成正式参数的首步，两组均为 3 次 Newton、147 次 Krylov、159 次精确算子作用。九个原生场与组装 FGMRES 的最大相对 L2 差分别为 1.0051e-15 和 2.8886e-14。P 的存储非零元数从 20,144,546 降到 14,670,590（减少 27.17%），部分组装报告含压力面数据的缓存容量 253,075,960 B。[完整 P](../research/data/fsi-opt-09-13/operator/official-full.json) · [简化 P](../research/data/fsi-opt-09-13/operator/official-reduced.json)

同一可执行文件和 8-rank 分区另做了前四步的策略对照，OPT-10 保留四个方向，OPT-13 的漂移采样间隔为 4、最大复用年龄为 8。12 次 Newton 中接受了 11 次回收初值，202 个点积合成 87 次组调用。PC 刷新 3 次、复用 9 次；基准为 611 次 Krylov，新策略为 648 次。四个端点共 36 个原生场比较全部通过，最大相对 L2 差为 4.33e-10。[四步对照](../research/data/fsi-opt-09-13/official/tuned-four.json)

随后使用同一可执行文件及分区独立运行了三组四步冷启动，顺序为基线→优化、优化→基线、基线→优化。含 MPI 启动的墙钟耗时（基线/优化）分别为 26.91/27.27、26.51/24.84、25.19/23.62 s，配对中位数降低 6.21%，单组变化为慢 1.35% 至快 6.27%。三组接受步循环的配对中位数降低 5.52%。六次均为 12 次 Newton，基线每次 611 次 Krylov，优化每次 648 次。每对比较了 4 步 × 9 场，共 108 项均通过。此结论限于当前单节点四步窗口。[三对计时原始数据与命令](../research/data/fsi-opt-09-13/official/paired.json)

首轮代码的 [Release 工作流](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47999309322) 新执行 63 项 CTest，全部通过。最终缓存分配改动的[增量工作流](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/48000820358)选择重新执行 38 项，将另外 25 项关联到首轮收据。合并记录可由[PR #112](https://github.com/saitoasukakawaii/EONSim-new/pull/112)核实。

## 复现

在仓库根目录使用 PETSc 3.23.7 Release，所有实验每 rank 一个线程。直接法用 SuperLU_DIST，迭代基线用 physics 分裂、nodal Schur、右预条件 FGMRES。线性判据为原算子的 `||Jδ−b||₂ ≤ max(1e−12, 1e−8 ||b||₂)`。配对求解记录同一可执行文件、算例和分区的 SHA-256。不同机器、MPI 数量或输出协议的总时间应分别解读。

```bash
D=docs/research/data/fsi-opt-09-13
python "$D/profile/run.py" archive
python "$D/profile/run.py" pair --executable build/release/eonsim --case "$CASE" \
  --partition "$PART" --mpiexec mpiexec --steps 1 4 20 80 --work "$NEW_PAIR_DIR"
python "$D/operator/run.py" --executable build/release/eonsim --mpiexec mpiexec --work "$NEW_FIXTURE_DIR"
ctest --test-dir build/release --output-on-failure \
  -R '^(adaptive_pc_mpi[124]|matrix_free_mpi[124]|monolithic_fsi_mg_mpi[124]|fsi_element_jacobian|solid_element_jacobian|hyperelastic_element_jacobian|fsi_pressure_state)$'
```

`CASE` 指向原始物理参数的 YAML，`PART` 是同一网格的 HDF5 分区目录，`NEW_*` 各指向独立的输出目录。官方网格可用固定上游版本 `SimVascular/svFSI-Tests@c38514ff7d7128583ec530971080dd0fac8026bf` 和[已有转换/审计程序](../research/data/fsi-benchmark-01/audit_official_mesh.py)复原。[官方配置](../../cases/fsi/official_pipe3d_validation_01.yaml)

配对驱动逐节点按照全局 ID 去除相邻 rank 的重复值；检查每个场的分量数、节点集以及 `||u−u_ref||₂ ≤ 1e−12√N + 1e−8||u_ref||₂`，其中 N 为该场所有节点的标量分量总数。单步时间区间取 rank 0 实际经过时间。PETSc 事件含嵌套，逐步 rank 最大值、不同事件时间以及各进程历史峰值不能直接相加后解释为整机实耗。

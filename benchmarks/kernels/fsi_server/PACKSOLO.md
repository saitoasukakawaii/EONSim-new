# PackSolo 单体 FSI 性能对照

本轮基于 `00a6d87` 之上的开发工作树。沿用 `p0_study.split_profile` 的 M0N4PackSolo，关闭 BIPN，沿用 N4 非精确 Newton、严格末次校正、H4、固定 halo、历史和分解复用。增加的优化均需显式启用。

## 分组

两种网格均执行下列 20 个方案。完整名称带 M0N4 前缀。

| 后缀 | 变化 |
|---|---|
| PackSolo、Opt | 同批 64×2 基准，64×1 额外对照。二者的结构 ICC 均为单线程 |
| Lump25、Lump50、Lump100 | 速度节点逆的有界行和集总，系数分别为 0.25、0.5、1。记录实际改变权重的节点比例 |
| Defect25、Defect50 | 在原 HB 图内保留一步阻尼残差修正，权重分别为 0.25、0.5 |
| Fold、Spmv2、FoldSpmv | 结构 ICC 节点内消元、整体切线双线程面板乘法、二者联合 |
| AleLight | 34 万保留 ASM 并将 ALE 的 ICC 填充降到 0。257 万将插值截断设为 0.08、P_max 设为 3、粗层扫描减至 1 次 |
| AleAmg | 34 万改用 257 万基线的 BoomerAMG。257 万只减少粗层扫描至 1 次 |
| AleSlim | 采用 257 万基线的 BoomerAMG 参数并在专用副本上删去精确零项 |
| AleFast | AleSlim 加插值截断 0.08、P_max 为 3、粗层扫描 1 次 |
| FoldSlim、Joint | 分别为 Fold 加 AleSlim、FoldSpmv 加 AleSlim |
| JointLump、JointDefect | 在 Joint 上分别加 Lump50 或 Defect25 |
| FoldLight、JointLight | 分别为 Fold 加 AleLight、FoldSpmv 加 AleLight |

每次求解用相同二进制。两网格分别为 336,428 单元、299,930 自由度、步长 0.002，以及 2,575,978 单元、2,371,026 自由度、步长 0.000125。各自独立对照。各组先做 5 步筛选，合格后按正序、逆序、半程轮转从相同初场做三轮独立 200 步。160 条计划中 40 条用于筛选、120 条用于正式计时，单次最多 200 步。

## 复现与判读

试验根目录下用 `python3 -B source/benchmarks/kernels/fsi_server/pack_study.py plan` 生成冻结计划。使用已校验的输入、分区、环境和批次清单。独占 128 核节点的单个 `pack.slurm` 分配串行执行试验并生成报告。作业逐项检查命令行、核绑定、实际运行路径、求解轨迹、真实线性残差、四场残差、界面力及约束。未通过项和受其影响而跳过的项写入 failures.csv。调度器状态可能因单项失败而非零，应同时核对完成清单和报告。不自动重投。

五个主场的相对 L2 以同网格同窗口首轮 PackSolo 为参考。全场、时间历史、力和界面差异见 accuracy.csv。这衡量算法间的一致性，不能评估离散误差。速度、压力、结构、ALE 及 Krylov 分项按各秩累计最大值报告，计时区间存在嵌套。内存记录跨进程求和的采样峰值 RSS 和 PSS。完整三轮的 64×2 组按整体时间中位数选优。配对节时取三轮各自相对 PackSolo 的节时百分比中位数。结合逐轮范围、迭代次数、每次操作耗时及实际修改覆盖率解读结果。零覆盖时不能将计时差归于对应数值改动。

`report/report.md`、`summary.json`、`ranking.csv`、`statistics.csv`、`accuracy.csv`、`trials.csv`、`blocks.csv` 和 `failures.csv` 由 `pack_report.py` 生成。作业归档 results.tar.gz 和校验清单，退出时写 completion.json。

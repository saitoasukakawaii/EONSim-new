# FSI-SCALABLE-06：实测 GAMG 粗层与整体 MG 首校正

2026-11-29 从 PR #85 合并提交 `17b34baf18194d4848016c6f69eaddb134e63699` 开始。计算对象为低幅正弦驱动、外壁零牵引的四分之一理想圆管。开发节点为双路 EPYC 7763，128 个物理核、SMT 关闭，NUMA 0/1 各有 64 核，Linux 可见约 251 GiB。Slurm 报告的 RealMemory 为 1 MiB，直接参考另读主机和 cgroup 余量。正式窗口的 rank-hours 按实际 MPI 数计，core-hours 按分配物理核计。

`gpt-6.2-astra` 承担现场审计、数值方案、源码、协议和集成；另一名 `gpt-6.2-astra` 独立审阅。构建、Slurm、重放、采样与归档使用 `gpt-6.2-sol`。历史固定七周期使用第五阶段构建 `d672e1e`，SHA-256 `efaad5cc91437ac022606dcf40bded9e9b504a39be8eac84611db44c3156eb05`。本阶段将每个新构建与对应提交单独索引。

## 已复核的起点

在 #85 的 `summarize_c_windows.py` 上复核归档，C224 的独立 LU 和固定 physics 各自沿原生第 100 步 checkpoint 完成其余 124 步。全程 56 个保存相位、11 个场、逐步历史与末两周期判据通过。固定迭代为 448 次 Newton、74,105 次 KSP、6967.297 s；LU 为 33741.363 s。此项复用历史实验，未重跑七周期。采用 CALIBRATED-v2 的外层固定 `rtol=1e-6`、`atol=1e-23` 和原式 `max(atol,rtol*||b||)`。STRICT-v1 的历史失败保留。[第五阶段](FSI_SCALABLE_05.md)

## Physics/GAMG 粗层

`-pc_plan_measured_coarse true` 使 physics 场分裂的 GAMG 读取每个实际粗矩阵。首版要求同一方阵 A/P、1 个非空 owner、1–256 行、父域至少 2 个 rank，且估计的矩阵和 GMRES 向量工作空间不超 `-pc_plan_coarse_budget_bytes`（默认 8 MiB）。估算是算法工作数组模型；整作业 RSS 单独采样。其余布局保持 GMRES/Jacobi，输出对应原因。显式粗层选项优先，包括与默认值相同的用户写入。各层新矩阵、P、数值/图状态或 PC 改变后重新判定。Telescope 可将非零编号 owner 的矩阵重分布到活动子 rank；收据分别保存源 owner 和实际子 rank。历史 `single-rank-v1` 的冻结输入和历史行数表继续可用。

父域启用 PREONLY/Telescope，子域维持 GMRES/Jacobi、非预条件范数、相对容差 1e-10、最大 200 次；绝对容差和散度容差取自原粗 KSP。Slurm 571/572 在 `30dc4a286` 验证 1/2/4 MPI 的空 owner、非零 owner、网格/分区变化、预算不足、替换 P、同前缀显式选项与原式解。作业 575 的 B4 计算进程成功，首版收据却将压力父 KSP 的累计 146 次与当前子 KSP 的 56 次直接比较并拒收。父对象跨 GAMG 更新存活，子对象可重建。修复 `c69ce4761` 在每次父返回时共同核验唯一活动子求解已成功返回一次，分别保存父的累计配对、保留布局次数、当前子代自己的计数。575 保留为收据失败。新 Release 二进制 SHA-256 为 `660089a058463a6bd0e7a95989b0d63dee6c3f175d7241facb3c9556bd533e6a`，577 构建、578 的 1/2/4 MPI 测试均通过。579 的 B4 独立 LU/新策略用时 20.836/8.470 s，进程树峰值 9,178,820,608/2,042,015,744 B。四步均通过原式校正、独立物理和场输出；这些耗时仅为资格窗口。

## 整体 pressure-MG

B416 原方程有 101,085 行，32 MPI，原始 RHS 范数 5.526520927990509e−9，门槛 5.526520927990509e−15。真实管 live 作业 568 的两个 A 与 B416 具有约 4–5e−18 的相对 Frobenius 差，RHS 完全一致。下表另在冻结原方程上重放。按单端口 setup 中一次 bulk response 选择第 1 次（从 0 编号）应用，采到第一条外层 FGMRES 传入的 bulk 方向。行内 field residual 是当前层内部缩放坐标；最终接受取原 A、原 b 与实际返回 x。

| B416 假说 | 作业 | 外层 KSP | FP64 原式残量 | 结果 |
|---|---:|---:|---:|---|
| 原 GMRES/ASM 粗解 | 570 | 500 | 3.68315958461e−9 | 迭代耗尽 |
| 同粗矩阵、子 KSP PREONLY/LU/MUMPS | 570 | 500 | 3.68294854436e−9 | 迭代耗尽 |
| 同版原粗校正 | 574 | 500 | 3.68315958461e−9 | 迭代耗尽 |
| 逐层受限残量最小化粗校正 | 574 | 500 | 1.69633038101e−9 | 迭代耗尽 |

570 的 608×608、16-rank Galerkin 粗矩阵字节完全相同，SHA-256 `3072f8474e4494a5e0256d1fd138b170c89467212e72469722d2902642c7aeb1`。MUMPS 将粗层非压力集合的残量从 3.568e−5 降至 2.445e−12。原粗解的细层压力残量从初始 1.558e5 经预平滑至 1.311e5，粗校正后增至 1.205e6，后平滑与约束恢复后为 6.323e5。细层速度相应为 2099、4044、95386、54340。粗解精度提高未关闭原方程上的停滞。574 仅改变 prolongation 校正幅值，沿每层的实际 `A P e_c` 在 [0,1] 内最小化预平滑后欧氏残量。原式结果仍超过门槛约 30.7 万倍。该选项保留用于重放两项假说；B/C 推荐仍使用经相应窗口验收的 physics 路径。[568 live 证据](../research/data/fsi-scalable-06/B505-probe-568-evidence.tgz) · [570 冻结方程证据](../research/data/fsi-scalable-06/B416-replay-570-evidence.tgz)

复核 570 时，从证据包读取 `runner.py`、两组 `run.json` 和 `independent-original-audit.json`。现场大文件放在 `$HOME/workspace/fsi-scalable-06-runs/B416-replay-570`，原初态在 `$HOME/workspace/fsi-scalable-03-runs/B-system/lu-refined`，分区见同包运行参数。重放打印负 KSP reason 时进程也可以正常退出；数值表使用重算残量判定。

作业 582 在冻结 C409 的 924,953 DoF 原系统、64 MPI 上直接测试 CALIBRATED-v2 固定 1e−6/1e−23，500 次外迭代耗尽，进程耗时 44.806 s，峰值 RSS 15,019,503,616 B。原 RHS 范数为 1.90849368338e−9；对实际返回向量独立 CSR FP64/扩展累加分别得到 1.739972200904551e−9 和 1.739972200904527e−9，门槛为 1.90849368338e−15。粗层为 1190 行、32 rank，文件含 220,526 个存储非零项。576 沿用 CALIBRATED-v2 的 fixed-1e−8 历史配置，预算为 100 次。当前 B/C 整体 MG 均停在首校正，未进入 B4/C4 物理窗口或 Braess owner 性能排名。[作业 574–582 完整收据](../research/data/fsi-scalable-06/evidence-through-582.tgz)

### 字段映射、约束与层级规模

整体 MG 配置使用原系统的全局语义编号；RCR shell 从同一约束后的矩阵提取 bulk/bulk、bulk/port、port/bulk 和 port/port 四个块，在紧凑 bulk 编号上建立 MG。预条件器先求端口列响应，再在每个外层应用中求解 bulk RHS 并施加低秩校正。当前 B 控制有 101,085 个原始行与 101,084 个 bulk 行。重放逐 rank 对照分区与 PETSc 行所有权，RCR 端口计数为 1。限制/延拓在 PETSc 分布式矩阵上执行；启用内部字段缩放时，第一级按当前限制权重组装 Galerkin 矩阵。受 Dirichlet 约束的单位行在校正后以 RHS 恢复；刷新重新核对约束掩码。本次沿冻结原式测残量，未附加压力常数 nullspace。[RCR 块提取](../../src/algebra/rcr_port_pc.cpp) · [层级组装、散度像与 V-cycle](../../src/algebra/monolithic_fsi_mg.cpp)

| 层 | bulk DoF | A 有效 nnz | 压力基数 | 散度像投影缺陷 |
|---:|---:|---:|---:|---:|
| 0 | 101084 | 5845481 | 13065 | 0.6893 |
| 1 | 24866 | 4420033 | 3547 | 0.8533 |
| 2 | 3339 | 882193 | 419 | 0.6395 |
| 3 | 736 | 131734 | 96 | 0.8180 |
| 4 | 640 | 99922 | 32 | 0 |
| 5 | 608 | 90176 | 32 | — |

B416 的 grid complexity 为 131273/101084 ≈ 1.299，operator complexity 为 1.9621，interpolation complexity 为 0.1591。压力像缺陷比较 `B Pv` 与其在当层压力插值张成空间的正交投影。分布式 Galerkin 乘积能正确形成粗矩阵，同时仍可能有高投影缺陷。下一次有判别力的实验可固定 B416 的预平滑残量，测量其在现有压力空间的未表示分量，按同一 nnz/基数预算比较替换压力基向量前后对该分量的作用；随后再观察原式收敛。

## 原版 svFSI

作业 580 在原生 MS4 的相同 RCS 方程上，对 1、500、800、1000、1500 和 2000 次迭代用原生分布式矩阵动作重算缩放残量，并保持原版保存的矩阵、初末范数和返回分量数值一致。第 800 次迭代的递推范数与重算范数为 1.00882262e−18 与 1.00882293e−18，向量差范数为 1.0160e−22；第 2000 次分别为 7.30114749e−4 与 7.30114749e−4，向量差范数为 5.2236e−16。此次矩阵动作使用正在执行的局部副本；它保留第 7591 节点两个副本的差异。在六个采样点，特别是第 2000 次迭代，递推范数准确反映了 native 作用的残量；采样未覆盖的迭代没有同类测量。原版、诊断插桩和任何后续修复分别标识；原版 B4 的外部配对资格仍为零。

## 当前合格的 B 配置

32-rank 冻结 B 分区、每 rank 1 个 FSI 线程、BLAS=1、四个 GAMG 子粗层各用 1 rank，沿用 CALIBRATED-v2 physics/FGMRES 固定 1e−6/1e−23。B20 作业 581 的独立 LU 为 97.520 s；基线与新策略用时 53.624/37.880 s，均为 40 次 Newton、2360 次 KSP，RSS 2,085,847,040/2,077,917,184 B。两条 fixed 均逐校正且与 LU 做物理/全场配对。速度、压力、固体、网格的原粗矩阵分别为 42、12、39、10 行，均由 rank 0 持有。最后的父调用与已确认子返回累计分别为 51920、2360、30680、2360。该实验每配置一个 COLD 窗口，仅用于 B 的适用范围。[B4/B20 原收据与 1/2/4 MPI 日志](../research/data/fsi-scalable-06/evidence-through-582.tgz)

## 同核性能与启动时间细化

作业 583 在 64 MPI × 1 线程的 C4 上建立独立 LU 参考（603.860 s，峰值 148,941,484,032 B）。原 physics 与实测粗层策略完成同样四步，四步均通过逐校正原方程和物理历史核验，并在唯一保存相位（第 4 步）完成全场对照。两个资格窗口各用 142.520 和 135.982 s，峰值 RSS 分别为 11,289,182,208 和 11,262,259,200 B。实测策略在速度、压力、固体和网格的粗矩阵上分别读到 11、3、14、50 行，四个实际子 KSP 都在 rank 0，窗口末累计核对 33,330、1,515、19,695、1,515 次父子返回。

满核 C4 在两个布局上的四种配置均通过同一 LU 参考。64×2 的四场粗层分别有 11、3、14、50 行，128×1 为 13、3、16、50 行；两种实际分区的四个 owner 与活动子 rank 均为 0。以下每行只有一个资格窗口。[583–587 作业收据](../research/data/fsi-scalable-06/C4-583-587-evidence.tgz)

| 作业 | MPI × FSI 线程 | 粗层策略 | T_prepare / s | T_job / s | T_total / s | Newton / KSP | 峰值 RSS / B |
|---:|---|---|---:|---:|---:|---:|---:|
| 584 | 128×1 | 原 physics | 6.224 | 101.859 | 108.083 | 8 / 1485 | 14,165,155,840 |
| 585 | 64×2 | 原 physics | 6.137 | 98.356 | 104.493 | 8 / 1519 | 11,365,863,424 |
| 586 | 64×2 | 实测粗层 | 6.136 | 92.822 | 98.958 | 8 / 1523 | 11,367,702,528 |
| 587 | 128×1 | 实测粗层 | 6.339 | 84.855 | 91.194 | 8 / 1483 | 14,139,703,296 |

C4/C20 入口为 `run_window.py C <4|20> fixed-1e-6 BINARY OUT --reference SAME_SOURCE_C64_LU --c-layout <128x1|64x2> --limit SECONDS`。末尾加 `--measured-coarse` 启用新策略。每个候选从相同物理网格用一个进程、单线程 BLAS 重新准备分区，记录 T_prepare。T_job 从求解进程启动计至退出；T_total 计入准备。核对全部 MPI 核绑定以及 64×2 的实际 OpenMP worker。正式入口按同一分配先预热三候选，再以 ABC、CAB、BCA 顺序交错，每个候选有三个冷启动。在新正式样本齐全前，历史 5.98% 混合诊断与 4.26% 单 rank 粗层收益仍分列。[正式收集脚本](../research/data/fsi-scalable-06/formal_c20.py)

B 启动期每档从共同初态到 1 s，独立 LU 与固定 physics 均完成当档 32/64/128 步才可比较。每 1/8 秒保存同相位输出，流量归一化为 2e−7 m³/s，压差为 20 Pa，面积应变为 20 Pa 下的 Lamé 面积应变，位移为对应半径变化。对入口与出口流量、压差、各截面面积应变和同一组界面节点三维位移计算最大值和 RMS，独立显示同 dt 求解差异、相邻 dt 差异；只有 RMS 超过同 dt 差异和舍入参考值才报告观测阶。此窗口包含启动瞬态。[同相位指标](../research/data/fsi-scalable-06/startup_metrics.py)

## 复核入口

以下命令从包含本阶段脚本的隔离 checkout 启动；构建收据会逐项核对源码编译路径与可执行文件 SHA。将 OUT 指向一个新目录。运行证明以归档的原始作业号及 `run.json` 为准。

```bash
export FSI05_ROOT="$HOME/workspace/fsi-scalable-06-runs"
BIN="$FSI05_ROOT/build/job-577/eonsim"
RUN="$FSI05_ROOT/source/docs/research/data/fsi-scalable-05/run_case.sh"
OUT="$FSI05_ROOT/new-B4"
mkdir "$OUT"
LU_JOB=$(sbatch --parsable --exclusive -N1 -n32 -c1 -t 00:10:00 "$RUN" B 4 lu "$BIN" "$OUT/lu" --limit 300)
sbatch --dependency="afterok:$LU_JOB" --exclusive -N1 -n32 -c1 -t 00:10:00 \
  "$RUN" B 4 fixed-1e-6 "$BIN" "$OUT/measured" --reference "$OUT/lu" --measured-coarse --limit 300
```

C 的 20 步 LU 参考单独使用 `--direct-rss-gib 180`，程序要求可用内存和各祖先 cgroup 至少再留 32 GiB。对应 C4 全核候选运行 128 个有效物理核，使用相同参考和上文的 `--c-layout`，每个输出目录唯一。下面的正式入口要求同一二进制三个完整的 C20 候选均已取得独立参考资格。给 `LU_C20`、`PURE`、`HYBRID`、`MEASURED` 分别指定合格的参考和三份预选输出目录。

```bash
sbatch --exclusive -N1 -n128 -c1 -t 05:00:00 "$RUN" C --formal-campaign \
  "$BIN" "$LU_C20" "$FSI05_ROOT/new-formal" "$PURE" "$HYBRID" "$MEASURED"
```

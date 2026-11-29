# FSI-SCALABLE-06：实测 GAMG 粗层与整体 MG 首校正

2026-11-29 从 PR #85 合并提交 `17b34baf18194d4848016c6f69eaddb134e63699` 开始。计算对象为低幅正弦驱动、外壁零牵引的四分之一理想圆管。开发节点为双路 EPYC 7763，128 个物理核、SMT 关闭，NUMA 0/1 各有 64 核，Linux 可见约 251 GiB。Slurm 报告的 RealMemory 为 1 MiB，直接参考另读主机和 cgroup 余量。正式窗口的 rank-hours 按实际 MPI 数计，core-hours 按分配物理核计。

`gpt-6.2-astra` 承担现场审计、数值方案、源码、协议和集成；另一名 `gpt-6.2-astra` 独立审阅。构建、Slurm、重放、采样与归档使用 `gpt-6.2-sol`。历史固定七周期使用第五阶段构建 `d672e1e`，SHA-256 `efaad5cc91437ac022606dcf40bded9e9b504a39be8eac84611db44c3156eb05`。本阶段将每个新构建与对应提交单独索引。

## 已复核的起点

在 #85 的 `summarize_c_windows.py` 上复核归档，C224 的独立 LU 和固定 physics 各自沿原生第 100 步 checkpoint 完成其余 124 步。全程 56 个保存相位、11 个场、逐步历史与末两周期判据通过。固定迭代为 448 次 Newton、74,105 次 KSP、6967.297 s；LU 为 33741.363 s。此项复用历史实验，未重跑七周期。采用 CALIBRATED-v2 的外层固定 `rtol=1e-6`、`atol=1e-23` 和原式 `max(atol,rtol*||b||)`。STRICT-v1 的历史失败保留。[第五阶段](FSI_SCALABLE_05.md)

## Physics/GAMG 粗层

`-pc_plan_measured_coarse true` 使 physics 场分裂的 GAMG 读取每个实际粗矩阵。首版要求同一方阵 A/P、1 个非空 owner、1–256 行、父域至少 2 个 rank，且估计的矩阵和 GMRES 向量工作空间不超 `-pc_plan_coarse_budget_bytes`（默认 8 MiB）。估算是算法工作数组模型；整作业 RSS 单独采样。其余布局保持 GMRES/Jacobi，输出对应原因。显式粗层选项优先，包括与默认值相同的用户写入。各层新矩阵、P、数值/图状态或 PC 改变后重新判定。Telescope 可将非零编号 owner 的矩阵重分布到活动子 rank；收据分别保存源 owner 和实际子 rank。历史 `single-rank-v1` 的冻结输入和历史行数表继续可用。

父域启用 PREONLY/Telescope，子域维持 GMRES/Jacobi、非预条件范数、相对容差 1e-10、最大 200 次；绝对容差和散度容差取自原粗 KSP。Slurm 571/572 在 `30dc4a286` 验证 1/2/4 MPI 的空 owner、非零 owner、网格/分区变化、预算不足、替换 P、同前缀显式选项与原式解。作业 575 的 B4 计算进程成功，首版收据却将压力父 KSP 的累计 146 次与当前子 KSP 的 56 次直接比较并拒收。父对象跨 GAMG 更新存活，子对象可重建。修复 `c69ce4761` 在每次父返回时共同核验唯一活动子求解已成功返回一次，分别保存父的累计配对、保留布局次数、当前子代自己的计数。575 保留为收据失败。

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

## 同核性能与启动时间细化

C4/C20 入口为 `run_window.py C <4|20> fixed-1e-6 BINARY OUT --reference SAME_SOURCE_C64_LU --c-layout <128x1|64x2> --limit SECONDS`。末尾加 `--measured-coarse` 启用新策略。每个候选从相同物理网格用一个进程、单线程 BLAS 重新准备分区，记录 T_prepare。T_job 从求解进程启动计至退出；T_total 计入准备。核对全部 MPI 核绑定以及 64×2 的实际 OpenMP worker。正式入口按同一分配先预热三候选，再以 ABC、CAB、BCA 顺序交错，每个候选有三个冷启动。在新正式样本齐全前，历史 5.98% 混合诊断与 4.26% 单 rank 粗层收益仍分列。[正式收集脚本](../research/data/fsi-scalable-06/formal_c20.py)

B 启动期每档从共同初态到 1 s，独立 LU 与固定 physics 均完成当档 32/64/128 步才可比较。每 1/8 秒保存同相位输出，流量归一化为 2e−7 m³/s，压差为 20 Pa，面积应变为 20 Pa 下的 Lamé 面积应变，位移为对应半径变化。对入口与出口流量、压差、各截面面积应变和同一组界面节点三维位移计算最大值和 RMS，独立显示同 dt 求解差异、相邻 dt 差异；只有 RMS 超过同 dt 差异和舍入参考值才报告观测阶。此窗口包含启动瞬态。[同相位指标](../research/data/fsi-scalable-06/startup_metrics.py)

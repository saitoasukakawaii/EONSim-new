# FSI-SCALABLE-09 B416 计时与性能资格

作业 690 在 node01 单节点独占分配中依次运行两臂。AMD EPYC 7763 节点，32 MPI ranks，CPU 0–31，每 rank 一线程。Release 环境为 GCC 11.5.0、Open MPI 4.1.8、OpenBLAS 0.3.29、PETSc 3.23.7。事件时间来自原始 PETSc CSV 的最慢 rank，RSS 为进程树采样峰值。[作业分配与原始 CSV](../research/data/fsi-scalable-09/B416-690/)

| 作业 690 指标 | A 基线 | B 近零空间 |
|---|---:|---:|
| 结构 GAMG setup，秒 | 0.0387798 | 0.0589726 |
| 结构 apply 累计，秒 | 0.485826 | 1.37311 |
| 结构 apply 调用次数 | 10 | 136 |
| RSS 峰值，字节 | 1970528256 | 2118955008 |
| 单臂重放 T_job，秒 | 2.651583 | 5.300202 |
| 原始外层方程验收 | 拒绝 | 通过 |

A 较早因结构迭代预算退出。两臂最终数值状态不同，同精度 AB/BA 计时的前置条件尚未满足。作业 690 验证了 B416 冻结收敛。15% 耗时目标使用后文通过相同门槛的完整轨迹配对计算。

## 首次完整 B416 计时

作业 692 的单次仪器化工况包括所有候选共同的首 RHS 证据和后续修正 RHS 输出。合格的 MUMPS 与近零空间臂记录 102.4023 s 和 122.1315 s，采样 RSS 峰值为 5,423,972,352 和 3,902,332,928 字节。基线在首步失败。现有单次顺序样本仅作为剖析线索。[完整案例收据](../research/data/fsi-scalable-09/B416-native-692/native-summary.json)

## 完整 B416 PETSc 剖析

作业 695 使用与 692 相同的数值配置与 32-rank 绑核，完成全部 20 步，并再次通过同构建 SuperLU_DIST 物理轨迹检查。首个剖析作业 694 写出了原始 CSV 并完成计算，命令重复声明 `-rcr_port_report` 使独立参数核验拒绝其收据。695 保留原报告选项并重新取得合格采样。[694 原始收据](../research/data/fsi-scalable-09/B416-profile-694/) · [695 合格收据](../research/data/fsi-scalable-09/B416-profile-695/)

| 作业 695 阶段 | 计时或工作量 |
|---|---:|
| Assembly 回调，20 步报告累加 | 3.31705 s |
| Assembly finalize，20 步报告累加 | 1.10082 s |
| SNESJacobianEval，最慢 rank 含 Jacobian 与 PC 工作 | 29.5682 s |
| RCR/Schur setup 专用计时，20 步报告累加 | 0.729964 s |
| KSP 事件，最慢 rank | 96.0837 s |
| 结构 GAMG setup，最慢 rank | 2.22034 s，40 次 |
| 结构块 apply，最慢 rank | 40.5304 s，3,877 次 |
| 最粗层 16 ranks，最慢 rank | 28.6648 s，3,877 次 |
| VecScatterEnd 通信、同步与本地处理，最慢 rank | 57.7455 s |
| 全运行的 PETSc 累计归约计数，最大 rank | 1,370,750 |
| GMRES 正交化，最慢 rank | 17.0364 s |
| RCR bulk response，rank 0 的最终计数 | 40 次 setup response，3,837 次外层 apply reduction |

场配置实际使用 Braess–Sarazin 层平滑。非结构子工作记录在各层 Smooth 与 Schur 事件，GAMG 事件对应结构块。RCR 应用工作包含在嵌套 PC 事件里。PETSc 阶段会互相嵌套，各自的最慢 rank 也可能不同，因此保留各自原计时。[事件汇总及原始 CSV](../research/data/fsi-scalable-09/B416-profile-695/)

## B416 粗层进程数试验

以合格的 695 配置为基准，697 仅将 `coarse_rows_per_rank` 从 64 调到 128。实际最粗层从 16 ranks 变为 8 ranks。两组均完成 20 步并通过同构建 SuperLU_DIST 对照和原方程门槛。原始进程树 RSS 分别为 3,858,579,456 和 3,865,739,264 字节。

| 指标，秒 | 695，16 粗层 ranks | 697，8 粗层 ranks |
|---|---:|---:|
| 单次 T_job | 126.4916 | 112.6993 |
| 最粗层，最慢 rank | 28.6648 | 15.2023 |
| VecScatterEnd，最慢 rank | 57.7455 | 43.1093 |
| 结构块 apply，最慢 rank | 40.5304 | 40.4311 |

顺序单次样本的 T_job 降幅为 10.90%。该结果用于配对配置选择。原始 GMRES/GAMG 与六模态候选的冻结验收状态不同，保持 690 与 693 的配对性能资格为开放。[697 试验记录](../research/data/fsi-scalable-09/B416-profile-coarse128-697/)

## 同分配配对结果

作业 698 在同一 node01 独占分配内，先验收了每粗层 rank 目标行数 256 的试验，再以 AB、BA、AB 顺序比较。两组使用同一个 ELF、32 个外层 MPI ranks 和相同 CPU，结构均为六模态 GMRES/GAMG。命令唯一的数值配置差异是每粗层 rank 目标行数 64 与 256。实际粗层分别为 16 与 4 ranks。六臂逐次通过原式残量及同一 SuperLU_DIST 物理参考，均完成 20 步和 40 次修正。

| 配对 | 顺序 | 16 粗层 ranks T_job，秒 | 4 粗层 ranks T_job，秒 | 耗时降幅 |
|---|---|---:|---:|---:|
| 1 | AB | 127.2938 | 110.2923 | 13.3561% |
| 2 | BA | 126.7907 | 110.6035 | 12.7668% |
| 3 | AB | 126.6410 | 110.3213 | 12.8866% |

配对降幅中位数 **12.8866%**，该配置比 15% 目标低 2.1134 个百分点。各对最慢 rank 的粗层求解约从 28.70–29.40 s 降至 13.21–13.41 s。当前收益限于同一 B416 已验收近零空间配置的粗层分配改动。数值验收沿用原门槛，原冻结结构基线在 B416 和 C409 都有失败记录。[三组原始样本与复核](../research/data/fsi-scalable-09/B416-paired-698/)

## 单 rank 粗层直接求解的正式配对

作业 700 在 node01 的同一独占分配中使用原始 B416 网格、32-rank 分区、CPU 0–31、每 rank 一线程和同一个 PETSc 3.23.7 Release ELF。结构 GMRES/GAMG 的六模态、原方程残量门槛及 SuperLU_DIST 轨迹对照在所有配置中相同。

| 试跑配置 | 实际粗层 ranks | 耗时（秒） | 原方程及物理轨迹 |
|---|---:|---:|---|
| 每粗层 rank 目标 256 行 | 4 | 110.6905 | 通过 |
| 每粗层 rank 目标 512 行 | 2 | 106.5930 | 通过 |
| 单粗层 rank，MUMPS 直接解 | 1 | 98.1576 | 通过 |

| 配对 | 顺序 | 16 粗层 ranks（秒） | 1 粗层 rank（秒） | 耗时降幅 |
|---|---|---:|---:|---:|
| 1 | AB | 126.1449 | 98.4097 | 21.9868% |
| 2 | BA | 126.5142 | 98.3585 | 22.2550% |
| 3 | AB | 127.0502 | 98.5563 | 22.4273% |

六臂均完成 20 步和 40 次原方程修正。最紧的原方程残量占既定门槛的 99.5477509%。以每粗层 rank 目标 64 行、实际 16 个粗层 ranks 的配置为基准，中位耗时降幅为 **22.2550%**，达到本次 B416 在 node01 的 15% 目标。

逐臂 PETSc CSV 的粗层事件每臂均调用 3,877 次。最慢父 rank 的累计粗层时间从 28.46–29.26 秒降至 1.61–1.67 秒。

复现单粗层 rank 设置时，用以下三个值替换原命令中的相应选项。

```text
-rcr_bulk_monolithic_mg_coarse_rows_per_rank 0
-rcr_bulk_monolithic_mg_coarse_processes 1
-rcr_bulk_monolithic_mg_coarse_telescope_pc_factor_mat_solver_type mumps
```

作业 699 在文档路径校验阶段退出，尚未启动任何 MPI 求解。其日志与 700 的逐臂调用、验收记录和逐 rank PETSc CSV 一并保留。[699 预检](../research/data/fsi-scalable-09/B416-coarse-ladder-699/) · [700 配对原始证据](../research/data/fsi-scalable-09/B416-coarse-ladder-700/)

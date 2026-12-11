---
title: "长算例结束后，如何判断能否继续计算"
description: "从 Slurm 记账、数值证据和检查点恢复三个角度理解 EONSim 批次交接。"
contentStatus: draft
taskId: "ASYNC-01～12"
pullRequest: "118"
baseCommit: "f56e065ac44ae4d3fbd1f7956c1883ee23e9e0db"
resultCommit: "a774e309cea0863029dd5de02c80955a8b19d63d"
date: "2026-12-11"
---

# 长算例结束后，如何判断能否继续计算

## 目标与开发前状态

面向需要在集群上连续跑多段 FSI 的开发者。以往 pipe_3D 的原始记录包括首步、4、20、80 步的检查点。把这样的工作交给程序，需要明确什么时候能算下一步，什么时候只应把失败现场留给审查者。

## 设计依据

[Slurm 记账](https://slurm.schedmd.com/sacct.html)分别列出作业、数组元素和作业步。[状态表](https://slurm.schedmd.com/job_state_codes.html)将 SPECIAL_EXIT 归为特殊的重新排队挂起状态。即使 .batch 行已经结束，仍应核对对应数组元素的状态。计算还须遵守[耦合状态契约](../../docs/architecture/L2_MULTIPHYSICS_AND_STATE.md)，从已接受的状态恢复。

## 实际修改

| 文件 | 作用 |
| --- | --- |
| [submit.py](../../scripts/workflow/submit.py) | 在提交前持久化令牌。丢失回复时先对账，避免同一个长作业执行两遍 |
| [worker.py](../../scripts/workflow/worker.py) | 检查实际分配、原件、程序退出码与独立核验结果 |
| [recovery.py](../../scripts/workflow/recovery.py) | 在读取检查点之前复核上一段证据与已发布代 |
| [report.py](../../scripts/workflow/report.py) | 仅在各分支终态齐全后发布交接，失败也进入审查范围 |

一次验算中，目标步长为 0.0001，真实末步记录为 0.000099999999999992456。程序将最后一步裁剪到终点，从两个时钟值相减得到增量。用浮点数严格相等来筛查步长会误拒这份记录。现在时钟差上限取目标时刻的 64 个浮点间距与步长的 1e-8 倍中的较小者。功率与残差上限始终由试验协议决定。

## 验证记录与限制

代码基线 a774e30。[命令、原件和验证结果](../../docs/development/ASYNC_01_12.md)包括 42 项工作流测试和对 80 份已有 CSV 的重读。测试里故意丢失提交回复、挂起任务、损坏收据和更换分配。测试用命令替身模拟 Slurm 与模型，未测量真实集群性能。

进一步复核时，可以先检查实际分配与请求是否相符，再核对给定算例的核验器是否覆盖研究问题。一次通过的时间序列检查仍需配合原始场及独立方程重建，才能回答跨求解器一致性问题。

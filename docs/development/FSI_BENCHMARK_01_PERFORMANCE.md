# FSI-BENCHMARK-01 · 性能验收

**NOT RUN**。正式性能门槛依赖 [P0 准确性](FSI_BENCHMARK_01_VALIDATION.md) 的独立验收。

采用相同节点和实际物理核心，首轮覆盖 1、2、4、8、16、32、64 ranks，资源允许时增加 128 ranks。记录实际物理 CPU、绑核、NUMA、通信、线程配置、实际分区、内存、依赖版本、Slurm Job ID、源码和 ELF SHA-256。EONSim 使用 PETSc 3.23.7 Release、Open MPI 4.1.8、GCC 11.5、OpenBLAS 0.3.29。

分别配对算法和设置相近的配置，以及达到相同准确性门槛后的各自最佳生产配置。对每个配置做两次预热和三组 AB、BA、AB，固定物理区间、输入、输出频率和资源预算，关闭非必要 profiler。记录 T_prepare、T_assembly、T_linear、T_FSI、T_IO、T_total 与 Peak RSS，并给出各计时范围、是否重叠和峰值统计口径。保留每一对样本，报告配对的 Speedup=T_svFSI/T_EONSim 和波动。端到端与求解器耗时使用各自真实计时口径。

原始 pipe_3D 的强扩展使用固定几何、网格和 80 步。规模研究作为独立派生基准，保持原始几何和物性，记录所有网格的自由度与总体物理区间，并用同样的时间和空间精度检查。仅在精度及 Speedup>1 两个条件成立时完成阶段验收。已合入的 assembled/PETSc 优化可用于合格配置。

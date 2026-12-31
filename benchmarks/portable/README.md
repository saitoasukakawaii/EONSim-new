# 跨算例调参与精度回归

在 EONSim 仓库根目录运行。需要 Python 3.10+，MPI 运行还需 mpiexec。把可执行文件替换为当前 Release 构建路径。命令在标准输出生成 JSON，只有整批验收成功时才创建新的参数目录。

```bash
python3 -B benchmarks/portable/run.py \
  --exe ./build/eonsim \
  --cases benchmarks/portable/cases.json \
  --performance benchmarks/portable/performance.json \
  --acceptance benchmarks/portable/acceptance.json \
  --emit ./selected-options
```

## 三份输入

| 文件 | 范围 | 换算例时怎么改 |
| --- | --- | --- |
| [cases.json](cases.json) | 原生 YAML 或 JSON 路径、顶层模型名、固定 PETSc 方程和求解参数 | 按清单文件所在目录解析算例相对路径。网格、材料、步长和边界仍由原生算例读取 |
| [performance.json](performance.json) | MPI 进程数、重复次数、超时、选优门槛和独立候选 | 硬件变化时调整 ranks 与每个内核的线程数。空配置为参考，所有配置共用同一算例、分区和求解精度 |
| [acceptance.json](acceptance.json) | 相对和绝对 L2 上限、允许的最大耗时回退比例 | 由回归任务定义，性能候选无法修改。示例值只适用于这组小网格测试 |

多进程时每个算例先在临时目录离线分区一次。运行目录按轮次和配置隔离，完成后自动释放。使用不含固定绝对输出路径、检查点或外部副作用的验证用算例。默认对照使用同一可执行文件。跨版本测试可指定 `--reference-exe`，此时两边都以进程墙钟计时，包含 MPI 启动。它要求参考程序也能接受相同的算例选项并提供相同格式的验算证据。

可选性能字段为 `threads` 和 `features`。后者支持 outer、packed、progress、history、depth、batched、spmm、gram、ritz、early、feedback_rank、feedback_policy、condense。启用历史或外层加速前，在算例选项里指定右预条件 FGMRES、原方程真实残差检查、相对与绝对容差。Woodbury 压力凝聚需要物理分块、nodal_trace、Compact 和 AIJ 路径，历史策略还需要正秩及凝聚。算法不支持的组合记录在 fallback。未知字段、非法参数、矛盾配置、求解失败及证据缺失均使测试失败。

## 参数如何进入求解器

统一入口为 `-eon_threads_内核名`，JSON 在 threads 中只写内核名。旧选项继续有效，两种写法同时使用时数值必须一致。

| 内核名 | 旧选项 | 边界 |
| --- | --- | --- |
| assembly | -fluid_threads 或 -fsi_threads | 独立流体及 FSI 装配，1 至 256 |
| write | -eon_p0_write_threads | FSI 连续 COO 写入，受装配线程数限制。不提供时维持原写入路径 |
| icc | -eon_icc_threads | 使用已注册 ICC 实现时生效，1 至 256 |
| spmv、halo | -eon_p0_spmv_threads、-eon_p0_halo_threads | 本地与远端 SpMV，1 或 2 |
| arnoldi | -eon_p0_arnoldi_threads | Arnoldi 点积与更新，1 或 2 |

新接口遇到 OpenMP、MPI 线程级别或内核并发上限不满足时回退为单线程。这里的 halo 线程负责远端数据到达后的乘法。运行器固定 BLAS 单线程。显式要求不兼容的数学模型、精度或相互矛盾的 PETSc 配置仍会失败。日志中的 `optimization_fallback` 包含内核、有效实现和原因。

严格线性门槛来自 KSP 的 `-ksp_rtol` 和 `-ksp_atol`。严格 Ritz 投影按实际基准相对容差触发，刷新间隔可用 `-eon_ritz_interval` 调整。以下数值是兼容默认值。

| 选项前缀 | 参数及默认值 |
| --- | --- |
| -eon_ | early_low 0.075、early_high 0.35、stagnation 0.9、terminal_ratio 0.02、safeguard_floor 0.1 |
| -eon_ | stage_close 0.002、stage_slow 0.25、stage_target 2e-7、stage_cap 1e-4 |
| -eon_ | history_good 0.35、history_poor 0.8、history_reject 0.97、history_tighten 0.25 |
| -eon_ | budget_min 1e-4、budget_initial 0.001、budget_max 0.01、budget_fraction 0.25、budget_low 8、budget_high 12 |
| -pc_trip_ | sample_every 4、refresh 8、freeze 48、check_after 12、energy 0.98、min_overlap 0.5 |
| -pc_trip_ | feedback_floor 1e-15、pivot_floor 1e-11、error_limit 1e-9、gain_limit 1e7 |

EW 早收紧仍由 `-eon_p0_ew` 控制。Woodbury 的 FSI 适配器保留 0、2、4 三档秩。病态、无反馈、不可用的粗空间会退回基础预条件器。非有限数值和真实残差超限仍视为失败。

## 验收与选优

每轮按相同输入启动独立求解，交替反序和轮换候选。单个进程不同时运行多项。默认 `run_cost wall_s` 取各 MPI 进程从求解器计时起点到输出完成的最大时间，含输入与写出，不含外部精度复核。它与专用服务器报告中的纯求解时间口径不同。

对每个同轮、同名 ASCII VTU 片段，结构、整数编号、连接关系和字段维度必须一致。每个浮点数组满足

\[
\|x-x_{ref}\|_2 \le \max(a, r\|x_{ref}\|_2).
\]

max_error_fraction 是实际 L2 误差除以对应限值的最大值。逐步对照物理时间及历史量，另行记录迭代数。启用真实残差的算例还要逐次重算允许上限，检查每步最后一次校正满足固定容差。大规模 FSI 仍应使用原有并行全场、界面、载荷、约束和 EW 重放验收。该小网格工具只支持 ASCII VTU 和键值历史。

至少三轮。候选须多数轮快于基准且配对时间比的中位数低于 1 − min_saving。按实际接受投影、反馈应用和早收紧记录排除未生效的请求。出现回退、未消费选项或无实际复用时不参加选优。可用候选超过 max_slowdown 会使整体返回非零，并阻止参数导出。每个导出的 .opts 只包含性能增量，配合原算例和 cases.json 中的固定选项使用。选中 base 时文件为空。

## 扩展点和边界

- `include/eonsim/discretization.hpp` 统一几何、维度和插值阶次。Tri3 支持 P1 和 P2，Quad4 支持 Q1，Tet4、Pyramid5、Prism6 和 Hex8 支持已有的一阶基函数。布局可表示不等于对应物理核已经实现。未知离散方式会明确拒绝。
- `PcBlock::child` 按名字检索，`split` 为内置分块定义消元顺序。PETSc 子求解器按字段前缀定位。新方程需要给出自身的耦合和消元语义。
- `include/eonsim/woodbury.hpp` 接受低秩 Gram 矩阵并求解小系统，通过回调更新不同场。调用方负责分布式内积和物理响应列。
- `include/eonsim/krylov_space.hpp` 按布局和 Newton 序号管理修正向量，按当前矩阵重算投影。换分区时重新建空间。新模型仍需残量、切线、边界和原方程验算。

## 本机验收记录

[回归汇总](validation.csv)记录 2026-12-26 的 1 和 2 个进程对照及单进程固体七轮复测。每个配置的实测比值按同轮配对，selected 标记整批通过并允许导出的配置。单进程三轮中固体 recycle 配对比为 1.544，整批禁止导出。保留原阈值只复测固体，七轮结果为 0.958。该候选均未发生接受的 Ritz 投影。两进程三轮三个算例均保留基准。小算例耗时短，不能据此决定服务器默认配置。

回归使用同一二进制中的空性能配置作为参考，未做历史版本性能对照。开发过程中双进程固体 h4 也出现过一次配对比 1.608 的告警，复测没有持续超过门槛。验算和实测的详细边界见[开发记录](../../website/drafts/portable-solver-reuse.md)。

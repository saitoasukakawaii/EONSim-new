# FEM-GEN-21: Hex Q2/Q3 与 tensor partial assembly

本阶段在既有 Hex8 几何上增加连续标量 Q2/Q3 场，并提供装配矩阵和张量 partial assembly 两条完整稳态求解路径。两条路径使用相同的有限元空间、积分规则、非零边界消元和预条件器规则。解的验收由重新计算的真实残量决定。

## 用法与支持范围

```sh
build/eonsim -case cases/scalar3d/high_order_q3.yaml \
  -prepare build/hex-q3-part -parts 2
mpiexec -n 2 build/eonsim -case cases/scalar3d/high_order_q3.yaml \
  -partition build/hex-q3-part -inspect
mpiexec -n 2 build/eonsim -case cases/scalar3d/high_order_q3.yaml \
  -partition build/hex-q3-part
```

示例包含 27 个原始 Hex8 单元，Q3 场有 1,000 个全局自由度。`-inspect` 实际完成布局、材料、边界、规范、算子及预条件器准备，输出原生计划；它不推进 KSP，也不写出物理场。

| 配置 | 有效范围 |
|---|---|
| `scalar3d.degree` | 默认 1；高阶为 2 或 3 |
| `scalar3d.assembly` | 默认 `assembled`；`partial_assembly` 仅支持 degree 2/3 |
| 高阶几何 | 正 Jacobian 的共形 Hex8/Q1 几何；不接受 Tet/Prism 混入高阶分区 |
| 场基 | 等距节点的连续 tensor Qp；Q2 单元 27 点，Q3 单元 64 点 |
| 方程 | 稳态正标量常数扩散；显式多项式源及 Dirichlet、Neumann、正系数 Robin |
| 制造解 | 原有 `linear`、`quadratic`；高阶另支持 `cubic`、`sine` |
| 输出 | ASCII 或 binary VTU/PVTU；当前高阶入口不支持 HDF5、时间推进和 checkpoint |

将示例中的 `assembly` 改成 `assembled` 可复用同阶分区。改变 `degree` 必须重新准备分区；读取器校验辅助空间的 degree、几何 fingerprint、实体身份及连接关系。原 degree=1 默认路径保留原有 mixed 3D 单元与装配行为。

## 空间、方向与通信

几何仍由原始八个顶点给出。高阶边、面节点用导入顶点 ID 和约分后的正整数 Q1 权重构成精确身份；方向变换由权重与顶点的配对表达，节点识别不依赖坐标搜索。单元内部节点另外保存源单元 ID，避免不同合法单元的内部自由度合并。

实体 ID 与分区方式无关。代数编号按 owner 连续排列，owner 是相邻单元 owner 的最小值。离线分区将 `scalar_hex_qp` 辅助空间追加到原 rank 文件；求解只读本 rank 分片。准备布局时向各 owner 请求所需 ghost 的完整身份并核对，避免同一 owner 区间内的错误编号置换被当成有效分片。运行时交换各 rank 计数、这些 ghost 身份与需要的 ghost 值，不聚集全域解向量。

## 算子与边界

体积分采用每方向四点 Gauss，面采用四乘四点。闭参考单元的正 Jacobian 由既有几何认证检查，不只检查积分点。

装配路径从真实单元/trace 支撑构建分布式稀疏图。Partial assembly 保存积分点 metric，以一维插值矩阵 `B` 和导数矩阵 `D` 实施三个方向的张量收缩、积分点乘法和转置收缩。其高阶 apply 不形成稠密单元矩阵，也不形成高阶 AIJ 矩阵。Robin 使用同样的二维 trace 收缩；Q1 粗层仍显式装配。

非零 Dirichlet 使用物理节点值提升。自由行载荷减去完整物理算子作用于提升场的结果，再对固定行施加单位对角。两条路径采用同一约束掩码和载荷。

已知的体积、源积分和制造解积分在进入 PETSc 准备前进行全局规约与有限性检查，inspect 同样执行该检查。解积分与误差积分也在输出发布前检查，避免每 rank 有限而全局求和溢出时仍报告成功。

纯 Neumann 情形先校验离散载荷相容性，然后保留高阶物理算子的常数零空间。最终输出按有限元体积积分移除均值。预条件器的一个 Q1 顶点 pin 只作用于粗层近似逆，不给物理问题增加点值约束。

## 匹配的预条件器

默认外层是采用 modified Gram–Schmidt 的 FGMRES。预条件器将高阶对角 Jacobi 与 Q1 延拓后的粗层近似逆相加；粗层采用同一几何/材料/Robin 积分，默认 CG/GAMG。输入的公共相对/绝对容差用于最终真实残量检查，内部 KSP 采用更严格的停止裕度。

粗空间按实际自由支撑处理。当所有粗节点均被约束、延拓矩阵为空时，粗贡献恰为零，只保留高阶 Jacobi；仅一个自由粗节点时，约束后粗算子为对角，直接使用其对角逆。这两个分支避免对退化图调用 AMG。装配和 partial assembly 使用完全相同的规则，日志与 inspect 计划报告实际分支。

## 可视化语义

输出点是真实 Qp 节点处的物理场值。每个原始 Hex8 单元生成 `p³` 个 Hex8 **显示子单元**，这些子单元不参加方程装配或积分。`mesh_element_id` 在同一父单元的显示子单元间重复，表示源 PDE 单元身份；示例产生 729 个显示子单元，求解网格仍为 27 个单元。`sample_id`、`entity_dimension`、`entity_source_cell`、`algebra_id` 保留场身份，导入整数 ID 不经浮点转换。

## 独立验证与测量方法

`verify_scalar_hex_element` 使用一维多项式系数的精确积分构造独立 tensor 矩阵，比较装配与张量 apply、面项、常数核，并检查 Q2/Q3 的方向变换及内部源单元身份。

`tests/verify_scalar_hex.py` 只依赖 Python 标准库。它独立生成带局部旋转的网格、用 GL5 形成参考矩阵并作稠密消元，检验混合非零 D/N/Robin、MPI1/2、Q2/Q3、装配/PA 等价、扭曲几何上的多项式制造解与纯 Neumann 体积规范。三网格 `sine` 制造解的 L2/H1 误差来自实际输出样本的独立积分。另检查高阶原生 inspect、错误阶数分区及不支持的拓扑/执行组合。

```sh
python3 -m unittest discover -s tests -p test_scalar_hex_reference.py -v
python3 tests/verify_scalar_hex.py --exe build/eonsim --mpiexec mpiexec \
  --work build/hex-qualification --checks numerical
python3 tests/verify_scalar_hex.py --exe build/eonsim --mpiexec mpiexec \
  --work build/hex-measurements --checks measurements
```

两个工作目录都必须为空。首个失败会保留命令退出码、日志和已完成结果；`--case-pattern` 可明确限定后续诊断范围，默认执行完整集合。

测量对 Q2/Q3 的两条路径分别启动三个新求解进程，使用 MPI2、64 个原始 Hex8 单元和相同的 `sine` 制造解。记录 setup、求解、后处理/输出、总时间、迭代数和每 rank 进程峰值 RSS 的最大值。时间从原生 driver 入口开始，包含真实 PC 准备，但不包含前面的网格读取/离线分区；不同分项的跨 rank 最大值不要求相加等于总时间。`qdata_and_cell_storage_bytes_estimate` 是保存单元数据的结构估计，不能当成进程总内存或矩阵完整内存。没有预设 PA 必须更快或更省内存的通过条件。

实测数值与来源由本阶段 compact evidence 汇总；运行日志与完整机器环境不复制到公开文档。

[已执行的数值与拒绝场景](../research/data/fem-gen-21/validation.json)包括 MPI1/2 解析多项式矩、体/面载荷、非零约束后的独立 RHS、三层细化，以及 rank-local ghost 身份破坏后的恢复。Q2/Q3 分别达到约三阶/四阶 L2 收敛，装配与 PA 在 MPI1/2 的场值最大绝对差为 6.00e-15。

[三次重复的端到端测量](../research/data/fem-gen-21/measurements.json)保存 geometry/qdata、图与算子、PC/KSP setup、真实残量所需的一次 MatMult、字段写出以及总耗时；另保留 PETSc Main Stage 中每 rank 的 MatMult、PCApply、KSPSolve 和 VecScatterBegin/End 的次数、时间、消息及规约计数。PETSc 嵌套事件包含子调用，不能相加得到总时间。PETSc MatMult 同时包含粗层与细层调用，单独的 residual_matmult_seconds_max 只测量最终细算子的实际作用。Q2 两条路径均 21 次迭代，Q3 均 48 次；总耗时和 RSS 对照见[基准草稿](../../website/drafts/hex-q2-q3-partial-assembly.md)。

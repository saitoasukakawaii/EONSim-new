# FEM-GEN-19/20：固定参考面非匹配接口

GEN19 提供独立 Tet4 子域之间的可配置标量扩散、线弹性命令行和 C++ 求解入口；GEN20 将同一个稀疏参考面映射接入弹性单体 FSI。两侧保留独立网格节点，流体侧 Tri3 必须是固体侧 Tri3 的几何相容细分。生产代码、实际小规模数值验证和适用限制分别记录在下文；[精简验收证据](../research/data/fem-gen-19-20/validation.json) 保存来源提交和结果。

## 1. 支持的组合

| 项目 | 当前契约 |
|---|---|
| 几何 | 三维 Tet4 体网格、平面 Tri3 界面；每个 slave 三角面完整包含于唯一 master 三角面 |
| 两侧身份 | 独立节点编号和局部划分；相同坐标的节点也不合并 |
| 映射 | 参考坐标中的 P1 节点重心插值，每行至多三个 master donor；运行中保持固定 |
| 固定 PDE | 稳态标量扩散、线弹性；按体标签指定材料/体载荷，按外边界标签指定本质与自然数据 |
| 移动 FSI | 弹性体、backward Euler、统一 Newton、共同状态接受、完整 ALE 与接口链式导数 |
| 分布式 | 离线全网格 prepare；运行时只读本 rank 分片，交换候选几何并持有必要 donor ghosts |
| 算子 | 装配 AIJ/COO、精确 matrix-free；已核验 COO 残量、部分装配、SIMD/通信重叠组合 |
| 恢复 | 同 rank、同分区；检查物理签名、完整投影网格身份和已接受接口运动学 |
| 可视化 | 非 HDF5 的投影 FSI 使用真实 Tet4 sampled 输出，支持 ASCII 与 appended binary |

此方法要求两侧在参考构形中无缺口、无重叠、外法向相反，并完整覆盖相同界面。一般相交网格、滑移、接触、重新搜索后的动态映射、重网格、曲面高阶迹、Hex8/Prism6 投影接口均不在该入口范围内。移动路径明确拒绝 BDF2/generalized-alpha、RCR port 和 PCD 压力辅助算子。这里的“projection”是现有输入名称，数学实现为固定 P1 插值，未采用一般 L2 mortar。

源码入口：[几何构造](../../src/mesh/reference_projection.cpp)、[分布式支撑验证](../../src/fem/trace_search.cpp)、[固定 PDE API](../../include/eonsim/reference_interface.hpp)、[FSI 主驱动](../../src/physics/fsi.cpp)。

## 2. 生成并运行移动示例

按[构建说明](BUILD_AND_VALIDATION.md)准备锁定 PETSc 3.23.7 的 Release 构建。以下路径相对仓库根目录；`build/release/eonsim` 可替换为已有受控 Release 可执行文件。

```bash
python cases/fsi/generate_nonmatching.py \
  --output build/examples/reference-interface --master 2

build/release/eonsim \
  -case build/examples/reference-interface/case.yaml \
  -prepare build/examples/reference-interface/partitions-2 -parts 2

mpiexec -n 2 build/release/eonsim \
  -case build/examples/reference-interface/case.yaml \
  -partition build/examples/reference-interface/partitions-2 \
  -output build/examples/reference-interface/solution.vtu
```

`generate_nonmatching.py` 生成两个 Gmsh 文件和 JSON 形式的合法 YAML 配置。默认 slave 划分为 `2*master`；`master=2` 得到 386 个流体 Tet4、48 个固体 Tet4、153 个独立网格节点。流体界面有 26 个节点、固体界面有 9 个节点，其中一个流体节点实际使用三个非零 donor 权重。内部细化和节点 ID 独立，材料面保持几何相容细分。

关键输入如下；完整流体、网格和固体外边界分量约束以生成文件为准。

```yaml
mesh: fluid.msh
output: solution.vtu
time:
  scheme: be
fsi:
  body: elastic
  dt: 0.02
  steps: 4
  young: 100.0
  poisson: 0.3
  pressure: 1.0
  stabilization_tau: 0.05
  pressure_time:
    amplitude: 0.0
    period: 1.0
    ramp_time: 0.04
  domains:
    interface: reference_projection
    solid_mesh: solid.msh
    fluid_region: 10
    solid_region: 20
    fluid_interface: 2
    solid_interface: 11
    match_tolerance: 1.0e-10
    pressure_tags: [1]
    # 在此保留生成文件中的 fluid_constraints、mesh_constraints、solid_constraints。
```

`fluid_interface` 是 slave，`solid_interface` 是 master。`match_tolerance` 为参考坐标中的绝对长度容差，默认 `1e-10`；应与网格坐标单位一致。它不能将跨越 master 三角形的 slave 面变为合法细分。省略 `interface` 或设为 `matching` 继续使用原有共形匹配路径。

`fsi.output_interval` 默认为零，仅写最终场。需要接受步的时间序列时，在配置中明确设为正整数，例如 `output_interval: 1`。非 HDF5 输出的 `.pvtu` 会引用 generation 子目录中的 pieces；读取器必须跟随 `Piece Source`，不能猜测平铺的 `*_rank*.vtu` 路径。流体与固体的两个 dataset 各自原子发布，驱动在两者成功后登记 PVD；整个二文件组合没有被宣称为单次原子重命名。`mesh_node_id` 和 `algebra_node_id` 保留为 Int64 元数据。参见[生产输出入口](../../src/physics/fsi_output.cpp)与[事务门控](../../tests/verify_nonmatching_output.cpp)。

### 恢复与原生检查

```bash
mpiexec -n 2 build/release/eonsim \
  -case build/examples/reference-interface/case.yaml \
  -partition build/examples/reference-interface/partitions-2 \
  -checkpoint build/examples/reference-interface/checkpoint -stop_after 2 \
  -output build/examples/reference-interface/partial.vtu

mpiexec -n 2 build/release/eonsim \
  -case build/examples/reference-interface/case.yaml \
  -partition build/examples/reference-interface/partitions-2 \
  -restart build/examples/reference-interface/checkpoint \
  -output build/examples/reference-interface/resumed.vtu
```

`fsi_reference_projection_v1` 将该路径与旧匹配模型分开。完整投影行及权重进入网格身份；界面标签与容差进入物理签名。恢复前还验证投影速度、固体位移与 ALE 位移的相容性。强制未收敛和改变容差的恢复均已核验拒绝，旧 checkpoint 未被污染。

原生 `Config::inspect` 分支与实际求解共用分区、接口候选、材料、约束、独立编号和图准备，返回前不推进时间、不建立历史文件。它输出共同 `ProblemPlan` schema 的实际字段/DoF/图信息，并附投影行与远端支撑计数。固定 scalar/elastic 的 `-dry_run` 以及移动 FSI 的 `-inspect` 已在 MPI2 实际核验。固定算例有 153 个物理节点、26 个 slave 约束节点和 25 个夹持节点，原生报告分别给出标量 102 和位移 306 个独立未知量。

## 3. 固定标量与弹性求解 API

固定消费者使用公共 [reference_interface.hpp](../../include/eonsim/reference_interface.hpp)，可读用户自己的准备分片，并由调用者提供材料、体载荷和边界函数；验证可执行文件只是该 API 的一个使用者。原生 YAML/JSON 的 `fixed_interface` 模型调用同一 API。使用 `python3 cases/recipes/generate.py fixed_scalar --output build/fixed-scalar` 或 `fixed_elastic` 生成可直接求解的完整算例。顶层 `mesh` 指向 slave 网格，`master_mesh` 指向 donor 网格。每侧配置体标签、界面标签、常量材料和可选体载荷。外边界按物理标签给定标量 Dirichlet/外通量或全分量夹持/牵引力，至少一个外表面需给 Dirichlet。该静态入口支持 `-prepare`、MPI 分片求解、`-inspect` / `-dry_run` 以及 ASCII 和 appended binary VTU。C++ API 还接受空间变化的载荷函数和分量约束。

MPI/PETSc 初始化后，全体 rank 以相同顺序调用；选项的标签键集合应在各 rank 一致。网格必须由同一接口几何 prepare 得到，communicator 与分区的 rank/size 必须一致。以下片段使用上述示例的体/边界标签，求解具有非零体源及自然边界的标量问题：

```cpp
#include "eonsim/reference_interface.hpp"

int rank = 0, ranks = 1;
MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
MPI_Comm_size(PETSC_COMM_WORLD, &ranks);
const auto mesh = eonsim::read_partition("partitions-2", rank, ranks);

eonsim::ReferenceScalarOptions options;
options.slave_tag = 2;
options.master_tag = 11;
options.diffusivity = {{10, 1.0}, {20, 1.0}};
options.source = {
    {10, [](const eonsim::Point&) { return -2.0; }},
    {20, [](const eonsim::Point&) { return -2.0; }}
};
options.dirichlet[1] = [](const eonsim::Point&) { return 0.0; };
options.outward_flux[12] = [](const eonsim::Point&) { return 2.5; };
options.solver.relative_tolerance = 1e-12;
options.solver.absolute_tolerance = 1e-13;
const auto result = eonsim::solve_reference_scalar(PETSC_COMM_WORLD, mesh, options);
```

数学约定为 `-div(k grad u)=f`；`outward_flux` 是弱式右端使用的 `k grad(u)·n`。若用户给出的是物理热流 `-k grad(u)·n`，需要转换符号。所有参与体标签必须有严格正有限的 diffusivity；缺省体源和自然边界为零。函数值在真实单元/边界积分点求值并检查有限性。此例的连续解为 `u=x²`，有限元解具有离散误差。

线弹性对应 `ReferenceElasticOptions` 与 `solve_reference_elastic`：

| 选项 | 含义 |
|---|---|
| `materials[tag]` | 线弹性材料，`young>0`、`-1<poisson<0.5`，均有限；此入口不接受 Neo-Hookean |
| `body_force[tag]` | 参考坐标上的三分量体力函数 |
| `dirichlet` | `TraceVectorDirichlet{tag, components, value}`，可选择位移分量 |
| `traction[tag]` | 外法向面上的单位面积牵引，进入弱式右端 |
| `inspect` | 完成真实几何/载荷/布局/图检查后返回，不解线性系统 |

自然数据只能指定在外边界标签上，不在已耦合的两个界面上额外施加一份载荷。slave 节点的本质数据必须与全部已规定 donor 的插值相容；不允许用一个 slave 值约束任意自由 donor 组合。选项不自动为不适定的纯 Neumann 或未约束刚体运动补锚点；调用者应给出适定的边界条件。

结果的 `values` 为物理节点值，owned 在前、ghost 在后；标量每节点一项，弹性按 xyz 排列。`linear.values` 是独立代数向量，不能与所有物理节点一一等同。`trace_jump` 检查物理值相容，`interface_residual` 检查自由测试空间中的界面平衡，`virtual_work_error` 检查转置传递的虚功一致性；本质约束反力不应被误解为自由行残量。

## 4. 并行与分区数据

离线 `read_fsi_domains` 可读取两域全网格，建立 H 后扩充必要 donor ghosts，再由 `prepare_partitions` 写出各 rank 分片。投影分片采用 v4 容器，新增 `reference_projection`、`projection_rows`、`projection_weights`；每行编码一个 slave 和三个 master，权重长度为三。没有本地界面的 rank 可以保留投影标志和零行。旧无投影 v2/v3 数据及对应身份路径保持。

运行时 `validate_distributed_trace` 只对本地拥有的 master 面构建包围盒，allgather 每 rank 六个坐标值，再把点/整面查询路由到 bbox 相交的 rank。接收方在自己的 master 面中搜索并返回必要几何/权重。它同时核验 canonical donor、整面包含、覆盖面积、相反法向和重叠，之后核对已存的支撑。该过程没有在每 rank 重建全接口。

这是明确的分布式候选交换实现，但包围盒目录仍为 O(rank 数)，局部候选搜索仍遍历相关 master 面，覆盖检查也有面配对代价；当前没有测量多节点扩展性。2/4 rank 粗网格实际出现远端支撑，4 rank 合计 40 次远端请求、35 个非零远端 donor 引用。某个细化分区恰好把整个界面放在同一 rank 时，远端计数为零仍属合法布局。

## 5. 实际验证与复现入口

验证依赖锁定 PETSc 3.23.7 Release；固定 PDE 使用 1/2/4 个本地 rank，移动和输出使用 1/2 个本地 rank。本轮只验证相关入口，没有多节点、大规模或性能资格结论。完整门控源码为 [reference_interface](../../tests/verify_reference_interface.py)、[nonmatching_fsi](../../tests/verify_nonmatching_fsi.py)、[nonmatching_output](../../tests/verify_nonmatching_output.py)。

| 检查 | 实测结果 |
|---|---|
| 两材料标量仿射 patch，k=2/5 | 最大节点误差 `2.19e-13`，trace jump 为零 |
| 线弹性仿射 patch | 最大节点误差 `1.64e-14`，自由界面残量小于 `5.90e-13` |
| 受载标量 `u=x²`，网格加密 | L2 误差比 `3.88247`，H1 半范数误差比 `1.96808` |
| MPI1/2、恢复/连续、exact matrix-free/装配 | 物理场最大差均为 `2.22e-16` |
| 全局 Jv | 对装配切线相对差 `2.61e-16`，对中心差分相对差 `1.74e-11` |
| 移动接口 | 最大 trace jump `2.22e-16`，功平衡误差 `6.36e-15`，整体力平衡误差 `8.54e-13` |
| BE 时间细化至同一 t=0.08 | dt=0.02/0.01/0.005 的相邻解差比 `1.88370`，观察阶 `0.91357` |
| 输出与实际 rank-local I/O 失败 | ASCII/binary 物理场差为零；两次 rank1 文件写入失败共同返回，既有文件字节保持，后续完整 generation 成功 |
| 输出恢复 | 新 gate 的 checkpoint/恢复两命令场差为零，PVD 两项引用完整 generation，旧 checkpoint 保持 |

实际数值源码检查点为 `5e0de28b882dce0a91ebeb41e9cd116d1af00760`，对应 tree `9d07c22966b72ef99e38387594336e4f18598269`。随后输出增量 `b79bd00e275c31cd0d7e96fa259aaf21a3332374` 的独立可执行文件 SHA256 为 `6f2d62838ee4502fff2a834ceec659f752df2f7159de3aa1ae4d0e7fd370d233`。原始数值可执行文件在记录摘要前因输出增量重建，未取得原始 binary digest；这里保留其真实源码与命令结果，不把后一个 digest 冒充前一个。

最终脚本的复现入口如下。每次应使用新的 `--work` 目录；仅在修改影响对应行为时选用相关命令，历史成功证据不因文档更新而重跑。

```bash
python tests/verify_reference_interface.py \
  --executable build/release/eonsim \
  --patch-executable build/release/verify_reference_interface \
  --mpiexec mpiexec --work build/verify-reference-interface

python tests/verify_nonmatching_fsi.py \
  --executable build/release/eonsim \
  --mpiexec mpiexec --work build/verify-nonmatching-fsi

python tests/verify_nonmatching_output.py \
  --executable build/release/eonsim \
  --output-executable build/release/verify_nonmatching_output \
  --mpiexec mpiexec --work build/verify-nonmatching-output
```

本地实际执行为固定 gate 成功前缀 7 命令加定向尾部 3 命令、移动 gate 14 命令、输出初始 3 命令加新恢复范围 2 命令，以及旧数值 checkpoint 到新输出二进制的单独恢复和输入守卫探针。没有把这些分段记录写成最终脚本的一次无失败全跑。

保留的首次失败有四类：静态弹性调用传入零密度触发既有 kernel 前置条件；细化分区的测试错误要求必须有远端 donor；HDF5 空可选数据集的测试读取器处理错误；未启用 `output_interval` 却要求 PVD 的测试期望错误。生产修复使静态 kernel 以正密度、dt=0 调用，质量项仍不参与静态算子；其余修正限于测试契约。原失败记录和原始环境/stdout 文件仅留本地，公开摘要保留原因、数值和补验范围。

算法推导见[固定参考迹与单体 FSI 草稿](../../website/drafts/fixed-reference-traces-and-monolithic-fsi.md)。最终集成的 CI 和合并事实由本轮总验收记录维护，不在本文提前宣称。


## 6. 原生接口与补充验收

[原生算例与独立数值收据](../research/data/fem-gen-19-20/native-cli.json) 记录了固定问题 20 条、运动问题 18 条、输出 5 条命令及单独的 MPI2 移动预检查。固定算例将二进制 VTU 解逐节点与串联材料解析解比较，扩散、弹性的最大误差分别为 `9.90e-12` 和 `1.64e-13`。细化比从 2:1 改为 3:1 时检验同一解析能量。细化 MPI2 和标准 MPI4 均含无本地界面面的 rank。

在同一实际变形面上，从两侧三角剖分独立积分仿射压力与切向载荷，并用面积、转置到 donor 的积分节点力、三分量力矩及运动功进行比较。两种划分给出的力矩差最大为 `1.12e-16`。两个自由连续体弹性刚体运动子空间受接口限制后保留 6 个共同模式，标量保留 1 个常量；仅约束一条线的负对照检出第 7 个弹性自由模式。

完全匹配的独立双域分别执行原共形 FSI 与投影 FSI，按参考坐标重建物理场后最大差为 `4.45e-16`。耦合解上的整体、流速、压力、ALE、结构、界面六组扰动均与装配值及中心差分核对。限制 Newton 迭代后，同一个已接受时刻发生 9 次拒步，随后成功接受步长 `3.90625e-5`；以实际步长序列从初态独立重算，输出所有物理场的最大差为零。该结果只涵盖本例的 BE 接口和测试规模。

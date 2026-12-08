# FEM-GEN-14 至 22 的求解入口与验收范围

本轮接续 GEN13，将通用 FEM 规划 §13 剩余的 G2、G3、G4、G6、G7、G8 接入原生求解器。下表说明可运行的离散、测试入口与证据。[PR #109](https://github.com/saitoasukakawaii/EONSim-new/pull/109) 记录集成提交、远端检查和合并状态。[本地集成记录](../research/data/fem-gen-14-22/integration.json) 包含 25 项新增路径检查、10 项既有求解与恢复回归，以及对增强的两项界面测试的专项复验。历史二进制、原始测试版本和公开 Git 对象的对应关系，以及校验方法，见[实测源码索引](../research/data/fem-gen-sources/README.md)。

| 编号 | 实际可用范围 | 复核依据 |
|---|---|---|
| GEN14 | 直边 Tri/P1、Tri/P2 和 Quad/Q1 二维标量 Robin 系数的独立时间表、事件和恢复身份 | [输入实例](../../cases/scalar2d/time_robin.yaml)、[时程与守恒](../research/data/fem-gen-14/numerical.json)、[跨 GEN13 恢复](../research/data/fem-gen-14/restart-compatibility.json) |
| GEN15 · G2 | Tri3 上稳态 Taylor–Hood P2/P1 Stokes，全速度边界、压力积分规范，支持节点和层级速度基、非零边界提升与物理采样 | [稠密参考、三层精度和压力谱](../research/data/fem-gen-15-16/stokes.json)、[MPI2 本地空压力场](../research/data/fem-gen-15-16/empty-pressure.json) |
| GEN16 · G4 | 从独立检验与试探自由度集合建立分布式 AIJ/COO 结构。采样输出保留精确整数 ID，跨进程核对字段结构后发布，新代次写入失败保留原索引。投影 FSI 的时间序列仅登记接受步 | [MPI1/2/4 图与分片检查](../research/data/fem-gen-15-16/release.json)、[时间序列与故障恢复](../research/data/fem-gen-19-20/validation.json) |
| GEN17–18 · G3 | Hex8/Q1 及共用完整四边形面的 Hex8/Prism6 三维稳态扩散，包括 Gmsh 导入、离线分区、混合体单元积分、边界通量和输出 | [三维输入和积分约定](SCALAR_3D.md)、[独立场值、通量与网格细化](../research/data/fem-gen-17-18/validation.json) |
| GEN19 · G6 | 兼容细分的两套 Tet4 域各自保留网格，参考面 P1 投影约束位移或标量，转置传递积分后的对偶载荷。固定标量、弹性均有可直接运行的输入 | [固定接口输入和运动学](FEM_GEN_19_20_REFERENCE_INTERFACE.md)、[原生固定场、匹配极限和刚体模态](../research/data/fem-gen-19-20/native-cli.json) |
| GEN20 · G6/G4 | 参考投影接入流体、弹性结构及 ALE 的同一 BE 单体 Newton 系统，支持压力驱动、拒绝重试、同分区恢复和分片发布 | [移动算例、差分 Jv、时间细化和重启比较](../research/data/fem-gen-19-20/validation.json) |
| GEN21 · G7/G2 | 全 Hex8 的 Q1 几何上采用节点 Q2/Q3；完整组装及张量部分组装配合 Q1 粗空间求解，覆盖面、边和内部模式 | [高阶求解说明](FEM_GEN_21_HEX_HIGH_ORDER.md)、[独立积分及求解](../research/data/fem-gen-21/validation.json)、[12 次完整测量](../research/data/fem-gen-21/measurements.json) |
| GEN22 · G8 | 版本 1 schema、原生 case 解析、inspect/dry-run 计划、命名边界与配置配方。旧版输入可省略版本键 | [能力表与迁移](../schema/README.md)、[原生与 Draft 2020-12 对照](../research/data/fem-gen-22/inspection.json) |

## 运行一个算例

以下命令在仓库根目录执行。将 BUILD 指向已经构建 eonsim 的 Release 目录，算例目录选用新的路径。先查看计划，再生成两进程分区并求解。

```sh
BUILD=build/release
CASE_DIR=build/example-hex-q3
python3 cases/recipes/generate.py hex_q3_partial --output "$CASE_DIR"
"$BUILD/eonsim" -case "$CASE_DIR/case.json" -inspect
"$BUILD/eonsim" -case "$CASE_DIR/case.json" -prepare "$CASE_DIR/parts" -parts 2
mpiexec -n 2 "$BUILD/eonsim" -case "$CASE_DIR/case.json" -partition "$CASE_DIR/parts"
```

将配方名替换为 `fixed_scalar`、`fixed_elastic`、`fsi_nonmatching`、`stokes_patch` 或 `scalar3d_mixed` 可沿同一套命令使用各模型。[全部八个配方](../../cases/recipes/README.md)。

## 数值范围

- **速度与压力。** 在三层制造解网格上，节点速度的两段 $L^2$ 阶为 3.115 和 3.076。三层网格均仅检测到一个常数压力零模态。层级表示与节点表示在同一物理采样点上的最大场差为 $4.03\times10^{-14}$ 以内。
- **混合三维网格。** 针对线性 patch 逐面重建相邻单元的外向通量。在相容 Hex–Hex 和 Hex–Prism 面、MPI1/2 上，最大不平衡为 $8.05\times10^{-13}$ 以内。二次制造解的 $L^2$ 阶为 2，$H^1$ 阶为 1。
- **非匹配界面。** 细侧每个三角面须落在一个粗侧三角面内，参考投影随材料对应关系运输。测试覆盖非零运动中的组装和 matrix-free 作用、中心差分 Jv、受压双向耦合、强制重试和同分区重启。相对中心差分误差为 $1.74\times10^{-11}$ 以内。时间细化观察阶为 0.914；此实现的移动接口资格限于 BE 和兼容细分。
- **高阶成本。** 64 个 Hex8、同一台主机、两个 MPI 进程，每种组合三次冷启动。Q2 完整组装和部分组装总时间中位数为 16.34 和 14.19 ms，Q3 为 47.75 和 36.93 ms。原始记录同时列出迭代、独立残量、峰值 RSS、矩阵结构、几何数据估算和 PETSc 通信事件。更大网格、多节点及 GPU 成本需要分别测量。
- **检查模式。** `-inspect` 的能力按模型列出，计划中的 stage、图和 PC 字段反映该模型实际完成的准备工作。完成态 checkpoint 可以查看；正常恢复求解仍要求有下一步可推进。[原生能力表](../schema/README.md)。

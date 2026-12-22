# Case schema 与原生执行计划

版本 1 的输入结构定义在 [eonsim-case-v1.schema.json](eonsim-case-v1.schema.json)。顶层 `schema_version` 可以省略；省略时原生解析器仍按版本 1 读取，显式写入时只能是整数 `1`。原有 YAML 输入、PETSc 命令行参数和离线分区流程继续使用同一入口。

Schema 描述可移植的 JSON／YAML 1.2 类型、允许键、数组维数、枚举、数值区间和能够静态表达的互斥关系。原生解析器继续负责实际输入语义，`-inspect` 进一步构造对应驱动器真正使用的网格、空间、约束和算子计划。Schema 没有引入表达式语言、通用表单解释器或第二套求解器。

## 导出与检查

```bash
eonsim -schema > case-v1.schema.json
eonsim -case run/case.json -inspect
eonsim -case run/case.json -dry_run
```

`-schema` 不要求 `-case`，标准输出是原始 JSON。构建时从本目录的同一 schema 文件生成嵌入内容；测试逐对象核对命令行导出和仓库文件，防止两份定义漂移。

`-inspect` 和 `-dry_run` 是同一原生检查模式。成功时，普通日志中包含一行 `problem_plan=<JSON>`，随后输出 `status=validated`。版本 1 报告包含：

| 报告项 | 含义 |
|---|---|
| `schema_version`、`mode`、`model`、`native_entry`、`ranks` | 报告版本、原生入口和实际进程数 |
| `mesh`、`physical_names` | 实际导入／分区后的维数、全局节点和单元数、真实单元类型、指纹及物理标签 |
| `fields` | 场名、实际基函数表示、物理分量数、全局代数 DoF 数；高阶场不以几何节点数代替 DoF 数 |
| `constraints`、`graph_entries`、`boundary_facets` | 各 rank owned 贡献规约得到的约束数、实际保留的显式细空间图项数和外边界面数；高阶 `partial_assembly` 不存该图，因此图项数为 `0` |
| `interface`、`operator`、`preconditioner`、`gauge` | 原生驱动器报告的界面、算子表示、PC 策略及零空间处理方式 |
| `time_scheme`、`evaluation_time`、`events`、`stages_evaluated` | 当前检查实际评价的时间层／stage，以及最终事件表；已完成的重启可能没有下一 stage |
| `solver_tolerances`、`output` | YAML 全局求解／接受容差和解析后的输出目标；不枚举所有 PETSc 命令行覆盖值 |
| `restart_supported`、`restart_signature`、`validation_scope` | 此入口的重启能力、当前签名及本次检查的明确边界 |

检查模式完成原生准备和报告中列出的 stage 检查，不执行线性求解／Newton 迭代、不推进时间、不发布场文件，也不写 checkpoint。它不能证明未来所有时间数据均有效，更不能替代实际数值、收敛或重启验证。未来表段仍在实际评价时检查；完整配置仍参与已有的重启签名。

基础 Poisson、scalar2d 和低阶 scalar3d 的 `preconditioner` 明确报告默认 Jacobi 策略，并注明 PETSc 选项在实际求解时应用；它没有声称已 setup 或验证命令行覆盖后的最终 PC。其他入口可以报告其原生准备阶段实际建立的 PC。

投影 FSI 的检查在创建非线性系统、形成每步残量和切线之前返回：它验证真实几何、参考 donor、layout、约束、稀疏图、初始／恢复状态和接口运动学，`stages_evaluated` 因而是 `0`。这个 `0` 与已完成标量重启“没有下一 stage”分别由模型和恢复上下文解释，均不能读作完整算子 stage 已检查。

MPI 检查消费已有分区，与实际求解相同：

```bash
eonsim -case run/case.json -prepare run/parts -parts 2
mpiexec -n 2 eonsim -case run/case.json -partition run/parts -inspect
```

`-prepare` 单独执行；不能把它与 `-inspect` 合并为一个会写分区的检查调用。检查过程只规约计数和小型元数据，不收集全局场或完整稀疏图。

三维独立固体、各材料区域与弹性 FSI 共用 [材料名、参数表与方向约定](../../README.md#三维固体材料)。原生解析额外检查方向的单位长度和模型要求的正交性。

## 版本 1 能力边界

顶层必须有 `mesh`、以 `.vtu` 结尾的 `output` 和恰好一个 physics 块。`layout` 仅支持既有 `semantic_order: entity_first` 与 `storage_order: owner_node`，不把存储重排声明为已实现。

| Physics | Schema／输入范围 | 原生 `-inspect` |
|---|---|---|
| `poisson` | 旧 Tet4/P1 manufactured affine／quadratic 入口 | 支持 |
| `scalar2d` | Tri3/P1、Quad4/Q1、Tri3/P2；既有材料、区域、连续时间表和 BE／BDF2／generalized-alpha 契约 | 支持，两种空间驱动分别准备 |
| `stokes2d` | 真实 Taylor–Hood P2/P1；nodal 或 hierarchical 速度系数；静态二维速度边界 | 支持 |
| `scalar3d` degree 1 | 真实 Tet4/P1、Hex8/Q1、Prism6 及已支持的相容混合；assembled | 支持 |
| `scalar3d` degree 2／3 | 仅全 Hex8 的 Q1 几何；等距 nodal Qp；assembled 或 partial assembly | 支持高阶原生计划 |
| `fixed_interface` | 两个独立 Tet4 域上的稳态标量扩散或小应变线弹性，采用参考构形 Tri3 插值 | 支持，两种物理模型各报告消元后的独立未知量 |
| `fsi` | 既有 matching 路径及 `reference_projection` 独立 Tet4 域；原生 monolithic 约束与投影 | 本轮仅 `reference_projection`；matching 的正常求解不变，检查模式明确拒绝 |
| `fluid` | 固定网格三维不可压流，支持内置通道、标签边界及相容混合体网格 | 支持，检查准备阶段和瞬态重启状态 |
| `solid`、`motion` | 保留既有正常求解输入 | 当前明确拒绝检查模式 |

新 `stokes2d` 和 `scalar3d` 均为稳态入口，顶层 `time`、`time_control` 即使内容为空也不允许；它们不接受非线性 `solver.fields` 或非空 `solver.pc_recipe`。原生 PETSc 选项的完整支持情况由各驱动器决定，不以 schema 中未出现这些命令行选项推断为禁止。

### 独立三维流体

`fluid.mode` 可选 `stokes`、`steady` 或 `transient`。前两种只求解一次，`time_control.step_sizes` 和 `time_control.events` 必须省略或为空数组。瞬态支持 `be`、`bdf2` 和 `generalized_alpha`，步长与事件规则见[时间离散说明](../development/TIME_INTEGRATION.md)。

`-inspect` 通过 `solve_fluid` 准备网格、材料、速度与压力自由度、边界约束和稀疏图。每个节点有三个速度分量和一个压力分量。约束数按节点合并重复的速度条件，并包括实际使用的压力定标行。`gauge` 取 `point`（定点压力）、`mean`（体积均值归零）或 `none`（法向速度开放）。内置通道默认采用定点压力，牵引出口无需定标。`graph_entries` 统计各进程拥有的 AIJ 行中的全局图项总数。

`fluid_domains` 和 `closed_fluid_domains` 分别报告连通域总数和需要定压的域数。标签流体按共享节点识别连通域，重复使用材料或边界标签不会连接两个腔体。通过相邻面的节点法向积分之和判断自由速度分量能否改变净通量。

有多个封闭域时用 `fluid.pressure_normalization: mean`，每个封闭域增加一行临时压力约束。只有一个封闭域时也可用该域内的 `fluid.pressure_gauge`。全开放时不接受额外定标。内置通道只接受一个连通域。使用 `regions` 时，通道剖面取区域黏度，各区域黏度必须一致。不同黏度要使用显式标签边界。

稳态标签流体在每域检查固定速度分量对六个刚体模态的秩。`domain_min_node` 标识缺约束的域，`unconstrained_rigid_modes` 是缺少的独立约束数。压力定标不能补足速度约束。瞬态流体预检的 `restart_signature` 仍为字符串，单进程是一个十进制签名，多进程用逗号分隔，依次列出从 rank 0 开始的各进程签名。检查点格式不变。

流体检查的 `stages_evaluated` 始终为 `0`。`evaluation_time` 为初始时刻 0 或瞬态 checkpoint 的已接受时间。可检查已到终点的 checkpoint，正常续算仍要求有剩余时间步。检查不评价时间步残量或切线，也不验证实际求解时才建立的预条件器。

### Stokes2D

`stokes2d` 允许 `viscosity`、`velocity_basis`、`manufactured`、`source`、`boundaries`。粘度为正数；`velocity_basis` 默认为 `nodal`，也可选择 `hierarchical`。两种速度系数表示使用同一物理采样场，压力是顶点 P1 并按物理积分归一化。

显式输入中，`source` 是两个标量函数；每个函数可以是常数，或 `polynomial` 的六项系数 `[1,x,y,x²,xy,y²]`。`boundaries` 是非空数组，每项含 `region`、`type: velocity` 和相同的两分量 `value`。实际网格还检查标签存在、角点一致性、速度迹和压力空间的稳定性；schema 无法仅凭 YAML 证明这些性质。

`manufactured: patch` 或 `trigonometric` 由原生入口生成体力和全部速度迹，不能同时指定 `source` 或 `boundaries`。空字符串与省略 `manufactured` 一样进入显式输入模式。

### Scalar3D

`scalar3d` 允许 `diffusivity`、`degree`、`assembly`、`manufactured`、`source`、`boundaries`。正的常量扩散率默认为 `1`；阶数默认为 `1`，组装方式默认为 `assembled`。

| 设置 | 原生含义 |
|---|---|
| `degree: 1` | Tet4/P1、Hex8/Q1、Prism6；只允许 `assembled` |
| `degree: 2` 或 `3` | 全 Hex8 网格上的等距 nodal Qp；允许 `assembled` 或 `partial_assembly` |
| `manufactured: linear`／`quadratic` | 两个阶数范围均可选的原生 manufactured 数据 |
| `manufactured: cubic`／`sine` | 仅 degree 2／3；用于高阶 patch／精度验证 |

没有 `basis` 键，也没有把高阶 Prism／Tet、任意 p、曲边高阶几何、时间推进、checkpoint 或高阶 HDF5 包含在这次能力内。高阶仅 Hex 的限制在原生网格准备时检查；schema 无法从路径字符串判断单元类型。

显式 `source` 与边界 `value` 可以是常数，或十项物理坐标多项式 `[1,x,y,z,x²,xy,xz,y²,yz,z²]`。边界需要 `region` 和 `type: dirichlet|neumann|robin`；只有 Robin 必须带正的常量 `coefficient`。显式模式必须写 `value`；manufactured 模式禁止写 `source` 或边界 `value`，但仍须列出边界类型和 Robin 系数。自然边界数据是完整 conormal／Robin 载荷。

### 固定非匹配界面

`mesh` 指向从侧网格，`fixed_interface.master_mesh` 指向主侧网格。`slave` 与 `master` 各自指定体标签 `region` 和界面标签 `trace`。对于 `model: scalar`，材料为正的 `diffusivity`，外边界可指定标量 `dirichlet` 或 `outward_flux`。对于 `model: elastic`，材料使用 `young` 和 `poisson`，外边界可指定位移或 `traction`，值为三个物理分量。固定问题须有外侧 Dirichlet 约束，采用两侧同一参考投影做强消元。支持的输入及结果可用 `fixed_scalar`、`fixed_elastic` 配方复现。检查报告中的 DoF 数为两侧外边界和从侧 trace 约束消元后的独立数目。

### 非匹配 FSI

`fsi.domains.interface: reference_projection` 使用参考构形上的固定 Tri3 插值，将独立流体迹约束到结构 donor 三角形。完整配置仍包括 `solid_mesh`、两侧体域和界面标签、`pressure_tags` 及三组分量约束；域必须配合 `fsi.body: elastic`。

该入口要求 BE（可省略顶层 `time` 使用默认 BE），目前不接受 RCR outlet。它不把任意穿越的三角剖分、间隙界面、随动 donor 重搜索或重网格解释为支持。真实 donor 覆盖、兼容细分、非负且归一化的权重、参考坐标重现、远程 donor ghost 和跨域约束由原生路径检查；顶点／边上的合法插值行可以有零权重。移动 monolithic FSI 沿同一固定参考映射推进，而不是每步重新匹配两个移动表面。

## 哪些性质仍由原生输入／网格检查负责

Schema 对所有解析器的允许键提供结构覆盖，保留旧模型的输入入口；它不完整重写旧模型全部上下文语义。以下情况必须由原生检查判定：

- 物理名与数字标签的同义别名、重复覆盖、全局存在性和区域材料实际支撑。
- 几何正向、闭单元 Jacobian 证书、完整相容 facets、连通性及 MPI owned／ghost 闭包。
- 时间样本严格递增、周期端点闭合、事件容差和实际时间层的有限算术。
- 空间仿射容量／扩散／反应／Robin 在实际闭支撑上的正性，以及有效系数乘积溢出。
- 边界交点、压力 gauge、不可压空间稳定性、纯 Neumann 相容性和实际投影约束。

JSON 数值不能携带 NaN／Inf；YAML 中的非有限数值仍由原生解析器拒绝。Schema 按已解析的 JSON 类型工作，不模拟 yaml-cpp 的历史字符串转数值规则。使用 YAML 1.1 的工具可能把 `1e-10` 读成字符串；转换时应使用 YAML 1.2 解析器，或者使用生成配方的 JSON 输入。该工具差异不改变旧 YAML 在 EONSim 中的正常读取。

## 维护与验证

[GEN14–22 来源映射和回放命令](../research/data/fem-gen-sources/README.md) 对照各阶段实际测试源码、公开 Git 对象、二进制 SHA-256 与数值收据。

[结构检查](../../tests/test_case_schema.py) 只依赖 Python 标准库。它检查所有本地 `$ref`、版本／physics 唯一性，并从 `src/core/config.cpp` 的每个 `keys(...)` 调用提取允许键，与 schema 中的对象逐一核对。新解析键没有同步 schema 时，检查会失败。可以打印当前源码实际键清单：

```bash
python3 tests/test_case_schema.py --list-native-keys
python3 tests/test_case_schema.py
python3 tests/verify_case_schema.py --exe build/eonsim --mpiexec mpiexec --work build/schema-check
```

原生 gate 对照 `-schema`、合法与非法配置、实际网格能力、串行／MPI 计数、`-dry_run` 等价性及无输出／checkpoint 变更。它复用各模型的真实准备入口，不以 schema 验证通过替代原生检查。

需要独立验证 JSON Schema 规范语义时，可在已安装标准 `jsonschema` 实现的环境显式加 `--qualify-jsonschema`。这一步调用 `Draft202012Validator.check_schema` 并对相同的输入正反例分类；默认 CI 不新增未锁定依赖，也不携带自制 schema 解释器。只有实际运行记录才能支持“本轮通过”的结论。

可运行输入及生成命令见 [recipes](../../cases/recipes/README.md)。各模型的数值误差、收敛、矩阵作用和重启证据仍归对应专题 gate，schema／inspect 不是这些数值结论的替代品。

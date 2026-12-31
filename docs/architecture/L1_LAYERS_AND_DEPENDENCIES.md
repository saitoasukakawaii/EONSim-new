# L1：模块边界与依赖

状态：采用。ARCH-02–06 已按下述职责建立具体模块与独立编译目标；未实现的通用 FEM 扩展仍按实际需求推进，不预建全部目录或类。实现和验收范围见 [ARCH-02–06](ARCH_02_06_REFACTOR.md)。

2026-10-30 扩展设计见 [通用 FEM 规划](GENERAL_FEM_ARCHITECTURE_PLAN.md)。新增职责明确拆分拓扑、几何、有限元空间、DoF/约束、时间映射与执行计划；物理语义、存储排列和预条件分组互相独立。现有 Tet4 路径继续保留；G0B/G0/G5/G1 已在 PR #23 交付，G2/G4 已有必需子集及 #27–#29 二维 P2 标量；完整通用目标仍为规划。#51–#59 的装配与求解实现状态见 [当前能力矩阵](../development/CURRENT_STATUS.md)。具体边界见 [集成验收](../development/FEM_INTEGRATION_VALIDATION.md)，不建立第二套后端或预建全部类。

## 当前范围与技术栈

| 项目 | 当前决策 | 扩展触发条件 |
|---|---|---|
| 平台 | Linux 为主验证平台；另有授权 WSL2 验证记录，原生 Windows 未验证 | 真实部署需求再补平台，日常只验证当前主工具链 |
| 语言/构建 | C++17、CMake、Ninja，Debug/Release 独立构建 | 可选 `release-cuda` 使用 CUDA C++17 和独立目录 |
| 数值后端 | PETSc 实数双精度 Vec/Mat/KSP；非线性求解直接接 SNES，时间推进保持薄驱动 | 第二个后端有明确收益时才建立后端抽象 |
| 网格 | Gmsh 2.2/4.1 ASCII 子集。独立三维流体、固体、给定运动的 ALE、单体 FSI 和一阶三维标量使用共形 Tet4、Pyramid5、Prism6、Hex8。二维标量可用相容 Tri3、Quad4 | FSI 参考投影限 Tet4。共形单元须共享完整的面，禁止隐式剖分 |
| 分区 | METIS 离线分区；串行预处理输出各 rank 的 HDF5 分区包 | 全局预处理内存成为瓶颈，再引入并行读入/ParMETIS 或 DMPlex 路径 |
| 离散 | [一阶体单元](../development/VOLUME_FE.md)按拓扑分批。离散层提供形函数、几何导数、积分权和度量。物理层使用同一弱式，可对仿射单元精确积分。材料和历史按原单元索引访问 | 高阶标量能力不能推及高阶流体和固体 |
| FSI | monolithic 单轴刚体及弹性体；共形 ALE，BE/BDF2/共同 stage generalized-alpha | 分离式耦合、6-DoF、非匹配按需加入 |
| 配置 | 一份 YAML＋PETSc options；解析一次后变为强类型结构 | 不建立通用表达式语言或运行时对象仓库 |
| 输出 | 分区 VTU/PVTU 可视化；HDF5 存分区与状态 | I/O 实测占比明显时再引入并行 HDF5/聚合写 |
| 并行 | MPI 优先，默认每 rank 单线程 | 部分装配支持 OpenMP，[CUDA 路径](../development/CUDA_COMPUTE.md)按需启用 |

依赖尽量通过 CMake imported targets 和机器本地配置接入，不把机器绝对路径写入公共配置。先固定一套能用的 PETSc/MPI/BLAS 组合，记录版本；不为每个开发提交重建所有依赖。PETSc 自带能力可满足时，不直接再集成一套相同求解库。

### BLAS 与 LAPACK 后端选型

| 构建目标 | 选型原则 |
|---|---|
| Intel CPU | 优先采用 Intel oneMKL。 |
| AMD CPU | 优先测试 AMD AOCL，保留 OpenBLAS 作为对照和备选。 |
| 通用发行版本 | 默认采用 OpenBLAS，允许用户在构建时切换数学库。 |

在目标 CPU 上比较后端时，固定 MPI 进程数、每进程线程数和求解容差，核对数值结果与完整算例耗时。构建选项见 [README 的依赖与代码结构](../../README.md#依赖与代码结构)。

## 最小架构与数据约定

### 目录与依赖

| 路径 | 当前职责 |
|---|---|
| `src/main.cpp`、`include/eonsim/` | 应用入口与具体公共类型/接口 |
| `src/core/` | 配置、波形和共享 PETSc 错误传播；分别属于 config/runtime 目标 |
| `src/mesh/` | 输入、分区、局部网格和边界标签 |
| `src/fem/` | 几何/空间与分布式 DoF/约束布局；分别属于 geometry/fem 目标 |
| `src/algebra/nonlinear/`、`linear/`、`preconditioner/` | 非线性验收/回调/workspace、线性策略/迭代改进与 PC 生命周期 |
| `src/algebra/multigrid/` | 粗空间、传递、层级、粗解、cycle 与诊断；public adapter 留在 algebra 根目录 |
| `src/physics/`、`src/physics/fsi/` | 局部物理核、驱动与 FSI 装配/边界/RCR/接受状态；`fsi.cpp` 调度时间推进与提交 |
| `src/io/` | 分区结果、checkpoint 与并行输出 |
| `cases/`、`tests/` | 可运行输入与数值/兼容性验证 |
| `benchmarks/`、`research/experiments/` | 显式执行的性能测量与研究驱动，旧脚本路径保留兼容入口 |
| `cmake/`、`scripts/cloud/` | 依赖/目标声明与构建验证自动化 |

下图是细分 CMake 目标之间的 PUBLIC 依赖；共同 headers/build-options 和外部库见后表。箭头表示依赖，不是执行顺序。应用通过 core 组合全部实现，底层不反向依赖驱动。

```mermaid
flowchart TD
  P[physics] --> A[algebra]
  P --> K[kernels]
  P --> C[config]
  P --> I[io]
  A --> F[fem]
  A --> R[runtime]
  F --> R
  F --> M[mesh]
  M --> G[geometry]
  K --> G
```

目标以 `EONSim::` 为公共别名，声明在 [EONSimModules.cmake](../../cmake/EONSimModules.cmake)。模块按可复用依赖边界划分，不要求一目录对应一库。

| 目标 | PUBLIC 内部依赖 | 外部依赖与可见性 |
|---|---|---|
| `runtime` | — | PUBLIC PETSc、MPI，可选 PRIVATE CUDA runtime |
| `geometry` | — | 无 PETSc/MPI/YAML/HDF5/METIS |
| `config` | — | PRIVATE yaml-cpp |
| `mesh` | geometry | PRIVATE METIS、HDF5 |
| `fem` | runtime、mesh | 通过 runtime 使用 PETSc/MPI，不依赖 solver |
| `algebra` | runtime、fem | PRIVATE BLAS/LAPACK，可选 CUDA runtime、cuBLAS、cuSPARSE |
| `kernels` | geometry | 无 PETSc/MPI/YAML/HDF5/METIS |
| `io` | — | PUBLIC MPI，PRIVATE HDF5 |
| `physics` | algebra、kernels、config、io | 可选 PRIVATE CUDA runtime |

共同公开要求为 `EONSim::headers`、C++17 和 `eonsim_build_options`；后者保留原 Debug/Release、SIMD 与可选 OpenMP 编译约定。`EONSimHDF5` 显式携带 MPI 使用要求，适用于 parallel HDF5 的头文件和链接。静态模块的 PRIVATE 链接依赖由 CMake 传给最终链接，不要求调用方手写依赖列表。

每个实现由所属 OBJECT target 编译一次，细分 STATIC target 服务独立消费者。`eonsim_core`/`EONSim::core` 继续聚合全部对象，`eonsim` 链接 core；默认静态构建的完整 `libeonsim_core.a` 保留旧 replay 工具的直接链接方式。公开头仍在 `include/eonsim/`，`src/` 中的具体 context、workspace 和实现头不导出。当前独立消费者和 67 个对象的归档兼容证据见 [ARCH-02–06](ARCH_02_06_REFACTOR.md)。

研究/性能入口归属见 [entrypoints.json](../../research/entrypoints.json)。生产默认、经验证的可选算法、研究组合和性能证据各有明确范围；脚本所在目录不会改变算法默认值或验收等级。

### 首版核心职责

| 对象 | 负责内容 | 不承担的内容 |
|---|---|---|
| `MeshPartition` | 本地单元、所需节点/坐标、边界面、稳定 global ID、owner | 全局未知量、求解器选项 |
| `DofMap` / `FieldLayout` | 字段与分量、单元 DoF、owned/ghost、局部/全局映射、field IS | 时间推进、材料公式 |
| `State` / `History` | 已接受、试算及必要历史；材料积分点历史按需加入 | 自行读配置或切换物理模型 |
| `ElementKernel` | 给定局部几何、状态和参数，产生残量/切线块 | MPI 通信、PETSc 插入、日志和文件 |
| `AssemblyPlan` | 图结构、局部贡献映射、约束处理、矩阵/向量装配 | 改写局部物理公式 |
| `TimeDriver` / `CouplingDriver` | 时间层、统一残量与主 Newton 调度、成功后提交状态 | 单元形函数和材料实现 |

这些名称表示职责，不要求全部做成继承体系。具体类型和普通函数优先；按物理场/单元批次选择 kernel，避免积分点内虚函数分派。局部核首版只需“残量”和“残量＋切线”两条入口；`Jv` 待 matrix-free 需求出现后再加。

独立流体、独立固体及 FSI 使用相同局部核；独立驱动只负责其配置和求解流程。单体 FSI 直接组合残量/切线，不把独立驱动的“前进一个时间步”函数当作耦合回调。刚体 DoF、ALE 与接口布局的具体约定见 [单体 FSI](L2_MONOLITHIC_FSI.md)。

**一次确定的约定：**

- 全局网格/DoF ID 用 64 位；PETSc 的 `PetscInt` 配置与所需规模一致。局部紧凑索引可以用 32 位，初始化时检查可表示范围，禁止反复隐式窄化。
- 数组存储 `owned` 在前、`ghost` 在后。全局代数编号按 rank 的 owned 区间组织，字段顺序由 `FieldLayout` 显式记录；不要假定全局 field-major 与每 rank 连续所有权自然兼容。
- mesh ID 与重编号后的 algebra ID 分开；共享节点必须有唯一 owner，单元积分也必须只有一个负责 rank。
- 每个 kernel 写明未知量顺序、残量正负号、张量排列、坐标构形、压力约定、单位及时间层。统一使用 SI；首版不构建自动量纲推理系统。
- Dirichlet 约束和非零边界 lifting 统一实现。使用 CG 的问题必须保持对称性；压力规范只在问题确有常数零空间时施加，不重复添加物理压力条件。

## 复用边界与最小接口

上表是自有小型 FEM 路线的默认选择，不是要求所有项目重造 mesh/DoF。项目启动时，若首个目标算例能由 MFEM 或 deal.II 直接表达且目标集群依赖可用，可选择其中一个承担 mesh/space/assembly，并相应删减自有层。已经选择成熟框架（如 MOOSE、Kratos、4C）的项目优先按其扩展点增加应用。不要在成熟框架内部再嵌套本文件的整套自有核心。

首版不建立通用后端基类；具体 PETSc wrapper 和函数即可。第二个后端真正进入实现时，才根据已有调用提炼接口。MFEM、deal.II、libCEED、Kokkos 是不同层级的可选工具，研究它们不等于全部链接。

当前 `geometry` 提供基函数、几何和局部计算；`fem` 提供字段/约束布局、owned/ghost 映射与稀疏预分配，只依赖 mesh 和 PETSc runtime。物理局部 `kernels` 依赖 geometry，不包含 PETSc/MPI 头文件。FSI 装配桥接位于 `physics/fsi/`，可组合布局、局部核和 algebra；algebra 通过回调获得算子作用，不反向包含物理驱动。未来通用 assembly 抽象仍应遵守该方向，避免布局与求解器互相依赖。

FEM-GEN-01 复用上述目标：`src/fem/scalar_element.cpp` 归 `geometry`，
`src/fem/scalar_space.cpp` 归 `fem`，`src/physics/scalar_operators.cpp` 归
`kernels`。`ScalarSpace2D` 是无通信的借用视图，`make_scalar_layout` 的 MPI/PETSc
声明保留在 `field_layout.hpp`；局部基/积分及算子接口不引入这些依赖。
`scalar2d.cpp` 与 `scalar_p2.cpp` 均在 `physics` 消费这些模块，依赖方向不变。

局部核以“几何视图、当前场视图、只读已接受材料历史、参数 → 残量/切线与临时材料结果”为边界。区域和边界使用标签或实体 ID 视图，共享同一 mesh 存储；不要为每种物理场复制整张网格。运行时字符串只在配置/选择阶段解析，积分点循环使用确定类型和连续数组。

`EONSIM_ENABLE_CUDA` 默认关闭。开启后，runtime 负责设备选择，algebra 私有链接 cuBLAS、cuSPARSE 和 CUDA runtime，physics 编译 FSI 与 Hex 的设备核。设备编译单元不引入 MPI/PETSc 头和主机 SIMD 选项，公共有限元接口不暴露 CUDA 句柄。CPU PETSc 仍提供矩阵、PC 和验收。GPU KSP 使用 PETSc 的扩展头，版本变化需专项复核。Kokkos 未接入，若未来采用，再按对应发行版评估 C++ 标准与编译器。

依据：[上游研究](../research/UPSTREAM_ARCHITECTURE_REVIEW.md)。算法及状态细节分别见 [离散算子](L2_DISCRETIZATION_AND_OPERATORS.md)、[耦合状态](L2_MULTIPHYSICS_AND_STATE.md)。


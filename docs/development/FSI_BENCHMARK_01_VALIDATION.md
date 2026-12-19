# FSI-BENCHMARK-01 · 数值验证

## 2026-12-06 · 官方输入的独立启动与冻结验证

在八步资格通过后，作业 827 完成 80 步，828 和 829 分别以半步与四分之一步长走到同一短窗终点。以官方 772 为参考，候选相对 796 的绝对 RMS 在 480 项对照中下降 8.60%–99.91%。时间加密比较选用 779、780、798 的相同容差时间系列，48 项跨程序 RMS 中有 0 项在两次加密中连续下降。各组端点的绝对量、相对量、分区指纹和复现方法见[正式报告](../research/data/fsi-benchmark-01/next-validation/926c8ba-full80-time-refinement.md)。

作业 816 在作业 796 的输入上单独开启 `fsi.svfsi_time_integration`，完成 8 个接受端点。相对同一个 svFSI 772 参考，壁位移首步相对 L2 由 153.65% 降至 0.154%，第八步由 3.843% 降至 0.180%。源码、两个模型的阶段量以及六场数值分别见[时间积分](PIPE3D_STARTUP.md)和[独立端点比较](../research/data/fsi-benchmark-01/next-validation/README.md)。

作业 822 在原始默认时间积分、直接解及 32 rank 分区上截取首个接受步的第一个 Newton 校正。823/824 在该矩阵上分别回放 diagonal 和 nodal，825 独立重建速度直接解、压力矩阵和完整原式残量。两臂均用 50 次 FGMRES 达到相对真残量门槛。数值比较适用于这个校正。[冻结算子与运行协议](PIPE3D_FROZEN_SCHUR.md) · [严格核验](../research/data/fsi-benchmark-01/next-schur-validation/schur-strict-audit.json)

## 当前验收记录

| 检查 | 状态 | 证据 |
|---|---|---|
| 官方文件来源和 SHA-256 | PASS | 10 个运行依赖逐字节对应固定测试提交。README 和 3 个未引用辅助文件另记本地 CRLF 指纹 |
| 原始 VTU/VTP 与 Gmsh 转换 | PASS | 全部 Tet4 单元、边界、标签、朝向、父单元与界面对应。独立 VTK 和 EONSim 读回 |
| 旧材料与 nHK/M94 一致切线 | PASS | 本地 MSVC 优化构建。能量导数、应力方向导数、静力与瞬态 Tet4 切线、纯体积和等容剪切 |
| 同拓扑场比较和原生字段适配 | PASS | 14 项测试，包含解析 Tet4/Tri3 范数、MPI 分片注册、重排、探针和拒收检查 |
| nHK/M94 的 PETSc 3.23.7 Release 定向 CTest | PASS | 作业 773、776，在锁定提交 `4430302` 上的三项测试 |
| 端面交线的 PETSc 3.23.7 Release CTest | PASS | 作业 778，`eb01e63` 的 `domains_verification` |
| 网格方程与回流项的 PETSc Release CTest | PASS | 作业 787，`d3fc827` 的 `fsi_element_jacobian` |
| 官方原始 80 步 | PASS | 作业 772，独立核对日志、归档和三个原始 VTU |
| 双软件独立原式残量 | NOT RUN | 求解器报告的残量已核，无独立矩阵/RHS 重建 |
| svFSI 收紧容差与减半步长序列 | PASS | 作业 779、780 完成，作业 784 完成两个六场比较 |
| 独立时间误差上界及空间误差预算 | BLOCKED | 798 完成第三时间层级全窗，800 完成 80 个共同端点比较。两程序的收敛区间与空间误差仍需验证 |
| EONSim 原始网格候选 `d3fc827` | FAIL | 788、789、792 在首步达到 Newton 上限，无接受步 |
| EONSim 近零应变本构定向回归 | PASS | 795 验证 `ad02a92`，原始网格候选作业 796 已提交 |
| EONSim 候选轨迹与同网格六场比较 | PASS（数据完整性） | 796、803、804 完成 80 个端点和 5,120 个体网格分片核验 |
| 双程序守恒与同精度资格 | BLOCKED | 805 完成端点应力及扫掠通量重建。阶段反力、独立原式及空间误差待核 |

### 2026-12-06 · 原始轨迹复核与下一阶段开发

官方 svFSI 772 和 EONSim 796（`ad02a929`，32 MPI ranks）均完成 80 步。旧 797 后处理在第 80 步对 `accepted_dt == 1e-4` 的判断失败。803 复查四个字段的接受记录、两份 PVD 和全部体分片。新增验收程序按 [TimeStepper](../../include/eonsim/time_step.hpp) 的截步和补偿累加规则复算时钟，并与 FSI 输出的步前时刻加步长、CSV、四块残量及端点 Jacobian 交叉核验。最后一步为 9.9999999999999395e−5，终点为 0.008。[历史收据](../research/data/fsi-benchmark-01/accepted-history-796.json)

804 按参考网格的一致质量矩阵计算相对 L2 差，分母为同一时刻的官方参考场范数。六场的峰值均在首个端点。位移初值为零，首步同时列出带量纲的 RMS，沿用原始输入单位。[逐步六场结果](../research/data/fsi-benchmark-01/772-vs-796-fields.json)

| 物理场 | 第 1 步相对 L2 | 第 1 步绝对 RMS | 第 80 步相对 L2 |
|---|---:|---:|---:|
| 流速 | 20.24% | 0.33585 | 1.04% |
| 压力 | 31.83% | 3463.09 | 0.276% |
| 壁速度 | 33.16% | 0.43522 | 2.46% |
| 壁位移 | 153.65% | 1.02938e−4 | 0.459% |
| ALE 位移 | 126.90% | 6.66484e−5 | 0.532% |
| 界面位移 | 112.04% | 1.02988e−4 | 0.461% |

对两份规范化 NPZ 中全部 22,377 个壁节点，取首步壁位移向量 d 和同端点速度乘步长的向量 h。以节点欧氏内积计算 c=(d·h)/(h·h)。772 的 c 为 0.5104166666666672，‖d−ch‖/‖d‖ 为 7.21e−16 以内；796 的 c 为 1，所测余量为零。首步位移与速度的映射存在实测差异。这个关系尚不能量化压力和后续位移差中各自的时间、空间离散贡献。

| 顺序 | 下一项开发 | 验收条件 |
|---|---|---|
| 1 | 固定输入、网格和求解容差，用两端冷启动初值重建首步壁位移、速度、加速度及 ALE 界面时间层。先做单自由度回归，再评估显式选择的启动配置 | 各阶段量可独立复算，在首步和前八个共同端点逐场报告相对 L2 和绝对 RMS，并核对接受残量、正 Jacobian 和离散界面运动 |
| 2 | 在同网格上为 EONSim 补齐半步和四分之一步长，并对照 svFSI 已有 779、780、798。定位非单调区间，再做空间层级、VMS 及守恒分析 | 同时刻三层级、逐场误差和方向一致的界面反力可复核，列出未进入渐近区间的场与时刻，独立重建原式残量 |
| 3 | P0 同精度门槛通过后按原协议比较性能 | 同核数、绑核、输入和输出频率，两次预热及 AB、BA、AB 三对合格全窗。见[性能协议](FSI_BENCHMARK_01_PERFORMANCE.md) |

800 的 B–C 全窗比较可直接用于第二项。805 按区间重建体积和界面应力，阶段平衡仍需原始离散量。[B–C 全场差](../research/data/fsi-benchmark-01/B-vs-C-full-fields.json) · [端点平衡](../research/data/fsi-benchmark-01/interface-balances-772-vs-796.json)

本地点测编译了 `tests/verify_hyperelastic_element.cpp`、`src/physics/hyperelastic.cpp`、`src/physics/solid_element.cpp`、`src/fem/tet4.cpp`，编译选项为 `/std:c++17 /O2 /DNDEBUG /EHsc /utf-8 /Iinclude`。MinGW 8.1 的标准库头文件先在 `std::filesystem::path` 编译失败，改用本机 MSVC x64 完成同一测试。Release 和 MPI 的结果由实际运行收据记录。比较器和复现步骤见[证据目录](../research/data/fsi-benchmark-01/README.md)。

`4430302` 在 GCC 11.5.0、Open MPI 4.1.8、PETSc 3.23.7 Release 和 OpenBLAS 0.3.29 下验证。`hyperelastic_element_jacobian` 和 `solid_element_jacobian` 在 773 各用 0.02 s。压力测试先遇到网格脚本缺失及 MPI slot 不足，补齐原提交夹具并以两个 MPI slot 重试，776 中 `fsi_pressure_state` 用 46.62 s 通过。复核了 CTest 逐项结果和 1,681 个收据文件的指纹。 [Release 收据](../research/data/fsi-benchmark-01/eonsim-4430302-release-receipt.json)

`eb01e63` 复用上一构建的未变化对象，作业 778 的 `domains_verification` 用 7.59 s。复读两 rank 的 VTU，6 个非交线端面节点对应分量为零，3 个交线节点的最大位移为 0.00244974，网格与结构的交线位移差为零。 [Release 收据](../research/data/fsi-benchmark-01/eonsim-eb01e63-domains-audit.json)

`d3fc827` 的作业 787 增量构建并通过 `fsi_element_jacobian`。实际原始网格分区有 289,925 个 Tet4 和 32 个 rank 分片。作业 788 使用同一 ELF，候选代数控制为 assembled SuperLU_DIST 直接解，保留原始物性及每步输出。 [Release 与分区收据](../research/data/fsi-benchmark-01/eonsim-d3fc827-release-audit.json)

788 的 SuperLU_DIST、789 的基本线搜索与逐项加法、792 的 MUMPS/COO 均在首步第 20 次 Newton 校正退出。三个最终 SNES 范数分别为 5.08e−10、1.43e−9、7.43e−10。原始日志独立提取的线性修正最大相对原式残量低于 3.1e−15。 [失败收据](../research/data/fsi-benchmark-01/eonsim-d3fc827-candidate-failures.json)

作业 794 在旧 ELF 上用五次迭代的 SNES 诊断配置进入步末字段检查，保留最终字段门槛。结构块 RMS 为 3.50e−12，其门槛为 1e−12。网格、压力和速度块均通过，结构块拒收，接受步为 0。修复后的作业 795 通过 Release `hyperelastic_element_jacobian`。独立核对两个收据的文件哈希、Git 树以及 203 个源文件 blob。稳定表达式和测试见[源码审计](FSI_BENCHMARK_01_CODE_AUDIT.md)。 [诊断及 Release 收据](../research/data/fsi-benchmark-01/eonsim-ad02a92-release-and-first-step-diagnostic.json)

## 官方作业 772

node01 在 32 MPI ranks 上以原始输入完成 80 个端点，`sacct` 为 COMPLETED 和退出码 0。svFSI 的实际构建使用 Intel MPI 2021.5、Trilinos 13.0.1 和 GCC Fortran 11.3.0。采样到 32 个不同、单核绑定的 MPI 进程。第 1 步的 `Proc_ID` 在 32 个分区上覆盖全部原始体单元。启动器 elapsed 509.18 s，采样的全 rank RSS 和峰值为 10,749,252 KiB，最大的单 rank VmHWM 为 709,748 KiB。批作业 stderr 留有一条 srun 的 CPU 数提醒，核数以实际进程亲和与分区阵列交叉确认。该配置只用于官方原始复现。 [独立收据复核](../research/data/fsi-benchmark-01/baseline-772-receipt-audit.json)

FS 共 397 次校正，MS 共 317 次校正。重读原始日志记录，80 步最后一次步内归一化残量的最大值分别为 9.43e−7 和 6.75e−5，两块均未达到非线性迭代上限。日志给出的最大线性相对范数分别为 9.99e−7 和 9.99e−5。独立原式残量仍为 NOT RUN。

对第 1、40、80 步原始 VTU 重新计算 SHA-256，核对坐标、分域拓扑、流体和壁速度、压力、固体位移、网格位移与界面迹。抽样均有正网格和固体变形 Jacobian。ALE/固体位移在 7,294 对界面节点逐点相等，包括交线，共用速度也逐点相等。第 80 步流体/固体最小 J 分别为 0.9792252 和 1.0005497。全部 80 步原始输出的文件清单和指纹已保留。 [字段与 Jacobian](../research/data/fsi-benchmark-01/baseline-772-fields.json) · [原始输出 SHA-256](../research/data/fsi-benchmark-01/baseline-772-raw-outputs.sha256)

样本同时报告三个流体边界的绝对外向通量，以及按流体当前面积重建的 Cauchy 牵引合力和按壁参考面积重建的 nHK/M94 一阶 Piola 牵引合力。两侧各用本域外法向。此统计用于核查方向和量级，离散界面反力、阶段质量预算和 GCL 仍需从原始方程与时间历史重建。原生样本到 NPZ 再到六个物理场的恒等比较已通过。

从静止冷启动连接相邻输出端点，在区间内线性重建节点位置与速度。Tri3 有向面积关于时间二次变化，相对流量最多为三次，因此用 Simpson 公式积分。原件第 1、40、80 步做工具复核，四面体体积增量与边界扫掠体积之差的最大绝对值为 5.56e−15（原始体积单位），两份同源输入的流体和固体合力差均为零。这个检验覆盖输出构形与积分一致性，离散时间阶段的 GCL 和反力仍需独立重建。 [复算工具](../research/data/fsi-benchmark-01/audit_interface_balances.py)

在 node01 已逐个读取所有 80 个原始 VTU，并复核清单中的逐文件 SHA-256。全部快照的坐标注册、Tet4 分域拓扑与原始数据一致。全程流体、固体的最小 J 分别为 0.95503345、0.99771761。全部快照的流固界面速度和网格–壁位移差为零，入口、出口交线的结构轴向位移为零。 [80 步原件审计](../research/data/fsi-benchmark-01/baseline-772-native-fields-all.json) · [官方轨迹图](../research/data/fsi-benchmark-01/baseline-772-history.svg)

## svFSI 容差与时间步敏感性

作业 779 保持 80×1e−4，FSI 非线性/GMRES 容差为 1e−8/1e−9，mesh 非线性/CG 容差为 1e−6/1e−7。作业 780 保持两块求解设置并用 160×5e−5 到同一终点。两组没有触及非线性迭代上限。779 有 91 次、780 有 233 次网格 CG 的显示相对值高于 1e−7。FSILS 使用 max(绝对容差，相对容差×初残量) 作为停止门槛，默认绝对容差 1e−10。作业 785 另起八步诊断，将 mesh CG 绝对容差设为 1e−15，38 次网格 CG 的显示相对值全部在 1e−7 内。同一时间窗下原 A 有 9 次超出。独立原式残量验收仍待。 [参考 A 收据](../research/data/fsi-benchmark-01/reference-A-779-audit.json) · [八步诊断](../research/data/fsi-benchmark-01/reference-Aprime-785-audit.json) · [CG 停止公式](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSILS/CGRAD.f#L76)

后处理作业 784 在固定参考 Tet4/Tri3 上应用一致质量矩阵，对 80 个共同终点逐场积分。两组峰值来自各场独立时间点，B 使用偶数步与 A 对齐。

| 场 | 收紧容差的峰值相对 L2 | 减半步长的峰值相对 L2 | 减半步长在终点的相对 L2 |
|---|---:|---:|---:|
| 流速 | 1.44e−8 | 0.1316 | 0.04316 |
| 压力 | 4.55e−9 | 0.4184 | 0.008510 |
| 壁速度 | 4.90e−9 | 0.2612 | 0.05233 |
| 壁位移 | 1.56e−9 | 0.1113 | 0.01064 |
| 网格位移 | 3.77e−8 | 0.09051 | 0.01165 |
| 界面位移 | 1.58e−9 | 0.1194 | 0.01057 |

时间步敏感性在初始压力扰动处最突出。压力在第一个共同终点 t=1e−4 的相对 L2 为 0.41835，全程峰值 RMS 为 4,551.4（原始压力单位）。固定步长收紧容差的观测差远小于减半步长的差。两个时间层级支持差值观测，时间收敛阶、渐近误差上界与求解器相当精度仍待验证。 [字段复核](../research/data/fsi-benchmark-01/svfsi-reference-sensitivity-audit.json) · [压力时间历程](../research/data/fsi-benchmark-01/A-vs-B-pressure-history.svg)

作业 790 以 2.5e−5 完成第三个时间层级的前 32 步。八个共同物理时刻上，流体节点最高压力的相邻差均递减。在 t=1e−4，A–B 差为 35,366.16，B–C 差为 5,874.42，单位沿用输入。此检查覆盖初始峰压。完整终点全场的第三时间层级和空间参考仍待。 [三档起始峰压](../research/data/fsi-benchmark-01/startup-pressure-A-B-C.json)

## 轨迹比较与物理守恒

候选配置见 [official_pipe3d_comparison.yaml](../../cases/fsi/official_pipe3d_comparison.yaml)。将其复制到含审计后 `lumen.msh`、`wall.msh` 的独立运行目录。物理量直接采用原始数值，保留 80×1e−4。EONSim 使用自己的 generalized-alpha 启动及 regular Tet4 稳定化，算例仍须通过时间和空间独立参考。

保留原始 1–80 步 endpoint 文件和真实日志。svFSI 的时间应由日志和步号共同确认。EONSim 的输出与 accepted time 对齐，stage 值仅用于计算阶段平衡。压力按同一外载和自然牵引基准核对。使用固定母网格、域标签、节点对应表以及独立读回的单元连接注册原始同拓扑数据。

| 观测 | 独立核对方法 |
|---|---|
| 流速、压力、壁速度、壁位移、ALE 位移、界面位移 | 同物理时刻在参考 Tet4/Tri3 上，用一致 P1 质量矩阵积出相对 L2 和 RMS。逐步保存节点最大误差及可审计的单元内重心探针 |
| 非同拓扑参考 | 在公共物理点定位母/子网格单元并用 FE 形函数取值，记录覆盖率。用常量和仿射向量验证再现性，再核定保守投影误差 |
| 流体质量 | 在每步当前表面独立积分 q=∫(u−w)·n dA，与体积变化率及离散连续性残量同时报告 |
| ALE 几何守恒 | 对全部流体 Tet4 计算步首、阶段、终点的有符号体积，从同一几何映射重建网格速度。检查离散体积变化与扫掠通量，并报告 J 最小值及位置 |
| 流固界面运动 | 任一端面交线单列。报告同侧物理位移、速度以及 fluid/solid、mesh/solid 的差 |
| 流固界面力 | 用同一正方向、表面构形和面积测度，从完整的双域残量分别重建离散界面反力。独立用流体 Cauchy 应力和壁一阶 Piola 应力报告逐面牵引与合力 |
| 固体与力学功 | 检查 J>0、约束分量和最大位移。按阶段匹配外载功、动能、应变能、黏性耗散、边界通量和可测的算法耗散 |
| 原始方程残量 | 用原始或经证明等价的矩阵与 RHS 复算线性真残量，逐物理步检查完整非线性残量、块停止原因和重试。日志中的 Krylov 通告另行核对 |

## 误差预算与准入

保留原始 svFSI，另起目录做紧化线性/非线性收敛的配置，保持物性和边界。分别在固定空间网上用 Δt、Δt/2、Δt/4，并在固定小步长下做至少三档可注册空间层级。EONSim 进行对应时间和空间收敛。输出包括同一时刻全场、入口至出口的传播与相位、界面功和守恒误差。

预算分量来自实际分辨率和可重演证据。逐场、逐时间窗口评估代数误差、时间误差、空间误差、投影误差和输出精度。用相邻差在递减且相容的区域估计观测阶和外推余量。零参考范数报告绝对误差。任一分量还处于非渐近区间时，标为 BLOCKED 并继续细化。所有预算量在同单位、同范数下保守累加，并逐场保留可追溯来源。残量、全部有效步、关键字段注册、守恒、独立数值一致性和离散误差来源六个条件都通过后，再签发 P1 资格。

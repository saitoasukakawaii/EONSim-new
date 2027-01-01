# EONSim-new 当前实现、验证与开发边界

## 2026-12-28 | 共形单体 FSI 的一阶体单元

[使用与复现](FSI_VOLUME_ELEMENTS.md)覆盖原生 Tet4、Prism6、Hex8 和 Pyramid5，两域可用不同的共形组合，界面支持 Tri3 和 Quad4。装配、精确矩阵自由作用、压力辅助算子、重启与两域输出均可处理混合拓扑。CUDA 可选流体体装配。非匹配投影、非线性 ALE 四面体质量保护和灵敏度观察接口仍要求原生 Tet4。

[弹性管对照](../research/data/fsi-volumes/README.md)使用单机 8 个 MPI 进程。约 20 万个流体加实体壁单元下，四轮单步中位数为 Tet4 2.255 秒、Tet4 + Prism6 3.333 秒、纯 Hex8 21.011 秒、四类混合 8.637 秒。对应自由度分别为 213,390、281,744、1,273,353、605,929。固定基础网格后，前两组与纯 Hex8 均为 213,390 个自由度，装配中位数为 0.431、0.416、0.399 秒/步。仅测了启动期四步。

## 2026-12-26 | FSI Schur P0

[Schur P0](../../benchmarks/kernels/fsi_server/SCHUR_P0.md) 已有显式选项。CPU 快照验证完成，两网格的正式选优待三轮对照。未改变生产配置。

## 2026-12-26 | 可选 CUDA 计算路径

[构建、算例和实测](CUDA_COMPUTE.md)覆盖 AIJ 的 CG/FGMRES、高阶六面体部分装配及单体 FSI 流体体积分与切线。`-eon_gpu` 和 `-fsi_gpu_assembly` 可分别启用。CPU PETSc 负责原方程验收，复杂预条件器可在主机执行。已在一张 RTX 4060 Ti 上做 1/2/4 进程弹性 FSI 对照和双进程跨后端续算。多卡、多节点和生产 FSI 加速比未验证。
## 2026-12-22 | 固体求解数值审查修复

截至 `891bf7c`，弧长校正统一缩放力残量、切线和 Jv，静力初始解会检查各连通体的支撑。固体标签模式拒绝混入内置牵引或速度类型。小应变、刚转、压缩纤维、坐标平移、延时重启与损坏历史均有回归，见[会话记录](CODEX_SESSION_LOG.md#2026-12-22--固体求解数值审查修复)。本地最多 4 进程。
## 2026-12-26 | 固体热弹性

`59bba32` 提供[三维小应变热弹性](../../cases/thermoelastic/README.md)。稳态热传导驱动结构响应，瞬态后向欧拉包含体积应变率反馈。已有 1/2 进程回归与 4 进程自由升温对照。验证环境与范围见[会话记录](CODEX_SESSION_LOG.md)。当前使用均匀各向同性材料和准静态力学，尚无有限变形热弹性与共轭传热。
## 2026-12-26 | 固定网格传热传质

`51d1b7a` 新增 [heat_mass3d](HEAT_MASS_3D.md)，支持给定均匀速度、单溶质、线性反应热、双场独立边界与 VTU/PVTU。四类一阶体单元通过局部检验，Hex8/Prism6 混合网格通过 1、2 进程验算。可选 PETSc FieldSplit。尚未验证高 Péclet 数或多节点扩展性。
## 2026-12-26 | 三维固定网格强制对流传热

`79b8827` 在独立流体上增加可选温度场，支持 Tet4、Pyramid5、Prism6、Hex8、BE、变步长 BDF2 及流体允许的 generalized-α。密度沿用流体分区，热物性为全域常数。已验证局部单元、1 和 2 进程小算例与同分区续算，未覆盖温度反馈及共轭传热。见[使用方法](../../README.md#固定网格流动传热)和[热收支](../../website/drafts/flow-heat.md)。

## 2026-12-22 | 三维独立流体可选压力校正

`5154235` 保留全耦合默认路径。SIMPLE 支持 Stokes、稳态及瞬态，PISO、Chorin、IPCS、RIPCS 用于瞬态。五法瞬态均可选 BE 或变步 BDF2。投影法报告分步收敛和最终原方程残量。牵引出口、压力驱动、混合网格和双进程重启的验证范围见[会话日志](CODEX_SESSION_LOG.md)及[示例](../../cases/fluid/piso.yaml)。

## 2026-12-22 | 流体输入与结果可信度

`bf12493` 已接入稳态逐域刚体约束检查、二维 P2 通量核对、纯 Tet4 星形邻接检查、Prism6 对称求积和并行 VTU 写失败回滚。内置 Poiseuille 只使用统一黏度。非均匀材料请明确给出 `fluid.boundaries`。选测与剩余边界见[流体验证记录](CODEX_SESSION_LOG.md)。

## 2026-12-22 | 三维固体球面弧长法

独立固体的 `solid.arc_length` 支持比例面力、随动压力和指定位移，提供组装与精确矩阵向量积两种路径。StVK 压缩在第 8 至第 9 步越过载荷极限点。仅静力单路径，未验证分支选择及多节点性能。源码 `87fb821`，见[输入说明](../../README.md#静力弧长法)和[验证记录](CODEX_SESSION_LOG.md#2026-12-22--三维固体球面弧长法)。

## 2026-12-31 | SFVEM 非仿射平衡与压力误差

`74b7081` 支持[仿射体力和全域去均值压力](VEM3D.md#仿射体力与非仿射剪切)。完全不可压缩非仿射剪切在两类六面体网格上的压力误差观测阶约为 1。五棱柱与菱形柱混合网格仅有单档验证。

## 2026-12-31 | SFVEM 局部折叠与等容验证

`63a1123` 在[几何体积模式](VEM3D.md#闭合边界体积与混合算子通信)下报告单元 `J_fan_min` 与全局 `min_J_fan`。`min_fan_jacobian` 可显式开启局部拒步。图拉普拉斯面心修正仅用于离线验证。

## 2026-12-31 | SFVEM 几何体积与通信重叠

`4c17831` 支持[闭合边界体积与可选通信重叠](VEM3D.md#闭合边界体积与混合算子通信)。独立压力几何约束限有限变形、静力自适应 SFVEM。两项均默认关闭。见[算子计时](../../benchmarks/vem3d/normal_action.md#同步与重叠通信)。

## 2026-12-31 | SFVEM 随动算子 MPI 验证

`6b7eb1b` 的[随动法向单机强扩展](../../benchmarks/vem3d/normal_action.md#随动法向强扩展)在 120³ 交替刚度网格上测量给定仿射基态的单次算子作用，4 进程相对 1 进程加速 2.14 倍，8 进程回落至 1.16 倍。

## 2026-12-31 | SFVEM 随动面法向

`4e9c038` 新增可选[随动面法向](VEM3D.md#随动面法向)。原双四面体 90° 反例的 β 恢复至 0.522233。限有限变形、完全不可压缩静力自适应 SFVEM。尚无任意变形网格一致混合稳定性证明。

## 2026-12-31 | SFVEM 法向面迹和变形谱

`548b7f6` 支持[法向单自由度与加载步压力检查](VEM3D.md#法向富集与加载后的压力谱)，限完全不可压缩静力自适应 SFVEM。法向模式默认关闭，大转动有失秩反例。参见[单机 MPI 测量范围](../../benchmarks/vem3d/normal_action.md)。

## 2026-12-31 | SFVEM 内面富集

`a390a8d` 支持[共享内面位移节点](VEM3D.md#内面富集与压力秩)，仅限完全不可压缩静力自适应 SFVEM。`--pressure-rank` 为单进程参考构形检查，无稠密谱规模上限，不估计 inf-sup 下界。原始离散仍为默认。

## 2026-12-31 | SFVEM 联合求解和压力谱

`6c759ee` 新增[用户网格压力谱预检](VEM3D.md#检查自有网格的压力谱)，可用 `--pressure-spectrum` 比较实际边界下的压力核。

`189489d` 的[完全不可压缩静力](VEM3D.md#联合求解与压力谱)支持接触 MatShell、位移 GAMG 和压力质量预条件。压力谱回归包含不稳定网格反例，未自动修复压力核，未扩展到独立压力动力学。

## 2026-12-31 | SFVEM 独立压力与接触

`ab90c93` 支持组装无接触静力 u–P₀ 独立压力。位移型 MatShell 可选无接触 GAMG，接触 MatShell 支持组装 P 和向量 Jacobi。各路径边界见[三维固体](VEM3D.md#独立压力与完全不可压缩)。

## 2026-12-31 | SFVEM 向量 Jacobi

`2a85883` 的 `matrix_free_pc: jacobi` 直接构造分布式对角，可与固定或自适应 SFVEM、混合压力及纤维材料组合。默认仍为组装 P。当前无接触，未测大规模内存与时间收益。[配置和边界](VEM3D.md#单元压力和矩阵自由算子)。

## 2026-12-31 | 混合 SFVEM 纤维材料

`fc11739` 将 [SFVEM 混合压力](VEM3D.md#单元压力和矩阵自由算子)扩展到线弹性、三种分裂式 Neo-Hookean、Mooney–Rivlin 和五种纤维材料。支持单元内物理伸长比输出。体积模量必须有限，MatShell 仍需组装预条件矩阵。测试见 `d0d53e6`。

## 2026-12-31 | 自适应混合 SFVEM

`0ccea84` 在 `eonsim-vem3d` 中加入[自适应 SFVEM](VEM3D.md#无稳定项梯度投影)。支持星形凹单元、线弹性和 NHK-QUAD 的有限体积模量混合压力，以及无接触静力和 Newmark 的精确 MatShell。预条件矩阵仍需组装。

## 2026-12-31 | 三维固体 SFVEM

三维固体在 `14b8d5b` 可选 [`formulation: sfvem`](VEM3D.md#无稳定项梯度投影)，采用分片线性面迹，支持线弹性和超弹性。P₂ 仅指梯度空间。每单元最多 22 个顶点且须通过数值秩检验。默认仍用带稳定项的 `standard`。

## 2026-12-31 | 三维 VEM 分区材料

[三维固体 VEM 分区材料](VEM3D.md#分层固体与纤维材料)在 `0460aa9` 支持 13 种本构，单元可用不同的材料、密度和固定参考纤维方向。两接触体可采用不同材料。已核对单元切线、1/2/4 进程材料分配及两进程约化拉伸。完整求解见对应 PR 选测。仍为一阶位移型，未实现混合不可压缩离散。

## 2026-12-22 | 三维 VEM 摩擦接触与并行验证

[三维固体 VEM](VEM3D.md) 在 `b483075` 支持单组面片的摩擦、自接触及可变形双体接触。只处理有效法向投影，接触双方共用一个材料模型。1/2/4 进程进行了[本地强弱扩展测试](VEM3D_SCALING.md)，普通 YAML 输入仍由根进程预处理。多节点规模与全表面碰撞检测未验证。

## 2026-12-22 | 三维多面体固体 VEM

[三维 VEM](VEM3D.md) 与固体 FEM 为独立入口。源码 `3022e3c` 支持一阶共形凸多面体、线弹性、Neo-Hookean、M94 和 StVK、静力分级、隐式 Newmark 与刚性平面无摩擦接触。通过本地 1/2/4 进程小算例及空分区验证。仅根进程读取 YAML，求解中采用分布式状态。无多体接触、重启和多节点性能证据。

## 2026-12-22 · 独立固体求解

`3b15166` 新增[独立固体加载、求解和单元场](../../README.md#独立固体求解与应力输出)。初始平衡可分级加载，撤载支持 BE、BDF2、广义 α。面力与切线一致，矩阵自由算子保留已组装预条件矩阵。17 项 Release 选测通过，范围及限制见[会话记录](CODEX_SESSION_LOG.md#2026-12-22--独立固体分级加载与随动压力)。

## 2026-12-22 | 二维多边形虚拟元

[独立入口和算例](../../cases/vem/README.md)覆盖一阶协调 VEM 的常系数泊松、小应变平面应力和应变、导热向平面应力单向耦合，使用原生多边形 VTU。仅串行、均匀材料、稳态、单位厚度。源码 `c2781c2`，[实测与复现](../research/data/vem-01/README.md)。

## 2026-12-22 · 三维被动材料

`3647726` 支持[三维固体材料表](../../README.md#三维固体材料)的 13 种选择。独立固体支持区域材料，单体弹性 FSI 使用 Tet4。新本构有单元切线、方向乘法及固定系数下的 Young 偏导。已核对一个混合变形下 svFSI 的材料点结果，HO 使用精确开关导数。未验证完整上游算例等价性、空间变化的纤维场或大规模性能。

## 2026-12-19 · 流体与单体 FSI 内核和预条件器

本地源码 `cfa8fcc` 在 `cf243c0` 上加入固定网格几何复用、连续测试节点向量化、单体 Tet4 FSI 的解析速度列和 CPU AIJ 探测。33 项锁定 Release 选测通过。[七组单核对照](FLOW_FSI_PERFORMANCE.md)中直接解场最大绝对差为 1.78e-15。映射流体单元耗时下降 31.3%–33.1%，三组 FSI 下降 18.1%–30.6%。稳态 Tet4 总耗时变化方向不稳定，带压力面 Jv 准备加长实测增加 6.9%。自适应预条件器维持显式启用，单体 FSI 拓扑范围不变。

## 2026-12-19 · 有限元局部内核特化

本地源码 `0d7f51e` 已实现三维一阶标量逐点映射、独立流体与给定 ALE 残量特化、二维标量按单元和边分派、Hex Q2/Q3 固定长度张量收缩。[对照与复现](FE_SPECIALIZATION.md)包含 31 项不同的 Release 选测、8 组单核求解和额外的 ALE 场核对。三维混合一阶标量求解中位数下降 36.48%，纯 Tet4 和纯 Hex8 流体求解中位数分别上升 2.14% 和 1.90%。单体 FSI 的范围未变。

## 2026-12-18 · 一阶三维单元自动识别

源码 `86b0939`。[共形混合网格算例与复现实验](VOLUME_FE.md)覆盖 Tet4、Pyramid5、Prism6、Hex8。独立流体、固体、给定运动的 ALE、Poisson 和一阶三维标量直接读取这些单元。当时单体 FSI 限于 Tet4，后续进展见[共形体单元](FSI_VOLUME_ELEMENTS.md)。以下 `4c6ad91` 是重构前的历史基准。

PETSc 3.23.7 Release 通过 46 项选测，Linux Python 通过 105 项。[记录](../research/data/volume-fe/verification.json)包含三级加密误差以及两种规模的单核计时。Hex8 求解耗时下降，Tet4 不同规模的求解耗时变化在 −6.02% 至 +4.22% 之间。最细混合通道网格流量误差为 0.69%，端面均压差仍偏低 8.40%。

## 2026-12-18 · 原生 Hex8 独立流体与固体

源码 `4c6ad91`。纯 Hex8 + Quad4 支持固定网格不可压流、线弹性和可压缩 Neo-Hookean，保留三线性映射、一致质量、标记面载荷、分区与同分区重启。PETSc 3.23.7 Release 的 16 项选测通过。新增六面体测试覆盖 1、2 进程，尚未接入 ALE、单体 FSI 或混合体流固求解。见[使用说明](HEX8_MECHANICS.md)和[数值记录](../research/data/hex8-mechanics/verification.json)。

## FSI-08 · 2026-12-14 · Explicit Schwarz leaf

Skip GAMG-only option injection for an explicit ASM leaf. Reuse the
collective vote to reject inconsistent LU/ASM requests. Check
verify_pc_plan on 1/2/4 ranks and separate the monolithic RAS control
from the frozen spectral diagnostic. No change to the production default.

## FSI-07 · 2026-12-14 · Rigid-mode Schwarz residual correction

With rigid_ras, form E Q through E^4 Q for E = I - BA from constrained
rigid seeds Q and restricted Schwarz B. Reorthogonalize twice and project
onto at most 24 directions. Refresh on numeric setup. Reject whole-domain
patches. Only the projected solve is replicated. No default change.

Slurm 1213 and 1215, 397c1432, 1027 unknowns, four steps and 2+2 restart
on 1/2/4 ranks, eight patches with overlap two and local LU. Independent
residual ratios below 0.494. Continuous Krylov totals 386/436/536.
1214 rejected strict two-rank rollback parity with fluid GAMG, last step
107 vs 106. Investigate fluid leaves. No performance qualification.


## FSI-03 - Selected linear operator evidence

Use -linear_operator_step N with -linear_evidence_prefix and optionally
matching -fsi_weak_form_step N. Keep the original PETSc four-vector record.
Require every rank's .rows file and the final .petsc marker. EONSimRows1
stores global size, local half-open range, P alias flag, local initial guess
then J rows and distinct P rows as row, count and column/value pairs.
Only assembled unscaled equations without late guess plugins are eligible.
P describes the KSP matrix, not the internal preconditioner factors.
Historical four-vector archives remain incomplete.

## FSI-14 · 2026-12-14 · Swept Tet4 balance

Check signed determinant Bernstein coefficients before integrating moving
face flux over linear segments. Uniform dilation gives 7 versus 6.75 with
midpoint quadrature. Run tests/test_async_fsi_stage_geometry.py. This
diagnostic does not certify the generalized-alpha trajectory or MASS_LIMITS.



## FSI-19 - Reuse the initial Jacobian policy vote

Retain the collective permission in the nonlinear workspace. A successful
reuse already requires unchanged options on all ranks. Save one policy
Allreduce on each retained Schur solve. Neither a tangent nor an acceptance
decision crosses the solve boundary. Keep the configuration safety check.
Exercise a single-rank veto, unchanged veto, removal and subsequent reuse.

## FSI-01 · 2026-12-14 · ALE block derivatives

Separate velocity, pressure and mesh directions and output rows in
verify_fsi_element. Record three central difference scales, gate the
original step and retain the combined regression. Global constraints,
solid interface and history assembly require separate tests.

## PC-II B · 结构单层与局部聚合

PC-II B（2026-12-13）a073278d 在 1111 通过 1/2/4 秩回归，1113 实际结构误差刚体投影范数比 0.9084。1114 rigid 和 1122 restart 60 均首校正触顶，1116 复核原门槛未过。1121 检查结构主块与消元响应。新增 -pc_plan_solid_modes aggregate，仅未缩放 physics；保持默认关闭，不作性能推荐。 1124 和 1126 的四秩单层 GMRES 发生 breakdown。仅对各秩一致确认的可逆数值对角阵用精确对角逆。非对角粗层仍用 GMRES。1131 的 1/2/4 秩回归通过。1133–1137 的 55 行聚合粗层能重现刚体方向，但外层仍触顶。点平滑器不再注入无效 ASM 子选项。 b50918e9 在 1139 通过 1/2/4 秩，1141 未消费选项归零，真残量仍未达标。


## FSI-11 · 2026-12-14 · Packed nodal Schur read map

Store compact node groups in one private vector and reserve the exact
COO pattern size. Preserve the plan, collective coverage validation and
fresh numerical inversion. Check verify_pc_plan on 1/2/4 ranks including
partial groups, empty owners and singular updates. Timing remains unmeasured.

## PC-II A · 冻结方程重放

a444a738 在 Slurm 1117 通过直接脚本回归，与 1109 输出一致。1075 和 1106 首次 J、b 字节相同。原结构方案 100 次触顶，局部算例整块 LU 八次残量比最高 0.496394。未恢复 P、初值或许可计时。


## FSI-17 / FSI-18 - Two adjacent correction directions

Optional -nonlinear_step_predict_history 2 with a positive prediction
ordinal. Reapply the current Jacobian, use two projection passes and
discard dependent history. Recheck the original residual. Preserve the
single-direction default and existing retry and context invalidation.
Slurm 1239 motivates a first-correction experiment. No timing claim.

## FSI-13 · 2026-12-14 · Incremental M94 diagnostic

Use invariants of the displacement gradient to avoid subtracting unit
determinants. Jobs 1175–1176 isolated the expression on eight B80 cells.
Check the standalone function against a 70-digit direct law. Keep the
original FP64 failures, solver and qualification paths unchanged.

## PC-II D · B80 舍入归因

b5f440bf 在 1115 通过 19 项回归，旧字段与 1071 一致。行 93410 在阶段位移舍入出现显著放大，单元 43544 的 M94 偏差最大。1.14925、1.29383 两处 FAIL 均保留。 关联结构证据 431bc885 的 1146 多秩回归通过，1148 仍触顶。1150–1152 在 100 组小例真实结构输入上验证前后平滑和 24 维粗校正，局部基底加一层重叠后仍有 8 组残量未收缩。未推广。


## FSI-10 / FSI-12 - Reuse the lower velocity response

Experimental nodal_correction in the unscaled physics split. Apply LOWER
once, then subtract H B p from the velocity in the PREONLY fluid result.
Reuse the current nodal inverse and reacquire B after numeric updates.
Reject FULL and auxiliary solves. Slurm 1230 found two velocity actions
per outer step even with an independent FULL upper solve. Validate this
replacement with per-object counters and independent residual replay.

## FSI-06 · 2026-12-14 · Local constrained interpolation

Preserve coarse moments by solving in the patch constraint nullspace. Job 1161
reproduced 1157 and reduced noncontracting RHS counts from 6/2/0 to 0/0/0
on one 357-row block (1113/1134/1141). Relative solution errors were
0.08480/0.10938/0.12562. These are Python diagnostics with a frozen
partition. Check the optional C++ setup kernel with verify_monolithic_fsi_mg
before PETSc integration. MPI and production speed remain untested.

## FSI Block PC 验证进展 · 2026-12-13

结构 LU 小算例四步与独立线性残量通过。官方窗口缺 J 许可，保留默认。 [PC-01～18](FSI_PC_8W.md)


## FSI-07 · 2026-12-14 · Frozen structure PETSc regression

The optional verify_pc_plan -pc_test_frozen_spectral replay reads the fixed 357-row
block, 24 moment-preserving modes and 300 RHS via fsi_spectral.py.
Job 1193 passed the prototype at 1/2/4 ranks with one residual restart
inside the shared 100-iteration cap. Keep the negative controls 1187–1192.
Eight overlapping local factors reached 307 rows. This is a small
algebraic diagnostic, not evidence for production scale or FSI acceptance.

## PC-II D · ALE 阶段几何

84ecad4f 在 1120 对 204705 个四面体与 38214 条压力行复核 B80 瞬时关系。末态体积导数与面通量差峰值 3.60e−20。跨时间步质量预算仍待独立审查。

## FSI Block PC 初始记录 · 2026-12-13

PC-01～07 已上传三条开发分支。868 历史 PCApply 80.920 秒，当前候选未编译，J 仍受阻，维持默认。 [PC-01～18](FSI_PC_8W.md)

## FSI OPT-09～13 · 2026-12-08

官方管道物理组合可使用组装 Jacobian 或精确矩阵无关方向导数。Krylov 回收、投影后的谱粗空间和可调预条件器漂移检查均有独立数值对照。各路径实跑的网格、时间步、MPI 数量和耗时见[开发验收](FSI_OPT_09_13.md)。

## FSI-VAL-01 · 官方 ALE pipe_3D 固定步长验证

官方 ALE 管算例保留原始网格、材料、谱半径及时间步。新增的算例配置启用由 svFSI 源码和官方原生场确认的壁域启动映射。各里程碑及六场差值按实际可执行文件和作业记录。[阶段结果](FSI_VALIDATION_01_RESULTS.md) · [两套源码审计](FSI_VALIDATION_01_CODE_AUDIT.md)

2026-12-08，GEN14–22 已具备时变 Robin、混合阶二维 Stokes、混合三维扩散、兼容细分的固定和移动界面、高阶 Hex 求解与原生预检。具体拓扑、时间格式、MPI 范围和可复现输入见[阶段验收](FEM_GEN_14_22.md)。

2026-12-07，FEM-GEN-13 已完成既有二维空间的规定时程非负反应实现与源码验证。矩阵、MMS 和诊断共用 stage 系数，质量历史保持静态容量语义；新表参与事件与完整恢复身份。原源码 CI 111 Release / 74 Python 通过；补充 CI 完整 12 场景反应 gate 与 9 Python 通过，其余 110 CTest 按原来源复用。最终文档及合并状态见 [PR #108](https://github.com/saitoasukakawaii/EONSim-new/pull/108)，[输入、证据和边界](FEM_GEN_13_TIME_REACTION.md)不扩大为时变容量、非线性反应或性能资格。

2026-12-06，ARCH-02–06 已由 [PR #94](https://github.com/saitoasukakawaii/EONSim-new/pull/94) 合入 `aa492c3`。接续的 **FEM-GEN-01** 在开发分支完成共用二维 H1 空间、基/trace 与局部质量/扩散/边界算子，`scalar2d` 和 `scalar_p2` 两条生产路径均已接入。13 项本地 Release CTest 和 35 项 Python 通过，三种空间四步新旧版本及双向重启对照零差；实现提交 `063d2c5` 的[远端 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47660000661)实际通过 88/88 Release CTest 和 57/57 Python，四项必需检查成功；[PR #95](https://github.com/saitoasukakawaii/EONSim-new/pull/95) 因选测映射变更保留人工审查，尚未计入下表的已合入能力。该阶段整合已有 P1/Q1/P2，不增加一般混合空间、通用多物理或三维高阶。见[实现契约](SCALAR_2D.md#共用空间与局部算子fem-gen-01)与[实际验证](FEM_GEN_01_VALIDATION.json)。

## 2026-12-19 · pipe_3D 启动及冻结压力 Schur

[冻结回放](PIPE3D_FROZEN_SCHUR.md)保留 Newton 校正、分区与输入摘要的对应关系。2026-12-19 的整合验证限小型一、二进程算例。下列时间加密与全窗数据出自原作业。

2026-12-06，官方 pipe_3D 候选完成 80 步与两个时间加密短窗。以同一官方参考为基准，六个物理场在全部 80 个端点均比 796 接近；时间加密尚未给出统一的时间阶。[独立报告](../research/data/fsi-benchmark-01/next-validation/926c8ba-full80-time-refinement.md)

2026-12-06，官方 pipe_3D 已在 32 ranks 验证显式选择的 svFSI 时间积分和八步六场对照。默认启动同一首步冻结系统的 physics 压力 Schur 也已在 diagonal/nodal 两臂独立核验，验证启动的作业为 816，冻结比较采用 822–825。[数值范围](FSI_BENCHMARK_01_VALIDATION.md)

2026-12-02，当前整体 pressure-MG 路径在同一 128×1 Release 和同分区的三个正式 C20 配对全部物理合格，单 rank MUMPS 相对 64-rank 终层的配对中位耗时降幅 38.5312%。同一构建的 legacy 正式 A/B 对照由未缩域 64×2 至 128×1 实测缩域子 LU 和 restart 180，中位总耗时 435.44→302.46 秒，达到 30.5401% 的累计降幅。两条已验收路径在同一 128×1 分配直接配对，整体耦合 MG 与 legacy 中位总耗时分别为 817.33 s 和 307.22 s。C224 的新配置从零状态连续验收到第 224 步和 7 s。时间步比较已覆盖 A 网格启动周期和稳定周期。固定 B416、C409 网格各自的 16–128 rank 四步窗均通过。B416 的 32 与 64 rank 启动耗时接近，C409 测得最短时间位于 128 rank。原生 svFSI 完整 B4 仍受流体 FS 校正和全窗时限限制。[范围与证据](FSI_SCALABLE_10.md)

2026-12-01，FSI-SCALABLE-10 在 64-rank C409 取得全部六档耦合粗层冻结资格，三档配置通过四步独立物理验收。已提交的 setup 集体操作合并通过定向 Release 回归。正式 C409/C20 计时、可选预条件器策略和七周期资格沿各自工作流继续。[阶段范围](FSI_SCALABLE_10.md)

2026-12-01，FSI-SCALABLE-09 在 node01 完成 Release 与 MPI 定向验证，并通过真实 B416 冻结和完整非线性 FSI。结构 GMRES/GAMG 基线在首步后续结构方向失效。六模态候选通过 32-rank 冻结原方程并完成原配置 20 步，MUMPS 也完成 20 步。两条接受轨迹均通过同构建和历史 SuperLU_DIST 对照。C409 的 64-rank 冻结及原 20 步完整轨迹也通过。B416 单 rank 粗层 MUMPS 在作业 700 的同分配三组配对中降低中位耗时 22.2550%，达到该工况的 15% 目标。以同一六模态配置的 16 粗层 ranks 为基准。[B416 证据](FSI_SCALABLE_09_B416_AB_REPORT.md)

FSI-SCALABLE-08 以 #87 为基线。678 复现了父通信域画像开关分歧，681 的修复通过全部 12 个 MPI 用例。679 独占 128 核的六个正式 C20 窗口全部合格，子 LU 相对 Jacobi 的两臂中位总时长降幅 1.494184%。680 的原生 FS4 冻结方程在第 17,611 次达到真残量门槛。687 的同构建 B416 MUMPS 通过；迭代 A_ss 在后续结构右端耗尽 200 步，完整外层 reason −11。C409 及结构物理窗未进入。历史与新构建的身份、独立原式及各窗口状态见[第八阶段](FSI_SCALABLE_08.md)。

FSI-SCALABLE-07 的自由结构主块补偿在 641 构建通过 B4/B20、C4，并在 651 构建通过 C409、C4/C20。相同 C20 参考下，128×1 实测缩域的 Jacobi 子 PC 与 LU 子 PC 在 677 的正式总时长中位数为 395.925 与 394.207 s，增量 0.434%。相对最快合格未缩域 64×2 的 442.539 s，累计下降 10.921%，低于 15%。配置和源码边界、原生 FS4/MS4 及历史 C224 的范围见[阶段报告](FSI_SCALABLE_07.md)。

终版实测粗层策略已通过 32×1 的 B20 和 128×1 的 C20，四个 GAMG 子层分别实测为 B 的 42/12/39/10 行与 C 的 13/3/16/50 行，活动子 rank 均为 0。终版 C20 三对正式 T_total 中位 441.720→397.516 s，下降 10.01%，低于 15% 目标。B 启动周期的三档时间步显示面积应变、界面位移的观测 RMS 阶为 1.916、1.928。截至该历史构建，原版 svFSI 的 B4 和整体 pressure-MG 的 B/C 首校正保持开放。[终版验证](FSI_SCALABLE_06.md)

外部 svFSI B4 作业 566 采用 1e-9 的原生 MS 相对容差，首步第四次网格校正用 738 次迭代通过原生缩放判据，首步第四次 FS 及第五次 MS 仍耗尽迭代。780 s 内写出 3 步 RCR，合格窗口为 0。[同方程回放与完整失败收据](../research/data/fsi-scalable-05/native-ms.md)

C20 用相同物理精度比较固定 1e-6 和一套有界 forcing。64 MPI 三对正式中位数分别为 632.851 和 642.805 s，Newton 校正分别为 40 和 82。[C20 等精度计时](FSI_SCALABLE_05.md#合格窗口的正式性能)

FSI-SCALABLE-05 在 CALIBRATED-v2 上已完成 A、B 的独立 20 步验证和 C 的 224 步验证。B20 选定固定 `1e-6`，相对固定 `1e-8` 的正式中位耗时下降 20.67%，A20 下降 3.60%。B20 在相同精度下把四个 GAMG 粗层收拢到各自唯一 owner，Telescope 正式耗时下降 30.02%。64 MPI 的 C224 固定迭代累计 448 次校正、74105 次 KSP 和 6967.30 秒。56 个保存相位、完整历史以及两个算法各自的第六至第七周期稳态判据通过核验。STRICT-v1 保留 B/C 的历史失败。[第五阶段测量](FSI_SCALABLE_05.md)

固定精度的 physics/Telescope 在 A20、B20、C20 的正式中位用时分别为 1.806、37.275、606.148 s。C 的原 64-rank 粗层为 633.107 s，缩至一个粗层 rank 后下降 4.26%。A20 的 pressure-MG 开启 Braess owner 后用时 2.974 s，对应同配置降幅 53.05%。[真实管通信比较](FSI_SCALABLE_05.md#c20-的固定精度粗层通信)

在 2026-11-28 第四阶段的 STRICT-v1 记录中，A4 的直接参考已逐校正复核，B 首系统精化后仍超过原残量门槛，C20/32/100/224 和 B/C 外部比值开放。64×2 合成五步的 owner 通路在 0.5M/1M 正式中位作业时间下降 28.57%/24.37%；0.5M 压力粗化配置的 Telescope 16→2 rank 下降 16.90%。[第四阶段验证](FSI_SCALABLE_04.md)

2026-11-27 更新：#69 已合入 `4974cb6`。#70 独立记录了原版 svFSI / EONSim 的匹配资源实测、小管完整驱动周期和 MG 逐层剖析。采用与开放门槛见[第二阶段报告](FSI_SCALABLE_02.md)。

2026-11-30 第八阶段起点 main 为 [45e5f55（PR #87）](https://github.com/saitoasukakawaii/EONSim-new/pull/87)。本页是活跃状态入口；历史设计、实验记录、开发日志和网站草稿保留其原始日期、源码及测量语义，不代表当前默认设置。

## 能力矩阵

FSI-SCALABLE-01 的独立开发分支证据见[整体求解与单节点性能](FSI_SCALABLE_SOLVER.md)。该研究从最新主线 `04e2af9` 起步，含原配置对照、显式压力粗化、粗层 MPI 重分布及双路 EPYC 上的网格试跑。下表记录已进入主线的能力。

| 方向 | 当前已合入的实现 | 证据与限制 |
|---|---|---|
| FSI 科学验证与 ASYNC | 现场 Slurm 回放、分区身份核对、外部原件核验、restart 参数探针 | [FSI-AUTO-01～12](FSI_AUTO_01_12.md) 938 回放 2/2、941 参数 3/3。完整新资格和正式性能未放行，保留历史功率及 FS4 失败 |
| FEM / 时间 | 三维 Tet4 多物理；二维 Tri3/P1、Quad4/Q1、直边 Tri3/P2 标量 Poisson/扩散，含 D/N/Robin 与纯 Neumann；适用 BE、变步 BDF2、generalized-alpha | [二维标量](SCALAR_2D.md)、[时间契约](TIME_INTEGRATION.md)；P2 不等于三维高阶 FSI 或一般混合空间 |
| 单体 FSI | 共形双域、ALE、刚体单轴及弹性体、Neo-Hookean、参考法向组织支撑、压力/流量入口、固定及受限平面移动 RCR 端口、同分区重启 | [生产里程碑](FSI_PRODUCTION_ROADMAP.md)；合成管道及分叉，不等于患者特异性/高 Re/预应力资格认证 |
| 稀疏装配 | 固定 reduced AIJ 图、物理块预分配、默认固定残量 COO、可选 FSI Jacobian COO，独立 test/trial 投影与贡献映射 | [#51](https://github.com/saitoasukakawaii/EONSim-new/pull/51)、[#52](https://github.com/saitoasukakawaii/EONSim-new/pull/52)；该行描述 assembled P 路径；可选精确 matrix-free Jv 及 reduced P 见下文 |
| 单元与运行 | 24 lane 速度/ALE AD + 4 精确压力列，紧凑 AIJ、有界线程批次、参考核/初始切线与合资格 SNES/KSP/PC 会话复用，鲜残量验收 | [#52](https://github.com/saitoasukakawaii/EONSim-new/pull/52)、[#53](https://github.com/saitoasukakawaii/EONSim-new/pull/53)；跨 solve 数值 PC 默认刷新，非所有配置均可复用 |
| FSI Block PC | 语义 physics/quantity/hybrid/added_mass；联合速度 coupled、twolevel、scalar GAMG、aggregate、hypre BoomerAMG、递归 field_amg；完整约束后块的压力 nodal、LSC/BFBt、物理 ALE PCD | [分块 PC](FSI_BLOCK_PRECONDITIONER.md)、[高级 PC](FSI_ADVANCED_PRECONDITIONERS.md)；新方案显式选择，并非全部组合可用 |
| 界面及精度 | 真实界面 mixed Vanka/patch，跨 owner overlap、重叠权重；局部 FP32 LU，FP64 残量细化及 FP64 回退 | [#59](https://github.com/saitoasukakawaii/EONSim-new/pull/59)；此行描述 #59 的根部或 RCR bulk 后校正；#61 起另有整体 MG 每层 Vanka 与可选原生 FP32 层算术 |
| RCR | 外层 port Schur，分开提取实际 U/V，单出口 Sherman–Morrison / 多出口 Woodbury 响应，batched MPI reductions，同代缓存 | [#58](https://github.com/saitoasukakawaii/EONSim-new/pull/58)、[端口 PC](RCR_PORT_PRECONDITIONER.md)；完整隐式 Jacobian 不被替换，近似 bulk 响应由外层 FGMRES 处理 |
| MPI / SIMD | 可选 owned/halo ghost 交换重叠、稳定合并字段范数，连续 AD lane SIMD 与融合累加 | [#55](https://github.com/saitoasukakawaii/EONSim-new/pull/55)、[#57](https://github.com/saitoasukakawaii/EONSim-new/pull/57)；PETSc/MPI 仍在主线程，尚无多节点性能证据 |
| 自适应 PC | 可选数值 PC/USER Schur 复用，漂移/年龄/dt/迭代失效，每次新鲜 J；受限 stale-PC 重建重试，保留原 Newton/function 预算 | [#55](https://github.com/saitoasukakawaii/EONSim-new/pull/55)、[#56](https://github.com/saitoasukakawaii/EONSim-new/pull/56)、[#57](https://github.com/saitoasukakawaii/EONSim-new/pull/57)；强变化动脉仍频繁刷新 |
| 分区和输出 | 稳定分桶、owner 前缀、显式正整数标签成本；ASCII VTU 默认、可选 appended binary 和 collective MPI-HDF5/XDMF 一阶结果输出 | [运行优化](FSI_RUNTIME_OPTIMIZATION.md)、[#55](https://github.com/saitoasukakawaii/EONSim-new/pull/55)；parallel HDF5 构建才支持 HDF5 输出，checkpoint 是独立协议 |
| 整体 FSI MG / matrix-free | #61–#65：混合 Galerkin 层、Vanka/Chebyshev、结构顺应性 Schur、精确 Jv、直接固体方向作用、reduced P、partial assembly/SIMD、native FP32 层算术、W/K-cycle、受控 inexact Newton 与回收 | [整体 MG](FSI_MONOLITHIC_MULTIGRID.md)、[PR #64](https://github.com/saitoasukakawaii/EONSim-new/pull/64)；显式选择，精确 J 与近似 P 分开，outer/coarse/通信仍有 FP64 数据 |
| 鞍点 MG | #65：逐层 pressure/primal 语义、散度约束及压力像闭包、supremizer、Braess–Sarazin、colored/multiplicative Vanka、跨 rank 聚合与分布式 coarse、层级复用、精确细层算子、deflated FGMRES、批量范数归约 | [鞍点 MG](FSI_SADDLE_POINT_MULTIGRID.md)；闭包可能不粗化压力；非完整 harmonic-Ritz GCRO-DR；多节点收益未证实 |

## 使用入口（显式选择，不改变默认）

- `-fsi_coo`：可选 Jacobian COO；默认残量 COO 与 Jacobian 后端独立。
- `-fsi_overlap true`：owned/halo ghost overlap。
- `-nonlinear_adaptive_pc true`：合资格的自适应 PC 数值复用。
- `-vtu_format ascii|binary|hdf5`：结果格式；HDF5 需要 parallel HDF5。
- `-pc_recipe hybrid -pc_plan_velocity_solver field_amg -pc_plan_velocity_coarse_space rigid -pc_plan_schur_approx bfbt`：联合速度物理粗空间与压力 Schur 的一种显式组合。
- `-pc_plan_interface_smoother vanka -pc_plan_patch_precision single`：启用真实界面后校正及局部 FP32；需要实际有效界面。支持条件、选项限制及前缀见[高级 PC](FSI_ADVANCED_PRECONDITIONERS.md)。
- `-pc_plan_rcr_ports true`：需要实际 RCR 端口及支持的根 FGMRES/bulk 配置，详见[端口 PC](RCR_PORT_PRECONDITIONER.md)。

- 整体 MG、matrix-free、reduced P、原生 FP32 与 #65 鞍点路径的准确参数和不兼容组合见 [整体 MG](FSI_MONOLITHIC_MULTIGRID.md) 与 [鞍点 MG](FSI_SADDLE_POINT_MULTIGRID.md)，不将全部组合设为默认。

## 已核对的最新证据

以下均为已合并 PR 的既有记录，不是本次文档审查重新执行的数值测试。

| PR | 已交付与主要证据 |
|---|---|
| [#51–#53](https://github.com/saitoasukakawaii/EONSim-new/pull/53) | 装配和 runtime；#53 的初始切线复用每 10 步 J/USER 30→20，配对 wall 中位下降 12.06%–25.59%，默认新旧及线程/COO 对照收益混合。 |
| [#54](https://github.com/saitoasukakawaii/EONSim-new/pull/54) | 78/78 物理运行，656 接受步，1,282 线性修正；scalar GAMG/rigid twolevel 的小样本并非稳定加速。 |
| [#55](https://github.com/saitoasukakawaii/EONSim-new/pull/55) | 112/112 网格对照，703–17,839 DoF、1/2 rank，560 步、1,120 修正；J 更新 10 不变，USER 更新 10→2–3；20 配对 SIMD 核中位下降 30.99%–34.58%，字段归约 6→3。MPI 整程序时间波动跨零。HDF5 较大输出约 19.66 万单元，较 ASCII 快但此主机慢于 binary。 |
| [#56](https://github.com/saitoasukakawaii/EONSim-new/pull/56) | 5/5 定向 Release、6/6 动脉对照，修复重试预算；无新增性能结论。 |
| [#57](https://github.com/saitoasukakawaii/EONSim-new/pull/57) | 43/43 Release、44/44 Python 源码 CI；16 配对运行，2 rank 线性时间中位 −4.49%，整程序 wall 波动跨零。 |
| [#58](https://github.com/saitoasukakawaii/EONSim-new/pull/58) | 65/65 Release、54/54 Python 源码 CI；13 次 FSI、43 接受步，端口代数/物理对照；未证明普遍加速。 |
| [#59](https://github.com/saitoasukakawaii/EONSim-new/pull/59) | [源码 CI 45787454655](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45787454655) 85/85 选测 Release、54/54 Python；最终受影响 PCD 38 次真实求解、108 步、225 修正，最坏真残量/门槛 0.00927309。2 rank 三档 703/2299/5367 DoF：nodal 82/99/131、BFBt+patch 94/109/140、PCD+patch 144/166/225 外迭代；FP32 局部因子数组 216272→108136 字节。均不能外推为网格无关、全局内存减半或稳定加速。 |
| [#61](https://github.com/saitoasukakawaii/EONSim-new/pull/61) | 95/95 Release、54/54 Python 源码 CI；28/28 物理求解，整体混合多重网格、精确 Jv、逐层平滑与粗层聚合。 |
| [#62–#63](https://github.com/saitoasukakawaii/EONSim-new/pull/63) | #62 42/42 Release、6/6 Python；11/11 物理对照；方向核局部改善，但 whole-process wall 未稳定改善。#63 归档既有证据。 |
| [#64](https://github.com/saitoasukakawaii/EONSim-new/pull/64) | reduced P、partial assembly、FP32、原算子残量守门、回收与扩展基准；9/9 严格网格和 15/15 物理轨迹通过，近网格无关及多节点资格仍 OPEN。 |
| [#65](https://github.com/saitoasukakawaii/EONSim-new/pull/65) | 83/83 Release、54/54 Python 新执行源码 CI；48/48 物理及 18/18 网格有效记录（含明确来源的未受影响复用）；703/2299/5367 DoF，colored Vanka 最大网格单次总求解时间下降 34.46%；全开组合耗时增加 69.97%、最大 rank RSS 增加 86.19%；最优迭代增长比 1.7037，未达 ≤1.3。 |

历史 B/G 阶段验收及最新 HPC 研究的环境不同，不相加为一次测试。正确性部分覆盖 1/2/4 rank；合成曲管曾通过 8 个本地 MPI rank；32 分片准备和 19.66 万单元输出不是 32-rank 或同规模 FSI 求解。没有新的多节点/GPU/百万 DoF 生产规模结论。CI 执行数和历史复用数须分开统计。

## 仍待完成的目标（建议优先级，非已批准工期）

1. P0：在真实物理网格系列上建立迭代增长与 time-to-solution 门槛，优化 field AMG/PCD/BFBt，改进粗层和界面处理，确认附加质量强耦合收益。区分 #59 根级 patch 与 #61–#65 已实现的层级平滑；继续优化压力粗化与层级成本。
2. P0：真实单机强/弱扩展及多节点基准，分开测量装配、PC setup/apply、通信和 I/O，报告 rank 最大内存；扩大密度比、时间尺度及长周期。
3. P1：患者几何、预应力、材料标定及网格/时间收敛；任意移动端口、跨分区重启、非共形接口等按目标问题单独验收。
4. P1/P2：继续按测量优化已实现的可选 mixed precision、matrix-free/partial assembly 与粗层；AMR、高阶三维和 GPU 等尚需相应的独立开发与验收。

当前任务、具体失败和历史上下文：[队列](CODEX_TASK_QUEUE.md) · [进度](CODEX_PROGRESS.md) · [会话记录](CODEX_SESSION_LOG.md) · [路线](ROADMAP.md)。原始证据：[HPC 五项](../research/data/hpc-five-track-2026-11-26/README.md) · [RCR](../research/data/rcr-port-2026-11-26/README.md) · [高级 PC](../research/data/fsi-advanced-2026-11-26/README.md)。

## CLOSURE-01/02 · 2026-12-13

06ad2ee 在 89d2641 的 ALE 三次通量制造例上增加弱式舍入顺序对照。Job 1038 离线复核仍 FAIL，未改生产代码或门槛。继续检查阶段位移增量表达及区间质量预算。详见 [诊断记录](../development/CLOSURE_01_02.md)。

## CLOSURE-03/04 · 2026-12-13

Job 1039 在 2e726cf 上复核四个 32 秩功率重放步。缺历史 8 秩逐项证据，保留跨布局 FAIL。独立反推 C4 加速度系数，C20 逐步历史仍有缺口。[范围及误差表](../development/CLOSURE_03_04.md)

## CLOSURE-05/06 · 2026-12-13

89fb413，Job 1040 复核五截面和单步 RCR 端口。静压差误差 2.644% 仍 FAIL，端口功率误差 −1.80e−19。继续审查端部离散残量及含支承、非零边界的全系统预算。[核验记录](../development/CLOSURE_05_06.md)

## CLOSURE-07～12 · 2026-12-13

a764ffb8 的证据冲突检查和四任务账本回归通过。862～865 的分区身份缺失，941 仅复用配置检查。保留 946 UNKNOWN，生产双轮未运行，正式性能未放行。参见[阶段资格审查](../development/FSI_QUAL_12_FINAL.md)。

## CLOSURE-01 追加 · 2026-12-13

86209c4，Job 1041。先对节点历史取差再作时间映射，候选相对高精度偏差约 −1.57e−15，历史 RHS 仍 FAIL。下一步须检查生产 M94、切线、Jv 与重启。补齐阶段审查索引。[候选比较](../development/CLOSURE_01_02.md)

## CLOSURE-01 C++ 材料核 · 2026-12-13

4b07150，Job 1042。生产 FP64 材料核相对参考量方案误差 −1.6784e−13。局部 Jv 对照完成，历史 B80 仍 FAIL。[支撑单元复核](../development/CLOSURE_01_02.md)

## CLOSURE-01 生产候选 · 2026-12-13

84dbf2ee 的 M94 相对参考量经 1043～1051 验证。B79 到 B80 的第二校正 93410 行独立 60 位差降至 −1.81e−14，扩展精度四次全行检查通过，原 FP64 核验两项仍 FAIL。保留历史和限定窗口，未放行整轨迹或性能。[计算记录](../development/CLOSURE_01_02.md)

## CLOSURE-02 区间复核 · 2026-12-13

cc6e5ba9，Job 1052 使用原件重新积分 320 个区间。累计有符号缺陷约 −3.72018e−6，累计绝对缺陷约 6.52079e−6。未批准质量限值。[数据与方法](../development/CLOSURE_02_INTERVALS.md)。另附 [Tet4 阶段梯度草稿](../../website/drafts/tet4-relative-stage-gradients.md)，未发布。

## CLOSURE-05 离散残量 · 2026-12-13

97f8e996，Job 1053。原生数值解的自由动量残量约 1.13e−16，解析插值的端面 PSPG 残量约 3.92e−7。保留静压差 FAIL 和原边界实现。[核验记录](../development/CLOSURE_05_06.md)

PC-II C/D（2026-12-13）新增路径 A 独立 GAMG 回代与 nodal_upper 的身份核验，要求固定主速度、预登记协议和实际 shell。仅结构检查，站点禁筛，未签发资格。

## FSI-09 - 2026-12-14 - Per-object Krylov totals

Read the PETSc object ID and total iterations in existing rank reports.
Difference totals only within one process lifetime and object ID. A shared
Schur velocity KSP includes its other uses. Do not add totals across ranks
or treat Krylov steps as timings. Verify against four successive solves
with changing numeric values in verify_pc_plan.

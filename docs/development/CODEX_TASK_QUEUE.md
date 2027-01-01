# EONSim Codex Task Queue

## 2027-01-01 | FSI 物理模态

分块近零空间与压力矩阵刷新已在 c35593ad 上通过 1、2、4 进程专项和完整 `verify_pc_plan` 回归。后续若评估性能，固定几何、矩阵、时间步、KSP 容差和 PC 类型，逐块比较 GAMG 建层、粗层规模、应用开销和外迭代。另行评估 BoomerAMG 的节点分组和插值设置，不以模态维数推断加速比。

## 2026-12-31 | 复用矩阵自由插值与独立壁厚细化

[4dbab72c](https://github.com/saitoasukakawaii/EONSim-new/commit/4dbab72cb8ea5a8a3828268f960c40e9c606f6f4) 将实体厚度与支管轴向从联合细化中分开。以 8×16 步、四点流体求积和相同频率模式为基线，分别跟踪三处面板的位移波形和四个端口的流量。[a7245da1](https://github.com/saitoasukakawaii/EONSim-new/commit/a7245da1d0937b1d37929de8edaf4646225e1afa) 已加入开口与面板横向控制及独立静力柔度检查。后续应检查面内两方向同时加密后的柔度收敛与根部约束影响，再扩展到整圈弹性壁。用 [7044992c](https://github.com/saitoasukakawaii/EONSim-new/commit/7044992cb62d10216515532139430697e0461d83) 的独立计数比较增加固体校正的成本，性能判断须包含阻抗响应构造及完整时间步。

## 2026-12-31 | ALE 流动频率与三支管弹性侧壁

[b217b69e](https://github.com/saitoasukakawaii/EONSim-new/commit/b217b69efe2813321d6927a7fd00ee2726f5aa14) 与 [fa38b7e7](https://github.com/saitoasukakawaii/EONSim-new/commit/fa38b7e712fd641a6c3c637352ea5111bdeb5651) 可分别开关流动频率和支管侧壁。下一步在相同的四点求积、周期和 RCR 条件下，对照不同步数与两级空间网格的分流、端压及支管位移，分别报告相邻周期变化和体积收支。要扩展到整圈管壁，还需处理开口周围的实体连接及可动根部。

## 2026-12-31 | 三分支 NURBS 弓

[c716e00d](https://github.com/saitoasukakawaii/EONSim-new/commit/c716e00d74503ef34f775f46a1a0b5a974c6a73f) 已接通三处开口及四个独立 RCR 终端，另在无分支弓做三向细化。[346aced2](https://github.com/saitoasukakawaii/EONSim-new/commit/346aced22756f2f3ecfdda3ab55f7f83715833f1) 已把三方向二分延伸到分支并启用四点流体积分。[78ebd2a6](https://github.com/saitoasukakawaii/EONSim-new/commit/78ebd2a620d08702b038acf547c848612c4a764e) 提供独立设置稳定化时间尺度的对照。后续还要检验随解更新的全域频率估计、近壁分辨率和分流误差。分支全弹性壁和开口周围连续实体壁仍待实现。

## 2026-12-31 | NURBS 弓形与出口

[36d964f6](https://github.com/saitoasukakawaii/EONSim-new/commit/36d964f6eb86ec8f860bfc0b804b2de3276cd11b) 已接入固定多面出口和分场低阶残量。后续要分清空间离散与波传播初始阶段的影响，细化径向、周向和壁厚，覆盖压力波到达末端后的流量和壁位移。保持通量与材料一致并对比时间步。移动出口还需法向面积导数。三分支与患者标定仍开放。

## 2026-12-31 | NURBS 多体块与分块多重网格

[7ec28709](https://github.com/saitoasukakawaii/EONSim-new/commit/7ec2870934ea4117637bd03c1778405c467afa93) 已接入低阶四场预条件及无分支主动脉弓的单、双进程回归。后续保持相同入口通量和收敛准则，在多档细化上分别量化层级构造、低阶残量乘法、传递和 Jv，检查内存及迭代随进程数和刚度比的变化。患者三分支几何、出口阻抗和周期验证仍待完成。

## 2026-12-31 | NURBS 体单元与矩阵自由单体 FSI

[a9de8c55](https://github.com/saitoasukakawaii/EONSim-new/commit/a9de8c559d64ef24196a00f84571ae35ac233a9a) 已完成逐轴逆传递、分布式 Q1 预条件组合及三档独立脉冲管对照。[269a3b4b](https://github.com/saitoasukakawaii/EONSim-new/commit/269a3b4be5d2d270d16f1e6d934bf53dd8b49da4) 增加向量 Jacobi 的独立入口。原生验证见 [PR #236](https://github.com/saitoasukakawaii/EONSim-new/pull/236)。下一步在多体块曲管上分开测量跨进程传递、Q1 近似求解和精确 Jv 的开销，再评估多层 Q1 求解器。

## 2026-12-28 | 1D 周期到运动壁面

已完成四例的中心线、带支撑标定、运动初场和启动检查。本次交付边界为提交四个独立三周期作业，后续可由各目录的 three.json 核查实际周期性。

## 2026-12-28 | 原生 Tet4 + Prism6 薄层

已完成[Prism6 专用装配、速度与 ALE 代入及等自由度对照](../research/data/fsi-prism6/README.md)。在 213,390 自由度圆管上，两种层厚的混合与同配置纯 Tet4 整步配对中位数相差不超过 4%。合成非结构化弓形通过。开放项包括速度块独立收益、真实分支与夹层网格及长周期负载。

## 2026-12-28 | 全矩阵 SpMV 与同配置圆管

已完成[压缩 SpMV、耦合交换和同预设对照](../research/data/fsi-spmv/README.md)。Hex8 的 SpMV 跨版本节时 19.1%，同构建开关复测节时 18.2%。等自由度、同优化的 Hex8 完整步仍比 Tet4 慢约两成。后续优先测非启动段的速度、ALE、耦合和进程负载，核实通信合并收益及实际内存流量。

## 2026-12-28 | Hex8 速度块、ALE 与矩阵访存

已完成[速度、ALE、矩阵访存与装配复核](../research/data/fsi-hex8-blocks/README.md)。相同预测和求解容差下，整步较上轮 Hex8 节时 10.3%，较原参数 Tet4 多 7.0%。同预设 Tet4 仍领先。后续关注宽耦合矩阵反复读取和迭代成本，保留同预设对照及原容差场差复核。

## 2026-12-28 | 等自由度 Hex8 FSI 提速

已完成[实现与等自由度对照](../research/data/fsi-hex8/README.md)。Hex8 常规配对节时 18.5%，与 Tet4 持平的目标仍开放。下一阶段关注大矩阵乘法的系数读取、速度及 ALE 块应用成本，保留原方程残量和网格加速度复核。

## 2026-12-28 | 共形混合体单元单体 FSI

已完成[共形一阶体单元单体 FSI](FSI_VOLUME_ELEMENTS.md)。覆盖 Tet4 与 Prism6 边界层、纯 Hex8、含 Pyramid5 的四类混合网格及弯管。完成单机 8 rank 约 20 万体单元圆管性能、原版 Tet4 配对、积分和管壁离散对照，见[数据与适用边界](../research/data/fsi-volumes/README.md)。

## 2026-12-28 | FSI 周期初场和多出口加速

已完成[周期初压、外推和联合修正](FSI_PERIODIC_RCR.md)与双破口三周期对照。保留显式启用。三周期内未证明能节省整周期，后续重点为分支局部流动与未收敛的流量波形。

## 2026-12-19 | FSI 一维初场映射

已完成离线 1D→3D FSI 初场及流量守恒检查。适用范围与输入格式见 [使用说明](FSI_INITIALIZATION_1D.md)。后续结构预应力、启动瞬态和求解器时间步验证与本次任务分开。

## 2026-12-27 | CUDA-02 单体 FSI 的 Schur 预条件

进行中。将已有流体 FULL Schur、ALE 与结构扫掠的迭代应用移至 CUDA，用相同外层容差和大于 106,886 自由度的 VMS 管道对比 CPU、主机预条件和设备预条件。验收包括设备路径实测、每步物理量和全场对比、传输量、时间及峰值内存。

补充 SELL-C-σ 设备存储。要求主 Jacobian 与 Schur 内的稀疏乘法都能选用，同原始 CSR 比较产品误差、填充率、显存和完整 FSI 时间。

## 2026-12-26 | FSI Schur P0

FSI Schur P0 已完成本地选测和双网格计划核验。下一项是终态归档复核及三轮配对排名。缺测配置不能参与选优。

## 2026-12-26 | CUDA 计算路径

已完成本地开发与实卡选测。基于 `00a6d87`，保留已有 BIPN、PackSolo 修改。见 [CUDA 使用与实验记录](CUDA_COMPUTE.md)。FP64 CG/FGMRES、Q2/Q3 Hex 和单体 FSI 流体体积分可分别对照，CPU 仍为默认。1/2/4 进程共用一张卡，双进程 CPU 与 GPU 可交叉续算。多卡、多节点和长时间生产算例的性能仍待实测。混合 Schur 预条件的主机往返是后续可独立优化的部分。

## 2026-12-26 | FSI-PackSolo

已完成 FSI-PackSolo 实现和本机对照。两个网格各 20 个配置，独立筛选 5 步，合格后做三轮 200 步。只在批次终止后读取报告，核对实际命中、五场误差、配对节时、内存、失败与缺测。禁止自动追加或重复提交。 两种大网格结论待单次 Slurm 批次 fsi-pack-00a6d87-1226 的最终归档。

## 2026-12-25 | FSI-BIPN

实现及本机回归完成。服务器按 17 组配置和两种网格筛选并运行 3 轮 200 步。汇总后验收真实残差、力、主场、各子块时间和内存，再决定是否采纳。禁止重复提交。 大网格结论待单次 Slurm 批次 fsi-bipn-00a6d87-1225 汇总。

## 2026-12-26 | 跨算例 P0 与 P1

已实现 [配置分层、物理子块、模板绑定、低秩与历史投影、实测调参](../../benchmarks/portable/README.md)。本轮验收限于本机 Release 和仓库小算例。后续独立任务为大网格多轮性能验证与其他耦合问题的物理算子接入。

## 2026-12-25 | FSI 装配、Compact、双线程 ICC 与向量融合对照

已完成。Opt 与装配及 Compact 联合配置已在两种网格、两种核绑定下对照。独立实测双线程 ICC 调度、单线程 ICC 配双线程装配、向量融合及其组合。筛选 26 组，正式 78 组，核对了 26 个配置的逐轮计时、峰值、收敛和精度。34 万上向量融合的额外收益只有 0.126 秒，未据此更改默认配置。

## 2026-12-25 | Compact H4 长窗口验收

已完成。按 [P0 读数说明](../../benchmarks/kernels/fsi_server/P0.md)核对 80 组完整性、分项证据和 17 个配置的三轮计时。未通过组为零，筛选和分项短测未纳入正式排名。后续如继续调优，优先在 257 万单元 64×2 上单独对照 ICC 回代与装配写入，保留原 ALE 粗层扫描次数。

## 2026-12-24 | FSI SIMD 编译期选择与双进程对照

已完成。两版各 4 项内核测试和合计 40 次双进程正式运行均通过。详见[弹性 FSI 指令集对照](../../website/drafts/fsi-simd-isa.md)。大网格和多节点收益留待独立验证。

## 2026-12-24 | FSI-N4 本地开发与交接

已完成持久 Halo、负载加权 ICC、M5 下三角修正和 128 核对照编排。后续只读审查时核对两种网格、各三轮 200 步及 M5 融合对照。计划与受理情况以批次 manifest.json 和 handoff.json 为准。

## 2026-12-23 | FSI-M5 本地实现和选测完成

已完成双 MatNest、直接装配、融合乘法、跨步独立更新和两张小网格短窗对照。后续在相同压力模型和父级策略下评估大网格、多节点耗时与长期精度。优先测量下三角扫描、叶块发布和预条件器建立成本。见[四场 MatNest 开发记录](../../website/drafts/fsi-matnest-m5.md)。

## 2026-12-23 | FSI-NATIVE-NEST 本地实现与验证完成

两条可选原生路径、独立子块更新和两份参数示例已在本地验证。下一步在相同分区、容差和预测策略下比较 M0、M3、M4 的总耗时、子块更新时间和峰值内存。已有转换试验不能作为原生分块的性能数据。见[原生分块开发记录](../../website/drafts/fsi-native-matnest.md)。

## 2026-12-23 | FSI-NM-01 分阶段核验

本地开发与一次性执行脚本已完成。后续独立任务读取交接文件、核对完整三轮、筛选失败和误差与耗时，再决定保留方案。本阶段不合并。见[开发记录](../../website/drafts/fsi-newton-matnest.md)。

## 2026-12-22 | 固体求解数值审查修复

独立固体十项审查问题已修复并推送，代码至 `891bf7c`，见[会话记录](CODEX_SESSION_LOG.md#2026-12-22--固体求解数值审查修复)。新约束预检按节点连通体检查刚体运动，不覆盖铰接机构及局部失稳。大规模增广系统预条件、静力路径恢复仍未验证。

## 2026-12-23 | BSR 与 VBR 的计算和装配对照

[0003114f](https://github.com/saitoasukakawaii/EONSim-new/tree/0003114f576ff3c7d2dfeafb7860df97e52ba9af) 已实现可选块乘法、转置、结构变化和 Newton 数值刷新，原 CSR 与 COO 装配入口保留。[PR #224](https://github.com/saitoasukakawaii/EONSim-new/pull/224) 的选测映射需人工审查。[PETSc 3.23.7 Release 选测](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/51233301974) 202 项通过，0 失败，0 跳过。后续可在相同分区和收敛阈值下，对 AIJ、OuterSpMV、BSR、VBR 分别记录填充率、打包时间、峰值内存与整步耗时，保留当前默认值直至有可复核的性能证据。见[验证范围](../../website/drafts/bsr-vbr-operators.md)。

## 2026-12-26 | 瓣叶中面穿流和游离缘间隙通量

已完成运动瓣叶一次乘子、PETSc 分布式接入、间隙控制面、独立裁剪和投影核验。[d58c6df](https://github.com/saitoasukakawaii/EONSim-new/commit/d58c6df14ca514f05a6b9540617af5798e251ad6) 记录十组对照。下一步按[两种通量](VALVE.md)分别验证局部压力跳跃、游离缘有限厚度和近接触液膜。保留接触与释放时序、瓣尖运动及分块迭代成本对照。尚未证明消除穿流或预测临床反流。

## 2026-12-26 | 瓣膜分布式求解与穿流复核

VALVE 1–7 的分布式小算例见 [01c7f11](https://github.com/saitoasukakawaii/EONSim-new/commit/01c7f117743d4fb699b7ea9cc1f0998d16b80a1e) 和[复算说明](VALVE.md)。已完成同向网格弯曲修正、整板压力跳跃对照、动态面平均约束、变步回滚及 PETSc/Schur 接入。下一项可独立验收的工作为开放瓣叶接近闭合时分别测局部绝对穿流和缝隙流量，在同一几何上比较多档背景网格与压力富集，复核瓣尖运动和接触时间。另跟踪共享壳几何、接触粗筛复杂度及 1/2/4 进程下 KSP 迭代增长。当前未验证多节点、RCR、患者几何或重启。

## 2026-12-26 | 弹性主动脉根部与浸入式瓣叶

VALVE 1–7 的串行小算例已在 5335fb3 落地，见[运行方法](VALVE.md)。后续改进壳弯曲在同向剖分时的扭转偏差，验证接触网格敏感性、缝隙和完整隔板的漏流差别。步长减半后最大平均瓣尖半径仍变化约 11%，须先评估时空收敛。分布式动态非零结构、瓣叶预条件和重启尚待开发。

## 2026-12-26 | 已完成固定载荷下的结构拓扑优化

`5fcbb81` 完成单工况最小柔度与体积约束的开发和本地小算例验证，见[运行说明](../../cases/topopt/README.md)。多载荷、非线性、流体及 FSI 目标仍未实现。

## 2026-12-26 | 已完成固体热弹性基线

`59bba32` 覆盖稳态、双向准静态瞬态、温度和力学边界、分块求解及解析对照。见[验证记录](CODEX_SESSION_LOG.md)。可独立扩展分区材料，先用双层平板核对界面热流连续性与不同膨胀系数产生的应力。惯性、有限变形及流固共轭传热仍未接入。

## 2026-12-26 | 三维传热传质首版

完成 `51d1b7a` 的[双场求解与验证](HEAT_MASS_3D.md)。如接入非均匀流速，下一步应先检查速度场的网格与时间层映射，再用高 Péclet 数对照检验稳定化和浓度界限。现有算例使用常速度。

## 2026-12-26 | 流体速度驱动温度场

`79b8827` 已完成固定网格单向传热与小算例核验。后续可针对加热通道做网格、时间步及热容离散的收敛对照，考察高 Péclet 数下的局部振荡。浮力反馈和流固共轭传热各需独立验证。见[算例](../../cases/fluid/heated_startup.yaml)。

## 2026-12-23 | 完成局部压力更新与效率对照

同方向复核、长复用误差诊断和两网格单节点扩展已完成。下一步考察一次低成本局部速度逆残差校正，同时验证不同分区下的应用成本。257 万 64 秩目前只有 200 步正式数据，完整周期与多节点长期验证未完成。见[实验报告](../../website/drafts/fsi-selective-schur.md)和[配置说明](../../benchmarks/kernels/fsi_server/selective_schur.md)。

## 2026-12-22 | 按压力矩阵漂移触发局部刷新

已完成保留期间独立测量和载荷驱动重训。下一步研究只刷新速度节点逆和压力近似所需的代价与一致性，用采样误差与额外建立成本共同决定触发条件。跨分区、完整流动周期与多节点验证仍待开展。与主分支对齐后的复测同样显示，复用上限缩短时压力近似更好，而计时排序不同。见[实验记录](../../website/drafts/fsi-pressure-refresh.md)和[复现说明](../../benchmarks/kernels/fsi_server/README.md)。

## 2026-12-22 | 已完成三维独立流体五种压力校正

`5154235` 已完成 PISO、SIMPLE 与全耦合场对照，三种投影的时间步细化、混合网格、压力基准及重启验证见[会话日志](CODEX_SESSION_LOG.md)。后续独立任务可考察变黏度界面上的旋转修正、压力子问题的迭代预条件开销及高雷诺数稳定性。未扩展 ALE、FSI 或广义 α。

## 2026-12-22 | 流体审查 01–15 已实现

`bf12493` 和 `99e04fd` 的本地验收见[会话日志](CODEX_SESSION_LOG.md)。保留新的独立工作方向。为强变厚度棱柱建立不同阶次的积分误差预算，评估多域刚体模态检查的多机通信成本。纯 Tet4 相邻面校验不覆盖任意非相邻体单元相交。并行 VTU 已处理可捕获的写失败，尚未覆盖断电或进程强制退出。

## 2026-12-22 | 三维固体球面弧长法

`87fb821` 已完成独立三维固体极限点跟踪、降载段与缩弧重试验证，关闭上一条的单路径极限点任务。自动分支切换、静力路径检查点和大网格增广预条件器仍开放。见[会话记录](CODEX_SESSION_LOG.md#2026-12-22--三维固体球面弧长法)。

## 2026-12-31 | SFVEM 非仿射平衡与压力误差

`74b7081` 完成有解析压力的非仿射平衡解验证，已区分单元均值误差与连续压力误差。下一步把 10 单元混合棱柱扩展成形状受控的加密序列，检查非结构多面体、较大变形和多节点 PETSc 代价，继续保留跨单元自交检验任务。

## 2026-12-31 | SFVEM 局部折叠与等容验证

`63a1123` 已覆盖总体积为正的折叠反例、强翘曲正例和给定位移下的逐单元等容构造。后续用制造载荷测量非仿射平衡解的去均值压力误差，扩展到非均匀多面体和多节点 PETSc。另需独立检查全局自交，局部扇方向条件不足以判定全局单射。

## 2026-12-31 | SFVEM 几何体积与通信重叠

`4c17831` 已覆盖非仿射常压力反例、压力基准切换及混合算子前向通信重叠。后续验证强翘曲面与局部折叠、网格加密下的非仿射压力误差、多节点 PETSc 计算与同步占比。最大独立 MPI 基准没有测到重叠提速。

## 2026-12-31 | SFVEM 随动算子 MPI 验证

`6b7eb1b` 已复核单机随动法向切线强扩展。下一步分开测量非仿射面力刷新、单元核和分区等待，再用多机 PETSc 求解验证整体时间。单机 8 进程的相邻分区等待明显增加。

## 2026-12-31 | SFVEM 随动面法向

`4e9c038` 覆盖固定法向四分之一转失秩反例、翘曲四边形、极小面常压力诊断和接触回归。后续对非仿射路径上的 β 做网格序列研究，测量随动法向的组装与无矩阵代价和多节点强扩展。原固定法向的退化仍可通过 `normal` 复现。

## 2026-12-31 | SFVEM 法向面迹和变形谱

`548b7f6` 增加四进程完整混合解验收。后续重点是固定参考法向在大转动下的退化、一般非仿射切线的计算代价和多节点 PETSc 全流程强扩展。现有独立基准的计时范围为一次算子作用。

## 2026-12-31 | SFVEM 内面富集

`a390a8d` 完成静力内面富集与参考压力核检查。后续量化附加自由度、投影升阶和 Krylov 成本，在加载后的变形状态复核压力耦合块，检查高接触刚度下的预条件性能。

## 2026-12-31 | SFVEM 联合求解和压力谱

`189489d` 完成静力联合路径，`3fc4a3f` 测得规则六面体伪压力。后续在保持体积约束的前提下验证面自由度富集、局部网格修复及复杂边界上的压力谱，并核查高接触刚度时的迭代成本。

## 2026-12-31 | SFVEM 独立压力与接触

`ab90c93` 已实现位移系统 GAMG、独立压力鞍点与接触方向作用。后续核查多面体网格的压力零模态和 inf-sup 行为、压力 Schur 近似及真实网格扩展性。尚未把完全不可压缩、接触和多重网格组合求解。

## 2026-12-31 | SFVEM 向量 Jacobi

`2a85883` 已接入向量 Jacobi 及刷新间隔测试。后续对网格加密、材料反差及 ν 接近 0.5 的问题记录 Krylov 迭代、耗时与峰值内存，和组装 P 比较。尚未覆盖接触的精确切线作用。

## 2026-12-31 | 混合 SFVEM 纤维材料

`d0d53e6` 已覆盖混合 HGO 与 HGO-MA 分层拉伸。后续重点检查曲面纤维方向随网格加密的收敛、近不可压缩分层材料的压力振荡及组装预条件成本。双层补丁未验证真实血管壁参数。

## 2026-12-31 | 自适应混合 SFVEM

`0ccea84` 实现有限体积模量 u–P₀、秩驱动的梯度选阶和 MatShell。后续对不同多面体网格检查压力间隔振荡、近不可压缩误差和真实内存开销。完全不可压缩场、无组装预条件和接触的精确 Jv 尚未覆盖。

## 2026-12-31 | 三维固体 SFVEM

已交付 `14b8d5b` 的二次梯度投影与刚体模态检验，`9f1b66f` 增加非仿射剪切回归。已增加二次制造解在三层畸变六面体网格上的位移和应力加密检查。后续可转向非挤出多面体，比较两种离散的能量误差，统计小应变秩检验失败的单元形状。未验证大规模性能与近不可压缩极限。

## 2026-12-31 | 三维 VEM 分区材料

`0460aa9` 已接入分层固体和各向异性，新增[双层杆与受限拉伸](VEM3D.md#分层固体与纤维材料)。PR #237 的 7 项 Release 选测已通过。后续可用非仿射制造解做网格收敛与稳定尺度敏感性检查，特别关注近不可压缩和强各向异性。

## 2026-12-22 | 三维 VEM 摩擦接触与并行验证

`b483075` 已完成单组点面接触、粘滑历史、两体与自接触的力学验收和单节点百万自由度对照。多节点强弱扩展仍开放，需在授权的独占节点上运行 [Slurm 基准](VEM3D_SCALING.md)，复核跨节点通信、负载和重复间波动。任意表面自碰撞、连续检测、并行文件读入均不在当前覆盖内。

## 2026-12-22 | 三维多面体固体 VEM

独立三维 VEM 首版与斜面冲击验证已完成，源码 `3022e3c`。下一步可用制造解检查非仿射网格加密和罚刚度敏感性。摩擦、变形体互接触、并行网格读入和更大规模求解器验证仍开放。见[运行范围](VEM3D.md)。

## 2026-12-22 | 已完成逐域输出及稀疏启动曲线检查

`2a75a7f`、`3826505` 完成下条所列分域流量跟踪和准备阶段内存对照，见[验证记录](CODEX_SESSION_LOG.md#2026-12-22--流体分域报告与终点检查)。大量域或标签时仍会跨进程汇集局部唯一键。若实际案例需要大量共享键，应先测量多节点建表通信量及逐步报告的 I/O 开销。

## 2026-12-22 | 已完成独立流体分域定压

下条所列双腔通量相抵及分域压力问题已在 `a32456d` 解决，另覆盖相邻面法向贡献跨进程抵消、开闭混合及同分区重启。见[选测记录](CODEX_SESSION_LOG.md#2026-12-22--独立流体多域验证)。现有输出仍按物理标签汇总。若需对大量复用相同标签的腔体追踪流量，可增加按域和标签联合输出的选项，并评估大量分量下的准备开销。

## 2026-12-22 | 固定网格流体输入与离散相容性

已完成 `a2c4270` 的算前检查、启动曲线分组通量检查和偏斜 Tet4 均匀流回归。独立流体仍按单个连通域处理压力基准。若需要多个封闭流体域，后续应按连通分量分别校验通量与压力零空间，测试两个净通量互相抵消的独立腔体。

## 2026-12-22 | 独立固体分级加载与随动压力

已完成独立固体静力与撤载预加载的回退、随动压力与六个单元场。四种拓扑的切线向量积和两进程重启已验证，见 `3b15166` 与[会话记录](CODEX_SESSION_LOG.md#2026-12-22--独立固体分级加载与随动压力)。载荷极限点跟踪、大规模预条件器选型与 HDF5 体场仍开放。

## 2026-12-22 | VEM 多边形静力与热弹性

本次认领的二维一阶验证已完成至 `c2781c2`。[实测与复现](../research/data/vem-01/README.md)。下一项建议用 [Newmark 示例](../research/VEMHUB_CODE.md)验证多边形质量矩阵、总质量和无阻尼振动周期，再接时间积分。分区、三维及非线性耦合均未验收。

## 2026-12-22 | 三维被动固体材料

已完成三维被动材料、区域参数、重启身份、单元及弹性 FSI 接入与选测，源码 `3647726`。方向按区域恒定，FSI 全壁共用。后续若要处理弯曲血管，需单独定义逐单元纤维场的输入、分区传递及重启身份。见[数值记录](../../website/drafts/passive-solid-tangents.md)。

## 2026-12-22 | 长复用中的压力误差与跨分区验证

已完成首代采样谱、分区法切向拟合、压力历史、冻结秩二与 H4 联合对照。后续在无需刷新 PC 的中间时间步独立评估当前切线，补齐长复用窗口内的误差变化。可继续对照完整流动周期、跨分区一致的压力探针及多节点通信。见[完整记录](../../website/drafts/fsi-adaptive-trace.md)和[复现说明](../../benchmarks/kernels/fsi_server/README.md)。

## 2026-12-21 | 压力方向、粗空间与多节点验证

已完成单节点层次、结构三角、紧凑数据及界面响应对照。后续在更长物理时间窗采样真实压力残差，检查阻抗随时间步及材料的敏感度，用未参与拟合的方向验证多向量低秩校正。若多节点或材料反差引起结构瓶颈，再由单元局部能量构造一致 MATIS，对比粗约束和重新分区。见[完整记录](../../website/drafts/fsi-ale-interface.md)和[复现说明](../../benchmarks/kernels/fsi_server/README.md)。

## 2026-12-21 | 外层计时与通信规避 Arnoldi

已完成[外层细分、分块存储、整体切线 SpMV、跨步归约、延迟归一化、自适应重启和 NUMA 对照](../../website/drafts/fsi-outer-arnoldi.md)。大网格推荐配置的诊断均值中，ALE、结构和外层 SpMV 分别占 57.713、45.496 和 50.305 s。后续分离 ALE 各层、结构三角求解和每次数值重打包的开销。在多节点复查通信规避与多余的 PC 调用，延长物理时程检验完整周期。

## 2026-12-21 | 外层流水线、批量投影和 ICC 层调度

已完成[两种网格的百步对照](../../website/drafts/fsi-communication-kernels.md)。压力粗化调整同时降低了大网格迭代数和压力单次成本。ALE、结构的单次成本只下降 0.16% 和 0.89%。后续优先按层分离 ALE 平滑与粗网格通信，逐次分解 Arnoldi 乘法和正交化成本，检查可扩大结构并行宽度的分区和排序。单节点流水线和每进程双线程 ICC 均未胜出。跨节点、完整周期和多步通信规避 Arnoldi 仍待验证。

## 2026-12-21 | 结构与 ALE 子空间回收验证

已完成[子块 GCRO-DR、冻结粗空间和 H4 的联合验证](../../website/drafts/fsi-inner-recycling.md)。两种规模均未发现值得默认启用的子块回收参数。保留研究开关。大网格 H4 每百步的外层非 PC 部分、ALE 和结构平均分别为 105.40 s、59.03 s、49.11 s，后续优先分解矩阵乘和正交化耗时，降低单次 AMG 及三角求解成本。更强耦合、更多内迭代、多节点和完整心动周期仍待验证。

## 2026-12-21 | FSI 分块求解器和多重网格

已完成[分块性能与精度对照](../../website/drafts/fsi-block-krylov-costs.md)。在本次单节点上，34 万选三组 Newton 序号，257 万选压力和 ALE 均做两层激进粗化。同一套配置只测一次。后续优先交错重复两套接近的配置、检查整周期和多节点压力粗层通信。已有一步子 KSP 不默认启用历史投影，若改为较贵的多步内层再验证回收。

## 2026-12-21 | 服务器双域 FSI 的四轮优化与联合计时

已完成[双域 FSI 百步试验](../../website/drafts/fsi-server-krylov-100-steps.md)和同分区原始残差核验。后续在相同节点上交错重复接近的候选，检查完整心动周期和多节点压力粗层通信。扩展到长期运行前应重评预条件器刷新、预测列数、内存和时间步变化时的失效行为。

## 2026-12-20 | 流体装配内存与 FSI 三角求解、多进程长时程对照

已完成[32 步长时程试验草稿](../../website/drafts/flow-memory-fsi-parallel-long.md)中的 1、2、4 进程对照。下一步优先调查近百万单元 FSI 单进程装配增长与多进程迭代数仍偏高的原因，分离压力粗层、结构重叠和预测各自的通信及向量代价。在不同主机负载下按交错顺序重复验证，再考虑自动选型。分布式流体的直接装配仍需设计远程行汇总和本地槽位映射，保留原有 MPI 写入作为参照。

## 2026-12-20 | 流体与 FSI 大网格迭代预条件器和装配

P0 和 P1 已完成。下一轮优先分别控制节点块预算、线程数及局部 ILU 三个因素，量化峰值 RSS 与设置成本。需要在长时程大变形和跨进程网格上跟踪压力粗层代价与局部 ILU 迭代增长。现有[大网格试验草稿](../../website/drafts/flow-fsi-krylov-assembly-scale.md)覆盖单机、单 MPI 进程的短算例。

## 2026-12-20 | 流体矩阵写入、LU 复用与 ALE 解析切线

P0、P1 已在 `5dad8e9` 落地，完成两档网格、原直接法、原自适应及调参对照。后续可在长时程非线性强变形网格复查因子重建频率，测量多进程三角求解及 FSI 写入的占比，评估 64 MiB 本地预算触发回退时的表现。现有数据只支持[大网格对照草稿](../../website/drafts/lu-reuse-fluid-blocks-ale-tangent.md)所列单机场景。

## 2026-12-20 | SOLVER-PHASES 流体和 FSI 分阶段日志

计算日志 P0 和 P1 本地完成，含流体与 FSI 的分阶段统计。下一个性能实验建议在较大网格检查 PC 建立次数及数值重用的适用性，分别分析流体写入和 FSI 流体与网格切线成本。直接法小算例的计时尚不能解释迭代预条件器或多节点作业的耗时。

## 2026-12-20 | SOLVER-CONSOLE 日志与线程默认值复查

本地实现、故障复现、数值对照和计时已完成。后续优先在长步 FSI 中测量相邻进度行的最长间隔，评估按墙钟时间提示当前求解阶段。另可检查线性失败时同一诊断树重复输出的问题，并评估同时保留全量键值文件和稀疏终端简表的需求。多节点日志转发和真实终端渲染开销尚未测试。

## 2026-12-19 | SOLVER-CONSOLE 求解日志

本地实现与验证已完成。使用示例见 [README](../../README.md#求解日志)。多节点调度器输出和日志开销未测量。若在其他 MPI 启动器上使用单进程脚本，可显式选择 `-log_format kv`。

## 2026-12-19 | Isolated svFSI grad-div coefficient

Integrated the independent delta from `8277b85` after the shared startup and Schur series. The 839 study is an isolated experiment. No new cluster trajectory or change to the default stabilization law.

## 2026-12-19 | Pressure row provenance

Integrated the row trace from `acfd802` and checked pressure rows under 1, 2 and 4 MPI ranks. Reconstruction of the historical cluster case remains outside this synthetic mapping check.

## 2026-12-19 | Frozen pressure ownership replay

The synthetic exchange check now covers 154 rows, four overlapping patches and a disjoint restriction. Historical physical replay still requires the original authenticated inputs.
## 2026-12-19 | Fluid and FSI kernels

Completed locally at `cfa8fcc`. The [paired measurements](FLOW_FSI_PERFORMANCE.md) separate kernel changes from the existing opt-in adaptive LU reuse policy. Follow-up candidates include pressure-face Jv preparation (+6.9% in the longer microbenchmark), standalone Tet4 solve variance and larger distributed runs with low map reuse. Default solver selection and nonlinear acceptance remain unchanged.

## 2026-12-19 | FE specialization P0 and P1

Completed locally at `0d7f51e`. [Evidence and reproduction](FE_SPECIALIZATION.md) cover mixed scalar3d, Tri3/Quad4 and P2 assembly, Q2/Q3 partial assembly, fixed flow and prescribed ALE. The two pure-topology flow cases have no demonstrated overall speedup. For further work, measure mapped tangents and the linear solver separately on larger workloads. P2 architecture changes and mixed-topology monolithic FSI remain outside this task.

## 2026-12-18 | VOLUME-FE

Completed in 86b0939 on 93bc61b. [Four native volume families](VOLUME_FE.md) share geometry, quadrature, flow, solids, prescribed ALE and Poisson assembly. Locked Release passed 46 selected CTests. Preserve the tetrahedral-only monolithic FSI guard until interface projection, coupled geometry derivatives, pressure faces and Jv have independent mapped-cell checks. The measured channel pressure error and Tet4 timing variation remain visible in the report.

## 2026-12-18 | HEX8-01

Completed in 4c6ad91 on 80640a6. Standalone Hex8 fixed-grid flow and solids passed mapped tangent, boundary integral, physical field, restart and 1/2-rank checks. Follow up separately on stretched meshes, mixed topology, ALE mesh motion and monolithic FSI cross-field derivatives. [Evidence](../research/data/hex8-mechanics/verification.json)

## 2026-12-16 | Compact structural correction and reference reuse

Completed the compact balanced update and local backsolve measurements in 7033ee1. Open questions include rank imbalance during coarse reductions, interface velocity near low reference speeds and the provenance of sparse historical fields. The historical data do not establish same-configuration agreement at every step.

## 2026-12-16 | Endpoint RCR, residual VMS and verified Krylov corrections

Completed the assembled fixed-port closure, full Tet4 residual stress, Krylov residual repair and ASM/LU bounded projection in de0e452. Open work includes nonconstant reservoirs, moving port geometry, weak-form and history derivatives, compact VMS caches, long-window validation and multi-node scaling. Keep the new controls opt-in.

## 2026-12-16 | Follow-up for RCR and VMS

Retain the opt-in boundary flags. Before generalizing the separate fixed-port, endpoint-traction prototype, check moving faces, time-dependent distal pressure, restart and energy diagnostics. The quadrature VMS experiment requires matrix-free and sensitivity parity as well as mesh-ordering tests. Check ASM overlap on longer histories and new partitions.

## 2026-12-16 | Nested PC reuse

2450c4a passed the 1/2/4-rank PC plan regression. Paired 32-rank tests confirm the trace shell now propagates reuse to the inner split. The pressure trace and HPDDM integration tasks below have runtime evidence. Future work should test repartitioning, longer time histories and memory growth with subdomains before promoting any defaults.

## 2026-12-16 | Interface-aware pressure reduction and HPDDM

8dab2ac implements the paired reduction and structural HPDDM options. Independent dense algebra and incremental links passed. Once solver runs resume, verify repeated RHS and refresh on 1/2/4 ranks. Inspect the actual HPDDM hierarchy and local factorizations. Compare nodal, cached correction, trace with balanced hypre, direct HPDDM and balanced HPDDM at unchanged true residual gates. Record setup, peak memory, PC apply and time to solution alongside FGMRES iterations. Nothing scheduled.

## 2026-12-16 | Bounded two-sided structure PC

7acdc70 integrates the optional balanced structure shell. Local algebra checks and PETSc linkage completed. When simulation work resumes, first validate direct and packed actions on 1/2/4 ranks, then compare rigid-only and enriched spaces with identical outer tolerances. Record iterations, coarse rank, setup cost and true residuals. No run is scheduled.

## 2026-12-16 | Tet4 assembly cost

Local kernel work completed at 4f5d3a7. Simulation runs are deferred by request. When resumed, compare unchanged tolerances, true residuals, physical outputs and assembly times on matched builds. Review the fixed-linearity and basis-rank assumptions before integrating the balanced projection prototype.

## 2026-12-15 | Tube launcher and script inventory

Verify the isolated launcher on Linux including timeout, interruption and a surviving rank. Retain the historical snapshot as recoverable evidence. Do not infer a production pass from synthetic VTU cases.

## 2026-12-15 | Compensated restart clock

Validate time_integration and checkpoint_publication(_mpi) on Linux. Keep snapshot 5d86e3f while independent ports remain under review. No historical production qualification inferred.

## FSI | 2026-12-15 | Coarse conditioning

Keep structural retention interaction open. Job 1335 missed the 3% goal with 245 vs 232.
Release PETSc 3.23.7 f3a3057, 1337 `mpirun -np N ./verify_pc_plan` (N=1,2,4), 1338 residual and field gates passed.

## FSI | 2026-12-15 | Adjoint pressure projection

Track correction 3 sensitivity on two ranks with four ASM blocks. Require matched larger pressure operators before extrapolating.
Release PETSc 3.23.7, c8af325, job 1329 `mpirun -np N ./verify_pc_plan` (N=1,2,4), job 1330 four ranks 308/238/243, independent residuals and fields passed.

## 2026-12-15 | Velocity block metadata

Require schur_vector_mpi1, mpi2, mpi4 and schur_vector_verification for 788fc92. No performance or long-run claim.

## FSI | 2026-12-14 | Volume-model pressure audit

Extend stage checks to archived non-volume metrics only with their actual
stabilization law and histories. Keep endpoint and stage balances separate.

## FSI | 2026-12-14 | Pressure owner projection

Check larger, independently qualified layouts before recommending owner
enrichment. Measure peak memory per rank and separate partition membership
from communication. Keep screening blocked and refresh numerical data
on every correction.

## FSI · 2026-12-14 · Rigid RAS workspace

Test whether subdomain boundaries, local order or coarse work explain the
remaining 220 vs 308 iterations with four fluid blocks and eight solid blocks.
Hold membership fixed before attributing any difference to MPI. Keep the
scratch option experimental and the numerical refresh mandatory.

## 2026-12-15 | Transient fluid diagnostics

Require the MPI field, factor, cadence and restart tests. Historical long cycles, real VTK svFSI output and the performance of alternative preconditioners remain unqualified.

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

## MOPT-01～15 · 2026-12-13

Check latest PR #140 Release/receipts, resolve concrete failures, then run EONMesh pinned real-backend integration. High-order file export and nonlinear hyperelastic monolithic ALE are outside the current demonstrated scope; performance scaling requires actual timings.


## FSI-11 · 2026-12-14 · Packed nodal Schur read map

Store compact node groups in one private vector and reserve the exact
COO pattern size. Preserve the plan, collective coverage validation and
fresh numerical inversion. Check verify_pc_plan on 1/2/4 ranks including
partial groups, empty owners and singular updates. Timing remains unmeasured.

## PC-II B · 结构单层与局部聚合

PC-II B（2026-12-13）a073278d 在 1111 通过 1/2/4 秩回归，1113 实际结构误差刚体投影范数比 0.9084。1114 rigid 和 1122 restart 60 均首校正触顶，1116 复核原门槛未过。1121 检查结构主块与消元响应。新增 -pc_plan_solid_modes aggregate，仅未缩放 physics；保持默认关闭，不作性能推荐。 1124 和 1126 的四秩单层 GMRES 发生 breakdown。仅对各秩一致确认的可逆数值对角阵用精确对角逆。非对角粗层仍用 GMRES。1131 的 1/2/4 秩回归通过。1133–1137 的 55 行聚合粗层能重现刚体方向，但外层仍触顶。点平滑器不再注入无效 ASM 子选项。 b50918e9 在 1139 通过 1/2/4 秩，1141 未消费选项归零，真残量仍未达标。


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

## PC-II A · 冻结方程重放

a444a738 在 Slurm 1117 通过直接脚本回归，与 1109 输出一致。1075 和 1106 首次 J、b 字节相同。原结构方案 100 次触顶，局部算例整块 LU 八次残量比最高 0.496394。未恢复 P、初值或许可计时。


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

## PC-II D · B80 舍入归因

b5f440bf 在 1115 通过 19 项回归，旧字段与 1071 一致。行 93410 在阶段位移舍入出现显著放大，单元 43544 的 M94 偏差最大。1.14925、1.29383 两处 FAIL 均保留。 关联结构证据 431bc885 的 1146 多秩回归通过，1148 仍触顶。1150–1152 在 100 组小例真实结构输入上验证前后平滑和 24 维粗校正，局部基底加一层重叠后仍有 8 组残量未收缩。未推广。


## FSI-07 · 2026-12-14 · Frozen structure PETSc regression

The optional verify_pc_plan -pc_test_frozen_spectral replay reads the fixed 357-row
block, 24 moment-preserving modes and 300 RHS via fsi_spectral.py.
Job 1193 passed the prototype at 1/2/4 ranks with one residual restart
inside the shared 100-iteration cap. Keep the negative controls 1187–1192.
Eight overlapping local factors reached 307 rows. This is a small
algebraic diagnostic, not evidence for production scale or FSI acceptance.

## FSI Block PC 验证进展 · 2026-12-13

优先追溯 B80 行 93410 和阶段质量门槛，补独立 J。保留 946 UNKNOWN 互斥。 [PC-01～18](FSI_PC_8W.md)

## PC-II D · ALE 阶段几何

84ecad4f 在 1120 对 204705 个四面体与 38214 条压力行复核 B80 瞬时关系。末态体积导数与面通量差峰值 3.60e−20。跨时间步质量预算仍待独立审查。

## FSI Block PC 初始记录 · 2026-12-13

先核实构建授权和剩余额度，分别验证 costs、pairs、wall 固定提交。保留 946 UNKNOWN。未签发 J 前不做性能扫描。 [PC-01～18](FSI_PC_8W.md)

## STABILIZE-01～08 · 2026-12-13

继续处理 B80 阶段位移舍入、历史资格缺口和真实断线恢复验收。946 保留 UNKNOWN。正式性能扫描未启动。[验收记录](STABILIZE_01_08.md)

## FSI-QUAL-04～11 · 2026-12-13

按[分项结论](FSI_QUAL_04_11_SUMMARY.md)复用 862～865、944、历史冻结态与工程窗口。质量与生产路径增加的守恒门槛仍待独立误差预算。保持 Job 946 UNKNOWN。

## FSI DEV-04～12 · 2026-12-12

按[决策表](FSI_DEV_12.md)核对最新 PR 的增量 Release、选测、证据及网站检查。保留 946 UNKNOWN。FSI-QUAL 仍需审定质量限值、核实独立弱式原件和解释 944 功率失败，正式 PERF 未启动。

## ASYNC-19～22 与 FSI-QUAL-04 · 2026-12-12

保留 946 原始互斥和额度。先审定守恒限值及分片身份，再放行确有证据缺口的窗口。 [技术记录](../development/ASYNC_19_22_FSI_QUAL_04.md)

## ASYNC-18 · 946 核账 · 2026-12-12

保留 UNKNOWN 互斥与固定预算，禁止重发 946。FSI-QUAL-04～05 未放行。 [现场交接](ASYNC_18_946.md)

## ASYNC-13～18 · 2026-12-12

先核对本地消费记录与原线程父轮的直接后继。回复不明时只对账。保留 944 首步功率结果。未满足两次自动恢复及中间实际研发证据时不签发闭环。[验收和恢复](ASYNC_13_18.md)

## FSI-AUTO 接续 · 2026-12-12

先从现场 power-6b85831b 的 batch 恢复，核对两臂收据和带符号项，再判定 A−R。严禁直接重复提交或放行 2–4 步。[阶段记录](FSI_AUTO_01_12.md)

## FSI-AUTO-01～12 · 2026-12-12

先核实旧作业逐片清单、R 首步功率原件和区间质量协议，完成逐步 SNES 流、弱式输入和审计索引生成。补足存储及现场 CLI 条件。对已登记 941 只复用配置证据。保留 752 FS4 失败和旧功率四项失败。无活动批次。[放行条件](FSI_AUTO_01_12.md)

## ASYNC-01～12 · 2026-12-11

代码和离线验证完成，a774e30 的选测与 Release 结果见[分项记录](ASYNC_01_12.md)。下一步在目标服务器用两条归档记录验证共享存储、数组记账、控制进程生存期及回调。仅在有新验证需求时运行对应的物理算例。增量选测映射需人工审查。

## REFINE-01～15 · 2026-12-11

本批实现和单节点验收见[分项记录](REFINE_01_15.md)。待核实 PR 最新工作流和选测映射的人工审查。多节点通信、NUMA 放置及端到端性能需实际机器测量，现有算例结果按受影响路径复用。

## FSI OPT-09～13 · 2026-12-08

OPT-09～13 的代码、覆盖范围和复现入口见[本批开发记录](FSI_OPT_09_13.md)。非默认粗空间的外层迭代增长、官方跨节点扩展以及时空误差预算仍独立跟踪。[PR #112](https://github.com/saitoasukakawaii/EONSim-new/pull/112)

## FSI OPT-01～08 · 2026-12-08

OPT-01～08 本批实现及本地验收已完成，[PR #111](https://github.com/saitoasukakawaii/EONSim-new/pull/111) 跟踪最终 CI 和锁定 head 的合并。官方原尺寸 32-rank 迭代轨迹和多节点 scaling 独立保留。[本批交付与适用范围](FSI_OPT_01_08.md)


## FSI-VAL-01 · 官方 ALE pipe_3D 固定步长验证

阶段验收按 1、4、20、80 个固定步推进。数值验收、Windows 与 Linux 回归和仓库合并各自保留实际状态。FSI 后续的空间、时间与投影误差预算独立排期。[阶段验收记录](FSI_VALIDATION_01_RESULTS.md)

## FEM-GEN-14 至 22 · 2026-12-08

本轮 GEN14–22 的有限交付与源码入口已落实。G2/G4 的混合空间、G3 的相容 Hex8/Prism6、G6 的两类固定场及 BE 移动单体 FSI、G7 的 Hex Q2/Q3 与匹配 PC、G8 的八个原生配方均有[验收与适用范围](FEM_GEN_14_22.md)。合并和当前 head 的检查以 [PR #109](https://github.com/saitoasukakawaii/EONSim-new/pull/109) 为准。任意非相容滑移、hp、GPU 和多节点扩展仍属于原架构规划中的独立扩展。

## FEM-GEN-13 · 规定时程的非负反应算子 · 2026-12-07

状态：**review（实现及源码验证完成，最终文档检查和合并见 PR #108）**。从已合并 GEN12 的 `main@2057ba9ba775d8756970782d41e59980de8608b8` 接续；生产先上传 `a19a2a576829cf93c729ac572ad7587c52280922`，原测试为 `90365ad85baab0ebf9d0dd77221bd5356406906b`，独立衰减补充为 `8be34057b8945bf4cdd4f828b8d2a09d2d7c992a`。用户已授权先上传代码、最后合并，不增加确认步骤。

`r(x,y,t)=(r0+gx*x+gy*y)*S(t)` 支持严格非负连续分段线性表、独立区域覆盖、内部节点事件及末值保持。矩阵/MMS/诊断使用共同 stage 有效系数，容量历史语义保持；稳态零空间依据实际 t=0 分布反应；闭单元乘积溢出共同失败；完整未来表和未使用默认进入新恢复域，无表旧路径保持。

原 [source CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47832196145) 实跑 111 Release CTest 与 74 Python 全部通过，0 数值失败/跳过/超时/复用；恢复 gate 完整 79 记录/96 命令通过。独立补测 Q1/MPI2 的三格式均匀衰减 3 场景/6 命令/27 步首次通过，场/率对标量递推最大差 `2.3714363805993344e-13`。补充 [CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47835241332) 完整通过新版数值 gate 的 12 场景/24 命令和 9 项 Python，另 110 CTest 保留原 run 来源。原 159 catalog/183 rules 全部保留，现 161 catalog/188 rules；没有放宽容差或运行默认全量。

[输入说明](FEM_GEN_13_TIME_REACTION.md) · [验证索引](../research/data/fem-gen-13/README.md) · [会话记录](FEM_GEN_13_SESSION.md) · [未发布草稿](../../website/drafts/time-dependent-reaction-stage-and-decay.md)。最终文档 head 独立检查网站和数值收据复用，再锁定 SHA squash；合并事实不提前回填。本阶段不扩展时变 K/c/Robin、非线性反应、新空间或性能资格。

## FEM-GEN-12 · 分段线性时序载荷 · 2026-12-07

状态：**done（PR #107 已合并）**。已核实于北京时间 2026-12-07 20:57:57 合入 `2057ba9ba775d8756970782d41e59980de8608b8`，tree `705a4fbb311e2be29e09e8fa9da8490242695167`。以下保留原合并前证据口径。从 `main@008b580de52b711be246fd3cde7d1e78743e5f8e` 领取已有 G2 时间数据协议中的可验收增量；生产先上传 `e369ad53b25b17967d00f0a3b9ca6999e37da7ea`，源码/测试为 `15dea3e93bb9ab286ad62056c371a2c5521a52a3`。用户已授权上传并最终合并，不新增确认步骤。

已交付严格时间表、稳定插值/末值保持、源与边界事件联集、stage/endpoint 保持、完整恢复身份与无表旧域兼容。Release 构建、2 项不同 CTest、45 项不同 Python、新数值 10 场景/20 命令、新恢复 106 记录/122 命令、GEN11 两族双向兼容 22 命令及真实 mixed 示例均通过；首次测试断言/选测集合修正保留在 [验证档案](../research/data/fem-gen-12/validation.json)。源码 CI 已实际通过 109/109 Release 和 73/73 Python，数值失败/跳过/超时/历史复用均为 0，六路测试集合和同源 tree 已核对。最终文档在 [PR #107](https://github.com/saitoasukakawaii/EONSim-new/pull/107) 独立完成四项必需检查、真实网站构建与草稿隔离，再锁定 head SHA squash 合并；此为合并前快照。

本轮不推进下一功能。后续从实际算例选择时变线性反应算子或一个新的有限元空间独立切片；不要将 time_series 已知载荷解释为时变材料、一般表达式、跳跃载荷、周期数据或完整热输运。GEN11 原交付记录与证据已经补档，历史通过不计作本轮新运行。

## FEM-GEN-11 · 分区域显式体源与分层发热 · 2026-12-07

状态：**done（PR #106 源码已合入 main；本轮补档原文档与证据）**。[PR #106](https://github.com/saitoasukakawaii/EONSim-new/pull/106) 已于北京时间 2026-12-07 20:12:38 合入 `008b580de52b711be246fd3cde7d1e78743e5f8e`，合并 tree `77562c0d44d6ae5109869e72a135c3c464631e9c` 与源码/测试 head 相同。 原源码 CI 与本地失败/补测记录照实保留，本轮未重跑历史检查。基线 `9430d775ef4d498e978cc92cd995fdf26064b7fe` 已包含 GEN10/PR #105；本轮分支 `codex/fem-gen-11-regional-source`。生产已优先上传 [19b679f4](https://github.com/saitoasukakawaii/EONSim-new/commit/19b679f44976520397b4040b26775b02dfabd93f)，同树身份核对完成。101 项锁定环境包核验、候选 Release 编译、`runtime_mpi` 一项 CTest 和 42 项唯一 Python 检查通过；[数值脚本](../research/data/fem-gen-11/numeric.json)首次 10 场景/20 命令、[真实示例](../research/data/fem-gen-11/example.json)首次 1 场景/2 命令通过，不另计为本地 CTest。最终源码/测试已上传为 [4dabe326](https://github.com/saitoasukakawaii/EONSim-new/commit/4dabe326d902c11a42710c30e3f51e9f3773c862)，tree `77562c0d44d6ae5109869e72a135c3c464631e9c`；[PR #106](https://github.com/saitoasukakawaii/EONSim-new/pull/106) 已非 Draft 建立。本地恢复以原失败与定向补测完成有效 101 目标/127 命令，不称一次本地完整通过；最终源码 CI 已实际完整通过，原文档由 PR #107 补档并另验网站，不据此回填 #106 的网站构建结果。

目标是让同一异质材料网格能直接指定局部发热：新增独立 `source_regions`，按 dimension-2 名称/tag 选择完整 ScalarFunction，未覆盖区域回退全域 source。复用既有函数和 cell-index 回调，不增加表达式框架、空间、几何、区域初值或材料历史。

本地覆盖和最终脚本的源码 CI 已完成，以下保留本任务的验收契约；源码已完成交付，文档由 PR #107 补档：

- 分层 P2 解析场与界面 conormal 对照，P1/Q1/mixed 独立 GL5 FE 对照；对齐分区界面，不将低阶空间误差当作精确 patch。
- 每区不同空间函数/rate 的 BE、变步 BDF2、generalized-alpha 轨迹及 MPI1/2；P1/Q1 源积分和绝热离散储量一致。
- 数值/name 别名重复、未知/错误维度、全局空区域、非法函数与单 rank 溢出共同失败；源项不改变纯 Neumann 零空间或相容性判定。
- 新域恢复身份覆盖所有源与完整 K/c/r/Robin/其他函数，含未使用默认源；映射缺省或空时保持 GEN10 及历史域。MMS 对新键的 presence 拒绝包括 `{}`。
- 真实可运行分层发热示例、必要增量选测、命令/错误/来源证据、未发布知识草稿；最新 head 必需检查通过后，最后锁定 SHA squash 合并。

[输入说明](SCALAR_2D.md#独立区域源项fem-gen-11)、[算法草稿](../../website/drafts/regional-sources-and-interface-conservation.md)及[验证档案](../research/data/fem-gen-11/validation.json)保留三次夹具/断言失败、定向补测与实际 GEN10 两族 4 次双向恢复，生产和容差未变。有效恢复取 run2 前 81 条与 remaining 20 条不重叠结果；原始恢复 318 命令含跨版，数值/示例另 22 命令。原 154 catalog/174 rules 全部保留，当前 156 catalog、增加 4 rules，最终选测 38 项通过。源码 CI 的[公开核验摘要](../research/data/fem-gen-11/ci-source/review.json)确认实际通过 106/106 项 Release 与 70 项 Python，0 失败/禁用/跳过/历史复用；按原 Actions 的 JUnit 与收据核对，数值 gate 10 场景/20 命令、恢复 gate 101 场景/127 命令均完整通过，收据已成功记录。原文档未随 #106 提交；本次补档的真实网站构建与草稿隔离归 PR #107 验证。不扩大为时变材料、新空间、性能或多节点资格。

## FEM-GEN-10 · 显式三次源项、初值与边界数据 · 2026-12-07

状态：**done（PR #105 已合入 main）**。本轮开始时已核实 [PR #105](https://github.com/saitoasukakawaii/EONSim-new/pull/105) 合入 `9430d775ef4d498e978cc92cd995fdf26064b7fe`，合并 tree `2502c7dfd46bf1de30a997fd0a17eadf71a2585e`。下文是保留的历史来源，本轮未重跑。原任务从 `main@a53ecaea29a6812231101e552d14235c2f1d737f` 接续；生产先上传为 `6ba2d85c4ae385d8abeab9338df99f6dffe27240`，最终源码/测试为 `df3edcaaabc1b855ac7c7608d4c3ec0be725b811`。

已完成六/十项源项、初值与 D/N/Robin value，旧零高阶算术和恢复身份保留；新域保存完整函数/边界/材料身份。Release 构建、2 CTest、41 项唯一 Python 检查、7 场景独立数值、14 次同版/旧域恢复、4 次 GEN09 双向恢复和真实 mixed 示例通过。恢复以原失败及两次定向补测共同覆盖，不称本地一次完整绿跑；原始 120 records/163 命令与有效目标 104 records 的口径见[验证档案](../research/data/fem-gen-10/validation.json)。

最终脚本的 [源码 run 47782258534](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47782258534) 已实际通过 104 项 Release 与 69 项 Python，0 数值失败/跳过/超时/旧复用；恢复 gate 完整通过 104 场景/146 命令。交付已由 PR #105 完成，原源码 CI 与最终文档的验证来源继续按提交区分。静态仿射 c/r/K/Robin 和本次三次显式载荷已经形成既有二维空间的可配置闭环；后续已领取上方 GEN11 区域源项，不把输入三次误称为 P3 场完成。

## FEM-GEN-09 · 静态仿射 Robin 边界系数 · 2026-12-07

状态：**done（PR #104 已合入 main）**。已核实 [PR #104](https://github.com/saitoasukakawaii/EONSim-new/pull/104) 于北京时间 2026-12-07 15:59:24 squash 合入 `a53ecaea29a6812231101e552d14235c2f1d737f`，合并 tree 与最终验收 head 相同。下文保留原开发与源码验收来源。基线 `0986f25b1f36e8d3ddc1463c742cd972812a1af1`；分支 `codex/fem-gen-09-affine-robin`。按用户要求先上传生产实现 `f25ed2da38282a302aac3b7beb47345913dcfac9`，再上传测试/示例/选测 `208f302b33c5c9ed89401b045e737b44aa6fe71d`；两次完整 tree 均核对相等。

已完成 P1/Q1/P2 的物理 XY 静态仿射 Robin、闭边端点/积分点严格正有限检查、MMS/边矩阵同点缓存、完整边界及 K/c/r 身份、七旧域零梯度兼容。锁定 Release 构建、3 项 CTest、40 项 Python、standalone 算子通过。新数值 12 场景由首轮 10 项与修复后 2 项共同覆盖，24 有效命令/26 实际命令；恢复首次 139 结果/193 命令、GEN08 两代表双向探针 2 场景/22 命令及实际 mixed 示例通过。夹具失败和示例读取器错误分别保留，未放宽容差或为归档重跑。

远端[源码 run 47773363736](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47773363736)已实际通过 **102/102 项 Release 与 68 项 Python**，数值失败/跳过/旧复用均为零。选测、Release 和证据收据三个 job 均成功，102 个名称的计划与收据集合相同，所有来源指向本 run 的 Release。最终修正后的数值脚本由该次 CI 完整执行；本地分次覆盖和失败记录继续保留。 最终文档 head 只新增文档与证据，须核对已有数值来源复用和完整网站/草稿隔离，再按用户授权锁定 head SHA squash 合并；实际合并状态以 PR 元数据为准。

[验收档案](../research/data/fem-gen-09/validation.json)、[输入契约](SCALAR_2D.md#静态仿射-robinfem-gen-09)、[未发布草稿](../../website/drafts/affine-robin-traces-and-boundary-heat-balance.md) 同步。当前仅验收既有二维空间的静态仿射 Robin，不把时变/非线性/曲边、新收敛阶或性能写为完成。后续继续沿通用 FEM 路线选择一个独立可验收的具体边界或材料增量；本轮不增加通用表达式框架、材料历史或新零空间策略。

## FEM-GEN-08 · 静态仿射空间扩散张量 · 2026-12-07

状态：done（PR #103 已合入 main）。已核实 [PR #103](https://github.com/saitoasukakawaii/EONSim-new/pull/103) 于北京时间 2026-12-07 15:01:00 squash 合入 `0986f25b1f36e8d3ddc1463c742cd972812a1af1`；合并 tree `3481a31ce5907b01f0d85c4645f05f1a55ce913f` 与最终验收 head 相同。最终 head `8af725c0a4e85b2543e843a4e22d4004ad27642a` 的 [Core run 47767976311](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47767976311) 核验并复用源码 run 的全部 100 项数值来源，新增数值/Python 执行为零；[网站 run 47767976326](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47767976326) 实际完整构建与草稿隔离通过，四项保护检查全部成功。下文保留原开发与源码验收来源。依赖 GEN07 已合并，基线 `f17d0f220a7c2092f3f501961d0264a1acd57b08`。先上传生产 `6b2f2296b9539828f53a6f433576d7dd7d333ee2`，再上传测试/示例 `f5514687500557061227dc81b49249959e449f2a`，均核对同树；文档在数值验收之后收尾。

实际单元闭域 SPD、逐点刚度/MMS/自然边界与诊断、独立 FE/有理参考、MPI1/2、单 rank 无效材料共同失败、完整 K/c/r 身份和六类旧域零梯度兼容均已交付。锁定 Release 构建、3 项 CTest、2 个直接新 gate、39 项 Python 通过；数值 gate 13 场景/26 命令，恢复 gate 95 结果/143 命令，跨 GEN07 另 2 场景/22 命令及 mixed 示例均完成。OpenMP 首次启动失败与成功重放分别归档，根因未证实；最终诊断列断言由原日志核验，远端将执行最终脚本。[详细验证与边界](CODEX_PROGRESS.md#fem-gen-08--静态仿射空间扩散张量--2026-12-07) · [证据](../research/data/fem-gen-08/validation.json)。

源码远端 [run 47765497815](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47765497815) 实际 100/100 项 Release、67 项 Python 通过，失败/跳过/旧数值复用均为零，增量收据 job 成功。最终文档 head 还须核对同 PR 数值来源复用、完整网站/草稿隔离与四项必需检查，再按用户授权锁定 SHA squash 合并。完整结果和最终合并事实跟踪 PR。时变/非线性/更高次扩散、实际支撑上的半正定或不定扩散张量、新拓扑、新收敛阶、性能和多节点资格仍开放；未执行的验证不计通过。

## FEM-GEN-07 · 静态仿射空间反应 · 2026-12-07

状态：**done（PR #102 已合入 main）**。已核实 [PR #102](https://github.com/saitoasukakawaii/EONSim-new/pull/102) 于北京时间 2026-12-07 14:14:10 合入 `f17d0f220a7c2092f3f501961d0264a1acd57b08`，最终四项必需检查成功。下文保留原开发与源码验收来源。基线 `51e1916007040269653c1e560a30a94ee3b26769`，生产上传 `2ecfaec43ad14d0e794ff71c5d94362bef6244df`，完整源码/测试提交 `2a65ee6f806092f7306623921d86f12f79d5debc`。按用户要求先上传代码，随后验证归档，最后合并 PR。

本增量交付静态仿射 `reaction` / `reaction_regions`、P1/Q1/P2 积分点反应矩阵/MMS/诊断、实际闭域非负性、全局 Neumann 定解、完整 K/c/r 重启身份与旧零梯度兼容。4 项本地 CTest、2 个直接新 gate 和 37 项 Python 通过；独立数值、单 rank 失败、18 次同版/跨版恢复及可运行混合网格示例的精确范围见[结构化证据](../research/data/fem-gen-07/validation.json)。新增依赖映射只增加检查，原 437 条映射覆盖保留。源码远端 [run 47759771619](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47759771619) 已通过 98 项本次实际执行的 Release（零失败、零跳过、零旧数值复用）与 65 项 Python；最终文档 head 的 run 47761883285 复用全部 98 项原始数值来源，run 47761883438 实际完整网站构建和草稿隔离通过，四项保护检查均成功。

[完整进度](CODEX_PROGRESS.md) · [会话记录](CODEX_SESSION_LOG.md) · [输入说明](SCALAR_2D.md#静态仿射反应fem-gen-07) · [未发布草稿](../../website/drafts/affine-reaction-and-nonnegative-cell-support.md)。本阶段完成前不领取下一功能；时变/非线性、更高次系数、新拓扑和性能研究不在本增量。

## FEM-GEN-06 · 静态仿射空间容量 · 2026-12-07

状态：**done（实现及源码验收完成，PR #100 已合入 main）**。已核实 [PR #100](https://github.com/saitoasukakawaii/EONSim-new/pull/100) 于北京时间 2026-12-07 13:27:49 由账户 `saitoasukakawaii` 合并为 `9362bd2c2ab80f9400b73ad1d7a44b7afb69dd88`，四项必需检查成功。基线 `d8571036491501dc73b39cea4126320d5c1e6c3d`；原本地实现 `fdeef04685f63b743fa39c3450e2ad4eae7807da`、远端实现 `63cd861f73f98e9443d80d33f3537b45e81473f3` 与合并提交的完整 tree 均为 `c174320bbd45188854f826680511b5cbc6837d7d`。本次独立补充 PR 仅归档文档与证据，其最终检查和合并结果见对应 PR。

已完成 P1/Q1/P2 静态物理 XY 仿射容量、逐积分点质量/历史/MMS/诊断、实际单元闭域正性、严格配置与完整新签名、零梯度旧域兼容及可运行 mixed 示例。原 Release 构建、6 项唯一 CTest、33 Python 通过；本轮源码与证据指纹复核一致，复用历史通过证据，本轮未运行这些本地测试；146 项 catalog/inventory、434 条原映射覆盖不减。独立 6 场景有 416 个场/率对，最大差 `3.185229857649574e-11`；恢复 gate 4 次恢复零差、29 预期拒绝及 2 个正对照；GEN05 双向跨版本 4 次恢复、602 字段/308 历史/20 dataset 对全零差。mixed 示例的实际储量 `E=5+t` 最大差 `6.217248937900877e-15`。

此前自动审批的公开上传阻塞已由用户对指定仓库的显式授权解除。本轮原工作区恢复后，先上传同树源码再创建 PR #100；[源码 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47754037574) 已实际通过 96 Release 与 61 Python，测试清单及证据来源已核对。源码已合并，文档补充 PR 从新 main 接续；它独立执行文档检查，不将 PR #100 的 96 项报告为本 PR 的跨 PR 复用。原有数值容差、保护和公开网站发布规则保持。

[完整进度](CODEX_PROGRESS.md) · [会话日志](CODEX_SESSION_LOG.md) · [结构化证据](../research/data/fem-gen-06/validation.json) · [输入说明](SCALAR_2D.md) · [未发布草稿](../../website/drafts/affine-capacity-and-positive-cell-support.md)。容量时变/非线性、新拓扑、新收敛阶和性能资格继续开放；本阶段远端交付完成前不领取下一阶段。

实现提交 `63cd861f73f98e9443d80d33f3537b45e81473f3` 的[源码增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47754037574) 已实际通过 **96/96 Release CTest、61/61 Python**，0 数值跳过、0 历史复用。plan/summary/selected-inventory/JUnit/CTest dashboard/receipt 六路 96 项名称集合相同，全部来源指向本 run 与 checkout `70f53398abcbd68acfac6c892d1640a69656fad5`，其 tree 与源码相同；合并预览的父提交精确为基线与源码 head。三个 artifact ZIP 的字节数和 SHA256 与 API 元数据相符，运行时锁一致。远端 JUnit 实际记录新增 affine gate 的 6 场景/12 命令（1.41102 秒）、restart 的 33 项结果/43 命令（6.45282 秒）；精细误差仍引用原本地独立证据。源码阶段网站任务只执行范围判定，完整构建与隔离步骤跳过。[PR #100](https://github.com/saitoasukakawaii/EONSim-new/pull/100) 已合并，其 96 项数值与 61 项 Python 资格固定于上述源码 run。后续文档独立成 PR，不改变已验证源码，按纯文档范围预期 required/new numerical 均为 0；不将源码资格计作跨 PR 复用。完整网站、Markdown、草稿隔离、最终 head 四项保护检查及合并事实见该文档补充 PR 的记录。

## FEM-GEN-05 · 静态区域反应扩散 · 2026-12-07

状态：done。已核实 [PR #99](https://github.com/saitoasukakawaii/EONSim-new/pull/99) 于北京时间 2026-12-07 12:11:03 合入 `d8571036491501dc73b39cea4126320d5c1e6c3d`；最终四项保护检查成功，文档 CI 复用源码 run 47745259936 的 94 项数值证据，网站完整构建及草稿隔离通过。以下保留开发与源码验收来源。实现 `10bccaa49642b9d48317e61ca80bbfdf9be4d396`，基线 `c3007380e88b015986564b564fb23ad65e4ca314`。

交付：现有 P1/Q1/P2 加入有限非负 `reaction` 和独立 `reaction_regions`，局部反应矩阵与容量历史载荷分离；全局实际单元 r 决定稳态全 Neumann 的定解/零空间。MMS、阶段反应积分、完整 K/c/r 恢复身份和 signed zero 规范化同步实现，旧零反应路径保持。

验收：6 项唯一 Release CTest、32 Python 通过；反应 gate 首次 10 场景/22 命令、恢复 gate 首次 26 场景/37 命令。独立 FE 场/率、MPI、实际输出汇项积分、单 rank 正反应和全零覆盖均通过；5 次恢复零差，10 个签名与 13 个非法输入拒绝。旧配置及 GEN04 区域容量两组跨版共 5 场景/53 新命令、10 次双向恢复均通过。真实 mixed 稳态例 `integral(r*u)=1` 通过。来源、精确误差、命令、探针和范围见 [FEM-GEN-05 证据](../research/data/fem-gen-05/validation.json)。

后续候选：按一个明确方程与独立验收需求选择连续空间系数或新拓扑切片；静态非负反应不代表非线性反应、化学动力学或完整热输运产品。官方 FSI pipe_3D 精度/性能仍独立追踪，不以本标量切片替代。

实现提交 `10bccaa49642b9d48317e61ca80bbfdf9be4d396` 的[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47745259936) 已实际通过 **94/94 Release CTest、60/60 Python**，0 数值跳过、0 历史复用。plan/summary/selected-inventory/JUnit/CTest dashboard/receipt 六路 94 项名称集合一致，全部来源指向本 run 与 checkout `e5724262ae88415455f3adaa3e2d363d484de945`，其 tree 与实现相同。三个 artifact ZIP 的字节数与 SHA256 已按 API 元数据核对；远端 JUnit 实际报告新增 reaction 10 场景/22 命令、restart 26 场景/37 命令。源码阶段网站任务仅执行改动判定，构建步骤跳过；最终文档 head 仍需完整网站检查。精细误差继续引用本地独立证据。文档收尾不改变已验证源码，最终 head 的四项必需检查及锁定 SHA 合并状态以 PR #99 为准。

## FEM-GEN-04 · 分区域静态容量 · 2026-12-07

状态：done。已核实 [PR #98](https://github.com/saitoasukakawaii/EONSim-new/pull/98) 于北京时间 2026-12-07 11:30:13 合入 `c3007380e88b015986564b564fb23ad65e4ca314`，最终四项必需检查成功；最终文档 CI 复用源码 run 47740298063 的 92 项数值证据，网站完整构建通过。下文保留开发及原验收来源。基线 `c6a8d7ee4fa1fb99e04bfd834fc02b05673987f1`，分支 `codex/fem-gen-04-capacity`，实现 `b9d61323ab0f6f70799334d03979fd14d0541811`。

交付：现有三种标量空间使用独立 capacity_regions，默认回退、正有限检查、dim=2 标签规范化、K/c 排序并集验证及单元容量缓存；质量/历史/MMS/既有诊断一致消费。完整配置进入新的恢复身份，旧无覆盖配置的算术、签名与数据集保留。

验收：4 项唯一 Release CTest、31 Python 通过；独立稠密 FE gate 最终 6 场景/12 命令，包含非零边界、alpha/BDF2、区域 K/c 组合、MPI1/2 与储能守恒。恢复 gate 20 结果/29 命令通过，4 次恢复零差与 17 个预期拒绝不污染原文件。旧配置 31 新执行命令、6 次双向恢复零差；真实 mixed 分层示例 E=7+t 通过。各来源、容差、首次成功扩充覆盖及示例终时配置修正见 [FEM-GEN-04 证据](../research/data/fem-gen-04/validation.json)。

后续候选：按一个明确方程与独立验收需求选择连续空间系数、反应项或新拓扑切片；静态分区容量不代表焓/相变、非线性材料或完整热输运产品。官方 FSI pipe_3D 精度/性能继续独立追踪，不以该标量切片替代。

实现提交 `b9d61323ab0f6f70799334d03979fd14d0541811` 的[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47740298063) 已实际通过 **92/92 Release CTest、59/59 Python**，0 数值跳过、0 历史复用。plan/summary/selected-inventory/JUnit/CTest dashboard/receipt 六路 92 项集合一致，全部来源指向本 run 与 checkout `85d269d0934885284172256bb524dd8f8a5bacb6`，其 tree 与实现相同。三个 artifact ZIP 的字节数与 SHA256 已按 API 元数据核对；远端 JUnit 实际报告新增 capacity 6 场景/12 命令、restart 20 场景/29 命令。精细误差继续引用本地独立证据。文档收尾不改变已验证源码，最终 head 的四项必需检查及合并状态以 PR #98 为准。

## FEM-GEN-03 · 共享二维标量装配与约束 · 2026-12-07

状态：done。已核实 [PR #97](https://github.com/saitoasukakawaii/EONSim-new/pull/97) 于北京时间 2026-12-07 10:47:41 合入 `c6a8d7ee4fa1fb99e04bfd834fc02b05673987f1`，四项必需检查成功；下文保留开发及原验收来源。用户要求直接执行下一阶段，并沿用本会话合并授权；从已合并 #96 的 `main@3304fc5898063237de5c33d4d745bd0cb09ad26f` 接续，分支 `codex/fem-gen-03-assembly`，实现 `2852a887437292fe0f7ff2ed11cbae0c2cab9b9b`。

交付：P1/Q1/P2 两条驱动共用静态装配计划、可复用试算工作区、owned Dirichlet 约束和常数零空间提交，继续使用现有代数消元。局部几何/配置、owned 约束支撑、每步数值评价分别完成 rank 错误同步；PETSc 插入只在数据成功后进行。各自 source/flux 算术、stage/endpoint 时间语义、状态接受及签名输出保持。

验收：4/4 本地定向 Release CTest、30/30 Python；新增 MPI2 的 12 场景/15 命令及 9 个局部拒绝例通过。三个固定分区四步跨版本场景的 31 条命令全部通过，1,810 对快照字段值、340 对历史值与 25 对 checkpoint dataset 零差，6 次双向恢复成功。详细命令、原始身份和适用范围见 [FEM-GEN-03 证据](../research/data/fem-gen-03/validation.json)。源码远端验证已完成；合并状态以 PR 实时记录为准，未合入前不标 done。

后续候选：沿现有材料与局部算子加入一个真实所需的材料/系数扩展，按具体方程另定独立验收；连续/时变系数、空间相关 capacity、非线性历史和新拓扑均未包含在本阶段。官方 FSI pipe_3D 精度/性能仍按独立任务追踪。

实现提交 `2852a887437292fe0f7ff2ed11cbae0c2cab9b9b` 的[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47735647385) 已实际通过 **89/89 Release CTest、58/58 Python**，0 数值跳过、0 历史复用。plan/summary/selected-inventory/JUnit/CTest dashboard/receipt 六路测试集合一致，三份 ZIP 字节数和 SHA256 与 API 元数据相符；实际 checkout `617c1fdd941983b6611a630357f292ef2f65aafb` 的 tree 与实现一致。新增 gate 在远端 JUnit 实际报告 12 场景/15 命令；精细误差继续标明来自本地证据。文档收尾不改变已验证生产代码，最终 head 的四项必需检查及锁定 SHA 合并状态以 PR #97 为准。

## FEM-GEN-02 · 二维异质与各向异性扩散 · 2026-12-07

状态：done。已从 GitHub 核实 [PR #96](https://github.com/saitoasukakawaii/EONSim-new/pull/96) 于北京时间 2026-12-07 10:10 合入 `3304fc5898063237de5c33d4d745bd0cb09ad26f`；以下保留开发和原验收来源。开发基线 `190ba7a2a0ce0f4351335a52b72b8bd06a58a44a`，分支 `codex/fem-gen-02-materials`。依赖 [PR #95](https://github.com/saitoasukakawaii/EONSim-new/pull/95) 已合入 `ee3f75561c73d2749d1555b0146fc9707197b102`；文件树相同但 squash 后提交历史不同，通过双父提交接续主线并保留材料实现。

交付：现有 P1/Q1/P2 支持统一/按区域静态 SPD 二维扩散张量，P2 增加区域材料。共享准备解析 dim=2 标签/名称、验证全局区域存在、允许局部空区域与默认材料 fallback；两驱动的体刚度、制造解、自然边界和签名一致消费。旧 k 与 kI 走原算术/签名，时间接受和 checkpoint 格式不变。

本地验收完成：11/11 定向 Release CTest、35/35 Python；27 个新空间正例、两类变步瞬态恢复、14 个非法材料/区域拒绝例；三种空间的独立加密阶达到既有门槛，4 个旧/新版本场景双向恢复均零差。已保留初次 METIS 夹具未覆盖空本地区域的失败记录，确定性单例夹具修正后实际证明该条件。运行命令、源码/二进制身份、数值与限制见 [FEM-GEN-02 证据](FEM_GEN_02_VALIDATION.json)。

实现提交 `574ac73` 的[远端 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47729778434) 已实际通过 91/91 Release、57/57 Python，0 旧数值复用；网站及四项必需检查成功。此前自动合并有实际 hold 记录；本次用户明确授权直接合并，仍按最新 main 与当前 head 的四项必需检查执行锁定 SHA squash。分区域常张量之外的连续/时变材料、变容量、非线性材料、三维泛化、一般约束与新多物理模型继续开放，不作为本阶段已交付功能。

## FEM-GEN-01 · 共用二维 H1 空间与局部算子 · 2026-12-06

状态：done（实现及本地/远端验证完成，[PR #95](https://github.com/saitoasukakawaii/EONSim-new/pull/95) 已于 2026-12-07 合入 main `ee3f75561c73d2749d1555b0146fc9707197b102`）。用户要求直接进入下一阶段；基线为已合入 ARCH-02–06 的 `aa492c334b619259eec320a2801bbd6061f67f7f`，分支 `codex/fem-g2-space-operators`。

交付：统一 Tri3/P1、直边 Tri3/P2、Quad4/Q1 的空间描述、参考/物理 tabulation、trace 和质量/扩散/边界局部算子；以借用既有实体/owned-ghost/CSR 的空间视图同时接入 `scalar2d` 与 `scalar_p2` 的真实稳态和瞬态求解。保留现有配置、编号、分区/checkpoint 格式、时间接受与失败同步规则。

本地验收：PETSc 3.23.7 Release 的 13/13 定向 CTest、35/35 Python 通过；CTest 与选测目录均为 136 项，无遗漏。三种空间四步 generalized-alpha 的新旧版本字段、历史、checkpoint 数据及双向恢复均观察到零差；跨版本探针为 MPI 1，原集成测试覆盖 P1/Q1 1/2/4 rank、P2 1/2 rank。原容差不变。完整命令与身份见 [FEM-GEN-01 验证记录](FEM_GEN_01_VALIDATION.json)。

当前三种空间是本次共用基础实现的范围，不宣布完整 G2/G4、任意多物理、非匹配、Hex、GPU 或新的高阶模型已完成。实现提交 `063d2c5` 的[远端 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47660000661)已实际通过 88/88 Release、57/57 Python，0 旧数值复用，四项必需检查成功。此前自动合并因选测映射变更按既有规则 hold；现已核实 #95 合入。后续扩展由具体新空间或物理问题及对应独立 oracle 驱动。

## ARCH-02–ARCH-06 · 模块职责与构建边界 · 2026-12-06

状态：done。2026-12-06 已由 PR #94 合入 main `aa492c334b619259eec320a2801bbd6061f67f7f`；以下保留该阶段提交前的验证与审查记录。基线 `4d4fddd2e047c997e2cee6a02a28467bc145e553`；接续既有 [PR #94](https://github.com/saitoasukakawaii/EONSim-new/pull/94)，分支 `refactor/eonsim-arch-02-06`。

| 任务 | 实际完成 |
|---|---|
| ARCH-02 | 字段验收、Krylov 真残量、精化、PC 更新、SNES 回调与 Workspace 生命周期独立编译 |
| ARCH-03 | FSI 边界、RCR、装配计划/工作区、已接受状态与统一时间驱动分离 |
| ARCH-04 | 粗空间、传递、层级、循环、粗层求解、结构返回与诊断分离 |
| ARCH-05 | runtime/config/geometry/mesh/fem/algebra/kernels/io/physics 模块及真实链接边界；保留完整 `eonsim_core` 归档 |
| ARCH-06 | 10 个 benchmark/profile 与 12 个研究脚本归位；22 个原入口与 3 个历史 package 别名兼容；源码证据边界显式记录 |

实现提交 `49a1b29` 的[增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47650572680)已实际通过 95/95 Release 与 124/124 Python，四项必需检查成功。下一验收门：人工代码审查后按 PR 最终 head 的检查状态合并；合并前不标 `done`。此 PR 修改 CI 路径映射，遵循 `AGENTS.md` 的人工审查要求。已有数值、MPI、模块消费与双向重启证据见[验证记录](ARCH_02_06_VALIDATION.json)及[架构说明](../architecture/ARCH_02_06_REFACTOR.md)。官方 pipe_3D 精度/性能与大规模扩展仍按原独立任务追踪。

## ARCH-02–06 · bounded refactor · 2026-12-04

Qualify ARCH-02–06 PR Release/CLI checks; finish remaining SNES workspace/callback and FSI state driver, MG hierarchy/cycle, narrower dependency targets and evidence-safe research separation as independent tasks. Official pipe_3D accuracy/performance remain open. [Scope](../architecture/ARCH_02_06_REFACTOR.md).

## 2026-12-19 · pipe_3D 冻结回放

已恢复原始方程捕获、两种压力 Schur 回放和独立稀疏重建测试。保留已验证的启动及重启路径。下列原始研究任务按 2026-12-06 的状态归档，整合时没有重跑 32 进程正式轨迹。

## 官方 ALE pipe_3D 入口牵引几何

839 的 grad-div 单因素实验只改善了前 3 步流速，其余五场各退化 8 步。保留 816/827 默认离散。下一项固定体积分，在首步入口面 52 对照步首和阶段面积法向，再决定是否支付新的轨迹成本。[同状态及轨迹证据](../research/data/fsi-benchmark-01/residual-replay/README.md)

## 官方管道候选的全窗与时间加密

816 通过原始八步对照，822–825 完成默认时间路径的冻结 Schur 验证。827–829 完成官方全窗和两档加密短窗。下一项以剩余流速误差为对象，固定时间层和网格，分别对照稳定化、边界残量及界面功；结合可注册的空间序列建立独立误差预算。正式性能比较仍取决于同精度资格。[正式全窗与加密](../research/data/fsi-benchmark-01/next-validation/926c8ba-full80-time-refinement.md)

## FSI-BENCHMARK-01 · 下一项为启动时间层对照 · 2026-12-06

796 全窗及 772–796 六场比较已归档。以首步壁节点 d 与 Δt v 的实测关系为小算例目标，查明两个程序的初始加速度和阶段权重，再在相同步长、边界及空间离散下逐项隔离影响。独立原式与误差预算通过后进入 P1。[实施顺序与验收](FSI_BENCHMARK_01_VALIDATION.md)

## FSI-BENCHMARK-01 · 官方 ALE pipe_3D · 2026-12-02

官方数据来源、转换和 nHK/M94 局部验证 PASS。独立复核运行实际界面端点与 ALE/FSI 时间层，然后完善同条件离散。在实际原式和数值预算达标后再执行性能配对。参见 [验证清单](FSI_BENCHMARK_01_VALIDATION.md)。

## FSI-SCALABLE-10 · 独立复核与两条 128 核正式对照 · 2026-12-02

744 从 733 的新检查点完成最后三周期，七周期原式、全场与周期性均通过独立验收。729 通过 MPI 原语计数复核。761 完成同构建 legacy 的三组正式配对，经 763 独立复审，中位总耗时下降 30.5401%，通过 15% 目标。766 直接对照两条 128×1 求解路线，767 的独立复审通过全部八个窗口。731 已校验 16-rank 新分区，16、32、64、128 rank 的四步强扩展均通过相同独立直接法。755 为合格的 64-rank 重试。固定 32 rank 的 A/B/C 启动空间比较已完成。769 补齐 B416 同网格四档独立物理资格，32 和 64 rank 的启动时间接近。734 完成 A 网格三档时间步与独立直接法七周期计算，流体速度的两档时间差暂未递减。760 两臂通过 restart 100/180 完整 20 步物理窗，迭代下降 9.97%，T_job 下降 8.05%。自适应 PC 八次校正全刷新。739 的隔离 MS4 回放通过原式，740 从实际加法顺序定位 COMMU x/z 副本分歧。完整原生 B4 的隔离修复 752 通过冻结 MS1/MS4 和三次实际网格原式，但 FS4/FS5 达到上限且 780 s 内不足四个 RCR 步。[阶段证据](FSI_SCALABLE_10_VALIDATION.md)

## FSI-SCALABLE-10 · C409 四步与 MPI 归约候选 · 2026-12-01

保留 707 的冻结积分与终层证据、715–717 的四步同精度对照、718 的 restart 对照和 719 的测试收据。继续完成 720/721 的 20 步配对资格、候选 722 的 B416/C409 冻结验收、自适应粗层、128 核等资源和同网格扩展。新求解器的七周期、网格和稳态时间收敛及完整原生 B4 后续仍需独立资格。[阶段证据](FSI_SCALABLE_10_VALIDATION.md)

## FSI-SCALABLE-09 · 真实 B416 结构及完整 FSI 通过 · 2026-12-01

689/691 完成 Release 与 MPI 回归。690 冻结近零空间候选通过，692 完整 B416 候选及 MUMPS 通过原方程和轨迹门槛。基线 GMRES/GAMG 在 app9 耗尽结构预算。693/696 完成 C409 冻结和原轨迹验收。700 已验证 B416 单 rank 粗层 MUMPS，三组同分配配对的中位耗时降幅为 22.2550%，达到该 32-rank 工况的 15% 目标。[冻结与完整轨迹](FSI_SCALABLE_09_B416_AB_REPORT.md) · [性能证据](FSI_SCALABLE_09_PERFORMANCE.md)

08 已完成画像修复、跨分配 C20 增量复核、原生 FS4 单次预算诊断与 B416 结构候选的有界判定。后续结构工作先取 687 最后失败的 A_ss 右端，再以相同内层精度和预算比较实际自由行的结构平移空间。分层资格以[第八阶段](FSI_SCALABLE_08.md)为准。

第七阶段三臂正式比较已完成。679 对 651 二进制完成另一份独占 128 核的 AB/BA/AB 复核，三对 LU 均较快，配对差中位为 −4.950478 s。该支线已结束。15% 目标、原版 svFSI 完整 B4、固定 MPI 布局的空间系列与稳态时间独立性分别开放。[资格、正式排名与证据](FSI_SCALABLE_07.md)

第六阶段移交的 B416 粗空间分解、同后平滑与原生 FS4 精确控制对已由第七阶段完成。固定 MPI 布局的空间网格系列及稳态时间步序列仍开放。[冻结证据及范围](FSI_SCALABLE_06.md)

C 的 20、32、100、224 步和末两周期的稳态核验已完成。第七阶段取得 B/C 自由结构补偿的独立窗口资格，原版 svFSI 外部物理配对仍开放。[C 的连续时间轨迹](FSI_SCALABLE_05.md#c-的连续时间轨迹)

680 已验证延长原库 FS4 重启预算可使该冻结方程通过原门槛。外部 B20 仍需解决 MS4 的共享副本首次分歧，并在完整原生 B4 中验收线性、非线性、全场及历史。[验证条件](../research/data/fsi-scalable-05/native-ms.md)

C20 同配置 forcing 正式计时已验收，固定 1e-6 继续用于 C 长窗。粗层通信实验使用自己的固定精度对照。[正式性能](FSI_SCALABLE_05.md#合格窗口的正式性能)

C20 的 32/64/128 纯 MPI 和 64×2 混合布局均已通过独立参考与完整场审核。实际使用的粗层通信域仍由单独的成对计时实验评价。[C20 强扩展](FSI_SCALABLE_05.md#c20-的纯-mpi-强扩展) · [同 128 核布局](FSI_SCALABLE_05.md#c20-的等核混合布局)

A20、B20、C20 的可选粗层通信配置均完成同精度三对。其他分区沿用各自的独立物理参考与通信域审核。[同精度样本](FSI_SCALABLE_05.md#c20-的固定精度粗层通信)

A20 代表网格门槛和 A 的 owner 消融均已验收。C 独立比较的时间与资源布局另行跟踪。[真实管通信比较](FSI_SCALABLE_05.md#a20-的两种通信比较)

FSI-SCALABLE-05 沿用冻结物理输入，按各自资格跟踪 C 长窗、真实网格通信实验及 svFSI。B20 固定档已选定，旧严格残量失败仍可重放。[阶段收据](FSI_SCALABLE_05.md)

C20、C32、C100 已完成两种算法交叉核验。C224 从各自的第 100 步状态继续，七周期完成与末两周期稳态分别验收。[长窗资格](FSI_SCALABLE_05.md#c-的连续时间轨迹)

FSI-SCALABLE-04 的结构内部关联舍入可达性及 B 的严格参考保留为 STRICT-v1 研究项。首系统回放已有按块量化及原式残量证据。[数据与复跑](FSI_SCALABLE_04.md)

FSI-SCALABLE-03 继续跟踪 B 首校正的结构块误差、C 的独立 20/32/100 步、B/C 原版对标、物理网格强扩展及七周期资格。B/C 的原始矩阵、右端、行映射和校验值见[第三阶段收据](FSI_SCALABLE_03.md)。

FSI-SCALABLE-02 位于 [#70](https://github.com/saitoasukakawaii/EONSim-new/pull/70)。小管外部对照已有资格。跟踪 B/C 资格、owner 本地字段消融、粗层归约、固定 rank 迭代增长和强扩展。运行状态与指标见[第二阶段报告](FSI_SCALABLE_02.md)。

2026-11-27 核对：主线已合入 #65（`2463f717`）；以下历史记录保留实际执行日期、源码、失败与验收边界。当前能力与开放目标见 [当前能力矩阵](CURRENT_STATUS.md)。历史 review/Draft 不代表当前 PR 状态，历史证据不计为本次执行。

## FSI-SCALABLE-01 · 规模与优化实测

基线、具备独立直接参考的小 FSI、近似及联合压力空间、粗层通信器选择和单节点扩展证据已建立。128 rank 的最大合成规模为 1,259,907 自由度。网格无关迭代目标与强扩展速度门槛仍开放，五十万及百万网格保留完整强扩展矩阵任务。下一批按[本轮证据](FSI_SCALABLE_SOLVER.md)审计高 rank 的 PC 应用求解和归约。分布式网格前处理、一般跨分区重启以及混合精度层级复用各保留独立验收。

## FSI-SADDLE-01 / implementation and bounded validation complete; convergence and scale OPEN / 2026-11-27

基线 `main@036f865e`（#64），最终生产/驱动 `ccf1bd7b3727a6b3ddd3a85954a3a78c51a652ba`，交付
[PR #65](https://github.com/saitoasukakawaii/EONSim-new/pull/65)。十三项方向已有实际实现和对应证据；
执行顺序为源码/修复同步 → 核对 tree → Release 定向与真实 FSI 验证 → 原件归档 →
四项必需检查及锁定 head squash 合并。最终检查/合并状态以该 PR 记录为准。

最终源码新执行6项MG/smoother及12条Braess轨迹全通过；不同CTest有效集合17项、
新增物理配置48条、网格18条全通过，按原执行源码分源复用，不重跑无关路径。
初版失败、正确重建的审计误判、局部LU极小主元、Braess迭代耗尽及单因子修正均归档。
原严格残量与 `2e-9` 保存场/历史门槛保持；[完整证据](../research/data/fsi-saddle-01-2026-11-27/README.md)。

仍开放：预声明的703/2299/5367 DoF窗口平均迭代增长比≤1.3；当前colored=1.7857、
all=1.7037，均未达标。all压力闭包饱和并增加建层/RSS成本；不能从迭代减少推断总耗时下降。
百万自由度、多节点、扩展效率、普遍inf-sup界及完整harmonic-Ritz GCRO-DR均没有完成证据。
后续应针对粗化效率和实际工作量推进，不放宽门槛、不用无限参数扫描或默认全量测试替代证据。

[最终源码 CI 45931896224](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45931896224)
实际新执行 **83/83 Release、54/54 Python**，没有复用数值记录。合并预览
`75bb86a0c5e668d497d0e95eb5ed0be4df824550` 与 `ccf1bd7` 的完整 tree 均为
`014a1de3199b7e476aec00aa63078a13adb60610`，dirty=false；
[源码网站检查 45931896258](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45931896258)
通过。远端检查与本地分源轨迹分别计数；最终文档 head 的四项检查及合并以 PR #65 为准。


## FSI-SCALE-01 / implementation and bounded validation complete; convergence and scale OPEN / 2026-11-27

北京时间记录，任务起始于 2026-11-26；基线 `main@88257a9`（#63），分支
`codex/fsi-scalable-matrix-free`，对应 [PR #64](https://github.com/saitoasukakawaii/EONSim-new/pull/64)。
十二项方向已有实际代码或规模验证入口，最终生产/驱动 `50b41ae19067bd8853a482ab853805e23c096ec5`。
每批源码及修正均先推送并核对 tree，再构建、运行；**最终文档 head 的四项必需检查及锁定 head 合并结果由 PR #64 记录确认**。

最终本地 MG 1/2/4 rank **3/3**、Python **19/19**、严格网格 **9/9** 与最终物理
**15/15** 通过，原物理/约束、严格真残量、inexact 当次 forcing 及 `2e-9` 场差门槛保持。
`30e2941` 的 MG/patch/smoother **9/9**、K-cycle 网格及 native RSS pair 分源复用，
未伪称最终源码重跑。失败、缺诊断、真实残差缺陷、RSS 负例和中断均保留在
[证据索引](../research/data/fsi-scale-01-2026-11-26/README.md)。

仍开放：固定 703/2299/5367 DoF 窗口，supremizer V 总迭代 92/138/199，平均最大/最小
**2.1630 > 1.3**；优化 V 为 2.3402，历史 K 为 2.0612，近似网格无关 **OPEN**。
最大实测 **10,387 DoF / 单 host**，百万 DoF、多节点和扩展效率 **OPEN / 未运行**。
native 在 `116836b` 的 RSS 负例经 `30e2941` 修复后仅有一次同源 pair 最大 rank 峰值
降低 4.0557%的证据；稳定端到端、总内存及带宽收益仍须按规模实测，不能由数组字节推断。

[源码 CI 45853312807](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45853312807)
实际 **4/4 Release、19/19 Python**，另复用 62 项 Release、总覆盖 66；预览
`3ca62ae4c0c037ca59c255fc8cd1754f1101f7ea` 与源码的完整 tree 均为
`7f66c8b02d62ed67606f7bf5f94fd5af34915f6e`。
[源码网站检查 45853312823](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45853312823)
成功，最终文档 head 检查/合并待办；不绕过保护、不增加参数扫描或全量验证。
[运行指南](FSI_SCALABLE_MATRIX_FREE.md)与[未发布草稿](../../website/drafts/fsi-scalable-matrix-free.md)
记录选项、数学范围及后续真实规模验收入口。

## FSI-MF-02 / implementation and bounded validation complete / 2026-11-26

从已合并 #61 的 `main@6bb6f438b63c` 接续，开发分支 `codex/fsi-mg-performance-followup`。
交付 [PR #62](https://github.com/saitoasukakawaii/EONSim-new/pull/62)，生产/测试源码 `b7d727b`。
固体与壁支撑直接精确方向核已接入，取消 matrix-free 每次作用中的完整局部切线；
整体 MG 每个非粗层利用已知零初值省去一次残量矩阵乘及 halo 通信。原方程、装配路径、
门槛与默认选项保持。先同步完整 tree，后增量构建；4/4 定向 CTest、11/11 物理解通过。
另有 9 次固定输入成本对照（1 直接参考、2 warmup、3 对旧/新二进制），不与 11 次混计。
局部核耗时中位降低 75.75%–82.08%；350 DoF/2-rank 的 MF 作用阶段中位降低 23.27%，
外层迭代均155。wall未见稳定收益。[原件与测量范围](../research/data/fsi-mf-02-2026-11-26/README.md)。
仍开放：更大真实 FSI 的近似网格无关、完整 P 存储成本、稳定端到端收益与多节点扩展。
已通过的未受影响检查复用原证据；本轮没有扩大为全量或无边界参数调优。

## FSI-MG-01 / twelve implementations and bounded validation complete; broader performance remains open / 2026-11-26

[PR #61](https://github.com/saitoasukakawaii/EONSim-new/pull/61)完成全部十二条 P0/P1/P2 路径，
最终生产 `3b5cbdd`，每次修改先同步远端并核对 tree，再构建及验证。完整耦合层级、每层
混合 Vanka、结构顺应性压力 Schur、能量插值、局部谱增强、PCD 两增强、批量缓存、
Chebyshev 两变体、真实 FP32 稀疏循环、粗层聚合、PIPEFGMRES 和精确 MF/assembled P
均有实现与有界验收，参数见[操作指南](FSI_MONOLITHIC_MULTIGRID.md)。

本地有效 22 项 CTest 中最终重跑 12 项、10 项复用未受影响证据；最终 28 次 FSI、84 步、
177 真残量全部通过原门槛，累计 64 成功与 4 个已修复 setup 失败分别保存。缓存失效、
读锁、流水线归约和粗 patch 四类故障已闭环；[原件及独立审计](../research/data/fsi-monolithic-mg-2026-11-26/README.md)。
源码 CI45819157827 实际 95/95 Release、54/54 Python，成功收据与同源 tree 已核实。
最终文档 head 四项检查及精确 head squash 以 GitHub 为准；没有跳过保护或改数值门槛。

仍开放的性能目标：更大真实 FSI 的近似网格无关、低总内存和稳定端到端收益、多节点通信
扩展。现 703/2299/5367 DoF 的 MG 迭代 104/151/206，直接解更快；FP32 只证明部分
值/因子精度与字节变化，整体 RSS 和时间没有下降。局部谱筛选并非全局误差学习，PCD 仍
要求统一正黏度，MF 保留完整 P。不得用十二条代码路径完成来宣称这些性能目标也已完成。

## FSI-PC-05 / implementation and bounded validation complete; performance goals remain open / 2026-11-26

[PR #59](https://github.com/saitoasukakawaii/EONSim-new/pull/59)交付递归field AMG、稳定化
LSC/BFBt与物理PCD、真实界面mixed patch、FP32因子/FP64细化回退。最终生产/驱动19cd26f，
每次源码均先同步远端再执行。空owner collective与PCD边界质量极限两个实际缺陷已修复并
用独立负控/1–4rank验证闭环；最终PCD38求解108步225修正独立审计全通过。

[证据与失败记录](../research/data/fsi-advanced-2026-11-26/README.md)区分初始20、研究60和
最终38；未受修改影响检查复用，不伪称全在最终head重跑。四项必需检查和锁定head合并
依GitHub核实；草稿未发布，默认不改。

本节保留 FSI-PC-05 的历史验收边界；其中逐层 smoother 和 PCD Robin/速度质量增强现由
上方 FSI-MG-01 完成。其余仍开放目标为真实 FSI 近似网格无关、变黏度、多节点更大规模
和稳定端到端收益。FSI-PC-05 当时的网格2rank nodal82→131、最终PCD
144→225；BFBt六组patch少2.44%–11.96%迭代但小例成本高，FP32只证明因子数组减半。
不能把“代码路径实现”当作这些尚未达成性能目标的关闭依据。

最终源码CI45787454655实际85/85 Release、54/54 Python通过，成功receipt与
merge-preview/source tree一致性已核实；未放宽门槛或改变保护。

## RCR-PC-01 / implementation and validation complete / 2026-11-26

[PR #58](https://github.com/saitoasukakawaii/EONSim-new/pull/58)完成用户要求的六项P0/P1：完整
RCR端口Schur、单/多出口低秩响应、GAMG/BoomerAMG组合、端口层单次合并归约、同代
缓存与自适应更新。最终生产源28e6d54、FSI驱动ad08887；每次源码/驱动修复均先同步远端。

本地32项Python、旧4项代数/自适应通过；新1/2/4rank代数修复后3/3、真实FSI1/1通过。
13runs/43步，96个实测真残差全部满足原门槛；114 Newton总数另含直接参考18次。
独立原件回放及683项归档摘要通过；最大场差7.57780e-11，adaptive刷新/复用8/4。
失效缓存read-lock与变步长终点测试错误的失败原件、修复及复验分开保存。

[完整证据](../research/data/rcr-port-2026-11-26/README.md)。最终源码CI45776829333实际
65/65 Release、54/54 Python通过，0数值跳过/复用，成功receipt已独立核实并归档。
最终文档head四项检查与精确head合并以GitHub为准。原默认路径保留，新开关显式选择；
单/双出口GAMG迭代145→144/53→53，不宣称普遍性能或多节点规模收益。

## HPC-07 / implementation and validation complete / 2026-11-26

从已合并 #56 的 `main@55a04f7` 接续用户要求，交付
[PR #57](https://github.com/saitoasukakawaii/EONSim-new/pull/57)，源 `4c7edc6`。
完成固定节点逆 COO 图/值缓冲复用、FSI overlap 单次场展开与空线程批次消除，以及
HDF5 独立对照的拓扑/长度/重复身份/数据集绑定拒绝。完整 Jacobian、节点逆数值检查
及原物理接受门槛保持。代码完整远端 tree 核对后才构建和运行。

本地4项Release（1/2/4rank）、30项Python通过；37次FSI求解包含34正常、3预期失败，
83接受步与24组字段/历史对照已独立复核。HDF5校验器14次旧文件精确回放通过，未
重新生成物理输出。16次配对实验/80步/160修正/96状态通过，场和历史差为0；线程批次
58→29、矩阵清零少9次，但全程序装配事件没有减少，wall波动仍跨零。

首轮CI42/43，唯一失败是MPI日志前缀拼接引发的测试解析误报；测试修复8e6c013先同步，
再通过8项Python和1项FSI定向复验（37次求解）。生产与数值门槛保持，失败原件保留。
最终8e6c013的CI45769962561实际43/43 Release、44/44 Python，0失败/跳过/复用，
增量验收收据成功；两组绿色CI和首次失败原件均归档。

[完整证据](../research/data/hpc-followup-2026-11-26/README.md)。源码CI与最终文档head
的四项必需检查通过后按用户授权合并，状态以GitHub为准。没有追加全量、多节点或
参数调优；最终文档不触发不受影响数值检查的重复执行。

## HPC-06 / implementation and validation complete / 2026-11-26

从已合并 #55 的 `main@2d0e9b79e90ac0b7332b22e900e50e3306a68a35` 接续五项优化，
交付 [PR #56](https://github.com/saitoasukakawaii/EONSim-new/pull/56)，生产/测试源码
`bce292a1870c38686e44514e2879009ebb9a736a`。完整 Git tree 远端核对后才开始构建与算例。
三路源码复查未发现 AMG、ghost/SIMD 或 HDF5 新阻塞；已修复自适应 PC 重试重新取得
完整 Newton/函数评价预算的问题，保留有效命令行设置并在下一时间步前恢复原预算。

旧 main 求解器链接新测试，准确命中预期 Newton 预算失败；新源码本地 **5/5** 定向
Release 通过，覆盖 1/2/4 rank、晚发生的真实 KSP 耗尽、两类预算、选项覆盖及保留会话。
真实动脉 **6/6 runs、24 步、48 次修正**；独立原日志/owner-VTU 重放及 22 条哈希断言通过，
最坏真实残差/原门槛 **0.745355513**，五场最大归一化差 **4.68297e-13 < 2e-6**。
动脉没有自然触发 PC 重建重试；缺陷触发证据来自定向非线性测试，不混淆两者。
源码 CI [45757133771](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45757133771)
实际 **17/17 Release、0 skipped、0 复用**，网站检查成功。最终文档 head 的检查与合并状态
以 GitHub 为准；不把随后证据复用计为新数值执行。

[完整证据](../research/data/adaptive-retry-budget-2026-11-26/README.md)与
[未发布草稿](../../website/drafts/adaptive-pc-retry-budgets.md)已归档。HPC-05 其余路径复用
原通过证据，本次未重跑；没有新增性能采样、全量、Debug、旧 PETSc 或多节点验证。

## HPC-05 / implementation and validation complete / 2026-11-26

用户要求的五项开发、先推送后验证、原始证据和独立审计已完成。交付
[PR #55](https://github.com/saitoasukakawaii/EONSim-new/pull/55)，生产源 `2788970`，驱动源 `ceaa680`。
最终四项必需检查及锁定 head squash 依 GitHub 权威状态完成，不追加用户审批。

| 已关闭任务 | 已执行证据与范围 |
| --- | --- |
| P0 Block AMG | 有界节点聚合、平移/旋转局部 QR、完整 Galerkin、辅助 GAMG；1/2/4-rank 代数检查；四档网格112次对照 |
| P0 MPI | owned/halo 交换、异常排空、稳定合并范数；37 次真实 FSI 运行均符合预期（含 3 次预期失败）；字段归约6→3 |
| P1 SIMD | 连续导数 lane、被动标量与融合累加；IEEE/别名/Jacobian检查；20配对核中位下降30.99%～34.58% |
| P1 adaptive PC | 每次新鲜 J、有界数值复用、时间/漂移/迭代失效；真实 setup及USER更新证据；生成例10→2–3，强变化动脉保持谨慎刷新 |
| P2 HDF5 | collective hyperslab、owner唯一、原子XDMF与时间集合；8次小实算、24次较大输出、原生精确比较和ParaView |

严格动脉失败已保留并用所有候选共用的更严格 KSP 请求关闭，验收门槛未降低；最终36次
quick/full全部通过。Ghost/单元/刷新/输出机制有分别的执行证据，但没有普遍加速或多节点
扩展的承诺。n12只有正确性，HDF5在此主机慢于binary，动脉adaptive无统一时间优势。

[最终证据索引](../research/data/hpc-five-track-2026-11-26/README.md)及未发布草稿已完成。
后续只有用户提出新规模/平台/算例时才增加对应验证，不把本任务扩展成无限参数调优或全量测试。

## FSI-PC-04 / implementation and validation complete / 2026-11-26

从 GitHub 已核验的 main `858f021a34ff5bd178287430d8cd45e52ec19f48`（#53 已合并）
继续 FSI block preconditioner，分支 `codex/fsi-block-amg-robustness`。
用户授权顺序为完成代码、推送远程、算例验证、通过四项必需检查后锁定 head squash 合并。

本轮已关闭联合速度 scalar GAMG、twolevel 参考旋转模态、语义/约束/空 rank、真实数值
刷新、直接解密度比/时间步对照、RCR/恢复及独立审计任务。最终源码/驱动为 `88e6c335`，
交付 [PR #54](https://github.com/saitoasukakawaii/EONSim-new/pull/54)，合并状态由 GitHub 核验。

本地 a7e0 **7/7** 定向 CTest 和两种新路径的 1/2-rank 实际缩步/重启通过；88e6 修复错误标记
刷新后只复验受影响 COO **1/1**，计时/取消控制 **9/9**。其余复用本轮此前通过证据，未重复执行。
88e6 源码 CI 实际 **56/56 Release + 10/10 Python**，其四项必需检查成功；最终文档提交状态以 PR 为准。
最终 **78/78 动脉 runs / 656 步 / 1,282 次修正** 经独立来源、原始日志、五场及统计重放。
最大场差 `2.6171e-9`，原 `2e-6` 门槛不变；失败原件和修复过程均归档。

细网格 rigid 迭代 **5,445→5,050**，四步 wall 配对中位变化 **−10.79%**，范围跨零；
粗网格与 GAMG 无时间收益，保持显式选项，不默认切换。
`gamg+rigid` 因 scalar aggregate 局部秩风险拒绝，不将未实现的向量辅助空间写成完成。
[命令、来源、性能边界和归档](../research/data/fsi-block-multilevel-2026-11-26/README.md)。
本轮适用项已完成或给出有证据的采用判断；未追加无限优化任务。
多节点/GPU、百万自由度和任意密度/Re 的普适收敛不属于本地证据能够支持的结论。

## FSI-PERF-03 / implementation and validation complete / 2026-11-26

基线为已合并 #52 的 `2dcb06c`；生产源码/二进制 `7e8868e`，实验驱动 `3e366c8` / `7d86f38`，
全部遵循先推送、后验证。实现与验收完成；本记录最近核验的
[PR #53](https://github.com/saitoasukakawaii/EONSim-new/pull/53) 为 open / Draft、head `7d86f38`。
剩余交付步骤是最终证据提交、其四项必需检查和用户已授权的受保护 head-locked squash；
合并结果只按 GitHub 权威状态更新，不新增用户审批步骤。

| 已识别任务 | 已完成及证据边界 |
|---|---|
| 核与默认写入 | 压力列解析化，AD 28→24；紧凑物理块 AIJ，完整导数及贡献次序保持 |
| 批次线程与失败 | 64-cell 持久团队；2 rank × 2 threads 的第二批 worker/insert 恢复和 fatal 均验收 |
| 重复数值工作 | 最终新残量共用于独立验收/反力；同状态首切线一次性复用、后续起点延后；真实 J/USER 计数 |
| 分区与身份 | 稳定分桶/前缀编号；显式权重、带权指纹、双分区实验收据；P1 的 168 对 HDF5 内容对照 |
| 输出 | ASCII 默认紧凑边界、raw binary UInt64/LittleEndian、volume-only；32 次输出逐数组/拓扑精确对照 |
| 性能与审计 | 88 FSI runs / 880 步 / 1,760 次线性修正；8,502 条哈希收据及 raw→pair 统计重放无误 |

本地定向 Release **17/17**；源码 CI 实际 **48 Release + 24 Python**，驱动 CI 实际
**1 Release + 21 Python、47 项复用**，IO 修复 CI **0 项新数值执行、48 项复用**。
原 IO `KeyError('reason')` 的失败尝试保留；求解本身 exit 0、`CONVERGED_RTOL`，7d 推送后仅重跑 output。
[完整命令、CI 来源与独立审计](../research/data/fsi-runtime-2026-11-26/README.md)。

初始切线消融每次完整 J/USER **30→20**、wall 中位数 **−12.060%～−25.594%**，场/历史差精确 0；
成本 `10:5,20:1` 的 n=8/2-rank 本例 wall **−10.585%**。默认收益混合，COO 双线程单 rank wall
**+3.900%**；权重与线程不作为通用推荐。Binary 相对同紧凑 ASCII 的 output 时间
**−81.338% / −82.010%**，字节 **+0.815% / +3.060%**，分别为 1/2 rank。
性能仅共享主机 1/2 rank；部分正确性路径覆盖 4 rank，2/8/32 分片准备仅是离线 P1 数据验证。
[草稿](../../website/drafts/fsi-runtime-cost-and-output.md) 保持未发布；本任务没有追加全量、Debug、
3.19.6 或无限优化项，多节点/GPU 和不同生产网格仍需各自证据。

## FSI-PERF-02 / implementation and validation complete / 2026-11-25–26

基线 main `4e25e2a7b1aa921dc473fe09cd5f9b3f09d4645f`，分支 `codex/fsi-performance-completion`，
[PR #52](https://github.com/saitoasukakawaii/EONSim-new/pull/52)。实现 `7f3d12e`，最终 COO 修复 `2b0b30b`，
均先推送后执行。开发与验收完成；PR 状态以 GitHub 为准，本记录未声称已经合并。

| 已识别优化项 | 关闭结论 |
|---|---|
| 默认 sparse pattern | 共用物理耦合块、独立 test/trial 投影；unique nnz 降低 25.70% / 28.69% |
| COO 坐标与容量 | rank 内 K→U，local-row buckets 消除已测初始化回退，原始相加次序保持 |
| 残量与单元核 | 固定残量 COO；线性 mesh/解析压力面移出 AD，完整跨场导数与几何检查保留 |
| 并行执行 | 64-cell 有界 OpenMP 批次、主线程 PETSc/MPI 与确定性 scatter；默认 1 线程 |
| 求解器生命周期 | 合资格 Newton 的 SNES/KSP/PC 与诊断缓冲复用，每次更新数值，失败/配置变化共同重建 |
| 约束/最终通信 | owned 数组替换，全局零约束跳过 MatZeroRows，普通双 stash Begin/End 交错 |
| BAIJ / halo 双阶段 | 已评估，异构编号/实测 ghost 占比不支持本轮采用；不声称已实现 |

本地 7f3 **13/13** 定向通过，2b0 受影响 FSI **1/1** 复验通过；云端 7f3 **51/51**，
2b0 **28/28 新执行 + 23 项复用原通过证据**，覆盖 51 项；Python 分别实际 65 / 6 项。
最终三组性能 campaign **80 runs / 1,600 accepted steps**，含 20 warmups；中间 COO 32 runs 另归档。
独立审计已完成原始字段/历史/迭代/残量/文件摘要复核，未改变容差。

默认 assembly 中位数下降 **9.47%–20.34%**；COO 初始化下降 **20.17%–47.72%**，
峰值 RSS 下降 **2.13%–8.89%**。wall 的波动与默认细网格单 rank RSS +4.01% 均如实记录。
[完整验收、统计与归档](../research/data/fsi-performance-2026-11-25/README.md) ·
[算法草稿，未公开发布](../../website/drafts/fsi-performance-completion.md)。
当前 CPU/MPI 适用项已完成或给出有证据的采用判断；无无限优化任务。
GPU、多节点扩展及不同生产网格的调优未在本任务中实现或验证。

## FSI-ASSEMBLY-01 / merged as #51 / 2026-11-25

Implementation and local acceptance are complete on
`codex/fsi-assembly-performance`, from main
`f7acccb7a8239c60a2d2be193a158ac430851dcf`.
[PR #51](https://github.com/saitoasukakawaii/EONSim-new/pull/51) was delivered as Draft
and is now verified merged at `4e25e2a7b1aa921dc473fe09cd5f9b3f09d4645f`.
The article remains unpublished.

Delivered ownership transfer of the final reduced AIJ, cached fixed cell maps,
fused fluid/ALE residual and tangent evaluation, interface-adjacent force replay,
and opt-in compressed FSI COO including rigid/RCR contributions. Test/trial maps
remain distinct and time-dependent weights refresh on every attempt. Physical
equations, time history and acceptance gates are unchanged. MatSetValues remains
the default assembly backend.

Implementation `df6e9ac63f8b2d47c05b98ac3839c07c28e40a2e` was pushed before
its clean PETSc 3.23.7 Release **8/8** focused acceptance. Coverage includes
matrix ownership, element derivatives, 1/2-rank FSI, RCR, variable time steps,
retry and restart, plus the shared solver's existing 1/2/4-rank fluid COO path.
The external wall timer's approximately 50 ms polling quantization was fixed
in driver `b2ccd96419091c669b8dceae4369c5b255f47f57`, pushed before both final
campaigns. The pilot evidence is retained; its wall measurements are superseded.

The final paired comparison has **64 runs, 320 accepted steps and 640 linear
corrections**: 48 measured runs and 16 warmups, two grids, 1/2 ranks and five
steps per run. Iteration trajectories match. Default assembly paired medians
fall **2.72%–11.81%**; COO falls **30.16%–43.37%**. Every COO wall-change range
crosses zero, and fine-grid single-rank peak RSS rises **27.81%**. COO therefore
remains optional; these measurements do not establish general end-to-end gains.
Independent evidence replay confirmed saved fields, histories, correction gates,
file hashes and the paired statistics.

For source b2ccd964, CI actually executed **55/55 selected Release checks** on
PR merge commit `ad0cbf5965c6d83e7d578d9ffe549f0e6c84e9b0`, with no reused,
failed or skipped numerical checks. The **65 Python selection checks** and
Website Build Check also passed.
[CI metadata](../research/data/fsi-assembly-2026-11-25/ci-source-b2.json) ·
[Numerical run](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45632206852) ·
[Website run](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45632206859).

[Commands, raw evidence and measured limits](../research/data/fsi-assembly-2026-11-25/README.md) ·
[Algorithm draft](../../website/drafts/fsi-sparse-assembly-plan.md).
No local full-suite, Debug or PETSc 3.19.6 run was added; CI Debug and 3.19.6 jobs
were skipped. Multi-node scaling, larger production problems and a measured
baseline-to-candidate initialization speedup remain unverified. Later documentation
commits must retain their CI provenance instead of claiming fresh numerical runs.

## FSI-PC-03 / validated / 2026-11-25

Implementation and targeted acceptance are complete on
`codex/fsi-block-efficient-schur`, from merged #49/main
`296246e53d895f29ea3d0f7e5c960dc26b1426dc`.
[PR #50](https://github.com/saitoasukakawaii/EONSim-new/pull/50) is the delivery
record and authoritative merge state.

Delivered optional mixed-fluid nodal structural `P_s = K - G H_F E`, numeric
refresh shared by semantic Schur roles, and independent nonsymmetric/scaled
oracles. The nodal structural path remains experimental: correctness passed,
but its measured screening did not establish useful efficiency.

The complete 72-run arterial campaign instead supports two bounded default
changes: added-mass fluid PREONLY and coupled twolevel velocity PREONLY.
Existing a11 structural FGMRES and explicit override budgets remain available.
The full physical Jacobian and physical gates are unchanged; the actual
implicit structural action uses the configured approximate fluid response.

Final source `c4fb266edec94afbf610cb1379dd1595ed96ae40` was pushed before its
clean PETSc 3.23.7 Release 9/9 acceptance and independent archive replay.
The 72-run campaign has separate binary/driver provenance, reproduced by
2,635 hashes, 1,248 correction checks and all saved physical fields.
All four required source CI checks passed: 15 newly executed numerical tests
and 39 compatible historical receipts cover the 54-test required selection.
[Evidence, failures, commands and CI](../research/data/fsi-block-efficiency-2026-11-25/README.md).

The current user authorizes source → remote push → verification → merge
following successful validation and all four protected checks. This replaces
the prior task's user-review restriction. Use a head-locked squash and keep
the knowledge article in website/drafts. Larger grids, stronger density ratios,
full coupled AMG and multi-node scaling remain separate research validation
needs; this delivery does not claim those properties.

## FSI-PC-02 / merged as #49 / 2026-11-25

Completed the existing conforming monolithic FSI block paths from merged #48
(`f50a4a4338689c9a065bee30ae4a7f3f52c5002e`): complete-fluid structural Schur
response, coupled two-level coarse correction, separately configurable Schur
inverse actions, and direct-solution/true-residual checks. The physical
Jacobian, acceptance thresholds, time integration, circuit histories and
ownership contracts are preserved.

Local implementation, source review and targeted acceptance are complete.
Pushed head `b52281d7585ead08e545f29f8d83eca9177e7eac` passed all 8 final locked
PETSc 3.23.7 Release physical/recovery checks with a clean source tree.
Reuse exactly the `b8ac03a` receipts for `pc_plan_mpi1/2/4` and
`pc_recipe_restart`; those four checks were not rerun locally at b522.
The b522 source CI passed all 53 selected Release numerical checks and 58
Python checks; selection, Release validation and evidence receipt are green.
The website Build VitePress and draft-isolation checks also passed.
[Source CI metadata](../research/data/fsi-block-2026-11-25/ci-source-b522.json) ·
[Numerical/receipt run](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45606963270) ·
[Website run](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45606963330).
[Evidence, failures and replay](../research/data/fsi-block-2026-11-25/README.md).

All 60 arterial runs passed; 12 complete 32-step trajectories contributed 768
accepted true-residual checks. Maximum residual/target ratio:
0.5600385064; maximum relative field-peak difference: 1.0712628633e-11.
Report measured timing without requiring a universal speedup: the direct
solver remained faster on the two tested grids. Full coupled AMG, elasticity
rotations, multi-node scaling and cross-partition restart are not established
by these tests.

The pushed archive replay passed all file, log and full-trajectory checks.
PR #49 is merged at `296246e53d895f29ea3d0f7e5c960dc26b1426dc`, verified
from GitHub before FSI-PC-03 began. The prior task's user-review restriction
is retained in its historical session record, not as an active block on the
newly authorized task.

## 2026-11-24 · 血管 FSI 后续验收

1. **灌流管空间收敛。** 在 20 mm 直管保持轴向分辨率的同时加密入口边界层和圆周，复测流量、端面法向应力、近端面积与壁面储量。现有 48 个轴向单元已将出口传递振幅带到 81.20%，独立参考为 80.00%。[可复用的物性、流量与端口](../research/data/fsi-linear-transient-2026-11-24/perfusion.md)
2. **分叉与出口。** 转入一般斜面上的可变面积出口、影像几何、初始预应力及更宽的雷诺数范围。固定斜面入口、三个坐标法轴上的可动出口、独立下游压力、理想化 T 分叉长时储量与恒流分配已有实测。[弯管](../research/data/fsi-rcr-2026-11-24/curved.md) · [出口运动](../research/data/fsi-rcr-2026-11-24/planar-outlets.md) · [分叉](../research/data/fsi-rcr-2026-11-24/branched.md)
3. **并行规模。** 在至少两台物理节点上补充网格、迭代、最大进程内存和 I/O 随并行度的变化，核验跨分区续算。单机进程数、通信条件与各算例的规模已分开记录。[路线图](FSI_PRODUCTION_ROADMAP.md) · [求解器与预条件实测](../research/data/fsi-phase-costs-2026-11-24/pc-recipes.csv)
4. **线性求解与并行退出。** 对 20 mm 两套随附网格，在更大分区上复核真实线性残量、每秩归约和实际进程退出状态，并继续定位多作业并发时的秩内信号。粗网格的 64 次线性修正与同网格直接解可逐步对照。[真实残量与求解选项](../research/data/fsi-linear-transient-2026-11-24/arterial-solvers.md)

## 2026-11-24 · 弹性管加载瞬态

已完成逐端面静压、法向应力、流量和功率输出，以及阶跃条件下 0.5/0.25/0.125 s 的同网格 EONSim–svFSI 对照。1 s 的最大截面差未随步长减小。下一项可独立验收的对照是让两程序施加相同的光滑升载，核对每一步实际施加的阶段压力并分别记录首步运动学、管腔体积和截面位移，再比较其余耦合离散。性能分项计时仍在队列中。[源码和结果](../research/data/fsi-pressure-faces-2026-11-24/README.md)

## 2026-11-24 · 网站内容审阅

优先核对[本次选编目录](../../website/drafts/README.md)中的四份编辑稿，以及学习栏目的 50 项源码表。请核查两套圆管计算的时间格式、移动域各误差的时间层、端到端计时范围与 P2 测试命令。其余 25 份草稿按同一目录中的合编方向接续。

## 2026-11-24 · HPC 调研与 Tet4 黏性核

- 本地已验证：基于 main `89a1a3d` 的数值提交 `4095e4b`，9 个定向 Release 检查。独立工作树内，PR #41 和 #42 的固定版本与此改动组合后，两项圆管回归通过。提交审阅时 #41 已合入主线。
- 下一项数值任务：固定 #42 网格和阶段语义，解释静压阶跃早期响应。同步记录面平均静压、法向牵引、位移、外载功和默认/固定稳定化的影响。
- 下一项性能任务：给当前弹性 FSI 分别报告流体及 ALE 切线、固体核、装配与 PC setup/apply 成本。候选 RCR 出口、Robin 支撑与多节点验收见[调研报告](../research/HPC_UPSTREAM_REVIEW_2026-11-24.md)。

## FSI-PROD-02B / review / 2026-11-20

Baseline `89a1a3d` includes the steady rigid-tube work from PR #38. This
increment targets the low-frequency, pressure-driven Womersley flow in a rigid
circular tube (R=1, L=2, rho=mu=1, alpha=2, sinusoidal pressure drop of
amplitude 0.02 and zero mean). Use the existing component-split end conditions.
Compare a full cycle of accepted endpoint fluxes against the complex analytical
solution after startup. Target amplitude error <2%, phase error <2 degrees,
waveform relative RMS error <3%, last-two-cycle maximum flow change <0.1% of
reference amplitude and maximum net outward flux <1e-10. Check the default
transient stabilization, time/mesh sensitivity, MPI and same-partition restart
separately. For a rigid-wall cross-code check, use svFSI 2022.09.26 at
`94a2ff5`, identical Tet4 connectivity, pressure waveform, end constraints,
time step and generalized-alpha spectral radius zero. Compare the complex
fundamental flow difference against 5% of the circular reference amplitude.
The companion elastic-wall comparison is tracked in
[PR #42](https://github.com/saitoasukakawaii/EONSim-new/pull/42).

For a time-discretization control, hold the 48/8/12 mesh and BDF2 fixed and
compare successive first-harmonic differences on doubling the samples per
cycle. Repeat with one spatially uniform `fluid.stabilization_tau = 0.003`.
This value approximates the default coefficient at the mean cell volume, zero
velocity and 64 samples per cycle. It is fixed before the control solves.
Report the cycle-change floor alongside the differences. The default study
changes the stabilization operator along with the time step.

Local flow and rigid-wall svFSI gates passed on 48/8/12. The pressure trace,
uniform-coefficient control and spatial refinement are documented as separate
observations. The 48/12/18 mesh gives 0.7554% amplitude error and
0.2097° phase error. On that mesh the inter-code complex flow difference
is 1.3046%. The fixed-τ control gives phasor orders 1.960 and 1.991.
[PR #41](https://github.com/saitoasukakawaii/EONSim-new/pull/41) ·
[Inputs, measurements and replay](../research/data/womersley-2026-11-20/README.md)

## CI-DEBUG-ON-DEMAND / 2026-11-13

- 执行范围：默认 Release 增量数值验证、手动 Debug、Release-only 收据及自动合并四项检查。
- 验收：`python tests/test_ci_selection.py`、`python tests/test_agent_auto_merge.py`、`python tests/test_cloud_evidence.py` 和 PR Release 最小算例；实际状态由 Actions 证明。
- 管理员待办：main 必需检查移除旧 Debug、保留四项；当前连接无法访问保护规则管理 API。

## FSI-PROD-02C / review / 2026-11-20

Check the isolated linear elastic wall against the plane-strain Lamé solution
for a pressurized quarter annulus. Use a=1, b=1.2, L=2, E=100, ν=0.3,
internal pressure 0.02, zero exterior pressure and axial end rollers. Preserve
the existing default one-layer FSI mesh. Before solving, set targets of <2%
relative error in inner radius displacement and linearized bore area change,
<3% displacement L² error and <1% change in area compliance at the last
two refined resolutions. Check a second pressure and 1/2/4-rank invariance
(maximum displacement difference <1e−10 m). This structural constitutive
reference will support a subsequent coupled pressure–area comparison.

For a bounded monolithic hydrostatic check, apply the same positive pressure
on both fluid end faces, leave the outside of the solid traction-free, and
keep the quarter-domain symmetries and axial rollers. After a smooth startup
and relaxation, require <3% worst-section linearized area error against Lamé,
<0.1% last-step area change relative to the exact expansion, final fluid
speed <1e−6 m/s, pressure RMS error <1% of the applied pressure and interface
velocity/displacement differences <1e−9. Compare two step sizes to the same
physical endpoint. A dynamic pulse and an external coupled solution are separate.

For the external equilibrium check, run both codes from rest with a constant
0.02 Pa end pressure, dt=0.5 and generalized-alpha spectral radius zero.
Compare the worst-section difference in linearized area strain to 2% of the
analytic expansion. Require each solution to settle and check its area against
the 3% circular target. Retain any rejected external inputs or solves.

The first svFSI run encountered nonfinite arithmetic in its predictor at
spectral radius zero. A floating-point trap identified the division in
`PICP` where this FSI equation has γ=1. For the next paired runs use 0.5
in both programs, as in the upstream 3D pipe example. The wall, pressure,
time step and quantitative criteria are unchanged.

Observed 0.1894% worst-section area error for the finest isolated wall,
0.5684% for the fine coupled BE case and 0.0000227% maximum inter-code
difference relative to analytical expansion for the 48-sector paired case.
The 24-sector cross-code pair misses the analytical gate. The next physical
question is the dynamic pressure–area response. At fixed 48-sector resolution,
complete pressure-step histories on Δt = 0.5 and 0.25 s have peak inter-code
differences of 9.947% and 8.444% of the static expansion.
[PR #42](https://github.com/saitoasukakawaii/EONSim-new/pull/42) · [Measurements and replay](../research/data/lame-wall-2026-11-20/README.md)

## FSI-PROD-02 continuation / in_progress / 2026-11-07

Continued the same `codex/fsi-tube-qualification` branch from `92d63f1`, main
`dc37852`; PR #38 remains open. Source `4113ab8300410459dbfb057db5d4978e7d106aa7`.
Restored locked PETSc 3.23.7 in an 8 GiB Linux container. Added exact pressure/velocity
field and local divergence diagnostics, plus a seed-mesh runner. Five actual serial
solves: 96/12/24 sectors/radial/axial gives flow error 0.546409%, velocity L2 0.320760%,
pressure RMS/drop 0.489014%, end-pressure-drop error still 5.140012%. A 96/8/16
1/2/4-rank comparison has maximum field difference 5.31e-16. These isolated results
are not full PROD-02 acceptance; Womersley, elastic walls, default transient tau,
svFSI, error budgets and full review remain pending. No new PR or merge.
Release tube regression 1/1 and Python 6+3+26 checks passed; historical Debug
results reused, not rerun. Root MPI rejection and initial test-oracle arithmetic
mistake are recorded. [Evidence and replay](../research/data/rigid-tube-seeds-2026-11-07/README.md).


## FSI-PROD-02A / review / 2026-11-06

PR #36、#37 已合入，当前基线 `dc378529538259567a78cea9820a202a6187809c`。
分支 `codex/fsi-tube-qualification` 领取生产路线的刚性稳态管首个独立增量：
同一端面按互斥分量组合压强/速度条件；充分发展 Poiseuille 压降—流量基线；
固定多边形的场加密与圆截面几何误差分开记录。预设验收：最细状态圆管解析流量误差 <2%，
场加密流量差递减且末档 <1%；1/2 rank 场差 <2e-9；端面通量平衡 <1e-10；
解析混合边界、重启签名和非法重叠拒绝通过。Debug/Release 使用仓库入口，最小相关回归。
本增量不代表整个 PROD-02 完成；Womersley、弹性管、默认瞬态稳定化和固定版本 svFSI 对照仍待验收。
实现 `a0d228764850fa838229acb6a6e613933070490f`，本地验收、自审和证据完成。
48边形流量误差1.264676%；12/48边形末档变化0.410813%/0.024769%；MPI场差2.78e-17。
最初level-2不通过，按原门槛加密后通过。Release新增/扩充两项、Debug三项通过；
Release未变regions复用首轮通过，Python网格/重算3项与CI选择26项通过。
48边形压强误差仍3.993089%，不能宣称全场定量资格。
[证据](../research/data/rigid-tube-2026-11-06/README.md)。
[PR #38](https://github.com/saitoasukakawaii/EONSim-new/pull/38) 已创建，状态review，未合并。
云端Debug/Release各26/26、Python35项、网站/增量证据检查通过；数值测试零失败/零跳过。
最后仅补记文档与云端收据，复用这些通过证据，不重跑已完成数值研究。

## FSI-PROD-01 / review / PR #37 / 2026-11-06

用户目标升级为生产级 FSI。主线 `dd27eef` 已合并 PR #36；下方旧 review 状态为历史。
独立分支 `codex/fsi-production-tube` 实施圆形离散流量入口与共形实体壁圆管，
验收包含三时间格式、1/2/4 rank、质量/界面/正几何、同分区恢复与非法输入。
源码远端 `718b7a6` 与本地 `31a04e6` tree 完全一致。仓库脚本/PETSc 3.23.7
Debug/Release 各两项受影响检查通过（tube 与旧 rectangle flow），网格2项、CI选择26项通过。
最大1/4 rank场差5.43e-14，续算差0，质量残差1.56e-17，Jacobian差9.92e-9。
首次负例预期错误及Debug OpenMP启动失败均保留；PID隔离后完整Debug tube通过。
[本阶段证据](../research/data/fsi-tube-2026-11-06/README.md)。本地验收与自审完成；[PR #37](https://github.com/saitoasukakawaii/EONSim-new/pull/37)
已创建；[数值CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/42170183765)
Debug/Release 各31/31通过，零失败/零跳过；网站与增量证据检查通过。
源码/证据head `29d8082` 的合并预览 `92a28b5` 与本地验收tree完全一致。
本阶段完成、待人工审查合并；不自动合并。
[生产路线](FSI_PRODUCTION_ROADMAP.md)；[接口和算例](FSI_CIRCULAR_TUBE.md)。
下一阶段为定量圆管/默认稳定化资格，再到 RCR/外壁支撑、实际几何与多节点规模。


## FSI-QA-01 / review / 2026-11-06

本轮领取质量预算有效性修复，基线 `815755e`，实现 `80571b102e31dd2e7664a64a39a92efc8402045c`。本地验收完成：拒绝NaN初始状态、非正体积/接受步长、算术溢出；有效非零时间续算保持可用；26项Python检查与9组22400行归档重算通过。仅后处理修改，无新增数值求解或性能结论，等待分支合并。

FSI-NEXT-03 已由 PR #35 合并为 `815755eb15ffb63299487e8f9163ddc9d242a2f2`，状态done（固定τ限定范围）；以下review描述为历史。下一项数值研究仍是默认dt相关稳定化的误差分离资格，未在本轮实施。


## FSI-NEXT-03 / review / PR #35检查通过

固定τ=.05的n=2/4/8、dt=.001/.0005六状态分别在77/88、39/49、31/31周期达到连续三周期判据。
全部完成三个十周期尾项区间和两周期真实100相位采样；时间/瞬态/采样预算的逐字段最大比分别为2.765560%、0.589428%、0.001042%，均严格小于10%。
空间五场差均递减，但观测阶不统一，不能宣称全场二阶或连续模型渐近误差已证明；默认随dt变化的τ候选仍未通过。
18个可恢复包迁移后核验49305文件，实际尾项与完整预算重算完全一致，原receipt未改写。
全部周期与追加研究审计77100行接受历史，质量/流量/正几何和100相位边界约束通过。
本机构建及fsi_periodic 1/1（含1/2/4 rank）、迁移修正e4bda86的6项检查通过；其余未受影响历史检查复用，本机未重跑。
本地验收与自审完成；[PR #35](https://github.com/saitoasukakawaii/EONSim-new/pull/35)已创建，[云端数值CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/42049457299)主锁Debug/Release各29/29通过，零失败/零跳过；54项Python检查与[网站/草稿隔离](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/42049457283)通过。状态review，未合入main，不自动合并。[本轮证据](../research/data/fsi-next-03/local-recovery-2026-11-05/README.md)。

用户已明确授权上传代码与数值证据，并在验收后创建PR。下列旧in_progress记录为历史。


## FSI-NEXT-03 环境中断检查点 / 2026-11-03

执行环境被标记 unavailable，exec-server恢复超时；当前无法确认后台进程存活。不是预算耗尽，也不是整体完成。最后完整远端源码/证据检查点20ac3af；本提交通过GitHub API保存断开前已验证的两项Python修改和恢复记录。未创建PR。

默认稳定化n=2半步长dt=.0005在136周期达到周期判据，但20相位压强场差0.08908已超过末档100相位空间差0.03899的10%；候选拒绝，阈值不变。默认tau显式依赖integration_dt，时间加密同时改变稳定化；不能把全部差异解释为积分截断误差，也不据此宣称程序错误。固定tau=.05的三网格、半步长、尾项和100相位对照已排入单一MPI队列，尚未取得完整结果。n=4默认半步长最后确认在第28周期。

旧队列重复启动造成额外Release回归4项OpenMP启动断言失败、3项通过；失败日志在本地duplicate-worker-release，尚未确认推送。旧worker已退出，4项串行补验已排队。底层断言及旧描述符再次出现的精确原因未证实。n=4跨构建完整周期重放全部场差0；固定tau n=2旧状态7700行完整历史、压降/质量/几何/无滑移独立审计通过。断开前执行 `python tests/test_fsi_space_metrics.py`，5/5通过，包括新增固定tau一致性与不一致拒绝；不代表完整数值预算通过。

恢复顺序和未上传证据见 `docs/development/FSI_NEXT_03_RECOVERY.md`。恢复环境后继续同一分支，全部验收/证据/审查前不创建PR。

本队列用于跨 Codex Goal / Cloud Task 接续研发。每个 Goal 只领取一个有明确验收条件的里程碑任务。

## FSI-NEXT-02 / done

2026-11-03 用户授权，20 小时为预算而非验收证据。基线 main `b2755b671ebffc4ad858d560214d4a7377eaf05e`；独立分支 `codex/fsi-next-02-periodic-flow`。
实现 `9bde79765ee57a2c42eb2964ac8297ec6246e3a7`；本地功能、验收、自审及记录完成；[PR #33](https://github.com/saitoasukakawaii/EONSim-new/pull/33) 已合入 main，合并提交 `4f3a995de45dc1221a5303d7ed8a8a0104bd9f2e`。PETSc 3.23.7 Debug/Release CI 各29/29与网站/草稿隔离检查通过；[证据](../research/data/fsi-flow-2026-11-03/README.md)。周期体积流量驱动、无滑移弹性顶壁通道、移动域质量验证。

本次落实的验收：离散入口流量与独立波形计算误差 <1e-12；刚性壁零速度与界面速度/位移相容 <1e-12；阶段全局通量残差 <1e-9（基准流量 .01）；表面积分与体散度相符 <1e-12；BE/BDF2/generalized-alpha、1/2 rank 与同分区恢复字段差 <2e-9；正阶段/终点几何；周期参数签名和非法输入拒绝；整体 Jv、真实缩步重放；至少六个驱动周期、时间步和空间网格研究，报告体积累计误差及周期响应，不能把 secant 与 stage 时间层差异误判为连续性残差。Debug/Release 使用仓库编译脚本，受影响旧入口/压力回归，证据和草稿已完成；无空间渐近收敛或严格周期稳态声明。未检索到此前20小时计划原文，以上为本次按用户目标制定的可执行验收，非历史计划引用。

## FSI-NEXT-01 / done

基线 `06b05c4`；分支 `codex/fsi-inlet-reliability`，生产实现 `0d93d41`/`69692ee`，研究脚本 `32783a5`。速度入口与弹性壁通道、面积/几何诊断、精度与性能实验已完成本地验收：Debug/Release 各 5 项（4 项主检查 + 1 项旧弹性体补验）；分场时间阶、时间污染 9.51% 的空间研究、1/2/4 rank 的 30 个正式性能样本通过。用户授权全部完成后创建 PR，20 小时是估计，允许必要超时。已核对 PR #32 由远端合并为 `b2755b6`；本次未执行其合并，下面原记录保留历史验收来源。见 [证据](../research/data/fsi-next-2026-11-03/README.md)。

## FSI-LOAD-01 / done

用户授权：平滑周期压力驱动的单体 FSI、响应 CSV、流固时间序列及针对性验证。基线 `417e6f9`，分支 `codex/fsi-periodic-pressure`；验收及记录完成后才创建 PR。10 小时为工程量估计。实现 `a6c6761`；Debug/Release 针对性检查与双 rank 示例已通过，已创建 [PR #31](https://github.com/saitoasukakawaii/EONSim-new/pull/31)，云端 Debug/Release 各 24/24 与网站检查通过；已由远端合并为 `06b05c4`。证据见 [验收记录](../research/data/fsi-pressure-2026-11-03/README.md)。

## 状态定义

- ready：依赖满足，可以开始。
- in_progress：当前有一个 Goal/Task 正在执行。
- blocked：存在明确阻塞，必须记录原因。
- review：已有可审查变更，等待审核或剩余验收；注明本地、PR 或合入状态，合并不自动代表全部测试通过。
- done：验收证据已记录且已合入 main；通常走 PR，本次按用户明确授权直接整合。
- deferred：暂缓，需由需求或性能证据重新触发。

## 当前队列

| ID | 优先级 | 状态 | 任务 | 交付与验收 |
|---|---:|---|---|---|
| FEM-G2C | P2 | done | P2 瞬态扩散闭环 | 基线 1bc87a7；实现 d19a032；BE/BDF2/alpha、同分区重启、接受步输出及本地 1/2 rank 验收完成，Release 5/5、历史故障 8/8；[PR #29](https://github.com/saitoasukakawaii/EONSim-new/pull/29) 云端 Debug/Release 各 15/15 通过，已由远端合入 main（dff9116）；最终证据补记另提纯文档 PR |
| FEM-G2B | P2 | done | P2 Robin 与纯 Neumann 边界 | [PR #28](https://github.com/saitoasukakawaii/EONSim-new/pull/28)；1/2 rank patch、物理零均值、用户输入与不相容载荷拒绝通过；云端 Debug/Release 各 10/10 相关检查通过，已合入 main（1bc87a7）；复用历史证据，本次未运行 |
| FEM-G2A | P2 | done | 直边三角形 P2 稳态 Poisson，D/N，1/2 rank | edfc73c 已接入分区/装配/输出，本地 Debug 1/2 rank patch、空间收敛和失败检查通过；[PR #27](https://github.com/saitoasukakawaii/EONSim-new/pull/27) 云端 Debug/Release 各 19 项相关检查通过；2026-11-01 已合入 main（c0745ea），复用既有验收证据 |
| CI-INCREMENTAL-01 | P1 | done | PR 增量 CI、精确执行与同 PR 成功证据复用 | [PR #26](https://github.com/saitoasukakawaii/EONSim-new/pull/26) 已合入 main（35bf1a1）；首次主锁 Debug/Release 各仅 Poisson 1/1 通过，文档后续提交实际零构建/零数值测试并继承原证据；保留手动全量，PR #26 已合并 |
| TEST-POLICY-01 | P1 | done | 固化增量验证与历史通过证据复用约束 | 基线 3df1c31；仅文档，ef20e03 随 PR #26 合入 main（35bf1a1）；检查文档差异及链接，该阶段不开发、不编译、不跑数值测试；自动 CI 改造由 CI-INCREMENTAL-01 承接 |
| FEM-INTEGRATION | P1 | done | G0B → G0 → G5 → G1 连续主线交付 | 基线及每阶段真实数值/MPI验证、独立审查、最终CI/PR与允许时合并；PR #23已合入main；本地与云端60/60/13通过，见集成验证记录 |
| DOCS-01 | P1 | done | 全仓 Markdown 进度与链接审查 | 88 份既有 Markdown 已审查，修订及静态验证见 [审查记录](MARKDOWN_AUDIT_2026-10-31.md)；[PR #25](https://github.com/saitoasukakawaii/EONSim-new/pull/25) 已合入 be21882；本地静态检查、远程 Debug/Release 各60/60及网站/草稿隔离通过 |
| DEV-PROCESS-POLICY | P1 | done | 固化 PETSc 主力 CI 策略与持续知识积累要求 | [PR #24](https://github.com/saitoasukakawaii/EONSim-new/pull/24)；3.23.7 Debug/Release 为日常矩阵，3.19.6 手动专项；AGENTS、进度、队列、会话日志与知识索引同步更新；已合入 main（a508e3d），本次未复查远程 Checks |
| FEM-G0B | P1 | done | 旧存储上的语义与 physics/quantity/hybrid PC 接入 | 依赖基线；独立验收字段、父编号、唯一界面代表、刚体、空本地块及真实求解 |
| BRANCH-02 | P1 | done | 合入新增 G0A 并清理全部 7 个非主分支 | [源提交与检查](BRANCH_CLEANUP_2026-10-31.md)；保留 main，无生产求解器改动 |
| BRANCH-01 | P1 | done | 清理 18 个已合并分支并整合其余 6 个 | [源提交、取舍和检查](BRANCH_INTEGRATION_2026-10-30.md)；不编译，数值验收不随合并自动完成 |
| HPC-02 | P2 | done | 独立流体固定图 COO Jacobian 装配（PR #21 合并） | 证据见 FLUID_COO_ASSEMBLY_2026-10-30；保留默认路径，Release 既有超时等局限按报告记录 |
| FEM-G0A | P1 | done | DoF 语义、存储排列与 FSI 分块预条件详细设计及独立代数参考验证 | [专题与迁移切片](../architecture/FEM_G0A_DOF_AND_BLOCK_DESIGN.md)；20 项标准库测试通过，设计分支已审查合入；无 C++/MPI/PETSc 数值验收，G0已按后续授权实施验收 |
| FEM-G0 | P1 | done | DoF 语义、排列与物理场/物理量/混合 PC 树 | 现有 Tet4 结果与置换等价、叶子覆盖互斥、空本地块；依赖 G0B 及真实 1/2/4 rank 验收 |
| FEM-G1 | P2 | done | 规范化 reader、Gmsh4.1、Tri3/Quad4 二维标量闭环 | G0/G5 后；方向/标签/边界/MMS，禁止将读入等同求解 |
| FEM-G2 | P2 | deferred | entity DoF、不同阶空间与通用 Dirichlet/Neumann/Robin | G0/G1 后；trace、lifting、纯 Neumann、modal/nodal 与混合稳定性 |
| FEM-G3 | P2 | deferred | Hex8 及相容混合体网格 | G1/G2 后；过渡面、真实混合 patch、MPI 与几何验证 |
| FEM-G4 | P2 | deferred | form/约束驱动稀疏图与通用并行 VTU | 随 G2/G3 增量交付；远程/面项连接、字段采样、失败不发布 |
| FEM-G5 | P2 | done | BE 映射、变步长 BDF2、两类 generalized-α | BE/BDF2及共同stage alpha已接入独立场/ALE/单体FSI；最终本地与云端60/60/13通过，PR #23主线交付 |
| FEM-G6 | P3 | deferred | 非一致界面投影/mortar 到移动单体 FSI | G2/G4/G5 后；重现、力/功、搜索覆盖、Jv 与分布式对照 |
| FEM-G7 | P3 | deferred | 高阶批次、partial assembly/matrix-free 与预条件 | 目标业务触发；同精度算子对照、总耗时/内存，不只测 kernel |
| FEM-G8 | P3 | deferred | 配置 schema、inspect、recipe；按需 Python/DSL | 易用性随每阶段交付，native 热循环；暂不建设完整编译器 |
| INFRA-01 | P1 | done | 可复现云端构建、MPI 故障修复与核心数值 CI | 原分支 3 个 CI job 成功；合并时修正 ABI 检查范围与证据解析；72a3356 本次主环境 Debug/Release 35/35、旧版针对性7/7通过；最终PR #23主锁60/60及旧锁13/13云端通过，完成集成验收 |
| HUB-01 | P0 | done | 持续研发状态文件、文章模板和知识采集 Skill | 本 PR；文件可用、链接有效、网站构建通过 |
| SOLVER-01 | P1 | done | PETSc NonlinearSession 对象生命周期审计 | 源码调用链、对象生命周期表、setup/assemble/solve 计时方案、复用风险和是否实施的建议；本任务不改求解器 |
| SOLVER-01B | P1 | done | 固定 transient 案例的诊断开销基线（依赖 SOLVER-01 已合并） | 1/2 rank、每组至少 3 次、保存命令与原始日志；固定 rank 输出一致；明确计时边界，不将差异当作持久化收益 |
| SOLVER-02 | P1 | done | 多时间步 solver setup 性能基线 | fluid/elastic、各3次、逐步数据和首步/后续步统计；仅测量分析，不改求解器 |
| SOLVER-05 | P1 | done | 修复重复线性求解 KSP 所有权（依赖 SOLVER-01 审计） | 成功/失败/恢复调用均释放 PC；1/2 rank 回归和 Poisson 验证通过；独立 PR |
| SOLVER-03 | P2 | done | Newton 变量/方程一致缩放审查与规格 | 推导缩放后的未知量、残量、Jacobian、约束、线搜索和预条件器变换；先形成规格再实现 |
| SOLVER-03B | P2 | deferred | 按 SOLVER-03 规格实现可选一致缩放 | 由具体算例需求及规格审核触发；单位/非均匀尺度、物理验收、约束/反力、1/2 rank 和失败恢复验证 |
| SOLVER-04 | P2 | done | Schur/GAMG 网格规模行为分析 | 记录网格、DOF、块迭代数、粗层、内存和耗时；不预设网格无关性 |
| SOLVER-04B | P2 | done | 补齐求解器层级算子尺寸（依赖 SOLVER-04） | 只读已有算子；报告 global/local 行列；Schur 1/2/4 rank 与失败/初态收敛回归通过 |
| HPC-01A | P2 | done | 非线性装配阶段计时（HPC-01 的首个增量） | 分别报告 callback/错误同步/最终装配/约束；明确计时边界；Schur 与失败恢复回归通过 |
| HPC-01B | P2 | done | 稳态流体装配阶段基线（依赖 HPC-01A） | 三网格、1/2 rank、各 3 次；阶段范围/原始证据/直接解对照；不将回调等同纯 kernel |
| HPC-01C | P2 | done | transient fluid/FSI 装配阶段测量（用户同意继续建议任务） | 1/2/4 rank、每组 3 次；首步/后续步统计；物理解对照及原始证据 |
| HPC-01D | P2 | done | 独立流体 kernel/插入计时（用户要求继续上一轮建议） | 显式开关；逐rank/逐步计数；steady/transient/tagged 1/2 rank 开关对照通过 |
| HPC-01E | P2 | done | 流体单元计时开关扰动与基线（继续用户已提出候选） | 1/2/4 rank、交替顺序配对重复、warmup；物理解/迭代不变；原始数据和范围 |
| QA-01 | P2 | done | profiling 日志验收加固（PR #20 已合并） | 真实归档日志可解析；非有限/非整数原因与计数、缺失指标/根节点、重复层级及错序步被拒绝；加入 CTest |
| HPC-01 | P2 | deferred | MPI 稀疏装配与通信 profiling | 分离本地 kernel、远程插入、MatAssembly、halo exchange 和 KSP 时间 |
| HUB-02 | P3 | deferred | 将 PETSc 生命周期审计整理成正式教学文章 | 结合性能数据更新草稿；人工审核后发布 |

新增 FEM-G0–G8 的详细设计、依赖与验收唯一入口是 [通用 FEM 规划](../architecture/GENERAL_FEM_ARCHITECTURE_PLAN.md) §13。ARCH-01 的规划文档已随 BRANCH-01 集成，不能解释为 G0–G8 实现完成。FEM-G0A 设计与参考验证已按用户后续授权审查合入，子任务 done；该分支整合记录为历史；当前已按用户授权执行G0B/G0/G5/G1。


## DEV-PROCESS-POLICY / 2026-10-31

用户要求将 PETSc 3.23.7 设为日常主力 CI，PETSc 3.19.6 仅保留手动兼容验证；并将跨 Codex Task 的持续知识积累固化为根目录 `AGENTS.md` 规则。PR #24 同时承载 CI 和开发流程规则，已合入 main（a508e3d）。普通开发任务不因此增加多版本测试；无复用技术成果时不创建知识文章。本次仅从 Git 历史和工作流核对合并及策略，未读取远程 Checks，也未重跑数值测试。


## 历史任务规格与检查点

以下保留任务领取时的规格、预算和阶段状态；最新结果以上方队列表及 [集成验收](FEM_INTEGRATION_VALIDATION.md) 为准，不将历史 in_progress/review/deferred 当作当前待办。

## HPC-01C：多时间步装配阶段测量（已完成）

### 目标

使用 PR #13 新增的阶段计时字段，建立可复现的 MPI 装配测量基线。此任务只运行测量、解析日志和分析，不修改求解器代码。

### 执行要求

1. 读取 L2 离散算子计时契约及 PR #13 的实现，准确解释 callback_seconds、failure_sync_seconds、assembly_finalize_seconds、constraint_seconds、assembly_seconds、ghost_seconds 和 linear_seconds。
2. 从现有案例中选择至少一个装配成本足够稳定的代表算例；如资源允许，再增加 transient fluid 或 FSI。
3. 固定 main commit、Release 构建、CPU/内存、编译器、PETSc/MPI 版本、网格、DOF、容差和 PETSc options。
4. 在可用资源范围内运行 1/2/4 rank；每个配置至少 3 次重复，保存原始日志。
5. 报告每步与每次运行的中位数、离散程度和 rank-max 口径；区分首步与稳定步骤。
6. 阶段时间有包含关系且 rank 最大值可能来自不同 rank，不得直接相加或将 callback/assembly_finalize 解释为纯 kernel/纯网络时间。
7. 同时检查 SNES/KSP 迭代数、最终残量和物理解差；不放宽容差。
8. 不将单节点多 rank 结果写成多节点强扩展结论。若 Cloud VM 资源不足，记录阻塞并提供在 HPC 上复现的命令。

### 完成标准

提交可复现命令、环境信息、逐 rank 原始日志、统计表、阶段边界解释和瓶颈结论；明确下一步是优化、需要更细计时，还是暂缓。知识草稿保留在 website/drafts/。

## HPC-02 历史任务范围

HPC-02 基线：24eae624ee93b3e1989312e1b1b273217571310f。预计工程工作量 7–9 小时：接口与失败语义 1–1.5h，固定图缓存及流体接线 2h，数值/MPI/恢复回归 2–2.5h，Release 配对测量和文档/复核 2–3h。此为工作量估计，不作为实际耗时或完成证据。
范围为独立固定网格 Tet4 流体的 Jacobian COO；残量仍使用原 Vec 插入，FSI/ALE/固体、方程、停止容差和默认装配算法不改变。验收包括空贡献 rank、重复索引、远程行、重复更新清零、非零约束与原始反力、单 rank 局部拒绝后的共同失败和同对象恢复；真实案例覆盖 steady/transient/tagged、压力归一化和同分区重启。性能只报告实测配对数据，不预设加速门槛。

## 任务领取规则

1. 一个 Goal 对应一个主要任务和一个验收终点。
2. 开始时将任务标记为 in_progress；结束时标记为 review 或 done，并按 AGENTS.md 完成实质任务的进度、队列、会话日志和知识索引更新。
3. 任务受阻时记录阻塞与解锁条件，不要无限重试。
4. PR 合并后才能标记 done。
5. 下一 Goal 必须重新读取 main 的最新进度和任务队列。

SOLVER-02 测量已完成，见 docs/research/MULTISTEP_SETUP_PROFILE_2026-10-30.md；结论为暂缓持久化原型，已由 PR #8 合并。后续优化需由业务规模或新增性能证据触发。

SOLVER-03 本轮因用户要求继续研发而领取，仅完成审查、规格及独立代数验证；实际求解器缩放实现仍需后续独立任务，不引入配置键。

SOLVER-03 规格及精确代数验证见 [审查报告](../research/NEWTON_SCALING_SPEC_2026-10-30.md)，已由 PR #10 合并；未实现求解器坐标缩放。

SOLVER-04 本轮范围：稳态流体单位立方体，2/4/6 subdivisions，1/2 rank；各组直接解参考及 3 次 Schur 重复，保存原始日志、字段差、层级、内存与计时，不外推大规模性能。

SOLVER-04 已完成本轮有界测量，见 [报告](../research/SCHUR_MESH_PROFILE_2026-10-30.md)；已由 PR #11 合并。后续大网格/FSI 或粗层成本测量需明确目标，不根据小样本直接调参。

HPC-01A 实现成功评价的阶段计时，已由 PR #13 合并；HPC-01 尚缺纯 kernel/插入分离与目标规模证据，保持 deferred，不把诊断接线当作完整 profiling 结论。

HPC-01B 已完成稳态三网格装配阶段重复测量，见 [报告](../research/ASSEMBLY_PHASE_BASELINE_2026-10-30.md)，已由 PR #16 合并。未据此改求解器或作纯通信成本归因。

HPC-01C 已完成 fluid/elastic、1/2/4 rank、18次运行及180步测量，见 [报告](../research/TRANSIENT_ASSEMBLY_PROFILE_2026-10-30.md)，已由 PR #17 合并。没有新增 ready 任务；后续仍由用户选择。

HPC-01D 已实现独立流体显式单元计时，并通过 Release/Debug 三案例1/2 rank开关对照，已由 PR #18 合并。FSI/ALE、owned/remote插入分离与计时扰动测量未完成；无新增ready任务。

HPC-01E 已完成1/2/4 rank、每配置5对测量及6次预热，见 [报告](../research/FLUID_ELEMENT_OVERHEAD_2026-10-30.md)，已由 PR #19 合并。观测范围不足以支持固定开销或优化结论；无新增ready任务。

## INFRA-01 阶段记录

基线为 PR #21 合并后的 38a5e51。原分支 d3f69d1 的 [GitHub Actions run 41060786421](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/41060786421) 已完成且成功：PETSc 3.23.7 Debug / Release 与 3.19.6 Release 三个 job。本轮只读取历史结果，不重新触发工作流。

源分支后续至 787372e 的恢复说明、精简证据、资源检测、包缓存隔离与单机 MPI 传输适配也已纳入。5745fd3 的 CI 41063030121 三个 job 成功；来源分支已创建 PR #22，本次按用户要求整合。原分支完整记录见 [INFRA-01](../research/INFRA_01_REPRODUCIBLE_MPI_CI_2026-10-30.md)；其云端执行属于先前开发会话。

依赖锁、恢复脚本、MPI 失败处理和测试已随分支集成；合并审查额外把 OpenMPI/int32 检查限定为云端显式启用，并使 JUnit 解析拒绝重复、缺失与错误结果。6 项纯 Python 解析器回归通过。

按用户要求，本次不编译，不运行 CMake 配置、CTest、MPI、性能或网站构建。最终集成提交的 Debug/Release 数值回归与环境恢复没有重新验证；原分支成功记录不能替代这些检查。该任务保留 review，后续按用户安排完成集成验收，不自动开启下一轮构建。


## FEM-G0A 历史范围与交付

10 小时是工程量预算，不是实测耗时。以 `f44c3e0e81f090637f6f21a7b63a9d12d3e30424` 为源码事实基线，开始时最新 main 一致且开放 PR 查询为空。
任务从 in_progress 转为 review；2026-10-30 先按要求本地交付，2026-10-31 用户追加授权提交并推送 `docs/fem-g0a-dof-design`，不创建 PR、不合并、不触发 CI。三种分组、固定 K/W 与 lifting/置换、父块分布式编号、所有权/失效/成本和后续切片见专题。
20 项 Python 标准库参考测试只证明合成代数与分区索引逻辑；不构成真实 MPI/PETSc、FSI 稳定性、性能或 INFRA-01 最终集成验收。FEM-G0 整体不标 done。


## BRANCH-02 / 2026-10-31

用户追加授权合并并清理远程分支，替代上面 FEM-G0A 原交付阶段的“不合并”限制。已审查 G0A 源提交并复验 20 项参考测试；检查工具的 UTF-8/CRLF 修复通过正反例。FEM-G0A 为设计子任务完成，FEM-G0 整体及 G0B/G5/G1 的生产开发尚未执行，INFRA-01 的最终集成数值验收仍 review。分支及提交清单见合并清理记录。

## FEM-INTEGRATION：2026-10-31 历史授权与检查点（已完成）

接续检查点：`47b5bd4` 已合入G0，主线数值CI成功；新分支 `codex/fem-time-mesh`。
整体任务 in_progress。G0B已有实现；G0完整验收补强 in_progress；G5、G1仍为已授权待依赖完成。
本轮剩余工程量估计（非实测耗时）：基线复核3–5h，G0补验4–8h，G5 35–55h，G1 25–40h，最终集成6–10h。
用户明确允许当前WSL2验证，并要求CI云端复验。前序4CPU/32GiB云机记录不用于描述当前执行器。

用户已明确授权 G0B/G0/G5/G1 实现、依赖恢复、真实构建/MPI验证、阶段提交推送、审查后PR和受保护规则约束的主线合并。其它 deferred 阶段仅实施本闭环必需子集。ready 表示已授权，仍须遵守行内依赖，不代表可并行跳过前置验收。

- 基线 main：`72a335604a50c1ae27516b8bde15e05564b5748b`；开始时无未合并 PR。分支 `codex/fem-g0-g5-g1`。G0A 已合入，复用现有20项参考验证，不重复开发。
- 快照旧未提交 G0A 文件已保护至 git stash（`preserve restored FEM-G0A work before integrated implementation`）及 `/workspace/recovery/fem-g0a-20261031/`，不混入本实现。
- 工程量估计（不是实际耗时）：基线3–5h，G0B/G0 16–24h，G5 35–55h，G1 25–40h，最终集成6–10h。
- 资源：cgroup 4 CPU、32 GiB；使用仓库锁恢复 PETSc3.23.7 于 `/workspace/eonsim-cloud`，命令退出0。基线首次配置发现快照旧缓存引用已消失的 `/tmp/infra-pristine` Ninja；旧目录移至证据区保留，正在从空构建目录重跑。
- 当前没有新增生产能力或完成数值验收；INFRA-01 保持 review。证据临时目录 `/workspace/engineering-evidence/`，完成后提交精简可复现结论。
- 后续顺序：主环境 Debug/Release all → 3.19.6 failure/state → G0B生产适配及G0验收 → G5 → G1 → 完整回归与审查/CI/主线交付。

### 基线验收更新

锁定主环境从新的依赖前缀恢复，清空（移走保护）快照中的旧构建产物后运行 Debug/Release `all`，实际各35项全部通过。3.19.6 Debug `mpi-failure` 7项全部通过。运行时链接及2/4 rank主环境预检通过；恢复命令再次执行成功。精简机器可读清单见 [baseline.json](../research/data/fem-integration-2026-10-31/baseline.json)。Release/legacy 的 dirty 标记包括任务文档及尚未接入构建的新头文件；当时生产代码仍为72a3356。

G0B/G0当前生产实现、独立审查与主环境43/43各模式通过；兼容环境10项失败状态、7项分组重启、最新4项补验通过。状态review，待整体CI/PR/main；G5/G1尚未实现。

### 2026-12-12 · FSI DEV 01–03

[约束方向展开与 MPI 失败传播](../development/FSI_DEV_01_03.md) · dfb5186 已上传。待核对 Release、独立方向导数和单因素计时。

## PERSIST-01～18 · 2026-12-13

待完成 PR #127 最终增量 CI 与人工审查；不得绕过保护。现场先配置固定 service_commit、site.json、授权 Codex CLI 及 SSH；真实小回放验证服务器原件不回传，随后验证两个真实独立研发轮与本地重启、失败恢复、预算和无依赖任务旁路。只有现场证据通过才签发 PERSIST-18；不重算原历史算例，不把替身算作真实站点。STABILIZE 任务依据受影响路径与已批准计划接续。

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

## FSI · 2026-12-14 · Shared trace audit

Before applying the row audit to a new partition, check the state lift, row order and shared velocity aliases against that capture. Keep unrepresented rows separate.

## 2026-12-15 | Snapshot evidence tools

Keep 5d86e3f until remaining solver ports are reconciled. The 44 tests at 2babf4b do not qualify a production trajectory or the optional VTK reader.

## 2026-12-19 | M94 cofactor audit

Recovered the optional cofactor audit and its synthetic regression. A comparison on the authenticated B80 capture still requires the original inputs. Retain the recorded row failures until that case has independent evidence.

## 2026-12-23 | FSI-MX | 非精确 Newton 与四场装配

本轮代码与本地验证已完成。批次 mx-7951cd7-2601 的结果仅在用户启动第二阶段后核查。不得轮询、重复提交或自动合并。重点核对两个网格六组交叉对照、N7～N9、R0～R5、物理误差与分解复用。

## 2026-12-23 | FSI-MP | 原生 MatNest 与 N9 的配对试验

本地开发后冻结 mp-7951cd7-2602，与上一批分目录。计划以作业 2546 为前置，依次进行构建、冒烟、两组筛选、两组正式计算、诊断和报告。以 handoff.json 和提交回执为准。提交后停止，后续生产结果待用户单独启动审查。

## 2026-12-30 | FSI-W1 | 多步结构响应和 ASM-ICC 粗校正

本轮以 539d0ce 的 PackSolo 为基准，验证结构多步与速度逆的单项和组合，比较固定及缺陷选秩的平衡粗校正。仅一次独占 Slurm 分配，双网格分别三轮 200 步，另取隔离的同状态 Schur 诊断。提交后停止，全部终止再读取报告。

## 2026-12-30 | FSI-P1 | 2636 两网格优胜组的独立优化

冻结 34 万 V 和 257 万 W1。隔离单元装配、外层切线、结构三角、ALE AMG 和独立压力更新的贡献，分开正式计时与真实 Schur 作用诊断。单次 Slurm 分配，三轮各 200 步，提交后结束本次执行。

### FSI-P1 交接

本地开发及预验收完成。单次独占分配，作业号以批次交接文件和 submit-once/job 为准。只在全部终止后核对 Slurm 终态、退出码、归档校验及 34 组筛选、102 个计时、34 个诊断记录。无自动重投。

### 2026-12-31 | FSI-P1 跟进完成

已核对 2637 的 34 个配置、三轮正式结果和独立诊断。后续候选为 34 万单元批处理和 257 万 ALE 层数与粗层扫描对照。P2 尚未提交。

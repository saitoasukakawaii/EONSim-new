# EONSim Knowledge Log

## 2027-01-01 | FSI 子块插值空间

[算法草稿](../../website/drafts/fsi-field-near-nullspace.md)记录分量 Laplace 与弹性网格近零空间的差别、界面消元后在有效行上构造旋转场的方法，以及压力常数、出口附加变量和 Schur 预条件矩阵更新的处理。实现 c35593ad，验证范围见[会话记录](../development/CODEX_SESSION_LOG.md)。未发布，暂无患者网格性能结论。

## 2026-12-31 | 复用矩阵自由插值与独立壁厚细化

[b5044cc1](https://github.com/saitoasukakawaii/EONSim-new/commit/b5044cc1ad7ac6fd4667e811055073763ae49537) 复用张量收缩，[7044992c](https://github.com/saitoasukakawaii/EONSim-new/commit/7044992cb62d10216515532139430697e0461d83) 在 Q1 固体块内做固定次数的预条件 Richardson 校正，[4dbab72c](https://github.com/saitoasukakawaii/EONSim-new/commit/4dbab72cb8ea5a8a3828268f960c40e9c606f6f4) 将薄壁离散的厚度与面内方向分开考察。见[推导和适用范围](../../website/drafts/nurbs-matrix-free-fsi.md)。参考 [张量积求和分解](https://doi.org/10.1016/j.cma.2014.12.013)及 [Leonetti 等关于厚度和插值锁定的分析](https://doi.org/10.1016/j.cma.2017.11.025)。当前仍用三维超弹性实体与原有求积，未采用壳体应变修正。[a7245da1](https://github.com/saitoasukakawaii/EONSim-new/commit/a7245da1d0937b1d37929de8edaf4646225e1afa) 用同一参考态两次矩阵自由方向作用之差消去惯性和流体贡献，核对开口面板柔度。

## 2026-12-31 | ALE 流动频率与三支管弹性侧壁

[b217b69e](https://github.com/saitoasukakawaii/EONSim-new/commit/b217b69efe2813321d6927a7fd00ee2726f5aa14) 参考 [Jia 与 Esmaily，式 10](https://doi.org/10.1038/s41598-023-46316-4)，按当前流体域积分 ALE 加速度与相对速度的模平方，用后向欧拉差商及前一步接受值构造频率。[fa38b7e7](https://github.com/saitoasukakawaii/EONSim-new/commit/fa38b7e712fd641a6c3c637352ea5111bdeb5651) 在[三分支试验](../../website/drafts/nurbs-matrix-free-fsi.md)中跟踪三块可动支管壁及四个定截面出口。面板为合成验证几何，未作患者标定。

## 2026-12-31 | 分离稳定化时间尺度

[78ebd2a6](https://github.com/saitoasukakawaii/EONSim-new/commit/78ebd2a620d08702b038acf547c848612c4a764e) 参考 [Jia 与 Esmaily](https://doi.org/10.1038/s41598-023-46316-4) 关于时间细化同时改变流体稳定化项的分析，提供固定尺度对照。当前由调用方指定，尚未从速度及加速度全域范数动态计算。详见[离散定义](../../website/drafts/nurbs-matrix-free-fsi.md)。

## 2026-12-31 | 有理体积分与离散体积平衡

[c4169202](https://github.com/saitoasukakawaii/EONSim-new/commit/c41692028f75215fec7563fd6261585e52f1b21f) 在不改变控制网的条件下增加求积点。[346aced2](https://github.com/saitoasukakawaii/EONSim-new/commit/346aced22756f2f3ecfdda3ab55f7f83715833f1) 在开口两侧共享相同的二分迹，用独立面通量和扫掠体积作核对。三点积分下连续方程常数检验函数的总残量接近零，但在同一离散解上用每轴九点积分复算，散度积分为流入体积的 −0.7164%。[矩形张量实现和参考文献](../../website/drafts/nurbs-matrix-free-fsi.md)与[两种时间步的复核](../development/CODEX_SESSION_LOG.md)。

## 2026-12-31 | 多出口低秩修正与周期验证

[文献与推导](../../website/drafts/nurbs-matrix-free-fsi.md)记录 [b76585bd](https://github.com/saitoasukakawaii/EONSim-new/commit/b76585bd5e5a53f53307e6cc886bc7483182306e) 的端口矩阵和 [c716e00d](https://github.com/saitoasukakawaii/EONSim-new/commit/c716e00d74503ef34f775f46a1a0b5a974c6a73f) 的几何、周期重放及流量核对。端口阻抗各自独立，体内的逆作用使响应相互耦合。相邻周期变化、给定流量下的电容压力周期解和流体体积平衡分别报告。

## 2026-12-31 | NURBS 保形细化、行限制和 RCR 功率

[推导、文献和调用](../../website/drafts/nurbs-matrix-free-fsi.md)对应 [36d964f6](https://github.com/saitoasukakawaii/EONSim-new/commit/36d964f6eb86ec8f860bfc0b804b2de3276cd11b)。限制残量时只减少行，保留所有列。固定出口使用同一个通量向量求流量并分配牵引。应先跨面汇总再求阻抗响应，否则会遗漏不同端面之间的导数。早期近零弓顶信号不能代表整段壁面的运动。

## 2026-12-31 | 低阶多重网格与共享界面的归属

[7ec28709](https://github.com/saitoasukakawaii/EONSim-new/commit/7ec2870934ea4117637bd03c1778405c467afa93) 的[实现与文献](../../website/drafts/nurbs-matrix-free-fsi.md)把流固界面速度归到固体动量块，压力近似保留两侧对角逆的贡献。逐场重算 Q1 残量可复用原耦合图，代价是每次预条件额外五次低阶矩阵向量积。仅层数和小算例残量不能说明迭代与网格无关。

## 2026-12-31 | 分解 Greville 传递

[原理和文献](../../website/drafts/nurbs-matrix-free-fsi.md)补充有理对角缩放、逐轴 LU、界面消元和多块对偶权重。[70ecc8a9](https://github.com/saitoasukakawaii/EONSim-new/commit/70ecc8a949dbec893c26b3980e66c02fac4e95ea) 和 [a9de8c55](https://github.com/saitoasukakawaii/EONSim-new/commit/a9de8c559d64ef24196a00f84571ae35ac233a9a) 的[算子及内存对照](../development/CODEX_SESSION_LOG.md)区分显式投影图、低阶图与进程峰值。[269a3b4b](https://github.com/saitoasukakawaii/EONSim-new/commit/269a3b4be5d2d270d16f1e6d934bf53dd8b49da4) 另提供仅存缩放向量的模式。

## 2026-12-31 | 高阶系数到低阶节点的有理传递

[6f02f735](https://github.com/saitoasukakawaii/EONSim-new/commit/6f02f735dce065d3214186f54e409fd2532eb5ad) 在[矩阵自由切线草稿](../../website/drafts/nurbs-matrix-free-fsi.md)补入 Q1 辅助算子、两种传递和刚体平移诊断。[数值记录](../development/CODEX_SESSION_LOG.md)列出四步曲管的迭代与 CSR 存储。

## 2026-12-31 | NURBS 体单元与矩阵自由单体 FSI

[三维 NURBS 流固耦合中的矩阵自由切线](../../website/drafts/nurbs-matrix-free-fsi.md)记录曲率修正、界面消元、方向作用和几何检查。源码 474a9634，[验证记录](../development/CODEX_SESSION_LOG.md)区分局部数值证据与分布式测试。

## 2026-12-28 | Womersley 与界面运动

[运动初场说明](../development/FSI_INITIAL_MOTION.md)记录缩放 Bessel 函数、壁面通量以及约束出口积分的适用范围。基于 539d0ce 工作区，解析测试及四套 128 rank 启动证据见开发会话日志。尚未验证完整周期的收敛增益。

## 2026-12-28 | 周期检查点与 WK3 修正

[算法草稿](../../website/drafts/fsi-wk3-cycle-update.md)说明起点与末端修正的区别、1D 响应矩阵、恢复时的压力同步和抵消风险。代码 a965223，证据见[会话记录](../development/CODEX_SESSION_LOG.md)。尚需评估其他网络下的耦合近似和跨周期误差，未发布。

## 2026-12-28 | 原生 Tet4 + Prism6 薄层

[技术草稿](../../website/drafts/fsi-prism6-layers.md)说明 Prism6 几何二阶导数、行向量化、自然序速度块和三列 ALE 代入。实现基于 `80e77a6` 加工作树，正式对照源码摘要 `96ec5b95`。[使用说明](../development/FSI_VOLUME_ELEMENTS.md)和[计时与精度证据](data/fsi-prism6/README.md)覆盖合成弓形及两种层厚的同节点圆管。待审核速度块收益的可重复性、弓形算例进入带分支真实几何的适用性和长周期表现。草稿未发布。

## 2026-12-28 | 圆管 FSI 的全矩阵访存和耦合通信

[技术草稿](../../website/drafts/fsi-compact-spmv.md)记录行块索引压缩条件、系数复用、耦合交换和剩余差距的估算。实现基于 `80e77a6` 加工作树 `341c38da`。参见[使用说明](../development/FSI_VOLUME_ELEMENTS.md)和[单机双精度算例、误差及计时](data/fsi-spmv/README.md)。审核重点是启动段零块的代表性、通信合并在多机的收益以及逻辑读量与硬件计数器的区别。草稿未发布。

## 2026-12-28 | 首步矩阵自检与 Hex8 求解成本

[圆管分块计算草稿](../../website/drafts/fsi-hex8-block-costs.md)解释首步矩阵乘法验证、节点块 ILU、标量 ALE 因子与 PETSc 只读数组寿命。[操作说明](../development/FSI_VOLUME_ELEMENTS.md)和[分项证据](data/fsi-hex8-blocks/README.md)对应 `80e77a6` 加工作树，主测与最终构建摘要前缀为 `fd02bfbb`、`06c69044`。单机约 21 万未知量结果仅覆盖启动段。审核需关注对照基线、网格加速度检查线和计时波动。草稿未发布。

## 2026-12-28 | 等自由度下的单体 FSI 成本

[等自由度圆管草稿](../../website/drafts/fsi-hex8-equal-dofs.md)说明邻接宽度、压力常量作用保持、Q1 混合导数和几何半粗化。实现基于 `80e77a6` 及本地改动。参见[求解选项](../development/FSI_VOLUME_ELEMENTS.md)与[原始计时及精度核验](data/fsi-hex8/README.md)。方向作用和压力层次通过验证，Hex8 尚未稳定追平 Tet4。待审问题为压力参数对其他工况的适用性、网格加速度的误差要求和完整周期负载代表性。未发布。

## 2026-12-28 | 共形单体 FSI 的混合体积分与性能

[混合网格圆管基准草稿](../../website/drafts/conforming-fsi-volume-benchmark.md)从映射 Hessian、ALE 几何导数和界面功率推导可核验量。实现基于 `80e77a6` 加本地工作树，[开发说明](../development/FSI_VOLUME_ELEMENTS.md)与[测量数据](data/fsi-volumes/README.md)区分单元、场、整步及归一化成本。审核时需区分积分敏感性与空间误差，评估目标管壁分辨率及长时间窗代表性。单机结果，待审，未发布。

## 2026-12-19 | FSI 一维初场映射

[初始化算法草稿](../../website/drafts/fsi-one-dimensional-initial-fields.md) 记录双路径网络的环流自由度、几何切面与有限元弱通量之间的区别。见 [模块和验证边界](../development/FSI_INITIALIZATION_1D.md)。基线 00a6d87 加本地预处理模块，未发布。

## 2026-12-26 | FSI Schur P0

[固定稀疏图上的 FSI 速度逆修正](../../website/drafts/fsi-schur-adaptive-velocity.md) 记录公式、行和启发式、内核边界与选测。大规模成本仍待核验。

## 2026-12-26 | CUDA-01

[在 CPU 端复核 CUDA 有限元求解](../../website/drafts/cuda-krylov-fsi-hex.md)为待审草稿。基于 `00a6d87` 的本地工作树。记录 AIJ 远列加法的最小复现、FGMRES 监视器候选解、Hex 收缩及 ALE 方向导数，区分了代数推导、实际代码、独立验证与硬件计时。构建和复现入口见 [CUDA 计算说明](../development/CUDA_COMPUTE.md)。单卡实测，多卡和生产窗口未验证，未发布。

## 2026-12-26 | FSI-PackSolo

[速度逆、结构三角求解与 ALE 层次](../../website/drafts/fsi-packsolo-schur-ale.md)记录保图缺陷修正的两跳工作区、节点因子预消元、层次副本和线程划分。显式删零可能没有实际压缩，行和集总也可能被完全截断，需报告命中率。仅保留文章草稿。 两种大网格结论待单次 Slurm 批次 fsi-pack-00a6d87-1226 的最终归档。

## 2026-12-25 | FSI-BIPN

[算法说明草稿](../../website/drafts/fsi-bipn-flexible-arnoldi.md)记录整列优先、独立配权、归约批量化及退化回退。算子像必须用当前切线重算。计时需同时记录实际保留列数和预条件器调用次数。 大网格结论待单次 Slurm 批次 fsi-bipn-00a6d87-1225 汇总。

## 2026-12-26 | 跨算例求解器配置与回归

[如何确认一次 Krylov 优化真的生效](../../website/drafts/portable-solver-reuse.md)为待审草稿。记录物理角色映射、当前算子投影、Woodbury 保护和按同轮成本调参。小算例计时存在波动。候选即使排名第一，也需同时核验真实残差及实际复用证据。

## 2026-12-25 | 装配与 ICC 的并行粒度

[分线程试验](../../benchmarks/kernels/fsi_server/P0.md)中，257 万单元双线程 ICC 经窄层合并和双线程同步，三角求解从 57.195 降到 54.549 秒。保留两核绑定，双线程装配配合单线程 ICC 的 PackSolo 用时 34.477 秒完成三角求解，整体用时 339.856 秒。分配核数与各内核的线程数应分开测量。分配两核的效果受网格、分区与 CPU 影响，需用实际场景复核。向量融合把部分范数计时移至更新及归约，比较应同时检查完整求解时间和真实残差。

## 2026-12-25 | 交错推进稀疏乘法与 Arnoldi 投影

[P0 实现与计时](../../benchmarks/kernels/fsi_server/P0.md)记录了只有在跨秩贡献完成之后才能消费的行块。融合后首轮本地点积归入 SpMV；独立比较 dot 读数会高估收益。正式比较采用相同布局、轮次和求解器总时间。

## 2026-12-24 | 八路内核与双进程性能

[弹性 FSI 指令集对照草稿](../../website/drafts/fsi-simd-isa.md)基于 `7951cd7` 工作区，分别记录 CPU 与编译器选择、单元批次、跨场行包及 Krylov 内积计数。执行宽度翻倍没有使小网格整体耗时稳定下降。评审重点为变长行掩码和计时波动。未发布。

## 2026-12-24 | 不同所有者的接收排列

子图重新压缩后必须再次应用接收置换。父图有序不代表子图有序，两秩只涉及一个远端所有者，难以暴露错误。验证应覆盖三个以上进程、空秩、只发送秩、多个来源和数值刷新。Schur 漂移监测只需要读取自上次采纳后变动的输入，拒绝刷新时必须保留累积变更集合。

## 2026-12-23 | 物理场分块通信、独立刷新和总耗时

在 3,360 单元双秩 RCR 上，M5 融合单列乘法和 H4 四列乘法使 9 步线性耗时中位数从 128.74 ms 降至 87.85 ms，总耗时仍高于整体 AIJ。需要区分精确切线发布、速度节点逆更新、压力近似重建以及各求解器的独立复用。见[四场 MatNest 开发记录](../../website/drafts/fsi-matnest-m5.md)。

## 2026-12-23 | 原生 MatNest 的切线与预条件器更新时机

子块写入次数、压力漂移探测次数和 PC 重建次数应分开记录。精确切线每次更新，预条件器按需重建。双秩 9 步算例中 M4 在 18 次修正中跳过 14 次整体 AIJ 数值写入，仍更新所有精确切线块。大网格加速比未测。见[原生分块开发记录](../../website/drafts/fsi-native-matnest.md)。

## 2026-12-23 | 终步验收与矩阵来源

H4 的投影残差不能代替 EW 的原始右端范数。末步宽松的轨迹只作探索。紧凑扫描可以借用 Nest 下三角块，乘法分裂的对角建立仍需验证整块行访问条件。见[开发记录](../../website/drafts/fsi-newton-matnest.md)。

## 2026-12-22 | 固体求解数值审查修复

[数值修复草稿](../../website/drafts/solid-numerical-invariants.md)归纳弧长校正的参考力、刚体模态与材料能量的独立判据，涉及 `6bc2a0f`、`e3d9a3f`、`894b486` 至 `891bf7c`。证据为解析恒等式、源码和本地小算例，不包含性能结论。

## 2026-12-23 | 从约束后的 AIJ 构造 BSR 与 VBR 算子

[算法草稿](../../website/drafts/bsr-vbr-operators.md) 记录块行并集、变宽矩形块、零值覆盖、远端列分组与转置归约。[实现 0003114f](https://github.com/saitoasukakawaii/EONSim-new/tree/0003114f576ff3c7d2dfeafb7860df97e52ba9af) 保留 AIJ 供预条件使用。[PETSc 3.23.7 Release 选测](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/51233301974) 202 项通过，0 失败，0 跳过。证据包括等价性推导、实现和数值验证，尚无速度或内存优势的测量。复核重点为部分远端列与约束打断同一节点时的块边界。

## 2026-12-26 | 瓣叶中面穿流和游离缘间隙通量

[草稿](../../website/drafts/valve-ale-ib-contact.md) 补充连续力变分 IB 的离散、零均值模式的柔度和两种流量的物理含义。数值实现见 [c4617bc](https://github.com/saitoasukakawaii/EONSim-new/commit/c4617bc4cf52a68409513193d69173a9e8226a17)。按三对接触筛选时，罚系数 3000 的 P1 相对 P0 中面绝对穿流峰值下降 16.18%，间隙绝对通量峰值增加 5.70%。[十组结果](data/valve/moments/summary.csv)和[复算方法](../development/VALVE.md)仅支持理想化模型对照。草稿未发布。

## 2026-12-26 | 瓣膜分布式求解与穿流复核

[技术草稿](../../website/drafts/valve-ale-ib-contact.md) 与[复算命令](../development/VALVE.md) 对应源码 [01c7f11](https://github.com/saitoasukakawaii/EONSim-new/commit/01c7f117743d4fb699b7ea9cc1f0998d16b80a1e)。新增三个可复现实验，分别检查弯曲交叉项的方向误差、VMS 时间参数对细化试验的影响和面平均法向约束的局限。对照[固定积分](data/valve/distributed/fixed_audit.csv)与[交片积分](data/valve/distributed/audit.csv)，记录整板压力修正的拓扑条件、分区接触统计和 [Schur 求解器树](data/valve/distributed/schur.log)。单机 Release 九项通过。未证明闭合区局部密封、空间收敛或多节点性能。草稿未发布。

## 2026-12-26 | 弹性主动脉根部与浸入式瓣叶

[算法草稿](../../website/drafts/valve-ale-ib-contact.md) 汇总 5335fb3 的几何切线、接触面和守恒试验。端口平衡、板面通量与接合是三类独立证据。见[运行说明与轨迹](../development/VALVE.md)。尚未形成大规模性能或临床验证结论。

## 2026-12-26 | 密度滤波与转置通信

[算法草稿](../../website/drafts/solid-topology-optimization.md)从静力平衡推导单元梯度，记录 `5fcbb81` 的独立方向差分和小规模 MPI 验证。尚未验证大规模性能。

## 2026-12-26 | 热弹性位移与温度交叉导数

[算法草稿](../../website/drafts/thermoelastic-feedback.md)由熵关系推导交叉块，说明如何以自由升温、压力保持和一维离散消元检验 `59bba32` 的温度反馈。[本地验证](../development/CODEX_SESSION_LOG.md)包括单元差分和 MPI 对照。未作性能评估。复核重点为体积热容定义和热流符号。

## 2026-12-26 | 封闭反应的离散守恒与量纲差异

[算法草稿](../../website/drafts/heat-mass-balance.md)记录 `51d1b7a` 的反应矩阵行消去、离散解析解和缩放前后残差验证。证据涵盖局部四类单元和一个混合网格的 1、2 进程计算，未做性能外推。

## 2026-12-26 | 定温反力与流动传热收支

[算法草稿](../../website/drafts/flow-heat.md)记录 `79b8827` 上的强制对流弱式、非仿射单元强残量、温度历史和消元前反力。加热启动算例显示很小的全局收支误差仍可伴随局部温度下冲。含方程、源码和 1、2 进程小算例，未作性能结论，待审阅。

## 2026-12-23 | 压力近似的数值漂移和全耦合误差

257 万 128 秩 200 步每 48 次局部刷新使真实载荷方向矩阵 RMS 从 1.605% 降至 0.356%，4 个完整消元探针却从 9.958% 升至 11.634%。小样本随取样时刻变化。速度节点逆、冻结误差与最终场误差应分别报告。见[实验报告](../../website/drafts/fsi-selective-schur.md)和[配置说明](../../benchmarks/kernels/fsi_server/selective_schur.md)。

## 2026-12-22 | 复用期压力误差和整体耗时的关系

257 万相同双内核和 ALE 下，复用上限 48、240、480 的历史方向压力矩阵误差 RMS 分别为 0.357%、1.145%、1.605%。复用 480 最快，复用 240 的均值仅慢 1.147 s。在固定复用期内，低秩界面校正未明显改善真实载荷的整体压力作用误差。对齐主分支后的 27 轮集成复测保持两套网格的迭代数、压力误差量级以及按需重训次数。见[实验记录](../../website/drafts/fsi-pressure-refresh.md)和[复现说明](../../benchmarks/kernels/fsi_server/README.md)。

## 2026-12-22 | 有限元压力校正的验收与分裂误差

[算法草稿](../../website/drafts/fem-pressure-correction.md)记录 `5154235` 的稳定化压力方程、Anderson 加速、一致质量投影和旋转更新。附[单机验证命令与结果](../development/CODEX_SESSION_LOG.md)。证据包括公式、源码与数值对照。未评估规模性能，变黏度旋转项尚待专题复核。草稿未发布。

## 2026-12-22 | 稳态流体的六个刚体模态

[算法草稿](../../website/drafts/steady-fluid-velocity-constraints.md)从速度的对称梯度推导逐域秩检验，给出大坐标下的归一化、分布式选行和全自然、部分约束反例。实现见 `915929f`，`bf12493` 的 `tagged_fluid_verification` 在 1、2 进程通过。同步[通量草稿](../../website/drafts/fluid-flux-compatibility.md)的远原点舍入界。两篇均待人工审核。

## 2026-12-22 | 三维固体球面弧长法

[算法草稿](../../website/drafts/solid-arc-length.md)记录 `9751ec7`、`ed01100`、`87fb821` 的静力增广方程、带指定位移的切线、升降载路径和残量尺度回归。单位切线起步必须给结构方程提供有意义的参考范数。含解析解、实现与小规模验证，未测性能。

## 2026-12-31 | SFVEM 非仿射平衡与压力误差

[三维混合 SFVEM 的非仿射剪切与压力误差](../../website/drafts/vem3d-pressure-shear.md)。`74b7081`，给出随载荷因子变化的解析压力、分片仿射体力积分和连续压力误差分解。含双进程换基准与混合棱柱核验方法。

## 2026-12-31 | SFVEM 局部折叠与等容验证

[三维 SFVEM 中等容的单元也会局部折叠](../../website/drafts/vem3d-boundary-fan.md)。`63a1123`，四棱锥自交反例、判据的适用范围与[等容构形的随动压力谱](../../benchmarks/vem3d/feasible_trace.md)。

## 2026-12-31 | SFVEM 几何体积与通信重叠

[闭合面扇体积、压力通量和混合切线](../../website/drafts/vem3d-boundary-volume.md)。`4c17831`，区分投影 J 与几何体积，含非仿射位移谱及[同步与重叠对照](../../benchmarks/vem3d/normal_action.md#同步与重叠通信)。

## 2026-12-31 | SFVEM 随动算子 MPI 验证

`6b7eb1b` 补充[随动法向的 MPI 强扩展和虚功检验](../../benchmarks/vem3d/normal_action.md#随动法向强扩展)。为何需改变刚度以保留几何切线的切向贡献，见[随动法向草稿](../../website/drafts/vem3d-follower-face.md)。

## 2026-12-31 | SFVEM 随动面法向

[随动内面法向的几何切线与压力谱](../../website/drafts/vem3d-follower-face.md)。`4e9c038`，含[双四面体转动](../../cases/vem3d/sfvem_follower.yaml)、非零法向幅值、退化面拒绝及极小面常压力误判的复现。

## 2026-12-31 | SFVEM 法向面迹和变形谱

[三维 SFVEM 法向面迹、变形压力谱与刚体转动反例](../../website/drafts/vem3d-normal-finite-pressure.md)。`548b7f6`，含单元核、混合装配和[并行基准](../../benchmarks/vem3d/normal_action.md)。

## 2026-12-31 | SFVEM 内面富集

[内面位移自由度与三维 SFVEM 伪压力](../../website/drafts/vem3d-enriched-face-pressure.md)。`a390a8d` 给出面心通量、连通体压力核及双材料跳跃对照。[核验记录](../development/CODEX_SESSION_LOG.md#2026-12-31--sfvem-内面富集)。

## 2026-12-31 | SFVEM 联合求解和压力谱

[完全不可压缩 SFVEM 的分块预条件与压力谱](../../website/drafts/vem3d-saddle-contact-spectrum.md)。`189489d` 对照压力质量和物理零压力块，`3fc4a3f` 用全局谱识别额外压力模态。[测试记录](../development/CODEX_SESSION_LOG.md#2026-12-31--sfvem-联合求解和压力谱)。

## 2026-12-31 | SFVEM 独立压力与接触

[独立压力、刚体近零空间与接触方向作用](../../website/drafts/vem3d-pressure-gamg-contact.md)。`ab90c93` 说明压力基准复核、约束列处理和虚拟面心交叉项。[验证记录](../development/CODEX_SESSION_LOG.md#2026-12-31--sfvem-独立压力与接触)。

## 2026-12-31 | SFVEM 向量 Jacobi

[SFVEM 直接对角和双 MatShell](../../website/drafts/vem3d-vector-jacobi.md)。`2a85883` 解释单元收缩、压力项先平均再平方、分布式质量和约束处理。[验证记录](../development/CODEX_SESSION_LOG.md#2026-12-31--sfvem-向量-jacobi)。

## 2026-12-31 | 混合 SFVEM 纤维材料

[混合纤维材料的压力与物理伸长比](../../website/drafts/vem3d-mixed-fiber-pressure.md)。`d0d53e6` 从体积势推导凝聚曲率，区分 HGO-MA 的体积压力和平均正应力，说明非仿射伸长比与双层反力各能检验什么。[测试记录](../development/CODEX_SESSION_LOG.md#2026-12-31--混合-sfvem-纤维材料)。

## 2026-12-31 | 自适应混合 SFVEM

[三维 SFVEM 怎样选投影阶次并消去单元压力](../../website/drafts/vem3d-mixed-adaptive-action.md)推导凝聚切线与非常数模态的偏应变秩判据，说明星形分解和 Newmark 方向导数。实现 `0ccea84`，[核验记录](../development/CODEX_SESSION_LOG.md#2026-12-31--自适应混合-sfvem)。待审查草稿。

## 2026-12-31 | 三维固体 SFVEM

[三维投影应变与零能模态草稿](../../website/drafts/vem3d-stabilization-free.md)从立方体混合面矩推导沙漏能量、秩要求与非仿射应力均值。实现 `14b8d5b`，追加算例 `9f1b66f`。见[运行记录](../development/CODEX_SESSION_LOG.md#2026-12-31--三维固体-sfvem)。草稿尚未发布。

## 2026-12-31 | 三维 VEM 分区材料

[界面质量与纤维应力草稿](../../website/drafts/vem3d-material-interfaces.md)从串联双层杆推导集总质量、模态离散解和横向支反力。实现 `0460aa9`，[验证记录](../development/CODEX_SESSION_LOG.md#2026-12-31--三维-vem-分区材料)区分单元、分区与约化试验。尚未审核发布。

## 2026-12-22 | 三维 VEM 摩擦接触与并行验证

[双体接触力矩与摩擦草稿](../../website/drafts/vem3d-frictional-contact.md)记录反力矩补偿、弹簧历史、预留远程接触图与单体冲量校核。`b483075` 的[基准记录](../development/VEM3D_SCALING.md)给出实际每轮耗时、接触负载和守恒余量，限单机 1/2/4 进程。

## 2026-12-22 | 三维多面体固体 VEM

[三维虚拟元斜面冲击草稿](../../website/drafts/polyhedral-solid-vem3d.md)从面权重推到稳定能和加速度切线。源码 `3022e3c`，有单元能量差分、两层冲击参考解、四层压缩回溯及本地 MPI 对照。接触罚参数与网格联合收敛、大规模扩展性未验证。

## 2026-12-22 | 大量独立腔体的启动时间检查

[多腔体流体检查的内存开销](../../website/drafts/fluid-sparse-ramp-check.md)对照 `2a75a7f` 和 `3826505` 的组合数与峰值内存，附 128、512、1024 域的单进程实测、复现脚本及[验收命令](../development/CODEX_SESSION_LOG.md#2026-12-22--流体分域报告与终点检查)。草稿待审阅。多进程重复键的通信成本仍需单独测量。

## 2026-12-22 | 分域压力与自由速度行

[两个密闭腔体为什么要分别定压](../../website/drafts/fluid-chamber-pressure.md)从常压力对动量行的作用推导开口判据，记录 `a32456d` 的跨进程节点汇总、逐域通量、均值归一化和反力修正。[验证](../development/CODEX_SESSION_LOG.md#2026-12-22--独立流体多域验证)覆盖 1/2/4 进程双腔流动、开闭混合和法向相消。性能未测，草稿待审阅。

## 2026-12-22 | 固定网格不可压流的边界相容性

[小流量边界与四面体均匀流](../../website/drafts/fluid-flux-compatibility.md)记录 `64e58f4`、`a2c4270` 的通量尺度、仿射求值舍入和常量梯度处理。附单机 Release 回归与检查模式的能力边界，草稿待审阅。

## 2026-12-22 | 随动压力与静力分级加载

[算法草稿](../../website/drafts/solid-follower-pressure.md)基于 `e6b9bc5`、`3b15166` 的解析面力推导和 Release 回归。压力必须随试探位移更新有向面积，面不折叠仍可能伴随体翻转。静力路径只向时间推进器交付满载平衡。含三维静水压解析解与双进程重启误差，未测规模性能。

## 2026-12-22 | 从边界迹计算虚拟元投影

[算法草稿](../../website/drafts/vem-polygon-projection.md)记录梯度与仿射投影、稳定化、热应变和约束恢复。[研究索引](VEMHUB.md)覆盖 16 篇站内摘要，[八组源码笔记](VEMHUB_CODE.md)核对离散与边界条件。源码 `c2781c2`，见[数值验证](data/vem-01/README.md)。草稿未发布，无并行性能结论。

## 2026-12-22 | 体积罚能、各向异性与一致切线

[算法草稿](../../website/drafts/passive-solid-tangents.md)记录 EONSim `3647726` 与 svFSI `7bdb74c` 的材料点比较。等容投影和纯体积导数必须分别计算，HO 平滑开关的二阶导数影响一致切线。证据包括公式、源码、独立能量微分及小规模 MPI 验证，未测性能。复核重点为两种方向不变量和 HO 导数约定。

## 2026-12-22 | 界面响应采样谱与压力误差的方向依赖

八个平滑压力样本的界面作用中，前两奇异值平方占比为 53.78% 和 53.32%。在 257 万网格复用 12 的 20 代上，分区与冻结秩二把预留平滑方向 RMS 从 2.876% 降至 1.423%，独立正弦从 0.221% 升至 0.289%。投影误差下降不能直接预测整体收益。复用 240 仅有首代探针。见[完整记录](../../website/drafts/fsi-adaptive-trace.md)和[复现说明](../../benchmarks/kernels/fsi_server/README.md)。

## 2026-12-21 | 结构全局响应与压力 Schur 方向误差

常量压力训练的秩一校正可精确插值该方向，独立探针误差变化很小。257 万网格阻抗 0.10 下的两个方向误差由 10.43% 和 0.580% 降至 2.586% 和 0.220%。固定倍率的选择还要结合整体耗时。结构独立代理上的 Adaptive BDDC 应用成本约为同一代理上 ASM+ICC 的 19 和 28 倍。文章为待审阅草稿，未发布。见[完整记录](../../website/drafts/fsi-ale-interface.md)和[复现说明](../../benchmarks/kernels/fsi_server/README.md)。

## 2026-12-21 | 外层通信和预条件器的联动成本

[外层 Krylov 分项实测](../../website/drafts/fsi-outer-arnoldi.md)表明原生内积及范数包含内部通信，应与自定义内积、范数及显式归约之和比较。257 万单元四步 Arnoldi 降低了外层非 PC 用时，但多调用 296 次预条件器。生产复测中两个规模均以单步分块和打包 SpMV 的均值最短，相近候选区间重叠。文章为待审阅草稿，未发布。

## 2026-12-21 | FSI 的归约、调用次数和单次成本

[单体 FSI 的合并归约、四列稀疏乘法和多重网格实测](../../website/drafts/fsi-communication-kernels.md)记录了压力粗化对迭代次数与单次成本的双重影响。流水线在本机减少归约却增加 PCApply，局部 ICC 的并行层过窄。小网格前两名用时区间重叠，保留显式调参配置。结论限于固定分区、两段百步时程。草稿留待人工审阅，未发布。

## 2026-12-21 | 结构与 ALE 回收空间的收益边界

[单体 FSI 的子块 GCRO-DR、谐 Ritz 校正和 H4 历史预测](../../website/drafts/fsi-inner-recycling.md)对比持续回收、预条件器输出采样、GCRO-DR 训练冻结及整体预测。审阅时重点检查子块迭代与底层 PC 调用的区别、融合要求的固定线性假设、双轮均值和单轮筛选的区分，以及相对离散解一致性。保留为网站草稿。

## 2026-12-21 | 单体 FSI 预条件器分块与局部回收

[三角求解、子块传递和历史投影](../../website/drafts/fsi-block-krylov-costs.md)整理固定稀疏图下的块间传递、批量 QR、局部因子复用、Fischer 投影消融、两套 BoomerAMG 策略及六组百步证据。审阅时关注进程平均与最大时间的区别、一步子解投影的适用范围和单次排序的不确定性。草稿未发布。

## 2026-12-21 | 服务器双域 FSI 的四轮优化与联合计时

[双域 FSI 百步试验](../../website/drafts/fsi-server-krylov-100-steps.md)给出四列 ALE/VMS 切线和同一 Newton 序号的历史投影方法，区分 PC 数值更新、物理上下文变化及时间步回退。主要证据为同机、同分区的 100 步对照，以及 34 万单元按不可变网格编号重排的跨分区复核。该研究评估离散解的一致性与执行效率，尚未覆盖整周期或多节点。草稿待人工审阅，未发布。

## 2026-12-20 | 流体装配内存与 FSI 三角求解、多进程长时程对照

[32 步长时程试验草稿](../../website/drafts/flow-memory-fsi-parallel-long.md)记录 SeqAIJ 行内寻址、基于当前 Jacobian 的预测、结构子域一层重叠及 1、2、4 进程的计时和精度核验。强调装配缓存与进程 RSS、PETSc 事件与完整线性耗时、相同布局下的版本差异与进程扩展三组区别。仅有单机合成算例证据，草稿待人工审核，未发布。

## 2026-12-20 | 流体与 FSI 大网格迭代预条件器和装配

[大网格试验草稿](../../website/drafts/flow-fsi-krylov-assembly-scale.md)给出当前矩阵重投影、向量子块局部 ILU、压力 SELFP 与 GAMG、连续段散射及串行对照方法。记录 BoomerAMG 试跑的效率问题、原始压力差、单元写入和峰值 RSS。初稿未发布，待复核长期稳定性与多进程可扩展性。

## 2026-12-20 | 流体矩阵写入、LU 复用与 ALE 解析切线

[大网格对照草稿](../../website/drafts/lu-reuse-fluid-blocks-ale-tangent.md)基于 `83c00e1` 与 `5dad8e9`。包含位移导数关系、代码路径、误差验证、MUMPS 符号和数值分解次数，以及普通简表与分阶段耗时。草稿未发布。评审重点为强变形下的复用界限、不同内存预算和多节点适用性。

## 2026-12-20 | SOLVER-PHASES 流体和 FSI 分阶段日志

[计时对照草稿](../../website/drafts/solver-phase-profiling.md)记录了 `b640c35` 到 `cbb738e` 的实现、数值回归和单机性能实测。重点是单元内核与装配回调的范围、PC 与 KSP 包含关系、按步和按进程最大值的差异，以及启用日志后的额外开销。草稿未发布。评审应核查长任务的采样密度和多节点环境下的成本。

## 2026-12-20 | SOLVER-CONSOLE 日志与线程默认值复查

[复现方法与数据](../../website/drafts/solver-console.md)关联 `0fded33`、`ca441bc` 和 `afb5f21`，区分日志密集型刚体测量、短有限元算例及缺省线程实验。重点记录进程退出与成功标记的时序、OpenMP 默认值和显式线程设置的区别。需进一步验证不同数学库和多节点启动器。草稿未发布。

## 2026-12-19 | SOLVER-CONSOLE 求解日志

[终端简表与批处理日志草稿](../../website/drafts/solver-console.md) 记录了 `0fded33` 的实现、MPI 伪终端复现和本地数值对照。证据限于实现与验证。待审阅的问题是实际长算例中显示哪些量最便于定位异常。未做性能评估，草稿未发布。

## 2026-12-19 | Isolated svFSI grad-div coefficient

The [draft](../../website/drafts/isolated-grad-div.md) explains the specific local ordering and derivative terms restored from `8277b85`, plus the distinction from the full VMS law. Further review should cover sensitivity to vertex ordering and broader flow regimes.

## 2026-12-19 | Pressure row provenance

The [pressure ownership draft](../../website/drafts/pressure-owner-projection.md) records a reproducible mapping check from `acfd802` through `356b9a5`. Synthetic MPI coverage does not establish a performance benefit.

## 2026-12-19 | Frozen pressure ownership replay

The [pressure ownership draft](../../website/drafts/pressure-owner-projection.md) now records a synthetic check for the diagnostic in `a35ae1f`. The exchange counts and independent tridiagonal oracle distinguish overlap input from restricted output. Reproduction commands and limits are in the [session log](../development/CODEX_SESSION_LOG.md). There is no speedup claim.
## 2026-12-19 | Current-geometry velocity derivatives and factor reuse

The [draft](../../website/drafts/flow-fsi-kernels.md) at `cfa8fcc` explains which mapped values can be shared, how the moving-grid columns differ from fixed-geometry velocity derivatives, and how CPU AIJ monitoring differs from adaptive reuse. [Release evidence](../development/FLOW_FSI_PERFORMANCE.md) covers 33 checks and seven small single-core cases compared with `cf243c0`. [Paired data](data/flow-fsi-kernels/optimized-runs.csv) and [per-field deltas](data/flow-fsi-kernels/optimized-comparisons.json) support the timing and consistency claims. Review low-hit-rate cache memory, pressure-face action preparation and PC behaviour on larger distributed problems before publication. Draft only.

## 2026-12-19 | Static finite-element kernels and measured solve cost

Source `0d7f51e` against `34c2907`. [Draft](../../website/drafts/fe-specialization.md) links local operator identities to the implemented specialization boundaries. [Verification and timings](../development/FE_SPECIALIZATION.md) cover 31 distinct Release checks, first-round and final measurements and a byte comparison of output fields. [Paired measurements](data/fe-specialization/paired.json) include all eight cases. Scaling and stable flow speedups remain unverified.

## 2026-12-18 | Native volume integration and mixed mechanics

Source `86b0939`. [Draft](../../website/drafts/volume-fe-dispatch.md) explains topology batches, affine moments, the scaled Pyramid5 Jacobian, cyclic Prism6 numbering and the derivative of stabilization at zero. [Commands and limits](../development/VOLUME_FE.md) and [evidence](data/volume-fe/verification.json) include the 46 selected PETSc 3.23.7 Release tests and paired single-core measurements. Mixed-mesh verification covers standalone models and prescribed motion. Monolithic FSI remains Tet4. Draft only.

Review before publication should examine pressure convergence on anisotropic mixed meshes, quadrature sensitivity near the collapsed vertex and time spent in the linear solver at larger problem sizes. The draft separates mathematical derivations, source implementation, small-mesh verification and measured single-core timings. No multi-node scaling or mixed FSI result is available.

## 2026-12-18 | Mapped Hex8 flow and mechanics

[Draft](../../website/drafts/hex8-mechanics.md) at 4c6ad91 derives the inverse-map correction to the viscous strong residual and the reaction correction after pressure normalization. [Numerical evidence](data/hex8-mechanics/verification.json) covers tangents, warped boundaries, pipe refinement, elastic extension and same-partition restart. Review sensitivity to anisotropy before extending conclusions to thin layers. No scaling claim.

## 2026-12-16 | Compact structural correction and reference reuse

[Redundant columns in balanced Schwarz](../../website/drafts/closed-schwarz-levels.md) documents the exact identity, numerical safeguards, PETSc event interpretation and the boundary between historical timing and physical evidence. Code 7033ee1. Draft only.

## 2026-12-16 | Endpoint RCR, residual VMS and verified Krylov corrections

[Endpoint pressure, residual VMS and Schwarz costs](../../website/drafts/endpoint-rcr-vms-and-schwarz.md) covers the discrete impedance, pressure derivatives, bounded structure projection, verified Krylov variants and timing limits for de0e452. Draft only.

## 2026-12-16 | Structural scaling and RCR face selection

[Structure and boundary checks](../../website/drafts/structural-scaling-and-outlet-backflow.md) records strong scaling, Robin projection, separate RCR backflow, and the evidence boundary for case-specific endpoint and VMS experiments. See [wall support](../development/FSI_WALL_SUPPORT.md) and [port backflow](../development/FSI_RCR_BACKFLOW.md).

## 2026-12-16 | Propagating reuse through nested PETSc PCs

[Checking spectral solves against reuse requests](../../website/drafts/nested-fieldsplit-reuse.md) — benchmark draft for 2450c4a. Compares two matched pairs on one 32-rank partition, including actual EPSSolve counts. Repartitioning and longer histories remain unverified.

## 2026-12-16 | Pressure trace Schur and structural domain decomposition

[Pressure trace reduction and balanced structure](../../website/drafts/nodal-trace-pressure-hpddm.md) — draft for 8dab2ac. Derives the reduced load and a pressure error decomposition. Describes cached backsolve, the private FieldSplit vector, and separate structural and HPDDM coarse budgets. Dense algebra and linkage only.

## 2026-12-16 | Bounded balanced solid PC

[Structure error modes and double-sided projection](../../website/drafts/bounded-balanced-solid-pc.md) — draft for 7acdc70. Provides a right-preconditioned residual identity, software contracts and dense reference checks. Distributed action and time to convergence remain open.

## 2026-12-16 | Tet4 assembly and bounded correction

[Tet4 tangent contraction and balanced projection](../../website/drafts/tet4-tangents-and-balanced-projection.md) — draft for 4f5d3a7. Local tensor checks and dense algebra support the identities. The packed correction has no distributed implementation or measured speedup.

## 2026-12-15 | Tube launcher and script inventory

The launcher must check both a complete success line and the return code. A successful launcher can still leave ranks in separate process groups. See tests/test_rigid_tube.py at a9c160a.

## 2026-12-15 | Compensated restart clock

[Compensated time across restarts](../../website/drafts/compensated-restart-clock.md) — draft, 197fc91. Local standalone clock check passed. No speed claim.

## FSI | 2026-12-15 | Coarse conditioning

Updated [draft](../../website/drafts/adjoint-pressure-moments.md) with the near-dependence counterexample and risk screen.
Release PETSc 3.23.7 f3a3057, 1337 `mpirun -np N ./verify_pc_plan` (N=1,2,4), 1338 residual and field gates passed.

## FSI | 2026-12-15 | Adjoint pressure projection

Draft [Adjoint pressure moments](../../website/drafts/adjoint-pressure-moments.md) covers nonsymmetry, refresh cost and cancellation.
Release PETSc 3.23.7, c8af325, job 1329 `mpirun -np N ./verify_pc_plan` (N=1,2,4), job 1330 four ranks 308/238/243, independent residuals and fields passed.

## 2026-12-15 | Velocity block metadata

788fc92 applies block metadata only after rank agreement and semantic checks. Compare matrix entries and direct fields separately. The four-rank fixture includes two empty owners.

## FSI | 2026-12-14 | Volume-model pressure audit

[Pressure tests on moving Tet4](../../website/drafts/pressure-stage-audit.md)
connects endpoint fields to independent weak vectors and identifies the
accepted-speed and stage-convection terms.

## FSI | 2026-12-14 | Pressure owner projection

[Pressure owner projection](../../website/drafts/pressure-owner-projection.md)
records the USER Schur approximation, enrichment order and communication
tradeoff. Frozen permutations isolate local order only. Dynamic MPI
comparisons still change ownership and partitions.

## FSI · 2026-12-14 · Rigid RAS workspace

[Repeated setup in rigid RAS](../../website/drafts/rigid-ras-scratch.md)
explains the scope of the collective opt-in, storage accounting and the
difference between a stable outer iteration count and identical arithmetic.
Check rejected modes and a new layout before extending the lifetime.

## 2026-12-15 | Transient fluid diagnostics

[Transient diagnostics](FLUID_SNAPSHOT_PORT.md) — numerical controls and independent field checks from 5d86e3f. Synthetic pressure recurrence does not certify a reference execution.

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

Metric alignment requires a left physical-coordinate transform, not just a right isotropic target. Bernstein derivative interval bounds with subdivision can certify curved Hex Jacobian positivity between quadrature samples. See [MOPT record](../development/MOPT_01_15.md); numerical qualification pending.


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

固定首个 J 与 b，单改回代或 restart 仍不达标。结构 LU 使小算例恢复收敛，生产收益待核。 [PC-01～18](../development/FSI_PC_8W.md)

## PC-II D · ALE 阶段几何

84ecad4f 在 1120 对 204705 个四面体与 38214 条压力行复核 B80 瞬时关系。末态体积导数与面通量差峰值 3.60e−20。跨时间步质量预算仍待独立审查。

## FSI Block PC 初始记录 · 2026-12-13

共享上三角速度求解在 PETSc 3.23.7 可复用 FS_0 事件。先核对同秩调用栈，再汇总独占时间。 [PC-01～18](../development/FSI_PC_8W.md)

## STABILIZE-01～08 · 2026-12-13

阶段位移、Tet4 度量和梯度累加的逐层舍入复核解释了 B80 第二次校正的主要误差。传统 Neo-Hookean 增加微剪切解析判据。[验收记录](../development/STABILIZE_01_08.md)

## FSI-QUAL-04～11 · 2026-12-13

[现有 ALE 技术草稿](../../website/drafts/ale-interval-stage-audit.md)补充时间积分差的闭式表达、四臂离线复算范围及适用限制。[阶段记录](../development/FSI_QUAL_04_11_SUMMARY.md)

## FSI DEV-04～12 · 2026-12-12

[算法草稿](../../website/drafts/fsi-action-row-ownership.md) 从试探方向依赖和测试行归属推导两个不同的通信集合。c6e1ac0、984 的 1/2/4 进程[结构核验](../development/FSI_DEV_10_11.md)仅覆盖当前非匹配算例。待审核其他约束拓扑，未发布。

## ASYNC-19～22 与 FSI-QUAL-04 · 2026-12-12

[技术草稿](../../website/drafts/ale-interval-stage-audit.md) 用两个反例分离 ALE 阶段流量和区间体积缺陷。 [技术记录](../development/ASYNC_19_22_FSI_QUAL_04.md)

## ASYNC-13～18 · 2026-12-12

控制器区分文件事件、原线程启动和完整开发循环，异常回复先对账再处理。[技术草稿](../../website/drafts/slurm-original-session-evidence.md) · [实测记录](../development/ASYNC_13_18.md)

## FSI-AUTO-10 · 2026-12-12

941 的 133 次迭代分属三次线性求解。按次核对可判断重启边界是否被触发。[文章草稿](../../website/drafts/fgmres-restart-per-correction.md) · [独立收据](data/fsi-auto-01-12/review-941.json)

## FSI-AUTO-01～12 · 2026-12-12

b05ff71a 用同一清单派生分片身份与暂存摘要，限制单步参数探针的复用范围。历史分区计数无法追溯每片内容。[技术草稿](../../website/drafts/partition-identity-and-fsi-reuse.md) · [原件与验收](../development/FSI_AUTO_01_12.md)

## ASYNC-01～12 · 2026-12-11

a774e30 将作业终态、数值通过和审查签发分别记录。提交回复丢失后按作业名对账，续算使用前段已发布且经核验的状态。[开发草稿](../../website/drafts/slurm-evidence-before-review.md) · [证据与局限](../development/ASYNC_01_12.md)

## REFINE-01～15 · 2026-12-11

瞬态标量保留消元前的边界列，改变边值时更新右端。精确 Jv 的冻结状态和预条件矩阵有各自的有效期。参见[未发布草稿](../../website/drafts/refine-transient-operator-reuse.md)和[定向检查](../development/REFINE_01_15.md)。

## FSI OPT-09～13 · 2026-12-08

批量投影时对当前 Jacobian 重新评价旧方向；用独立局部能量检验富集方向，再以耦合轨迹检验外层迭代行为。[未发布草稿](../../website/drafts/fsi-physical-residual-and-recycled-directions.md) · [研究记录](../development/FSI_OPT_09_13.md)

## FSI OPT-01～08 · 2026-12-08

层级的参考坐标与右缩放、冻结的移动面导数、固定分区的拓扑有不同的有效期。通过 PETSc 建基计数、RCR 轨迹与跨版本输出逐值对照验证这些边界。[未发布草稿](../../website/drafts/fsi-cache-scope-and-numerical-replay.md) · [实验记录](../development/FSI_OPT_01_08.md)


## FSI-VAL-01 · 官方 ALE pipe_3D 固定步长验证

从静止启动的一步即可检验 generalized-alpha 的壁运动学。固定参考的 22,377 个壁节点给出 $d_1=(49/96)h v_1$，内部 ALE 节点对应 $8/15$。按这两个时间映射构造混合单元的速度导数后，首步壁位移的相对 L2 误差从 153.65% 降至 0.154%。历史近零应变结构拒步和本轮时间映射偏差分别由原方程、端点场和独立积分追溯。[双源码审计](../development/FSI_VALIDATION_01_CODE_AUDIT.md) · [独立结果](../development/FSI_VALIDATION_01_RESULTS.md) · [未发布草稿](../../website/drafts/pipe3d-startup-wall-kinematics.md)

## FEM-GEN-14 至 22 · 离散表示、界面和求解成本 · 2026-12-08

本轮未发布草稿分别记录[速度边模式与物理采样](../../website/drafts/taylor-hood-hierarchical-sampling.md)、[Hex/Prism 映射与独立诊断](../../website/drafts/hex-prism-mapped-geometry-and-independent-diagnostics.md)、[参考界面与单体 FSI](../../website/drafts/fixed-reference-traces-and-monolithic-fsi.md)及[Q2/Q3 部分组装](../../website/drafts/hex-q2-q3-partial-assembly.md)。实现、测试、测量库和支持范围见[阶段索引](../development/FEM_GEN_14_22.md)。

## FEM-GEN-13 · 时变反应、共同 stage 与独立衰减 · 2026-12-07

新增[算法草稿](../../website/drafts/time-dependent-reaction-stage-and-decay.md)，固定生产 `a19a2a576829cf93c729ac572ad7587c52280922` 与补充测试 `8be34057b8945bf4cdd4f828b8d2a09d2d7c992a`。说明反应矩阵和静态容量历史的分离、闭单元有限性、实际 t=0 零空间、未来表身份以及独立标量递推。3 场景/6 命令/27 步的均匀衰减补测首次通过；连续解与有限步递推分开比较，两套参考共享插值/事件辅助函数，独立性没有夸大。首轮 CI 111 Release/74 Python，补充 CI 新数值 gate 12场景/24命令与9 Python通过，110 CTest保留原 run 来源。[证据与统计边界](data/fem-gen-13/README.md)区分实际执行、复用和未验证内容；没有性能数据，草稿仍未发布。

## FEM-GEN-12 · 时序载荷、拐点与时间历史 · 2026-12-07

新增[时序载荷算法草稿](../../website/drafts/tabulated-loads-and-time-events.md)，固定生产 [e369ad53](https://github.com/saitoasukakawaii/EONSim-new/commit/e369ad53b25b17967d00f0a3b9ca6999e37da7ea)、源码/测试 [15dea3e9](https://github.com/saitoasukakawaii/EONSim-new/commit/15dea3e93bb9ab286ad62056c371a2c5521a52a3)。解释连续分段线性时间因子、事件后的 BE 重启、自然 stage 与 Dirichlet endpoint、有限极值稳定插值、不可变共享表及未来节点的检查点身份。理论推导、源码实现、本地独立验证分别标记；没有性能测量。

Release 构建、2 项不同 CTest、45 项不同 Python、新数值 10 场景/20 命令、新恢复 106 记录/122 命令已完成。6 次同版恢复与 GEN11 两代表族的 4 次双向恢复全零差。真实 mixed 示例终储量 `2.1941111111111136`，独立离散值 `2.1941111111111105`，连续值 `2.165`；时间离散差没有包装成精确连续解。首次新 oracle 的过严等号和选测期望集合修正保留在[证据](data/fem-gen-12/validation.json)。[源码 CI](data/fem-gen-12/ci-source/audit-summary.json) 已实际通过 109/109 Release 与 73/73 Python，0 数值失败/跳过/超时/历史复用，六路集合和同源 tree 已核对；两个新 gate 远端完整通过。[PR #107](https://github.com/saitoasukakawaii/EONSim-new/pull/107) 跟踪最终文档检查和交付，本文为合并前记录；草稿未公开发布。原 GEN11 草稿、源 CI 和失败/补测记录在本轮补档，沿用原证据来源。

## FEM-GEN-11 · 区域体源、连续场与界面通量 · 2026-12-07

补档说明（FEM-GEN-12）：[PR #106](https://github.com/saitoasukakawaii/EONSim-new/pull/106) 已于北京时间 2026-12-07 20:12:38 合入 `008b580de52b711be246fd3cde7d1e78743e5f8e`，合并 tree `77562c0d44d6ae5109869e72a135c3c464631e9c` 与源码/测试 head 相同。 以下保留 GEN11 原开发记录及当时的待办描述；原文档/证据未随 #106 进入 main，现由 PR #107 补档，历史通过与失败结果没有重跑或改写。

新增[区域源算法草稿](../../website/drafts/regional-sources-and-interface-conservation.md)，以分层发热为例解释分段已知载荷无需变成节点场、体源跳变与界面面源的区别，以及每区函数在共同时间 stage 的评价。文中直接推导两层解析场、同向 conormal 连续条件和绝热离散储量关系，区分 P2 精确空间重现与 P1/Q1 的空间误差。

生产固定于 [19b679f4](https://github.com/saitoasukakawaii/EONSim-new/commit/19b679f44976520397b4040b26775b02dfabd93f)，基线为 GEN10 合并 `9430d775ef4d498e978cc92cd995fdf26064b7fe`。独立静态审查、Release 编译、runtime_mpi 一项 CTest 与 42 项唯一 Python 检查已完成。[数值记录](data/fem-gen-11/numeric.json)首次 10 场景/20 命令通过，280 个瞬态场/率值最大差 `4.3866688059779335e-11`，12 个离散储量平衡最大差 `2.32092123297889e-13`；P2 分层节点差 `1.6653345369377348e-16`。[真实 mixed 示例](data/fem-gen-11/example.json)首次 1 场景/2 命令通过，独立 FE 差 `4.440892098500626e-16`，连续积分与离散积分之差明确保留为空间误差。恢复有效 101 目标/127 命令取 run2 前 81 条与 remaining 20 条，不称一次完整本地通过；三次夹具/断言失败保留，生产未变。实际 GEN10 两族另 22 命令、4 次双向恢复及所有合格字段/历史/checkpoint 比较全零差。最终源码/测试 [4dabe326](https://github.com/saitoasukakawaii/EONSim-new/commit/4dabe326d902c11a42710c30e3f51e9f3773c862) 与 [PR #106](https://github.com/saitoasukakawaii/EONSim-new/pull/106) 已建立；[验证档案](data/fem-gen-11/validation.json)和[选测审计](data/fem-gen-11/selection-audit.json)分列失败、补测和源码 CI 实测。[源码 CI 公开核验摘要](data/fem-gen-11/ci-source/review.json)依据原 Actions 附件确认 106/106 项 Release CTest 和 70 项 Python 通过，0 失败/禁用/跳过/历史复用；最终数值与恢复脚本分别完整通过 10 场景/20 命令、101 场景/127 命令。本地原失败仍独立保留，最终文档 head 的真实网站构建、草稿隔离与最后合并待完成。未提供性能结论，草稿未发布。

## FEM-GEN-10 · 三次输入、载荷积分与场空间 · 2026-12-07

交付续记：已核实 [PR #105](https://github.com/saitoasukakawaii/EONSim-new/pull/105) 合入 `9430d775ef4d498e978cc92cd995fdf26064b7fe`。下文保留原生产/测试提交及各阶段证据，本轮没有重跑这些历史检查。

新增[三次输入算法草稿](../../website/drafts/cubic-input-data-and-quadrature.md)，从仿射 r/Robin 乘二次场解释显式三次载荷需求，推导边迹、Tri3 Duffy Jacobian 和 Q1 物理复合的积分次数；明确增加输入次数不改变有限元场空间。生产固定于 [6ba2d85c](https://github.com/saitoasukakawaii/EONSim-new/commit/6ba2d85c4ae385d8abeab9338df99f6dffe27240)，最终源码/测试为 `df3edcaaabc1b855ac7c7608d4c3ec0be725b811`。

[验证档案](data/fem-gen-10/validation.json)记录锁定 Release、2 CTest、41 唯一 Python 检查和7场景独立数值；P2二次patch节点差 `4.440892098500626e-15`。同版/旧域14次恢复、GEN09两族4次双向恢复全零差，mixed示例对独立FE差 `7.210676500335467e-12`。恢复夹具的共享字典/列表问题、原始120 records与有效104目标的不同口径均保留；最终源码 [源码 run 47782258534](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47782258534) 实际通过104项Release、69项Python（无数值失败/跳过/超时/复用），恢复gate一次完整通过104场景/146命令。最终文档检查和合并跟踪 [PR #105](https://github.com/saitoasukakawaii/EONSim-new/pull/105)。理论、源码、本地实际覆盖与远端检查分列；草稿未发布，没有新场空间、收敛阶或性能结论。

## FEM-GEN-09 · 仿射 Robin、闭边正性与边界交换 · 2026-12-07

新增[仿射 Robin 算法草稿](../../website/drafts/affine-robin-traces-and-boundary-heat-balance.md)，从弱式解释边矩阵与完整自然载荷，区分 Robin stage 贡献和容量历史；用直边端点凸组合证明实际支撑上的严格正性，并说明 P2 场基符号无关。草稿区分实际边支撑与全域延拓、完整配置身份与边上等价采样，以及弱式边界交换与梯度重构通量诊断。生产源码固定于 [f25ed2da](https://github.com/saitoasukakawaii/EONSim-new/commit/f25ed2da38282a302aac3b7beb47345913dcfac9)，测试/示例固定于 [208f302b](https://github.com/saitoasukakawaii/EONSim-new/commit/208f302b33c5c9ed89401b045e737b44aa6fe71d)，[证据](data/fem-gen-09/validation.json)保存实际命令、原日志及文件指纹。

本地 3 项 CTest、40 项 Python 与 standalone 算子/语法检查通过；新数值目标 12 场景以首轮 10 项及修复后的 2 项补测覆盖，724 场/率比较最大差 `3.2473357336471054e-11`，全自然输出弱式交换平衡最大差 `1.2878587085651816e-14`。恢复首次 139 结果/193 命令：4 次新域、14 次七旧域恢复零差和 121 项预期拒绝；GEN08 两代表族另有 4 次双向恢复，602 场/率、230 历史与 132 个 checkpoint dataset 数值零差。singleton 小网格夹具失败和示例高 ID 读取器误用明确保留；只修正受影响检查，没有为文档重复运行数值。

远端[源码 run 47773363736](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47773363736)已实际通过 **102/102 项 Release 与 68 项 Python**，数值失败/跳过/旧复用均为零。选测、Release 和证据收据三个 job 均成功，102 个名称的计划与收据集合相同，所有来源指向本 run 的 Release。最终修正后的数值脚本由该次 CI 完整执行；本地分次覆盖和失败记录继续保留。 远端修正后脚本的完整执行与本地夹具补测分别记录；源码网站未实际构建，最终文档检查与合并由 PR 元数据确认。

理论、实现、本地覆盖与远端资格分列；最终交付跟踪 [PR #104](https://github.com/saitoasukakawaii/EONSim-new/pull/104)。草稿保持未发布，没有时变/非线性/曲边、新收敛阶、性能或多节点结论。

## FEM-GEN-08 · 仿射扩散、SPD 闭支撑与 conormal 通量 · 2026-12-07

新增[仿射扩散算法草稿](../../website/drafts/affine-diffusion-spd-support-and-conormal-flux.md)，由强弱式分别解释积分点 K 与 MMS 的 `div(K)·grad(u)`，通过 SPD 锥凸性和非负几何基说明角点检查的充分性。直边 P2 使用 Tri3 几何；Q1 的仿射物理张量与畸变几何不能混为参考坐标仿射函数。草稿记录自然 conormal、分层界面连续迹与通量、P1 中心平均精确这一特例、配置身份和六类旧域兼容。源码固定于 [f5514687](https://github.com/saitoasukakawaii/EONSim-new/commit/f5514687500557061227dc81b49249959e449f2a)，[证据](data/fem-gen-08/validation.json)关联实际命令、源码/二进制/原始日志指纹。

本地 3 项 CTest、2 个直接新 gate、39 项 Python 与独立算子验证通过；13 数值场景/26 命令的 681 个场/率对最大差 `2.141931076948822e-10`，112 个诊断值最大差 `7.918998790046317e-12`。恢复 gate 95 结果/143 命令，4 次新域、12 次旧域同版恢复零差；另有 4 次 GEN07 双向恢复，602 个场/率、230 个历史及 132 个 checkpoint dataset 值全零差。负或零角点行列式而内部 Gauss 点仍 SPD 的反例和单 rank 共同拒绝说明为什么只检查积分点不充分。mixed 示例独立外向通量 `3.50000000000089`。原失败与成功重放分列，OpenMP 初始化失败根因未证实。

理论、生产实现、本地证据与远端资格分别标注，最终交付跟踪 [PR #103](https://github.com/saitoasukakawaii/EONSim-new/pull/103)。源码 [run 47765497815](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47765497815) 实际通过 100/100 项 Release 与六组共 67 项 Python，失败/跳过/旧数值复用均为零；最终文档的网站与来源复用仍按最终 head 核对。草稿保持在 website/drafts/，没有发布到公开栏目；没有新的收敛阶、性能或多节点结论。

## FEM-GEN-07 · 仿射反应、非负支撑与实际全局定解 · 2026-12-07

新增[仿射反应算法草稿](../../website/drafts/affine-reaction-and-nonnegative-cell-support.md)，按 algorithm-note 模板推导反应矩阵、容量历史分离和连通域能量定解，明确零角点与容量严格正性的不同、几何基与 P2 场基的不同，以及配置身份与实际求解定解的不同。源码固定于 [2a65ee6f](https://github.com/saitoasukakawaii/EONSim-new/commit/2a65ee6f806092f7306623921d86f12f79d5debc)；[证据](data/fem-gen-07/validation.json)关联命令、原始文件 SHA256、数值/恢复/示例及交付来源。

本地 4 项 CTest、2 个直接执行的新 gate、37 项 Python 通过；独立 FE 误差最大 3.1664448840729165e-11，mixed 示例独立汇积分 1.0000000000000033，四次新域、十次旧域同版和四次跨版本恢复全零差。负角点而 Gauss 点仍正的反例、单 rank 几何拒绝和未使用默认配置身份有可复用价值。理论、源码实现、本地验证分别标注；远端资格跟踪 [PR #102](https://github.com/saitoasukakawaii/EONSim-new/pull/102)，没有性能或新收敛阶结论。草稿保留在 website/drafts/，尚未晋升到公开网站栏目。

## FEM-GEN-06 · 仿射容量、单元正性与完整配置身份 · 2026-12-07

新增[仿射容量算法草稿](../../website/drafts/affine-capacity-and-positive-cell-support.md)，按 algorithm-note 模板从物理 XY 仿射函数与非负几何形函数推导角点正性的充分性，区分 P2 场基与直边几何基。记录实际单元支撑、负截距的平移域、未使用 fallback、积分点有限守卫和 prepare/solve 检查边界；解释质量矩阵/历史/MMS/阶段率共享缓存、静态 `integral(c*u)` 储量与零梯度恢复身份。远端实现 [63cd861f73f98e9443d80d33f3537b45e81473f3](https://github.com/saitoasukakawaii/EONSim-new/commit/63cd861f73f98e9443d80d33f3537b45e81473f3)、tree `c174320bbd45188854f826680511b5cbc6837d7d` 与原本地实现 `fdeef04685f63b743fa39c3450e2ad4eae7807da` 相同，基于 `main@d8571036491501dc73b39cea4126320d5c1e6c3d`；[验证记录](data/fem-gen-06/validation.json)关联命令、证据和交付状态。

本地 Release 构建、六项不同 CTest 与 33 项 Python 已通过；新数值 gate 首次 6 场景/12 命令/24 步，416 对场/率数值最大差 `3.185229857649574e-11`，80 个诊断值最大差 `1.1022294188478554e-12`，8 个实际储量点最大误差 `1.7763568394002505e-15`。质心容量/忽略梯度的参考灵敏度能区分错误轨迹，未向生产程序注入故障。恢复 gate 的 33 项结果/43 命令包含四次恢复，172 对场/率、92 对历史及断点前 86 对场/率、46 对历史均零差；十二项签名拒绝、十三项非法配置拒绝及四项单 rank 几何拒绝通过，另有两个正对照。GEN05 零梯度跨版两场景/22 新命令的 602 对快照、308 对历史、20 对 HDF5 dataset 的 132 对数值均零差，四次双向恢复成功。mixed 示例理论 `E=5+t`，独立输出积分终值 `5.139999999999994`，四端点最大储量误差 `6.217248937900877e-15`。本轮工作区恢复后核对源码与原证据指纹一致，复用原本地通过证据，未重跑本地数值项。此前自动审批曾阻止公开上传，用户随后明确批准；[PR #100](https://github.com/saitoasukakawaii/EONSim-new/pull/100) 已由账户 `saitoasukakawaii` 于北京时间 2026-12-07 13:27:49 合并为 [9362bd2c2ab80f9400b73ad1d7a44b7afb69dd88](https://github.com/saitoasukakawaii/EONSim-new/commit/9362bd2c2ab80f9400b73ad1d7a44b7afb69dd88)，合并 tree 与已验证源码相同，父提交为 `d8571036491501dc73b39cea4126320d5c1e6c3d`，源码分支已删除。源码[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47754037574) 已实际通过 **96/96 Release CTest、61/61 Python**，0 数值跳过、0 历史复用；六路 96 项测试集合一致，来源均为 run 47754037574 / 同树 checkout `70f53398abcbd68acfac6c892d1640a69656fad5`，三份 ZIP 的字节数与 API 摘要核对通过。远端新增数值 gate 为 6 场景/12 命令，恢复 gate 为 33 场景/43 命令；精细误差继续引用原本地证据。源码网站任务仅执行改动判定，构建步骤跳过；96 项 CTest、61 项 Python 证明及来源冻结于已合并 PR #100。后续基于 `main@9362bd2c2ab80f9400b73ad1d7a44b7afb69dd88` 的独立纯文档补充 PR，required/new numerical 均为 0，不计跨 PR 复用 96 项；完整网站构建、四项保护检查与文档合并结果在对应补充 PR 的实际记录中归档。每单元 16 个 double 缓存及容量模型两个新增梯度分量是存储结构描述，没有性能或峰值内存测量；草稿保持未发布。

## FEM-GEN-05 · 区域反应、Neumann 常数模态与历史载荷 · 2026-12-07

新增[区域反应算法草稿](../../website/drafts/regional-reaction-and-neumann-anchoring.md)，按 algorithm-note 模板从弱式推导实际正反应对常数模态的约束、质量历史与反应矩阵的区别，以及 `d/dt integral(c*u)+integral(r*u)=integral(f)+integral(g)`。说明配置身份与实际零空间判定分别采用完整 K/c/r 映射和全局实际单元值，覆盖未使用正默认值、全零覆盖及只在一个 rank 上的反应区域。固定实现 [10bccaa49642b9d48317e61ca80bbfdf9be4d396](https://github.com/saitoasukakawaii/EONSim-new/commit/10bccaa49642b9d48317e61ca80bbfdf9be4d396)，[PR #99](https://github.com/saitoasukakawaii/EONSim-new/pull/99)；命令、源码与二进制身份及原始证据摘要见[验证记录](data/fem-gen-05/validation.json)。

本地六项不同 Release CTest、32 项 Python 检查通过；新数值 gate 10 场景/22 命令，484 对场/算法率数值最大差 `5.761169319384862e-11`，10 个输出源汇平衡点最大差 `9.636735853746359e-14`。恢复 gate 26 项/37 命令，五次恢复零差、十个签名与十三个非法输入拒绝；旧配置跨版本三场景、六次双向恢复零差。额外 GEN04 容量签名域两场景/22 新命令的 602 对快照、308 对历史、20 对 HDF5 dataset 的 132 对数值均零差，四次双向恢复成功。分层 mixed 示例独立源汇差 `4.440892098500626e-15`，同时保留实际非零的 FE 梯度通量诊断 `stage_flux_balance=0.0055954508851889795`，区分弱式自然载荷、梯度重建和代数残量。源码[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47745259936) 已实际通过 **94/94 Release CTest、60/60 Python**，0 数值跳过、0 历史复用；源网站构建按改动范围跳过，最终文档检查与合并状态以 PR #99 为准。没有性能或新收敛阶结论，草稿保持未发布。

## FEM-GEN-04 · 区域容量、储能与独立时间轨迹 · 2026-12-07

新增[区域容量开发草稿](../../website/drafts/regional-capacity-and-transient-conservation.md)，固定实现 `b9d61323ab0f6f70799334d03979fd14d0541811`、[PR #98](https://github.com/saitoasukakawaii/EONSim-new/pull/98)。区分 ∫u 与 ∫cu、静态系数与时间历史；说明材料标签并集的共同归约、旧签名兼容和新区域配置身份。独立 Gauss5 稠密 FE endpoint 轨迹及真实输出储能检验防止质量/MMS 同错的假通过；6 场景/12 命令通过，最大场/率差 7.423128778327737e-11，E=7+t 最大差 5.329070518200751e-15。恢复 gate 20 结果/29 命令通过，4 次恢复零差、17 个预期拒绝不污染原文件；旧配置跨版本 6 次双向恢复零差。保留首次成功后补齐 K/c 标签并集覆盖和示例 dt×steps 终时配置修正的过程。[验证证据](data/fem-gen-04/validation.json)记录实际命令及来源。没有性能或新收敛阶结论，草稿不发布。

实现提交 `b9d61323ab0f6f70799334d03979fd14d0541811` 的[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47740298063) 已实际通过 **92/92 Release CTest、59/59 Python**，0 数值跳过、0 历史复用。plan/summary/selected-inventory/JUnit/CTest dashboard/receipt 六路 92 项集合一致，全部来源指向本 run 与 checkout `85d269d0934885284172256bb524dd8f8a5bacb6`，其 tree 与实现相同。三个 artifact ZIP 的字节数与 SHA256 已按 API 元数据核对；远端 JUnit 实际报告新增 capacity 6 场景/12 命令、restart 20 场景/29 命令。精细误差继续引用本地独立证据。文档收尾不改变已验证源码，最终 head 的四项必需检查及合并状态以 PR #98 为准。

## FEM-GEN-03 · 装配事务边界与非零约束 · 2026-12-07

新增[共享装配开发草稿](../../website/drafts/shared-scalar-assembly-and-constraints.md)，固定实现 `2852a887437292fe0f7ff2ed11cbae0c2cab9b9b`、[PR #97](https://github.com/saitoasukakawaii/EONSim-new/pull/97)。说明静态计划、可复用试算贡献与已接受历史的分工，非零对称 lifting 和 alpha endpoint 约束，以及“外边 owner 与端点 owner 不必相同”对共同错误传播的影响。两条实际驱动保持具体通量浮点次序；独立三空间张量 patch 与新旧轨迹比较分别证明数学结果和兼容性。4 项 Release CTest、30 项 Python、新增 MPI2 的 12 场景通过，9 个局部故障未发布结果；三条四步跨版本轨迹和 6 次双向恢复的字段/历史/检查点零差。[验证记录](data/fem-gen-03/validation.json)保留来源和命令。P1/Q1 新增局部暂存，无性能/内存测量；一般约束、材料扩展和高阶新拓扑不在本阶段，草稿未发布。

实现提交的[远端 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47735647385) 实际通过 89/89 Release 与 58/58 Python，0 旧数值复用；六路测试集合、三个 artifact 摘要和源码 tree 均已复核。文档记录保留原运行来源，草稿仍不进入公开栏目。

## FEM-GEN-02 · 静态张量、界面通量与兼容性 · 2026-12-07

新增[开发记录草稿](../../website/drafts/static-anisotropic-scalar-materials.md)：从物理 XY 张量的弱式与 conormal 约定说明区域材料如何贯通 P1/Q1/P2，记录归一化乘积/FMA 的严格 SPD 构造检查，以及 kI 的局部算术与旧 checkpoint 身份兼容。理论、生产实现、独立 Gauss5 场/通量验收分别列证据；27 个新空间正例和外部 quartic 加密验证两类预期阶，局部空区域由单例 cell owner 实证。11 项 Release CTest、35 项 Python、两种张量/区域瞬态重启通过；四组旧/新版本的 1,940 对快照标量与 20 对 checkpoint dataset 零差。首次 METIS 夹具覆盖缺口及其确定性修复保留在 [验证记录](../development/FEM_GEN_02_VALIDATION.json)。未测性能，未扩展连续/时变材料或一般多物理，文章保持草稿。实现 `574ac73` 的[远端资格](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47729778434) 实际通过 91/91 Release、57/57 Python，0 旧结果复用；六路测试集合与 artifact 摘要一致。远端各材料 gate 的执行数量来自 JUnit，精细误差继续引用本地详细 JSON，未混淆两者来源。

## FEM-GEN-01 · 共用标量空间与局部算子 · 2026-12-06

新增[开发记录草稿](../../website/drafts/shared-scalar-finite-element-operators.md)：区分几何顶点、场次数与整数实体身份，让现有 P1/Q1 和 P2 两条生产驱动共用基/trace、积分缓存与局部算子，同时保留各自时间和通信责任。理论以项目标量弱式及 L2 契约为依据，实际接口由源码确认；独立有理数矩阵、手写实体图与完整求解分别形成证据。13 项 Release CTest、35 项 Python 通过；三种空间四步及双向跨版本恢复零差，并独立重读 48 个接受步 VTU、18 份日志和 6 个 HDF5 检查点核验非空比较。实现提交 `063d2c5` 的[远端资格](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47660000661)实际通过 88/88 Release 与 57/57 Python，0 历史复用；源树、选测/收据/JUnit 和原始 artifact 摘要均已核实。未测性能、未扩展一般耦合或三维高阶，文章保留草稿。[验证记录](../development/FEM_GEN_01_VALIDATION.json)

## ARCH-02–ARCH-06 · 生命周期与模块边界 · 2026-12-06

新增[开发记录草稿](../../website/drafts/solver-modules-and-state-lifetimes.md)：用显式 Workspace 所有权、每步借用的装配视图与统一接受/回退边界拆分求解器；以真实消费程序检查 CMake 使用要求，发现并修正 FEM→algebra 的错误运行时依赖。实现证据指向 PR #94；验证包括 23 项 Release CTest、脚本兼容检查、5 个模块消费者、四步字段/历史和双向 checkpoint 零差。实现提交 `49a1b29` 的[远端资格](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47650572680)实际通过 95/95 Release 与 124/124 Python，验证记录与网站检查成功。源码搬迁与单 rank 重启资格不构成新的精度阶、性能或扩展结论。草稿未发布。[架构记录](../architecture/ARCH_02_06_REFACTOR.md) · [验证记录](../development/ARCH_02_06_VALIDATION.json)

## ARCH-02–06 · bounded refactor · 2026-12-04

ARCH-02–06: behavior-preserving extraction across nonlinear, FSI and MG code; a private config OBJECT target and backward-compatible benchmark package. No new numerical or performance result. [Engineering record](../architecture/ARCH_02_06_REFACTOR.md).

## 2026-12-19 · 冻结原式与独立压力算子重建

[整合核验](../development/PIPE3D_FROZEN_SCHUR.md)按 `d19745f` 的证据定义和 `80640a6` 的重构求解器区分普通直接解捕获与带容差的残量验收。审核[原始草稿](../../website/drafts/pipe3d-common-state-residual.md)时，应继续区分同一状态下的残量差与不同求解轨迹之间的场误差。

2026-12-06，参考域逐单元平方积分能同时定位误差贡献和相对误差的分母效应。在选出的 ALE patch 上，要用相同阶段量和实际端点历史依次重放体核与面核，才能区分稳定化定义与入口面积法向的时间层。[审核草稿](../../website/drafts/pipe3d-common-state-residual.md) · [原始数据与受控试验](data/fsi-benchmark-01/residual-replay/README.md)

2026-12-06，官方位移型 FSI 在壁和共享交线的首步端点满足 d₁=(49/96)Δt v₁，内部 ALE 满足 d₁=(8/15)Δt w₁。验证压力块近似时，配置的内层速度响应和独立直接速度响应需分别作为两种参照量。三流回放与独立显式矩阵重建已在同一真实系统核验。[启动推导](../development/PIPE3D_STARTUP.md) · [冻结核验](../development/PIPE3D_FROZEN_SCHUR.md)

2026-12-06，FSI 原生日志的 `time` 写出步首内部时钟加实际步长，下一步起点使用补偿累加结果；终步还会受剩余时间裁剪。独立验收应分别重建这三个量。原管道首步的壁速度和壁位移映射提供了可复算的启动诊断。[实测数据](../development/FSI_BENCHMARK_01_VALIDATION.md)

2026-12-02，官方 ALE pipe_3D 的 nHK/M94 用等容不变量和体积罚能分开控制剪切与体积响应。纯体积路径和等容剪切可独立核验两个系数。统一小应变材料常数后，有限变形响应仍依赖所选能量。 [源码审计](../development/FSI_BENCHMARK_01_CODE_AUDIT.md) · [本构说明草稿](../../website/drafts/svfsi-nhk-m94-consistent-tangent.md)

2026-12-02，B416 与 C409 在固定物理网格、相同四步资格下呈现不同的单节点性能边界。B416 的 32 与 64 rank 启动 wall 时间接近，128 rank 提高了 scatter 等待和 PC 累计时间。C409 在四档中继续受益至 128 rank。跨分区 RHS 需以物理自由行进行重排，保留 RCR 独立行并以每个实际 RHS 计算其残量门槛。[时间与原方程收据](../development/FSI_SCALABLE_10_PERFORMANCE.md)

2026-12-02，比较粗层通信机制的局部收益与比较两条整配置的端到端时间，需要从两种对照各自读取结论。同一 128×1 的直接比较中，整体耦合 MG 与 legacy 的中位总耗时为 817.33 s 与 307.22 s。两臂通过同一独立原式和全场验收。[同分配测量及原件](../development/FSI_SCALABLE_10_PERFORMANCE.md)

2026-12-02，固定 C409 网格的两条等资源证据回答不同问题。整体耦合 MG 在同一 128×1 构建和分区验证 64→1 粗层通信域的中位收益 38.5312%。legacy 的 64×2 未缩域与 128×1 实测缩域子 LU 加 restart 180 取得 30.5401% 累计收益，同时增加进程树峰值 RSS。两组分别用两次预热、AB/BA/AB 及独立直接法资格，配对统计以各自配置为分母。[正式性能和复查入口](../development/FSI_SCALABLE_10_PERFORMANCE.md)

2026-12-02，C409 粗层观察已有 64 核完整非线性窗和 128 核正式配对证据。Telescope 目标行数作用于整体粗层，结构 GAMG 保留独立职责。正式样本的实测值和阶段草稿均使用固定原式门槛。[阶段性能](../development/FSI_SCALABLE_10_PERFORMANCE.md) · [待审草稿](../../website/drafts/c409-coupled-coarse-communicator.md)

2026-12-01，C409 整体粗层通信域的知识草稿记录 1,190 行终层的 Telescope 整除布局、原始 FP64 真残量、GAMG 与耦合终层的不同作用域以及同一冻结方程的 PETSc 实测。单 rank 与两 rank 观察扩展到 C409 四步物理筛选。[知识草稿](../../website/drafts/c409-coupled-coarse-communicator.md) · [性能收据](../development/FSI_SCALABLE_10_PERFORMANCE.md)

2026-12-01，FSI-SCALABLE-09 草稿解释 ragged 结构主块的刚体候选、原始物理残量门槛和 MPI 局部子解失败传播。源码由 689/691 定向验证，真实冻结作业 690 与原物理轨迹 692 分别记录。完整 C409 通过 64-rank 验收。698 的 B416 同分配粗层三对样本验证 12.8866% 中位耗时降幅。700 验证单 rank 粗层 MUMPS 的三组同分配配对中位降幅 22.2550%，保留同一原方程与 SuperLU_DIST 物理验收标准。[知识草稿](../../website/drafts/fsi-structural-near-space-qualification.md) · [B416 证据](../development/FSI_SCALABLE_09_B416_AB_REPORT.md)

2026-11-30，B416 对结构子方程的预声明容差 1e−3 有首外层成功、后续不同右端失败的实测对照。记录真实子残量、端口阶段与最终完整原式，才能区分单次内部校正与外层资格。[同构建双臂证据](../development/FSI_SCALABLE_08.md#687-在-b416-停止迭代候选)

2026-11-30，678 用 2 个父秩复现粗 KSP 画像开关分歧，并保存进入、返回与有界终止的逐秩证据。修复在第一次读取选项时归约其有效性和取值。681 的 2/4 秩各 6 个用例核对了所有秩的混合配置返回码 75、统一开关的两代行为、换代和析构写盘故障。[阶段证据](../development/FSI_SCALABLE_08.md) · [待审技术草稿](../../website/drafts/mpi-coarse-profile-switch.md)

2026-11-30，C20 同一独占 128 核分配中的三臂正式比较，128×1 实测缩域的子 LU 比子 Jacobi 的中位总时长低 0.434%，相对最快合格未缩域 64×2 累计低 10.921%。结构主块补偿另在 668 通过同构建 C20。[全部正式样本和判据](../development/FSI_SCALABLE_07.md) · [待审算法草稿](../../website/drafts/fsi-free-solid-block-return.md)

2026-11-30，两个冻结 FSI 首校正的最细层物理自由结构余量均被粗回传放大。同后平滑后做自由结构主块补偿，将 B、C 该分量从 751.75、968.05 降至 1.60e−10、6.91e−10，并分别通过完整原方程首校正。671 以原聚合小块可逆 SVD 右平衡将 C 的缩放自由行空间最佳余量确定为 54.90%。[分布式诊断与复算](../development/FSI_SCALABLE_07.md) · [待审算法草稿](../../website/drafts/fsi-free-solid-block-return.md)

2026-11-30，FS4 595 历史打印区间与 20 点观测对照可独立复现。[原始收据与范围](../development/FSI_SCALABLE_07.md) · [待审技术草稿](../../website/drafts/fsi-fs4-restart-receipt.md)

2026-11-29，在 B416 相同的 608 行 Galerkin 矩阵上，粗解精度提高约七个数量级，500 次 FGMRES 的原矩阵残量仍约 3.68e−9。[第六阶段证据](../development/FSI_SCALABLE_06.md) · [待审草稿](../../website/drafts/fsi-tube-coarse-solve-residual.md)

2026-11-29，C 管第六、第七周期的基频响应与界面节点位移表明，独立直接法与固定 FGMRES 均在冻结的流量、面积、压力和界面位移尺度上达到 1e-3。界面位移另从有量纲最大差与静态半径变化复算。[双路线七周期测量](../development/FSI_SCALABLE_05.md#c-的连续时间轨迹)

2026-11-28，从已通信的 RHS、rank-local 稀疏贡献与原生 Dirichlet 权重重建 svFSI 第四次 MS，比较 owner 与真实副本向量的原方程残量，并用原 RCS 矩阵验证单副本 CG。[方法与数据](data/fsi-scalable-05/native-ms.md)

同一显式 GAMG 粗层配置在 A20、B20、C20 分别缩短 22.20%、30.02%、4.26% 的作业中位时间。单 owner 的实际局部行数与粗层通信域都可从归档逐步核对。[C20 实验证据](../development/FSI_SCALABLE_05.md#c20-的固定精度粗层通信)

C20 的固定精度和自适应 forcing 配对同时记录 KSP、Newton、线性时间和端到端耗时，可以核查减少内层迭代后的实际工作量。[三对原始样本](data/fsi-scalable-05/C20-forcing/run-receipts.json.gz)

C20 的[单节点纯 MPI 强扩展](../development/FSI_SCALABLE_05.md#c20-的纯-mpi-强扩展)给出重新分区后的参考面积核对、逐 rank 绑定及两种核时口径。

2026-11-28，[单 owner GAMG 粗层的真实管配对](../../website/drafts/arterial-first-correction-and-coarse-communicator.md#真实管的四个粗求解器)补充 B20 的实际行所有权、粗层 GMRES 精度和独立等精度计时。

[同一真实管上两条通信路径的限定比较](../../website/drafts/arterial-first-correction-and-coarse-communicator.md#同一真实管上的两种通信测量)记录 A20 的两组基线、实际调用次数和最快的合格配置。

2026-11-28，[逐校正验证弹性管的线性容差](../../website/drafts/forcing-and-returned-tube-corrections.md)结合 production forcing、原 RHS 分母、物理特征尺度及实测 Newton 成本说明校准过程。[数值验证](../development/FSI_SCALABLE_05.md)

两种算法各自继承 checkpoint，使长窗保留从初态传播的数值差。第 33–100 步的完整场和逐步历史验证了这条续算链。[分段续算的独立性](../../website/drafts/forcing-and-returned-tube-corrections.md#分段续算的独立性)

2026-11-28，[Newton 校正写回 FP64 后的原方程残量](../../website/drafts/returned-fp64-newton-correction.md)记录临时累加、实际解精度与 PREONLY 选项的区别。[逐校正证据](../development/FSI_SCALABLE_04.md)

2026-11-28，[弹性管首个 Newton 校正与粗层通信域的独立核验](../../website/drafts/arterial-first-correction-and-coarse-communicator.md)。草稿记录 B 的结构块残量、C 的首个失败系统和 128 MPI 合成算例的 Telescope 通信域，实测边界见[第三阶段报告](../development/FSI_SCALABLE_03.md)。

2026-11-27：[如何比较脉动弹性管的完整运行时间](../../website/drafts/perfused-tube-time-to-solution.md)。[求解器实测和原始收据](../development/FSI_SCALABLE_02.md)。

2026-11-27 核对：主线已合入 #65（`2463f717`）；以下历史记录保留实际执行日期、源码、失败与验收边界。当前能力与开放目标见 [当前能力矩阵](../development/CURRENT_STATUS.md)。历史 review/Draft 不代表当前 PR 状态，历史证据不计为本次执行。

## 2026-11-27 · FSI-SCALABLE-01

[未发布基准草稿](../../website/drafts/fsi-scalable-solver-benchmarks.md)与[实现报告](../development/FSI_SCALABLE_SOLVER.md)记录从严格压力像闭包转向有界近似的结果。原物理候选保留，全局投影缺陷独立计算。关闭能量优化节约了大部分测得时间，新增截断模态减少外迭代但略增耗时。两个不同决策应采用相同网格、核绑定及物理接受门槛分别计时。

## 2026-11-27 · FSI-SADDLE-01：兼容性、复用失效与实际工作量

[未发布草稿](../../website/drafts/fsi-saddle-point-multigrid.md)、
[机制说明](../development/FSI_SADDLE_POINT_MULTIGRID.md)和
[原件/失败索引](data/fsi-saddle-01-2026-11-27/README.md)对应
[PR #65](https://github.com/saitoasukakawaii/EONSim-new/pull/65)。最终生产/驱动源码
`ccf1bd7b3727a6b3ddd3a85954a3a78c51a652ba`；实现与有界验收完成，最终检查和锁定head合并状态由PR记录确认。

Galerkin定义不等于粗细散度交换；实际压力像空间闭包可以保证交换，但在本轮n8保留全部
729个压力自由度，增加建层和存储成本。兼容transfer的复用应审实际B变化：固定缩放及typed
transfer下B不变可安全保持粗层B，变化且压力未满维必须重建。真实重建guard不能被当作复用
失败，也不能被记作复用已经执行；生命周期reason计数与配置开关分开。

分布式ASM局部LU需要适合鞍点的数值主元，不能用shift或降低零主元阈值处理错误。Braess
实体块逆的alpha影响实际平滑稳定性；由同源单因子诊断确认alpha=2修复n8失效，并由独立
块oracle核对默认值。两个修复都保持原方程和残量/字段接受门槛。逐次投影/提升的deflated
FGMRES与一次warm start不同，但有限QR/SVD谱选择不等于完整harmonic-Ritz GCRO-DR。

有效集合48条物理/18条网格全通过，分源复用明确；原始失败保留。colored在本次n8实测总
求解时间减少34.46%，all反增69.97%；最优网格增长比1.7037>1.3，目标OPEN。单host、最大
本轮5367DoF的证据不支持百万DoF、多节点、普遍inf-sup或稳定加速结论。文章仍在drafts。

[最终源码 CI 45931896224](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45931896224)
实际新执行 **83/83 Release、54/54 Python**，没有复用数值记录。合并预览
`75bb86a0c5e668d497d0e95eb5ed0be4df824550` 与 `ccf1bd7` 的完整 tree 均为
`014a1de3199b7e476aec00aa63078a13adb60610`，dirty=false；
[源码网站检查 45931896258](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45931896258)
通过。远端检查与本地分源轨迹分别计数；最终文档 head 的四项检查及合并以 PR #65 为准。


## 2026-11-27 · FSI-SCALE-01：精确作用、预条件近似与性能证据的边界

北京时间记录，任务起始于 2026-11-26。[未发布草稿](../../website/drafts/fsi-scalable-matrix-free.md)、
[运行与数学说明](../development/FSI_SCALABLE_MATRIX_FREE.md)和
[完整原件/失败索引](data/fsi-scale-01-2026-11-26/README.md)对应
[PR #64](https://github.com/saitoasukakawaii/EONSim-new/pull/64)，最终生产/驱动为
`50b41ae19067bd8853a482ab853805e23c096ec5`。实现与有界验证完成；最终文档 head 的检查和
锁定 head 合并结果由 PR #64 记录确认。文章仍在 drafts，未公开发布。

可复用结论：精确 Jv 与 reduced assembled P 的图/值/刷新必须分开；部分装配缓存绑定
每次真实线性化，SIMD 和方向通信重叠不能复用过期状态。物理左右缩放应配合保持原
Galerkin 测试空间的限制，候选再现本身不保证鞍点稳定性。压力 supremizer 以实际离散
耦合生成局部响应，消耗原 spectral 名额；局部最小奇异值与 FP64 setup 配对保持既不是
全局 inf-sup 下界，也不证明 native FP32 量化后同样精确。K-cycle 的每次粗访问最多两方向
并不限制整个递归周期只有两次粗工作，必须报告实际计数而非只报外层迭代。

故障教训：约束投影的零残余可能被线搜索放大；KSP 正 reason 过早发布会使公开
BuildSolution 读取旧 restart 近似，真实残差 guard 必须在当前迭代状态取得解。不同 RSS
采样口径须分别保存；系数变 float 不能抵消两个 generation 同驻、稠密 patch 或 halo
容器剩余容量的开销。`116836b` RSS 增加约35%的负例及 `30e2941` 生命周期/存储修复
后的单次同源 pair（最大 rank 归一化峰值 −4.0557%）均保留；不据此宣称总内存或带宽减半。
缺 telemetry、Python 负例异常类型及人工中断也与真正的物理失败分别记录，拒绝门槛未放宽。

最终 `50b41ae` 本地 **3/3 MG、19/19 Python、9/9 网格和15/15物理求解**通过；后两批
独立重读 72 接受步、171 条线性记录，保留原字段/约束、严格或当次 forcing 真残量门槛。
`30e2941` **9/9 MG/patch/smoother**、K-cycle 网格和 native pair 仅按原源引用；
`6378f4c` 的三次配对方向成本测量也只支持共享节点上的局部观察。原件没有 J/b/dx，
日志标量复核不等于离线重算 Jdx−b。

703/2299/5367 DoF 的最终 supremizer V 迭代 92/138/199，平均最大/最小 **2.1630**，
未达到预声明 **≤1.3**；优化 V 2.3402、历史 K 2.0612 同样未达。近似网格无关仍 **OPEN**。
实测最高 **10,387 DoF / 单 host**，百万 DoF、多节点与扩展效率 **OPEN / 未运行**。
局部配对有效、有限窗口物理通过与目标完成是不同结论，不能互相替代。

[源码 CI 45853312807](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45853312807)
实际 **4/4 Release、19/19 Python**，复用 62 项 Release、总覆盖 66；合并预览
`3ca62ae4c0c037ca59c255fc8cd1754f1101f7ea` 与源码的 tree 均为
`7f66c8b02d62ed67606f7bf5f94fd5af34915f6e`。
[源码网站检查 45853312823](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45853312823)
成功；这不替代最终文档 head 的检查和合并记录，也不计作该 head 新执行数值测试。

## 2026-11-26 · FSI-MF-02：先收缩方向，再形成节点力

[未发布草稿](../../website/drafts/fsi-direct-solid-action.md)、
[原始证据](data/fsi-mf-02-2026-11-26/README.md)对应 [PR #62](https://github.com/saitoasukakawaii/EONSim-new/pull/62)
及生产/测试源码b7d727b。从已有能量函数推导直接δP，不构造材料或单元完整切线；
一致质量与位移/惯性链系数分别保留，零方向也不跳过NH构形验证。
MG省去的是每层已知零初值的一次残量乘，不能靠rank-local零判断改变collective路径。

4项定向CTest与11次物理求解通过；14组固体/12组支撑的完整切线与残量差分双参考成立。
局部核4配置每种7对测量中位降低75.75%–82.08%；旧/新二进制3对小例MF阶段中位降低
23.27%，wall范围跨零且中位+1.44%。该例说明局部作用成本下降不能直接解释为整程序
加速。理论、实现、数值和性能证据分开；草稿未公开发布，完整P与规模目标仍开放。

## 2026-11-26 · FSI-MG-01：完整混合粗空间与流水线失败协议

[未发布算法草稿](../../website/drafts/fsi-monolithic-multigrid-matrix-free.md)、
[操作与数学说明](../development/FSI_MONOLITHIC_MULTIGRID.md)、
[原始证据与性能数据](data/fsi-monolithic-mg-2026-11-26/README.md)对应 PR#61、最终生产
3b5cbddb928dfa789dc1f3f424dba451f33107e6。理论、实现、验证和有限性能证据分别陈述。

可复用算法：完整约束后混合 Galerkin 保留跨场耦合；受候选约束的缩放正规能量下降与局部
谱增强须保持基的秩；粗层 patch 应围绕完整聚合体基定义，不能随稠密图任意扩张；结构
顺应性 Schur 保留实际非对称耦合及完整 D。PCD Robin 使用当前 ALE 相对通量三次积分，
速度质量增强明确为离散 Laplace 混合，零输运极限含原 D；不声称标准加性 PCDR。

故障教训：重复 PtAP 的舍入变化会使精确数值缓存失效；错误提前退出可能分别遗留向量锁
与流水线归约状态，二者不能仅靠替换同一个向量解决。错误粘滞后有限临时作用排空通信，
通过原收敛回调契约退出并无条件抛原错误，才能保持 MPI 与状态接受契约。四类失败及对应
最小修复、1/2/4-rank复验原件完整保留，未修改PETSc私有结构或放宽通过门槛。

本地22项有效CTest区分最终12新跑/10复用；最终28次FSI、84步、177真残量通过原门槛，
累计64成功及4早期已修复setup失败分列。独立审计重读XML/CSV/log而非调用项目校验器；
无J/b/dx离线乘积证据。源码CI45819157827实际95/95 Release、54/54 Python，成功receipt
与merge-preview完整tree已核实；文档head的证据复用不算新的数值运行。

703/2299/5367 DoF的MG迭代104/151/206，FP32相同但更慢；小例直接解更快。LU值数组
减半而5367的最大rank RSS由198.668升至214.629MiB；MF的P装配6→3但完整P仍保留。
局部谱不是全局残量学习，候选可表达不证明一般inf-sup或网格无关，没有多节点或普遍
端到端收益声明。文章仍在drafts，后续需人工审查数学范围与更大规模性能证据才可发布。

## 2026-11-26 · FSI-PC-05：物理粗空间、PCD 边界尺度与空 owner 集体调用

[未发布算法草稿](../../website/drafts/fsi-field-amg-pressure-interface.md)、
[实现与选项](../development/FSI_ADVANCED_PRECONDITIONERS.md)及
[完整证据](data/fsi-advanced-2026-11-26/README.md)对应PR#59、最终生产19cd26f。
理论、实现、数值验证和有限性能证据分开记录；没有公开发布或新增无关架构规则。

可复用推导：LSC/BFBt保留完整D但明确是当前缩放变体；PCD只给Laplace校正施加辅助边界，
保留物理Mp及mu质量逆，稳态模型极限为(Mp/mu+D)^-1；逐层候选投影与完整Galerkin
保证所选模态可表达，但不保证一般网格无关；FP32仅作用于局部因子并受FP64残量约束。

两条重要故障闭环：空owner的MatIncreaseOverlap局部n=0返回导致集体错序，采用临时空IS
补位并实际通过1/2/4rank；PCD全单位边界破坏质量极限，新测试链接旧库明确失败，修复后
独立6个作用oracle、4代积分与2项SELF/WORLD检查通过。旧失败原件不被后来的成功覆盖。

20/60/38次真实求解分别独立审计，最终38次108步225修正，field3.19152e-11、history
5.68434e-14、true residual/gate0.00927309；26对分区HDF5容器字节不同而完整语义相同，
差异与比较方法都保留。2rank PCD网格迭代825/1199/1731→144/166/225，仍比nodal/BFBt多；
BFBt加patch在六条件下降2.44%–11.96%迭代，PCD小例则增加。局部因子数组减半不等于
总内存/带宽/耗时减半。没有网格无关、多节点、普遍加速或完整入口Robin/PCDR能力声明。

最终源码CI [45787454655](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45787454655)
实际85/85 Release选测、54/54 Python通过，0数值失败/跳过/复用；合并预览121e54bb与
19cd源码tree相同，成功增量receipt及官方artifact摘要均已核实。后续文档检查复用此来源。

## 2026-11-26 · RCR-PC-01：端口 Schur 的低秩响应与失败恢复

[未发布草稿](../../website/drafts/rcr-port-schur-low-rank.md)、[使用与推导](../development/RCR_PORT_PRECONDITIONER.md)
及[原始证据](data/rcr-port-2026-11-26/README.md)对应PR#58、生产28e6d54、驱动ad08887。
理论区分固定线性H的Woodbury恒等式与含内层求解的近似响应；移动出口及行约束不保证
V=-Uᵀ。实现逐代缓存HU和D-VHU，端口层内积合并归约，基础GAMG/BoomerAMG保持可选。

1/2/4rank独立代数、奇异/NaN拒绝与恢复及13真实FSI运行已验证；独立原件回放确认
43接受步、96真残差、798无失败内层记录，adaptive12新鲜J/8刷新/4复用。
114Newton总数另含没有线性诊断的18直接参考迭代；不混淆观测范围。
保留PCApply失败路径向量读锁与变步长名义终点的两次失败、对应修复及定向复验。

GAMG单/双出口迭代145→144和53→53，单次短样本不支持普遍加速或网格扩展结论。
文章仅保留在drafts，未发布。最终源码CI实际65/65 Release、54/54 Python通过，
0数值跳过/复用；成功receipt与CI原件见证据页，后续文档不算新的数值执行。

## 2026-11-26 · HPC-07：固定结构复用与对照器完整性

[草稿](../../website/drafts/hpc-fixed-structure-refresh.md)及
[证据](data/hpc-followup-2026-11-26/README.md)对应源4c7edc6、PR#57。
保留新鲜节点逆但复用完整COO图，owned/halo各展开一次物理槽位，并验证输出oracle
自身的长度、身份、索引和绑定。理论关系、实现、数值/故障验证及性能证据分开陈述。

远程MPI日志的半行前缀还触发一次解析误报；保留失败原件并独立回放，测试驱动
8e6c013只容忍前缀而保持完整记录/唯一标记/行尾/线程和批次门槛。先同步后定向复验
8项Python和1项双线程FSI通过，数值生产路径保持。
最终8e6c013源码CI实际43/43 Release和44/44 Python，0跳过/复用；两组绿色CI原件
与首次误报原件分开归档，文档head不算新的数值执行。

4项本地Release和30项Python通过，37次FSI正常/预期失败语义与83接受步已独立复核，
14次历史HDF5精确回放通过。配对16runs/80步/160修正的场与历史差0；独立861摘要断言。
线程批次58→29、清零少9次；总MatAssembly未少，wall范围跨零。2rank线性时间中位
−4.49%不能推广为普遍整程序收益；RSS中位+1.08%一并保留。
没有多节点、百万DoF或网格无关AMG证据。草稿未公开发布，无新增架构规则。

## 2026-11-26 · HPC-06：库级重启不能重置应用级求解预算

[未发布草稿](../../website/drafts/adaptive-pc-retry-budgets.md)记录自适应 PC 的一次恢复
为何必须扣除已接受 Newton 步和 PETSc 计数的函数评价，并恢复下一次 solve 的原上限。
实现与回归源 `bce292a1870c38686e44514e2879009ebb9a736a`，交付 PR#56。
旧 main 加新测试准确失败；新代码本地5项、源码CI17项Release通过；6次真实动脉的
24步/48修正满足原门槛，最大五场差4.68297e-13。独立原始日志/owner-VTU/哈希审计已归档。

理论/API、实际代码、负对照与正确性证据分开陈述；没有新增性能结论。实际动脉未触发
重建重试，预算证明来自有意构造的晚发生KSP失败。函数预算仅指PETSc计数，不包括
已有显式初始/重试起点与最终物理验收组装。[完整证据](data/adaptive-retry-budget-2026-11-26/README.md)。

## 2026-11-26 · HPC-05：聚合粗空间、通信、SIMD、自适应与共享输出

[未发布草稿](../../website/drafts/hpc-five-track-optimization.md)及
[完整证据](data/hpc-five-track-2026-11-26/README.md)对应生产2788970、驱动ceaa680、交付PR#55。
理论/API、源码实现、正确性与性能分别列明；草稿未晋升公开页面。

可复用结论包括：缩减语义节点聚合须局部去秩退化并保留完整Galerkin交叉项；ghost pending
期间只能读owned依赖，失败先完成通信；缩放平方和可与约束max组合为一次稳定归约；AD SIMD
必须验证标量提升的IEEE/别名语义；实际PC数值复用需与J组装分开计数；HDF5发布入口必须晚于
集体数据关闭，不能把requested collective当作actual collective。

15 项定向检查通过；37 次真实 FSI 运行均符合预期（含 3 次预期失败）；SIMD20配对中位下降
30.99%～34.58%，MPI字段归约6→3。
112次网格系列独立核验实际USER10→2–3、J10，n8/2rank配对线性−27.85%、wall−13.35%；
fresh aggregate本身不保证更快。HDF5相对ASCII输出−73.22%/−44.73%，却慢于现有binary。

保留首轮缺诊断的元数据失败和一次真实FGMRES残差间隙；公共外层请求收紧到1e-11后，原严格
真实残差门槛下最终动脉36runs/312步/624修正通过，worst ratio.8439101351、场差7.5813e-12。
动脉实际USER64→61/62，四步计时没有统一优势。估计残差reason不能替代显式Jdx-rhs；
四步样本不能冒充32步轨迹性能；新证据提交不代表重新执行既有检查。

所有计时限定共享主机1/2rank，部分代数验证到4rank。迭代随网格增长，没有mesh-independent、
多节点、GPU、并行文件系统或高阶HDF结果输出结论。待人工公开发表审查的问题是不同平台的
收益能否复现，而不是已授权PR合并的额外审批门槛。

## 2026-11-26 · FSI-PC-04：参考旋转模式与联合速度 GAMG

[未发布算法草稿](../../website/drafts/fsi-reference-modes-and-gamg.md)记录缩减语义行的参考
位置、约束零模态、局部/全局粗空间区别及插值复用的数值刷新。最终源码/驱动 `88e6c335`，
基线 main `858f021`，交付 [PR #54](https://github.com/saitoasukakawaii/EONSim-new/pull/54)。
所有实现/修复先推送后验证，合并状态以 GitHub 为准。
固定 PETSc 3.23.7 为依据；scalar aggregate 的多向量局部秩风险使 `rigid` 仅支持 twolevel，
不把 near-nullspace 宣称为动态 FSI 精确零空间，也不声称完整向量弹性 AMG 已实现。

本地 a7e0 的 7/7 定向、两种 1/2-rank 真实缩步/重启通过；88e6 报错刷新改动只补受影响
COO 1/1，9/9 计时/取消控制通过，其余复用此前证据而未重复运行。
最终 88e6 源码 CI 实际 56/56 Release、10/10 Python 与四项必需检查成功，来源收据已归档。
最终 78/78 动脉 runs、656 步、1,282 次修正独立重放通过；最大场差 `2.6171e-9`，门槛不变。
细网格 rigid 迭代 `5445→5050`，wall 配对中位变化 `−10.79%`，三次范围跨零；
粗网格及 GAMG 无时间优势，两项均保留可选。没有多节点/GPU/生产规模结论。

可复用错误包括 GAMG 创建层级前调用 PCMG setter、fatal 前未刷新的 stdout 与 MPI stderr
交错，以及 `subprocess.run(timeout)` 对短命令外部计时的轮询影响。
失败原件、两个 binary 来源、逐项命令、统计定义与独立审计均见
[完整证据](data/fsi-block-multilevel-2026-11-26/README.md)，知识草稿保持未发布。

## 2026-11-26 · FSI-PERF-03：实际工作计数、成本分区与输出语义

[未发布开发草稿](../../website/drafts/fsi-runtime-cost-and-output.md)与
[完整原始证据/独立审计](data/fsi-runtime-2026-11-26/README.md)已补齐实测。
生产实现/二进制为 `7e8868e`，带权驱动 `3e366c8`、输出校验修复 `7d86f38`，均先推送后运行。
已完成压力解析列/24 方向 AD、紧凑 AIJ、持久批次团队、最终新残量共用、起点切线一次消费/延后、
稳定分区与显式权重/指纹、紧凑边界与可选 binary。开发与验收完成；
[PR #53](https://github.com/saitoasukakawaii/EONSim-new/pull/53) 最近核验为 open Draft/head `7d86f38`，
最终证据检查及已授权保护合并由其权威状态记录，草稿不发布。

本地 Release **17/17**；源码 CI **48 新执行 + 24 Python**，驱动 CI **1 新执行 + 47 复用、21 Python**，
IO 修复 CI **0 新数值执行 + 48 复用**，来源见证据索引。四组性能 **88 runs / 880 步 / 1,760 次线性修正**
经独立 raw/字段/历史审计，8,502 条哈希收据全部匹配；最大场差 `4.440892098500626e-16`。

可复用结论是用真正的工作量解释收益：同二进制/twolevel 初始切线开关使每次完整 J/USER **30→20**，
callbacks 仍为 20，场/历史精确一致，wall 中位数 **−12.060%～−25.594%**。
对象复用、首矩阵一次性数值消费和后续起点延后须分别记录；任何试探评价后不能沿用消费资格。
显式 `10:5,20:1` 仅在本例 n=8/2 rank 得到 wall **−10.585%**；默认收益混合，
COO 双线程单 rank wall **+3.900%**，没有把局部机制组合拆成未经消融的独立加速结论。

IO **32 runs** 的数组/方向拓扑精确对照通过。Binary 相对同紧凑 ASCII 的 output 时间在 1/2 rank
分别 **−81.338% / −82.010%**，字节却 **+0.815% / +3.060%**；编码与边界裁剪的效果须分开比较。
**24 次 prepare / 168 对 HDF5** 只覆盖 P1 的 2/8/32 分片，空 dataset 以尺寸和类型单独核实。
原 driver 的 `KeyError('reason')` 来自只解析数字字段，求解实际 exit 0、`CONVERGED_RTOL`；
失败原件保留，7d 推送后仅重跑 output。前两组缺少历史分区 shard 哈希收据的边界也明确保留。

性能仅共享主机 1/2 rank、三个测量配对；部分正确性路径覆盖 4 rank。
phase 最大 rank 时间不可相加为 wall，写出未包含 fsync；这些数据不支持多节点、GPU、P2 分区或
通用物理标签成本比的性能主张。理论、实现、验证和性能来源在草稿中分别列明，未公开发布。

## 2026-11-25–26 · FSI-PERF-02：精确图、局部贡献去重与 collective 会话

[算法草稿](../../website/drafts/fsi-performance-completion.md)和
[完整证据](data/fsi-performance-2026-11-25/README.md)记录默认精确图、残量 COO、局部 K→U、
有界线程批次与合资格 SNES/KSP/PC 复用。源码 7f3d12e / 2b0b30b 均先推送后验证。
局部图必须区分 test/trial 投影；移动 RCR 面积导数须显式保留。会话只保存稳定 callback holder，
每次绑定新的借用 Context，并且所有 rank 共同保留/析构；复用对象仍刷新数值 Jacobian/PC。

本轮有实测回退再修复：K 项全局间接排序使细网格单 rank COO 初始化 +23.03%，
改成局部行分桶、短列排序和提前释放临时行数组后，同后端基线配对为 −39.90%。
原始贡献→slot 与数值相加顺序保持，既保留内存收益，也检查 setup 成本。
默认 assembly 中位数下降 9.47%–20.34%；最终 COO 初始化下降 20.17%–47.72%，RSS 下降 2.13%–8.89%。
默认细网格单 rank RSS 增加 4.01%，一些整次 wall 范围跨零；没有将阶段收益或组合优化拆成未经消融的独立因果结论。

本地首轮 13/13 与修复受影响 1/1 通过；远端首轮 51/51，修复 28/28 新执行 + 23 项复用原通过证据。
最终 80 次 / 1,600 步、3,200 次线性修正经独立原始数据复核，13,787 份文件哈希、5,040 份体 VTU 核验通过；最大字段差 6.661338147750939e-16。
中间32次COO与两次审计助手失败原样保留。审计修正分别来自日志显示精度和 Python3.12 sum 的浮点累加语义，未放宽物理或统计门槛。

长期契约已同步[离散算子](../architecture/L2_DISCRETIZATION_AND_OPERATORS.md)和
[并行内存](../architecture/L2_PARALLEL_MEMORY_AND_BACKENDS.md)。
BAIJ 的块布局不适配、halo 双阶段回调收益空间过小均给出当前编号/历史测量依据，而非未经实测的速度断言。
草稿未公开发布，性能适用范围仅本次共享单机1/2 rank和小网格；GPU/多节点不在已验证范围。

## 2026-11-25 · FSI-ASSEMBLY-01：保留稀疏图、固定装配计划与可选 COO

[算法草稿](../../website/drafts/fsi-sparse-assembly-plan.md)说明最终 AIJ 所有权转移、
分别缓存 test/trial 映射、逐次刷新时间权重、融合残量/AD 切线与按物理依赖压缩 COO 的边界。
[源码、实际命令与验证索引](data/fsi-assembly-2026-11-25/README.md)区分
基线二进制 c4fb266、生产实现及候选 df6e9ac、最终驱动 b2ccd964，均先推送后执行。
物理方程、时间历史和接受门槛不变，默认仍为 MatSetValues。

clean df6e9ac 的 PETSc 3.23.7 Release 本地 **8/8 定向检查通过**，覆盖远程图产生和矩阵所有权、
融合单元、1/2-rank FSI、RCR、变步长、retry/restart，及共享代数层的 1/2/4-rank 独立流体路径。
最终两组性能 campaign 共 **64 次运行、320 个接受步、640 次线性修正**，含 16 次预热。
每步 SNES/KSP 次数一致；默认场及历史差为零，COO 最大场差 `2.220446049250313e-16`。
[独立证据重放](data/fsi-assembly-2026-11-25/independent-audit.json)核对全部轨迹、
3,328 份运行文件哈希、1,152 份 VTU 与配对统计，未发现不一致；
[最终归档校验](data/fsi-assembly-2026-11-25/archive.json)已补齐并核对实际二进制、全部内容对象及清单，关闭初审的待打包状态。

默认 assembly 配对中位数下降 **2.72%–11.81%**，COO 下降 **30.16%–43.37%**；
COO 四组整次 wall 变化范围都跨过零，细网格单 rank 峰值 RSS 配对中位数增加 **27.81%**，保持显式选项。
COO 的唯一 nnz 降低 25.70%/28.69%，但贡献值缓冲及 PETSc 内部计划占用额外内存。
可复用经验是将唯一 nnz、单元贡献数、额外容量和 RSS 分开记录，并在同输入、同迭代、同接受轨迹下报告成对成本；
装配核的下降不能直接解释为整次加速。旧基线缺少新的初始化细分，也不能从通用 solver setup 推导图初始化收益。

首轮 pilot 暴露外部 wall 的约 50 ms 量化：根因是 `Popen.wait(timeout=...)` 轮询。
b2ccd 改为阻塞 wait 与独立超时 watchdog，推送后重新运行两个正式 campaign；原 pilot 保留，墙钟不进入最终结论。
配对百分比中位数必须逐对重算，不能用双方独立中位数之比替代；rank 最大分项不能简单相加为整次 wall。

b2ccd 对应 PR merge SHA `ad0cbf5965c6d83e7d578d9ffe549f0e6c84e9b0` 的 CI
实际执行 **55/55 项 Release 选测**通过，无历史复用、失败或跳过，另有 **65 项 Python 检查**及网站构建通过。
[CI 来源](data/fsi-assembly-2026-11-25/ci-source-b2.json) ·
[数值 run](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45632206852) ·
[网站 run](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45632206859)。
本地未运行全套、Debug 或 PETSc 3.19.6；CI Debug/3.19.6 手动 job 跳过，选测不等同于全量。
[PR #51](https://github.com/saitoasukakawaii/EONSim-new/pull/51) 保持 Draft，待用户 review/merge；草稿未发布。

## 2026-11-25 · FSI-PC-03：节点流体反馈和嵌套响应成本

[算法草稿](../../website/drafts/fsi-schur-response-cost.md)解释混合单位节点逆、
结构 USER 矩阵 `K−G H_F E`、实际近似流体响应及其嵌套成本。
[固定源码与验证索引](data/fsi-block-efficiency-2026-11-25/README.md)区分
664a623 比较二进制、66b0a62 驱动和 c4fb266 最终默认源码，全部先推送后执行。

主要结果：节点结构近似通过独立矩阵及物理检查，但此次筛选没有显示有用时间收益，
因此保持实验选项。完整 72 次对照支持将 added_mass 流体和 twolevel 速度默认改为单次 PC 应用，
细网格线性中位数分别由 44.477524/3.931200 s 降至 6.506006/0.609956 s，外层次数反而增加。
直接法在两套小网格上仍更快，不据此声称一般加速或多节点扩展性。

c4fb266 的 clean PETSc 3.23.7 Release 本地 9/9 通过；独立归档重放核对了 1,248 次真实残量和
全部保存场。早期错误类型被最后快照掩盖的检查器缺陷有保留失败记录，修复后 25/25 正负对照符合预期。
可复用经验是：逐次核对实际 solver 观测；分开报告二进制与驱动；区分完整根 Jacobian、
近似隐式 Schur 作用和 P 矩阵；PREONLY 内有容差粗解时仍不能假定固定线性逆；
真实线性残量报告本身不等于新增运行时接受门槛。c4fb266 的四项源码 CI 均通过，
15 项新数值运行、39 项历史复用及其来源详见验证索引。

交付 [PR #50](https://github.com/saitoasukakawaii/EONSim-new/pull/50) 按本轮授权在四项保护检查通过后合并；
草稿仍待网站人工审阅，未发布。

## 2026-11-25 · FSI-PC-02 嵌套 Schur 与两层校正（本地及源码 CI 通过）

[算法草稿](../../website/drafts/fsi-nested-schur-twolevel.md)区分完整流体消元与
压力 Schur，说明三个 A00 求解器的 PETSc 语义、共享压力 Pmat 的刷新，以及不依赖连续 xyz 行号的
分区常数粗空间。[配置指南](../development/FSI_BLOCK_PRECONDITIONER.md)记录选项及适用边界；
[实际证据与复现](data/fsi-block-2026-11-25/README.md)保留源码、原失败、诊断和最终收据。

本地按来源复用生产修复 `b8ac03a` 的 1/2/4-rank 代数 oracle 3/3 及 restart 收据；
推送后的最终 head `b52281d7585ead08e545f29f8d83eca9177e7eac` 在 clean PETSc 3.23.7 Release
下通过 8/8 项物理/恢复选测，Python 辅助检查 58 项通过。
动脉管 60 次运行通过，12 条 32 步轨迹含 768 次完整系统真实残量检查；
最大残量/目标比 `0.5600385064`，最大相对场峰值差 `1.0712628633e-11`。

可复用经验包括：GAMG 创建后切换 PC 类型可能遗留 `useAmat`；MPI 隐式 Schur 的 PC 应明确使用已装配 P；
全局 KSP 停止容差可能仍高于某个有量纲缩放字段的接受限值；计时超时不能替代数值结论。
两套网格仍以直接法更快，不从有限 rank 或较少外层迭代推断普遍提速、网格无关收敛或完整多层 AMG。
b522 源码远端 53 项 Release 数值选测、58 项 Python 检查、选测/证据收据和网站构建均通过。
[CI 元数据](data/fsi-block-2026-11-25/ci-source-b522.json) ·
[数值 run](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45606963270) ·
[网站 run](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45606963330)。
PR #49 仍待用户审核并由用户合并，保持禁止自动合并；草稿未发布。

## 2026-11-24 · 如何解读同网格 FSI 与独立空间参考

| 提问 | 控制与结果 |
|---|---|
| 为什么人工管的相对差能到两位数？ | 1 s 时两程序的端面积增加相差 0.008910 个百分点。相对 svFSI 的小瞬态为 13.82%，相对静态 Lamé 膨胀为 4.0975%。按相同稳定化度量计算，两个非线性程序的端面差缩到 0.00000283 个百分点。[稳定化与四面体编号](data/fsi-linear-transient-2026-11-24/tet-order.md) |
| 换为 20 mm 管是否重现？ | 在同一 80 Pa 缓升压力下，两程序粗网格端部面积增加均约 0.18680%，独立圆形参考为 0.20300%。网格误差大于同网格程序差。[尺度变换与空间参考](data/fsi-linear-transient-2026-11-24/scaled-tubes.md) |
| 流量入口接 RCR 时，哪项影响出口相位？ | 32 步/周期时，仅在 svFSI 离散牵引中对齐阶段，粗网格两程序的复流量差从入口振幅的 1.270% 降为 0.0343%。轴向从 6 层加到 48 层另行改变传递振幅。全周期正向灌流的平均端压遵循总阻力乘平均流量。[流量、相位、压力和储量](data/fsi-linear-transient-2026-11-24/perfusion.md) |
| 两个出口能否只用末端阻力比分流？ | T 形管内腔本身有压损。独立的差压 Stokes 实验预测了同网格恒流分叉结果。充盈阶段还要核对净流量、壁面储量和起始时刻。[分叉验证与储量](data/fsi-rcr-2026-11-24/branched.md) |
| 如何验证端口历史跨拒绝步和重启？ | 用独立解析或分段精确的电容压力、从 VTU 重积的实际端口通量、静默 checkpoint 后的下一步和人工改变曲线的负例分别检验。[压力驱动及采样数据](data/fsi-rcr-2026-11-24/reservoir-pressure.md) |
| Krylov 输出收敛时解实际满足什么？ | 在每次修正后代回相应程序的矩阵。svFSILS 的内外绝对容差与外层投影影响真实残量。EONSim 提供分块和正交化对照，收敛标记、全场误差和进程退出逐项记录。[BIPN](data/fsi-linear-transient-2026-11-24/bipn-residual.md) · [PETSc 场分块](data/fsi-linear-transient-2026-11-24/arterial-solvers.md) |
| 分叉双端流量为何也会相差一半？ | 关闭父支并固定几何，对同一网格改变 PSPG 系数，两个空间算子各自与匹配的独立解一致，终端振幅之间却相差 52.31%。[同网格双端导纳](data/fsi-rcr-2026-11-24/junction-harmonic.md) |

## 2026-11-24 · 压力端面功率与弹性管启动

[技术草稿](../../website/drafts/fsi-pressure-face-work.md)从外压功、有限元压强迹和黏性法向应力解释输出。基于 `3697204` 的 48 扇区圆管区分端点时间求积与两程序真实的位移差，附 EONSim 12 工况与三个步长的固定版本 svFSI 阶跃算例。[数据与验证](data/fsi-pressure-faces-2026-11-24/README.md)

## 2026-11-24 · 网站知识选编

[草稿目录](../../website/drafts/README.md)逐篇登记了 34 份材料。九篇进入四个专题或教程的选稿范围；另从现有调研编成[上游源码阅读指南](../../website/learning/open-source-hpc.md)。主线归档为数值依据，编辑稿用原始波形、节点力、时间步数据和 P2 制造解说明读数。待人工审阅的栏目入口见[知识专题](../../website/knowledge/index.md)和[实践教程](../../website/tutorials/index.md)。

## 2026-11-24 · 仿射 Tet4 黏性核及 50 个上游项目复查

在 `4095e4b` 保留 ALE 几何导数，将单元内恒定的黏性应力及速度切线精确积分一次。局部公式和有限差分、1/2-rank 成对实测、#41/#42 集成证据见[调研报告](HPC_UPSTREAM_REVIEW_2026-11-24.md)。[教学草稿](../../website/drafts/tet4-viscous-work-and-ale-tangents.md)的审阅重点是常黏度仿射假设，以及单元核与全 FSI 计时边界。

## 2026-11-20 / 振荡刚性管的相位与压力迹

Womersley 的圆管解提供复数流量参照。新增末周期投影、三相位全场积分与同网格
svFSI 核验。实现 `62c0b2f`，比较工具 `bef75bd`。已核验 48/8/12
上的流量门槛，计算端面压力仍比施加幅值低 7.58%。草稿待审问题包括
端面压力和内部压力的适用指标，以及时间加密同时改变默认稳定化系数的影响。
刚性管在固定 48 扇区上的细化将端流幅值误差降到 0.7554%，在 24 扇区上仅看端流则会低估域内速度误差。弹性壁的独立平衡试验见 [PR #42](https://github.com/saitoasukakawaii/EONSim-new/pull/42)。稿件保留在草稿目录。
[基准草稿](../../website/drafts/womersley-flow-and-pressure-traces.md) · [原始证据](data/womersley-2026-11-20/README.md)

## 2026-11-13 / Release 验收与 Debug 故障定位分离

PR 日常正确性依靠 Release 增量 CTest 和复用证据；Debug/GDB/LLDB/sanitizer 仅用于定位实际故障。删除默认 Debug 前必须同步更新 receipt 来源校验和自动合并保护检查，保持 fail-closed；此流程经验已纳入工程规范，不新建知识文章。

## 2026-11-20 / 厚壁管的压力、半径与面积

线弹性厚壁管的 Lamé 平面应变解给出了独立的压力–面积基准。多边形面积对节点位移求导可直接衡量变形，并能与沿边长加权的径向位移交叉核对。两个求解器在同一粗网格上给出了接近的截面响应，同时都超过了解析解的误差门槛。复核时应分别查看几何细化、两程序之差和移动流体体积收支。[文章草稿](../../website/drafts/pressure-area-and-lame-wall.md) · [验证数据](data/lame-wall-2026-11-20/README.md)

## 2026-11-07 / 全场误差与局部质量审计

新增[算法草稿](../../website/drafts/tube-field-errors-and-local-mass.md)，实现
`4113ab8300410459dbfb057db5d4978e7d106aa7`。理论为单纯形多项式矩及散度积分；
验证包含6项解析检查、5组真实稳态网格、1/2/4 rank与归档字段审计。无性能结论，
不宣称完整FSI资格。初始测试预期的手算错误、MPI root启动拒绝均保留。
[证据](data/rigid-tube-seeds-2026-11-07/README.md)。待审：压力迹与域内压力误差
的不同收敛行为、几何误差抵消和剩余局部质量误差。稿件未发布。


## 2026-11-06 / 刚性管混合端面与几何误差分离

新增[数值基准草稿](../../website/drafts/rigid-tube-geometry-and-mixed-boundaries.md)，
实现a0d228764850fa838229acb6a6e613933070490f。理论：充分发展端面应力相容性、
Poisson域单调性给出的cos^4几何界；实现：互斥分量条件、保持多边形的red细分；验证：
11状态/1–2rank、固定门槛加密、Debug/Release与重算；无性能证据。首轮误差抵消及不通过记录保留。
流量误差1.264676%通过，压力仍3.993089%，不扩张为全场/瞬态FSI资格。待审问题是端面定义、
几何界适用对象及剩余局部质量误差；稿件未发布。[证据](data/rigid-tube-2026-11-06/README.md)。
[PR #38](https://github.com/saitoasukakawaii/EONSim-new/pull/38) 云端Debug/Release各26/26与网站检查通过，
仍待人工审查；完整11状态研究是本地证据，不把CI小回归误报为完整研究重跑。

## 2026-11-06 / 质量预算的非有限值拒绝

源码 `80571b102e31dd2e7664a64a39a92efc8402045c`；`max(0., abs(NaN))`可保留0，故初始状态和累积量必须在最大值归约前验证。时间差容差不能替代接受步长严格为正的检查。扩充[既有周期FSI草稿](../../website/drafts/fsi-periodic-state-and-error-separation.md)，未发布。26项Python检查通过，9组归档22400行重算与原36个预算值一致；无新PETSc/MPI或性能证据。命令与复现详见[会话日志](../development/CODEX_SESSION_LOG.md)。PR #35已合并为815755e，下方未合入描述为历史。


## 2026-11-05 / 固定算子周期误差分离与可恢复证据

固定τ=.05的n=2/4/8、dt=.001/.0005六状态分别在77/88、39/49、31/31周期达到连续三周期判据。
全部完成三个十周期尾项区间和两周期真实100相位采样；时间/瞬态/采样预算的逐字段最大比分别为2.765560%、0.589428%、0.001042%，均严格小于10%。
空间五场差均递减，但观测阶不统一，不能宣称全场二阶或连续模型渐近误差已证明；默认随dt变化的τ候选仍未通过。
18个可恢复包迁移后核验49305文件，实际尾项与完整预算重算完全一致，原receipt未改写。
全部周期与追加研究审计77100行接受历史，质量/流量/正几何和100相位边界约束通过。
本机构建及fsi_periodic 1/1（含1/2/4 rank）、迁移修正e4bda86的6项检查通过；其余未受影响历史检查复用，本机未重跑。
本地验收与自审完成；[PR #35](https://github.com/saitoasukakawaii/EONSim-new/pull/35)已创建，[云端数值CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/42049457299)主锁Debug/Release各29/29通过，零失败/零跳过；54项Python检查与[网站/草稿隔离](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/42049457283)通过。状态review，未合入main，不自动合并。[本轮证据](data/fsi-next-03/local-recovery-2026-11-05/README.md)。

[知识草稿](../../website/drafts/fsi-periodic-state-and-error-separation.md)区分理论、实现与实际验证；无性能结论。
人工审查重点：固定τ解释、经验尾项收缩假设、50/100采样含义与非均匀观测阶。草稿未发布。


## FSI-NEXT-03 环境中断检查点 / 2026-11-03

执行环境被标记 unavailable，exec-server恢复超时；当前无法确认后台进程存活。不是预算耗尽，也不是整体完成。最后完整远端源码/证据检查点20ac3af；本提交通过GitHub API保存断开前已验证的两项Python修改和恢复记录。未创建PR。

默认稳定化n=2半步长dt=.0005在136周期达到周期判据，但20相位压强场差0.08908已超过末档100相位空间差0.03899的10%；候选拒绝，阈值不变。默认tau显式依赖integration_dt，时间加密同时改变稳定化；不能把全部差异解释为积分截断误差，也不据此宣称程序错误。固定tau=.05的三网格、半步长、尾项和100相位对照已排入单一MPI队列，尚未取得完整结果。n=4默认半步长最后确认在第28周期。

旧队列重复启动造成额外Release回归4项OpenMP启动断言失败、3项通过；失败日志在本地duplicate-worker-release，尚未确认推送。旧worker已退出，4项串行补验已排队。底层断言及旧描述符再次出现的精确原因未证实。n=4跨构建完整周期重放全部场差0；固定tau n=2旧状态7700行完整历史、压降/质量/几何/无滑移独立审计通过。断开前执行 `python tests/test_fsi_space_metrics.py`，5/5通过，包括新增固定tau一致性与不一致拒绝；不代表完整数值预算通过。

恢复顺序和未上传证据见 `docs/development/FSI_NEXT_03_RECOVERY.md`。恢复环境后继续同一分支，全部验收/证据/审查前不创建PR。

## FSI-NEXT-03 自审中的复用知识

连续历史仍可能缺失尾部，必须同时核对声明终点；原时间矩阵在校验配置、CSV SHA和可执行文件后重新分析通过。归档明确区分完整标量历史、最后四周期场和可恢复checkpoint，逐文件SHA回读核对。正式场差使用100实际相位，50/100统计差检验相位积分；20相位重建误差另列。相关说明补入原草稿，完整空间/时间污染预算仍未验收，不发布。

## FSI-NEXT-03 误差分离补充

草稿 [周期状态与误差分离](../../website/drafts/fsi-periodic-state-and-error-separation.md) 补充已验证的三格式时间阶和质量预算阶，以及尚在验证的等长追加周期衰减估计、实际密集采样oracle。时间证据 `data/fsi-next-03/time-accuracy-final/`；默认稳定化空间序列仍在运行。经验几何尾项估计必须注明衰减持续的条件，不能写成严格渐近误差界。未发布，无PR。

## FSI-NEXT-03 连续实施进展（未整体完成）

完成完整场参考体积加权周期比较、实际时间插值（禁止外推/大间隙）、周期checkpoint续算及定义/历史拒绝、独立Tet4移动体积与通量oracle、跨网格P1比较初版。Debug/Release新增fsi_periodic各1/1通过，涵盖1/2/4 rank、恢复、未收敛和修改定义拒绝；后续相位插值改动仍需针对性回归。固定tau n2第77周期、默认tau n4第50周期达到连续三周期1e-3判据，不能混合作为空间序列。

首次60周期上限正确拒绝；并行续算遇PMIx初始化及LLVM OpenMP启动断言，改用独立临时目录、串行MPI研究与PID隔离，保留失败日志。发现两段持久CSV尾部缺失：从相同初态/物理checkpoint真实重放，重放终点全部比较字段与原快照差为0，已有重叠行一致，保留原件后恢复完整历史；精确文件截断根因尚未确认，不归咎于求解器或平台。

时间粗矩阵及首轮加密仍有BE固体速度未进入渐近区，门槛未放宽；继续加密时间步和独立参考。完整网格序列、时间/瞬态10%污染、相位采样、最终复核和PR/CI未完成，无PR。可复用知识草稿：website/drafts/fsi-periodic-state-and-error-separation.md（未发布）。

## FSI-NEXT-03 启动检查点

已核对 PR #33 合入 main `4f3a995`；其下方未合并表述保留为历史。用户授权48小时计划实施，独立分支 `codex/fsi-next-03-periodic-convergence`，状态 in_progress。首先核查周期剩余瞬态和稳定化尺度；尚无新的数值通过或收敛结论。全部本地验收与审查完成前不创建PR。验收清单及剩余项见 CODEX_TASK_QUEUE.md。

2026-10-31 状态同步：G0B/G0/G5/G1 与 INFRA-01 已完成 PR #23 集成，PR #24 已合入。以下按任务保留原证据；历史“待验收”只适用于对应检查点。全部 drafts 仍未发布。

2026-11-03 状态同步：当前 main 为 `4f3a995de45d`。FSI-LOAD-01、FSI-NEXT-01、FSI-NEXT-02 已分别通过 PR #31/#32/#33 合入；FEM-G2A/B/C 已通过 PR #27/#28/#29 合入。下列文章均仍是 drafts，源码合入不自动等于知识文章发布；历史检查点保留其当时状态和原始证据。

本文件是知识资产索引，不代替文章正文、文献阅读笔记或实验原始数据。

### 首个实施检查点：尚未整体完成

新增 `scripts/fsi_cycle_metrics.py` 和四项合成历史验证（全部通过）；仅标量后处理，不能据此宣称完整场周期性。仓库编译脚本完成 Release 编译和 fsi_flow 1/1；首次 LLVM OpenMP 启动断言失败原样保留，使用上一轮PID隔离办法后通过，精确底层根因未证实。30周期2-rank/n=2/dt=.001固定tau与默认tau对照已完成，末周期位移归一化RMS差分别1.77e-4/1.55e-4（尺度1e-4），均值约4.489e-4/5.642e-4，差约26%。这不是空间收敛、完整场周期性或稳定化错误的证明。

证据 `docs/research/data/fsi-next-03/`。下一步：完整场多相位采样与停止/续算，再建立稳定化受控的时空误差矩阵；剩余验收仍见任务队列。没有创建PR。48小时预算未声称耗尽，当前也没有已确认不可解决的阻塞。

## FSI-NEXT-02 / 2026-11-03

[周期流量入口与移动域质量预算草稿](../../website/drafts/fsi-periodic-flow-mass-budget.md)：实现 `9bde79765ee57a2c42eb2964ac8297ec6246e3a7`，已通过 [PR #33](https://github.com/saitoasukakawaii/EONSim-new/pull/33) 合入 main，合并提交 `4f3a995de45dc1221a5303d7ed8a8a0104bd9f2e`。离散P1入口归一化、无滑移、阶段与secant区别、独立积分和同分区恢复均有实现及验证证据。PR 云端 Debug/Release 各29/29，网站/草稿隔离通过；六周期原始CSV/日志见[验收](data/fsi-flow-2026-11-03/README.md)和 `delivery-ci.json`。无性能证据；空间渐近收敛、严格周期稳态、大规模及高Re均未证明。文章仍待人工审核，未发布。

## G5 独立场generalized-alpha / 2026-10-31

[stage与物理输出草稿](../../website/drafts/generalized-alpha-stage-and-physical-output.md)：
新时刻权重、分离惯性/位移链、算法加速度与端点物理加速度、压力stage及启动。
来源[alpha-standalone.json](data/fem-integration-2026-10-31/alpha-standalone.json)，
理论/实现/真实数值分开，无性能声明。待审核：输出时间语义、启动压力与质量恢复的卸载模型限定；保持draft。

## G5 独立场BDF2 / 2026-10-31

[时间误差与稳定化草稿](../../website/drafts/bdf2-time-error-and-stabilization.md)：
不等距BDF2公式、结构速度未知量重建、固定tau的真实速度/压力时间阶，
卸载结构高频模态进入渐近区的验证。理论、实现、数值证据分开；没有性能结论。
源码与测试来源为[bdf-standalone.json](data/fem-integration-2026-10-31/bdf-standalone.json)。
待审核：稳定化限定、非线性结构/跳跃载荷的未验证边界；保持draft。
后续补充ALE/单体FSI BDF2的压力时间阶、移动网格保持与接口离散功率，
来源[bdf-coupled.json](data/fem-integration-2026-10-31/bdf-coupled.json)，已更新同一草稿；
不将接口功率平衡声称为总能量守恒，非线性材料仅验证状态恢复而非时间阶。

## ARCH-01 / 2026-10-30

[通用 FEM / DoF 分层草稿](../../website/drafts/general-fem-dof-architecture.md)：源码阅读基线
`38a5e516ffe129d1b70c7c1bd8365deb5ded101a`。证据类别为理论/设计与静态实现对应；
没有新数值验证或性能实验，lastVerifiedCommit 留空。配套
[架构规划](../architecture/GENERAL_FEM_ARCHITECTURE_PLAN.md) 与
[20 组上游学习矩阵](FEM_FRAMEWORK_LEARNING_2026-10-30.md)。
待审核非匹配接口的稳定性选择、时间 stage 相容性、DoF 语义与 PC 分组边界；保持未发布。

## HPC-02 / 2026-10-30

[固定 COO 装配草稿](../../website/drafts/fluid-coo-assembly.md)：实现/测量提交 `ceea57d`，
区分局部贡献求和、实际错误同步、1/2/4 rank 验证和 36 次配对性能测量。
保留准备/内存成本、WSL 环境和既有 MPI 故障测试超时限制；仅独立流体 Jacobian。
待人工审查，未发布。

## 状态定义

- idea：值得研究的主题，尚无完整内容。
- draft：已有草稿，尚未审核。
- review：正在人工审核。
- published：已合并到 main 并出现在公开网站。
- superseded：被更新版本替代，保留历史链接。

## 已发布知识

| Topic | 状态 | 主题 | 文章 |
|---|---|---|---|
| HUB-K001 | published | CFD 求解器学习路径 | [CFD](../../website/learning/cfd.md) |
| HUB-K002 | published | 有限元与固体力学 | [FEM](../../website/learning/fem.md) |
| HUB-K003 | published | HPC 与并行计算 | [HPC](../../website/learning/hpc.md) |
| HUB-K004 | published | EONSim 并行稀疏矩阵装配 | [Parallel Sparse Assembly](../../website/knowledge/parallel-sparse-assembly.md) |
| HUB-K005 | published | EONSim 单体 FSI 架构 | [Monolithic FSI](../../website/knowledge/monolithic-fsi.md) |
| HUB-K006 | published | EONSim 构建与运行 | [Build and Run](../../website/tutorials/build-and-run.md) |

## 候选知识主题

| Topic | 状态 | 主题 | 文章/预期证据 |
|---|---|---|---|
| HUB-K007 | draft | PETSc 非线性求解器对象生命周期 | [PETSc object lifetime](../../website/drafts/petsc-object-lifetime.md)；源码审计已完成，后续 setup 测量见 HUB-K011 |
| HUB-K008 | draft | Newton 变量/残量一致缩放 | [缩放规格草稿](../../website/drafts/newton-scaling.md)；独立代数验证，生产缩放仍 deferred |
| HUB-K009 | draft | Schur/GAMG 网格规模行为 | [网格测量](../../website/drafts/schur-mesh-profile.md)；小规模重复数据 |
| HUB-K010 | draft | MPIAIJ 预分配和装配成本 | [阶段测量](../../website/drafts/assembly-phase-baseline.md)、[单元计时扰动](../../website/drafts/fluid-element-overhead.md)；纯通信归因仍未完成 |
| HUB-K011 | draft | PETSc SNES/KSP/PC setup profiling | [多步测量](../../website/drafts/multistep-setup-profile.md)；未证明持久化收益 |

## 登记规则

- 只有形成可复用知识的任务才登记；普通 typo、纯格式变更不登记。
- 每个条目关联文章路径、源码 commit、参考来源和验证证据（如有）。
- 没有运行数据时不得填写性能数值；没有测试时不得标记为已验证。
- 草稿位于公开仓库，不能存放私密研究笔记、凭据、受限数据或未授权论文全文。
- 发布状态只有在文章进入正式栏目并合并到 main 后才改为 published。

## SOLVER-01 / 2026-10-30

草稿：[PETSc 对象生命周期](../../website/drafts/petsc-object-lifetime.md)。证据：固定提交源码审计；无新增数值/性能实测。待人工核对上下文生命周期与计时边界，未发布。

## SOLVER-01B / 2026-10-30

[诊断开销测量草稿](../../website/drafts/nonlinear-setup-baseline.md)：已运行1/2 rank重复测量，具有源码/输出一致性/性能样本证据；无持久化优化收益证据。待人工审核。

## SOLVER-02 / 2026-10-30

[多时间步setup草稿](../../website/drafts/multistep-setup-profile.md)：源码/重复输出/性能证据已归档；无持久化收益证据，等待人工审核。

## SOLVER-05 / 2026-10-30

[重复线性求解的 KSP 所有权](../../website/drafts/linear-solve-ksp-lifetime.md)：代码提交 c47f00d；PETSc 官方生命周期资料、旧实现失败及修复后 1/2 rank 创建/销毁计数与数值验证。无性能数据，未发布；待审核作用域销毁和测试边界。

## SOLVER-03 / 2026-10-30

[Newton 缩放算法草稿](../../website/drafts/newton-scaling.md)：审查基线 717b25b，规格与精确代数脚本 6dc2baf。理论推导、当前代码和独立代数验证分开列示；无 PETSc 集成及性能证据。待审核尺度配置、约束变换及停止准则，未发布。

## SOLVER-04 / 2026-10-30

[Schur 网格测量草稿](../../website/drafts/schur-mesh-profile.md)：脚本/源码提交 79eb826，6 个直接参考、18 个 Schur 样本及原始证据入 Git。包含理论、实现、数值对照与性能证据；仅 108–1372 DoF、1/2 rank，不支持网格无关性或跨节点扩展结论。待人工审核计时与误差口径，未发布。

## SOLVER-04B / 2026-10-30

[求解器层级算子尺寸草稿](../../website/drafts/solver-level-dimensions.md)：提交 124bed3，记录元数据/communicator 语义、实际代码与 Release 1/2/4 rank 验证。无性能收益证据；未设置算子的哨兵分支未单独触发。待人工审核，未发布。

## HPC-01A / 2026-10-30

[装配阶段计时草稿](../../website/drafts/assembly-phase-timers.md)：提交 fff4895，记录时间规约数学、阶段实现与 Release/Debug 针对性验证；无性能收益或纯 kernel/通信归因证据。待人工审核边界及失败路径，未发布。

## HPC-01B / 2026-10-30

[装配阶段测量草稿](../../website/drafts/assembly-phase-baseline.md)：脚本提交 d1708e1，6 个参考和 18 个 Schur 样本、30 份日志及 JSON 入 Git；包含理论/代码/数值与性能证据，未拆分纯 kernel/插入或纯通信。待审核计时与归因边界，未发布。

## HPC-01C / 2026-10-30

[瞬态装配草稿](../../website/drafts/transient-assembly-profile.md)：测量82081d5，独立固体验证0f90585，统计f92e57b；18次运行180步，1/2/4 rank，最终物理解对照和逐步分布入Git。理论、实现、数值与性能证据分开；无纯kernel归因或多节点结论，待人工审核。

## HPC-01D / 2026-10-30

[流体单元计时草稿](../../website/drafts/fluid-element-timing.md)：源码1722265，解释kernel/插入边界与有/无切线计数；Release/Debug各通过steady/transient/tagged 1/2 rank开关对照。没有性能收益或计时扰动证据；仅独立流体，待人工审核，未发布。

## HPC-01E / 2026-10-30

[流体单元计时扰动草稿](../../website/drafts/fluid-element-overhead.md)：脚本1423b99，30个计量样本/15对及6次预热，逐rank数据和39份日志入Git；理论、实现、数值一致性及性能观测分开。范围不支持固定开销或加速结论，待人工审核，未发布。


## QA-01 / 2026-10-30

[profiling日志校验草稿](../../website/drafts/profile-log-validation.md)：实现7b91030，11项回归覆盖72份归档日志与损坏日志负对照；说明NaN比较、整数原因码与根节点完整性。没有新增数值或性能测量；待人工审查协议范围，未发布。


## INFRA-01 / 2026-10-30

[MPI失败与云端恢复草稿](../../website/drafts/mpi-failure-cloud-reproducibility.md)：d3f69d1实现、旧版最小复现和两环境针对性回归；分开控制流理论、源代码、数值/状态与性能未测量。完整套件和CI以INFRA-01报告为准，尚未发布。


## BRANCH-01 / 2026-10-30

本次按 eonsim-knowledge-capture 更新 [MPI 失败与云端恢复草稿](../../website/drafts/mpi-failure-cloud-reproducibility.md)，补充合并验证边界；沿用原开发记录模板，不另建同题文章。新知识为固定 ABI 探针应按环境启用，以及测试结果不能用条数替代名称完整性。6 项合成 XML 回归只证明解析器行为；没有本次编译、MPI 数值或性能证据。原 INFRA-01 数据保留其原提交出处，最终集成验收未运行；草稿仍未发布。取舍见 [整合记录](../development/BRANCH_INTEGRATION_2026-10-30.md)。


## FEM-G0A / 2026-10-30

按 eonsim-knowledge-capture 的 algorithm-note 模板新增 [DoF 身份与嵌套 FSI 分块草稿](../../website/drafts/dof-semantics-and-nested-fsi-blocks.md)。固定源码 SHA `f44c3e0e81f090637f6f21a7b63a9d12d3e30424`；理论为固定 K/W、非零 lifting、置换与父编号推导，当前实现为该 SHA 的源码审计，验证仅为标准库 Fraction 合成代数及 1/2/4 模拟分区索引逻辑。没有性能实测、新 C++ 接口或真实 PETSc/MPI 验证，INFRA-01 保持 review。草稿未发布；待人工审查结构速度语义、界面唯一代表、父编号、验收不变性与证据边界。实施契约只在 [FEM-G0A 专题](../architecture/FEM_G0A_DOF_AND_BLOCK_DESIGN.md) 维护。

2026-10-31 合并补记：FEM-G0A 源提交 b674d5a 已完成本次设计/参考验证审查，20 项测试复验通过；检查工具修正 UTF-8 与 CRLF 兼容。设计子任务已合入，知识草稿仍为 draft，生产 C++/PETSc/MPI 验收范围不变。详见 BRANCH-02 合并清理记录。

- 2026-10-31，FEM-G0B：[语义DoF与父编号](../../website/drafts/semantic-blocks-and-parent-numbering.md)，draft。理论/工作区实现/实际小rank检查分级；后续集成与兼容证据已在 PR #23 补齐，不自动发布。

## G0 补强 / 2026-10-31

[真实装配置换与PC验收草稿](../../website/drafts/assembled-permutation-and-pc-verification.md)，按benchmark-report模板。区分置换理论、工作分支实现、主锁Debug/Release 43项与兼容补验、72个受控测量样本。该提交 CI 及最终 PR #23 交付已完成；草稿未发布。

- 2026-10-31，G5耦合alpha：更新[stage与算法历史草稿](../../website/drafts/generalized-alpha-stage-and-physical-output.md)，记录共同stage/独立历史、极小步消减误差与端点集体验收；真实数值与源码审查分级，草稿未发布。

- 2026-10-31，G1：[规范化网格与双线性标量单元](../../website/drafts/normalized-mesh-and-bilinear-scalar-elements.md)，benchmark-report草稿。记录文件/拓扑/空间分离、原生Q1、独立矩阵与收敛、零空间和restart数据文件身份；源码/PETSc-MPI/审查分级，无性能测量，未发布。

## DEV-PROCESS-POLICY / 2026-10-31

项目级持续知识积累规则已写入根目录 [AGENTS.md](../../AGENTS.md)，并同步到 [进度](../development/CODEX_PROGRESS.md)、[任务队列](../development/CODEX_TASK_QUEUE.md) 与 [会话日志](../development/CODEX_SESSION_LOG.md)。要求实质任务保存真实过程与测试证据，维护跨 Task 状态；有复用价值的技术成果才形成 `website/drafts/` 文章，且必须经人工审核后才能发布。该条目记录的是研发流程规则，不是算法或数值结果，因此不另建技术文章。源码/规则变更通过 PR #24 追踪；本任务未运行 C++ 编译、CTest、MPI 或性能测试，CI 结果以 PR Checks 的实际状态为准。


## DOCS-01 / 2026-10-31

基线 `a508e3d`，本地分支 `codex/markdown-progress-audit`。全仓 [Markdown 审查](../development/MARKDOWN_AUDIT_2026-10-31.md) 同步现行状态与历史证据边界，并按 eonsim-knowledge-capture 更新已有 DoF、BDF2、alpha、COO、生命周期草稿；原模板与理论/实现/验证/性能分级保留，没有新数值或性能数据。静态检查命令和未验证项见审查记录。没有新技术成果需要独立文章，所有草稿仍为 draft，未发布。

DOCS-01 交付补记：已通过 [PR #25](https://github.com/saitoasukakawaii/EONSim-new/pull/25) 合入 main（be21882）；远程主锁 Debug/Release 各60/60、网站构建及草稿隔离通过，旧锁专项 skipped。命令与运行链接见 [审查补记](../development/MARKDOWN_AUDIT_2026-10-31.md#远程交付补记)。仍无新算法/性能文章，草稿未发布。


## TEST-POLICY-01 / 2026-10-31

验证约束更新的原始检查点：基线 `3df1c31`，由本地分支 `codex/incremental-validation-policy` 交付；该分支当时未推送、未合入 main。约束内容随后由 CI-INCREMENTAL-01 的提交 `ef20e03` 随 [PR #26](https://github.com/saitoasukakawaii/EONSim-new/pull/26) 合入 main（`35bf1a1`）。规则见[增量验证与历史证据复用](../development/BUILD_AND_VALIDATION.md)：仅检查新增或受影响行为，已通过且未受影响的测试不重跑，全量仅在用户明确要求时运行。原始文档检查未运行编译或数值测试；无新算法/性能结论。


## CI-INCREMENTAL-01 / 2026-10-31

[PR 增量 CI 与证据复用草稿](../../website/drafts/incremental-ci-and-evidence-reuse.md)：基线 ef20e03，开发分支 codex/pr-incremental-ci。说明路径映射、精确测试清单、同 PR 成功证据与必需检查状态的边界；PR #26 已合入 main（`35bf1a1`）；本地脚本检查、云端 Debug/Release 各一项 Poisson 和后续文档提交的零构建/零数值运行复用均已验证，见 [initial.json](data/ci-incremental-2026-10-31/initial.json)及[reuse.json](data/ci-incremental-2026-10-31/reuse.json)。无性能结论，不发布。


### FEM-G2A 局部检查点

P2 参考三角形六节点插值、六个多项式的值/梯度重现及反向边迹已通过直接 C++17 编译验证。源码为本条所属提交；命令与范围见 CODEX_SESSION_LOG 的 FEM-G2A 记录。尚无生产求解、MPI 或收敛证据，完整知识草稿待闭环完成后形成。


### 2026-11-01 — FEM-G2A 共享边空间

[草稿](../../website/drafts/p2-edge-space-poisson.md)：源码 edfc73c，参考基函数、离线实体空间与 P2 稳态 Poisson 已实现；本地 Debug PETSc 3.23.7、1/2 rank patch/收敛/失败证据见 data/p2-2026-11-01。理论、实现与实际验证分列，未测性能，PR #27 云端 Debug/Release 各 19 项相关检查通过，实际 merge preview 60ee8e26；证据 data/p2-2026-11-01/cloud.json。PR #27 已合入 main（`c0745ea`）；文章不发布。


### 2026-11-01 — FEM-G2B 边界与物理均值

更新[现有 P2 草稿](../../website/drafts/p2-edge-space-poisson.md)：源码 d6ec424，新增 Robin 边迹矩阵及纯 Neumann 相容性/零空间/体积均值解释。本地 Debug、PETSc 3.23.7、1/2 rank 相关数值及拒绝检查通过；命令见会话日志，证据 data/p2-boundaries-2026-11-01。PR #28 云端 run 41287626201 的 Debug/Release 各 10 项相关检查通过；PR #28 已合入 main（`1bc87a7`），文章仍未发布。


### FEM-G2C 启动检查点（2026-11-02）

基线 `1bc87a7`，当前未提交改动增加 P2 解析一致质量矩阵 oracle；独立 C++17 检查通过，命令与边界见 [会话日志](../development/CODEX_SESSION_LOG.md)。生产瞬态功能、MPI、checkpoint 尚未实现或验证。本检查点不生成文章，不构成功能交付或性能证据。


### FEM-G2C P2 瞬态历史（2026-11-03）

- 草稿：[P2 瞬态扩散：一致质量、时间层和完整历史](../../website/drafts/p2-transient-history.md)，未审核、未发布。
- 实现 `d19a03268577b33ddfb41177037d9bbc1f76d273`；BE/BDF2/一阶 alpha、P2 空间签名及同分区完整历史恢复、接受步输出。
- 理论证据：一致质量的重心坐标积分、统一时间方程和 alpha 边界时刻；实现与验证分开标记。
- 本地 Debug 分项与 Release 五项 P2 检查通过，真实 1/2 rank；8/8 HDF5 历史/空间补验通过；命令及失败尝试见会话日志，原始摘要见 [源码与证据](data/p2-transient-2026-11-03/source.json)。
- 无全量、旧锁、超过 2 rank 新验证或性能结论；PR 云端结果后续登记，不把本地结果称为云端通过。


FEM-G2C 云端补验：[PR #29](https://github.com/saitoasukakawaii/EONSim-new/pull/29)，run 41582475827，PETSc 3.23.7 Debug/Release 各 15/15 相关项通过；网站 run 41582475766 通过。源码仍为 d19a032，merge preview b8c1642；详见 [云端证据](data/p2-transient-2026-11-03/cloud.json)。PR #29 已合入 main（`dff9116`）；草稿未发布。


2026-11-03 合并状态核对：PR #29 已在远端合并为 dff911648e54507e9cca80ad1880c20b867a0c75，本 agent 没有执行合并。最终云端证据补记提交晚于合并，作为纯文档后续 PR 提交；知识文章仍保持 draft。


## 2026-11-03 / FSI-LOAD-01

- 草稿：[单体 FSI 的时变载荷与接受步历史](../../website/drafts/fsi-periodic-pressure-history.md)，未发布。
- 实现：`a6c6761084f2003c72593107c6aa5cbc351d75bb`；理论为项目阶段时间约定与 smoothstep 多项式，代码为候选步压力及集体输出阶段。
- 验证：[PETSc 3.23.7 Debug/Release 本地证据](data/fsi-pressure-2026-11-03/README.md)，含 1/2 rank、时间精度、恢复、实际缩步、I/O 失败及完整装配切线。
- 复用教训：评价时间与终点量不能混记；双域节点 owner 与本地域单元存在性不同；粗步未进渐近区不能放宽精度门槛。无性能或生产规模结论。

FSI-LOAD-01 补充：PR #31 已合入 main（`06b05c4`）；云端主锁 Debug/Release 各 24/24 与网站检查通过；[CI 摘要](data/fsi-pressure-2026-11-03/ci.json)。草稿仍未发布。

## 2026-11-03 / FSI-NEXT-01

- 草稿：[单体 FSI：非零入口、终点有效性与可解释的加密研究](../../website/drafts/fsi-inlet-endpoint-and-resolution.md)，未审核、未发布。
- 实现 `0d93d41`/`69692ee`，研究脚本 `32783a5`。理论证据为本质边界的线性阶段关系、三角面插值积分；实现与实际验证、性能分开描述。
- [本地验收与数据](data/fsi-next-2026-11-03/README.md)：PETSc 3.23.7 Debug/Release 各 4/4，真实 1/2 rank 拒绝/恢复和切线；分场时间阶、时间污染受控的空间轨迹；Release 30 正式性能样本，最多 4 rank。
- 可复用教训：阶段有效不代表终点有效；界面节点集不等于界面面片；加速度放大位移误差，非线性与线性停止条件须相容；时间污染未控制前不解释空间阶。
- 小网格直接法更快，较大网格分块内存较低，但不证明大规模加速；无非匹配界面、重网格或生产规模结论。详细未验证边界和人工审查问题留在草稿中。

FSI-NEXT-01 补验：旧镜像弹性体几何路径 Debug/Release 各 1/1；本地两模式各累计 5 项独立检查通过，详见同一验收目录。PR #32 已合入 main（`b2755b6`）；知识草稿仍未发布。

## 2026-11-06 — Circular FSI inlet and conforming tube (draft)

[Discrete inlet flux normalization](../../website/drafts/fsi-circular-inlet-discrete-flux.md).
Implementation `718b7a6bb97fbb5eed09829a0bb7225d3963ee5f`; mathematical derivation,
MPI implementation and small-case verification are distinguished. Evidence in
[data/fsi-tube-2026-11-06](data/fsi-tube-2026-11-06/README.md). No performance or
physiological accuracy conclusion. Review required; article remains draft.

### 2026-12-12 · FSI DEV 01–03

[约束方向展开与 MPI 失败传播](../development/FSI_DEV_01_03.md) · dfb5186 已上传。待核对 Release、独立方向导数和单因素计时。

## PERSIST · 2026-12-13

任务生命周期与模型会话解耦；操作意图/预算先落 SQLite，外部派发使用不可变 token，未知 Slurm 响应仅通过正向身份恢复；源码完整性与服务器原始证据保留使用独立目录与哈希；模型意见不能替代数值 PASS。工程与限制记录：[PERSIST-01～18](../development/PERSIST_01_18.md)。此为离线实现与现场验收待证，非生产资格。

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

[Shared trace attribution](../../website/drafts/fsi-shared-trace-actions.md) explains why summing nominal field residuals double counts wall rows and how to isolate a stale Jacobian action.

## 2026-12-15 | Snapshot evidence tools

Snapshot evidence tools (2babf4b). Use scripts/svfsi_restart_evidence.py together with scripts/audit_svfsi_convergence.py. Native record identity and residual acceptance are separate checks. Synthetic tests passed, no reference solver rerun.

## 2026-12-19 | M94 cofactor audit

The [M94 draft](../../website/drafts/svfsi-nhk-m94-consistent-tangent.md) now distinguishes the cofactor calculation in `b5b9c8c` from the existing four-node comparison. See [the audit instructions](data/fsi-qual-01/weak-form/README.md). Review the contribution of inertia and the effect of retaining FP64 global accumulation before drawing any conclusion about the archived B80 result.

## 2026-12-23 | FSI-MX | 非精确 Newton 与四场装配

M5 单向量乘通过在建图时交换物理排列消除每次全向量重排。独立区分刷新判据通过、数值变化和实际分解。成本模型用最大秩的装配、刷新和线性求解代价更新下一步预算。参见 [本轮记录](../../website/drafts/fsi-matnest-m5.md)。

## 2026-12-23 | FSI-MP | 原生 MatNest 与 N9 的配对试验

M5 的融合执行图只保留跨场面板和数值映射。每次重新发布精确切线都重新取数。R5 在装配之后用同一组远端载荷同时计算当前和差值作用，合并本地与远端行贡献后再平方。诊断残差要求当前矩阵版本、解与右端一致。详见[开关及配对协议](../../website/drafts/fsi-matnest-m5.md)。

## 2026-12-30 | W1 多步结构响应与自适应结构粗空间的判据

W1 的载荷只在界面上，单步只能看到界面到界面的作用。沿结构内部返回界面的路径至少需要两步。W2/W4 在施加界面阻抗增益前计算整块传播，增益只使用一次。比较 Ŝq 时固定当前切线、压力方向和保留的阻抗，分开记录线上已复用矩阵和重新构造的 PackSolo。诊断用全非压力块参考作用，报告只采用原方程相对残差不超过 1e−8 的历史压力输出。

结构求解另用实际局部 ASM-ICC 的 (I−BK)Z 选秩，探测得到的 BKZ 可复用。候选空间限制了可识别的误差，覆盖率不能代表完整结构谱。压力近似改善、结构迭代节约与总时间节约是三项独立判断。详见 [设计与验收](../../benchmarks/kernels/fsi_server/W1.md)。

## 2026-12-30 | P1 压力局部更新和收敛诊断

[算法草稿](../../website/drafts/fsi-p1-local-refresh.md) 记录固定界面项时的漂移判据、同方向参考作用及独立复用边界。漂移衡量两个近似的差异，真实 Schur 作用误差依赖额外参考求解。两者都不能单独预测 FGMRES 或总时间。证据包括代数推导、工作树实现及小网格对照。双网格性能待核实。复审时关注不同轨迹的采样差异以及局部更新的摊销成本。

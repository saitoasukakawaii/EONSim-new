# EONSim Codex Development Progress

## 2027-01-01 | FSI 分块近零空间

提交 e3037520 增加 `-pc_plan_fsi_near_nullspace true`，c35593ad 解决压力 Schur 预条件矩阵重建时模态丢失的问题。独立速度、压力和结构块分别使用 3、1、6 个候选，网格按分量 Laplace 或弹性算子选择 3 或 6 个。保留现有默认值和压力参考。见[选项及适用范围](FSI_FIELD_NEAR_NULLSPACE.md)与[验证记录](CODEX_SESSION_LOG.md)。

## 2026-12-31 | 复用矩阵自由插值与独立壁厚细化

[b5044cc1](https://github.com/saitoasukakawaii/EONSim-new/commit/b5044cc1ad7ac6fd4667e811055073763ae49537) 在后向欧拉矩阵自由切线中复用流速和网格速度的插值，残量纯值通道省去导数。[7044992c](https://github.com/saitoasukakawaii/EONSim-new/commit/7044992cb62d10216515532139430697e0461d83) 为 Q1 固体子块增加可选的固定次数残量校正。[4dbab72c](https://github.com/saitoasukakawaii/EONSim-new/commit/4dbab72cb8ea5a8a3828268f960c40e9c606f6f4) 支持分开细化主管壁厚、支管壁厚与支管轴向，保留原有两级联合网格。[a7245da1](https://github.com/saitoasukakawaii/EONSim-new/commit/a7245da1d0937b1d37929de8edaf4646225e1afa) 另加开口横向独立插结，并用刚度差直接检查三块面板的静力响应。

## 2026-12-31 | ALE 流动频率与三支管弹性侧壁

[b217b69e](https://github.com/saitoasukakawaii/EONSim-new/commit/b217b69efe2813321d6927a7fd00ee2726f5aa14) 增加可选的 ALE 全域流动频率。残量、矩阵自由切线和 Q1 使用同一个滞后值。[fa38b7e7](https://github.com/saitoasukakawaii/EONSim-new/commit/fa38b7e712fd641a6c3c637352ea5111bdeb5651) 在合成弓的三条支管各接一块实体侧壁，纳入扫掠体积与逐相位检查。默认保留原有稳定化和刚性支管。

## 2026-12-31 | 分离稳定化时间尺度

[78ebd2a6](https://github.com/saitoasukakawaii/EONSim-new/commit/78ebd2a620d08702b038acf547c848612c4a764e) 增加可选的稳定化时间尺度，在高阶残量、方向作用与 Q1 系数中一致使用。默认仍取当前时间步。

## 2026-12-31 | 弓部分支联合细化与体积平衡

[c4169202](https://github.com/saitoasukakawaii/EONSim-new/commit/c41692028f75215fec7563fd6261585e52f1b21f) 支持高阶流体及 ALE 的矩形张量求积，Q1 辅助空间同步定位冻结点。[346aced2](https://github.com/saitoasukakawaii/EONSim-new/commit/346aced22756f2f3ecfdda3ab55f7f83715833f1) 对三支管、主管和实体壁同步二分，新增 12208 行脉动试验，弓顶改用固定位置的有理插值。八周期回归独立检查周期性和相对体积差，详见[试验记录](CODEX_SESSION_LOG.md)。

## 2026-12-31 | NURBS 三方向细化和四出口脉动

[b76585bd](https://github.com/saitoasukakawaii/EONSim-new/commit/b76585bd5e5a53f53307e6cc886bc7483182306e) 在张量和分块 Q1 预条件外侧加入多端口 Woodbury 修正。[c716e00d](https://github.com/saitoasukakawaii/EONSim-new/commit/c716e00d74503ef34f775f46a1a0b5a974c6a73f) 新增保形的周向、轴向和径向联合细化，三分支弓及含容积核对的[八周期试验](../../tests/verify_nurbs_cycles.cpp)。分支和外弯开口所在壁面固定，其余三侧管壁变形。

## 2026-12-31 | 弓部轴向细化、Q1 行块和固定 RCR 出口

[d58fc682](https://github.com/saitoasukakawaii/EONSim-new/commit/d58fc6828c85d11ef7dfff6381a1d7b528f80890) 在有理体块内按轴插结，同步延拓标量控制量。[36d964f6](https://github.com/saitoasukakawaii/EONSim-new/commit/36d964f6eb86ec8f860bfc0b804b2de3276cd11b) 实现 Q1 分场行乘、固定 NURBS 面的定向通量积分和隐式 RCR 阻抗作用。新增 4 档弓部轴向网格和 1/2/4 进程入口。[复现与限制](CODEX_SESSION_LOG.md)。

## 2026-12-31 | Q1 分块多重网格与完整管腔

[6237d5fd](https://github.com/saitoasukakawaii/EONSim-new/commit/6237d5fdb7ddc1d2143aa14b822b3ed4ab4c3db0) 支持无固体配对的流体 ALE 体块。[7ec28709](https://github.com/saitoasukakawaii/EONSim-new/commit/7ec2870934ea4117637bd03c1778405c467afa93) 在张量逆传递之间加入流体、含共享速度的固体、压力 Schur 和网格四块校正，保留原始 MatShell。新增五个流体体块、四个壁体块的[合成弓算例](../../tests/verify_nurbs_aorta.cpp)。[复现与证据范围](CODEX_SESSION_LOG.md)。

## 2026-12-31 | NURBS 预条件的张量逆传递

[70ecc8a9](https://github.com/saitoasukakawaii/EONSim-new/commit/70ecc8a949dbec893c26b3980e66c02fac4e95ea) 实现有理 Greville 逐轴求逆，[a9de8c55](https://github.com/saitoasukakawaii/EONSim-new/commit/a9de8c559d64ef24196a00f84571ae35ac233a9a) 接入分布式 PETSc。构造 FsiSolver 时选用 `FsiPreconditioner::tensor`。[269a3b4b](https://github.com/saitoasukakawaii/EONSim-new/commit/269a3b4be5d2d270d16f1e6d934bf53dd8b49da4) 复用 #243 的向量 Jacobi 存储，支持不创建 AIJ 的对角缩放。三档独立脉冲管试算保留显式投影的迭代次数，完整 P 的 CSR 与逆因子数组少用 73%–80% 存储。[算例、约束边界与峰值内存](CODEX_SESSION_LOG.md)。

## 2026-12-31 | NURBS 单体 FSI 稀疏预条件

[6f02f735](https://github.com/saitoasukakawaii/EONSim-new/commit/6f02f735dce065d3214186f54e409fd2532eb5ad) 增加 Q1 及 Greville 投影两种可选 P，保留精确矩阵自由 Jv 和默认对角缩放。五项本地 C++ 检查通过，独立四步曲管驱动的迭代和存储见[会话日志](CODEX_SESSION_LOG.md)。原生 PETSc 增加脉冲管及变步长盖板回归，执行状态见 [PR #236](https://github.com/saitoasukakawaii/EONSim-new/pull/236)。

## 2026-12-31 | NURBS 体单元与矩阵自由单体 FSI

474a9634 加入一至三次三维 NURBS、整段局部正向检查、共形 BE/ALE 流固残量、精确方向作用及 PETSc 求解接口。三项本地数值检查通过，[测试和边界](CODEX_SESSION_LOG.md)已记录。入口为 C++ 接口，现有 YAML 路径保持不变。

## 2026-12-28 | FSI 运动初态

[Womersley 与壁面运动](FSI_INITIAL_MOTION.md)支持匹配双域的同相位初始速度、壁面和 ALE 加速度以及检查点签名。4 套网格的 1D 校准、初场、128 核两步试跑已验证。长期周期性留待正式计算完成后检查。

## 2026-12-28 | FSI 多出口 WK3 周期修正

a965223 收录了[1D 末周期初压、WK3 重放、1D 差分响应与检查点修正](FSI_PERIODIC_RCR.md)。服务器专用预应力版本接入同一模块，6 项测试、128 核拒绝过期状态及两组三周期对照已核验。第三周期合计电容储血量漂移减少 83.6%，最大相邻周期流量误差由 4.63% 降至 3.27%。两组都未通过全部判据，保持原有默认行为。

## 2026-12-28 | Tet4 + Prism6 原生 FSI 薄层与合成弓形

Prism6 显式装配共享单元内几何曲率和节点增量。新增[速度块和 ALE 可选代入](FSI_VOLUME_ELEMENTS.md)，保留 PETSc 因子、真残量、完整切线及原积分规则。新增三维散点 Tet4 核心和径向 Prism6 的合成弓形，两步 M5 对串行直接解最大场差 `6.78e-13`。

[圆管对照](../research/data/fsi-prism6/README.md)每组 213,390 自由度，8 进程，四轮配对。薄层与常规组混合/同优化 Tet4 的整步耗时比分别为 0.961 和 0.992。同拓扑与前版相比，混合装配节时 4.3% 和 5.5%，ALE 节时 27.7% 和 33.8%，速度块增加 2.0% 和 1.7%。混合末态逐轮差均为 0。短测接近持平，速度与 ALE 选项可独立切换，保持默认关闭。

## 2026-12-28 | M5 压缩列号与配对耦合交换

新增[两项独立选项](FSI_VOLUME_ELEMENTS.md)。按置换后的 CSR 建本地与远端行块，16 位越界回退，保留原始 FP64 系数。只复用逐位相等的三分量系数，网格到流体全零行块逐代复核。主矩阵、批量乘法和 BIPN 共用图。预条件器四项矩阵作用配成两次交换，启动对照四次独立乘法。

[213,390 自由度圆管对照](../research/data/fsi-spmv/README.md)共 40 次正式四步计算，320 次真残量均达标。Hex8 额外列索引从 96.79 降至 6.41 MB，跨版本配对 SpMV 节时 19.1%，完整步节时 5.3%。同程序开关复测分别节时 18.2% 和 2.4%。两批同预设 Hex8 / Tet4 完整步比分别为 1.215 和 1.204。仍未追平，通信合并单独收益不确定。缺省选项不变。

## 2026-12-28 | Hex8 速度、ALE 与 MatNest 访存

在 `80e77a6` 工作树完成[三项可选优化](FSI_VOLUME_ELEMENTS.md)，包括节点速度块 ILU(0)、网格三个方向共享 ICC(1) 和按次借用叶矩阵系数。首步自检改为同代参考向量复用，保留扩展宽度验证。首步收尾解释了上轮装配增量。

[213,390 未知量圆管](../research/data/fsi-hex8-blocks/README.md)正式验收保留上一版的前三次修正预测和原线性容差。四轮新旧 Hex8 终点全场最大绝对差均为 `1.45e-14`，配对完整步节时 10.3%。相对原参数 Tet4 和同新预设 Tet4，耗时比分别为 1.070 和 1.375。单轮预测试验虽有较快记录，但网格加速度超出跨版本对照线，不作为推荐。只测了单机启动段。

## 2026-12-28 | 等自由度 Hex8 FSI

完成[圆管求解优化](FSI_VOLUME_ELEMENTS.md)。M5 可启用共享列分块乘法、低阶压力近似与直列压力几何半粗化。单独的精确矩阵自由路径采用 Hex8 Q1 张量积及紧凑几何缓存。保留原配置和真残量检查。

[213,390 自由度圆管对照](../research/data/fsi-hex8/README.md)在 8 个本地进程上完成。四轮配对中，优化 Hex8 相对原 Hex8 的完整步耗时比中位数 0.815，相对原 Tet4 为 1.287。严格容差下后者为 1.171。速度尚未持平。常规容差的网格加速度场差超出统一绝对差对照线，收紧线性容差后通过。

## 2026-12-28 | 共形混合体单元单体 FSI

[单体 FSI](FSI_VOLUME_ELEMENTS.md)支持一阶 Tet4、Prism6、Pyramid5 和 Hex8，覆盖三棱柱边界层、纯 Hex8 和四类混合流固域。复用单体 Newton、MPI 分区、COO 与 MatNest。精确方向作用支持积分点缓存与 SIMD，CUDA 可选流体体装配。原生 Tet4 快路径保留。

[固定输入圆管实验](../research/data/fsi-volumes/README.md)在本地 8 rank 完成四轮约 20 万单元和同基础网格对照。四类主组每步装配折算每百万自由度为 1.711 至 2.019 秒。另做 8 对新旧 Tet4，逐对装配耗时比中位数 1.0006。区分单位工作量、整步时间和单机波动，未验证多节点或完整周期。

## 2026-12-19 | FSI 一维初场映射

已实现 [1D 截面到 Tet4 FSI 的离线初场](FSI_INITIALIZATION_1D.md)，提供流固网格导出、入口权重、RCR 电容初压、弱守恒投影与独立截面积分。7 项小测试及两套匹配网格初场复核通过。保留现有求解器启动约束。

## 2026-12-26 | FSI Schur P0

完成 [FSI Schur P0](../../benchmarks/kernels/fsi_server/SCHUR_P0.md) 的固定及自适应联合速度逆、稀疏两阶修正、严格历史深度、VMS 与 SpMV 独立内核。保留 PackSolo 默认行为。

## 2026-12-26 | CUDA-01 双精度求解和单元计算

基于 `00a6d87` 的本地工作树新增 [CUDA 计算路径](CUDA_COMPUTE.md)。可在 CPU PETSc 下显式启用 AIJ CG/FGMRES、Hex Q2/Q3 部分装配和单体 FSI 的 Tet4 流体残差及 16×28 体积分切线。设备路径保留独立原方程验收。CPU 与 CUDA 的 Release 分目录构建，未更改默认后端。

CUDA 实卡验证含 1/2/4 进程弹性 FSI、双进程 CPU 与 GPU 交叉续算、空分区和单进程故障传播。CPU 相关选测 16/16 通过。在单张 RTX 4060 Ti 上，三组配对的整次运行中位时间由 14.98 秒降至 11.56 秒（Tet4 泊松），由 3.74 秒降至 1.96 秒（Q3 Hex）。106,886 自由度 VMS 管道两步统一正交化后，四轮整次运行中位时间分别为 41.57 秒（CPU）、48.88 秒（仅 GPU 装配）、28.81 秒（仅 GPU 求解）和 25.40 秒（两者）。实际运行顺序、峰值和误差见[原始读数](../research/data/cuda-2026-12-26/fsi.csv)。小算例和主机 PC 的开销不可忽略，单卡结果不作为多节点扩展性证明。

## 2026-12-26 | FSI-PackSolo

新增 [PackSolo 对照](../../benchmarks/kernels/fsi_server/PACKSOLO.md)。节点速度逆的有界行和集总及图内残差修正、结构紧凑 ICC 节点折叠、独立 ALE 矩阵去零及双线程整体切线乘法均为显式选项。保留原有 H4、N4 和默认求解路径。 两种大网格结论待单次 Slurm 批次 fsi-pack-00a6d87-1226 的最终归档。

## 2026-12-25 | FSI-BIPN

新增[分块 H4 与柔性 Arnoldi](../../benchmarks/kernels/fsi_server/BIPN.md)，含分块局部配权、二分和三分多方向、按收敛效率选宽、AIJ 与 MatNest 融合乘法、批量重正交化。选项默认关闭。 大网格结论待单次 Slurm 批次 fsi-bipn-00a6d87-1225 汇总。

## 2026-12-26 | 跨算例求解器配置与回归

[配置与回归入口](../../benchmarks/portable/README.md)接入六类线程设置、KSP 基准容差、EW 和低秩参数、物理分块角色、模板绑定和通用投影空间。跨算例单进程与双进程各 36 次，另有 28 次单进程固体复测。数值检查通过。三轮固体耗时告警及七轮结果均已保留，未修改生产默认值。

## 2026-12-25 | FSI 装配与 ICC 分线程实测

新增 [P0 分线程对照](../../benchmarks/kernels/fsi_server/P0.md)，分开设置每进程装配和 ICC 的线程数，提供双线程 ICC 窄层合并及 Arnoldi 实测范数融合。Slurm 2574–2577 通过全部 104 组。三轮独立 200 步中位数以同批次的各网格最快 Opt 为基准。34 万单元 PackSoloVec 从 51.759 降到 46.580 秒，257 万单元 PackSolo 从 371.778 降到 339.856 秒。两者均以 64 个进程、每进程双线程装配和单线程 ICC 最快，通用配置建议 PackSolo。保留原压力、ALE 与结构分解设置及原默认选项。

## 2026-12-25 | Compact H4 分项优化

在当前 N4/SIMD 工作区接入并行物理场验算、分段 SpMV 与 Arnoldi 投影、COO 批次直写、Compact 索引段和 ICC 三角求解。新增操作默认关闭。Release 选测 6 项、Python 49 项和双进程 25 个小算例通过。新旧物理场验算报告一致。[两种网格的对照试验](../../benchmarks/kernels/fsi_server/P0.md)共 80 组，全部通过。按三轮独立 200 步的墙钟中位数选取，34 万单元为已有 Opt 64×1（51.824 秒），257 万单元为已有 Opt 64×2（377.573 秒）。本轮新增配置未刷新这两项最短时间。

## 2026-12-24 | 编译期 SIMD 与弹性 FSI

在 `7951cd7` 的 M5/N4 工作区实现 AUTO、AVX512、AVX2、PORTABLE。新增八路单元作用、M5 行分组与 H4 双行乘法、Arnoldi 分块向量化。双进程弹性 FSI 的跨单元与 M5 两组各做 10 对，输出最大绝对差为零，10 步时间中位数分别变化 +0.03% 和 −0.35%。[试验和限制](../../website/drafts/fsi-simd-isa.md)。

## 2026-12-24 | M0N4 优化和 M5 下三角修复

M0 支持可选固定邻居通信及双线程 ICC 按工作量切分。M5 修正跨秩列的接收置换，复用已写入的解向量，并只扫描发生变化的 Schur 输入。Release 选测 17 项、Python 46 项、局部 RCR 19 组通过。大网格的时间收益以新批次实测为准。见 [N4 对照说明](../../benchmarks/kernels/fsi_server/N4.md)。

## 2026-12-23 | M5 四场 MatNest

基于 7951cd7 及本地 M3、M4，M5 的 A、P 均为 4×4 MatNest，单元直接写入分块 COO。四场的 16 个矩阵块、速度节点逆与压力近似有独立控制。外层融合 SpMV 与 H4 四列乘法使用统一通信图。17 项 Release 选测及 36 项 Python 测试通过，保留原有 AIJ 默认值。见[四场 MatNest 开发记录](../../website/drafts/fsi-matnest-m5.md)。

## 2026-12-23 | 单体 FSI 原生 MatNest

在 7951cd7 基础上新增 M3 和 M4，从单元 COO 直接装配 12 个叶块。速度、压力 Schur、结构和 ALE 可各自更新。1、2、4 秩验证及双秩 RCR 短测通过。默认 AIJ 不变，完整 PC 建立仍需要整体 AIJ。见[原生分块开发记录](../../website/drafts/fsi-native-matnest.md)。

## 2026-12-23 | 非精确 Newton 与嵌套切线

在 #223 上联合 EW-II、H4 和两种 MatNest 转换路径。1、2、4 秩验证通过，5 步小型 RCR 协议回放将 N6 标为探索。生产排名待单次批处理完成后审查。见[开发记录](../../website/drafts/fsi-newton-matnest.md)。

## 2026-12-22 | 固体求解数值审查修复

基于 `85c47ee`，`6bc2a0f` 至 `891bf7c` 完成弧长尺度、刚体约束、材料精度、载荷及时间恢复共十项审查修复。24 项相关 Release CTest 通过，最终支座速度检查另复测 4 项通过。见[会话记录](CODEX_SESSION_LOG.md#2026-12-22--固体求解数值审查修复)。

## 2026-12-23 | 固定块与可变块稀疏算子

[代码 0003114f](https://github.com/saitoasukakawaii/EONSim-new/tree/0003114f576ff3c7d2dfeafb7860df97e52ba9af) 为线性系统和 Newton 校正加入 `-eon_matrix_format csr|bsr|vbr`。默认 CSR，保留原逐项装配、COO、流体 Block COO 和 AIJ 预条件矩阵。三维位移和速度压力节点可分别使用 3 与 4 的固定块，FSI 按约化后的连续自由度划分变块。两种可选算子都额外占用内存，未改变默认求解策略。[PETSc 3.23.7 Release 选测](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/51233301974) 202 项通过，0 失败，0 跳过。[算法与验证](../../website/drafts/bsr-vbr-operators.md)。

## 2026-12-26 | 瓣叶中面穿流和游离缘间隙通量

[571d829](https://github.com/saitoasukakawaii/EONSim-new/commit/571d829589cb54b630b3ce66db675f64cf2b0be6) 加入逐面常数约束和可选稳定化一次牵引，保留 P0 默认值。[c4617bc](https://github.com/saitoasukakawaii/EONSim-new/commit/c4617bc4cf52a68409513193d69173a9e8226a17) 用移动补面单独测量间隙通量，修复近共面裁剪。[7203971](https://github.com/saitoasukakawaii/EONSim-new/commit/72039713c8f48f5c303351a09e5482a83d3a17e9) 提供独立 VTK 核验。两进程、12 分区、两个周期、法向罚系数 300 的三对接触期中面绝对穿流峰值下降 13.92%，步长减半后下降 13.95%。见[复算说明](VALVE.md)和[数据](../research/data/valve/moments/summary.csv)。

## 2026-12-26 | 瓣膜分布式求解与穿流复核

[01c7f11](https://github.com/saitoasukakawaii/EONSim-new/commit/01c7f117743d4fb699b7ea9cc1f0998d16b80a1e) 完成壳曲率耦合、逐面浸入约束和实际交片积分、变步 BDF2、PETSc 分布式装配及 EONSim 分块预条件。独立 `eonsim_valve` 默认走 PETSc。单机 Release 下 9/9 相关 CTest 通过，运行命令、1/2/4 进程对照与适用边界见[复算说明](VALVE.md)和[数值汇总](../research/data/valve/distributed/summary.csv)。24×12 同向剖分悬臂最大误差 0.04527%。固定 VMS 尺度，根部最大平均瓣尖半径在 0.125 减半时变化 0.800%，再减半为 0.191%。四进程 96 帧独立复核中，净穿流峰值 4.21e-11，三对接触时绝对穿流峰值 0.001708。局部密封、壳几何内存分区和大规模性能仍开放。

## 2026-12-26 | 弹性主动脉根部与浸入式瓣叶

[5335fb3](https://github.com/saitoasukakawaii/EONSim-new/commit/5335fb374d90cdae5385b5dfb407a1a231b9a04f) 新增单进程 eonsim_valve，复用 Tet4 ALE 残量 VMS 及实体单元，接入壳、无摩擦接触、移动浸入界面、五种压力驱动算例、六项回归和 VTK。见[入口、度量与局限](VALVE.md)和[会话证据](CODEX_SESSION_LOG.md)。稠密 LU 仅面向小规模，三叶接触不能代替反流量验证。

## 2026-12-26 | 三维线弹性结构拓扑优化

`0984ab5` 接入静力固体、SIMP、体积加权滤波、跨分区转置和 OC 更新。`5fcbb81` 补充独立差分及混合单元验证。[250 单元悬臂梁](../../cases/topopt/README.md)在 45% 体积分数下更新 88 次，柔度降低 68.46%。

## 2026-12-26 | 三维热弹性

单元核 `ef149c7`、分布式求解入口 `089f298` 和非均匀热载荷验证 `59bba32` 已完成。本地 PETSc 3.22.5 Release 的单元、配置与端到端测试均通过。见[三个算例](../../cases/thermoelastic/README.md)和[验证记录](CODEX_SESSION_LOG.md)。

## 2026-12-26 | 三维传热传质联立求解

单元核 `1a893c3`、原生驱动 `362a969` 和方程缩放 `51d1b7a` 支持三维稳态及定步长后向欧拉。已运行混合网格 1、2 进程解析解、守恒、非零 Dirichlet 消元列复用和 FieldSplit 对照。见[运行说明](HEAT_MASS_3D.md)及[验证日志](CODEX_SESSION_LOG.md)。

## 2026-12-26 | 固定网格强制对流传热

`79b8827` 接入 `fluid.heat`、四类三维单元、温度边界条件、SUPG、三种时间格式及联合检查点。1、2 进程温度解析解、热收支、变步长及重启选测通过。见[入口与示例](../../README.md#固定网格流动传热)及[验证记录](../../website/drafts/flow-heat.md)。

## 2026-12-23 | 压力子块独立刷新与分区性能

在 #214 上增加独立压力、结构、ALE 周期，压力增量的同向复核与完整切线消元诊断。200 步采用 64 秩，34 万保留上限 12 为 60.00 s，257 万上限 480 为 472.89 s。局部刷新默认关闭。见[实验报告](../../website/drafts/fsi-selective-schur.md)和[配置说明](../../benchmarks/kernels/fsi_server/selective_schur.md)。

## 2026-12-22 | 压力历史选秩与双域稀疏求解

新增历史载荷加权选秩、按需重训、保留 PC 期间的独立压力参考解、连续列段 SpMV 与紧凑三分量 ICC。34 万 200 步从 61.045 s 降至 60.141 s，257 万从 512.492 s 降至 495.599 s。两网格速度首选保留 H4，不启用低秩校正。主分支 c2c0961 与合并版 db6dc7a 又完成独立的 27 轮验证。34 万均值由 60.847 s 降至 60.327 s，257 万由 516.442 s 降至 495.754 s。见[实验记录](../../website/drafts/fsi-pressure-refresh.md)和[复现说明](../../benchmarks/kernels/fsi_server/README.md)。

## 2026-12-22 | 三维固定网格流体压力校正

从主分支 `c2c0961` 接续独立流体求解。`957a4c9`、`1c5162f` 实现五法，`7a7fc26` 加入外迭代加速，`5869ccc` 修正投影质量。`321d392` 和 `5154235` 补充示例和测试。全耦合保留为默认对照。19 项定向 Release CTest、7 项配置单测累计通过。命令、失败记录及量化误差见[会话日志](CODEX_SESSION_LOG.md)。

## 2026-12-22 | 独立流体审查修复

针对 `735d6a0` 的 15 项发现已逐项处理。`915929f` 检查逐域刚体模态和远原点仿射约束，`54b7c11` 消除 Prism6 重编号引起的求积差异。后续补齐二维通量、纯 Tet4 顶点邻域、事件、统一通道黏度、MPI 诊断、输出回滚、重启签名、ALE 历史导数、切线梯度及极端频率检查。同步主分支 `85c47ee` 后，`bf12493` 通过 27 项 Release 选测和 6 项配置单测。`99e04fd` 通过补充的三角形与四面体积分矩测试。`6bb6cd7` 整理网格与测试模块后，增量选测规划通过，另 7 项定向 CTest 通过，累计 31 个不同 CTest。命令、边界和复现结果见[会话日志](CODEX_SESSION_LOG.md)。

## 2026-12-22 | 三维固体球面弧长法

`9751ec7`、`ed01100`、`87fb821` 加入静力球面弧长、载荷因子增广方程、并行精确切线向量积及 CSV 曲线。StVK 压缩跨过负斜率起点，HGO 末态与同载荷直接解相符。8 项 Release 选测通过。见[算例](../../cases/solid/arc_length.yaml)和[会话记录](CODEX_SESSION_LOG.md#2026-12-22--三维固体球面弧长法)。

## 2026-12-31 | SFVEM 非仿射平衡与压力误差

`0784b4b` 增加仿射参考体力，`c17b133` 在有压力基准的混合求解中输出全域加权均值和去均值压力。`74b7081` 的[非仿射剪切验证](VEM3D.md#仿射体力与非仿射剪切)覆盖两组网格加密、换基准与混合棱柱。

## 2026-12-31 | SFVEM 局部折叠与等容验证

`5e6e2de` 为混合 SFVEM 几何体积增加局部有向扇体积比，`719d23e` 接入可选阈值和并行输出，`63a1123` 增加回退回归与[随动面心等容加密基准](../../benchmarks/vem3d/feasible_trace.md)。见[使用说明](VEM3D.md#闭合边界体积与混合算子通信)。

## 2026-12-31 | SFVEM 几何体积与通信重叠

`9b99baa` 用闭合面扇体积及一、二阶导恢复非仿射状态的压力通量平衡。`7cb8d1d` 新增 `J_boundary` 和[三步截锥算例](../../cases/vem3d/sfvem_boundary_volume.yaml)。`a42100d` 接入独立压力 MatShell 前向通信重叠。[使用说明](VEM3D.md#闭合边界体积与混合算子通信)。

## 2026-12-31 | SFVEM 随动算子 MPI 验证

`6b7eb1b` 为[随动内面 MPI 基准](../../benchmarks/vem3d/normal_action.md#随动法向强扩展)增加完整积分和给定仿射态两种实现，覆盖 1/2/4/8 进程及 12,183,483 未知量。

## 2026-12-31 | SFVEM 随动面法向

`889913c` 增加随动内面运动学及受限压力谱，`7b7a575` 接入完全不可压缩组装、Matrix-Free 和 GAMG。`4e9c038` 解决仿射大转动下极小内面常压误判。[使用说明](VEM3D.md#随动面法向)。

## 2026-12-31 | SFVEM 法向面迹和变形谱

`b843ba0` 实现法向单标量混合装配和标量 GAMG。`542e3a8` 补齐非线性体积导数、小面通量和已知仿射状态下的模态作用。见[使用说明](VEM3D.md#法向富集与加载后的压力谱)。

## 2026-12-31 | SFVEM 内面富集

`eb3efc6` 支持可选内面富集。`a390a8d` 增加[压力秩检查和双材料压力跳跃对照](VEM3D.md#内面富集与压力秩)。[会话记录](CODEX_SESSION_LOG.md#2026-12-31--sfvem-内面富集)。

## 2026-12-31 | SFVEM 联合求解和压力谱

`6c759ee` 新增[用户网格压力谱预检](VEM3D.md#检查自有网格的压力谱)，可用 `--pressure-spectrum` 比较实际边界下的压力核。

`189489d` 接通[独立压力、分块 GAMG 与静力接触](VEM3D.md#联合求解与压力谱)。`3fc4a3f` 增加压力谱正反例。见[会话记录](CODEX_SESSION_LOG.md#2026-12-31--sfvem-联合求解和压力谱)。

## 2026-12-31 | SFVEM 独立压力与接触

`ab90c93` 已接入[完全不可压缩静力、多重网格和接触切线](VEM3D.md#独立压力与完全不可压缩)。见[单元与辅助驱动核验](CODEX_SESSION_LOG.md#2026-12-31--sfvem-独立压力与接触)。

## 2026-12-31 | SFVEM 向量 Jacobi

`2a85883` 为[无接触静力和 Newmark](VEM3D.md#单元压力和矩阵自由算子)接入向量 Jacobi。保留原有组装预条件选项。见[回归记录](CODEX_SESSION_LOG.md#2026-12-31--sfvem-向量-jacobi)。

## 2026-12-31 | 混合 SFVEM 纤维材料

`fc11739` 接入[三种体积律、纤维材料与方向伸长比](VEM3D.md#单元压力和矩阵自由算子)。`d0d53e6` 增加非仿射单元和双层受限拉伸回归。[测试证据](CODEX_SESSION_LOG.md#2026-12-31--混合-sfvem-纤维材料)。

## 2026-12-31 | 自适应混合 SFVEM

`0ccea84` 已接入[逐单元选阶、常压力与精确切线作用](VEM3D.md#无稳定项梯度投影)。P₁–P₆，支持满足星心条件的凹多面体。单元验证及临时 MPI 参考解见[记录](CODEX_SESSION_LOG.md#2026-12-31--自适应混合-sfvem)。

## 2026-12-31 | 三维固体 SFVEM

[无稳定项三维 VEM](VEM3D.md#无稳定项梯度投影) 已随 #237 合入 `14b8d5b`。顶点位移不变，新增二次梯度投影、逐单元秩检查和积分点最小 J。扭转与纤维层在 PETSc 3.23.7 Release 通过。`9f1b66f` 补充非仿射超弹性及空分区错误传播测试。见[验证记录](CODEX_SESSION_LOG.md#2026-12-31--三维固体-sfvem)。

## 2026-12-31 | 三维 VEM 分区材料

`1ee48b3` 接入全部 13 种固体本构，`d83b849` 支持按单元分配材料、集总质量以及本地材料表和 VTU 编号，`0460aa9` 增加纤维受限拉伸和异质双体接触检查。单元差分及小型 MPI 分区和约化解核对通过。PR #237 的 PETSc 3.23.7 Release 选测 7 项通过。见[输入](VEM3D.md)与[证据](CODEX_SESSION_LOG.md#2026-12-31--三维-vem-分区材料)。

## 2026-12-22 | 三维 VEM 摩擦接触与并行验证

`61d85bc`、`b483075` 支持平面或一对预选外表面的库仑摩擦、双体接触和自接触。单机 5 项三维 VEM 选测及新增双体超弹性碰撞核对通过。百万自由度组从单进程的 70.97 s 变为 4 进程的 111.62 s，加速比 0.64，效率 15.9%。尚未实测多节点。见[手册](VEM3D.md)和[扩展测试](VEM3D_SCALING.md)。

## 2026-12-22 | 三维多面体固体 VEM

以主线 `85c47ee` 为基线，`3022e3c` 新增与固体 FEM 并列的 `eonsim-vem3d`。已核对凸多面体投影、三种超弹性本构、隐式动力学、无摩擦罚接触和本地 1/2/4 进程装配。见[手册](VEM3D.md)和[验证记录](CODEX_SESSION_LOG.md#2026-12-22--三维多面体固体-vem)。

## 2026-12-22 | 分域观测、启动曲线和步长截断

`b013eb8` 修复终点及事件截断误差，`2a75a7f` 加入 `-fluid_domain_report`，可结合接受步历史区分复用边界标签的腔体。`3826505` 只规约实际出现的域与启动时间组合。1024 个独立启动时间的单进程算前检查，峰值 RSS 中位数由 132.1 MiB 降到 52.2 MiB。`1bf4d0d` 阻止固体位移行误用压力基准。[验证记录](CODEX_SESSION_LOG.md#2026-12-22--流体分域报告与终点检查)覆盖 16 项不同的 Release 选测和 4 进程输出对照。

## 2026-12-22 | 多个独立流体域

`2ec34b2` 和 `a32456d` 按共享节点划分连通域，逐域校验通量、定标压力并修正反力。支持带标签的独立三维流体，开口域的压力保持不变。检查报告增加域数和封闭域数。单机双腔算例在 1、2、4 进程下的最大节点压力误差均低于 3.17e−11。见[验证记录](CODEX_SESSION_LOG.md#2026-12-22--独立流体多域验证)。

## 2026-12-22 | 独立流体算前检查与小流量守恒

`64e58f4`、`a2c4270` 为三维固定网格流体接入 [原生检查](../schema/README.md#独立三维流体)，复用通道约束，修正小流量边界相容性和 Tet4 常量梯度。单机 Release 覆盖 11 个不同的 CTest 及 6 个 Schema 单测。[实测和适用范围](CODEX_SESSION_LOG.md#2026-12-22--流体边界与均匀流)。

## 2026-12-22 | 独立固体分级加载与随动压力

在 #216 合入的 `a64af82` 上，`e6b9bc5` 和 `3b15166` 完成比例加载回退、当前面压力、四类体单元的精确切线向量积和末态单元场。17 项 Release 选测通过。见[运行入口](../../README.md#独立固体求解与应力输出)和[验证记录](CODEX_SESSION_LOG.md#2026-12-22--独立固体分级加载与随动压力)。

## 2026-12-22 | 一阶多边形虚拟元

`a7f3f45` 和 `c2781c2` 新增 [eonsim-vem](../../cases/vem/README.md)，支持二维静态泊松、平面应力与应变、单向稳态热弹性。两个 Release CTest 和六个外部网格算例通过，修正前后证据分列。当前限单进程。这条路径不改变现有 FEM/FSI 的模型和默认配置。[实测与复现](../research/data/vem-01/README.md)。

## 2026-12-22 | 三维被动固体材料

`b6371f6`、`a09ed5b`、`3647726` 接入两种 StVK、Mooney–Rivlin、两种 HGO、Guccione 和两种 HO。独立固体、分区与弹性 FSI 共用输入。九项不同的 Release 选测通过，包含 HGO 分区重启和两进程 HGO-ma FSI。HO 的平滑导数与 svFSI 原版有差异。见[材料表](../../README.md#三维固体材料)和[验证记录](CODEX_SESSION_LOG.md#2026-12-22--三维被动固体材料)。

## 2026-12-22 | 自适应阻抗和多向量界面校正

新增按区域与方向有界拟合、快照谱、冻结多列压力校正、压力载荷历史和独立参考解验证。156 轮独立百步计算中，34 万网格沿用固定倍率 0.04 和复用 12，均值 32.647 s。257 万网格采用 H4、三分区法切向 20% 混合和复用 240，均值 274.082 s。固定 0.1 和复用 48 为 274.379 s。保持原默认值。见[完整记录](../../website/drafts/fsi-adaptive-trace.md)和[复现说明](../../benchmarks/kernels/fsi_server/README.md)。

## 2026-12-21 | FSI 分层计时、结构求解与界面响应

在 `4a5c608`、`5a1ecaa` 加入 ALE 层诊断、三角分块、切线复用、紧凑传递、界面阻抗与秩一校正。`ae62a31` 增加结构独立基准。53 轮百步对照中，关闭跟踪的三轮均值在 34 万由 34.621 s 降到 32.614 s，在 257 万由 341.533 s 降到 280.770 s。推荐使用分区对应的 `34-interface.opts` 和 `257-interface.opts`。见[完整记录](../../website/drafts/fsi-ale-interface.md)和[复现说明](../../benchmarks/kernels/fsi_server/README.md)。

## 2026-12-21 | 外层操作计时、分块 Arnoldi 与整体切线乘法

在 `2202b96` 至 `ac71122` 中新增嵌套外层计时、SIMD 分块基、当前切线打包、单归约与多步灵活 GMRES、自适应重启及 NUMA 试验。新路径均显式启用。单节点 60 轮百步计算中，关闭跟踪后两套网格均选择分块单步和打包 SpMV。34 万整体均值从 36.470 s 降到 34.651 s，257 万从 345.275 s 降到 338.602 s，采样峰值分别增加约 0.105 和 1.108 GiB。见[实测报告](../../website/drafts/fsi-outer-arnoldi.md)与[复现说明](../../benchmarks/kernels/fsi_server/README.md)。

## 2026-12-21 | FSI 的通信、批量投影与子块成本

在 `8042795` 和 `0e08db9` 接入 PIPEFGMRES、H4 合并归约与四列乘法、稀疏 ALE 耦合和局部 ICC 层调度。新增开关默认关闭。两种网格的最快百步均值分别从 38.19 s 降至 36.60 s、从 375.49 s 降至 346.34 s。保留普通 FGMRES 和单线程 ICC。复现配置位于 `benchmarks/kernels/fsi_server/{34,257}-ca.opts`，详见[本轮数据](../../website/drafts/fsi-communication-kernels.md)。

## 2026-12-21 | FSI 子块 GCRO-DR 与冻结谐 Ritz 校正

在 `183040a` 为结构和 ALE 增加独立的多步内解配置、谐 Ritz 采样、GCRO-DR 训练与冻结融合校正。新增选项默认关闭。完成 79 组筛选与 16 组百步实测。两种规模最快的实测方案均保留 H4 与 PREONLY 子块，34 万和 257 万单元各两轮平均为 37.99 s 和 373.91 s。见[完整对照](../../website/drafts/fsi-inner-recycling.md)。

## 2026-12-21 | 批量历史投影、紧凑数据传递和局部 ICC

在 `e6110b1` 实现可选的两遍正交与小型回代、紧凑下三角耦合及带数值探针的三行 ICC 内核。[FSI 分块与回收试验](../../website/drafts/fsi-block-krylov-costs.md)给出六组同分区百步数据。34 万、64 进程从 45.40 s 降至 37.98 s，257 万、128 进程从 478.78 s 降至 375.95 s。保留原默认值，用运行参数显式选择。

## 2026-12-21 | 服务器双域 FSI 的四轮优化与联合计时

在 `74fae60` 完成服务器两套 FSI 物理输入及四轮优化的移植。[双域 FSI 百步试验](../../website/drafts/fsi-server-krylov-100-steps.md)比较 336,428 与 2,575,978 个四面体，分别使用 32、64 及 128 个物理核。34 万在 64 进程下从 49.36 秒降至 44.82 秒，257 万在 128 进程下从 503.28 秒降至 465.19 秒。预条件器数值刷新后保留历史仍需显式启用。分区变化、时间窗口及内存采样限制见试验记录。

## 2026-12-20 | 流体装配内存与 FSI 三角求解、多进程长时程对照

以 `a35bbcb` 为基线，`1230582` 实现单进程固定流体 SeqAIJ 行内序号、弹性结构块 ASM(1) 和可调的当前 Jacobian 历史投影。默认开关不变。十万到近百万单元的 16 次同机运行共 512 个接受步、912 次线性修正。998,250 单元流体峰值 RSS 下降 21.4%。954,087 单元 FSI 四进程新旧耗时比为 973.34 / 3907.29，优化版单进程到四进程的固定 CPU 预算加速比为 1.50×。详细误差、额外内存和适用条件见[32 步长时程试验草稿](../../website/drafts/flow-memory-fsi-parallel-long.md)。

## 2026-12-20 | 流体与 FSI 大网格迭代预条件器和装配

在 `2344c65` 实现了可选的局部 ILU 与压力 GAMG、按 Newton 次序验证的 Krylov 预测、流体并行求值和 SIMD 累加、共形 FSI 连续段 COO。对照基线为 `63f524c`。近百万单元流体与双域 FSI 的单机两步加速比分别为 2.79× 和 4.45×。近百万流体峰值 RSS 增长，保留 64 MiB 默认缓存预算。验证及范围见[大网格试验草稿](../../website/drafts/flow-fsi-krylov-assembly-scale.md)。

## 2026-12-20 | 流体矩阵写入、LU 复用与 ALE 解析切线

本地实现 `5dad8e9`，旧版 `83c00e1`。多步瞬态固定流体按预算自动压缩 COO，固定稳定化 Tet4 自动走解析 ALE，整体 LU 预条件器复用按需添加 `-nonlinear_lu_reuse`。38 个关联测试通过。加密后的流体与双域 FSI 相对旧版直接法整体加速比为 3.48× 和 2.76×。详见[大网格对照草稿](../../website/drafts/lu-reuse-fluid-blocks-ale-tangent.md)和[会话记录](CODEX_SESSION_LOG.md)。

## 2026-12-20 | SOLVER-PHASES 流体和 FSI 分阶段日志

本地实现 `cbb738e` 提供按步采样和全步归档、阶段与进程耗时、非线性收敛、长步进度提示以及 FSI 物理量。三个单进程算例的解文件与 `b640c35` 一致，37 项 CTest 通过。详见[使用说明](../../README.md#求解日志)、[计时对照草稿](../../website/drafts/solver-phase-profiling.md)与[测试记录](CODEX_SESSION_LOG.md)。

## 2026-12-20 | SOLVER-CONSOLE 日志与线程默认值复查

本地 `ca441bc` 优化简表采样、ALE 诊断和求解成功标记。`afb5f21` 让 OpenMP 的缺省线程数与应用声明一致。六类算例的最终 VTU 和双进程 ALE 重启结果与显式单线程基线一致。详见[求解日志](../../README.md#求解日志)和[回归记录](CODEX_SESSION_LOG.md)。

## 2026-12-19 | SOLVER-CONSOLE 求解日志

本地提交 `0fded33` 为交互终端增加简表。重定向和 MPI 作业默认保留键值记录，`-log_format table -log_interval N` 可显式启用按步采样。缩步、重启和求解失败已在本地 Release 环境检查。[使用说明](../../README.md#求解日志) · [验证记录](CODEX_SESSION_LOG.md)

## 2026-12-19 | Isolated svFSI grad-div coefficient

The opt-in `fsi.svfsi_grad_div` replaces the grad-div coefficient alone for `regular_tet` on monolithic Tet4. The independent single-cell test checks the pressure columns, on/off residual difference, three directional sensitivities and rejection of unsupported partial assembly.

## 2026-12-19 | Pressure row provenance

The explicit PETSc option `-pc_plan_pressure_trace PREFIX` writes per-rank pressure row provenance for the current split. Missing interface labels use the same sentinel (2) as the solid candidates. No files are written by default.

## 2026-12-19 | Frozen pressure ownership replay

Registered the pressure RAS diagnostic from `a35ae1f` as a CTest with 1, 2 and 4 ranks. Three locked Release checks passed against independent tridiagonal solves for eight synthetic snapshots each. The online solver is unchanged.
## 2026-12-19 | Fluid and FSI kernels

Local source `cfa8fcc` against `cf243c0` reuses fixed maps, vectorizes flow tangents, specializes affine FSI velocity columns and reduces CPU AIJ monitoring cost. The [Release comparison](FLOW_FSI_PERFORMANCE.md) covers 33 passing selected tests and 432 measured solves across the main study, a Tet4 repeat and a vectorization control. At fixed direct solver settings the three mapped flow cases took 16.2%–23.1% less time overall. FSI medians fell 1.6%–12.9%. Tet4 flow gave inconsistent total timings. The largest direct field difference was 1.78e-15.

## 2026-12-19 | FE specialization P0 and P1

Local source `0d7f51e` on `34c2907` specializes scalar volume, trace and tensor work and separates fluid and ALE residual callbacks from tangent evaluation. The [Release study](FE_SPECIALIZATION.md) records 31 distinct selected checks, a 14-test follow-up and 16 measured pairs on each of eight cases. VTU output matched byte for byte in all eight uninstrumented comparisons and a separate ALE case. Mixed first-order scalar solve time fell 36.48%. Pure Tet4 and Hex8 flow solve medians rose 2.14% and 1.90%.

## 2026-12-18 | VOLUME-FE

Local source `86b0939` adds native Tet4/Pyramid5/Prism6/Hex8 cell batches and Tri3/Quad4 traces for independent mechanics and prescribed ALE. The Poisson and degree-one scalar3d paths preserve all four volume shapes. The new examples use the same 133-cell mesh for four equations. Monolithic FSI retains Tet4 physics. [Verification and commands](VOLUME_FE.md) cover 46 selected PETSc 3.23.7 Release tests, 105 Linux Python checks, mixed refinement and paired measurements against 4c6ad91. No full suite or cluster qualification.

## 2026-12-18 | HEX8-01

4c6ad91 adds native Hex8 and Quad4 traction integration to standalone fluid and solid paths. Five new tests and eleven targeted regressions passed under locked PETSc 3.23.7 Release. Hex8 MPI comparisons cover 1 and 2 ranks. The finest straight-pipe flow rate differs from the analytic circular result by 0.868%. See [examples and reproduction](HEX8_MECHANICS.md).

## 2026-12-16 | Compact structural correction and reference reuse

7033ee1 adds an optional compact packed correction, compensated local moments, explicit local Cholesky and PETSc event timings. Direct comparison and non-symmetric coarse identities passed on 1, 2 and 4 ranks. See [the measured example](../../website/drafts/closed-schwarz-levels.md).

## 2026-12-16 | Endpoint RCR, residual VMS and verified Krylov corrections

de0e452 adds opt-in fixed-port endpoint RCR and residual Tet4 VMS, a fixed Schwarz base for bounded balanced correction, and explicit verification for additional PETSc Krylov drivers. Existing defaults remain. See [implementation and evidence](../../website/drafts/endpoint-rcr-vms-and-schwarz.md).

## 2026-12-16 | Structural solve scaling and FSI boundaries

4547330 added an optional three-component Robin exterior support. b33aedc separates RCR backflow from prescribed pressure loads. PETSc 3.23.7 solid and FSI element tests, 1/2/4-rank tube support tests and six schema checks passed. In the private ten-step test, two-layer ASM with local LU reduced median 128-rank wall time from 28.77 s to 17.13 s at fixed physics. See [the benchmark draft](../../website/drafts/structural-scaling-and-outlet-backflow.md).

## 2026-12-16 | Nested FieldSplit reuse confirmed

2450c4a relays the current PC reuse flag before applying the nested FieldSplit. A retained shell skips its setup callback. Both HPDDM configurations went from 33 to 9 spectral solves at 24 requested reuses in a 32-rank short transient. More outer iterations accompanied lower overall cost. No change to solver tolerances or defaults.

## 2026-12-16 | Interface pressure feedback and structural HPDDM

8dab2ac reuses the nodal velocity backsolve product. The optional nodal_trace path reduces the pressure operator and load together, using the private FieldSplit RHS. Structural HPDDM works as a selectable leaf or direct balanced base in the implementation. Linkage and dense identities passed. Distributed application, spectral setup and performance remain unverified. Default options and accuracy gates are unchanged.

## 2026-12-16 | Bounded balanced solid preconditioner

7acdc70 adds -pc_plan_solid_modes balanced to the physics recipe. A bounded block error space augments the constrained rigid basis. A direct composition and a packed fixed-linear variant share the same Galerkin solve. The default recipe is unchanged. Independent algebra and incremental linkage passed. FGMRES effects remain unmeasured.

## 2026-12-16 | Factored solid tangents, fluid fluxes and nodal Schur setup

4f5d3a7 contracts the Tet4 solid Hessian after projecting shape gradients, shares the integrated fluid test flux and eliminates only live columns in each pivoted nodal inverse. The separate balanced projection prototype checks the packed moment formula. Local algebra checks passed. Distributed convergence and timing remain unmeasured.

## 2026-12-15 | Tube launcher and script inventory

a9c160a restores MPI seed receipts, aligned solver budgets and Linux cleanup confined to the launched session. 876ffc6 and 14d50b1 register the recovered tools while keeping historical imports.

## 2026-12-15 | Compensated restart clock

197fc91 retains v3 clock dimensions and adds an optional scalar correction. Native restart restores it after rank agreement. Legacy and neutral input default to zero.

## FSI | 2026-12-15 | Coarse conditioning

Reject poorly conditioned adjoint pressure generations before reuse.
Release PETSc 3.23.7 f3a3057, 1337 `mpirun -np N ./verify_pc_plan` (N=1,2,4), 1338 residual and field gates passed.

## FSI | 2026-12-15 | Adjoint pressure projection

Opt-in real pressure transpose columns and fused moments passed 1/2/4 ranks. Keep default explicit.
Release PETSc 3.23.7, c8af325, job 1329 `mpirun -np N ./verify_pc_plan` (N=1,2,4), job 1330 four ranks 308/238/243, independent residuals and fields passed.

## 2026-12-15 | Velocity block metadata

788fc92 ports opt-in -schur_pc -schur_velocity_block3 for standalone Tet4/P1 velocity triples. Default ordering and the original operator stay unchanged.

## FSI | 2026-12-14 | Volume-model pressure audit

The independent volume-model Tet4 pressure audit now returns nodal continuity
and PSPG vectors plus instantaneous divergence and mesh volume rates.

## FSI | 2026-12-14 | Pressure owner projection

The physics nodal_correction path supports opt-in pressure owner indicators
and ASM enrichment. The four-rank 1027-row test went from 308 to 239
outer iterations at unchanged overlap. Keep both switches disabled by
default. The single-rank test did more pressure solves despite fewer iterations.

## FSI · 2026-12-14 · Rigid RAS workspace

Rigid RAS now accepts an opt-in -solid_ras_retain_vectors true. Only temporary
Vec storage lives with the shell. Direction filtering, projections and coarse
factorization still run on each setup. In a four-step 1027-row regression the
per-rank direction workspace took 25 creations instead of 200. Keep it off by
default. No throughput qualification.

## 2026-12-15 | Transient fluid diagnostics

From 5d86e3f, b6653f6 adds optional transient stabilization time and checkpoint cadence. fd6ed81 connects the existing adaptive PC to the fluid time map. 28ed42c restores phase and field comparison tools.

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

Source follow-up: Huang metric MMPDE, distributed Tet4, Q2/Q3 curved Hex target optimization with closed-cube Jacobian certificate, opt-in monolithic weighted/tensor ALE, distributed MSH2 CLI. Actual Release and cross-repo tests remain pending. No production acceptance claimed.

Core baseline Release passed (49095643893); real EONMesh backend integration passed (49096828950), EONMesh PR #1 merged. Advanced core selector run 49096763433 failed on coverage rules, repaired in this alignment. Latest combined revision still requires its own numerical receipt.

Core Release run 49120036260 passed 151 selected numerical contracts (zero failures/skips), including all seven meshopt contracts, and generated receipt 16679967598. Align with current main f97f397 without replacing unrelated PC/FSI work; combined revision requires its own CI.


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

交付分块计数、单因素预登记、壁项能量核验、独立回代和显式结构 LU 修复。 [PC-01～18](FSI_PC_8W.md)

## PC-II D · ALE 阶段几何

84ecad4f 在 1120 对 204705 个四面体与 38214 条压力行复核 B80 瞬时关系。末态体积导数与面通量差峰值 3.60e−20。跨时间步质量预算仍待独立审查。

## FSI Block PC 初始记录 · 2026-12-13

节点 Schur 分阶段事件、嵌套调用栈、单因素校验和 M94 能量导数负对照已开发，服务器验证待站点预算。 [PC-01～18](FSI_PC_8W.md)

## STABILIZE-01～08 · 2026-12-13

已完成求解器、弱式、连续计时核验和持久恢复改动。B80 行门槛仍 FAIL，CI 规则单独人工审查。[验收记录](STABILIZE_01_08.md)

## FSI-QUAL-04～11 · 2026-12-13

恢复官方 862～865 原件。四臂全部 80 步的新增质量、累计界面功和历史 R 四步阶段能量已有离线结果。正式质量门槛仍未登记，历史 FAIL 保留。[分项结论](FSI_QUAL_04_11_SUMMARY.md)

## FSI DEV-04～12 · 2026-12-12

6a890cd 和 20453f1 检查端口、投影及分场规约返回值。独立几何、材料切线、恢复轨迹及方向装配验证见[决策表](FSI_DEV_12.md)。默认物理模型、收敛门槛和预条件策略不变。

## ASYNC-19～22 与 FSI-QUAL-04 · 2026-12-12

已上传受限诊断、原始弱式分片和接受步索引。原线程双轮 0/2，四臂资格仍阻断。 [技术记录](../development/ASYNC_19_22_FSI_QUAL_04.md)

## ASYNC-18 · 946 核账 · 2026-12-12

946 无模型通知已投递，原会话恢复被拒绝，双轮验收 BLOCKED（0/2）。 [现场交接](ASYNC_18_946.md)

## ASYNC-13～18 · 2026-12-12

已实现按原会话 UUID 和父轮绑定的 SFTP 事件验真、持久化去重和 app-server 接口。944 首步功率比较通过，真实两轮自动接续待证。[验收和恢复](ASYNC_13_18.md)

## FSI-AUTO 接续 · 2026-12-12

941 经服务器重查后仅验收配置生效。6b85831b 实现首步功率取证和单臂外部核验，Linux 与 Windows 各 28 项规划测试通过。[阶段记录](FSI_AUTO_01_12.md)

## FSI-AUTO-01～12 · 2026-12-12

已完成现场数组 938、Release 940、restart 探针 941 和原件重读。两批均已终结，配置 PASS 不能放行生产。四组严格复用和新增正式计时 BLOCKED。[核验矩阵、性能与现场收据](FSI_AUTO_01_12.md)

## ASYNC-01～12 · 2026-12-11

已从 f56e065 接续，先推送实现后审核。a774e30 具备资源规划、数组提交、数值放行、恢复、证据交接和可选 Codex 消费者。42 项工作流测试通过，真实 Slurm 和实际模型唤醒未运行。[说明与实测](ASYNC_01_12.md) · [PR #118](https://github.com/saitoasukakawaii/EONSim-new/pull/118)

## REFINE-01～15 · 2026-12-11

基于 e422e6d，已分批推送 FSI 时间步、PC 模块、标量驱动与会话、METIS 多候选和 MPI/I/O 改动。首轮检查点 df97d7d，PR #117 交叉审查修复 d9403c9。36 项不同的 Release CTest 与 84 项 Python 检查分批通过。[实现与选测](REFINE_01_15.md)

## FSI OPT-09～13 · 2026-12-08

接续 #111，已上传分段计时、批量 Krylov 投影、聚合补空间谱富集、nHK/M94 与 ALE/回流矩阵无关切线及自适应 PC 间隔采样。原生单元、单节点 MPI 和官方管道的独立证据见[实现与验收](FSI_OPT_09_13.md)。

## FSI OPT-01～08 · 2026-12-08

接续 PR #110，已推送结构预条件、粗网格通信、时间步工作区、精确 Jv、移动端口、时间映射、分区准备和快照提取的生产改动。基线 0a8adf1。分项提交、实测耗时、数值对照和验证范围见[开发记录](FSI_OPT_01_08.md)。


## FSI-VAL-01 · 官方 ALE pipe_3D 固定步长验证

历史作业 796 的 80 步终点已由原件确认。本轮在独立算例中加入官方壁域与内部网格的 generalized-alpha 时间映射。比较从首步的壁位移与速度关系出发，延伸到六个物理场的共同时间端点。[本轮数值结果](FSI_VALIDATION_01_RESULTS.md)

## FEM-GEN-14 至 22 · 2026-12-08

接续 GEN13 的 PR #109 已上传时变 Robin、不同阶 Stokes、通用支撑图与采样、Hex/Prism、固定及移动非匹配界面、高阶张量求解和 schema/inspect。PETSc 3.23.7 Release 的 25 项新增路径集成检查通过，增量选测执行 10 组 Python 共 107 项。G2、G3、G4、G6、G7、G8 的输入与实测范围见[逐项验收](FEM_GEN_14_22.md)，每次运行均区分本地证据和 Actions 收据。远端最终状态见 [PR #109](https://github.com/saitoasukakawaii/EONSim-new/pull/109)。

## FEM-GEN-13 · 规定时程的非负反应算子 · 2026-12-07

状态：**review（实现及源码验证完成，最终文档检查和合并见 PR #108）**。从已合并 GEN12 的 `main@2057ba9ba775d8756970782d41e59980de8608b8` 接续；生产先上传 `a19a2a576829cf93c729ac572ad7587c52280922`，原测试为 `90365ad85baab0ebf9d0dd77221bd5356406906b`，独立衰减补充为 `8be34057b8945bf4cdd4f828b8d2a09d2d7c992a`。用户已授权先上传代码、最后合并，不增加确认步骤。

`r(x,y,t)=(r0+gx*x+gy*y)*S(t)` 支持严格非负连续分段线性表、独立区域覆盖、内部节点事件及末值保持。矩阵/MMS/诊断使用共同 stage 有效系数，容量历史语义保持；稳态零空间依据实际 t=0 分布反应；闭单元乘积溢出共同失败；完整未来表和未使用默认进入新恢复域，无表旧路径保持。

原 [source CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47832196145) 实跑 111 Release CTest 与 74 Python 全部通过，0 数值失败/跳过/超时/复用；恢复 gate 完整 79 记录/96 命令通过。独立补测 Q1/MPI2 的三格式均匀衰减 3 场景/6 命令/27 步首次通过，场/率对标量递推最大差 `2.3714363805993344e-13`。补充 [CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47835241332) 完整通过新版数值 gate 的 12 场景/24 命令和 9 项 Python，另 110 CTest 保留原 run 来源。原 159 catalog/183 rules 全部保留，现 161 catalog/188 rules；没有放宽容差或运行默认全量。

[输入说明](FEM_GEN_13_TIME_REACTION.md) · [验证索引](../research/data/fem-gen-13/README.md) · [会话记录](FEM_GEN_13_SESSION.md) · [未发布草稿](../../website/drafts/time-dependent-reaction-stage-and-decay.md)。最终文档 head 独立检查网站和数值收据复用，再锁定 SHA squash；合并事实不提前回填。本阶段不扩展时变 K/c/Robin、非线性反应、新空间或性能资格。

## FEM-GEN-12 · 分段线性时序载荷 · 2026-12-07

状态：**done（PR #107 已合入 main）**。[PR #107](https://github.com/saitoasukakawaii/EONSim-new/pull/107) 已于北京时间 2026-12-07 20:57:57 合入 `2057ba9ba775d8756970782d41e59980de8608b8`，tree 为 `705a4fbb311e2be29e09e8fa9da8490242695167`。下文保留当时的开发与验收记录，本轮不重复执行。基线为 GEN11 合并 `008b580de52b711be246fd3cde7d1e78743e5f8e`；分支 `codex/fem-gen-12-time-series`，交付跟踪 [PR #107](https://github.com/saitoasukakawaii/EONSim-new/pull/107)。按用户要求先上传生产 [e369ad53](https://github.com/saitoasukakawaii/EONSim-new/commit/e369ad53b25b17967d00f0a3b9ca6999e37da7ea)，再上传测试/示例/选测 [15dea3e9](https://github.com/saitoasukakawaii/EONSim-new/commit/15dea3e93bb9ab286ad62056c371a2c5521a52a3)；两个远端 tree 均与本地对应 tree 一致。

现有 P1/Q1、相容 mixed 和直边 P2 的 source、source_regions、initial 与 D/N/Robin value 支持 `P(x,y)*T(t)`，T 为从零开始的连续分段线性表，末节点之后保持末值；`rate` 与表互斥。配置载荷 knots 自动并入既有 events，初值只取 t=0；自然载荷 stage、Dirichlet endpoint、事件后 BE 历史重启沿用。表以不可变共享对象避免按 cell 深复制，新签名完整包含未来节点、未使用默认和所有材料/边界；无表保留历史算术和域。

锁定 PETSc 3.23.7 Release 构建、2 项不同 CTest、45 项不同 Python 检查通过。新数值首次完整通过 **10 场景/20 命令**：1,705 个主场/率比较最大差 `4.266740738501085e-09`（P2 原门槛 `2e-8`，P1/Q1 原门槛 `2e-9`），362 个诊断值最大差 `1.6358026044827056e-12`，99 个 MPI1/2 比较最大差 `1.1102230246251565e-15`。新增恢复 gate 首次完整通过 **106 记录/122 命令**，含 6 次恢复、100 次预期拒绝及 2 条单 rank 故障归因记录，所有恢复差为零。原检查点/输出/分区保持。

实际 GEN11 两代表族 Q1/alpha 与 P2/BDF2 的无表双向兼容另有 22 命令（14 EONSim、8 h5dump）、4 次恢复；430 快照值、172 末场值、220 历史值与 20 对 HDF5 dataset 共 132 值全部零差。真实 mixed 示例为 16 Tri3+8 Quad4、25 点、MPI2，9 个接受步；225 个场值比较最大差 `3.0824232055692846e-11`。终时储量实测 `2.1941111111111136` 对独立离散 `2.1941111111111105`；连续积分 `2.165` 的差明确归时间离散，不称连续精确解。

首次 C++ 极值断言过严和选测预期集合未扩展的失败已保留；修正测试后通过，生产实现及 FE 容差未变。159 项 inventory/catalog 一致，156 个旧 catalog 与 178 条旧规则全部保留。未运行 Debug、旧 PETSc、本地全量、性能或多节点验证。完整来源、实际命令、结构化结果和限制见 [验证档案](../research/data/fem-gen-12/validation.json)、[输入说明](SCALAR_2D.md#连续分段线性时序载荷fem-gen-12)和[未发布算法草稿](../../website/drafts/tabulated-loads-and-time-events.md)。源码 [run 47819882194](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47819882194) 实际通过 **109/109 项 Release CTest、73/73 项 Python**，0 数值失败/跳过/超时/历史复用。plan/summary/inventory/JUnit/dashboard/receipt 六路 109 项集合一致，实际 checkout `ea9c6c9b0d422a035d3b1928945d8faf80688bf7` 与源码/测试同树，三个 artifact ZIP 的大小/SHA256 均核对。新 gate 在远端完整通过 10 场景/20 命令与 106 记录/122 命令。最终文档的四项必需检查、真实网站构建/草稿隔离和锁定 SHA 合并，以 PR #107 实时状态为准；本段记录写于合并前。

本轮同时补档 GEN11 原文档、必要数值证据与知识草稿，并依据真实 PR 状态将 GEN10/11 标为已合并。GEN11 历史失败、补测和源码 CI 保留原来源，没有计作本轮新执行。公开归档只含结构化本地结果和公开 CI 证据，移除私有根路径，完整本地 stdout 留存本地。GEN12 仅扩展已知连续载荷时程；时变材料、跳跃/周期表、新空间和通用表达式仍未实现。

## FEM-GEN-11 · 分区域显式体源与分层发热 · 2026-12-07

状态：**done（PR #106 源码已合入 main；本轮补档原文档与证据）**。[PR #106](https://github.com/saitoasukakawaii/EONSim-new/pull/106) 已于北京时间 2026-12-07 20:12:38 合入 `008b580de52b711be246fd3cde7d1e78743e5f8e`，合并 tree `77562c0d44d6ae5109869e72a135c3c464631e9c` 与源码/测试 head 相同。 原源码 CI 与本地失败/补测记录照实保留，本轮未重跑历史检查。本轮从已合并 GEN10 的 `main@9430d775ef4d498e978cc92cd995fdf26064b7fe` 接续，起始无开放 PR；分支为 `codex/fem-gen-11-regional-source`。按用户要求优先上传生产实现 [19b679f4](https://github.com/saitoasukakawaii/EONSim-new/commit/19b679f44976520397b4040b26775b02dfabd93f)，远端 tree `03430d704eff705d849edcee577183786c49db5c` 与本地生产 tree 相同。随后上传测试/示例/选测为 [4dabe326](https://github.com/saitoasukakawaii/EONSim-new/commit/4dabe326d902c11a42710c30e3f51e9f3773c862)，最终源码/测试 tree 为 `77562c0d44d6ae5109869e72a135c3c464631e9c`。原文档未进入 #106；本次 [PR #107](https://github.com/saitoasukakawaii/EONSim-new/pull/107) 补档，并独立执行文档网站检查。

本切片为现有 P1/Q1、相容混合网格和直边 P2 增加 `source_regions`。每个二维物理区域可覆盖独立的有限常量或六/十项多项式与 rate，未覆盖单元回退 `source`；源映射与 K/c/r 映射独立。共同 stage、自然边界、矩阵、零空间和历史语义保持，P1/Q1 的源积分诊断也使用实际单元源。非空映射采用最高优先级完整配置身份，缺省或空映射保持 GEN10 及更早域；MMS 只要配置中出现该键就拒绝，包括空 map。

六个生产文件的独立静态审查未发现阻塞问题，`git diff --check` 通过。101 项锁定环境包核验、PETSc 3.23.7 Release 候选编译、`runtime_mpi` 一项 CTest 与 38 项选测 Python 检查已成功。新参考 unittest 首次 4 项通过，与选测合为 42 项唯一 Python 检查；数值脚本直接执行，不另计为本地 CTest。

[数值记录](../research/data/fem-gen-11/numeric.json)首次通过 10 场景/20 命令：4 个空间的分层稳态、1 个平衡纯 Neumann 与 5 条瞬态轨迹。280 个瞬态场/率值最大差 `4.3866688059779335e-11`，72 个输出诊断最大差 `1.1439738045737613e-12`，另检查 20 个闭式源积分；12 个重构储量平衡最大差 `2.32092123297889e-13`，36 个 MPI 对照最大差 `1.3322676295501878e-15`。P2 分层节点误差 `1.6653345369377348e-16`，L2/H1 分别为 `1.7003695267670228e-16` / `4.90152722742921e-16`，界面 conormal 最大差 `1.1657341758564144e-15`。原 P1/Q1 `2e-9`、P2 `2e-8` 门槛保持。

[真实 mixed 示例](../research/data/fem-gen-11/example.json)首次 MPI2 的 1 场景/2 命令通过，16 Tri3+8 Quad4、25 点；独立 FE 最大差 `4.440892098500626e-16`，源积分约 4，实际场积分 `0.20595163051550014`，与连续 `7/32=0.21875` 的差 `0.01279836948449986` 为空间离散误差，不是精确 patch。数值、参考与示例均无首轮失败。未执行本地全量、Debug、旧 PETSc、性能或多节点验证。

恢复覆盖取[第二次原始运行](../research/data/fem-gen-11/restart-run2.json)前 81 条已完成记录与[定向补测](../research/data/fem-gen-11/restart-remaining.json)的 20 条记录，两组不重叠，共 101 个有效目标、127 条有效命令；不是一次完整本地通过运行。原三次主运行分别 failed 65/76、81/92、81/92（结果/命令，符合预期的命令检查分别 75、91、91），remaining 为 passed 20/36。失败均为测试预期/夹具问题：缺 polynomial 的错误文案、稳态夹具残留 alpha 配置、稳态命令残留 checkpoint 选项；修正仅在测试，生产未变。主运行及补测原始共 296 命令，原失败状态保留。

已验收恢复的字段、历史和 checkpoint 比较最大差均为零。[实际 GEN10 双向探针](../research/data/fem-gen-11/restart-cross-version.json)另含 2 族/22 命令、4 次恢复，全部零差；范围为 Q1/alpha 的 cubic-data 和 P2/BDF2 的 uniform。同版缺省/空 map 覆盖这两域的两个驱动，不扩大为九旧域全跨版资格。两个单 rank 源溢出均只在 rank 1，source cells 分布为 `[0,1]`，有限 rate=30000 在 t=0 源值为 1、t=0.03 溢出；共同拒绝且 accepted/检查点/分区哈希保持。恢复原始执行含跨版共 318 命令，数值/示例另有 22 命令。

[选测审计](../research/data/fem-gen-11/selection-audit.json)保存 38 项 unittest 的初次通过、中间 1 项断言失败和最终 38 项通过；失败是新示例断言遗漏原有 cases glob，原映射没有删除。原 154 个 catalog 和 174 条规则全部保留，新增后 inventory/catalog 为 156，增加 4 条规则。两份无别名夹具的 48 个单 leaf 构造审计另计，不并入 4 项数值参考 unittest。

[输入契约](SCALAR_2D.md#独立区域源项fem-gen-11)与[未发布算法草稿](../../website/drafts/regional-sources-and-interface-conservation.md)解释分段已知载荷、连续场与界面通量的区别。完整本地记录见[验证档案](../research/data/fem-gen-11/validation.json)。源码 [run 47813343767](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47813343767) 已实际通过 **106/106 项 PETSc 3.23.7 Release CTest 与 70 项 Python**。其[公开核验摘要](../research/data/fem-gen-11/ci-source/review.json)依据原 Actions 附件核对计划、JUnit 和收据，记录实际执行 106 项、历史复用 0 项，失败/禁用/跳过均为 0。新增数值 gate 完整通过 10 场景/20 命令，恢复 gate 完整通过 101 场景/127 命令；这些是此次 CI 的实际运行，本地三次夹具失败及分次覆盖仍独立保留。实际 checkout `d798046e258704cc33787550d7105f298bcc0d8d` 与最终源码/测试同树，选测、Release、记录增量证据均成功。源码网站 run 47813343997 在代码阶段跳过实际构建；原文档并未进入 #106；本次补档另在 PR #107 验证真实网站构建和草稿隔离，不将历史源码网站的跳过写成实际构建通过。

## FEM-GEN-10 · 显式三次源项、初值与边界数据 · 2026-12-07

状态：**done（PR #105 已合入 main）**。本轮开始时已核实 [PR #105](https://github.com/saitoasukakawaii/EONSim-new/pull/105) 合入 `9430d775ef4d498e978cc92cd995fdf26064b7fe`，合并 tree 为 `2502c7dfd46bf1de30a997fd0a17eadf71a2585e`。下文保留原开发与验收来源，本轮未重跑这些历史检查。基线为 GEN09 合并提交 `a53ecaea29a6812231101e552d14235c2f1d737f`；分支 `codex/fem-gen-10-cubic-data`。按用户要求先上传生产 `6ba2d85c4ae385d8abeab9338df99f6dffe27240`，再上传测试/示例；最终源码与测试 head 为 `df3edcaaabc1b855ac7c7608d4c3ec0be725b811`，tree `a7fb017cc6436808cdff011040223a2c978b0ab0`。本地与各远端 tree 均一致。

源项、初值、Dirichlet/Neumann/Robin value 均接受六项或十项 polynomial，新增顺序为 x³/x²y/xy²/y³，保留指数时间因子和 stage/endpoint 语义。两驱动共用求值，四个高阶项全零保持旧算术和八类旧恢复域；非零高阶采用完整函数/边界/K/c/r 身份。现有空间、积分规则、历史与 dataset 保持。

锁定 PETSc 3.23.7 Release 构建、2 项相关 CTest、37 项选测与 4 项有理参考 Python 检查通过。独立 GL5/endpoint 数值 gate 首次 7 场景/14 命令通过：480 个瞬态场/率对最大差 `1.976062646846799e-09`，88 个诊断值最大差 `6.483702463810914e-13`；P2 显式三次载荷的二次 patch 节点误差 `4.440892098500626e-15`，原门槛未改变。

恢复本地分次覆盖：原 82 records/95 命令、zero-tail 补测 22/52、独立单槽身份补测 16/16，原始共 120 records/163 应用命令。有效目标为 12 条正向轨迹记录（共 14 次恢复）与 92 个拒绝场景；16 个原耦合参数变更保留为额外记录，不计为单槽资格。所有恢复差为零。八旧域各覆盖至少一个驱动，仅 uniform/affine-robin 双驱动；两个 GEN09 代表族另有 4 次双向恢复，430 个快照值、172 个末场值、230 个历史值和 20 个 dataset 共 132 值全零差。Python 夹具共享字典/列表造成的首次构造失败与资格修正如实保留；最终完整 gate 由远端 CI 执行。

真实 mixed 示例在 MPI2 的 16 Tri3+8 Quad4、25 点上，与独立 FE 最大差 `7.210676500335467e-12`。实际积分 `3.777846512838877`，连续解析积分 `3.75`；其空间离散差不解释为精确 patch。原有 152 个选测条目、170 条规则全部保留，新增后 inventory/catalog 同为 154。未执行 Debug、旧 PETSc、本地全量、性能或多节点验证。

最终源码 [源码 run 47782258534](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47782258534) 已实际通过 **104/104 项 Release CTest 与 69 项 Python**，数值失败、跳过、超时和历史复用均为零。plan、summary、selected inventory、JUnit、CTest dashboard 与 receipt 六路名称集合完全一致；全部来源指向该 run 的实际 checkout `aaa4288812783feb334baf3874a7b991353f0dbb`，其 tree 与源码 head 相同。最终恢复脚本在该次 CI 完整通过 **104 场景/146 命令**，数值脚本通过 7 场景/14 命令；本地分次覆盖及原失败记录继续独立保留。旧 head 的 run 47781873001 虽完成 104 项数值检查，整体被后续提交取消，最终选测没有复用它。最终文档 head 的数值来源复用、完整网站/草稿隔离与合并事实以 PR #105 为准。

[结构化证据](../research/data/fem-gen-10/validation.json) · [输入说明](SCALAR_2D.md#三次显式输入函数fem-gen-10) · [可运行 mixed 示例](../../cases/scalar2d/cubic_data.yaml) · [未发布算法草稿](../../website/drafts/cubic-input-data-and-quadrature.md)。此增量补齐显式载荷次数，不是 P3/Q2 场、曲边、任意表达式、时变材料或新的收敛阶资格。

## FEM-GEN-09 · 静态仿射 Robin 边界系数 · 2026-12-07

状态：**done（PR #104 已合入 main）**。已核实 [PR #104](https://github.com/saitoasukakawaii/EONSim-new/pull/104) 于北京时间 2026-12-07 15:59:24 squash 合入 `a53ecaea29a6812231101e552d14235c2f1d737f`；合并 tree `fb82e82aed7e2a89fc4057b1e45f188bf1b5f8b2` 与最终验收 head 相同。以下保留原开发及源码验收记录。用户要求直接推进下一增量、优先上传代码、最后 PR 合并。已核对基线 main 为 GEN08 合并提交 `0986f25b1f36e8d3ddc1463c742cd972812a1af1`，起始无开放 PR；在隔离分支 `codex/fem-gen-09-affine-robin` 先上传生产实现 `f25ed2da38282a302aac3b7beb47345913dcfac9`，再上传测试/示例/选测 `208f302b33c5c9ed89401b045e737b44aa6fe71d`（tree `680c3f8377bfe43a246fa1574f5962c6c06d53e7`）。两次远端 tree 均与对应本地提交相同；交付跟踪 PR #104。

P1/Q1/P2 的 `n·K·grad(u)+alpha*u=g` 接受静态物理 XY `alpha=a0+ax*x+ay*y`。实际施加 Robin 的闭直边端点和四个积分点必须严格正有限，允许实际边支撑合法的零/负截距；非 Robin 的内部零 sentinel 不等于合法零 Robin 输入。缓存 alpha 共用于边矩阵和 MMS，显式 g 保持完整自然载荷，Robin 不进入容量历史。新最高优先级签名保存全部边界及完整 K/c/r 配置；即使整条边的取值相同，配置定律改变仍拒绝重启。所有 Robin 梯度为零保留七类历史域和常量算术；不新增时间状态、DoF 或 checkpoint dataset。

锁定 PETSc 3.23.7 Release 的 eonsim/verify_runtime 构建、**3 项 CTest、40 项 Python unittest** 通过；standalone C++ 算子执行与配置语法编译另计。新增数值 gate 的目标 12 场景由首轮 10 个通过场景和夹具修复后 2 个补跑场景共同覆盖：24 条有效覆盖命令，另保留首轮无效 singleton 夹具的 2 条成功求解命令，实际数值执行共 26 条，不能称为本地一次完整绿跑。724 个场/率比较最大差 `3.2473357336471054e-11`，144 个诊断值最大差 `1.6009416015094757e-12`，32 个边界交换比较最大差 `3.8898662069186685e-11`。独立 GL5 边矩阵/载荷、精确 Fraction 参考、MMS/显式轨迹、移位支撑与单 rank anchoring 均覆盖，原 P1/Q1 `2e-9`、P2 `2e-8` 门槛保持。

恢复 gate 首次完整通过 139 项结果/193 命令：4 次新域与 14 次七类旧域同版恢复全零差；86 项身份变化、29 项非法输入、6 项单 rank 端点/溢出错误均预期拒绝，原 checkpoint、输出和分区不变。负/零端点但 Gauss4/5 全正的反例，以及仅实际 Robin 边为正的负截距对照均通过。GEN08 另有 2 代表场景/22 命令、4 次双向恢复，602 个场/率、230 个历史值和 20 对 HDF5 dataset 共 132 值全零差，metadata/schema 一致。既有 GEN08 binary 作为基线复用，跨版范围限于 Q1 仿射扩散和 P2 统一系数两族，不能扩大为七族跨版资格。

真实 mixed 示例为 16 Tri3+8 Quad4、25 节点、MPI2，最大节点误差 `1.0191625321454012e-11`；实际输出 `integral(u)=2.5000000000003832`、`integral_R(alpha*u)=15.333333333326728`，分别对照 `2.5` 和 `46/3`。全自然 generalized-alpha 的弱式交换平衡最大差 `1.2878587085651816e-14`；既有梯度重构 `stage_flux_balance` 最大约 `1.076e-3`，二者定义不同，分别保留。首轮 singleton 网格过小、未使两 rank 均有单元；只修正该夹具并补测两场景。示例初次后处理误用要求高 ID 的测试读取器，改为按真实整数 ID 重读原输出，通过且输出哈希不变，没有重跑求解。

远端[源码 run 47773363736](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47773363736)已实际通过 **102/102 项 Release 与 68 项 Python**，数值失败/跳过/旧复用均为零。选测、Release 和证据收据三个 job 均成功，102 个名称的计划与收据集合相同，所有来源指向本 run 的 Release。最终修正后的数值脚本由该次 CI 完整执行；本地分次覆盖和失败记录继续保留。 预览提交 `06fce52bdd1e5b6a5252baa875ba3273dcdd42a6` 的 tree 与源码 head 相同，父提交精确为基线和源码 head。源码网站检查按路径规则跳过实际构建；最终文档 head 另核对同 PR 数值证据复用、完整网站/草稿隔离和四项必需检查，合并事实以 PR 元数据为准。

[结构化证据](../research/data/fem-gen-09/validation.json) · [输入与契约](SCALAR_2D.md#静态仿射-robinfem-gen-09) · [可运行示例](../../cases/scalar2d/affine_robin.yaml) · [未发布算法草稿](../../website/drafts/affine-robin-traces-and-boundary-heat-balance.md)。候选 binary SHA256 `406445d4108b081e005e7224d088e36a779b77d883c00e10883ce615df6dfb1c`。152 项 inventory/catalog 一致，166 条旧规则和 150 个旧 catalog 项保留，2781 个历史可分类路径的 CTest/Python 覆盖不减；4 个原有未映射研究源码路径单列。范围限于现有二维空间、静态物理 XY 仿射 Robin 与小网格 MPI1/2；时变/非线性/更高次系数、曲边/新拓扑、多连通分量、新收敛阶与性能资格未扩展。未运行 Debug、旧 PETSc 或本地全量。

## FEM-GEN-08 · 静态仿射空间扩散张量 · 2026-12-07

状态：**done（PR #103 已合入 main）**。已核实 [PR #103](https://github.com/saitoasukakawaii/EONSim-new/pull/103) 于北京时间 2026-12-07 15:01:00 squash 合入 `0986f25b1f36e8d3ddc1463c742cd972812a1af1`；合并 tree `3481a31ce5907b01f0d85c4645f05f1a55ce913f` 与最终验收 head 相同。最终 head `8af725c0a4e85b2543e843a4e22d4004ad27642a` 的 [Core run 47767976311](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47767976311) 核验并复用源码 run 的全部 100 项数值来源，新增数值/Python 执行为零；[网站 run 47767976326](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47767976326) 实际完整构建与草稿隔离通过，四项保护检查全部成功。下文保留原开发与源码验收来源。用户要求直接推进下一增量、优先上传代码、最后 PR 合并。基线为 GEN07 合并提交 `f17d0f220a7c2092f3f501961d0264a1acd57b08`；隔离分支 `codex/fem-gen-08-affine-diffusion` 先上传生产代码 `6b2f2296b9539828f53a6f433576d7dd7d333ee2`，再上传测试/示例/选测 `f5514687500557061227dc81b49249959e449f2a`（tree `3c1f509fd82dc69053fbf50533e534c082137475`）。两次远端 tree 均与对应本地提交相同；交付跟踪 [PR #103](https://github.com/saitoasukakawaii/EONSim-new/pull/103)。

现有 P1/Q1/P2 接受静态物理 XY 对称扩散定律 `K=K0+x*Gx+y*Gy`，默认及区域值支持原标量/矩阵和严格 `{constant, gradient}`。实际几何角点、体/边积分点严格 SPD 且有限；允许实际支撑合法的非 SPD 截距。逐点 K 共用于刚度、MMS、自然边界和已有通量诊断，MMS 强式包含 `div(K)·grad(u)`，弱式不重复加入该项。完整新身份保存默认与排序区域的九个 K 系数及完整 c/r，所有扩散梯度为零保留六类旧签名；没有新增时间状态、DoF 或 checkpoint dataset。

锁定 PETSc 3.23.7 Release 的 eonsim/verify_runtime 构建、**3 项 CTest、2 个直接执行的新 gate、39 项 Python unittest** 通过；独立局部算子可执行文件和配置语法编译另计，不冒充 CTest。数值 gate 首次 13 场景/26 命令，681 个场/率对最大差 `2.141931076948822e-10`，112 个诊断值最大差 `7.918998790046317e-12`；36 个 MPI1/2 对最大差 `2.220446049250313e-15`。原 P1/Q1 `2e-9`、P2 `2e-8` 门槛保持。最终测试加强为缺少任一必需诊断列即失败，使用原日志核对全部 112 值存在，未为此重跑本地数值。四项精确有理参考及独立五点 FE oracle 覆盖 K 梯度、交叉项、强式散度、分层 conormal 和畸变 Q1；P1 仿射 K 的中心均值精确性单独说明。

恢复 gate 最终 95 项结果/143 命令：4 次新域恢复及 12 次六类历史域零梯度恢复全零差，52 项身份变化、21 项非法输入、6 项单 rank 几何错误预期拒绝。角点行列式为负或角点奇异而内部 Gauss4/5 仍 SPD 的反例、实际支撑合法的非 SPD 截距正对照均覆盖。GEN07 双向兼容探针另有 2 场景/22 命令、4 次恢复：602 个场/率、230 个历史值、20 对 HDF5 dataset 共 132 值零差，完整 metadata/schema 一致。旧二进制明确标作基线复用，只探测所列两类跨版本签名，不扩大为全部六类跨版资格。

mixed 示例使用 16 Tri3+8 Quad4、25 节点、MPI2；精确解 `u=1+x+2*y` 的最大节点误差 `2.7342572650468355e-12`，独立外向 conormal 积分 `3.50000000000089`。阶段平衡 `-8.899547765395255e-13` 与线性真残量 `1.0793897281415803e-11` 分别记录。首次恢复 gate 在任何结果前遇到 OpenMP Error #15，保留失败收据；同配置最小重放与随后顺序 gate 通过，没有修改源码、依赖、环境或门槛，根因仍未证实。初次选测 unittest 的旧精确集合遗漏两个新 gate，修正预期后 35 项通过，失败记录保留。

远端源码 [run 47765497815](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47765497815) 已实际通过 **100/100 项 Release、67 项 Python**，数值失败/跳过/旧复用均为零。选测、Release 与增量收据三个 job 均成功；最终诊断必需列断言由该次 CI 完整执行。预览提交 `c7426000464dd09b9ad57520da9fae10a5627e34` 的 tree 与源码 head 相同，父提交为所列基线和源码 head。网站源阶段按路径规则跳过完整构建；最终文档 head 须核对同 PR 数值来源复用及完整网站/草稿隔离。四项必需检查与锁定 SHA 合并事实以 PR 元数据为准，未执行的检查不计通过。

[结构化证据](../research/data/fem-gen-08/validation.json) · [输入与契约](SCALAR_2D.md#静态仿射扩散fem-gen-08) · [可运行示例](../../cases/scalar2d/affine_diffusion.yaml) · [未发布算法草稿](../../website/drafts/affine-diffusion-spd-support-and-conormal-flux.md)。候选 binary SHA256 `600c8ad1d039e6a3d9c205c824fc6ce43a18f06c99501ce81c35dd27b2e140ab`。150 项 inventory/catalog 一致，基线 442 条显式匹配路径（441 条有测试/Python 覆盖）不减。范围为既有二维空间、静态物理 XY 仿射 SPD K 与小网格 MPI1/2；时变/非线性/更高次系数、半正定或不定扩散、新拓扑、新收敛阶及性能资格仍开放。未运行 Debug、旧 PETSc 或本地全量。

## FEM-GEN-07 · 静态仿射空间反应 · 2026-12-07

状态：**done（PR #102 已合入 main）**。已从 GitHub 核实 [PR #102](https://github.com/saitoasukakawaii/EONSim-new/pull/102) 于北京时间 2026-12-07 14:14:10 squash 合入 `f17d0f220a7c2092f3f501961d0264a1acd57b08`；合并 tree `d892d2f9c372a0b3c48c91d1636d242dd7211f8a` 与最终验收 head 相同。下文保留原开发与源码验收来源。基线 `51e1916007040269653c1e560a30a94ee3b26769` 已含 GEN06；按用户“优先上传代码，最后 PR 合并”的指令，先上传生产实现 `2ecfaec43ad14d0e794ff71c5d94362bef6244df`，再上传测试/示例/选测 `2a65ee6f806092f7306623921d86f12f79d5debc`（tree `af326f60bf6731bdc345bc58c48a411ebf7b74be`）。两次上传均验证远端 tree 与对应本地提交相同。

P1/Q1/P2 支持静态物理 XY `r=r0+gx*x+gy*y`，默认及区域覆盖接受原非负标量或严格 `{constant, gradient}`。实际单元闭域与积分点检查非负有限，允许零角点、零边界和实际支撑合法的负截距。矩阵、MMS 及既有反应诊断共用积分点缓存；历史载荷仍只乘容量。稳态全 Neumann 以全局实际正反应定解；未使用默认值不能决定零空间。新仿射反应签名记录完整 K/c/r，零梯度保持五类旧域；没有新增时间状态或 checkpoint dataset。

锁定 PETSc 3.23.7 Release 构建、**4 项 CTest、2 个直接执行的新 gate、37 项 Python unittest** 通过。独立数值 gate 11 场景/24 命令，452 个瞬态与 68 个稳态场/率对最大差 `3.1664448840729165e-11`；108 个阶段诊断最大差 `1.142197447734361e-12`，14 个实际输出汇项平衡点最大误差 `6.639133687258436e-14`，36 个 MPI1/2 对最大差 `1.5543122344752192e-15`。原 P1/Q1 `2e-9`、P2 `2e-8` 门槛保持。新增 gate 直接运行，未另计为本地 CTest；148 项 inventory/catalog 一致，437 条基线映射覆盖不减。

恢复 gate 55 项结果/97 命令通过：新域 4 次恢复和五类历史域共 10 次零梯度恢复全零差；22 项签名改变、15 项非法输入、4 项单 rank 几何错误预期拒绝。GEN06 双向探针另有 2 场景/22 命令/4 次恢复，602 个场/率值、230 个历史值、20 对 HDF5 dataset 共 132 个值全零差。实际 mixed 示例 24 单元/25 节点、MPI2 的 `integral(r*u)=1.0000000000000033`，误差 `3.3306690738754696e-15`；重构梯度通量诊断与弱式源汇守恒分开解释。

远端源码增量验收：[run 47759771619](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47759771619) 已通过 **98/98 项 Release 与 65 项 Python**。98 项全部本次实际执行，失败/跳过/旧数值复用均为零；已逐项核对选测清单、结果及收据来源。预览提交 `00838b63e8b15782849cf279ca17be369d2a76a8` 的 tree 与源码 head 相同，父提交对应所列基线和源码 head。源码网站 job 按路径规则跳过完整构建；随后最终文档 head `c370124ffc712bb5b662d098b0e394b2b39fa183` 的 [run 47761883285](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47761883285) 核验并复用全部 98 项来源，新增数值执行为零；[网站 run 47761883438](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47761883438) 实际完整构建与草稿隔离通过，四项保护检查全部成功。

[结构化证据](../research/data/fem-gen-07/validation.json) · [输入与契约](SCALAR_2D.md#静态仿射反应fem-gen-07) · [可运行示例](../../cases/scalar2d/affine_reaction.yaml) · [未发布算法草稿](../../website/drafts/affine-reaction-and-nonnegative-cell-support.md)。候选 binary SHA256 `0098438dde483e04b4072917073a74336617e4317ff681ff22c538e1fd71f102`。范围为既有连通二维空间、静态物理 XY 仿射反应与小网格 MPI1/2；时变/非线性反应、新拓扑、多连通分量零空间、新收敛阶及性能资格仍开放。未运行 Debug、旧 PETSc 或本地全量。

## FEM-GEN-06 · 静态仿射空间容量 · 2026-12-07

状态：**done（实现及源码验收完成，PR #100 已合入 main）**。已核实 [PR #100](https://github.com/saitoasukakawaii/EONSim-new/pull/100) 于北京时间 2026-12-07 13:27:49 由账户 `saitoasukakawaii` 合并为 `9362bd2c2ab80f9400b73ad1d7a44b7afb69dd88`；四项必需检查成功，合并 tree `c174320bbd45188854f826680511b5cbc6837d7d` 与已验证源码相同。开发基线为 GEN05 的 `d8571036491501dc73b39cea4126320d5c1e6c3d`，原本地实现 `fdeef04685f63b743fa39c3450e2ad4eae7807da`，远端实现 `63cd861f73f98e9443d80d33f3537b45e81473f3`。本次补充提交只归档文档与证据，最终文档检查及合并事实见对应补充 PR。

现有 P1/Q1/P2 的 `capacity` 与 `capacity_regions` 接受旧正数或 `{constant: c0, gradient: [gx, gy]}`，以物理 XY 定义静态 `c=c0+gx*x+gy*y`。区域声明完整替换该容量定律，独立于 K/r。实际单元几何角点及积分点必须正有限；非零梯度允许实际支撑上为正的负截距。检查位于 solve 几何准备的既有 MPI 错误同步边界，`-prepare` 对容量仅做语法/系数检查，既有网格有效性检查和分区行为不变。质量、历史、MMS 和既有容量率诊断共用逐积分点缓存；零梯度保留旧算术与恢复身份，非零梯度签名保存完整 K/c/r，包括未使用默认值。

原开发执行的锁定 PETSc 3.23.7 Release 构建、**6 项唯一 CTest、33/33 Python** 全部首次通过。本轮恢复后核对源码、原始证据和二进制指纹一致，复用这些历史通过证据，本轮未重新运行本地数值或 Python；新远端结果独立记录。146 项 inventory/catalog 一致，434 条完整基线已映射路径覆盖不减。新增数值 gate 有 6 场景/12 命令/24 接受步：416 个场/率对最大差 `3.185229857649574e-11`，80 个诊断值最大差 `1.1022294188478554e-12`；实际输出积分的 8 个储量点对 `E=5+t` 最大误差 `1.7763568394002505e-15`，36 个 MPI1/2 对最大差 `3.1086244689504383e-15`。原 P1/Q1 `2e-9`、P2 `2e-8` 门槛不变。另有 P1/P2/Q1 有理加权质量/历史矩阵、平移物理坐标与畸变 Q1 解析 oracle。

恢复 gate 有 33 项结果/43 命令：14 命令成功、29 命令预期拒绝。4 次正常/名称别名恢复的 172 个场/率值及 92 个历史值全零差；12 个签名变化、13 个非法配置和 4 个单 rank 几何错误均被拒绝，两个正对照通过。几何拒绝覆盖内部 Gauss 点仍正但角点非正，以及有限系数在实际坐标求值溢出；只 rank 1 拥有单例区域，失败不发布字段或检查点。

原开发阶段的 GEN05→GEN06 两场 MPI2 零梯度跨版本探针执行 22 命令、4 次双向恢复，本轮复用其证据；602 个字段/率值、308 个历史值和 20 对 HDF5 dataset 共 132 值全部零差，签名/manifest/整数元数据精确相同。复用旧 binary 作为基线，没有把历史运行算作本次新证据。新增 mixed P1/Q1 [可运行示例](../../cases/scalar2d/affine_capacity.yaml) 的 24 单元/25 节点在四个实际接受端点验证 `E=5+t`；终点 `E=5.139999999999994`，最大储量误差 `6.217248937900877e-15`。重构边界梯度诊断与弱式储量守恒、线性残量分别记录。

[结构化证据](../research/data/fem-gen-06/validation.json) · [输入与契约](SCALAR_2D.md) · [未发布算法草稿](../../website/drafts/affine-capacity-and-positive-cell-support.md)。候选 binary SHA256 `73166911b873f6c07dc41c0227a0129446bbd263fc7faf26fe3419cd33f61989`。范围限于静态仿射物理 XY、既有二维空间及小网格 MPI1/2；未运行 Debug、旧 PETSc、全量、性能或新收敛阶研究。

此前公开上传被自动审批两次拒绝。用户随后明确允许将本次改动公开上传至 `saitoasukakawaii/EONSim-new`，并要求优先上传代码、最后 PR 合并；该阻塞现已解除。中间会话未挂载原工作区，本轮实际恢复后确认全部源码、完整补丁及证据仍在，没有凭摘要重建或改写旧验证。先上传同树源码，再创建 PR #100；源码远端增量验收完成后已由远端账户合并。本轮核实该事实，未把它归因为代理发起的合并。随后从合并后的 main 建立独立文档补充 PR，按其最终 head 的四项保护检查完成交付。

实现提交 `63cd861f73f98e9443d80d33f3537b45e81473f3` 的[源码增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47754037574) 已实际通过 **96/96 Release CTest、61/61 Python**，0 数值跳过、0 历史复用。plan/summary/selected-inventory/JUnit/CTest dashboard/receipt 六路 96 项名称集合相同，全部来源指向本 run 与 checkout `70f53398abcbd68acfac6c892d1640a69656fad5`，其 tree 与源码相同；合并预览的父提交精确为基线与源码 head。三个 artifact ZIP 的字节数和 SHA256 与 API 元数据相符，运行时锁一致。远端 JUnit 实际记录新增 affine gate 的 6 场景/12 命令（1.41102 秒）、restart 的 33 项结果/43 命令（6.45282 秒）；精细误差仍引用原本地独立证据。源码阶段网站任务只执行范围判定，完整构建与隔离步骤跳过。[PR #100](https://github.com/saitoasukakawaii/EONSim-new/pull/100) 已合并，其 96 项数值与 61 项 Python 资格固定于上述源码 run。后续文档独立成 PR，不改变已验证源码，按纯文档范围预期 required/new numerical 均为 0；不将源码资格计作跨 PR 复用。完整网站、Markdown、草稿隔离、最终 head 四项保护检查及合并事实见该文档补充 PR 的记录。

## FEM-GEN-05 · 静态区域反应扩散 · 2026-12-07

状态：done。已核实 [PR #99](https://github.com/saitoasukakawaii/EONSim-new/pull/99) 于北京时间 2026-12-07 12:11:03 合入 `d8571036491501dc73b39cea4126320d5c1e6c3d`；最终四项保护检查成功，文档 CI 复用源码 run 47745259936 的 94 项数值证据，网站完整构建及草稿隔离通过。以下保留开发与源码验收来源。实现 `10bccaa49642b9d48317e61ca80bbfdf9be4d396`，基线 `c3007380e88b015986564b564fb23ad65e4ca314`。

P1/Q1/P2 支持 `c*u_dot-div(K*grad(u))+r*u=f`，新增默认 `reaction=0` 与独立非负 `reaction_regions`。反应只进入一致矩阵，时间历史载荷继续只乘容量。K/c/r 标签并集按统一顺序检查；稳态全 Neumann 从全局实际单元的 r>0 决定是否保留常数零空间，不按配置默认值或本地 rank 推断。MMS 与 P1/Q1 阶段反应积分同步更新；新域保存完整 K/c/r 配置和规范零，旧无反应算术、签名、历史及 checkpoint dataset 保留。

锁定 PETSc 3.23.7 Release 的 **6 项唯一 CTest、32/32 Python** 通过；144 项 inventory/catalog 一致，431 条完整基线测试映射路径覆盖不减。反应 gate 首次 **10 场景/22 命令/28 接受状态**通过：484 个场/率对最大差 `5.761169319384862e-11`，36 个 MPI 对最大差 `1.5543122344752192e-15`，88 个诊断值最大差 `3.869793374633446e-12`；实际输出重积分的 10 个汇项平衡点最大误差 `9.636735853746359e-14`。原 P1/Q1 `2e-9`、P2 `2e-8` 门槛不变；包括仅一个 rank 有反应的全局定解和实际全零反应的两项不相容载荷拒绝。

恢复 gate 首次 **26 场景/37 命令**通过。Q1-alpha/P2-BDF2 的正常及名称别名恢复，另加旧域显式 -0/空映射恢复，共 5 次恢复的 208 个场/率值与 116 个历史值零差；10 个签名拒绝保留原 checkpoint/output/partition，13 个非法输入不发布输出。旧配置跨版本 3 场景/31 新命令的 1,810 个字段、340 个历史与 25 对 dataset 零差，6 次双向恢复成功；另两场 GEN04 区域容量签名域对照的 22 命令、602 个字段、308 个历史与 20 对 dataset 零差，4 次双向恢复成功。

新增 mixed P1/Q1 [分层反应示例](../../cases/scalar2d/layered_reaction.yaml)，全 Neumann、单位源项、区域 r=1/4；MPI2 实际 `integral(r*u)=1.0000000000000044`，弱式反应汇平衡误差 `4.440892098500626e-15`。重构边界梯度的 `stage_flux_balance=0.0055954508851889795` 是另一个离散诊断，不作为弱式守恒或线性残量。候选 binary SHA256 `292911bf54cbde2a5dd8e6bdba15b22e1e14f3dc1bc286e59597f75dca59d79a`。

[结构化证据](../research/data/fem-gen-05/validation.json) · [反应输入与契约](SCALAR_2D.md) · [未发布算法草稿](../../website/drafts/regional-reaction-and-neumann-anchoring.md)。仅静态非负线性反应与既有连通相容二维域；连续/时变/非线性系数、分连通分量零空间和新拓扑继续开放。未运行 Debug、旧 PETSc、全量、性能或收敛阶研究。

实现提交 `10bccaa49642b9d48317e61ca80bbfdf9be4d396` 的[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47745259936) 已实际通过 **94/94 Release CTest、60/60 Python**，0 数值跳过、0 历史复用。plan/summary/selected-inventory/JUnit/CTest dashboard/receipt 六路 94 项名称集合一致，全部来源指向本 run 与 checkout `e5724262ae88415455f3adaa3e2d363d484de945`，其 tree 与实现相同。三个 artifact ZIP 的字节数与 SHA256 已按 API 元数据核对；远端 JUnit 实际报告新增 reaction 10 场景/22 命令、restart 26 场景/37 命令。源码阶段网站任务仅执行改动判定，构建步骤跳过；最终文档 head 仍需完整网站检查。精细误差继续引用本地独立证据。文档收尾不改变已验证源码，最终 head 的四项必需检查及锁定 SHA 合并状态以 PR #99 为准。

## FEM-GEN-04 · 分区域静态容量 · 2026-12-07

状态：done。已核实 [PR #98](https://github.com/saitoasukakawaii/EONSim-new/pull/98) 于北京时间 2026-12-07 11:30:13 合入 `c3007380e88b015986564b564fb23ad65e4ca314`，最终四项必需检查成功；最终文档 CI 复用源码 run 47740298063 的 92 项数值证据，网站完整构建通过。下文保留开发及原验收来源。基线为已合并 #97 的 `c6a8d7ee4fa1fb99e04bfd834fc02b05673987f1`，分支 `codex/fem-gen-04-capacity`，实现固定于 `b9d61323ab0f6f70799334d03979fd14d0541811`，tree `1c625d8bbded884db36e1767608d342f97be3190`。

P1/Q1/P2 支持独立 `scalar2d.capacity_regions` 正有限映射，按 dimension=2 名称/标签解析，未覆盖单元回退统一 capacity。共享材料准备缓存单元容量，并对 K/c 标签并集按统一排序检查存在；空本地区域合法。质量矩阵、历史载荷、MMS 源项及既有容量率诊断使用同一单元系数。无覆盖时保留原算术和签名，新域记录完整 K/c 配置；accepted 历史与 checkpoint dataset 不变。

锁定 PETSc 3.23.7 Release 的 **4 项唯一 CTest、31/31 Python** 通过；142 项 CTest inventory/catalog 一致，427 条完整基线已映射路径覆盖不减。最终独立稠密 FE gate 有 6 场景/12 命令/24 接受步，416 个场/率数值对最大差 `7.423128778327737e-11`；P1/Q1 原门槛 `2e-9`、P2 `2e-8` 不变。实际 FE 储能 E=∫cu 对 E=7+t 最大差 `5.329070518200751e-15`，MPI1/2 最大差 `2.220446049250313e-15`。首次 gate 同样成功，后仅为补齐 K/c 独有与交叠标签的具体路径更新现有 P2 例并重新执行，原证据保留。

恢复 gate 20 结果/29 命令通过，Q1-alpha/P2-BDF2 的 4 次正常或名称别名恢复零差，7 个签名变更及 10 个非法输入拒绝，原 checkpoint/output/partition 不变。独立单例区域在一个 rank 上没有单元仍合法。旧配置跨版本 3 场景/31 新执行命令的 1,810 对字段、340 对历史和 25 对 checkpoint dataset 全部零差，6 次双向恢复成功。

提供 mixed P1/Q1 分层容量示例，MPI2 四步终点 0.14 的储能为 `7.140000000000011`，最大 E 误差 `1.1546319456101628e-14`。初次示例 `dt*steps=.12` 与核验目标 .14 不一致，正常终时裁剪使最后一步缩短；只修正示例 dt=.035，在新目录重跑并保留原配置/日志，没有改求解算法。候选 binary SHA256 `61158692c2a5832fc4efd07336010320a7fedff238f7999a850f8743a2aefce7`。

[结构化证据](../research/data/fem-gen-04/validation.json) · [容量输入与契约](SCALAR_2D.md#分区域静态容量fem-gen-04) · [可运行示例](../../cases/scalar2d/layered_capacity.yaml) · [未发布草稿](../../website/drafts/regional-capacity-and-transient-conservation.md)。连续/时变/非线性容量、材料历史、跨分区恢复、新拓扑和性能/收敛阶资格仍未包含；没有运行 Debug、旧 PETSc 或全量测试。

实现提交 `b9d61323ab0f6f70799334d03979fd14d0541811` 的[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47740298063) 已实际通过 **92/92 Release CTest、59/59 Python**，0 数值跳过、0 历史复用。plan/summary/selected-inventory/JUnit/CTest dashboard/receipt 六路 92 项集合一致，全部来源指向本 run 与 checkout `85d269d0934885284172256bb524dd8f8a5bacb6`，其 tree 与实现相同。三个 artifact ZIP 的字节数与 SHA256 已按 API 元数据核对；远端 JUnit 实际报告新增 capacity 6 场景/12 命令、restart 20 场景/29 命令。精细误差继续引用本地独立证据。文档收尾不改变已验证源码，最终 head 的四项必需检查及合并状态以 PR #98 为准。

## FEM-GEN-03 · 共享标量装配与同步约束 · 2026-12-07

状态：done。已核实 [PR #97](https://github.com/saitoasukakawaii/EONSim-new/pull/97) 于北京时间 2026-12-07 10:47:41 合入 `c6a8d7ee4fa1fb99e04bfd834fc02b05673987f1`，四项必需检查成功；下文保留开发及原验收来源。从已合并 #96 的 `main@3304fc5898063237de5c33d4d745bd0cb09ad26f` 接续；生产实现固定于 `2852a887437292fe0f7ff2ed11cbae0c2cab9b9b`，tree 为 `ae7cd89b0e3396ba438afbb739e66b45fd78008d`。

P1/Q1 与 P2 共用 physics 私有 `ScalarAssemblyPlan`、`ScalarAssemblyWorkspace` 和本地评价/统一提交。静态几何、trace、材料与 owned 约束准备一次；每步重用并清零局部贡献。全部 rank 完成本地数据评价和错误同步后才进入 PETSc，继续使用原 `LinearSystem` 对称 lifting 与常数零空间。源项/自然通量的浮点次序、非零 endpoint Dirichlet 的 alpha 映射、时间接受/重试、各自签名和输出保持。

本地 PETSc 3.23.7 Release 的 **4/4 定向 CTest、30/30 Python** 通过；140 项 CTest 与 CI catalog 一致，423 条完整基线已映射路径的选测覆盖没有减少。新增 MPI2 gate 有 **12 个场景、15 条命令**：三空间显式非零 D/N/Robin 张量仿射解由独立积分验证，9 个单 rank 错误均报告真实来源，失败未发布字段/checkpoint 且分区输入不变。

三个四步跨版本场景为 P1 区域张量 alpha/MPI1、Q1 张量 alpha/MPI2、P2 区域张量 BDF2/MPI2。本次新执行 31 条命令，**1,810 对快照字段值、340 对历史值、25 对 checkpoint dataset 均零差，6 次双向恢复成功**；原检查点、输出和分区不变。基线复用已构建的 FEM-GEN-02 二进制，未把旧测试算成本次新执行；候选 binary SHA256 `3fd906c842bed8f034dc6f8a69294d37678bfd2e6a711623c482b09a265cfb05`。

[结构化证据](../research/data/fem-gen-03/validation.json) · [共享装配契约](SCALAR_2D.md) · [未发布技术草稿](../../website/drafts/shared-scalar-assembly-and-constraints.md)。没有新增材料/空间/MPC；P1/Q1 增加 O(local cells) 暂存，未宣称性能或内存改善。用户已要求直接执行并沿用本会话合并授权，仍须通过当前 head 的四项必需检查；未修改保护、工作流或审批规则。

实现提交 `2852a887437292fe0f7ff2ed11cbae0c2cab9b9b` 的[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47735647385) 已实际通过 **89/89 Release CTest、58/58 Python**，0 数值跳过、0 历史复用。plan/summary/selected-inventory/JUnit/CTest dashboard/receipt 六路测试集合一致，三份 ZIP 字节数和 SHA256 与 API 元数据相符；实际 checkout `617c1fdd941983b6611a630357f292ef2f65aafb` 的 tree 与实现一致。新增 gate 在远端 JUnit 实际报告 12 场景/15 命令；精细误差继续标明来自本地证据。文档收尾不改变已验证生产代码，最终 head 的四项必需检查及锁定 SHA 合并状态以 PR #97 为准。

## FEM-GEN-02 · 二维异质与各向异性扩散 · 2026-12-07

状态：done。已从 GitHub 核实 [PR #96](https://github.com/saitoasukakawaii/EONSim-new/pull/96) 于北京时间 2026-12-07 10:10 squash 合入 `3304fc5898063237de5c33d4d745bd0cb09ad26f`。开发基线 `190ba7a2a0ce0f4351335a52b72b8bd06a58a44a`，依赖 #95 已合入 `ee3f75561c73d2749d1555b0146fc9707197b102`；以下保留本阶段的原实现、原执行证据和当时审查过程。

Tri3/P1、Quad4/Q1、直边 Tri3/P2 现共用静态分区域 SPD 扩散张量；P2 新增 regions。正数 k 与矩阵 kI 兼容，解析检查形状、对称性、有限性与严格正定性；体刚度、MMS 的完整 Hessian 收缩、自然边界和 P1/Q1 物理通量使用同一 K。新材料的全部系数/区域标签进入重启签名，原标量算术、签名、时间历史和分区/输出协议保留。

锁定 PETSc 3.23.7 Release 本地 **11/11 唯一 CTest、35/35 Python** 通过，CTest 与 CI catalog 同为 139 项。新空间组有 27 个成功算例；独立 quartic 加密最细 L2/H1 阶为 P1 **1.98173/0.99059**、Q1 **2.02291/1.00703**、P2 **3.04389/2.04060**。界面通量两侧均为 1；单例区域夹具实证某 rank 无该区域。Q1 张量 alpha 和 P2 区域 BDF2 恢复零差，材料变更拒绝且不污染原 checkpoint/输出，14 个非法输入拒绝检查通过。

四组 MPI1 新旧程序对照的 1,940 对快照字段标量、460 对历史值、20 对 checkpoint dataset 均零差，8 次双向恢复成功。包含旧 P1 区域材料和新 kI 输入写法；该探针不代表跨分区恢复或性能资格。新增可运行 [P2 张量示例](../../cases/scalar2d/anisotropic.yaml) 已在 2 rank 验证。

实现提交 `574ac739a787342b015dcd117d0542de90e5882a` 的[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47729778434) 实际通过 **91/91 Release CTest、57/57 Python**，0 数值跳过、0 旧结果复用。plan/receipt/summary/JUnit 等六路测试集合一致，实际 checkout `73c31d7` 的 tree 与实现一致；三个 artifact ZIP 的 API 摘要核验通过。[网站构建](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47729778432)、11 份 Markdown 和草稿隔离检查通过，四项必需检查成功。自动合并工作流已实际因 CI 变更要求人工审查而 hold；文档收尾保留原数值执行来源。

[验证证据](FEM_GEN_02_VALIDATION.json) · [材料输入与契约](SCALAR_2D.md) · [知识草稿](../../website/drafts/static-anisotropic-scalar-materials.md)。此前因 CI 路径映射变更触发自动合并人工审查门槛；本次用户明确授权直接合并，仍须通过全部必需检查。未宣称完整通用 FEM 完成。

## FEM-GEN-01 · 共用二维 H1 空间与局部算子 · 2026-12-06

状态：done（实现及本地/远端验证完成，[PR #95](https://github.com/saitoasukakawaii/EONSim-new/pull/95) 于 2026-12-07 已 squash 合入 main `ee3f75561c73d2749d1555b0146fc9707197b102`）。从已合入 [PR #94](https://github.com/saitoasukakawaii/EONSim-new/pull/94) 的主线 `aa492c334b619259eec320a2801bbd6061f67f7f` 接续开发。Tri3/P1、直边 Tri3/P2、Quad4/Q1 统一 element spec、basis/trace、物理积分缓存和局部质量/扩散/载荷/Robin 算子；`ScalarSpace2D` 借用原实体与图，`make_scalar_layout` 保持原语义及所有权。`scalar2d` 与 `scalar_p2` 均使用共用生产实现；时间状态、MPI 集合顺序及分区/checkpoint/VTK 协议保留。

PETSc 3.23.7 Release 的 13/13 定向 CTest 与 35/35 Python 通过，注册与选测目录同为 136 项。独立解析 oracle 检查局部矩阵与畸变几何，MPI 空间 oracle 检查反向边、高整数 ID、远程 owned-row 图和空 rank。三组四步新旧版本探针的 1,620 个快照字段标量对、340 个历史数值对及 15 个 checkpoint dataset 对均零差，双向恢复读取对方第 2 步检查点且不改动原文件。该兼容探针限于 MPI 1 固定分区，既有集成测试另覆盖 P1/Q1 1/2/4 与 P2 1/2 rank。

实现提交 `063d2c5fba38bff5255e37dfda5a14f920885c5f` 的[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47660000661)实际通过 **88/88 Release CTest、57/57 Python**，0 跳过、0 旧收据复用；选测计划、receipt、汇总和 JUnit 的 88 项集合完全一致。实际 checkout `904f9e0` 的 tree 与实现提交一致。[网站构建](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47660000657)及四项必需检查成功。本次补充 CI 路径映射，自动合并工作流按 `AGENTS.md` 明确保留人工审查；文档收尾保留原数值执行来源。

[任务队列](CODEX_TASK_QUEUE.md) · [本次验证证据](FEM_GEN_01_VALIDATION.json) · [实现契约](SCALAR_2D.md) · [知识草稿](../../website/drafts/shared-scalar-finite-element-operators.md)

## ARCH-02–ARCH-06 · 完整实现与本地验收 · 2026-12-06

状态：done。2026-12-06 已由 PR #94 合入 main `aa492c334b619259eec320a2801bbd6061f67f7f`；以下保留该阶段提交前的验证与审查记录。[PR #94](https://github.com/saitoasukakawaii/EONSim-new/pull/94) 继续使用 `refactor/eonsim-arch-02-06`，保留 `6dd3666`、`ee5ecea` 的原始历史。已补齐非线性求解生命周期、FSI 装配与状态、MG 各层职责、真实模块构建目标以及 22 个性能/研究脚本的归属；3 个旧 package 入口继续兼容。

锁定 PETSc 3.23.7 Release 基线和候选均构建成功，23/23 定向 CTest、实际选择的 12 个 Python 模块共 124/124 项唯一测试及另 19 项 FSI runner 测试通过。独立模块消费程序 5/5 通过；同分区四步 FSI 的字段与历史、双向 checkpoint 恢复均为零差。实现提交 [`49a1b29`](https://github.com/saitoasukakawaii/EONSim-new/commit/49a1b29fdf528056c729482eb30afe5bb3c5ed93) 已推送，本次[增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47650572680)实际执行 95/95 Release、124/124 Python，0 旧数值复用；四项必需检查成功，PR 待人工审查合并。既有旧 head 的绿色检查不作为本次资格。

[架构记录](../architecture/ARCH_02_06_REFACTOR.md) · [本次验证证据](ARCH_02_06_VALIDATION.json) · [知识草稿](../../website/drafts/solver-modules-and-state-lifetimes.md)

## ARCH-02–06 · bounded refactor · 2026-12-04

ARCH-02–06 bounded source refactor pushed; nonlinear policies, FSI port/assembly plan, MG transfer, config object build and benchmark layout are implemented. Runtime CI pending; remaining callbacks, state driver, hierarchy and dependency splits OPEN. See [architecture note](../architecture/ARCH_02_06_REFACTOR.md).

## 2026-12-19 · pipe_3D 回放整合

在 `80640a6` 的 svFSI 时间映射与线性回调上恢复 `d19745f` 的原生冻结压力 Schur 回放。两进程验证三条流完全相同，单进程与双进程检查拒绝错误协议。[验证范围](PIPE3D_FROZEN_SCHUR.md)

2026-12-06，772/827 的 80 步速度误差定位到首步入口，随后向管内传播。839 隔离 grad-div 系数，前八步中流速改善 3 项、退化 5 项，其余五场共退化 40 项。生产离散维持原实现。[流速、残量和六场配对](../research/data/fsi-benchmark-01/residual-replay/README.md)

2026-12-06，`926c8ba` 的启动候选完成官方八个端点，`2bf8080` 的拒步、重启及实际步长重放测试在作业 819 通过。`7187d72` 的无干扰捕获 fixture 通过，822–825 完成同方程 Schur 回放及独立验收。[启动](PIPE3D_STARTUP.md) · [Schur](PIPE3D_FROZEN_SCHUR.md)

2026-12-06，803 复核 796 的 80 个接受步及体分片，804 和 805 完成 772–796 全场与端点平衡对照。800 的第三档参考全窗已复核。六场差值均在首步达峰。[数值结果](FSI_BENCHMARK_01_VALIDATION.md)

2026-12-02，788、789、792 在首步超出 Newton 预算。794 定位结构块近零应变的拒收，795 测试稳定本构 `ad02a92` 通过，796 使用原物理参数和接受阈值重新计算。790 完成第三档时间步的初始八个共同端点。 [物理验证](FSI_BENCHMARK_01_VALIDATION.md)

2026-12-02，FSI-BENCHMARK-01 的 779、780 和 784 完成原始 Tet4 网格的紧容差与减半步长对照。最大压力相对 L2 差在首个共同时间点达到 0.41835。量化了网格 CG 绝对容差的影响。EONSim 补齐网格弹性和入口回流项，787 完成 Release 选测和 32 rank 准备，788 进入候选运行。 [物理验证](FSI_BENCHMARK_01_VALIDATION.md)

2026-12-02，FSI-BENCHMARK-01 固定 #91 与官方 pipe_3D 测试 SHA。原始作业 772 在 32 ranks 完成 80 步。原始 VTU/VTP 和 Gmsh 转换读回通过。assembled nHK/M94 本构通过本地校验与 773、776 的三项 Release 测试。原生 VTU 样本证实端面交线随管壁运动，EONSim 已加入显式交线优先级。阶段证据见 [FSI-BENCHMARK-01](FSI_BENCHMARK_01.md)。

2026-12-02，769 在固定 B416 网格完成 16、32、64、128 ranks 的同构建四步序列。原式、独立直接法、首个原 RHS 重排和实际物理绑核均有可复查收据。B416 的最短两档为 32 和 64 ranks，C409 已有 128 rank 最短样本。[两套网格的强扩展](FSI_SCALABLE_10_PERFORMANCE.md)

2026-12-02，766 和 767 完成两条求解路径的同分配直接配对及独立复审。整体耦合 MG 与 legacy 的 128×1 C20 端到端中位时间分别为 817.33 s 和 307.22 s。[正式证据](FSI_SCALABLE_10_PERFORMANCE.md#同一-1281-分配的双求解路径正式配对)

2026-12-02，FSI-SCALABLE-10 完成了同构建 128 物理核的 legacy 正式验收。761 从未缩域 64×2 到实测缩域的 128×1 子 LU 和 restart 180 的中位总耗时为 435.44→302.46 s，配对中位降幅 30.5401%。763 独立重读八个窗口的原始输出。744 完成由新配置冷起算的 C224 七周期。760 的两 rank GMRES 粗层完整 20 步 restart 单配对通过，外层迭代与 T_job 分别下降 9.97% 和 8.05%。[阶段性能](FSI_SCALABLE_10_PERFORMANCE.md) · [独立验证](FSI_SCALABLE_10_VALIDATION.md)

2026-12-02，FSI-SCALABLE-10 作业 727 完成新构建的 128 核 C20 正式 AB/BA/AB。单 rank 终层 MUMPS 相对 64 粗层 ranks 的总耗时配对中位降幅为 38.5312%。723 验收新配置第一个物理周期。722 在生产提交 `1304419` 上通过 B416/C409 独立原式。[阶段报告](FSI_SCALABLE_10.md)

2026-12-01，FSI-SCALABLE-10 复现了 64-rank 原始 C409，六个整体粗层布局和 CGS2 均通过冻结原式。715–717 三臂通过四步独立直接参考，718 的 restart 180 冻结迭代为 333。MPI setup 归约提交 `1304419` 通过 719 的九项 Release CTest。svFSI 711 定位了节点 7591 的三个副本、首次校正差异和首次组装 KP 差异。[阶段报告](FSI_SCALABLE_10.md)

2026-12-01，FSI-SCALABLE-09 从合并后的 #89 归档 head `56c2150` 恢复指定分支。在 PETSc 3.23.7 Release 作业 689/691 通过 1/2/4 rank、物理、MPI 单 rank 故障回归和 Python 检查。真实 B416 作业 690 中 6 模态候选通过冻结外层，首个结构方向为 23 步，基线为 161 步且在 app9 被拒绝。692 的近零空间组与 MUMPS 各通过 20 个时间步和 40 次原方程修正。693 和 696 分别通过 64-rank C409 冻结和完整轨迹。698 同一 B416 六模态配置的粗层 16→4 ranks 配对中位耗时降幅 12.8866%。700 的 16→1 粗层 rank 三组配对均通过原门槛，中位耗时降幅 22.2550%。703 复算 B416/C409 的原始 FP64 方程，702 再通过六项 CTest 和 Python 回放。[源码审计](FSI_SCALABLE_09_CODE_AUDIT.md) · [真实系统报告](FSI_SCALABLE_09_B416_AB_REPORT.md)

FSI-SCALABLE-08 从 #87 合入点 `45e5f55` 继续。678 的 2 秩原实现动态复现已独立核验；生产修复与结构 GMRES/GAMG 候选为 `92999f8`。681 的全部 12 个画像 MPI 回归通过。679 用 651 原二进制取得六个合格正式窗口，独占分配中子 LU 的两臂中位数降幅为 1.494184%。680 单独核验原生 FS4 的 32 个分片，延长预算后通过该冻结线性门槛。681/682 记录原多层夹具正对照失败，683/686 两层夹具通过。685/687 的同构建 B416 MUMPS 对照通过；严格和 1e−3 迭代候选分别在 setup 和后续外层方向的结构子方程耗尽 200 步。[阶段验收](FSI_SCALABLE_08.md)

FSI-SCALABLE-07 完成 595 拒收回放、正式多臂入口、B/C 最细层分布式最小二乘与同后平滑检验、结构主块补偿和目标构建独立参考。B、C 最佳可表示余量分别为预平滑值的 49.316%、54.899%；原坐标场分析和完整冻结重放区分两案。677 完成三配置各一次预热、三次正式的 C20 比较。完整运行与指标见[阶段报告](FSI_SCALABLE_07.md)。

终版 2a1080607 修正长期复用工作区内显式同值 PETSc 选项的优先级，并通过 1/2/4 MPI，以及 B4/B20、C4/C20 的新构建独立 LU 对照。各轮正式样本与历史 C224 绑定其实际编译提交。[第六阶段报告](FSI_SCALABLE_06.md)

2026-11-29，FSI-SCALABLE-06 从 #85 开始。B416 同一粗矩阵的精确子解未恢复外层收敛；新的 GAMG 实测 owner 路径已进行 1/2/4 MPI 定向验证。[第六阶段证据](FSI_SCALABLE_06.md)

2026-11-29，C224 的独立 LU 与固定迭代分别完成七周期并达到周期稳态。固定迭代累计 448 次校正、74105 次 KSP，独立核过 56 个全场相位。[C 的连续时间轨迹](FSI_SCALABLE_05.md#c-的连续时间轨迹)

svFSI 作业 527/545/555 已重建第四次 MS 的原式、约束和实际返回向量，并用 797 次单副本 CG 核对相同 RCS 方程。外部配对仍缺少合格的 B20 轨迹。[原始收据](../research/data/fsi-scalable-05/native-ms.md)

C20 固定精度的四个 GAMG 粗矩阵共有 11、3、14、50 行，每个矩阵仅 rank 0 持有行。把各粗层 Krylov 缩至单进程，正式中位耗时下降 4.26%。[逐步原式审核与三对样本](FSI_SCALABLE_05.md#c20-的固定精度粗层通信)

C20 的正式 forcing 配对已完成。同一 LU 下的八个冷起窗口均通过逐步验收，三对结果保留固定 1e-6 作为长窗基线。[原始收据](../research/data/fsi-scalable-05/C20-forcing/run-receipts.json.gz)

独立合格的 C20 在 32/64/128 纯 MPI 上分别用时 928.545、630.015、460.145 s，每档一次。64×2 混合诊断确认 128 个 OpenMP worker 使用不同物理核，同窗用时 432.632 s。[C20 强扩展](FSI_SCALABLE_05.md#c20-的纯-mpi-强扩展) · [同 128 核布局](FSI_SCALABLE_05.md#c20-的等核混合布局)

真实管 B20 在 32 MPI 上保持固定容差并缩减四个 GAMG 粗层，三对正式样本的 T_job 中位数从 53.264 s 降至 37.275 s。[样本与核验](FSI_SCALABLE_05.md#固定精度的真实管-gamg-粗层通信)

A20 的两组通信正式时间均独立核过相同 LU。physics/Telescope 从 2.321 s 降至 1.806 s，整体 MG 的 owner 本地读写从 6.334 s 降至 2.974 s。[真实管通信比较](FSI_SCALABLE_05.md#a20-的两种通信比较)

FSI-SCALABLE-05 已将生产返回向量、实际 forcing 和物理筛选绑定到显式协议。B20 经直接法与独立迭代交叉核验，三档固定容差的计数、完整场差及耗时见[第五阶段](FSI_SCALABLE_05.md)。

C 在 64 MPI 上从各自初态推进到第 100 步，独立 LU 和固定迭代均通过逐校正、25 个完整场相位和物理验收。[C 长窗结果](FSI_SCALABLE_05.md#c-的连续时间轨迹)

FSI-SCALABLE-04 从 #71 推进到原式 LU 精化、现场 B/C 布局复核和独立参考门槛。A4 有严格直接参考，B 首次 Newton 校正仍失败。[数值与性能资格](FSI_SCALABLE_04.md)

FSI-SCALABLE-03 已核验 A 的并行内部筛选、A 的 32/100 步外部回归和合成粗层进程数对照。B 的 20 步直接解在新增逐校正复核中未过严格线性门槛；C 的首次失败已重放并保存原系统。[结果与开放范围](FSI_SCALABLE_03.md)

2026-11-27，FSI-SCALABLE-02。原版 FSILS 的两档 GMRES 配置均通过小型脉动弹性管的启动、100 步及完整 1 s 周期。32 和 128 rank 的 PETSc 分层剖析完成，粗层代价随 rank 增长。见[原始数据及对标报告](FSI_SCALABLE_02.md)。

2026-11-27 核对：主线已合入 #65（`2463f717`）；以下历史记录保留实际执行日期、源码、失败与验收边界。当前能力与开放目标见 [当前能力矩阵](CURRENT_STATUS.md)。历史 review/Draft 不代表当前 PR 状态，历史证据不计为本次执行。

## 2026-11-27 · FSI-SCALABLE-01

由 `main@04e2af9` 创建 `codex/fsi-scalable-01`。已在服务器上完成 Release 构建、压力压缩、自适应粗层重分布和零提升跳过的定向代数与 FSI 对照。10,387 自由度、8 rank 下关闭插值能量优化将端到端中位数从 10.651 秒降到 3.598 秒。64 rank 下 1,046,979 自由度的两种配置均接受五步。108,379 自由度的 8–128 rank 测试均通过数值门槛，32 rank 最快，加速约 1.266 倍。固定 8 rank 的压缩模式平均线性迭代比约 2.00，仍高于 1.3。阶段和最终规模见[实现报告及数据](FSI_SCALABLE_SOLVER.md)。

六档弱扩展均完成三次计时。`796153b6` 最大达 1,259,907 自由度和 128 rank，五步中位数 282.93 秒与整组采样 RSS 中位数 20.80 GiB。相对 4 rank 的弱扩展效率为 6.86%。

同一 108,379 自由度网格的五种 128 核混合配比均通过各三次交错计时，最快为 32 MPI × 4 OpenMP，20.99 秒。该二进制下 128 × 1 为 47.93 秒。

## 2026-11-27 · FSI-SADDLE-01：十三项机制实现与有界验收完成，网格及规模目标仍开放

从 #64 的 `main@036f865e3570905a58da465c91873678de485119` 接续，对应
[PR #65](https://github.com/saitoasukakawaii/EONSim-new/pull/65)，分支 `codex/saddle-point-multigrid`。
最终生产/验证驱动源码 **`ccf1bd7b3727a6b3ddd3a85954a3a78c51a652ba`**。每批实现和修正均先同步远端并核对完整 tree，
再构建及执行；最终文档 head 的四项必需检查及锁定 SHA 合并状态由 PR #65 记录确认。

已实现逐层 pressure/primal AMG、散度约束与真正压力像空间闭包、多层离散 supremizer、
耦合 Schur/Braess–Sarazin、乘性/着色 Vanka、跨 rank 聚合、层级自适应/复用、exact
matrix-free fine、分布式 coarse、逐次 deflated FGMRES 和独立归约批处理。最后一项 Krylov
采用有界 QR/SVD 回收，不宣称完整 harmonic-Ritz GCRO-DR；通信指标也不等同于实际网络延迟。

最终源码新跑 **6/6 MG/smoother（1/2/4 rank）及 12/12 Braess 物理/网格轨迹**。本地不同
CTest 有效覆盖 **17/17**，新增物理配置汇总 **48/48**、网格配置汇总 **18/18**；复用记录均
保留原源码/binary，不冒充最终提交重跑。最大场差 `4.316880187e-12`、历史差
`7.993605777e-15`，低于原 `2e-9`；真实残量 gate 比最大 `0.00948933`，交换缺陷最大
`1.245817331e-15`。原失败和单因子诊断见[证据索引](../research/data/fsi-saddle-01-2026-11-27/README.md)。

固定 703/2299/5367 DoF、2 rank，colored 总迭代 **28/39/50**，全开组合 **27/36/46**；
平均迭代增长比分别 **1.7857 / 1.7037 > 1.3**，近似网格无关仍 **OPEN**。同批 n8 colored
求解时间比既有 mono 减少 34.46%；全开组合反增 69.97%，峰值 RSS 最大 rank 值增加
86.19%，压力 729→729→729 饱和。全部开关同时启用不代表总体加速。

保留并修复：不变 B 的过度重建、正确 guard 被物理审计误拒、粗层无主元 LU 失败、
Braess alpha=1 在 n8 达到1500次仍失败。局部 MUMPS 主元与默认 alpha=2 分别经单因子
诊断和正式复验，未改变模型、外层上限或任何精度门槛。本轮单机最大5367 DoF；旧10387 DoF
仍是历史证据，百万 DoF/多节点/扩展效率未运行。[算法说明](FSI_SADDLE_POINT_MULTIGRID.md)
及[文章草稿](../../website/drafts/fsi-saddle-point-multigrid.md)记录机制、成本和边界；草稿未发布。

[最终源码 CI 45931896224](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45931896224)
实际新执行 **83/83 Release、54/54 Python**，没有复用数值记录。合并预览
`75bb86a0c5e668d497d0e95eb5ed0be4df824550` 与 `ccf1bd7` 的完整 tree 均为
`014a1de3199b7e476aec00aa63078a13adb60610`，dirty=false；
[源码网站检查 45931896258](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45931896258)
通过。远端检查与本地分源轨迹分别计数；最终文档 head 的四项检查及合并以 PR #65 为准。


## 2026-11-27 · FSI-SCALE-01：实现与有界验收完成，收敛及规模目标仍开放

本节按北京时间记录，任务起始于 2026-11-26。从已合并 #63 的
`main@88257a9be35008b0063820910843625fa17bb267` 接续，对应
[PR #64](https://github.com/saitoasukakawaii/EONSim-new/pull/64)。最终生产/验证驱动源码为
`50b41ae19067bd8853a482ab853805e23c096ec5`；每批实现及修正均先同步远端、核对完整 tree，
再构建及运行。**实现与本轮有界验收已完成；最终文档提交的四项必需检查及锁定 head 合并结果由 PR #64 记录确认。**

已接入实际缩小符号图的 reduced P、冻结系数与 SIMD 精确方向核、方向 halo 重叠、物理缩放
与粗空间、选择性 Vanka patch、紧凑 native FP32、有限 K-cycle、自适应 Newton forcing、
跨步修正子空间复用，以及记录真实节点/DoF 的强弱扩展驱动。新增压力 supremizer 从原
spectral 预算中替换最多两个方向；局部配对及 FP64 setup 耦合保持不构成全局 inf-sup 证明，
也不保证 native 量化后的配对达到同样精度。原完整 Jv、最终物理字段/约束门槛保持。

`50b41ae` 本地 **3/3 MG CTest（1/2/4 rank）、19/19 Python、9/9 严格网格求解及
15/15 最终双域/移动 NH-RCR 求解**通过。后两批独立审计覆盖 72 接受步、171 条线性残差
记录；最大场差 `2.9099984e-10`、历史差 `4.1689985e-12`，低于原 `2e-9` 门槛，ghost 差为 0。
`30e2941` 的 **9/9 MG/patch/smoother CTest**、12 次 K-cycle 网格求解和 native RSS pair
按原源码保留；没有将它们计作最终源码重新运行。

固定 703/2299/5367 DoF、2-rank、六次严格线性修正，优化 V 总迭代为 97/160/227，
supremizer V 为 92/138/199。平均迭代最大/最小分别 **2.3402 / 2.1630**，均未达到预声明
的 **≤1.3**；`30e2941` 的 K-cycle 也为 2.0612。近似网格无关仍 **OPEN**。实际最大规模
为 **10,387 DoF、一个 host**；百万 DoF、多节点及强弱扩展效率仍 **OPEN / 未运行**。

保留投影舍入、缺 action telemetry、真实残差间隙、guard 提前发布 reason、RSS 采样差异、
Python 负例异常类型等原始失败和中断。`116836b` native-only 的峰值 RSS 曾增加约 35%；
`30e2941` 修复 generation 生命周期、patch/halo 存储后，一次同源 pair 的最大 rank 归一化
峰值 RSS 降低 4.0557%。这不代表总内存减半、带宽减半或普遍端到端加速。

最终源码 [CI 45853312807](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45853312807)
实际新执行 **4/4 Release、19/19 Python**，另复用 62 项既有 Release 证据，Release 总覆盖
66 项。合并预览 `3ca62ae4c0c037ca59c255fc8cd1754f1101f7ea` 的完整 tree
`7f66c8b02d62ed67606f7bf5f94fd5af34915f6e` 与 `50b41ae` 相同；
[源码网站检查 45853312823](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45853312823)
成功。最终文档 head 的四项必需检查与锁定 head 合并结果以 PR #64 的实际记录为准，
不能由源码检查推定已合并。

[完整命令、分源结果与失败原件](../research/data/fsi-scale-01-2026-11-26/README.md)、
[运行及数学说明](FSI_SCALABLE_MATRIX_FREE.md)、
[未发布知识草稿](../../website/drafts/fsi-scalable-matrix-free.md)。未追加全量、常规 Debug、
旧 PETSc 或无边界参数扫描；原件审计没有声称离线重算未保存的 J、b、dx。

## 2026-11-26 · FSI-MF-02：固体直接方向核与零初值 V-cycle

从已合并 #61 的 `main@6bb6f438b63c` 接续，交付 [PR #62](https://github.com/saitoasukakawaii/EONSim-new/pull/62)。
生产/数值测试源码 `b7d727bd10231c22987b18114d1e25d622b2b8f1`，完整远端 tree
`f62deb159dcadde5a48aca8a7af4063bc4628204` 先核对一致，再进行 Release 增量构建和验证。

新增线弹性/Neo-Hookean 直接方向作用、一致质量作用及参考面壁支撑方向作用；FSI 的
matrix-free 固体分支不再形成 9×9 材料或 12×12 单元切线，也不计算该作用不使用的
残量/能量。原装配路径保留为独立对照。每个非粗 MG 层利用已知零初值省一次残量矩阵
乘及其 halo 通信，覆盖 `pre_smooth=0`、多次预平滑、无后平滑、FP32、空 owner 与谱重建。

本地 **4/4 定向 CTest**（固体方向核、MG 1/2/4 rank）及 **11/11 真实 FSI** 通过。
14 组固体/12 组支撑直接作用对旧切线最大归一化差为 `3.3998581e-16`/`1.4946835e-16`；
残量中心差分也通过。物理检查含非等步长 generalized-alpha、运动血管、NH、壁支撑、
移动 RCR、FGMRES/PIPEFGMRES，33 接受步、75 条真残量，原门槛保持。

局部核 4 配置、每配置 7 对×20,000 次测量，配对耗时中位降低 **75.75%–82.08%**。
归档旧二进制经 SHA256 核对，与新二进制在同一个 350 DoF、2-rank 移动血管上做
3 对交替测量：两者均 155 次外层迭代、173 次 matrix-free 作用；该作用阶段 rank0
耗时中位降低 **23.27%**，整程序 wall 中位反而增加 **1.44%**，波动范围跨零。
局部收益不等于稳定端到端加速；本轮没有解决完整 P 存储、网格无关或多节点目标。

[原始证据与测量范围](../research/data/fsi-mf-02-2026-11-26/README.md)、
[未发布草稿](../../website/drafts/fsi-direct-solid-action.md)。没有追加本地全量、Debug 或旧锁验证。
源码CI45832884735实际 **42/42 Release、6/6 Python** 通过，0数值失败/跳过/复用；
选测及成功收据的完整tree与b7d727b相同。PR#62已于北京时间21:57由既有保护流程合入
`194c96eda208ae49de1b0a65e5a36d60acca76b6`。后续原件/文档归档单独提交，不算新的数值执行。

## 2026-11-26 · FSI-MG-01：整体多重网格、逐层校正与精确 Matrix-free

从已合并 #59 的 `main@3472a18` 接续，交付 [PR #61](https://github.com/saitoasukakawaii/EONSim-new/pull/61)。
全部十二条请求已实现：完整流体/压力/结构/ALE Galerkin 层级、逐层混合 Vanka、结构顺应性
压力 Schur、保持物理候选的插值能量下降、局部谱增强、PCD Robin/速度质量增强、批量 LU
与精确缓存、两种正规算子 Chebyshev、FP32 V-cycle、粗层 MPI 聚合、PIPEFGMRES 及精确
方向作用/独立刷新 assembled P。最终生产源码 `3b5cbddb928dfa789dc1f3f424dba451f33107e6`。
每次源代码与测试修改都先同步远程、核对完整 tree，再构建和运行。

修复四类实际故障：重复 Galerkin 计算破坏精确缓存；MF 错误遗留 RHS 读锁；流水线错误
遗留 split reduction；稠密粗图的重叠 patch 超限。最终采用源 Mat 数值状态守卫、会话向量
隔离、排空归约后报告原 fatal，以及完整混合聚合体粗 patch。原失败保留，不放宽门槛，
不截断 patch 行、不操作 PETSc 私有锁字段。所有受影响检查通过后才进入归档。

本地有效 22 项 CTest 按源复用：最终源码重跑 12 项、未受修改影响的早期 10 项复用；
覆盖 MPI 1/2/4。最终 28 次真实 FSI 复验全部通过，84 接受步、177 个真残量记录；累计
64 次成功及 4 次已修复的早期 setup 失败分别保存。独立重读原日志/CSV/VTU 和归档摘要，
最终最大保存场/坐标差 `5.66658e-13`、历史差 `7.99361e-15`、真残量/原门槛 `0.00904389`，
owner/ghost 差为 0。没有把日志残量重审写成离线 J 乘积。

源码 [CI 45819157827](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45819157827)
实际 **95/95 Release、54/54 Python**，0 数值失败/跳过/复用；成功收据、JUnit 清单和
merge-preview/source tree 一致性已核实。后续文档 head 复用证据，四项必需检查与锁定
head squash 合并以 GitHub 记录为准，不计作新数值执行。

2-rank、703/2299/5367 DoF 的整体 MG 迭代为 104/151/206，FP32 相同；5367 DoF 层级
为 5367→1354→178→42，粗层进程数 1。小例直接解更快，FP32 线性时间更长；最大 rank
RSS 为 FP64 198.668 MiB、FP32 214.629 MiB。局部因子字节减半，仍保留 FP64 setup 矩阵。
Matrix-free 小例 P 装配 6→3，但完整 P 仍存储。网格无关、总内存/端到端加速和多节点
规模收益尚未证实；局部谱增强不等于全局残量学习，PCD 质量增强不等于标准加性 PCDR。

[完整原件、失败及成本](../research/data/fsi-monolithic-mg-2026-11-26/README.md)、
[使用与数学说明](FSI_MONOLITHIC_MULTIGRID.md)、
[未发布算法草稿](../../website/drafts/fsi-monolithic-multigrid-matrix-free.md)。
没有追加本地全量、常规 Debug、旧 PETSc 或多节点测试；知识文章保留在 drafts。

## 2026-11-26 · FSI-PC-05：物理粗空间、压力 Schur 与界面混合精度

从已合并 #58 的 `main@af4a7fb` 接续，交付 [PR #59](https://github.com/saitoasukakawaii/EONSim-new/pull/59)。
实现递归 field-aware 流固速度 AMG、保留完整 D 的 LSC/BFBt 变体、当前 ALE 物理 PCD、
真实界面混合 patch 后校正与局部 FP32 LU/FP64 细化及回退。默认配置保持；原完整 Jacobian、
物理残量、时间历史和接受门槛保持。每次源码/驱动都先同步并核对完整 tree，再构建和运行。

首版 c5af27d 的界面 4-rank 空 owner 路径暴露 MatIncreaseOverlap 集体调用错序；e565c98
仅临时补空 IS 使所有 rank 参加 setup，1/2/4-rank 复验通过。物理研究还发现旧 PCD 同时
把质量/Laplace/输运边界置单位破坏 Stokes 缩放；最终源码 `19cd26f` 保留物理 Mp，
匹配 Kbc/Ftilde 的黏度尺度。新测试链接旧库实际失败，最终 6 个独立 Stokes 作用 oracle、
4 代积分和 WORLD 空 owner/异黏度拒绝的 2 项 CTest 通过。

当前有效本地覆盖为新 field/pressure/interface 各 1/2/4-rank 三项、最终 PCD 两项及既有
默认路径五项，按各自源码复用；没有把它们都算作最终提交重跑。初始20次、研究60次、
最终受影响PCD38次真实求解都通过独立原件审计。最终38次含108接受步、225已测线性修正；
最坏真残量/门槛0.00927309，最大场差3.19152e-11，历史5.68434e-14，owner/ghost差0。

2-rank、703/2299/5367 DoF 的 PCD+FP32 patch 从825/1199/1731次降至144/166/225；
同配置 nodal 为82/99/131、BFBt+patch为94/109/140。PCD显著改善但仍较慢，迭代仍随
网格增长。六组密度/时间步下BFBt加patch少2.44%–11.96%迭代；PCD小例加patch反而多。
FP32局部因子数组216272→108136字节且与FP64迭代相同，不代表总内存/带宽/耗时减半。
近似网格无关、每层界面 smoother、普遍性能收益及更大规模仍属未达目标。

[完整证据](../research/data/fsi-advanced-2026-11-26/README.md)、[使用与数学说明](FSI_ADVANCED_PRECONDITIONERS.md)
和[未发布草稿](../../website/drafts/fsi-field-amg-pressure-interface.md)记录全部失败、诊断、
新旧来源及独立审计。最终源码 CI 和文档 head 四项检查、锁定 head 合并按 GitHub 核实；
文档证据复用不算新数值执行。没有全量、常规 Debug、旧 PETSc 或多节点追加验证。

最终源码CI [45787454655](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45787454655)
实际85/85 Release选测、54/54 Python通过，0数值失败/跳过/复用；合并预览121e54bb与
19cd源码tree相同，成功增量receipt及官方artifact摘要均已核实。后续文档检查复用此来源。

## 2026-11-26 · RCR-PC-01：端口 Schur 与低秩预条件器

从已合并 #57 的 `main@b731d471` 接续，交付 [PR #58](https://github.com/saitoasukakawaii/EONSim-new/pull/58)。
完成 RCR-aware Port Schur、单出口 Sherman–Morrison、多出口 Woodbury、GAMG/BoomerAMG
组合、出口内积合并归约和同代自适应缓存六项开发。实际约束后的 U/V 分开提取，保留移动
几何与非对称耦合；根 PCSHELL 包裹原语义 bulk，原完整 Jacobian 和物理接受门槛保持。

首版 `94046b1`、失效缓存修复 `28e6d54`、时间计划驱动修复 `ad08887` 均先同步并核对远端
完整 tree，再执行对应构建和验证。首轮故障负控发现 PCApply 提前返回遗留向量读锁，改为
PETSc PC failure 协议；FSI 首次失败为名义终点与变步长和不一致，测试明确终点并加强时间
比较。两次失败原件均保留；后两次只执行受影响验证，不改接受门槛。

本地32/32 Python通过，旧4项代数/自适应在首版通过并复用；修复后新1/2/4rank代数3/3
通过，最终FSI1/1通过。13次求解、43接受步，独立重读96个真残差，最坏与严格门槛之比
0.0997252；最大场差7.57780e-11，历史2.15827e-12，电路1.69548e-13。
总114 Newton迭代中直接参考18次没有额外线性诊断，不计为已观测真残差样本。
实际adaptive为12次新鲜Jacobian、8次PC刷新、4次复用；798个内层solver记录无失败。

GAMG外层迭代单出口145→144、双出口53→53；短样本耗时不作普遍加速结论。
[完整证据](../research/data/rcr-port-2026-11-26/README.md)、[使用文档](RCR_PORT_PRECONDITIONER.md)
及[未发布草稿](../../website/drafts/rcr-port-schur-low-rank.md)已归档。最终源码
[CI45776829333](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45776829333)实际
65/65 Release、54/54 Python通过，0数值失败/跳过/复用，成功receipt已核实。
后续文档head四项必需检查及按用户授权的合并以GitHub为准；文档证据复用不算新数值执行。

## 2026-11-26 · HPC-07：固定 Schur 刷新与重叠场展开

从已合并 #56 的 `main@55a04f7` 接续，交付 [PR #57](https://github.com/saitoasukakawaii/EONSim-new/pull/57)。
生产及首轮测试源码 `4c7edc6cc14219acfc97d39b9651c935a1c875ac` 先同步远程并核对完整 tree，
再做 Release 增量构建。固定节点逆 COO 图与缓冲复用、overlap owned/halo 单次场展开、
空线程批次消除，以及 HDF5 独立校验器的完整拓扑/绑定检查均已实现。

本地 **4/4 Release、30/30 Python** 通过，含 1/2/4-rank 节点 Schur、非零→零→非零
更新、奇异恢复和双线程 FSI。FSI 独立回放确认 34 次正常求解、3 次预期失败，83 接受步；
真实缩步、端口跨后端重启及第二批线程故障路径成立。14 次历史 HDF5 文件精确回放新通过，
70 份原件哈希与已提交归档一致；没有重新运行其物理求解。

首轮源码 CI 42/43 通过，唯一失败来自 MPI stderr 半行前缀导致注入标记解析漏读；原始
日志证实 worker 1/team 2/batch 1 并按预期 fatal 终止。测试解析修复 `8e6c013` 先同步后
定向复验，8/8 Python 与双线程 FSI 1/1（37 次求解）通过，生产代码和接受门槛未改。
最终源码 [CI 45769962561](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45769962561)
实际 **43/43 Release、44/44 Python**，0 failed/skipped/复用，增量验收收据成功。

新旧二进制配对 **16 runs、80 步、160 修正**，96 状态与861哈希断言独立复核通过。
同分区场/历史差均为0，最坏真实残差/原门槛0.0933858014；迭代轨迹不变。
单rank线程批次58→29，MatZeroEntries两档均少9次；全程序MatAssembly未减少。
2rank线性时间配对中位−4.49%，范围[−13.28%,−3.67%]；wall−6.42%，范围含+14.38%，
峰值RSS中位+1.08%，不作普遍整程序加速结论。

[完整命令、来源与证据](../research/data/hpc-followup-2026-11-26/README.md)及
[未发布草稿](../../website/drafts/hpc-fixed-structure-refresh.md)。源码 CI 和最终四项检查、
合并按 GitHub 记录核实；文档提交只复用不受影响证据。没有新增全量、Debug、旧 PETSc、
多节点或百万自由度验证；前五项优化的既有规模边界继续有效。

## 2026-11-26 · HPC-06：自适应 PC 重试预算修复完成

GitHub 已核实五项优化的 [PR #55](https://github.com/saitoasukakawaii/EONSim-new/pull/55)
合并于 `2d0e9b79`；其最终 head 四项检查成功，75 项数值证据复用来源清楚。本次补齐其
原先仍写“未验证”的 PR 描述，并在三路独立复查中发现自适应 PC 恢复的求解级预算漏洞。

[PR #56](https://github.com/saitoasukakawaii/EONSim-new/pull/56) 源码与回归测试
`bce292a1870c38686e44514e2879009ebb9a736a` 已先同步远程、核对完整 tree，再构建验证。
第二次 SNESSolve 仅取得剩余 Newton 与 PETSc 计数的函数评价预算；原始物理接受基线保持，
实际命令行上限保留，原预算在重试后恢复，成功会话可继续复用。

新测试链接旧 main 实现确实失败；修复后本地 **5/5** 定向 Release、1/2/4 rank 通过。
两档动脉直接/aggregate/adaptive **6/6 runs、24 步、48 修正**，独立重读原日志与五场，
最大真实残差/门槛 **0.745355513**，五场最大归一化差 **4.68297e-13**，原门槛不变。
源码 CI 实际 **17/17 Release** 通过（0 跳过、0 复用）；最终文档检查只继承不受影响证据。

[命令、失败与独立审计](../research/data/adaptive-retry-budget-2026-11-26/README.md)。
预算故障由定向非线性回归触发，动脉重建重试为 0；本轮没有新的性能结论。HPC-05 的
AMG/MPI/SIMD/HDF5 性能与规模边界继续有效；其历史证据复用，本次未重跑。

## 2026-11-26 · HPC-05：五项优化实现、验证与独立审计完成

从已合并 #54 的 `main@f8dbd699` 接续，交付 [PR #55](https://github.com/saitoasukakawaii/EONSim-new/pull/55)。
生产源码 `27889707a3c650d532c2845b2f6da7fc5d2324d4`；最终验证驱动 `ceaa680c`。
生产与仓库驱动改动均先推送、核验完整 Git tree，再构建/运行。合并状态以 GitHub 为准。

完成有界语义聚合及 `PᵀAP→GAMG`、owned/halo ghost 重叠与稳定合并字段归约、AD SIMD
与融合累加、有界自适应 PC/USER Schur 更新、parallel HDF5/XDMF 结果输出。新 AMG、
overlap、自适应、HDF5 保持显式选择；完整 J、真实残差与物理接受标准保持。

本地首轮 **15/15** 定向 Release CTest，漂移修正后 **3/3** adaptive 重验，21 项 profile
Python 通过；真实 FSI **37 次运行均符合预期（含 3 次预期失败）**，覆盖双线程、端口、
重启、实际回退及故障排空。
SIMD **20 测量配对** checksum 完全一致，核时间配对中位下降 **30.99%～34.58%**。
MPI 同二进制每步字段归约 **6→3**、ghost 阶段中位 **−41.34%**，整程序 wall 范围跨零。
组合装配及 MPI 的 40 runs/200 步/400 修正、240 保存状态和 2,304 哈希断言独立回放通过。

AMG 网格研究 **112/112 runs、560 步、1,120 次修正**，703～17,839 DoF、1/2 rank。
实际 USER 更新 **10→2–3**，完整 J 始终 10；n8/2-rank fresh/adaptive 配对线性中位
**−27.85%**、wall **−13.35%**。Fresh aggregate 并非普遍比旧 twolevel 更快，迭代仍随
网格增长。独立回放 672 保存状态、5,998 哈希断言通过，不宣称 mesh-independent。

完整动脉曾发生估计残差已收敛而显式残差比为 **1.2089702** 的真实失败，原件保留。
共同外层请求由 5e-11 收紧至 1e-11，原 `max(1e-23,1e-10*rhs)` 验收不变；唯一一次
修正后的 quick/full **36/36 runs、312 步、624 次修正**通过，最坏比 **.8439101351**、
五场相对峰差 **7.5813e-12 < 2e-6**。32 步仍刷新 61/62 次，动脉计时无统一收益。

HDF5 小实算 **8/8**、14 次精确比较和 ParaView 10 入口通过；较大 n32 输出24 runs、
6 次精确比较覆盖19.66万体单元。1/2-rank output 相对 ASCII 中位 **−73.22%/−44.73%**，
却比现有 binary 慢，保留可选。没有多节点或并行文件系统性能结论。

源码 `ceaa680c` 的 [Core run 45748579007](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45748579007)
实际 **75/75 Release、0 failed、0 skipped、0 复用**；选测阶段六组 Python 共 **75/75** 通过。
selection、Release、receipt 三项成功，merge checkout 为 `10bfcd6e4aaa2d592791bdb67cb08ef172189233`。
[Website check 45748578957](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45748578957)
成功，但该源码 head 没有网站改动，实际安装/构建步骤跳过，不声称新增 VitePress 构建。
最终证据/文档提交再核对最新 head 的四项必需检查，不把复用的 source 执行记为重新运行。

[完整来源、失败、命令、计时及独立审计](../research/data/hpc-five-track-2026-11-26/README.md) ·
[未发布草稿](../../website/drafts/hpc-five-track-optimization.md)。本地未运行全量、Debug 或旧 PETSc。

## 2026-11-26 · FSI-PC-04：实现、参数对照与独立审计完成

从已合并 PR #53 的 `main@858f021a34ff5bd178287430d8cd45e52ec19f48` 接续，交付
[PR #54](https://github.com/saitoasukakawaii/EONSim-new/pull/54)。最终生产源码与驱动为
`88e6c3359b742735877177eb4584b987caae1790`；所有实现/修复均先同步远程，再执行构建或算例。
合并状态以 PR 的 GitHub 记录为准，不将证据/文档提交计为新数值执行。

完整联合速度块增加可选 scalar GAMG，twolevel 增加真实固体参考旋转粗空间，补齐
owned/alias/约束/空 rank 语义、main/inner/upper 配置与 Galerkin 数值更新。
`gamg+rigid` 明确拒绝：不规则 scalar 聚合上的多向量局部秩不由全局正交保证；
未实现 packed-vector 辅助空间，不声称完整向量弹性 AMG。默认 recipe/粗空间保持。

本地 a7e0 源码 **7/7** 定向 CTest 与两种新路径的实际缩步/重启通过；最终 88e6 仅补报错前
刷新、计时/取消清理，重编 eonsim 后受影响 COO **1/1**、进程控制 **9/9** 通过。
此前不受影响的代数/RCR/retry 复用本轮通过证据，88e6 本地未重跑；未执行本地全量、Debug 或 3.19.6。
最终 88e6 [源码 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45741570996)
实际 **56/56 Release + 10/10 Python**、三项 core jobs 及网站检查成功；后续证据提交不计新执行。
初始 GAMG setup 顺序失败、远端故障标记交错及 timeout 轮询计时问题均保留原件与修复依据。

最终动脉 **78/78 runs、656 接受步、1,282 次线性修正**，含 8 条完整 32 步轨迹和
30 次 `rho_s/rho_f=1/.1/.01 × dt=1/32,1/128` 对照。独立 raw/log/owned-VTU 重放通过；
最大真实残量/门槛 **0.6010255**，最大五场相对峰值差 **2.6171e-9 < 2e-6**。
另保留 a7e0 的 20 次筛选与 1ab 的 8 次中间准入，不混入最终重复计时样本。

细网格 twolevel rigid 的 32 步外迭代 **5,445→5,050**；三个四步配对 wall 变化中位数
**−10.79%**，范围 **[−13.14%,+0.44%]**。粗网格无收益，GAMG 两档配对 wall 中位数
**+5.35%/+4.83%**。两项保留可选，不作稳定普遍加速结论。
[完整来源、命令、失败与审计](../research/data/fsi-block-multilevel-2026-11-26/README.md) ·
[未发布草稿](../../website/drafts/fsi-reference-modes-and-gamg.md)。
证据仅共享单机、性能 1/2 rank、部分正确性 4 rank；不声称多节点/GPU/大规模验证。

## 2026-11-26 · FSI-PERF-03：实现、验证与性能审计完成

从已合并 #52 的 main `2dcb06c26a0359175e4f5a771d5bbff6dfc928af` 开发，生产源码及候选二进制为
`7e8868e433fb0040806a6faf3ba8cd289a2aa3f1`；带权实验驱动为 `3e366c8`，输出校验修复为 `7d86f38`。
均先推送再运行。本记录核验时 [PR #53](https://github.com/saitoasukakawaii/EONSim-new/pull/53)
为 open / Draft、head `7d86f38`，尚未合并；开发与验收已完成，最终证据提交的四项必需检查通过后
按用户授权执行受保护的 head-locked squash，交付/合并状态以该 PR 的 GitHub 核验为准。

完成压力解析列与 AD 28→24、紧凑物理块 AIJ、64-cell 批次持久线程团队及异常传播、
最终验收/原始反力共用一次独立新组装、Jacobian-only 路径跳过无用残量 COO 发布。
合资格 Schur 会话支持首次切线一次性消费和后续起点延后，报告实际 J/USER 更新及 rank-local 成本；
离线分区采用稳定分桶/前缀编号、显式成本和带权身份保护，VTU 支持默认 ASCII 紧凑边界、
可选 UInt64/LittleEndian raw binary 与关闭边界。完整跨场导数、贡献次序、物理门槛和 collective 失败语义保持。
[实现与控制项](FSI_RUNTIME_OPTIMIZATION.md)。

本地 PETSc 3.23.7 Release 定向 **17/17** 通过。源码 [7e CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45711876709)
实际 **48/48 Release + 24 Python**；[3e 驱动 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45714273854)
实际 **1 Release + 21 Python**，另 **47 项复用原通过证据，本次未运行**；
[7d 输出驱动 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45715315451)
为 **0 项新数值执行 + 48 项复用原通过证据**。未将复用或文档提交计为新数值执行。

四组 FSI 性能证据 **88 runs / 880 接受步 / 1,760 次线性修正**，独立重读 968 个保存状态、
核验 8,502 条文件哈希收据及全部配对统计。最大场差 `4.440892098500626e-16`、历史差
`2.9841559419667343e-15`；初始切线消融两者精确为 0，同迭代轨迹下每次完整 J/USER **30→20**，
wall 配对中位数下降 **12.060%–25.594%**。显式 `10:5,20:1` 在本例 n=8/2 rank 的 wall 下降
**10.585%**；默认路径收益混合，COO 双线程单 rank wall 中位数 **+3.900%**，不作普遍加速结论。

输出 **32 runs** 的 84 VTU / 28 PVTU 独立解码与源网格对照通过；同紧凑边界下 binary 相对 ASCII
的 output 时间在 1/2 rank 分别 **−81.338% / −82.010%**，字节却 **+0.815% / +3.060%**。
离线 prepare **24 次**，2/8/32 分片的 **168 对 P1 HDF5** 内容对照通过；这不是 32-rank 求解或 P2 证据。
原 IO driver 的 `KeyError('reason')` 及 exit 0 / `CONVERGED_RTOL` 原日志保留，7d 推送后只重跑 output 段。
[完整来源、失败与独立审计](../research/data/fsi-runtime-2026-11-26/README.md) ·
[未发布知识草稿](../../website/drafts/fsi-runtime-cost-and-output.md)。

性能范围为共享单机、1/2 rank、三个测量配对及预热；正确性选测的部分路径另覆盖 4 rank。
各阶段 rank 最大值不能相加为 wall，输出时间不含 fsync；前两组未记录历史分区 shard 哈希的限制已保留。
本地未运行全量、Debug 或 PETSc 3.19.6，未声称多节点、GPU 或任意生产网格的普遍收益。

## 2026-11-25–26 · FSI-PERF-02：实现、验收与性能闭环完成

从已合并 PR #51 的 main `4e25e2a7b1aa921dc473fe09cd5f9b3f09d4645f` 开发，
分支 `codex/fsi-performance-completion`，交付 [PR #52](https://github.com/saitoasukakawaii/EONSim-new/pull/52)。
首轮实现 `7f3d12ed6d0a1abc67d5f5606bf644b142a3197f`，最终 COO 行分桶修复
`2b0b30bc2e1b036b8b97c9424cc6d41abd5af105`；两次均先推送、后验证。本记录不声称已合并。

完成默认 AIJ 精确物理图、局部 COO K→U 去重及行分桶、默认固定残量 COO、线性 mesh/解析面载荷移出 AD、
64 单元 OpenMP 批次、SNES/KSP/PC 与字段/诊断缓冲复用，以及 owned 约束和普通 Vec/Mat 最终装配交错。
数值 Jacobian/PC 每次更新，失败后共同销毁会话；不改变方程、时间历史、接受门槛或原始贡献相加次序。
整体 BAIJ 和 interior/halo 双阶段回调已完成适配/成本评估，当前证据下不采用。

本地 PETSc 3.23.7 Release 首轮 **13/13** 通过；行分桶后只复验受影响的 FSI 检查 **1/1**，
31 条命令含 1 个预期失败控制。源 CI：7f3 实际 **51/51 Release、65 Python**；
2b0 实际 **28/28 Release、6 Python**，另 **23 项复用 7f3 通过证据，本次未运行**，总覆盖 51 项。
对应 [首轮 run](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45644776027) 和
[修复 run](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45649236866) 及网站检查成功。

最终性能证据 **80 次运行 / 1,600 步**，含 20 次预热；另保留 32 次中间 COO 运行。
默认 assembly 配对中位数下降 **9.47%–20.34%**；最终 COO 初始化下降 **20.17%–47.72%**、
RSS 下降 **2.13%–8.89%**。细网格单 rank 的 COO 初始化回退由中间版本 +23.03% 修至 −39.90%。
默认细网格单 rank RSS 增加 4.01%；部分 wall 范围跨零，保留显式矩阵 COO/线程开关，默认单元线程仍为 1。
独立审计重读 5,040 个体 VTU、核验 13,787 份文件哈希，最大字段差 6.661338147750939e-16、
最大真实线性残量/门槛 0.00019408852157546064；每步 SNES/KSP=2/2，新版每次 19/20 步复用。

[完整源码/命令/统计/限制](../research/data/fsi-performance-2026-11-25/README.md) ·
[独立审计](../research/data/fsi-performance-2026-11-25/independent-audit.json) ·
[未发布算法草稿](../../website/drafts/fsi-performance-completion.md)。
默认和线程测量保留实际 7f3 来源；2b0 仅改 COO 初始化，未重复不受影响的性能实验。
未运行本地全量、Debug 或 3.19.6，未声称多节点、GPU 或任意生产规模优化完成。

## 2026-11-25 · FSI-ASSEMBLY-01 已合并 PR #51

从 main `f7acccb7a8239c60a2d2be193a158ac430851dcf` 开发，分支
`codex/fsi-assembly-performance`，交付 [PR #51](https://github.com/saitoasukakawaii/EONSim-new/pull/51)。
生产实现及候选二进制为 `df6e9ac63f8b2d47c05b98ac3839c07c28e40a2e`；
最终性能驱动为 `b2ccd96419091c669b8dceae4369c5b255f47f57`。两次均先推送再运行；
该轮交付时为 Draft，现已核实合入 main `4e25e2a7b1aa921dc473fe09cd5f9b3f09d4645f`。

最终预分配 AIJ 直接转移所有权，固定单元行列及 trace 映射缓存，融合残量与 AD 切线，
界面力重放限制到实际相邻单元；新增显式 `-fsi_coo` 压缩贡献计划，覆盖刚体和 RCR。
保留独立 test/trial 映射，逐次刷新变步长权重；物理方程、时间历史和接受门槛不变。
默认仍为 MatSetValues 装配。

df6e9ac 的 clean PETSc 3.23.7 Release 本地定向验收 **8/8 通过**，零失败、跳过或超时，
覆盖图所有权、融合单元、默认/COO、刚体/弹性/Neo-Hookean、RCR、变步长、retry 和 restart；
FSI 覆盖 1/2 rank，共享代数路径的独立流体检查包含 4 rank。
融合单元 48 个方向导数的最大相对差为 `2.23866e-10`；新增 COO 检查最大 owned 字段差为 `4.617972670928339e-13`。

b2ccd 驱动的两套网格、1/2 rank、五步成对基准共 **64 次运行、320 个接受步、640 次线性修正**，
其中 48 次测量、16 次预热。每步 SNES/KSP 次数均为 2/2；默认路径场及历史差为零，
COO 最大场差 `2.220446049250313e-16`、历史差 `1.8158547268845473e-15`。
默认 assembly 配对中位数下降 **2.72%–11.81%**，COO 下降 **30.16%–43.37%**；
COO 四组整次 wall 变化范围均跨过零，细网格单 rank 峰值 RSS 配对中位数增加 **27.81%**，故保持可选。
初始 pilot 的 wall 存在约 50 ms 等待轮询量化；b2ccd 改为阻塞等待与独立 watchdog 后重新测量，原记录保留但不进入最终墙钟结论。

独立证据重放核对 3,328 份运行文件哈希、1,152 份 VTU、384 个保存状态及全部 640 次修正，
未发现最终轨迹或配对统计不一致。b2ccd 对应的 PR merge commit
`ad0cbf5965c6d83e7d578d9ffe549f0e6c84e9b0` 在远端实际执行 **55/55 项 Release 选测**通过，
无历史复用、失败或跳过；选择脚本的 **65 项 Python 检查**及网站构建通过。
[CI 来源](../research/data/fsi-assembly-2026-11-25/ci-source-b2.json) ·
[数值 run](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45632206852) ·
[网站 run](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45632206859)。

[实际命令、性能范围、独立审计与原始收据](../research/data/fsi-assembly-2026-11-25/README.md) ·
[未发布算法草稿](../../website/drafts/fsi-sparse-assembly-plan.md)。
本地未运行全套、Debug 或 PETSc 3.19.6；CI 的 Debug/3.19.6 手动 job 跳过，55 项为实际选测范围。
旧基线没有新的图初始化计时，未宣称初始化百分比加速；共享主机的小网格结果不代表多节点或长时间生产规模收益。

## 2026-11-25 · FSI-PC-03 实现与验收完成：流体响应成本与结构 nodal 近似

从已合并 #49 的 `296246e53d895f29ea3d0f7e5c960dc26b1426dc` 继续开发，交付入口为
[PR #50](https://github.com/saitoasukakawaii/EONSim-new/pull/50)。
新增 `-pc_plan_structure_approx nodal`，以同一流体实体活动速度、压力的混合块逆构造
`P_s = K - G H_F E`；行列平衡、语义分组、共享 USER 矩阵刷新、失败同步及 RCR 路径均已验收。
该矩阵未显示可靠性能优势，保持实验性显式选项，默认结构 P 仍为 a11。

最终默认源码 `c4fb266edec94afbf610cb1379dd1595ed96ae40` 将 added_mass 的完整流体响应和
coupled twolevel 的速度响应改为 PREONLY 各应用一次现有 PC；保留显式 FGMRES 的原迭代预算。
完整根 Jacobian 和物理接受条件不变；结构隐式 Schur 的实际作用随近似流体响应改变，不能称为精确流体逆。

先推送后运行的本地 clean PETSc 3.23.7 Release **9/9** 通过：代数 1/2/4 rank、RCR、
三种 retry、同分区 restart 和 hybrid 物理对照，含新增刚体/弹性/Neo-Hookean nodal 与 quantity-twolevel 变体。
性能比较单独固定生产二进制 `664a623`、驱动 `66b0a62`，**72/72** 运行、12 条完整 32 步轨迹通过。
细网格三样本线性时间中位数：added_mass `44.477524 → 6.506006 s`，twolevel `3.931200 → 0.609956 s`；
外层次数增加，直接法在两套小网格上仍最快。最大真实残量/目标比 `0.5547250921`，最大五场相对峰值差 `3.1382040814e-11`。

独立重放通过 2,635 份文件、72 份日志、1,248 次线性修正、468 份体 VTU；
156 个保存状态的 780 项字段检查含 130 项直接参考自身对照。原解析器的一项漏检保留失败记录，
修复后 25/25 正负对照符合预期。c4fb266 的四项必需源码 CI 均通过：15 项新增数值运行通过，
39 项精确复用历史收据。来源另列在验证索引，不将文档提交记为新数值执行。
[配置与数学语义](FSI_BLOCK_PRECONDITIONER.md) · [收据、原始证据与复现](../research/data/fsi-block-efficiency-2026-11-25/README.md) ·
[未发布算法草稿](../../website/drafts/fsi-schur-response-cost.md)。

按本轮用户授权，合并采用全部四项必需检查通过后的 head-locked squash；合并状态以 PR 为准。
未增加全量、Debug 或 PETSc 3.19.6 验证；单机小网格证据不代表完整耦合 AMG、旋转粗模态或多节点扩展性。

## 2026-11-25 · FSI-PC-02 验收通过，已合并 #49

基线为已合并 #48 的 main `f50a4a4338689c9a065bee30ae4a7f3f52c5002e`。
在 `codex/fsi-block-completion` 完成完整流体消元的 `added_mass` FSI 树、
联合速度两层 Galerkin 校正、独立 Schur main/inner/upper 配置与故障诊断。
压力 nodal 近似保留稳定化和 RCR 项，并在同一语义子树的辅助求解器之间共享数值矩阵。
完整 Jacobian、物理残量、时间离散及非线性接受条件保持原契约。
[配置与适用边界](FSI_BLOCK_PRECONDITIONER.md) · [本轮证据与复现](../research/data/fsi-block-2026-11-25/README.md)。

最终验收 head `b52281d7585ead08e545f29f8d83eca9177e7eac` 先推送、后执行锁定
PETSc 3.23.7 Release；干净工作树的 8 项物理/恢复选测全部通过。
另精确复用 `b8ac03a` 的 `pc_plan_mpi1/2/4` 三项代数 oracle 与 `pc_recipe_restart` 通过收据，
这些不记作 b522 的本地新运行。b522 源码远端 CI 的 53 项 Release 选测、58 项 Python 检查、
选测与证据收据均通过；网站 Build VitePress 与草稿隔离检查也通过。
[源码 CI 元数据](../research/data/fsi-block-2026-11-25/ci-source-b522.json) ·
[数值与收据 run](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45606963270) ·
[网站 run](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45606963330)。

动脉管 60 次运行全部通过；其中 12 条完整 32 步轨迹的 768 次 Newton 修正通过真实残量门槛。
全部样本最大真实残量/目标比为 `0.5600385064`，最大相对场峰值差为 `1.0712628633e-11`。
两套网格的交替计时仍以直接法更快，不把新增粗校正或完整流体 Schur 等同于普遍加速。
历次代数失败、b8 物理批次 5/7、retry 线性精度诊断及未采用的性能选项均保留原证据。
为保留新增 32 步与计时覆盖增加了执行时间预算，未放宽物理或数值接受门槛。

本地实现、针对性验收和源码审查完成，PR #49 已合并至
`296246e53d895f29ea3d0f7e5c960dc26b1426dc`，由下一任务开始时从 GitHub 核实。
未运行全量或 PETSc 3.19.6；最多单机 4 rank 的证据不代表多节点生产规模、
完整耦合 AMG、旋转近零空间或网格无关收敛。

## 2026-11-24 · 弹性管瞬态、血管端口与装配

同一张 48/4/4/6 四面体网格上，两个求解器对人工厚壁管的左端面积增长给出 0.073399% 和 0.064489%。两者相差 0.008910 个百分点，即该载荷静态 Lamé 膨胀量的 4.0975%。逐项控制定位到稳定化系数、端面约束和空间分辨率。改用相同的正四面体参考度量，两个非线性程序给出 0.0646177% 和 0.0646149%，独立同网格线性 DAE 给出 0.0646137%。[分母与离散算子](../research/data/fsi-linear-transient-2026-11-24/tet-order.md)

把半径、物性和时间一起作严格相似变换，八个时刻的全场结果按理论比例复现。另用内径 20 mm、壁厚 2 mm、长度 120 mm、弹性模量 0.4 MPa 的直管作独立对照，80 Pa 双端升压下，两程序的粗网格端面扩张为 0.18680312% 和 0.18680355%。同一根管改成流量入口与 RCR 出口后，1 Hz 出口流量振幅随轴向网格由 6 层加密至 48 层，从入口振幅的 85.78% 降至 81.20%，圆形子午面参考为 80.00%。[尺度与升压](../research/data/fsi-linear-transient-2026-11-24/scaled-tubes.md) · [有均值与无均值的灌流](../research/data/fsi-linear-transient-2026-11-24/perfusion.md)

单体 FSI 支持独立的多出口三元 RCR、各出口下游压力、参考法向组织弹簧和阻尼。固定平面的出口可沿全局法轴约束并在面内变形。定流量圆形入口支持空间转向及周期采样曲线。固定网格流体压力、FSI 压力牵引和下游储液压力均可由采样曲线驱动。独立方程、接受步数据、续算、拒绝步与 MPI 对照分别归档。[端口与分叉](../research/data/fsi-rcr-2026-11-24/README.md) · [面内移动出口](../research/data/fsi-rcr-2026-11-24/planar-outlets.md) · [下游压力](../research/data/fsi-rcr-2026-11-24/reservoir-pressure.md) · [弯管](../research/data/fsi-rcr-2026-11-24/curved.md) · [组织支撑](../research/data/fsi-wall-support-2026-11-24/README.md)

接口力重算、流体/ALE 切线、结构切线、装配与 PETSc 预条件各有分项计时。解析 Tet4 矩的开发保留了前后版本的真实节点场和线性收敛记录。质量历史现复用上一个接受步体积并合并阶段与端点的归约。四十组前后配对的节点场和输出历史逐项一致。[核与装配成本](../research/data/fsi-phase-costs-2026-11-24/moments.md) · [质量历史计时](../research/data/fsi-phase-costs-2026-11-24/mass-history.md)

在 20 mm 管上，直接解与分块迭代的全场结果逐节点复核。24 扇区网格上，改用外层 MGS 后，1 和 2 个 MPI 进程的 64 次 Newton 修正均满足实际矩阵残量界限。48 扇区网格的单进程复核同样为 64/64。原版 svFSILS BIPN 在粗、细网格上分别有 92、117 次报告收敛时未达到其自身缩放矩阵的残量要求。提供了两套可直接运行的输入、PETSc 选项和逐修正原始记录。[EONSim 场分块与可运行算例](../research/data/fsi-linear-transient-2026-11-24/arterial-solvers.md) · [svFSI 的停止准则](../research/data/fsi-linear-transient-2026-11-24/bipn-residual.md)

关闭父支入口，用两端储液压力差驱动刚性 T 分叉。独立三维混合有限元逐步复现了双端流量。网格 2 上仅把固定 PSPG 系数由 0.0025 改为 0.01，1 Hz 的终端流量振幅就增加 52.31%。弹性分叉另以两个端面和壁面的带符号通量核对储量。[分叉导纳和壁面储量](../research/data/fsi-rcr-2026-11-24/junction-harmonic.md)

[#46](https://github.com/saitoasukakawaii/EONSim-new/issues/46) 的镜像核查现从实际 VTU 位移重算七个内腔截面。原场解通过，单点改值、缺截面、错位置和错时刻四个负例均失败。[复算与四个负对照](../research/data/fsi-smooth-load-2026-11-24/reflection-negative-controls.json)

本分支完成了 #46 的镜像截面复核。从两域节点场重算七个截面后，原始计算通过，单点应变加 0.001 与另外三种损坏输入均在相应检查处被识别。[原始场与负对照](../research/data/fsi-smooth-load-2026-11-24/README.md#independent-mirror-audit-of-the-bore-area) · [问题记录](https://github.com/saitoasukakawaii/EONSim-new/issues/46)

PETSc 3.23.7 Release 通过仓库脚本编译。62 项增量 CTest 均有通过记录，其中 56 项取自编译输入完全相同的干净检出，6 项取自最终日志改动后的独立运行。另有 54 项 Python 测试通过。两轮大组选测中出现过周期算例进程信号和限时退出，逐项收据保留了这些失败及其复测结果。[验证来源、退出状态与耗时](../research/data/fsi-smooth-load-2026-11-24/release-validation.md)

## 2026-11-24 · 单体 FSI 的受压面功率与第一秒面积响应

从主线 `951064d` 实现可选的阶段/终点标签历史，修复短时间步下惯性插值的消减误差。12 个 EONSim 工况完成 56 个接受步，端面压强的场重算最大差 1.22e−17 Pa。固定版本 svFSI 的独立重建重放了 0.25 s 对照，并补齐 0.125 s 阶跃响应。1 s 截面面积应变的最大程序间差在三个步长上为解析稳态应变的 5.321%、8.429%、9.028%。36 项 Release 增量检查通过，最终源码 `3697204` 的四项端面检查通过。[算例与验证](../research/data/fsi-pressure-faces-2026-11-24/README.md)

## 2026-11-24 · 网站知识选编送审

以 `5781ae0` 为内容基线，整理 34 篇技术草稿。拟展示四篇证据型专题及教程和一份 50 项开源软件指南，页面、原稿与归档见[编辑目录](../../website/drafts/README.md)。本地验证包括生产构建、公式与图表、草稿隔离、Womersley 归档复算，以及教程指定的 5 项 P2 Release 检查。网站内容通过独立 PR 审阅。

## 2026-11-24 · 开源 HPC 复查与 Tet4 黏性积分

测量基线为 `89a1a3d`，提交审阅时已同步合入 #41 的主线 `f7ec770`。数值提交 `4095e4b` 已在本地完成。PETSc 3.23.7 Release 的 9/9 项通过，独立合成 #41/#42 和新切线的圆管回归 2/2 通过。历史精细网格、外部求解器结果沿用两 PR 的归档。单进程固定网格流体单元核配对时间 −29.6%，整次墙钟 −2.6%；弹性 FSI 整次墙钟暂未显示稳定收益。[调研与后续验收](../research/HPC_UPSTREAM_REVIEW_2026-11-24.md) · [原始配对数据](../research/data/tet4-viscosity-2026-11-24/pairs.json)

## FSI-PROD-02B / 2026-11-20

基线 `89a1a3d` 已含稳态刚性管 PR #38。新增固定网格标签压力的正弦加载及接受步通量、压力历史。
48/8/12 网格的 Womersley 流量幅值误差 1.5047%，相位误差 0.2858°，波形相对 RMS 误差 1.5864%。
同网格与固定版本 svFSI 的复数流量差为解析幅值的 2.0395%，粗网格为 8.7814%。
端面压差幅值在该网格上偏低 7.58%。固定 48 扇区细化径向和轴向后，流量幅值误差降为 0.7554%，端面压差幅值偏低 5.68%。
细网格的跨程序复流量差为 1.3046%。固定 τ 的时间加密观测阶为 1.960 和 1.991。
1/2/4 进程的终点压力分量最大差为 1.11e−18 Pa。静压弹性壁对照由另一项工作提交审查。
[刚性管 PR #41](https://github.com/saitoasukakawaii/EONSim-new/pull/41) · [弹性壁 PR #42](https://github.com/saitoasukakawaii/EONSim-new/pull/42) ·
[复现与原始证据](../research/data/womersley-2026-11-20/README.md)

## CI-DEBUG-ON-DEMAND / 2026-11-13 / review

按用户要求改为 Release-only PR 增量数值 CI；Debug 由手动工作流专项启动。receipt 与历史复用只认 Release；自动合并改为四项必需检查并拒绝仍要求旧 Debug 的分支保护。未改数值模型、容差或 CTest 清单。源码修改不代表 CI 已通过；以 PR Actions 为准，分支保护仍需管理员确认。

## FSI-PROD-02C / review / 2026-11-20

Added radial wall refinement, analytical Lamé and coupled hydrostatic
benchmarks, full moving-volume reconstruction and a pinned external FSI
comparison. The finest isolated wall gives 0.1894% radius/area error and
0.0800% displacement L² error. The 72-sector monolithic BE solution gives
0.5684% area error. On 48 sectors the matched EONSim/svFSI equilibrium
area differs by at most 0.0000227% of the analytical expansion. The
external singular predictor and failed fine GMRES attempt are archived.
Complete step histories at 48 sectors show transient discrepancies up to
9.947% of the static expansion despite close equilibrium agreement.
[PR #42](https://github.com/saitoasukakawaii/EONSim-new/pull/42) · [Initial Release CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/44723204965) ·
[Equations](PRESSURIZED_ELASTIC_TUBE.md) · [Data](../research/data/lame-wall-2026-11-20/README.md)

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


## FSI-PROD-02A / PR #38检查通过 / 2026-11-06

PR #36、#37 已合入 main `dc378529538259567a78cea9820a202a6187809c`，下方review为历史。
分支 `codex/fsi-tube-qualification`、实现 `a0d228764850fa838229acb6a6e613933070490f`：
同一流体标签的互斥分量混合边界、几何不变的四面体加密和刚性稳态流量基线。
11个串行状态和1/2 rank对照；48边形流量误差1.264676%，12/48边形末档变化
0.410813%/0.024769%，MPI场差2.78e-17、最大净通量4.12e-17。首轮level-2未通过，
保留原结果、门槛不变，追加加密后通过。压强误差仍3.993089%，仅完成流量增量，
PROD-02整体未完成。Debug三项、Release最终两项+复用首轮regions、Python3+26项通过。
[完整证据](../research/data/rigid-tube-2026-11-06/README.md)；
[接口/复现](RIGID_TUBE_QUALIFICATION.md)。本地验收与自审完成；
[PR #38](https://github.com/saitoasukakawaii/EONSim-new/pull/38) 已创建，待审查，未合并。
云端PETSc3.23.7 Debug/Release各26/26、Python35项、网站与增量证据检查全部通过，
数值测试零失败/零跳过；[云端记录](../research/data/rigid-tube-2026-11-06/cloud-ci.json)。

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

PR #35 已由远端合并，基线为 `815755eb15ffb63299487e8f9163ddc9d242a2f2`；下方“未合入main”为历史。完成有界修复 FSI-QA-01：质量预算拒绝非有限初始状态、非正体积/接受步长及累积算术溢出，源码 `80571b102e31dd2e7664a64a39a92efc8402045c`。26项相关Python检查通过；9组归档时间研究的22400条接受步重新分析，36个预算值与原收据精确一致。未重跑C++/PETSc/MPI求解；默认τ数值资格仍未完成，不改变原数值结论。独立分支 `codex/fsi-mass-history-validation`，尚未合并。


## FSI-NEXT-03 / PR #35验收通过 / 2026-11-05

固定τ=.05的n=2/4/8、dt=.001/.0005六状态分别在77/88、39/49、31/31周期达到连续三周期判据。
全部完成三个十周期尾项区间和两周期真实100相位采样；时间/瞬态/采样预算的逐字段最大比分别为2.765560%、0.589428%、0.001042%，均严格小于10%。
空间五场差均递减，但观测阶不统一，不能宣称全场二阶或连续模型渐近误差已证明；默认随dt变化的τ候选仍未通过。
18个可恢复包迁移后核验49305文件，实际尾项与完整预算重算完全一致，原receipt未改写。
全部周期与追加研究审计77100行接受历史，质量/流量/正几何和100相位边界约束通过。
本机构建及fsi_periodic 1/1（含1/2/4 rank）、迁移修正e4bda86的6项检查通过；其余未受影响历史检查复用，本机未重跑。
本地验收与自审完成；[PR #35](https://github.com/saitoasukakawaii/EONSim-new/pull/35)已创建，[云端数值CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/42049457299)主锁Debug/Release各29/29通过，零失败/零跳过；54项Python检查与[网站/草稿隔离](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/42049457283)通过。状态review，未合入main，不自动合并。[本轮证据](../research/data/fsi-next-03/local-recovery-2026-11-05/README.md)。

下列FSI-NEXT-03尚未完成/未创建PR描述为历史检查点，不覆盖本节状态。


## FSI-NEXT-03 恢复计算

2026-11-04 已从远端 a67f329 恢复同一分支，核对 main 仍为 4f3a995。默认三网格归档逐文件校验通过（923/743/678 个文件），重新审计 8600/5000/3700 条接受步。使用仓库 restore.sh 和 run.sh 恢复 PETSc 3.23.7 Release，所得可执行文件 SHA-256 为 b4de28ffc6481701b533ec4772f4f0f604cfc18bc15bc63c858ebebae38352da。单一 MPI 队列的 fsi_periodic、fsi_flow、fsi_inlet、fsi_pressure_state 均通过。旧固定 τ 算例缺少原始场和 checkpoint，固定 τ=.05 的三网格与两步长研究从初态重算。完整误差预算、证据审查及 PR/CI 仍待完成。

## FSI-NEXT-03 环境中断检查点 / 2026-11-03

执行环境被标记 unavailable，exec-server恢复超时；当前无法确认后台进程存活。不是预算耗尽，也不是整体完成。最后完整远端源码/证据检查点20ac3af；本提交通过GitHub API保存断开前已验证的两项Python修改和恢复记录。未创建PR。

默认稳定化n=2半步长dt=.0005在136周期达到周期判据，但20相位压强场差0.08908已超过末档100相位空间差0.03899的10%；候选拒绝，阈值不变。默认tau显式依赖integration_dt，时间加密同时改变稳定化；不能把全部差异解释为积分截断误差，也不据此宣称程序错误。固定tau=.05的三网格、半步长、尾项和100相位对照已排入单一MPI队列，尚未取得完整结果。n=4默认半步长最后确认在第28周期。

旧队列重复启动造成额外Release回归4项OpenMP启动断言失败、3项通过；失败日志在本地duplicate-worker-release，尚未确认推送。旧worker已退出，4项串行补验已排队。底层断言及旧描述符再次出现的精确原因未证实。n=4跨构建完整周期重放全部场差0；固定tau n=2旧状态7700行完整历史、压降/质量/几何/无滑移独立审计通过。断开前执行 `python tests/test_fsi_space_metrics.py`，5/5通过，包括新增固定tau一致性与不一致拒绝；不代表完整数值预算通过。

恢复顺序和未上传证据见 `docs/development/FSI_NEXT_03_RECOVERY.md`。恢复环境后继续同一分支，全部验收/证据/审查前不创建PR。

## FSI-NEXT-03 三网格周期状态已取得，预算验证继续

默认稳定化n=2/4/8分别在86/50/37周期达到完整场连续三周期判据；独立补查的压降三周期判据、无滑移/界面相容和完整接受历史质量/几何检查通过。20相位初步空间场差均递减，实测阶0.81–2.29，不能宣称全场二阶或已进入统一渐近区。三个状态的可恢复归档均逐文件SHA核对通过。

新Release构建对n=8完整周期重放，最大字段相位RMS差3.83e-14（门槛2e-9）；Release相关7/7通过。随后增加源码指纹和精确压降相位检查，已排入单项控制器回归。n=4/n=8追加周期、三网格半步长和100相位正式预算继续；无PR，整体未完成。

## FSI-NEXT-03 当前连续验证

已保存远端检查点 `4119d86`；此后补充完整接受历史终点校验、100相位正式误差预算审计和可恢复证据归档。时间矩阵原数据经完整性加强后重新分析通过。n=2三个追加十周期块完成，经验收缩率0.54–0.57；n=4追加计算继续，n=8第35周期首次通过完整场阈值，尚不构成连续三周期通过。n=2归档923文件SHA逐一核对通过。半步长三网格、剩余误差预算、最新负例回归和最终审查仍未完成，无PR。

## FSI-NEXT-03 时间精度与质量预算已验证，空间研究继续

本地基础提交 `96f232f`，后续改动尚在同一分支实施。三格式完整第二周期的时间精度矩阵已通过：BE 最小受检阶0.864，BDF2 1.882，generalized-alpha 1.981；参考加密差占最小候选误差3.17%–3.21%。累计质量预算的最大误差阶分别约1、2、2。它们是固定tau、n=2的瞬态验证，不替代稳态空间研究。原始配置、压缩CSV/日志和第二周期场已归档 `docs/research/data/fsi-next-03/time-accuracy-final/`。

新增可选 `fsi.checkpoint_interval`，默认仍每个接受步保存，指定停止点/最终接受步必保存；周期研究仅需每周期保存。仓库编译脚本完成 Debug 7/7 受影响回归，证据 `cadence-debug/`；后续纯Python相位采样/压降检查仍继续针对性验证。默认稳定化n=2已在第86周期通过，n=8仍在运行；从已收敛状态追加周期的瞬态估计和真实100相位输出复核正在实施。没有创建PR，也未声称48小时预算耗尽。


## FSI-NEXT-03 连续实施进展（未整体完成）

完成完整场参考体积加权周期比较、实际时间插值（禁止外推/大间隙）、周期checkpoint续算及定义/历史拒绝、独立Tet4移动体积与通量oracle、跨网格P1比较初版。Debug/Release新增fsi_periodic各1/1通过，涵盖1/2/4 rank、恢复、未收敛和修改定义拒绝；后续相位插值改动仍需针对性回归。固定tau n2第77周期、默认tau n4第50周期达到连续三周期1e-3判据，不能混合作为空间序列。

首次60周期上限正确拒绝；并行续算遇PMIx初始化及LLVM OpenMP启动断言，改用独立临时目录、串行MPI研究与PID隔离，保留失败日志。发现两段持久CSV尾部缺失：从相同初态/物理checkpoint真实重放，重放终点全部比较字段与原快照差为0，已有重叠行一致，保留原件后恢复完整历史；精确文件截断根因尚未确认，不归咎于求解器或平台。

时间粗矩阵及首轮加密仍有BE固体速度未进入渐近区，门槛未放宽；继续加密时间步和独立参考。完整网格序列、时间/瞬态10%污染、相位采样、最终复核和PR/CI未完成，无PR。可复用知识草稿：website/drafts/fsi-periodic-state-and-error-separation.md（未发布）。

## FSI-NEXT-03 启动检查点

已核对 PR #33 合入 main `4f3a995`；其下方未合并表述保留为历史。用户授权48小时计划实施，独立分支 `codex/fsi-next-03-periodic-convergence`，状态 in_progress。首先核查周期剩余瞬态和稳定化尺度；尚无新的数值通过或收敛结论。全部本地验收与审查完成前不创建PR。验收清单及剩余项见 CODEX_TASK_QUEUE.md。

更新时间：2026-11-03（Asia/Shanghai）

## FSI-NEXT-02 已合入检查点 / 2026-11-03

实现 `9bde79765ee57a2c42eb2964ac8297ec6246e3a7`，基线 main `b2755b6`，独立分支 `codex/fsi-next-02-periodic-flow`。周期离散总流量入口、无滑移弹性壁通道与独立表面/体积质量诊断已实现，本地验收和自审完成；[PR #33](https://github.com/saitoasukakawaii/EONSim-new/pull/33) 已合入 main，合并提交为 `4f3a995de45dc1221a5303d7ed8a8a0104bd9f2e`。
[数值CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/41626424335) PETSc 3.23.7 Debug/Release 各29/29通过，零失败/零跳过；[网站/草稿隔离](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/41626424264)通过。Debug/Release 新 flow 各1/1与旧入口/压力各2项通过；三时间格式、1/2 rank、恢复、非法输入、整体Jv、真实9次缩步重放及零形状拒绝均有证据。
Release 六周期、三网格/三步长最大阶段质量残差3.08e-16；累计体积误差随dt减小。空间渐近收敛及严格周期稳态尚未证明，不作性能或大规模结论。[能力说明](FSI_PERIODIC_FLOW.md)、[完整验收与失败记录](../research/data/fsi-flow-2026-11-03/README.md)。

## 历史集成交付：G0B → G0 → G5 → G1 已合入 main

[PR #23](https://github.com/saitoasukakawaii/EONSim-new/pull/23) 已合并，main实现提交
`9cc2e102e8e32f929de1c9a790c1ae527b931fa2`，功能分支最终源码`9e5a1eddf06a02f5e64201d3eff2d55638ddbf13`。
G0B/G0/G5/G1及本整体任务完成；INFRA-01最终集成验收也已补齐。

- DoF语义、独立代表/重建、owned/ghost、存储、物理验收与PC树分离；physics/quantity/hybrid真实PETSc路径验收通过。
- BE、变步BDF2、一阶/二阶generalized-alpha接入各适用独立场、ALE和单体FSI；共同stage、完整链式切线、accepted历史、拒绝与checkpoint已验证。
- Gmsh2.2/4.1 ASCII规范化、Tri3/P1、Quad4/Q1及相容混合二维Poisson/扩散、命名材料与D/N/Robin、纯Neumann、并行分区/输出/重启闭环完成。
- 用户授权WSL2本地Debug/Release各60/60、兼容锁13/13；最终源码109份哈希由独立审查逐份核对，所有测试无失败/跳过。
- [PR云端数值CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/41199182613)同样60/60/13通过，
  [push CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/41199162462)成功，
  [网站及草稿隔离](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/41199182529)成功。
  GitHub合并预览tree与功能提交完全一致；[交付证据](../research/data/fem-integration-2026-10-31/delivery-ci.json)。

用户入口：[DoF与PC](DOF_AND_PC_GROUPING.md)、[时间支持矩阵](TIME_INTEGRATION.md)、[二维标量](SCALAR_2D.md)、[完整验证记录](FEM_INTEGRATION_VALIDATION.md)。
验证最多4rank；没有生产存储重排、二维流体、三维混合体或跨分区重启。G2/G4只实施必要子集，其它阶段仍deferred。
G0性能72样本对应原检查点，小问题直接解更快；没有新的G1性能结论。知识文章保留website/drafts，不发布。
后续只能按具体需求领取新任务，不能把本任务完成解释为G0–G8全部完成。

## 项目基线

- 仓库：saitoasukakawaii/EONSim-new
- 当前 main：`4f3a995de45dc1221a5303d7ed8a8a0104bd9f2e`（FSI-NEXT-02 / PR #33 合并提交）。各历史任务的原始基线与证据仍按对应章节保留。
- 软件：C++17、MPI、PETSc、三维 Tet4/P1 多物理场及 Tri3/Quad4 二维标量有限元求解器。
- 已交付主线：P0–P8 与 B0–B5 小算例基线；不代表已完成大规模生产扩展。
- 公开知识网站：website/，VitePress；只有合并到 main 的正式栏目内容进入生产网站。

## 当前研发状态

| 工作流 | 状态 | 说明 |
|---|---|---|
| EONSim 核心求解器 P0–P8 | 已交付基线 | 当前已验证最多 4 MPI ranks，不等于大规模生产验证 |
| 网站与知识生产基础设施 | 已合并 | PR #2、#3、#6 |
| PETSc 生命周期与多步 setup 基线 | 已完成 | PR #4、#7、#8；持久化 NonlinearSession 暂缓 |
| 重复线性求解 KSP 所有权 | 已修复 | PR #9；成功、失败、恢复及 1/2 rank 回归通过 |
| Newton 缩放规格 | 已完成审查 | PR #10；可选完整坐标缩放仍 deferred |
| Schur/GAMG 网格测量 | 已完成 | PR #11；小规模结果不外推大规模性能 |
| 求解器层级算子尺寸 | 已实现并合并 | PR #12；Release/Debug 针对性测试通过 |
| 非线性装配阶段计时 | 已实现并合并 | PR #13；增加 callback、错误同步、最终装配和约束阶段计时；已有 HPC-01B/C 重复测量 |
| 独立流体缓存 COO Jacobian | 已实现并合并 | PR #21；范围及验证局限见 HPC-02 报告 |
| 通用 FEM 与 20 组上游学习规划 | 文档已集成 | 16 份 Markdown 随设计分支合入；G0B/G0/G5/G1已交付；其它阶段仍deferred，按需依赖子集除外 |
| FEM-G0A DoF/FSI 分块详细设计 | 已审查合入 | [专题](../architecture/FEM_G0A_DOF_AND_BLOCK_DESIGN.md)、标准库参考模型及 20 项测试交付；无 C++ 接入或数值验收 |
| 可复现云环境与 MPI 故障 CI | 已随 PR #23 完成集成验收 | 最终主锁 Debug/Release 各60/60、兼容专项13/13；证据见 FEM_INTEGRATION_VALIDATION.md |
| G0B/G0语义DoF与三recipe | 已合入 main（PR #23） | DoF语义、物理验收与三种PC树已完成集成验证；不代表生产内存重排 |
| PETSc CI 与持续知识积累规则 | 已合入 main（PR #24） | 日常仅 PETSc 3.23.7 Debug/Release；3.19.6 手动专项；AGENTS 与状态/知识文件同步更新 |

## FSI-NEXT-01 及此前任务的历史检查点

FSI-NEXT-01：基线 `06b05c4`，分支 `codex/fsi-inlet-reliability`，生产实现 `0d93d41`/`69692ee`，最终研究脚本 `32783a5`。固定非零速度入口、弹性顶壁、分布式面积观测与阶段/终点几何检查已完成。本地 PETSc 3.23.7 Debug/Release 各 5 项（4 项主检查 + 1 项旧弹性体补验） 定向检查通过；分场时间研究通过，空间轨迹的时间差/最后空间差为 9.51%；Release 性能完成 10 预热 + 30 正式样本，最多 4 rank。小网格直接法更快，较大网格分块内存更低但无稳定加速结论。已通过 PR #32 合入 main（merge commit `b2755b6`）；此处保留其实现/验证来源和历史测量边界。见 [能力契约](FSI_INLET_AND_RELIABILITY.md) 与 [验收记录](../research/data/fsi-next-2026-11-03/README.md)。

FSI-LOAD-01 已通过 [PR #31](https://github.com/saitoasukakawaii/EONSim-new/pull/31) 在远端合并为 `06b05c4`，本 agent 未执行合并。实现 `a6c6761` 的平滑周期压力、共同阶段取值、缩步/签名和接受步历史已交付；原云端 Debug/Release 各 24/24 与网站通过证据仍见 [验收记录](../research/data/fsi-pressure-2026-11-03/README.md)。本轮只重跑受影响的 `fsi_pressure_state`，其余复用历史通过证据，本次未运行。


FEM-G2C 已获用户授权执行，基线 main `1bc87a7`，分支 `codex/p2-transient-diffusion`。目标为 P2 瞬态扩散三种时间格式、完整历史恢复及接受步输出；完成验收后创建 PR。实现 `d19a032` 已完成；本地 Debug 分项与 Release 五项 P2 检查、8 项双 rank 历史故障补验通过。[PR #29](https://github.com/saitoasukakawaii/EONSim-new/pull/29) 云端 PETSc 3.23.7 Debug/Release 各 15/15 相关检查通过，网站及草稿隔离通过，任务 done，已由远端合并为 `dff9116`（本 agent 未执行合并）。证据见 `docs/research/data/p2-transient-2026-11-03/`。

FEM-G2B：基线 c0745ea，分支 codex/p2-boundary-extension，源码 d6ec424；P2 Robin 与纯 Neumann 已实现，本地 Debug 1/2 rank 相关验证通过，[PR #28](https://github.com/saitoasukakawaii/EONSim-new/pull/28) 云端 Debug/Release 各 10/10 相关检查通过，已合入 main（1bc87a7），复用历史验收，本次未重跑。

FEM-G2A 已合入 main（c0745ea），原实施基线 main `35bf1a1`，分支 `codex/fem-g2a-p2`。代码 edfc73c 已接入共享边空间、HDF5 分区、P2 稳态 D/N 求解及二次 VTU/PVTU；本地 Debug 1/2 rank 数值验证通过，[PR #27](https://github.com/saitoasukakawaii/EONSim-new/pull/27) 云端 Debug/Release 各 19/19 相关检查通过，任务 done，2026-11-01 已合入 main（c0745ea）。PR #26 已合并；下述待审描述属于合并前检查点。

CI-INCREMENTAL-01 已通过 [PR #26](https://github.com/saitoasukakawaii/EONSim-new/pull/26) 合入 main（merge commit `35bf1a1`）；分支 `codex/pr-incremental-ci`，实现提交 `8f695cc`，含约束提交 `ef20e03`。自动数值 CI 仅 PR 选测，文档/证据后续提交可复用同 PR 成功记录；全量仅手动显式选择。云端首次 Debug/Release 各仅 poisson_verification 1/1 通过；文档提交 `0072295` 的第二次运行实际零构建、零数值测试，完整继承原来源，见 [首次验收](../research/data/ci-incremental-2026-10-31/initial.json)与[复用验收](../research/data/ci-incremental-2026-10-31/reuse.json)。本地 24 项选测/receipt 测试与 6 项证据解析通过，另补 2 项手动入口测试通过；未运行全量、旧锁数值测试或本地求解器构建。该策略已随 PR #26 合入 main 后生效。

DOCS-01 已通过 PR #25 合入，合并提交 `be21882`；G0B/G0/G5/G1 与 PR #24 工程策略保持已交付。当前 main tip 以 Git 为准。
CI-INCREMENTAL-01 将日常数值 CI 改为 PR 选测的 PETSc 3.23.7 Debug/Release；3.19.6 仍仅手动兼容专项，main 上生效以合并为准。合并状态由本地 Git 历史确认，本次未查询 PR #24 的远程 Checks，不能据合并推断其逐项测试结果。

DOCS-01 的开发分支 `codex/markdown-progress-audit` 已合并；范围、逐文件处理与静态验证见 [文档审查记录](MARKDOWN_AUDIT_2026-10-31.md)。

此前 TEST-POLICY-01：仅修改验证约束，不开发、不编译项目。基线 `3df1c31`；约束提交 `ef20e03` 已随 PR #26 合入 main（`35bf1a1`）。默认仅检查新增或受影响行为，历史已通过且未受影响的测试不重跑；全量仅在用户明确要求时运行。规则见 [构建与验证](BUILD_AND_VALIDATION.md)。该文档任务未运行构建、数值测试或 CI，也未修改工作流；后续 CI-INCREMENTAL-01 承接自动选测实现。

## 最近完成

- BRANCH-02：审查合入 FEM-G0A 分支，清理 7 个已整合的非主分支；本次按用户明确授权直接合入 main。
- FEM-G0A：详细设计、代数参考模型与 20 项测试已合入；没有新增生产 C++ 能力。

- PR #21：HPC-02 独立流体可选固定 COO Jacobian；原测试和测量范围以报告为准，本轮未重跑。
- ARCH-01：通用 FEM 架构与学习路线 16 份文档已集成；未发布知识草稿，非实现完成声明。
- BRANCH-01：删除已完全合并的 18 个远程分支，审查整合其余 6 个；按用户明确授权直接合入 main，来源 CI 分支已有 PR #22，本会话未新建 PR。
- INFRA-01：整合时修正锁定 ABI 范围和 JUnit 完整性；当时未完成的最终数值验收已由 PR #23 补齐。

- PR #3：持续研发进度、任务队列、会话日志、知识模板和采集 Skill。
- PR #4：PETSc 对象生命周期源码审计。
- PR #6：Codex Goal 工作流说明及任务状态同步。
- PR #7/#8：非线性诊断开销和多时间步 setup 基线；持久化 NonlinearSession 暂缓。
- PR #9：重复线性求解 KSP 所有权修复。
- PR #10：Newton 缩放规格及独立代数验证；未实现完整求解器缩放。
- PR #11：Schur/GAMG 小规模网格测量。
- PR #12：求解器层级 A 算子 global/local 行列数报告。
- PR #13：非线性装配阶段计时。Release 3 项、Debug 2 项针对性测试通过；未运行重复性能基准。
- PR #24（已合并）：PETSc 3.19.6 从日常矩阵移出；新增持续知识积累项目级规则。

## FSI-NEXT-01 合并前检查点（历史）

FSI-NEXT-01 本地实施与数值研究完成，源码/脚本 `32783a5`；PR 与云端选测状态后续补记。
当前 main 为 `06b05c4`；未运行全量或历史锁；知识文章保留草稿。

### DOCS-01 历史检查点

- 源码基线：`a508e3d`；PR #24 已合入，旧 `codex/primary-petsc-ci-policy` 不再是当前待交付任务。
- DOCS-01 已通过 [PR #25](https://github.com/saitoasukakawaii/EONSim-new/pull/25) 合入 main（`be21882`）。
- 本地只做 Markdown 静态检查；远程 [PR 数值 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/41207324586) 的 3.23.7 Debug/Release 各 60/60 通过，无失败/跳过；3.19.6 job 按策略 skipped。
- [网站构建与草稿/模板隔离](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/41207324560) 通过；草稿仍未提升为正式文章。无新性能实验。
- PR #23 的 60/60/13 为归档验证，不作为本次新运行结果；实际测试 inventory 随源码/构建配置读取。

## 恢复规则

每个新 Codex Task 开始时：
1. 读取 AGENTS.md、CODEX_PROGRESS.md、CODEX_TASK_QUEUE.md 和当前任务相关契约。
2. 检查 main、当前分支、工作区和未合并 PR，避免重复任务。
3. 只领取一个 ready 任务；若没有 ready 任务，先提出候选，不擅自扩展范围。
4. 每项实质开发任务结束时，按 AGENTS.md 更新进度、队列、会话日志和知识索引；无可复用技术成果时不创建文章。
5. 重要改动 commit/push 到独立分支；通过 PR 审核，不直接推送 main。
6. 有复用价值的知识写入 website/drafts/，人工审核后才发布。

Goal 使用说明见 CODEX_GOAL_WORKFLOW.md。Goal 负责当前线程内的多轮执行；GitHub 状态文件负责跨 Task 接续。

## 更新规则

- 只记录已确认的代码、测试和审核状态。
- 未运行的测试和性能实验明确写“未运行”。
- 不把计划、推断写成已实现或已验证。
- 任务合并到 main 后才将队列状态标为 done。
- 每项实质任务记录源码提交、实际测试命令和结果；未运行或未验证的项目明确标注。


### 2026-12-12 · FSI DEV 01–03

[约束方向展开与 MPI 失败传播](../development/FSI_DEV_01_03.md) · dfb5186 已上传。待核对 Release、独立方向导数和单因素计时。

## PERSIST-01～18 · 2026-12-13

PR #127（draft）从 cbdd3204 开发持久账本、本地 worktree/Codex、无 Git 服务器快照、ASYNC 计算与有界审查回传。实现范围和现场限制见 [PERSIST 说明](PERSIST_01_18.md)。保留 946 UNKNOWN、原资格阈值和 #126 的独立开发。初次 head fd859ea3 的 Core run 49060061232 选测日志 124 项 Python 通过，其中新增 12 项；网站 run 49060061211 成功。33fe5dd7 后新增状态门禁与测试，后续以实际最终 head 结果为准。真实站点及真实模型双轮未运行。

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

Offline same-correction action attribution is available for an independently verified conforming Tet4 bundle. It makes no preconditioner decision.

## 2026-12-15 | Snapshot evidence tools

The pressure tube generator, field audit, native svFSI export, convergence/restart checks and analytic Womersley reference from 5d86e3f passed their 44 local tests at 2babf4b.

## 2026-12-19 | M94 cofactor audit

The independent weak-form verifier now offers an explicit `--cofactor-wall` audit recovered from `b5b9c8c`. It keeps the wall time lift, inertia, relative displacement gradient and M94 inverse transpose in extended precision. The default and the prior extended-wall comparison remain available. Production assembly and acceptance thresholds are unchanged.

## 2026-12-23 | FSI-MX | 非精确 Newton 与四场装配

单体 FSI 工作区已加入 N7 严格终步校正、N8 成本反馈、N9 动态历史和 M5 原生向量乘、按数值变化刷新及分解滞后。17 项 Release 选测和 40 项 Python 测试通过。批次 mx-7951cd7-2601 的生产结果待单独审查。

## 2026-12-23 | FSI-MP | 原生 MatNest 与 N9 的配对试验

已在本地实现可选的跨场 SIMD 面板、H1～H6、真实残差复用、下三角行融合、连续单元写入、跨叶 COO 交换、R5 联合漂移和增量载荷统计、持久通信、ICC 预取、保留层次的独立后平滑与内核选择。17 项 Release 选测、43 项 Python 测试和 36 个九步算例通过。生产速度及内存结论留待本批报告。

## 2026-12-30 | FSI-W1 | 压力联合修正与结构缺陷选秩

基于 539d0ce 隔离 CPU 计算包。本轮已接通 W1/W2/W4、速度缺陷或集总修正、结构 ASM-ICC 的平衡粗校正与同切线压力作用审计。新功能默认关闭。参见 [W1 试验协议](../../benchmarks/kernels/fsi_server/W1.md)。1、2、4 进程下共 9 个 CTest 和 19 个 Python 用例通过。小网格两组参数的 32 个九步窗口、2 条独立诊断轨迹、6 个五步筛选样例均通过。本地未作大网格性能推断。服务器批次 fsi-w1-539d0ce-1230 需在全部终止后校验报告。

## 2026-12-30 | FSI-P1 | 双基准与分项计量

保留 2636 的 34 万 V 和 257 万 W1。新增 256 单元分块路由、共享列的切线面板、结构紧凑 ICC 配对及反向缓存、ALE 私有弱连接预算和基于压力输出的局部更新。新增路径默认关闭。[试验协议](../../benchmarks/kernels/fsi_server/P1.md) 和 [算法草稿](../../website/drafts/fsi-p1-local-refresh.md) 区分正式计时、方向作用误差与早期收敛。10 个 CTest、20 个脚本测试及 54 组局部对照通过。大网格结论待作业终止后核验。

## 2026-12-31 | FSI-P1 结果核验

[2636](../../benchmarks/kernels/fsi_server/W1.md) 和 [2637](../../benchmarks/kernels/fsi_server/P1.md) 均已终止，归档校验通过。34 万保留 V，257 万 Deep 较 W1 配对节时 1.306%。汇总已收录各轮时间和分项指标。

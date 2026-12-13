# 单体 FSI Block PC 第一次研发交接（2026-12-13）

**KEEP DEFAULT，开发候选待编译。** 未新签发 J 或 K。未进行新的性能筛查。历史 868 重采集窗口的 PCApply 比 PCSetUp 贵，流体是三个外层场中累计时间最长的子解。回代是否值得简化仍须实测。仅对历史采集成立。

## 候选身份

基线 main 为 9b871e446e9a9c592b371c6e89871a089b44dcd4。已核对 #131～139 的合并记录和 #140 的网格工作。以下三项分别从该基线切出，彼此不包含。均已通过本地 git diff --check 和远程分支 SHA 核对。尚无服务器构建、CI、PR、合并、独立 PASS 或新作业 ID。

| 分支 | 源码 SHA | Git tree | 交付 |
|---|---|---|---|
| codex/fsi-pc-costs | deb41d3d0b827a70e2ea1ba3f90bbef6391cbbff | e1d8fc6f92ccc3cc9efccdad3684910c5550ec1c | PC-03、07 事件、计数、分秩汇总与分解回归 |
| codex/fsi-pc-pairs | 53f0be2ced1a61f10d6507cecf09e0a3648b6cfc | 796d42b5d3bea3387febdc715f1ff91dcf438021 | PC-05 预登记命令和结构校验 |
| codex/fsi-pc-wall | 7c9828e77ec8d6f39b288c581ee86491f8823c62 | bd0b8be1e57f0b8ffd101cbf50010672a9f363fe | PC-06 M94 应变能差分与负对照 |

## PC-01 与 PC-04 证据

868 的源版本标识为 c75fecabdbc7e1d837805652980cbedf74de1af9，另有 effective.patch，ELF SHA-256 为 4ac267c6ef0b7c35c0dd3ea2f2addf8f6d5386fbb9dc94d29db34d63d8a326c6。32 秩、288326 行、20144546 个非零元。启动参数及首个根节点报告支持 physics、nodal、右 FGMRES、未预条件范数、rtol 1e-8、atol 1e-12、上限 100、真残量开启。报告无遗留选项。旧启动命令没有显式 restart 和预测值，新对照必须显式固定 30 和 0，并再次读取实际树。

根为 fieldsplit，子树按 fluid、solid、mesh 乘法顺序。流体 preonly/fieldsplit 下 velocity 和 pressure、外层 solid 和 mesh 均见 preonly/GAMG，粗解 gmres/jacobi。不能从首个 rank 0 树推出每级每次校正的参与秩。新工具需补核各级尺寸、停止条件与实际 communicator。

按自由行顺序，保留待核的块而不先验置零。

    J = [ Juu Jup Jum Jus ]
        [ Jpu Jpp Jpm Jps ]
        [ Jmu Jmp Jmm Jms ]
        [ Jsu Jsp Jsm Jss ]

u、p、m、s 为流体速度、压力、内部网格位移与结构阶段速度。接口试函数及约束消元须由行映射核实。AlphaStep::displacement_dt 给出阶段位移对 s 的导数 h β/γ，端点增量另除 α_f。惯性有效时间为 α_f γ h/α_m。流体压力近似 D−CHB 保留稳定化 D，H 取节点速度子块逆。A 装配，B/C 用精确 Jv、分别采用 Full/Reduced P。尚缺当前版本 16 块逐项对照。

868 找到 240 个 linear PETSc 文件，每个 9226464 字节，符合四个带 8 字节头的 FP64 向量长度。80 份 checkpoint manifest，抽查步 1、79、80。分区目录含清单和 32 个 HDF5 分片。869/870 原临时目录有释放记录，未定位可直接重读的持久副本。复用旧每臂 6 份检查、最大比约 0.98217，不能提升为全窗口重建。冻结重放优先选 1、40、80 和 13、51、64，逐一验证分片哈希、前驱、阻尼、自由行、时间系数、边界、材料、端口及原始 b 和 Jδ。当前完整可重装方程未签发。

## 868 历史成本

GNU time 195.88 秒，PETSc 时间约 195.6 秒。GNU time 的最大 RSS 为 138288 KiB，Slurm batch 为 60824 K，统计对象不同，均不能充当 32 秩同时峰值。历史独占 128 CPU、216 秒，7.68 分配核时。该窗口带捕获，不与 862 或新版本相除。

| PETSc 事件 | 次数 | 最大秩累计秒 |
|---|---:|---:|
| KSPSolve | 240 | 115.28 |
| PCSetUp | 241 | 4.3221 |
| PCSetUpOnBlocks | 14098 | 5.6012 |
| PCApply | 13858 | 80.920 |
| FS_0 流体 | 13858 | 42.006 |
| FS_1 结构 | 13858 | 11.367 |
| FS_2 网格 | 13858 | 15.846 |
| FS_Schu | 13858 | 12.417 |
| FS_Low | 13858 | 14.744 |
| EonOuterOrthog | 13858 | 7.907 |
| VecScatterBegin / End | 各 1926713 | 8.1447 / 31.990 |
| MatCreateSubMat | 3368 | 6.9715 |
| MatMatMultSym / Num | 35 / 5771 | 0.017086 / 0.67136 |
| MatAXPY | 501 | 0.69417 |

事件可能嵌套或重叠，各秩最大值不相加或相减。无法给出通信独占秒数和整窗剩余项。历史 PCApply 约 5.84 ms/次，未包含全部 PC 构造。PETSc 3.23.7 在共享 upper 且无 AinvB 时再次求解 M_u(r_u−Bz_p)，沿用 FS_0。独立 upper 才显式减去 M_upper(Bz_p)。两式等价需要同一线性响应。不能将 FS_Low 直接当回代。

## PC-03、05、06、07 实现边界

- -pc_nodal_events 配合 -log_view，构建和刷新分别包围抽取、模式、逆、HB、CHB、合成。-pc_block_trace 通过 PETSc 日志处理器记录外层 KSP 内的选定嵌套事件、对象 ID、调用和迭代。self 只扣选定子事件，未覆盖 KSP 外设置。仅在标准前缀和已核对的事件次序下解释角色。无全局归约，输出开销只用于诊断。按尝试和校正核账后再做跨秩最小、中位、最大统计。缺根、重复、栈失衡和非有限值均拒绝。正式计时关闭两开关。
- 手算 F=[[2,3],[-1,5]]，r=(4,11)，H=1/2，压力近似为 6.5。FULL 应得 (-1,2)，LOWER 为 (2,2)，速度响应分别两次和一次。LOWER 速度缺陷为 6。测试尚未执行。
- fsi-block-pair/v1 分开路径和角色，仅支持 A/B/C 上的 30→60 或流体 full→lower。校验预登记 argv、实际树、AB/BA、分配、时间和收据。authenticate 必须由外部可信核验者绑定 J 和原件。尚未接入实际启动器及签名服务，不能据此放行。旧 predictor 入口不变。
- 第 93410 行用 90 位十进制、端点重建、Cramer 法和两个 Richardson 估计计算能量导数。能量密度 μ/2 (J^(-2/3)I1−3) + K(J−1−ln J)。用同一容限核对原 60 位 PK1 及增加两倍限值的 RHS 扰动。此检查仍共用输入，不能替代独立签发。1044、1050、1051 的 FP64 1.14925、1.29383 及旧失败保留。1052 的 320 个区间不重复，MASS_LIMITS、阶段 GCL、压力空间、界面功率、系统能量、分区树、重启与拒步仍缺。

## PC-08～18 决策

| 任务 | 继续条件与证伪方式 |
|---|---|
| 08 | 先在同一冻结态验证回代成本和 LOWER 收敛损失，再决定是否仅独立 upper 使用同代 H。共享主解不得改写。 |
| 09～10 | 旧数据优先支持应用侧诊断。已有索引翻译和符号复用，暂不改 H 或滞后 P。分清探测、刷新和失败重试，B/C 保持 fresh P。 |
| 11～12 | 网格时间高于结构，按层确认粗解、平滑和通信。无界面持续集中证据，不切换耦合或端口 recipe。 |
| 13～14 | 首选对照 30→60，历史 612→546 仅作假设。未比较 90。PC、restart 分开，均通过才做交互。 |
| 15～16 | J BLOCKED。官方 4/20/80、B416 B4/B20、C409 C4/C20 均未获本候选资格。C409 九项严格超限保留。 |
| 17～18 | 启动、拒步、单秩失效、回滚、跨步重启、内存和独立审查待测。继续原默认。 |

固定其余成本时，13858→15824 次需每迭代降幅超过 12.42%。实际比较 F1+N1c1 与 F0+N0c0。局部提速两倍上限 1/(1−f/2)，须先取得同一边界独占份额 f，且迭代、同步、重叠不变。暂无可报告的纯 PC、restart、预测或组合收益，未产生新 T_job、数值误差、RSS、失败率或配对样本。

## PC-02 恢复顺序

1. 重新核实站点 build、队列、物理内存和账户额度、核时、失败保留、磁盘、inode 和归档预算。历史两份 STABILIZE 站点 build 为空。max_disk_mib 为批次请求门槛，与快照校验 snapshot_max_mib 分开。新站点按 Slurm 两阶段配置 Release 和 verify_pc_plan，PERSIST 配置与调度资源预检通过，未执行构建。完整快照约 913 MB，使用独立的 2048 MiB 快照校验边界。Windows 打包需在 git archive 命令加 -c core.autocrlf=false（置于 archive 前），避免 CRLF 改写提交字节。运行、构建、留档仍须核实总预算。946 保留 UNKNOWN，禁止重发。无自动接管。
2. 在本机重新核实各远程 SHA 和 tree，按 PERSIST 校验完整归档，服务器隔离 source、build、run、audit。通过 Slurm 使用 PETSc 3.23.7 Release、OpenMPI 4.1.8、GCC 11.5、-O3 -DNDEBUG。以下均为待执行命令，按分支在相应源目录运行。
3. costs 分支执行 cmake --build "$BUILD" --target verify_pc_plan，再 ctest --test-dir "$BUILD" -R '^pc_plan_mpi(1|2|4)$' --output-on-failure。另以 1、2、4 秩运行 verify_pc_plan -pc_test_nodal_parent_scaling true -pc_nodal_events true -log_view。使用小型 FSI 非线性用例开关 -pc_block_trace 对照，再 python -m scripts.workflow.block_trace "$STDERR" --ranks 4。运行 python -m unittest discover -s tests -p test_async_block_trace.py。
4. pairs 分支运行 python -m unittest discover -s tests -p 'test_async_fsi*timing.py' 和 python -m unittest discover -s tests -p test_async_fsi_block_pair.py。wall 分支运行 python -m unittest discover -s tests -p test_async_fsi_row.py，核实父收据后执行 python scripts/workflow/closure_actual.py "$RAW" "$BUNDLE" "$SETTINGS" "$RECEIPT"。预期原联合 FAIL 保留。
5. 对相同 SHA 审核输出后再创建普通 PR，逐 head 核实保护检查。若重新基线或修复，重新固定快照。

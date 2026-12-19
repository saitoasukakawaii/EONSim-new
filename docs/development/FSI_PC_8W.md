# 单体 FSI Block PC 研发进展（2026-12-13）

启动服务器算例时遵循 [Slurm 算例启动与排队规则](SLURM_CASE_START.md)。独立算例在预算内可批量提交，资源暂时不足时由 Slurm 排队。

**保留现有默认配置。** 结构 LU 在小型四步算例上恢复收敛。官方整窗独立 J 资格缺失，尚无可发布加速比。以下取代首次交接中的待构建状态，旧记录保留用于追溯。

## PC-01 至 PC-06

历史 868 带捕获的 32 秩窗口用时 195.88 s。最大秩累计 KSPSolve 115.28 s、PCSetUp 4.3221 s、PCApply 80.920 s、外层正交 7.907 s、VecScatter Begin/End 8.1447/31.990 s。应用中流体 42.006 s、结构 11.367 s、网格 15.846 s。事件嵌套且最大值可能来自不同秩，通信和其他独占时间无法相减得到。

以 9b871e446e9a9c592b371c6e89871a089b44dcd4 为起点。本地归档经服务器逐文件核对后只读安装，Slurm Release，GCC 11.5、PETSc 3.23.7、Open MPI 4.1.8，BLAS 单线程。1066 首次构建，1067 分配单任务导致多秩槽位不足，1070 改用四任务后通过。1072 的压力、自适应、非线性测试通过，1081 区分 17 个静止记录，仍拒绝六个无有效校正记录。1068、1078、1086 配对工具测试，1069 能量核验器测试。命令身份和拒绝逻辑不能签发 J。

1071 重放 B80 actual2，第 93410 行、节点 38754、槽 8。FP64 三次校正最坏比为 0.670457、1.149248、0.608626，接受态 1.293832，保留失败。扩展精度壁项最坏 0.052364。90 位应变能差分检查四个比值均低于 0.016，移位和符号负对照超限。尚需追溯装配精度与原始验收差异。原件摘要 a949e19b066b128fb849c54c10934bd0f388d215dcc6b8e959cdcfa6e9af14c0。

## PC-07 至 PC-14

1073–1077 使用 1027 自由度动脉小网格。固定首校正 J 的 SHA256 为 c3244e19296e1b6d062b7f316d6a6b607618f735f80f156e13ddbe77f6f0a77c，b 为 2522686c8435c047c871d92372700705c5441f4d17b995f10620f686be193e0f。独立扩展精度重算原方程残量，门槛 5.06516e-17。

| 分解及变更 | 残量范数 | 判定 |
|---|---:|---|
| full，restart 30，共享速度解 | 3.54428e-9 | 失败 |
| lower，无回代 | 6.39731e-9 | 失败 |
| full，restart 60 | 1.49672e-9 | 失败 |
| full，独立 GAMG 回代 | 3.54428e-9 | 失败 |
| full，仅回代改用 nodal_upper | 3.22183e-9 | 失败 |

1082–1085 和 1095、1097、1099、1100 覆盖两个 Schur 版本。full 首校正触顶 100 次，主解和回代各 100 次，分别累计 4.005 和 3.342 ms，PCApply 22.522 ms，KSPSolve 32.413 ms。仅作失败诊断。新选项 `-pc_plan_schur_approx nodal_upper -fieldsplit_fluid_fieldsplit_pressure_upper_ksp_type preonly` 仅替换独立回代的速度逆近似，保持主解。结构残量 RMS 1.874e-10 高于速度 1.024e-11，优先核查结构块。

1070 压力构建 4、刷新 12、提取 16、模式 4、逆与 HB、CHB、组合各 16 次，未证明重复构造。自适应失效及回滚测试覆盖 1/2/4 秩。当前证据不足以扩大缓存复用、调整 ALE、引入附加质量或 RCR 修正。restart 单因素未过，暂不合并预测和其他因素。

1087 显式结构 LU 首步收敛但遗留五个 GAMG 选项，判失败。PC-11 在显式 LU 时跳过不适用的粗层默认值。1091–1093 构建与 MPI 回归，1094 测试脚本导入失败，1096 修复脚本后四步通过。使用 physics、nodal、full、右 FGMRES、未预条件范数、rtol 5e-11、atol 5e-24、上限 100、restart 30、预测 0、真残量开启，附加 `-fieldsplit_solid_pc_type lu -fieldsplit_solid_pc_factor_mat_solver_type mumps`。每次检查原方程残量不超过 max(1e-23, 1e-10 × RHS 范数)，五场阈值 2e-6。

1101–1105 在最新结构分支重验。pc_plan_mpi1、2、4 通过。1104 单秩四步共 8 次校正、302 次外迭代，最坏真残量比 0.496396。相对直接法的末步五场误差按流速、压力、网格位移、壁速、壁位移依次为 1.383e-12、1.993e-13、3.948e-13、4.588e-13、1.038e-13。2+2 同分区重启相对连续解最大 1.261e-12。GNU time 单进程峰值 RSS 直接法 34188 KiB、结构 LU 32804 KiB、前段 34000 KiB、续算 32824 KiB。不可外推到生产规模。

1107 单秩两层 V 循环，结构 357 行 10303 非零元降至 11 行 87 非零元，ALE 243 行 2319 非零元降至 18 行 86 非零元，细层 Chebyshev 两次。只将结构粗层切至 preonly + MUMPS LU，同一首校正残量 3.54428e-9。1108 保留原粗层，将结构细层切为单次 Richardson + ILU，残量 4.50054e-7。两者均触顶，不能替代整块 LU。多秩分层成本和刚体模态尚待验证。

## PC-15 至 PC-18

1098 将候选选项误传到直接法参照，保留失败。1105 将选项限定到候选算例，1、2 秩 Neo-Hookean 合成回退从 dt=0.04 减到 0.00125，32 步通过直接法参照、重启、耗尽及无效选项负对照。尚未覆盖生产长窗和跨分区恢复。

官方 pipe_3D、B416、C409 及 matrix-free 路径均沿用各自已有配置和资格边界。当前候选没有独立 J 许可，正式配对数为零。纯 PC、restart、预测及组合的整窗收益、波动、生产峰值和失败率均未测。先补齐原方程、版本、窗口、路径、分区、配对协议的独立签发。结构 LU 仅建议用于小网格诊断。

1106 在服务器按 PETSc 二进制记录逐次读取 J、b、δ，独立扩展精度计算 ‖Jδ−b‖。首个 J 和 b 哈希匹配 1075。八次残量与门槛的比为 0.245689、0.443826、0.496394、0.334167、0.475992、0.257254、0.350665、0.436414。仅覆盖这一小算例。

## 交付与恢复

- [PR #141](https://github.com/saitoasukakawaii/EONSim-new/pull/141) 08bbe30b4e5cb08d2b696191c8885844ce24a264 → 7bc37db533cd2851134afa65d095b97914e8a6c9。49110634746 / Select affected checks success / PETSc 3.23.7 / release success / Record incremental evidence success。49110634739 / Build VitePress success
- [PR #142](https://github.com/saitoasukakawaii/EONSim-new/pull/142) 7c9828e77ec8d6f39b288c581ee86491f8823c62 → 833b28a9d1e9d645daf48e1ca0cb4c7125bed979。49108757429 / Build VitePress success。49108757434 / Select affected checks success / PETSc 3.23.7 / release success / Record incremental evidence success
- [PR #143](https://github.com/saitoasukakawaii/EONSim-new/pull/143) 171cff704c7b81e0b7092ce6fc5cc459c4b60c24 → 32e209dd6cc9972a8577d777fc419f12611ad81e。49111168708 / Build VitePress success。49111168520 / Select affected checks success / PETSc 3.23.7 / release success / Record incremental evidence success
- [PR #144](https://github.com/saitoasukakawaii/EONSim-new/pull/144) 43f5b52f1c06a0c217673d43763cb692165c46f3 → 1e2ae7cdfb72a6808b64095a127c184529fce84f。49111897076 / Build VitePress success。49111897065 / Select affected checks success / PETSc 3.23.7 / release success / Record incremental evidence success
- [PR #146](https://github.com/saitoasukakawaii/EONSim-new/pull/146) 0252b2927568266ae75c69499be5e646c417dbfd → fd0f4d86fc3cb7a122c44ce1ea21a8735dd442c0。49113382863 / Build VitePress success。49113382870 / Select affected checks success / PETSc 3.23.7 / release success / Record incremental evidence success

| 分支 | 源码 | 作业 | 分配核秒 | 归档 SHA256 |
|---|---|---|---:|---|
| codex/fsi-pc-pairs | 08bbe30b4e5cb08d2b696191c8885844ce24a264 | 1086 | 3 | e5a59f3182e471561fbdf7b8e246019dde654e124f9d2efc7b091380cf2b1fd0 |
| codex/fsi-pc-wall | 7c9828e77ec8d6f39b288c581ee86491f8823c62 | 1069, 1071 | 29 | 847fb1d65af7d426e6f42063bde3c7e1fe2c5c0cc99fc0cc9f303f22fa42024b |
| codex/fsi-pc-costs | 171cff704c7b81e0b7092ce6fc5cc459c4b60c24 | 1088, 1089, 1090 | 172 | 2667e4253d77147c3785abf4a18d8cf922ebaf10958112ca313f565b053b6b91 |
| codex/fsi-pc-schur | 43f5b52f1c06a0c217673d43763cb692165c46f3 | 1095, 1097, 1099, 1100 | 243 | fb30255281133f624b931552205c0b280e62a0ab816470bed22f62f4943fd1ff |
| codex/fsi-pc-coarse | 0252b2927568266ae75c69499be5e646c417dbfd | 1101, 1102, 1103, 1104, 1105, 1106, 1107, 1108 | 257 | a098f87536c98bda630e7c226ca8b573794af6429a5bb6043d42da0a82f2475c |
| codex/fsi-pc-pairs | 53f0be2ced1a61f10d6507cecf09e0a3648b6cfc | 1068 | 3 | b2c9fa0e64023905e386a1ba5ab71b941a649fef6ac4942ac933f9f172bd655d |
| codex/fsi-pc-costs | deb41d3d0b827a70e2ea1ba3f90bbef6391cbbff | 1066, 1067, 1070, 1072, 1073, 1074, 1075, 1076, 1077 | 293 | 419555d0cb54a9a416e94e1e6add1e68143b0604d94680a073b6140733ad4463 |
| codex/fsi-pc-pairs | 38ccc5448570b0aee063dac76cba69696126a5d0 | 1078 | 3 | 62759834a630eef1f0b5b92747f00dab45f69aca735b13770c405b79041e2f93 |
| codex/fsi-pc-costs | 3215cb8a7b8d765657ef415b90e9e108b0d94d62 | 1079, 1080, 1081 | 176 | 78dea98c8895f7980d330eac716e5519099f082e300fc186ff093c6aaad33d49 |
| codex/fsi-pc-schur | e238dabc331c06d42f0cc82279e6d68490968e01 | 1082, 1083, 1084, 1085, 1087 | 244 | 1bc0bbd637662b538db74eee1173a2fca5940072c9bbbdad4dd0dbb963960ca8 |
| codex/fsi-pc-coarse | f086547d7363bf60a435c16569333633202822fe | 1091, 1092, 1093, 1094, 1096, 1098 | 239 | e98ed4da2e96d83b687656f8e95afd77825c3c21b3cdcb2439f4847279d1463a |

构建作业及 ELF 收据首项 SHA256

- 1066 · a582d69cb137e823536404260b943bcaf994d96373efd5fb823c269a658e51df
- 1072 · 766ada3499921eff2cfcc9ba28e373ab10ad325b2dc7c3f2386c74ece68a97e2
- 1073 · b52ee22fc1afe7e70b4578f0b907ff3a13914633a4dd7b562854117ed21ebe6b
- 1079 · e6727363c95f659a8c0536e18e70a7dd0a88e68bccf54b39883c60147ec27461
- 1081 · 704872823af1fe14c0c4b1f46076f8989ed42156a1a50ae897197ade9c1cfc16
- 1082 · 2b36e7ee1cc63e6dfe1921dc1a1b3663aff70c16bfb5da7e27d80272eaabac6d
- 1084 · 5a85cc6d43cb17ffe59694caf80c0d70580923aec1ae4700c6b6b145042600da
- 1088 · 15dc46396dec153f1bd6a988451172a7dfafcce5d07c99f6bf4de31cb391cde8
- 1090 · a9803bfbc34e2bcc203508d9ebc8287e7aa24de6e971cb5b005116eaff3e16a8
- 1091 · 45ece4769a13b959caeab8a88b63fefd5a3390d6924dddc7aa10302aad0c7f60
- 1093 · 66177247f77f6c6886c7e8589e5918e21cc242ab9e09bc8262a13323d5410c74
- 1095 · 6c83e8699966a789fd26b47a4b6958ceeea34be65ad70055a24dde018bff1677
- 1099 · b7634a1e144926f262a05b668b51dd8e65321cd19a9075bb668da3f0d7c4828c
- 1101 · a5c9e913e99ec244ce69e5299f190ef2d5e896ac965a078ce95b73acadd79c0d
- 1103 · b8346e516b55ff68fa39e778e395195bde747de4c3c8348d07b9b33a433fecf6

1066–1108 共 43 项，30 项完成，13 项失败（1067、1071、1074–1077、1085、1087、1094、1098、1100、1107、1108），合计 1662 分配核秒，含失败。混合构建、负对照和正确性作业，不能用作求解失败率。按作业号查 audit 下的 exit、step.log、elf 与 runs 下的原件，按 token 核对 intent、script、id 和 sacct，避免重复提交。946 继续 UNKNOWN。未验证无人值守双轮接管。

---

## 历史存档 · 单体 FSI Block PC 第一次研发交接（2026-12-13）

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

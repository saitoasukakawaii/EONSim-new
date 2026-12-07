# FSI-VAL-01 生产源码审计和首步推导

**794 在首步因结构残量超限而拒步。本构修复后的 796 以原 BE 冷启动接受了全部 80 步，845 在开发基线也接受了 BE 首步。本次生产修改针对壁和 ALE 的首步时间映射，官方 772 的端点场给出了壁位移与速度的直接对照。** 本记录覆盖源码审查、单元切线和局部数学验证。正式轨迹的原方程独立验收由独立核验器签发。

## 源码和算例身份

| 对象 | 固定版本 | 用途 |
|---|---|---|
| EONSim 原基线 | aadcccc8a2ca415e7c3b23b6bab54e58d2612455 | 作业 845，历史比较配置，BE 冷启动 |
| EONSim 生产 | 21b749d8b5b1b4e9544c09f7297befbda81d7801 | 表中 EONSim 源码行号。独立 YAML 开启官方时间映射 |
| EONSim 扩展测试 | a82ca9d839f7e8a780e71fabab9af6aae99dec7e | 相对生产提交仅改测试、CTest 注册和选测目录 |
| svFSI | 7bdb74cdd517310d6bf32c0bb7d42072aeac8658 | 表中 Fortran 行号，官方作业 772 |
| svFSI-Tests | c38514ff7d7128583ec530971080dd0fac8026bf | 07-fsi/ale/03-pipe_3D 原始输入 |
| 历史 EONSim 候选 | 926c8bae0cb66c1130a8bd296fc998d366a83d05 | 816 八步、827 八十步。首步移植的历史来源 |

从 #91 到基线，#92 引入 nHK/M94 和近零应变修复，#93、#94 拆分 FSI 驱动、状态、装配和求解器，随后为 FEM-GEN-13 等变更。当前启动标志归 FsiAcceptedState 所有，正式阶段在 FsiStepAssembly 装配。核对了发布版本 14 个源码、配置和测试文件的 Git blob，并在同一源文件上编译局部核。[源码及产物指纹](../research/data/fsi-validation-01/audit-identity.json) · [EONSim 算例](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/cases/fsi/official_pipe3d_validation_01.yaml#L5-L42) · [官方输入](https://github.com/SimVascular/svFSI-Tests/blob/c38514ff7d7128583ec530971080dd0fac8026bf/07-fsi/ale/03-pipe_3D/svFSI.inp#L64-L151)

## 首步事实和归因

| 作业 | 算法、源码及实际观测 | 可支持的结论 |
|---|---|---|
| 788、789、792 | d3fc827 在相同官方网格上分别用 SuperLU_DIST、基本线搜索加逐项装配、MUMPS/COO。各自 20 次 Newton、0 个接受步。报告的返回向量最大相对线性真残量依次为 3.02e−15、3.01e−15、2.42e−15。 | 不同直接法和装配顺序都重现平台。只凭这些记录不能精确定位到单个材料积分点。 |
| 794 | 同一旧 ELF，诊断允许 SNES 执行 5 次校正，最后重新装配。第 5 次线性残量为 5.3969744e−25，RHS 范数 1.3753763e−9，相对值 3.9240e−16。重装的结构块 66,686 行，初始 RMS 为 0，末值 3.4995406e−12，限值 1e−12。网格、压力、流速 RMS 为 2.33e−18、1.10e−17、7.03e−15，均过门槛。 | 实际拒收字段为结构。第 5 次线性校正已达舍入量级，最终重装的结构 RMS 仍为门槛的 3.50 倍，接受步数为 0。对原始 solver.stdout 重新抽取并核对压缩包 SHA-256 1105f142…c076ea。 |
| 795、796 | ad02a929e07374288fbfa9aae12a60c5b3471b32，795 构建本构修复。796 的远端原始 CSV 为 80 行数据及一行表头，首步 3 次 Newton、残量 3.0441456321e−11、time_order=1；末行步号 80、时间 0.008，日志末尾 status=success。run.exit、stdout、CSV 的 SHA-256 分别为 9a271f2a…3ab86aa、dddced54…e090dc498、5077d5df…7771c0da6。 | 796 沿用 BE 冷启动并完成 80 步。小应变重写、795 定向回归和 796 的运行结果共同支持近单位应变消减误差是旧平台的重要成因。 |
| 845 | aadcccc8，Release ELF 2730d52288214a4fbacec387cea0a342f6030276141faf59035d38ed3b4e546d，32 ranks、SuperLU_DIST、原 YAML、停止步号 1。1/1 接受到 1e−4，3 次 Newton，CONVERGED_FNORM_RELATIVE，四字段通过。末残量 3.0433573669557366e−11，最小流体/固体 J 为 0.99834893262319735、0.99843495799681559。 | 当前基线首步成功。运行收据记录对三组原矩阵、原 RHS 和返回向量的相对二范数复算为 2.6301903e−15、2.8859731e−15、2.2384001e−15。这三组复算检验线性校正，接受态原方程的物理弱式重建另有证据要求。 |
| 848 | `a82ca9d8` 开启 svFSI 首步时间映射。32 ranks、SuperLU_DIST，三次 Newton 校正，最终残量二范数 4.51903216e−12。阶段时刻为 6.66666667e−5，接受端点为 1e−4。 | 候选首步独立核验 PASS，收据覆盖第 1 步。[848 独立收据](../research/data/fsi-validation-01/848-independent.json) |
| 850 | 同一源码和 ELF 从 848 的第 1 步检查点续算，第 2、3、4 步逐步接受，第 4 步端点为 4e−4。 | 四步阶段独立核验 PASS，另一次复算对续算的三步也逐步给出 PASS。[阶段收据](../research/data/fsi-validation-01/trajectory/milestones/004-job-850/independent.json) · [独立复算](../research/data/fsi-validation-01/trajectory/milestones/004-job-850-rerun/independent.json) |

794 留存了终态分块 RMS，但缺少逐行非线性残量、超限行对应的节点和各次校正状态。因此可以直接定位拒收字段，本构归因则来自修复前后运行与材料数值实验。现有原件不足以把该次超限唯一追溯到某一积分点或舍入操作。[794 原始日志行号与缺项](../research/data/fsi-validation-01/newton-first-step/794-historical-gaps.md)

845 的每个原矩阵有 288,326 行和 20,144,546 个非零项。三种二进制流、SNES 状态、更新及残量保存在服务器 /home/shuoxing/workspace/EONSim-fsi-val-01-aadcccc8.F3PhGvvX/runs/direct-1-845。本审计读取同组运行收据，未对这三份全矩阵另行签发验收。[845 来源、收据与原件指纹](../research/data/fsi-validation-01/baseline-845.md) · [历史来源和运行身份](../research/data/fsi-validation-01/historical-slurm.md)

## 15 项生产实现对照

独立核验组随后交付的 845 收据重读了 326 项原件。四次 SNES 残量二范数依次为 7768.595612630055、24.86823840165907、0.002692543106154436、3.043357366955707e−11，三次线搜索因子均为 1。最终结构行 RMS 为 3.44645e−14，与 794 使用同一 1e−12 门槛。独立组对三次校正逐行复算的 FP64 相对残量为 2.9211e−15、3.0889e−15、2.4103e−15，加宽累加相对残量为 2.4560e−15、2.6817e−15、2.0934e−15。与执行侧 NumPy 结果分别列示，两种复算均处于舍入量级。该组签发范围限于默认 BE 对照的首步；本报告不扩展其验收范围。[845 独立收据](../research/data/fsi-validation-01/845-direct-1.json)

下表 \(b=u-w\)，\(g_a=\nabla N_a\)，\(R_m=\rho(a_m+\nabla u\,b)+\nabla p\) 用于常黏度仿射 Tet4。\(q\) 是从阶段速度到阶段位移的无量纲链系数。标签“已修复”限定于相应源码和已列出的验证范围。

| 项 | 数学量 | EONSim 生产位置 | svFSI 生产位置 | 差异、影响和检验 |
|---|---|---|---|---|
| 1 ALE Navier–Stokes | 当前单元中 \(\rho(a_m+\nabla u\,b)\)，黏性对称梯度、压力虚功与散度约束 | [体积分](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/include/eonsim/fluid_residual.hpp#L15-L79)，[节点网格速度](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi_element.cpp#L122-L140) | [流域当前构形与调核](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/FSI.f#L94-L172)，[减网格速度](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/FLUID.f#L302-L313)，[动量](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/FLUID.f#L389-L402) | 主 Galerkin 项等价。EON 用 P1 精确矩，svFSI 用积分点。混合 Tet4 的新增解析对流矩测 \(-\rho\int N_a w_x\)，下文另测速度、压力、ALE 导数。 |
| 2 SUPG、PSPG、VMS | EON 的流线试验及压力梯度试验乘 \(\tau_M R_m\)，另有 grad-div；svFSI 取 \(u'=-\tau_M R_m\) | [动量及连续性](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/include/eonsim/fluid_residual.hpp#L58-L79) | [亚尺度、附加应力及加速度](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/FLUID.f#L400-L453)，[连续性稳定化](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/FLUID.f#L1004-L1038) | 合理但有数值影响的离散差异。svFSI 使用 \(b+u'\)、细尺度应力与 \(\tau_B\)。共同阶段逐项重放，保留符号和消元后的行，切忌用残量范数的差代替各项向量的和。 |
| 3 稳定化尺度 | \(\tau_M^{-1}=\rho\sqrt{4/\Delta t^2+B+36\nu^2G:G}\)，\(\tau_C=1/(\tau_M{\rm tr}G)\) | [regular Tet4 度量及速度二次矩](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi_element.cpp#L46-L76)，[物理步长](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi.cpp#L469-L474) | [时间及黏性系数](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/FLUID.f#L212-L213)，[时间、速度、空间项](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/FLUID.f#L375-L387)，[逆映射度量](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/NN.f#L1539-L1547) | EON 取 \(4^{-1/3}\sum_{a=1}^4g_ag_a^T\) 和 \(B=\langle b^TGb\rangle_K\)；svFSI 用参考坐标三方向度量和逐点 \(B\)。建议固定同一变形单元比较各点系数。历史 839 单改 grad-div 后首步流速差缩小、八步六场未一致改善。 |
| 4 nHK/M94 | \(W=\mu(J^{-2/3}I_1-3)/2+\kappa(J-1-\log J)\)，\(P=\partial W/\partial F\) | [能量、Piola、切线](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/hyperelastic.cpp#L41-L95)，[结构单元使用点](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/solid_element.cpp#L220-L249) | [nHK 二阶 Piola、材料切线](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MATMODELS.f#L136-L151)，[M94 压力](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MATMODELS.f#L539-L563)，[结构调核](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/STRUCT.f#L265-L291) | 同一应变能的不同应力度量。EON 的 \(dP/dF\) 同时覆盖材料和几何项。六组 95 位独立能量梯度与 Hessian 方向作用见下。 |
| 5 近单位梯度 | \(H=\nabla d\)，\(J-1={\rm tr}H+\sum M_{ii}^{(2)}+\det H\) | [消去单位项](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/hyperelastic.cpp#L19-L38)，[等容应力和能量余项](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/hyperelastic.cpp#L55-L91) | [构造 F](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/STRUCT.f#L223-L247)，[nHK 等容差](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MATMODELS.f#L136-L150)，[M94](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MATMODELS.f#L558-L560) | 近单位应变的消减误差已在材料核中修复。EON 直接用 H，正负 1e−18 单轴应变的高精度应力都非零。svFSI 的公式在实数域等价，接受阈值和实现不同。 |
| 6 固体惯性和几何 | \(r_{ai}=\sum_b M_{ab}a_{m,bi}+V_0P_{iJ}g_{aJ}\)，\(M_{ab}=\rho_s V_0(1+\delta_{ab})/20\) | [参考构形、质量与时间链](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/solid_element.cpp#L208-L250)，[阶段参数传入](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi/assembly.cpp#L62-L75) | [惯性、F](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/STRUCT.f#L185-L231)，[虚功及切线](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/STRUCT.f#L265-L324) | 参考构形平衡等价，校正变量不同。EON 速度列产生 \(M/\tau_s+q_s\Delta t K_t\)。实际瞬态 Tet4 的残量方向差分见 solid_stage。 |
| 7 ALE 网格弹性 | 在 \(X+d_{m,n}\) 用 \(\Delta d_m=d_{m,f}-d_{m,n}\) 求线弹性 | [步首刚度](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi_element.cpp#L13-L28)，[增量残量](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi_element.cpp#L172-L185)，[接受态几何缓存](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi.cpp#L506-L519) | [步首构形、参考权重](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MESH.f#L81-L108)，[弹性核](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/LELAS.f#L130-L175) | 官方分支 E=1、ν=0.3。两者求梯度时更新几何，采用参考积分权重之和 1/6，网格方程中无当前体积因子。检查刚体平移、均匀膨胀及拒步后缓存。 |
| 8 广义 α 和初始加速度 | \(a_m=(1-\alpha_m)a_n+\alpha_m a_{n+1}\)，FS 与 MS 的 \(\alpha_m,\gamma,\beta\) 有别 | [壁映射](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/include/eonsim/time_integration.hpp#L57-L98)，[冷启动和持久状态](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi/state.cpp#L5-L12)，[选各场时间系数](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi.cpp#L459-L486) | [FS、MS 参数](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/INITIALIZE.f#L75-L139)，[零初始态](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/INITIALIZE.f#L419-L421)，[预测、插值](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/PIC.f#L80-L156) | 官方配置已修复。原比较配置以 BE 启动。新配置使用零算法加速度、首步即广义 α、内部网格用 MS 参数。原始 772 的全壁拟合直接验证下文比例。 |
| 9 stage/endpoint | 在 \(t_f=t_n+\alpha_f\Delta t\) 评估 EON 载荷和弱式，重建端点后验证 J | [评价时刻和载荷](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi.cpp#L459-L474)，[端点重建及几何检查](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi.cpp#L625-L693)，[历史提交](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi.cpp#L763-L776) | [阶段场](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/PIC.f#L148-L156)，[端点校正](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/PIC.f#L178-L207)，[原生端点输出](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MAIN.f#L255-L280)，[面几何取 Do](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/NN.f#L1919-L1926) | 体方程比较同一阶段，VTU 比较同一接受端点。该入口载荷恒为 50000，时刻差不改变标量压力，但两软件面几何所取时层不同。 |
| 10 流固界面 | \(u_f=v_s,\ d_m=d_s\)，流体和结构动量试验共行，ALE 人工反力另计 | [匹配、拓扑与对向法向](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/mesh/fsi_domains.cpp#L37-L62)，[别名](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/fem/reduced_layout.cpp#L135-L143)，[试验行及位移列权重](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/include/eonsim/reduced_layout.hpp#L63-L70)，[组装](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi/assembly.cpp#L100-L115) | [官方投影](https://github.com/SimVascular/svFSI-Tests/blob/c38514ff7d7128583ec530971080dd0fac8026bf/07-fsi/ale/03-pipe_3D/svFSI.inp#L55-L60)，[全局域装配](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/FSI.f#L255-L267)，[复制界面 A/Y/D](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/PIC.f#L217-L228) | 两者共享运动和物理牵引平衡。EON 从网格迹剔除人工网格试验行，保留位移列的运动学链。772 的 7,294 对界面速度与位移实测相等；原始两域离散反力仍待独立重建。 |
| 11 端面交线和自然边界 | 壁端仅约束 z，端面内部固定网格位移；共享迹在交线上继承壁运动；入口牵引 \(-p n\) | [条件和标签](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/cases/fsi/official_pipe3d_validation_01.yaml#L28-L41)，[交线优先级](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/fem/reduced_layout.cpp#L128-L143)，[压力正号的内减外残量](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi_element.cpp#L198-L220) | [面与约束](https://github.com/SimVascular/svFSI-Tests/blob/c38514ff7d7128583ec530971080dd0fac8026bf/07-fsi/ale/03-pipe_3D/svFSI.inp#L107-L151)，[数据取负](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/SETBC.f#L288-L308)，[外载贡献](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/FLUID.f#L1306-L1329) | 入口外法向指向 −z，外压推向 +z；出口自然零外载。逐节点检查端面内部、固体端面和两条交线。面牵引的时间层差参见第 9、12 项。 |
| 12 回流与面切线 | \(c=\rho\beta_b\min(b\cdot n,0)\)，残量含 \(-\int N_a c b\)，\(\beta_b=0.2\) | [面点负支和节点网格速度](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi_element.cpp#L80-L140)，[压力面积导数](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi_element.cpp#L218-L234)，[ALE 链式求导](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi_element.cpp#L254-L280) | [面法向和积分权重](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/EQASSEM.f#L125-L144)，[取步首几何](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/NN.f#L1919-L1926)，[BFLUID 局部切线](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/FLUID.f#L1291-L1330) | 共同几何和相同 b 时残量符号一致。EON 对迎流支、法向、面积和网格速度求导。svFSI 的 BFLUID 以已算 udn 乘单位速度块，是冻结系数的校正。局部同阶段差及有载、卸载两组多 h 检查均已区分。 |
| 13 Newton 停止 | EON 独立检验每个自由字段 \({\rm RMS}_f\le a_f+r_f\,{\rm RMS}_{f,0}\)，另检约束最大值 | [归约与门槛](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/algebra/nonlinear/field_acceptance.cpp#L142-L171)，[拦截过早停止](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/algebra/nonlinear/snes_callbacks.cpp#L262-L274)，[最终重装和拒步](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/algebra/nonlinear_system.cpp#L450-L465) | [FS/MS 的归一化、绝对值、上限和最少迭代](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/PIC.f#L263-L277)，[官方块容差](https://github.com/SimVascular/svFSI-Tests/blob/c38514ff7d7128583ec530971080dd0fac8026bf/07-fsi/ale/03-pipe_3D/svFSI.inp#L64-L96) | 两者停止量不同。svFSI 达块迭代上限也置 ok。794 直接查最终字段失败；845 查三组线性校正、四字段、检查点和实际接受时间。 |
| 14 MPI 装配与 ghost | 各 owner 单元贡献汇总到全局行，试探态由 owner 发至 ghost | [行列和槽映射](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi/assembly_plan.cpp#L17-L38)，[逐项加法与 COO 槽](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi/assembly.cpp#L100-L141)，[同步和 COO 完成](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/algebra/nonlinear/snes_callbacks.cpp#L103-L184) | [原生或 Trilinos 域装配](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/FSI.f#L255-L267)，[有条件 COMMU](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MAIN.f#L147-L169) | 求和顺序改变末位。逐项加法和 COO 都重现旧拒步。历史跨 rank 的小片重放支持检查路由，不能替代当前官方轨迹的自由行、原 RHS 和解向量核验。 |
| 15 单体与分块 | EON 一次校正共享流、压、壁、ALE；svFSI 交替更新 FS/MS，分别判断结束 | [单体装配和 SNESSolve](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi.cpp#L540-L585)，[接受后提交](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi.cpp#L763-L776) | [预测、组装、求解及循环](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MAIN.f#L109-L207)，[切换耦合方程](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/PIC.f#L276-L296) | 算法差异。时间映射匹配使比较的物理端点相容，两个校正过程的迭代编号不一一对应。按物理步、各自原方程、共同端点质量范数检验。 |

## 首步运动学和一致切线

令 \(h=\Delta t\)，采用新端点权重。官方预测和校正给出

\[
v_{n+1}=v_n+h[(1-\gamma)a_n+\gamma a_{n+1}],\qquad
d_{n+1}=d_n+h v_n+h^2[(1/2-\beta)a_n+\beta a_{n+1}].
\]

取 \(v_f=(1-\alpha_f)v_n+\alpha_f v_{n+1}\)，\(q=\beta/\gamma\)，消去端点加速度得到实际单体残量所需的四个量

\[
\tau=\alpha_f\gamma h/\alpha_m,\qquad v_{\rm ref}=v_n+\alpha_f h(1-\gamma/\alpha_m)a_n,\qquad
a_m=(v_f-v_{\rm ref})/\tau,
\]
\[
d_{\rm ref}=d_n+(\alpha_f-q)h v_n+\alpha_f h^2(1/2-q)a_n,\qquad
d_f=d_{\rm ref}+qh v_f.
\]

因此 \(\partial a_m/\partial v_f=1/\tau\)，\(\partial d_f/\partial v_f=qh\)。对于以 \(d_{m,f}\) 为独立未知量的内部网格，\(\partial w_f/\partial d_{m,f}=1/(q_mh)\)。同一流体 Tet4 可含壁节点与内部节点，必须逐节点选择分母。该分母进入对流、回流、稳定化的速度尺度、批量缓存 Jv 和压力输运辅助算子。被消元的界面网格位移列乘 \(q_sh\)。在界面直接用共享速度恢复网格端点速度，再用壁映射恢复算法加速度。[单元速度](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi_element.cpp#L126-L140) · [批量方向作用](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi_element.cpp#L400-L415) · [辅助算子](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi_pressure_operators.cpp#L109-L122) · [界面恢复](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi.cpp#L630-L650)

| \(\rho_\infty=1/2\) | \(\alpha_m\) | \(\alpha_f\) | \(\gamma\) | \(\beta\) | \(d_1/(hv_1)\)，静止启动 |
|---|---:|---:|---:|---:|---:|
| 官方 FS 壁及共享界面 | 5/6 | 2/3 | 2/3 | 49/144 | 49/96 |
| 官方 MS 内部网格 | 1 | 2/3 | 5/6 | 4/9 | 8/15 |
| 796、845 原配置的 BE 首步 | — | 1 | — | — | 1 |

新配置令第一步阶段残量在 \(t_f=6.6666667\times10^{-5}\) 评价，端点为 \(10^{-4}\)。由零初值 \(v_1=\gamma h a_1\)、\(d_1=\beta h^2 a_1\)，因此以同一个端点速度比较时，旧 BE 的位移与官方值之比为 \(96/49\)。这是运动学比例；耦合求出的两组速度也会变化，不能用此比例直接缩放整条轨迹。

本次从 772 原始压缩 VTU 按 Domain_ID 和连接表抽取全部 22,377 个壁节点，与固定官方壁网格逐点核对坐标。最小二乘 \(q=\sum d_1\cdot(hv_1)/\sum|hv_1|^2=0.5104166666666669\)。全壁最大分量误差为 \(4.3368\times10^{-19}\)，按 BE 代入同一速度时为 \(6.5697\times10^{-4}\)。全部 7,294 对界面位移差、速度差的最大分量均为零。历史 816 相对 772 的首步流速、压力、壁位移相对 L2 依次为 0.006445、0.000616、0.001541；796 对应 0.202401、0.318317、1.536547。历史 827 收据在 80 个共同端点的六场均记录改善。以上历史对照用于识别时间映射效应。[解码及节点注册](../research/data/fsi-validation-01/verify_772_kinematics.py) · [本次重读结果](../research/data/fsi-validation-01/772-kinematics.json) · [历史 827 全窗收据](../research/data/fsi-validation-01/historical-827-comparison.json)

## 本构推导和独立参考

设 \(G=F^{-T}\)，\(I_1=F:F\)，\(a=\mu J^{-2/3}\)，\(c=\kappa(J-1)-a I_1/3\)。由 \(\delta J=JG:\delta F\)、\(\delta G=-G\delta F^TG\) 和 \(P=\partial W/\partial F\) 得

\[
P=aF+cG,\qquad
A_{iJkL}=a\delta_{ik}\delta_{JL}
-\tfrac{2a}{3}(F_{iJ}G_{kL}+G_{iJ}F_{kL})
+(\kappa J+2aI_1/9)G_{iJ}G_{kL}-cG_{iL}G_{kJ}.
\]

令 \(F=I+H\)。等价的稳定应力为 \(G[a\,{\rm dev}(H+H^T+H^TH)+\kappa(J-1)I]\)。只传入舍入后的 F 会丢失很小的对角 H。以 \(H_{11}=\pm10^{-18}\) 为例，按 \(E=10^7,\nu=0.3\) 计算 \(P_{11}\approx\pm1.34615384615\times10^{-11}\)。naive 的 FP64 F-only 公式得到 0；结构生产路径接收 H。历史失效的字段位置和能量导数复核支持采用该修复。

独立程序以 95 位十进制运算直接计算标量 W，对九个分量分别中心差分得到 P，再沿给定方向中心差分得到 \(A[V]\)，两层差分增量均取 \(10^{-24}\)。参考程序没有调用生产材料、单元、积分或切线函数。六个输入为正负 \(10^{-18}\) 单轴应变、\(F=1.06I,0.94I\)、简单剪切和非对称组合变形。相对误差用能量绝对值、应力及切线作用的欧氏范数归一。各样本中最大能量相对误差 \(8.36\times10^{-16}\)，最大应力相对误差 \(3.51\times10^{-16}\)，最大方向切线相对误差 \(2.73\times10^{-16}\)。这是生产实现侧执行的独立公式检验。[独立标量能量参考](../research/data/fsi-validation-01/material_oracle.py) · [生产原始分量](../research/data/fsi-validation-01/material-samples.csv) · [逐组结果](../research/data/fsi-validation-01/material-oracle.json)

## 生产核多扰动尺度实测

实际调用发布版本的材料应力、固体残量以及流体 ALE 残量，分别和该状态的生产切线相乘结果比较。中心差分 \(D_\epsilon R=[R(x+\epsilon s)-R(x-\epsilon s)]/(2\epsilon)\)，相对误差 \(e_\epsilon=\|D_\epsilon R-Js\|_2/\|Js\|_2\)。每个方向在 \(\epsilon=10^{-1},\ldots,10^{-13}\) 上求值。制造单元采用独立的物理步长 0.02、非零状态和混合节点时间系数；所有扰动留在可微迎流支。大压力和零压力两次几何实验用于区分面载荷尺度对舍入的影响。六个方向的差分检验给定状态下生产残量与其切线的一致性。六组高精度能量参考另外检验了材料公式。两类实验均未独立重装官方算例的全局弱式，完整轨迹的逐步平衡须查相应原始场和独立收据。[可复现驱动](../research/data/fsi-validation-01/kernel_fd.cpp) · [78 行原始结果](../research/data/fsi-validation-01/kernel_fd.csv)

| 核与方向 | \(e_{10^{-1}}\) | \(e_{10^{-2}}\) | 观测最小值及扰动 | \(e_{10^{-10}}\) | \(e_{10^{-13}}\) |
|---|---:|---:|---:|---:|---:|
| nHK/M94 应力，组合变形 | 1.18e−2 | 1.18e−4 | 3.75e−11 @ 1e−6 | 4.64e−7 | 3.99e−4 |
| 固体瞬态 Tet4，速度方向 | 1.91e−6 | 1.91e−8 | 1.21e−11 @ 1e−4 | 1.15e−5 | 5.81e−3 |
| ALE 几何，入口压力 50000 | 4.71e−9 | 4.61e−11 | 2.00e−12 @ 1e−3 | 2.01e−5 | 2.42e−2 |
| ALE 几何，入口压力 0 | 8.75e−6 | 8.75e−8 | 4.49e−11 @ 1e−4 | 7.96e−5 | 4.53e−2 |
| ALE 速度，迎流 | 7.29e−8 | 7.29e−10 | 1.51e−12 @ 1e−4 | 1.33e−6 | 2.31e−3 |
| ALE 压力列 | 4.05e−13 | 4.01e−12 | 4.05e−13 @ 1e−1 | 5.86e−4 | 2.77e−1 |

前五行的大扰动区近似二阶，相差十倍扰动时误差约降百倍。小扰动区减法损失有效位数，含大压力面项的几何方向更早到达误差最低点。压力列对压力本身为仿射函数，中心差分没有二阶截断项，舍入表现从大扰动起即可见。整组均保留绝对误差、差分范数及 \(\|Js\|_2\)。

从包含生产 `include/`、`src/` 和审计工具的 EONSim 源码根目录执行。三份工具随源码位于 `docs/research/data/fsi-validation-01`，其 SHA-256 见[源码及产物指纹](../research/data/fsi-validation-01/audit-identity.json)。以下采用 POSIX shell 和 Python 3。可设 `CXX=clang++`，输出写入新建的临时目录。Windows 留档使用 MSVC x64 `/O2 /fp:strict /DNDEBUG`。本次分别用 MSVC 和 Clang 重新编译，78 行差分数据和 54 行材料分量均与留档 CSV 逐值相同。本机旧版 MinGW 8.1 在标准库 `<filesystem>` 头文件编译失败。

~~~sh
AUDIT="$PWD/docs/research/data/fsi-validation-01"
OUT="$(mktemp -d)"
"${CXX:-c++}" -O2 -std=c++17 -DNDEBUG -Iinclude "$AUDIT/kernel_fd.cpp" \
  src/physics/fsi_element.cpp src/physics/fluid_element.cpp \
  src/physics/solid_element.cpp src/physics/hyperelastic.cpp \
  src/fem/tet4.cpp src/fem/boundary_geometry.cpp -o "$OUT/kernel_fd"
"$OUT/kernel_fd" > "$OUT/kernel_fd.csv"
"$OUT/kernel_fd" --material-samples > "$OUT/material-samples.csv"
python -B "$AUDIT/material_oracle.py" "$OUT/material-samples.csv" > "$OUT/material-oracle.json"
~~~

772 运动学重读另需 NumPy。将 `RAW_772_TAR` 设为原始 `baseline-772-raw-steps-001-040-080.tar` 的路径，将 `OFFICIAL_PIPE_CASE` 设为上表锁定的 svFSI-Tests 中 `07-fsi/ale/03-pipe_3D` 的目录。在同一 shell 执行下行，与[772 留档结果](../research/data/fsi-validation-01/772-kinematics.json)逐项核对。

~~~sh
python -B "$AUDIT/verify_772_kinematics.py" "$RAW_772_TAR" "$OFFICIAL_PIPE_CASE" > "$OUT/772-kinematics.json"
~~~

## 生产及测试提交审查

本次审查还核对了阶段提交 `e73b85a099a494c83cf2e08b8e7a4ae702f99cbb`。它只增加截面压力积分和测试。按参考构形固定 Z 平面切 Tet4，将 P1 迹积分为顶点面积权重；共享水平面按负侧唯一计数。本次重跑了仿射压力及共享面测试，复算官方 772 原生样本在 0.1、0.5、0.9 管长处的面积和平均压力，完整 JSON 与留档逐值相同。该观察量为材料截面参考面积加权平均；需要当前构形截面合力时须使用相应面积测度。[已审阶段提交](https://github.com/saitoasukakawaii/EONSim-new/commit/e73b85a099a494c83cf2e08b8e7a4ae702f99cbb) · [截面重算](../research/data/fsi-validation-01/section-pressure-review.json)

- **生产路径。** 核对配置解析和冷启动、FS 壁与 MS 内部网格的 stage/endpoint、迹消元的位移列、节点对流速度、回流、压力输运与缓存切线。旧配置默认关闭开关；新配置保留原 80 步、步长、物性、边界和四字段门槛。启用兼容模式后，检查点签名追加 20520，保存并恢复 alpha_ready 和算法加速度。事件后的 BE 恢复沿用已有逻辑，官方算例没有离散事件。[配置解析](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/core/config.cpp#L662-L667) · [检查点签名](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi/state.cpp#L38-L47) · [保存和恢复](https://github.com/saitoasukakawaii/EONSim-new/blob/21b749d8b5b1b4e9544c09f7297befbda81d7801/src/physics/fsi/state.cpp#L122-L155)
- **测试路径。** 当前测试提交对默认与候选、壁和内部网格的两步真实解分别核对节点递推；覆盖切换时间方案后重启拒收、切步后的回放和共享迹约束。新增解析矩可直接分辨错用统一网格速度分母。实测严格浮点模式 FSI 单元 Jacobian、超弹性单元回归及 40 项 CI 选测自测通过。[测试提交](https://github.com/saitoasukakawaii/EONSim-new/commit/a82ca9d839f7e8a780e71fabab9af6aae99dec7e)
- **Windows 双域默认驱动。** 早期 Astra 驱动曾在 `fsi_interface_faces` 的 `MPI_Alltoall` 处发生 SIGSEGV。随后在相同 Windows PETSc 3.25.5、Intel MPI 2021.5 单 rank 环境下，基线 `aadcccc8` 和候选 `a82ca9d8` 使用原分区或直接读取网格均通过界面交换。两版默认配置在 `MatGetFactor` 请求 `superlu_dist` 时退出 1，本机 PETSc 构建缺少该包。Astra 原 EXE 复跑也到达同一 LU 错误。早期 SIGSEGV 的根因仍未确定。[双域默认驱动及 GDB 对照](../research/data/fsi-validation-01/windows-dual-domain.md)
- **Windows 原生 LU 控制。** 在候选 `a82ca9d8` 上用 `-pc_factor_mat_solver_type petsc` 运行原版 `verify_fsi_svfsi_time.py`，七次求解均报告 PETSc 原生 LU，脚本退出 0。默认和候选各接受两步，时间阶分别为 [1, 2] 和 [2, 2]。壁与网格递推、切步回放、重启一致性及跨模式重启的预期拒绝均通过。此收据覆盖本机小型双域单 rank 控制。[原生 LU 运行记录](../research/data/fsi-validation-01/windows-native-lu.md)
- **Windows 时间积分回归。** 原版测试先通过新增壁映射检查，随后停在原有短步 RCR 断言。基线与候选的流量绝对误差同为 4.6411763e−12，原容差为 4e−12。保留原版 FAIL，继续诊断的日志在两版间逐字节一致。[基线和候选回归](../research/data/fsi-validation-01/windows-regression.md)
- **审查结论。** 两份提交覆盖已确认的首步时间映射偏差。局部导数和解析矩未显示需继续修改该路径的证据。回流面几何与积分点 VMS 存在算法差异，其对全窗结果的影响仍需独立弱式与因果对照。848 首步和 850 四步阶段已有独立通过收据。更长轨迹、接受态原方程重建及 Linux 回归按各自收据判定。正式最终审查待协调器确认最终 Git head 和动态 CI 后进行，本稿不签发数值验收。

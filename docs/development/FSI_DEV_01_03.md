# FSI DEV 01–03 · 2026-12-12 · 验证中

基线 fdc787a1。生产候选 dfb518684ddbdc6dd9f288032a1ec1ad8b2fe314。禁止据此宣称提速或放行默认算法。

## 技术草稿 · 方向展开与约束拓扑

SNES 回调冻结 operator_state，prepare_direction 调用 prepare_jacobian_action。KSP 通过 MatShell MatMult 进入 Context::apply_direction。VecCopy 后取 owned 值并清空方向缓冲的 ghost 尾段，前向更新期间执行 owned 回调，End 后只复制 ghost 尾段。FSI action_phase 按单元读取方向，支持缓存与直接作用，输出按原顺序以最多 512 项 ADD_VALUES 提交。非阻塞错误投票与向量装配重叠，Wait 后再诊断。

固定步内 x=Tq+g，检验投影记为 W。对固定 W 和 T，约化作用为 W DR(x)[Tv]。网格迹方向使用 mesh_dt 乘速度方向，入口速度方向为零。网格试探列可有非零方向而对应测试行消元，不能直接假定 W=T 转置。若映射随状态变动还需 DW、DT 和 Dg。几何核复核应使用 d(det F)=det F tr(F^-1 dF)，d(F^-1)=-F^-1 dF F^-1。尚未逐项核验弱式、材料、稳定化与 RCR。

| 数据 | 所有者和有效范围 | 更新 |
|---|---|---|
| halo_slots | fsi.cpp 分区计划 | 按约化依赖升序建立，重分区或约束拓扑变更须重建 |
| action_direction | FSI workspace | 每次作用按 owned 与 halo 两阶段覆盖，动态 slot 每次取值 |
| operator_state 与单元切线 | Context 与 FSI workspace | 冻结点准备，action_ready 守卫。回退和复用待测 |
| direction_ghost 与 direction | Context | 每次 MatMult 复制并更新，数组视图在通信前恢复 |

P1 5d3fe0d 将 owned 阶段 N 次 needs_ghost 改为 H 个有序分隔点与 N-H 次展开，无新增索引表。空、连续及交错 halo 保持顺序。实际收益待测。保留 VecCopy，避免引入通信期别名。

P0 风险 dfb5186 将 SNES 和 shell 的失败投票、来源选择、消息广播接入 collective::check。MPI 返回错误时原路径可能继续使用无效结果。未注入 MPI 故障，无已复现死锁结论。

## Release 验证入口

服务器 workspace/dev-dfb5186，增量 bundle SHA256 938512ff7800b82dba9a31fef1d32bdce0028e68f475c9ad348cea04803b6ecb。GCC 11.5.0，Open MPI 4.1.8，PETSc 3.23.7。先验收 matrix_free_mpi1/2/4 和 fsi_element_jacobian。独立弱式、非匹配及性能对照尚未运行。946 保持 UNKNOWN。

## 2026-12-12 · 953/954 四组对照

953 在 独立构建目录验证 F 的 Release、matrix_free_mpi1/2/4、fsi_element_jacobian、domains_alpha_verification 和 nonmatching_fsi --checks state，全部通过后自动提交 954。服务器目录 ~/workspace/dev-factor-38ad，保存 954.runs.json、954.pairs.json、954.summary.json。D 的非匹配界面与 generalized-alpha 另见 949。e408c7b 恢复映射后完整 Git 树与 D 相同（e3b83e7292ad93049f33550f46d703755387eead），复用 D 二进制和测试记录。D 的 eonsim SHA256 为 4e99768279e8a4b2a70daaed91e52c697b51f8e2d60414c7f8b6be3839940552。

四组均含 MPI 错误检查。固定 2 MPI、核心 0/1、4 步 BE、Full P、缓存、SIMD、通信重叠，排除 4 次预热，8 个平衡区组共 32 次。表中为各组中位数。

|组|提交|映射补集|工作区复用|rank 0 Jv μs|求解 ms|峰值 MiB|
|---|---|---|---|---:|---:|---:|
|F|38ad07c|关|关|222.897|59.169|27.684|
|C|dfb5186|开|关|217.191|58.765|26.934|
|E|21a7e40|关|开|210.452|58.401|28.576|
|D|8450dfc|开|开|203.996|58.407|26.777|

951 的三对映射计时未见稳定收益，952 撤回后又发现 Jv 退化。954 控制了 MPI 版本和组内次序。映射的配对 Jv 加速比 F/C 为 1.027（1.008–1.063），E/D 为 1.032（1.021–1.061），交互比中位数 1.004（0.972–1.027），没有明确额外交互效应。工作区复用 F/E 为 1.059，C/D 为 1.067。保留两项。F/D 配对 Jv 为 1.094（1.084–1.141），求解为 1.012（1.002–1.037），峰值内存比为 1.035（0.874–1.073）。不能确认节省内存。Ghost 计时含复制，不能直接解释为 MPI 等待。

每次 Newton 2+3+3+3，Krylov 11，MatMult 22。绑定和拓扑一致，解码输出相对首个 F 预热最大绝对差 2.22e-16。只作短窗口筛选。独立弱式和逐次真实残差仍需单独核验。

SNES 的 snes_callbacks.cpp 在复用 P 时调用 local_values(x,operator_state)，刷新或启动时复制当前 values，两路均调用 prepare_direction。FSI prepare_action 在更新前清除 action_ready，完成后才置位。保留 VecCopy 和独立方向缓冲，当前 owned 回调需要连续数组，避免在前向通信期间暴露 PETSc 的活动缓冲。

## 从四面体弱式到方向作用 · 技术草稿

固定已接受的历史和当前试探方向。令 B 为当前单元边矩阵，H=δB B⁻¹，g 为当前形函数梯度，V 为体积。由逆矩阵及行列式微分得到 δV=V tr H，δg=−Hᵀg。对节点场 u，δ∇u=Σ δuₐ⊗gₐ−∇u H。流体使用当前构形，弹性网格的参考梯度冻结于已接受构形，两处不可混用。

记 Mₐᵦ=(1+δₐᵦ)/20 为归一化 P1 质量矩阵，bₐ=ρ(uₐ−wₐ)，mₐ 为惯性、对流及给定载荷的节点强残量（不含压力）。在启用对流时，δmₐ=ρδuₐ/hᵤ+δ∇u bₐ+∇u δbₐ，δbₐ=ρ(δuₐ−δdₐ/hₘₐ)。关闭对流时去掉后两项。单元动量弱式除以 V 得到

    Σ Mₐᵦ mᵦ + [μ(∇u+∇uᵀ)−p̄I]gₐ + κ div(u)gₐ
      + τ Σ Mᵦ𝚌 (bᵦ·gₐ)(m𝚌+∇p).

连续性对应 div(u)/4 + τ gₐ·(m̄+∇p)。每项按 δ(Vf)=δV f+Vδf 展开，δ∇p=Σδpₐgₐ−Hᵀ∇p。SUPG 要同时微分输运、检验梯度和强残量。以 G=4^(−1/3)Σgₐ⊗gₐ 表示正则度量，流速二次项 ΣMₐᵦ rₐᵀG rᵦ 对两个相对速度及 G 都求导。若 s=1/τ，则 δτ=−τ²δs，δκ=δs/tr G−s tr(δG)/(tr G)²。固定系数分支没有这些增量。对应 fsi_element.cpp 的 dm、dtested、dsupg、dcontinuity。

结构内力按参考体积 V₀ P(F)gₐ⁰ 积分。方向项为 V₀ DP(F)[δF]gₐ⁰，δF=(βh/γ)Σδvₐ⊗gₐ⁰ 适用于二阶 alpha 阶段速度未知量。结构惯性另乘有效质量系数。由阶段插值得有效惯性步长 α_f γ h/α_m，位移增量系数 βh/γ。启动步走实际 derivative 分支。界面位移列在约束展开中取 mesh_dt，结构速度列由材料核内部转位移，不能再乘一次。约束模板的 test 路径只取插值权，trial 才含时间因子，入口方向消除提升项。

压力面有向面积向量 A=(e₁×e₂)/2，δA=(δe₁×e₂+e₁×δe₂)/2。压力功微分含 δp A+pδA。回流负部在活跃侧须包含相对速度和法向的导数，切换点一般无双侧经典导数。RCR 令权向量为 w(d)，出口行取 (p−p_ref)/Z−wᵀu，动量贡献 wp。相应增量为 δp/Z−wᵀδu−δwᵀu 与 wδp+pδw。rcr_coupling.hpp 的异号交叉块及唯一属主的 1/Z 与此一致。config.cpp 和 reduced_layout.cpp 均拒绝参考投影与 RCR 同用，不能把非匹配回归当成移动出口验证。

以上是独立纸面推导与静态比对。尚未取得全材料切线、回流切换点及 RCR 的独立数值证明。

## 955 · 两种预条件矩阵的残差审计

954 未启用 true_residual_checks。955 使用 D 的已校验二进制，增加 -nonlinear_true_residual 和 -ksp_monitor_true_residual，保持 FGMRES rtol 1e-12、atol 1e-15。两个任务各 4 步，初始真实残差与 RHS 范数之比均为 1。逐次按 max(1e-12,1e-8 ‖b‖₂) 检查，逐场按 1e-12+1e-8 initial_RMS 检查。

|路径|线性通过|最大真实残差|分场通过|最大 RMS/限值|
|---|---:|---:|---:|---:|
|Full P，缓存、SIMD、重叠|11/11|1.190e-16|16/16|0.038838|
|Reduced P，直接路径|11/11|1.534e-14|16/16|0.038838|

服务器 dev-factor-38ad/residual-D 中 956 为模式 0，955 为模式 1。PETSc 真实残差验证线性解的一致性，不能独立证明弱式正确。

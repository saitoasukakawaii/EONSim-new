# L2：离散、算子与约束

状态：采用。首版以 assembled 低阶 FEM 为执行路径；高阶及通用设备路径仍按需求扩展；FSI 已有显式选择的 partial assembly 和 matrix-free。

2026-10-30 的扩展契约集中于 [通用 FEM 规划](GENERAL_FEM_ARCHITECTURE_PLAN.md)：§4 区分空间/基/DoF 泛函，§5 规定一般边界与 lifting，§7 分离排列和 PC 树，§8 从形式项及约束支撑生成图，§11 规定批次模板分派。G0 已接入语义身份与 PC 树，G1 已实现二维标量所需边界和图/输出子集；完整多阶空间、通用形式图和高阶批次仍待实现。后续 #51–#53 已交付固定 FSI 图、可选 Jacobian COO、默认固定残量 COO 和合资格持久求解会话；#55–#59 扩展自适应 PC、RCR、field AMG 与压力/界面 PC；#61–#65 已增加显式选择的精确 matrix-free Jv、partial assembly、reduced P 和多层鞍点机制。具体支持与限制见 [当前能力矩阵](../development/CURRENT_STATUS.md)。

### 物理场的实现顺序

- **标量基础：** 先用 Poisson 贯通 mesh/DoF/装配/求解，并为 ALE 网格扩展复用。热输运和 CHT 是后续业务扩展，不先做完整热求解产品。
- **不可压流：** 先稳定化 Stokes，再 Navier–Stokes；等阶 P1/P1 必须有相容的压力稳定化，不能省掉稳定项换取“先跑通”。先保持低 Reynolds 数，不同时加入湍流闭合。
- **固体：** 先独立静/动态线弹性，再用于小变形单体 FSI；有限变形阶段先在独立结构加入可压缩超弹性再耦合。接近不可压缩时才引入相容混合形式，不以极大体积模量掩盖锁死。
- **刚体与耦合：** 流体/固体独立可用后，做单轴刚体动力学和 ALE，再单体刚体 FSI，最后单体弹性 FSI；分离式算法排在单体主线交付后。
- **时间积分：** BE 是独立瞬态及首个单体 FSI 的共同基线，动态固体/刚体按时间关系恢复位移。G5 已引入变步 BDF2 与两类 generalized-alpha，统一适用各场、接口和切线系数；具体支持矩阵见 [时间契约](../development/TIME_INTEGRATION.md)。具体独立未知量见 [单体 FSI](L2_MONOLITHIC_FSI.md)。

统一定义离散残量 `R(x; history, dt)=0`，Newton 解 `J Δx = -R`。首版采用手写局部一致切线或现有可靠公式；AD 在复杂材料确实降低维护成本时引入。修改时间离散后，切线必须包含对应状态/导数之间的链式系数。

### 求解器选型保持直接

| 系统 | 起步选择 | 扩展方式 |
|---|---|---|
| SPD 热传导、约束充分的线弹性 | CG＋合适 AMG；弹性提供刚体近零空间信息 | 依据迭代数调整层级与粗网格 |
| 含对流的一般非对称系统 | GMRES；预条件随迭代变化时用 FGMRES | 按 block 或区域改善预条件 |
| 速度/压力鞍点 | 小模型先用 PETSc 已配置的 LU 直接解作基线，再转 field-split | 为压力 Schur 构造与离散匹配的近似 |
| 非线性/强耦合 | SNES＋明确残量/Jacobian 回调，必要时线搜索 | 一次只改善一个瓶颈，不嵌套大量自定义求解框架 |

对块矩阵 `J=[A B; C D]`，Schur 为 `S=D−C A⁻¹B`。实际实现用子求解作用，不显式形成 `A⁻¹`。压力质量矩阵可作为适用情形的初始近似，不能假定对所有流动、时间步和稳定化都有效；PETSc 的 field-split 也需要问题相容的 Schur 预条件。[PETSc KSP 文档](https://petsc.org/release/manual/ksp/)

在单体流体与弹性 FSI 的 [GPU Schur](../development/CUDA_SCHUR.md) 中，FULL 分解决定速度和压力修正的应用顺序，SELFP 的 `D − C diag(A)⁻¹ B` 只为压力块建立代数多重网格。ALE 和结构依次使用当前整体 `r − Jz` 对应的行。近似逆只作用于预条件向量，FGMRES 及最终真实残差仍使用原耦合方程。CPU/GPU 对照须同时检查整体向量与各物理场，避免大尺度分场掩盖其余分场的实现偏差。

### 三维独立流体的分步验收

`fluid.coupling` 决定离散方程的求解过程。PISO、SIMPLE 的候选场都须通过原稳定化速度和压力方程的逐字段验收。Chorin、IPCS、RIPCS 在收敛的预测场上冻结压力投影算子，分别验收预测动量及投影方程，另存最终原方程残量。统一约束增量为零，受约束行反力来自校正后完整场。求解过程不提交物理历史，步被拒绝时抛弃预测场、压力增量和加速历史。

压力算子使用同一 SUPG/PSPG 离散的导数块。投影的质量逆作用与时间项的一致质量匹配，集中近似仅用于压力预条件。闭域调整压力规范时逐域平移整个压力场，包括增量法的旧压力和 RIPCS 的旋转项。开域保留自然载荷给出的绝对压力。见 `5869ccc`、[通道示例](../../cases/fluid/piso.yaml)和[验证记录](../development/CODEX_SESSION_LOG.md)。

## 离散表达与存储表示分开

### FEM-GEN-01：现有二维 H1 标量的共用生产路径

`ScalarElementSpec` 分别记录几何顶点数和场次数，当前只接受 Tri3/P1、直边
Tri3/P2 和 Quad4/Q1。`scalar_element.hpp` 提供参考基、参考 trace、物理梯度及
固定体/边积分数据；体积分沿用 Gauss-4 张量积或 Duffy 变换的 16 点，边积分
沿用 4 点。Quad4 在四角验证映射，P2 的中点是场 DoF，不增加几何顶点。
这些实现属于 `geometry`，没有 MPI/PETSc、文件读写或积分点动态分配。

`ScalarSpace2D` 借用既有 `MeshPartition` 与可选 `ScalarP2Space`，提供原序
cell/edge DoF、位置、边界标签和代数 ID。它不重新分区、重编号或复制全局场。
`make_scalar_layout` 是 `fem` 层的通信/代数适配：P1/Q1 仍调用
`make_field_layout`，P2 沿用原来的 owned-count Allgather、owner 校验和完整
owned-row CSR；语义 space 分别保持 2 和 3。视图和源存储必须同寿命，源拓扑、
分区及编号改变后须重新准备。

`ScalarLocalSystem` 与 `add_scalar_volume_point` / `add_scalar_boundary_point`
属于 `kernels`，只累加固定容量局部矩阵和 RHS。调用者提供积分点扩散系数、
质量系数、源项与可选历史场；自然边界遵循 `k grad(u).n + alpha u = g`。
kernel 不评价配置、不插入 PETSc、不通信、不提交历史。两条实际驱动
`scalar2d.cpp` 和 `scalar_p2.cpp` 都使用这些接口。后续 FEM-GEN-02 将材料准备、
FEM-GEN-03 将装配与约束提交提取为 physics 的私有共享实现；纯 Neumann 的
物理均值归一化、时间映射和 accepted/trial 提交继续由原驱动负责。

该交付是 G2/G4 的二维标量子集，不包含一般混合空间、统一形式图、任意约束、
三维高阶、设备后端或通用多物理端口。接口细节与运行边界见
[二维标量契约](../development/SCALAR_2D.md)，执行证据见
[FEM-GEN-01 验证记录](../development/FEM_GEN_01_VALIDATION.json)。

### FEM-GEN-02：静态二维扩散材料的坐标与生命周期

`ScalarDiffusion2D` 是无 MPI/PETSc 依赖的有限、对称正定 XY 张量值类型；
正数 k 解释为 kI。构造完成后只读，积分循环不重复正定检查。
`ScalarMaterialPlan` 属于 physics 的私有准备层，由 P1/Q1 与 P2 两个实际
驱动消费；它解析 dimension=2 的区域、检查全局存在性并按本地单元顺序缓存材料。
部分区域覆盖使用默认值，不借用三维材料的全覆盖语义。

局部 kernel 累加 `grad(Ni)^T K grad(Nj)`，没有标签查询或集合通信。
自然边界始终使用 `n·K·grad(u)+alpha*u=g`；显式输入 g 已是通量，不能
再乘材料。连续场跨材料界面的系数跳跃由各侧体积分表达；没有额外界面状态。
共享准备不新增时间状态，accepted/trial、P2 空间整数身份和原输出协议继续有效。
旧 kI 输入保留原签名/算术；新张量及 P2 区域材料的全部系数和解析后的标签进入
独立重启签名域。GEN02 的交付范围是静态分区域常张量，运行输入见
[二维标量材料](../development/SCALAR_2D.md#区域与各向异性材料fem-gen-02)；
静态仿射 K 及其点值生命周期由下文 GEN08 扩展。

### FEM-GEN-03：静态装配计划、试算工作区与约束提交

`src/physics/scalar_assembly.hpp/.cpp` 是 P1/Q1 与 P2 的私有装配桥接，属于
`physics`，消费既有空间、材料、局部 kernel 和 `LinearSystem`；不向 `fem` 或
`algebra` 引入物理驱动依赖。`ScalarAssemblyPlan` 拥有固定体/边积分数据、原序
代数行号、解析后的边界条件、相邻几何单元及 owned Dirichlet 支撑；仅保存值与
索引，不保存指向自身成员的借用指针。空间、几何、分区或配置改变后重新准备。

准备阶段先在 `local_stage` 完成本地几何、材料与外边条件校验，再共同检查配置
标签的全局存在性，最后在独立的本地阶段准备 owned 约束。外边 owner 和其端点
owner 可以不同；缺失外边条件必须先在几何阶段共同报告，不能让另一 rank 的
端点标签查询先抛异常。布局构建及其 P2 Allgather 在这些本地回调之外。

`ScalarAssemblyWorkspace` 只保存可覆盖的局部矩阵/RHS 和约束值，不拥有已接受
时间历史。每次尝试先清零并完成全部本地数值评价，检查矩阵、载荷、Dirichlet
值和 lifting 的有限性；全部 rank 完成错误归约后，才创建 PETSc 系统并按
原序体单元、原序自然边界插入。`local_stage` 回调不含 MPI/PETSc collective，
失败时广播首个出错 rank 的原因并共同退出，不发布部分装配系统。

两个具体驱动通过模板参数提供源项、自然载荷与本质边界评价，保留原积分次序和
各自的浮点乘法结合。源项/自然边界在 stage 时刻评价；Dirichlet 先计算端点
值，再以 `(1-alpha_f)*accepted + alpha_f*g_endpoint` 映射到 alpha stage。
相交条件按原标签次序合并，冲突门槛仍为 `1e-12*max(1,abs(g),abs(next))`。
约束只作用于 owned 行；对称行列消元及非零 lifting 仍由 `LinearSystem` 完成。

仅稳态、所有配置边界为 Neumann 且实际反应全零时提交常数零空间，兼容性门槛保持 `1e-11`；
物理体积零均值仍由驱动按 FE 积分计算。时间接受/重试、检查点签名、P2 整数
空间身份和原输出协议不移入装配层。P1/Q1 的独立边界梯度通量诊断也保留。
新增工作区使 P1/Q1 采用随本地单元/自然边界数增长的贡献暂存；未测量性能，
不据此宣称加速或内存节省。本切片不提供一般 MPC、悬挂节点或通用形式引擎。
源码与实际验收边界见 [FEM-GEN-03 证据](../research/data/fem-gen-03/validation.json)。

### FEM-GEN-04：区域静态容量与瞬态质量项

FEM-GEN-04 的无反应方程 `c*u_dot - div(K*grad(u)) = f` 中，`scalar2d.capacity` 是正有限
默认标量，`capacity_regions` 独立覆盖 dimension=2 的材料 tag；`regions`
继续只覆盖 K。容量是单元内常数，允许跨共形材料界面跳跃，不引入新的场或界面状态。
名称解析到唯一整数 tag，同一系数映射内的名称/数字别名重复必须拒绝。
两种系数各自回退默认值，配置 tag 的全局存在性按排序并集共同检查；本地空区域
不得跳过 collective。名称/系数错误先沿既有准备阶段同步，再进入存在性检查。

`ScalarMaterialPlan::cell_capacities` 与本地单元顺序一致，准备后静态只读。
共享装配接收驱动的 `effective_dt` 与可选 reference；reference 非空时，
每单元以 `c_cell/effective_dt` 同时形成一致质量矩阵和历史载荷，保留旧除法顺序。
kernel 仍只消费数值，不解释标签、通信或提交历史。统一常 K 的制造解源项允许
使用区域 c，并在 stage 时刻取 `c_cell*rate*u-K:Hessian(u)`；原 K 区域与
manufactured 禁止组合保持。P1/Q1 既有容量率诊断使用同一单元 c。

静态 c 不改变时间未知量：接受历史保存 u，alpha rate 保存 u 的算法导数；
没有容量加权历史或新增 checkpoint dataset。不启用下述反应、仿射容量/扩散或仿射 Robin 签名扩展时，省略容量映射或空映射保留原签名
域与参数序列；非空映射分别使用 `scalar2d-capacity-v1-`、
`scalar-p2-capacity-v1-`，记录完整 K 和 c 的默认值及排序覆盖，包括本 rank
没有的区域和未被单元使用的默认值。配置身份不能只由本地实际单元系数推断。

现有输出 `integral` 仍为 `integral(u)`；静态热容量解释下的储量为
`integral(c*u)`，无反应的全 Neumann 情形满足其时间导数等于体源与外向梯度通量积分之和。
瞬态质量项约束常数模态；实际反应全零的稳态纯 Neumann 按无容量权重的 FE 体积均值归一。
FEM-GEN-04 不包含连续空间容量，仿射扩展见下文 FEM-GEN-06；时变容量、非线性热容、焓及材料历史仍未实现。输入与可运行参照见
[区域容量说明](../development/SCALAR_2D.md#分区域静态容量fem-gen-04)。
实现固定于 [b9d61323](https://github.com/saitoasukakawaii/EONSim-new/commit/b9d61323ab0f6f70799334d03979fd14d0541811)。
本地 Release 已检查独立离散轨迹、加权储量、完整历史恢复与配置拒绝，实际网格、
1/2 rank 范围和原始身份见 [FEM-GEN-04 证据](../research/data/fem-gen-04/validation.json)；
对应[远端源码 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47740298063)
已通过 92/92 Release CTest、59/59 Python，0 数值跳过与旧数值复用。
最终文档 head 检查及合并状态以 [PR #98](https://github.com/saitoasukakawaii/EONSim-new/pull/98)
为准。没有空间/时间阶加密或性能测量结论。

### FEM-GEN-05：非负反应、零空间与历史载荷

`c*u_dot-div(K*grad(u))+r*u=f` 中，`scalar2d.reaction` 是有限非负默认标量，
省略时为零；`reaction_regions` 按 dimension=2 的唯一名称或正整数 tag 独立
覆盖。零覆盖合法，局部无该区域合法，全局不存在的配置区域必须拒绝。
`ScalarMaterialPlan::cell_reactions` 按本地单元原序缓存，K/c/r 三个配置映射
的 tag 按排序并集共同检查；名称、别名与系数错误先在本地准备阶段同步。

局部 kernel 的反应系数只增加 `integral(r*N_i*N_j)`，不进入 reference 历史
载荷。单元常容量的瞬态质量系数仍为 `c_cell/effective_dt`，只有它乘历史场；把 r 合并进
该系数会改变方程。alpha 的反应作用于 stage 未知量，时间层、端点恢复和
非零 Dirichlet lifting 沿用。r 为零时跳过反应乘加，保留原扩散/质量算术。
统一常 K 的制造源项增加 `r_cell*u`，允许容量/反应区域；K 区域与 manufactured
的原禁止组合保持。自然边界定义不变，反应不产生内部边界载荷或梯度系数项。

现有连通域与 SPD 扩散下，任一实际单元 r>0 即约束常数模态。准备阶段仅对
有反应配置的稳态全 Neumann 候选，在标签存在性检查后归约实际 `any(cell_r>0)`；
不得把 collective 放入可能提前抛出的本地回调。正 fallback 可能被全部实际
区域的零覆盖替代，正反应区域也可能仅在一个 rank 上，因此判定不能取自配置
默认值或单 rank 结果。旧零反应配置不增加该归约。全局实际反应为零才执行原
`1e-11` 相容性检查及 FE 体积零均值；有正反应时不投影载荷或减去解/制造解均值。

K、反应与 Robin 的全部梯度为零且未启用下述仿射容量域时，反应默认值为正或映射非空则启用 `scalar2d-reaction-v1-` /
`scalar-p2-reaction-v1-`，完整记录 K/c/r 默认值、映射数量及排序后的规范 tag
与系数，包括全零覆盖、未使用默认值和本 rank 没有的区域；反应 `+0/-0` 规范
为同一数值。默认 r=0 且映射为空时，沿用原 K/c 签名域与参数序列。
静态反应不新增材料历史或 checkpoint dataset，P2 整数身份及接受/重试协议保留。

P1/Q1 的反应积分独立使用求解所得 stage 场，已有率积分仍只含 c；有反应配置
时追加日志列并在 `stage_flux_balance` 中增加该项，旧配置保留原三分量归约与
日志列。P2 不新增这类诊断。全 Neumann 的储量关系为
`d/dt integral(c*u)+integral(r*u)=integral(f)+integral(n·K·grad(u))`。
日志中的边界通量由 FE 场梯度重建，不是施加的自然边界载荷积分；因此
`stage_flux_balance` 与弱式源汇平衡、代数真残量应分别解释。有限网格上前者
可以非零，而后两者仍满足各自容差。
GEN05 不包含连续空间反应，静态仿射扩展见 GEN07；实际支撑上的负反应、
时变与非线性反应仍不支持。输入和运行边界见
[反应项说明](../development/SCALAR_2D.md#静态非负反应fem-gen-05)。

固定实现为 [10bccaa4](https://github.com/saitoasukakawaii/EONSim-new/commit/10bccaa49642b9d48317e61ca80bbfdf9be4d396)，
本地 PETSc 3.23.7 Release 六项不同 CTest、32 项 Python 选测检查通过。
新增数值 gate 的 10 场景/22 命令、恢复 gate 的 26 项结果/37 命令，以及旧
K/c 配置和 GEN04 区域容量域的跨版本零差结果，见
[FEM-GEN-05 证据](../research/data/fem-gen-05/validation.json)。这些数值结论
覆盖所列固定网格及 1/2 rank，不包含新的收敛阶或性能测量。源码[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47745259936) 已实际通过 **94/94 Release CTest、60/60 Python**，0 数值跳过、0 历史复用；源网站构建按改动范围跳过。最终文档检查与合并状态以 [PR #99](https://github.com/saitoasukakawaii/EONSim-new/pull/99) 为准。

### FEM-GEN-06：仿射容量与实际单元支撑

`capacity` 和 `capacity_regions` 统一接受旧正常量或严格的
`{constant: c0, gradient: [gx, gy]}`；两键均必填，系数分别有限。
`ScalarCapacity2D` 表示物理 XY 上静态 `c0+gx*x+gy*y`，区域覆盖整套函数。
非零梯度允许负截距；只在实际使用该函数的单元上要求正有限，不对未使用
fallback 的无支撑位置求值。零梯度规范为旧正常量，所有 signed zero 统一。

实际单元的每个几何角点都必须 c>0 且有限。Tri3/P1、直边 Tri3/P2 的三顶点
几何及 Q1 的四顶点几何形函数非负且和为 1，因此仿射 c 的单元内取值为角点
值的凸组合，角点检查覆盖整个单元。该论证依赖几何形函数，不依赖 P2 场基
函数的符号；不推广到任意高阶几何或非仿射系数。实际积分点仍执行正有限守卫。

容量的支撑检查位于 solve 准备的既有 geometry `local_stage`；`-prepare` 对
容量只验证语法/系数，不证明实际域正性。所有局部错误同步后才进入 K/c/r 标签
排序并集的存在性归约，不新增 collective，不把 MPI 放入可能抛错的本地回调。

`ScalarAssemblyCell::capacities` 与原 16 个积分点一一对应，准备后只读。
GEN06 的 `source(cell,point,c_q)`、局部质量/历史和 P1/Q1 的 stage 容量率/MMS 诊断消费
同一缓存。瞬态矩阵为 `K_e+M_c,e/effective_dt+R_e`，历史载荷仅为
`(M_c,e/effective_dt)*u_reference`；其中 `M_c,e=integral(c*N_i*N_j)`。
常量单元保持原位置的一次除法与局部乘加次序，非恒定单元逐点相除。静态 c 不
引入 `grad(c)`、材料历史或额外 checkpoint dataset；BDF2/alpha 历史、阶段与
端点时间、lifting 和接受/重试规则均保留。统一常 K 的 MMS 使用积分点 c，原
K 区域/MMS 禁止组合及自然通量定义不变。

K、反应与 Robin 的全部梯度为零时，任一配置容量梯度非零，包括未使用 fallback，启用
`scalar2d-affine-capacity-v1-` / `scalar-p2-affine-capacity-v1-`。新域记录完整
K/c/r 默认值、规范 tag 的排序映射和容量截距/梯度；当前单元取值不能替代完整
配置身份。K、容量、反应与 Robin 的全部梯度为零时保留更早域与参数次序。日志 `integral` 仍为
`integral(u)`；静态容量储量为 `integral(c*u)`，全 Neumann 时满足 GEN05 的源汇关系。

该缓存每本地单元增加 16 个 double，容量模型相较单值增加两个梯度分量；
没有性能或峰值内存测量。实现与输入见
[仿射容量说明](../development/SCALAR_2D.md#静态仿射容量fem-gen-06)。远端实现固定于
[63cd861f73f98e9443d80d33f3537b45e81473f3](https://github.com/saitoasukakawaii/EONSim-new/commit/63cd861f73f98e9443d80d33f3537b45e81473f3)，
其 tree `c174320bbd45188854f826680511b5cbc6837d7d` 与原本地实现
`fdeef04685f63b743fa39c3450e2ad4eae7807da` 相同，基于
`d8571036491501dc73b39cea4126320d5c1e6c3d`。Release 构建、六项不同
CTest 与 33 项 Python 已通过；新数值 gate 首次覆盖 6 场景、12 命令、
24 个接受步，GEN05 零梯度两场景/四次双向恢复均零差，mixed 示例实际满足
`E=5+t` 的已记录误差范围。新增恢复 gate 的 33 项结果/43 命令包含四次零差
恢复、十二项签名拒绝、十三项非法配置拒绝和四项单 rank 几何拒绝；后者覆盖
内部 Gauss 点为正却角点非正及有限系数求值溢出。实际来源与范围见
[FEM-GEN-06 验证记录](../research/data/fem-gen-06/validation.json)。本轮恢复后核对
源码与原证据指纹一致，复用原本地通过证据，未重跑本地数值项。此前公开上传被自动审批
阻止，用户随后明确批准。[PR #100](https://github.com/saitoasukakawaii/EONSim-new/pull/100) 已由账户 `saitoasukakawaii` 于北京时间 2026-12-07 13:27:49 合并为 [9362bd2c2ab80f9400b73ad1d7a44b7afb69dd88](https://github.com/saitoasukakawaii/EONSim-new/commit/9362bd2c2ab80f9400b73ad1d7a44b7afb69dd88)，
其 tree 与已验证实现相同，父提交为 `d8571036491501dc73b39cea4126320d5c1e6c3d`；
源码分支已删除。
源码[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47754037574) 已实际通过
**96/96 Release CTest、61/61 Python**，0 数值跳过、0 历史复用；六路测试名称
集合一致，所有 receipt 来源指向本 run 与同树 checkout
`70f53398abcbd68acfac6c892d1640a69656fad5`，三份 artifact ZIP 的字节数与摘要
均已按 API 核对。精细误差仍来自原本地证据，不作为远端新增测量。
源码[网站任务](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47754037486) 仅执行改动判定，构建及隔离检查步骤跳过；
源码 96 项 CTest、61 项 Python 的证明冻结于 PR #100。后续记录基于
`main@9362bd2c2ab80f9400b73ad1d7a44b7afb69dd88` 通过独立纯文档补充 PR 交付，
required/new numerical 均为 0，不把源码证据计作跨 PR 复用；该补充的完整网站
构建、四项保护检查及合并结果在对应 PR 的实际记录中归档。
这些结果没有新增性能或收敛阶结论。

### FEM-GEN-07：仿射反应、积分点定解与重启身份

`ScalarReaction2D` 表示物理 XY 上静态 `r0+gx*x+gy*y`；`reaction` 与
`reaction_regions` 接受非负有限标量或严格 `{constant, gradient: [gx, gy]}`。
区域覆盖完整定律，三个系数映射独立回退。所有系数有限，零梯度要求截距非负；
非零梯度允许负截距，只在实际使用该定律的单元上检查非负有限。未使用默认值
不在无支撑位置求值。与容量不同，反应为零的顶点、边及整个区域合法。

原 geometry `local_stage` 同时检查每个实际几何角点和积分点的 r。
Tri3/Q1 的非负几何形函数使仿射 r 为角点值的凸组合，角点检查覆盖整个单元；
P2 仍使用三顶点几何。`-prepare` 只验证反应语法和系数，solve 才检查实际支撑。
标签存在性归约保留在所有本地错误同步之后，不在可抛错回调中增加 collective。

`ScalarAssemblyCell::reactions` 按原 16 点顺序缓存 r，源项回调更新为
`source(cell,point,c_q,r_q)`。矩阵、统一常 K 的 MMS 和 P1/Q1 阶段反应诊断
共用该缓存；局部 kernel 的反应项仍只进入 `R_e=integral(r*N_i*N_j)`，
不进入质量历史载荷。自然通量、alpha stage、端点恢复、lifting、状态提交与
checkpoint dataset 不变，不引入 `grad(r)`、材料历史或新的 DoF。

有反应配置的稳态全 Neumann 候选依据全局实际 `any(r_q>0)` 约束常数模态；
不能用截距、配置默认值或单 rank 结果替代。全局实际全零时继续执行旧
`1e-11` 相容性和 FE 零均值规范。仍限于现有连通域，不新增分连通分量零空间。

当全部扩散与 Robin 梯度为零且任一配置反应梯度非零时，`scalar2d-affine-reaction-v1-` /
`scalar-p2-affine-reaction-v1-` 优先于仿射容量域；记录完整 K、容量与反应的
默认值和规范 tag 排序映射。容量和反应均以截距/XY 梯度三元组记录，即使
容量恒定或默认值未被使用。K、反应与 Robin 的全部梯度为零时保留原各域、参数次序和常量
算术；signed zero 与数值等价的名称/标签写法规范一致。

缓存每本地单元另占 16 个 double，反应定律比原单值多两个梯度分量；尚无
速度或峰值内存测量。[输入与可运行 mixed 示例](../development/SCALAR_2D.md#静态仿射反应fem-gen-07)
对应实现 [2ecfaec4](https://github.com/saitoasukakawaii/EONSim-new/commit/2ecfaec43ad14d0e794ff71c5d94362bef6244df)。
新增独立数值、恢复/拒绝与 mixed 示例已在锁定 Release 下验证，实际范围见[验证收据](../research/data/fem-gen-07/validation.json)；远端资格与合并以 [PR #102](https://github.com/saitoasukakawaii/EONSim-new/pull/102) 为准。时变、非线性
和更高次反应、连续 K、新拓扑、性能与多节点资格均未在 GEN07 扩展；静态仿射 K
见下文 GEN08。

### FEM-GEN-08：仿射 SPD 扩散、强弱式与边积分点值

`ScalarDiffusionLaw2D` 表示静态物理 XY 定律 `K=K0+x*Gx+y*Gy`，
与继续作为有限 SPD 点值的 `ScalarDiffusion2D` 分开。三个对称系数各存
`(xx,xy,yy)`，不把不一定 SPD 的截距或导数伪装成已验证点值。原正标量和
常矩阵仍有效；严格 `{constant, gradient: [Gx, Gy]}` 的三个系数均可使用
有限标量或对称 2×2 数组。标量导数表示该数乘 I，允许零和负数。区域覆盖
完整定律，三个材料映射仍独立解析 tag、独立回退；不引入表达式或通用材料接口。

零梯度在配置阶段保持旧 SPD 校验，常量求值直接返回已验证点缓存。
非零梯度只先要求全部系数有限；K0/Gx/Gy 无须 SPD，实际使用该 law 的几何
闭域上 K 才必须严格 SPD。Tri3 与合法 Q1 的非负几何形函数使
`K(x)=sum_a N_geometry,a(x)*K(x_a)` 成为角点矩阵的凸组合，故所有角点
严格 SPD 足以覆盖单元。直边 P2 仍使用 Tri3 几何，场基函数的符号不参与该证明。
零特征值的角点不合法，即使全部内部 Gauss 点仍为 SPD；不采用容差修正或裁剪。

solve 几何准备的原 `local_stage` 检查实际角点、体积分点和外边积分点的
有限性与 SPD，复用点类型的稳健行列式比较；有限输入在坐标求值时溢出同样拒绝。
未使用默认值不在无支撑位置求值；`-prepare` 对 affine law 只做语法和系数
验证，原网格有效性与分区检查保留。所有本地错误同步后才检查全局 tag 存在性。
没有在可能抛错的局部回调里加入 collective。

`ScalarAssemblyCell::diffusivities` 缓存原 16 个体积分点张量，
`ScalarAssemblyBoundary::diffusivities` 缓存原 4 个外边点的邻单元张量。
`source(cell,point,K_q,c_q,r_q)` 与 GEN08 的 `natural(edge,point,K_q)` 消费相同点值；
GEN09 为后者增加同一边点的 Robin 系数参数。
局部 kernel 累加 `grad(N_i)^T K_q grad(N_j)`，弱式不另加 `grad(K)`。
制造解按强式计算，必须使用

\[
f=c\,\dot u-K:\nabla^2u-b\cdot\nabla u+r\,u,
\qquad b=(G_{x,xx}+G_{y,xy},\ G_{x,xy}+G_{y,yy}).
\]

仅 MMS 在准备阶段计算并检查 b 的有限性；显式 forcing 不因未使用的导数和
溢出而拒绝。内置 MMS 支持单一全域 K law，仍拒绝 K 的区域覆盖；分段 K 的
源与边界由用户显式给出。边界 MMS 使用边积分点 K，显式 conormal/Robin
数据仍是完整载荷，不能再次乘材料。

P1/Q1 的重构梯度通量诊断也读取边点缓存。Gmsh 将外边端点重排成相邻单元
CCW 边方向，partition 保留顺序；缓存与既有参考边积分点一一对应。
K 静态不变，不增加时间导数、材料历史或 checkpoint dataset；质量历史项
仍只使用 c，alpha stage、lifting、接受与重试、P2 整数身份均沿用。
SPD 扩散不改变现有连通域的常数模态及实际反应判定规则。

所有 Robin 梯度为零而任一配置 K 梯度非零时，包括未使用默认值，选用
`scalar2d-affine-diffusion-v1-` / `scalar-p2-affine-diffusion-v1-`。
记录默认及全部规范 tag 排序区域的 K0/Gx/Gy 九系数，以及完整 c/r
截距/XY 梯度三元组和映射数量；常量、未使用默认值与非本地覆盖均不省略。
所有 K 与 Robin 梯度为零时保持原六类签名：各向同性、张量/区域、区域容量、常反应、
仿射容量、仿射反应，参数次序和原常量算术保留。signed zero 与标量/矩阵
等价写法在身份中规范一致；新签名不采用物理采样值代替配置。

体/边扩散点缓存分别保存 48 double/单元和 12 double/外边；另有每单元两个
b 分量以及 law 的常量点缓存。没有测量速度或总内存，不将缓存描述为已证实优化。
实现固定于 [6b2f2296](https://github.com/saitoasukakawaii/EONSim-new/commit/6b2f2296b9539828f53a6f433576d7dd7d333ee2)，
[输入与实际 mixed 示例](../development/SCALAR_2D.md#静态仿射扩散fem-gen-08) 及
[本地验证收据](../research/data/fem-gen-08/validation.json) 给出独立数值、同版/
跨版恢复、非法角点与单 rank 错误同步证据；远端源码资格跟踪
[run 47765497815](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47765497815)，
最终检查与合并状态以 [PR #103](https://github.com/saitoasukakawaii/EONSim-new/pull/103) 为准。
支持范围限于既有二维空间、静态物理 XY 仿射 SPD K；时变、非线性、更高次 K、
半正定或不定扩散、新拓扑、性能和多节点资格均未扩展。

### FEM-GEN-09：仿射 Robin、闭边支撑与边界身份

现有 Tri3/P1、Quad4/Q1、共形混合网格及直边 Tri3/P2 支持
`n·K·grad(u)+alpha(x,y)*u=g`，其中 `alpha=a0+ax*x+ay*y` 静态定义于物理 XY。
Robin 的 `coefficient` 接受原正有限标量或严格 `{constant, gradient: [ax, ay]}`；
两键必填，三个数均有限，未知/重复键、错误形状及 NaN/Inf 拒绝。非 Robin
条件不能填写 `coefficient`，其 `ScalarRobinCoefficient2D` 默认构造仅表示未使用的
零 sentinel；显式零常量或零梯度零截距仍拒绝，不将 Robin 自动改成 Neumann。
零梯度保持旧正数校验和常量直返，不执行坐标乘加；signed zero 统一规范化。

非零梯度允许零或负截距，正性只要求在该标签实际施加 Robin 的闭直边上成立，
不要求原点、相邻单元内部或其他边界上的延拓为正。对端点 x0、x1，
`alpha((1-t)*x0+t*x1)=(1-t)*alpha(x0)+t*alpha(x1)`，`0<=t<=1`；
两端严格正即可覆盖整条边。P2 场迹基函数的符号不影响此几何结论。
零端点或负端点都拒绝，即使内部 Gauss 点全部为正；实际四个边积分点还须
复验正有限，捕获有限系数在坐标求值时的溢出。检查只作用于 Robin 支撑，
置于 solve 几何准备的原 `local_stage`，局部错误同步后才检查全局标签存在性。
`-prepare` 验证语法/系数及既有网格条件，不证明实际 Robin 支撑正性。

`ScalarAssemblyBoundary::robin_coefficients` 按原四点顺序缓存 alpha；非 Robin
trace 保持零值。`natural(edge,point,K_q,alpha_q)` 与局部边矩阵使用同一缓存。
边界弱式贡献为 `B_R,ij=integral_R(alpha*N_i*N_j)` 与 `b_R,i=integral_R(g*N_i)`；
显式 g 已是完整 conormal 加 alpha*u，不再次乘 K 或 alpha。MMS 用同一边点 K
和 alpha 构造 `g=n·K·grad(u_stage)+alpha_q*u_stage`，保留两驱动各自原通量算术。
不产生 `grad(alpha)` 项，不改变体 PDE；Robin 作用于当前 stage 未知量，
历史载荷仍只由容量质量矩阵产生。BE、变步 BDF2、generalized-alpha、端点恢复、
Dirichlet lifting、接受/重试及 checkpoint dataset 均沿用。

既有连通域上任一真实正 Robin 边通过 `integral_R(alpha*v^2)` 约束常数模态，
故继续采用现有配置边界 anchoring，并验证配置标签确实全局存在；不新增
零/负 Robin、多连通分量或纯 Neumann 规则。端点正性与场基函数正性无关。

未启用下述三次、区域源项或时序域且任一配置 Robin 梯度非零时，使用 `scalar2d-affine-robin-v1-` /
`scalar-p2-affine-robin-v1-`。记录边界数量、按规范 tag 排序的全部边界 type、
alpha 截距/XY 梯度三元组及完整 value/rate，再记录默认和全部区域的 K 九系数、
c/r 三系数与映射数量，包括常量、非本地边界/区域和未使用材料默认值。
即使不同定律在当前边上取值相同，也不能用边点采样值替代完整配置身份。
全部 Robin 梯度为零时，七类旧域保持原参数序列：GEN08 的仿射扩散域和此前
各向同性、张量/区域、区域容量、常反应、仿射容量、仿射反应六域；旧边界
参数序列不追加梯度或数量，正标量与等价零梯度对象保留原身份及常量算术。

缓存另增 4 double/外边，定律保存截距和两个梯度；没有速度或总内存测量。
生产实现固定于 [f25ed2da](https://github.com/saitoasukakawaii/EONSim-new/commit/f25ed2da38282a302aac3b7beb47345913dcfac9)，
[严格输入与 mixed 示例](../development/SCALAR_2D.md#静态仿射-robinfem-gen-09) 给出使用方式。
本地 Release 构建、三个相关 CTest、40 项 Python 与 standalone 局部算子检查已通过。
新数值 12 场景由首轮 10 项和夹具修复后 2 项补跑覆盖，恢复首次 139 结果/193 命令、
GEN08 两代表族四次双向恢复与实际 mixed 示例通过；没有将分次覆盖写成单次绿跑。

远端[源码 run 47773363736](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47773363736)实际通过 102/102 项 Release 与 68 项 Python，未复用旧数值来源。完整网站/草稿隔离和文档 head 的来源复用在最终 PR 检查中核实。

统一入口为[GEN09 验证记录](../research/data/fem-gen-09/validation.json)。本增量不扩展时变、
非线性或更高次 Robin、曲边/新拓扑、新时间格式、性能及多节点资格。

### FEM-GEN-10：显式三次输入与有限元场次数

`ScalarFunction` 的 `polynomial` 接受六项或十项，物理 XY 单项式顺序为
`[1,x,y,x²,xy,y²,x³,x²y,xy²,y³]`，继续乘以 `exp(rate*t)`。源项、初值与
Dirichlet/Neumann/Robin 的 `value` 共用求值；这不改变 P1/Q1/P2 空间、DoF、
几何、积分规则或材料定律。仿射反应乘二次场、仿射 Robin 乘二次迹所产生的
三次数据可以直接配置。现有 Gauss4 对新增多项式载荷的体/边积分次数足够；
这一结论不扩大畸变 Q1 扩散刚度的精确性声明。

初值在零时刻求值，源项与自然载荷在方法的共同 stage 求值，Dirichlet 在
端点求值并经原 lifting 插值。有限性检查留在已有本地错误同步阶段，失败不
提交 accepted/history。六项输入或四个三次项全零时跳过高次乘加；未启用后述
扩展时保留全部旧 checkpoint 签名域和参数次序，只规范化新增四项的 signed zero。

未启用后述区域源项或时序域且任一配置函数的三次项非零时，使用 `scalar2d-cubic-data-v1-` 或
`scalar-p2-cubic-data-v1-`。身份包括 source/initial/全部边界函数的十项与 rate、
边界数量和规范 tag/type、所有 Robin 截距/XY 梯度，以及完整默认和排序区域
K/c/r；未使用配置同样保留。事件、步长、网格/P2 整数空间身份和 dataset 不变。
新增实现固定于 [6ba2d85c](https://github.com/saitoasukakawaii/EONSim-new/commit/6ba2d85c4ae385d8abeab9338df99f6dffe27240)，
实际验收范围见 [GEN10 验证记录](../research/data/fem-gen-10/validation.json)。
本阶段未新增三次场空间、任意表达式、时间函数或性能资格。

### FEM-GEN-11：独立区域体源与单元选择

`source_regions` 按 dimension=2 的规范 physical tag 覆盖整个源函数；未覆盖单元
回退全局 source。它与 K/c/r 的区域映射独立，支持原标量及六项/十项多项式，
每项可有自己的时间因子。解析后的 `ScalarMaterialPlan::cell_sources` 按原单元
顺序缓存选择结果，积分点不再查名称。映射缺省或为空时继续直接使用全局源，
不改变旧算术。它表示区域体源，不创建内部界面载荷或区域初值。

配置 tag 必须全局存在，本地没有该 tag 合法；材料与源标签的排序并集在局部
错误同步后统一检查。manufactured 禁止该键，包含空映射。源值仍在共同 stage
求值；P1/Q1 的 source 积分诊断采用同一单元选择，P2 未新增通量诊断。
没有时序表时，非空映射启用 `scalar2d-source-regions-v1-` /
`scalar-p2-source-regions-v1-`，记录全部默认和区域函数、规范映射数量/标签及
初值、边界、材料，即使配置未使用也保留。空映射保留旧域；数值等于 fallback
的非空映射仍属于新身份。该能力已由
[PR #106](https://github.com/saitoasukakawaii/EONSim-new/pull/106) 合入；
[输入契约与示例](../development/SCALAR_2D.md#独立区域源项fem-gen-11)给出完整用法。

### FEM-GEN-12：时序表沿用原时间算子

已知函数可写为 `P(x,y)*T(t)`，T 是从 t=0 开始、时间严格递增的至少两点
`time_series`。区间内连续线性插值，末点以后保持末值；与显式 rate 键互斥。
无表时保留原指数函数和旧空间乘加次序。源、每个区域源和全部边界 value 共用
该函数；initial 也接受表，但只取 t=0。GEN12 本身保持 K/c/r 与 Robin coefficient 静态，
不改变局部空间、质量历史、积分点或矩阵结构。

配置阶段收集所有已配置体源及边界表的 `0<t<final_time` 样本时刻，与显式
events 排序并精确去重；包括未使用默认源，排除 initial。实际时间推进沿用
TimeStepper 的事件截断，接受到事件后清除 BDF2/alpha 的就绪标志，下一步
BE 启动。体源与自然载荷在既有共同 stage 求值；Dirichlet 先取端点值再 lifting，
初值和稳态输入取 t=0。试算不改变表；重试重新评价载荷，求值溢出经既有
local_stage 同步报错，不当作可重试的线性失败。

`ScalarFunction` 保存 `shared_ptr<const ScalarTimeSeries>`：配置、规范区域图及
per-cell 副本共享只读样本，避免每个单元深复制整表。表内二分查找每次 O(log m)，
没有缓存时间因子。异号端值使用加权和，避免直接相减溢出；同号分支保持
区间界限，精确 knot 与尾段直接取样本值。有限表值不保证 `P*T` 有限，最终
场数据仍由原求值检查保护。这里是内存结构与算术性质，未测量性能收益。

未配置下述 GEN13 反应时序表时，任一配置函数含表的最高优先级身份为 `scalar2d-time-series-v1-` /
`scalar-p2-time-series-v1-`。全部函数写十项空间系数、rate、样本数与完整表，
无表样本数为 0；源区域数量即使为 0 也写入，然后编码规范区域、边界及
完整默认/分区域 K/c/r。未使用源、initial 的未来样本和终时之外的 knots
不能丢弃。原有效 events、step_sizes 和网格/P2 精确整数身份继续参与；
无表路径完全保留 GEN11 及更早域，没有新增 checkpoint dataset。

事件命中采用既有 `32*epsilon*final_time` 容差，不保证任意接近的 knots
分别命中。延长终时使未来 knot 加入有效事件时会改变签名；不承诺任意延时
重启。表只表达连续载荷，不提供跳跃、周期或一般不可分离数据。
实现固定于 [e369ad53](https://github.com/saitoasukakawaii/EONSim-new/commit/e369ad53b25b17967d00f0a3b9ca6999e37da7ea)，
详见[输入与验证范围](../development/SCALAR_2D.md#连续分段线性时序载荷fem-gen-12)、
[GEN12 证据](../research/data/fem-gen-12/validation.json)及
[未发布算法说明](../../website/drafts/tabulated-loads-and-time-events.md)。

### FEM-GEN-13：已知时变反应与固定空间计划

`ScalarReaction2D` 将已验证的静态空间基底 `r0(x,y)` 乘以已知非负时序因子 `S(t)`，
`reaction` 和 `reaction_regions` 独立选择完整空间/时间定律。含 `time_series`
的对象必须给出 `constant`，`gradient` 可省略为零；无表的静态对象仍要求
`constant` 与 `gradient`。parser 验证全部样本后创建共享不可变表，原生 C++
调用者承担相同的已验证表前置条件；这不增加表达式或通用材料状态接口。

准备后的空间计划保持只读，`ScalarAssemblyCell::reactions` 缓存空间基底。
配置含任一反应表时才分配 `ScalarAssemblyWorkspace::reactions`，保存本次试算
有效积分点值；每个使用表的单元每次试算只求一个时间因子。矩阵、MMS 源项和
P1/Q1 反应积分诊断共用相同的 `r0*S(t_stage)`，P2 不新增该诊断。反应只进入
当前反应矩阵，容量质量及其历史载荷仍只含 c，不引入 `r_dot*u`。

几何准备独立检查实际单元所有顶点和积分点的空间基底非负有限，零时间因子
不能掩盖非法支撑。每次 stage 还检查闭单元顶点及积分点的有效乘积非负有限，
避免漏掉内部积分点尚有限、角点已经溢出的情形。错误在 `local_stage` 中
共同传播后、任何 PETSc 插入之前终止，不作为可缩步重试的线性收敛失败。
稳态纯 Neumann 的常数零空间按分布式实际 `r0*S(0)` 归约决定；未来正值、
未使用默认或单 rank 结果都不能代替 t=0 的全局有效算子。

任一配置反应表启用最高优先级 `scalar2d-time-reaction-v1-` /
`scalar-p2-time-reaction-v1-`，完整身份包含所有默认/区域定律、未来样本及
原载荷、边界和时间控制；无反应表时保留 GEN12 及更早域的次序和静态算术。
试算工作区不提交材料历史，也不增加 checkpoint dataset。输入、共同 stage、
事件恢复与实际验证范围见 [GEN13 契约](../development/FEM_GEN_13_TIME_REACTION.md)。

借鉴 libCEED/MFEM，把算子理解为：全局分布式未知量 → 本地含 ghost 场 → 单元自由度 → 积分点值/梯度 → 物理响应 → 转置累加。对同一试探/检验空间的线性问题，可以用 `A = Pᵀ Eᵀ Bᵀ D B E P` 表示这一分解（此处暂不包含非零本质边界修正）：

| 符号 | 本文语义 | 首版实现责任 |
|---|---|---|
| `P` | 全局 owned 到本地含 ghost 的取值及其反向累加 | MPI/PETSc 适配层 |
| `E` | 本地到单元自由度的 gather/scatter | DofMap/装配计划 |
| `B` | 形函数值、梯度等有限元评价 | 局部 FEM |
| `D` | 积分点系数、几何权重和物理作用 | 几何数据＋物理 kernel |

这是设计分解，不要求显式创建上述矩阵。混合场可以有不同的试探/检验映射；非线性问题用积分点函数及其导数替代固定 `D`，不能强行套成对称正定矩阵。符号用于本文，不混同于各上游库全部 API 的具体记号。

首版只实现 assembled；以后若改 partial assembly 或 matrix-free，保留物理含义，替换存储和 apply 路径。局部积分循环可以融合，避免为每个数学步骤引入一次动态调用。算子作用与几何/系数 setup 分离，但在固定 Tet4 小问题上无须提前做设备调度框架。

## 约束只保留一个事实来源

约束关系由 DoF/constraint 数据描述，装配和解恢复消费同一数据。首版仅实现实际需要的 Dirichlet；周期、悬挂节点、MPC 出现时沿同一语义扩展。不要让 kernel、矩阵后处理和恢复各保存一份独立规则。

FSI 阶段必须增加已明确需要的接口运动学映射：弹性界面速度关联，或有限维刚体运动约束。这些是实际单体装配需求，不要求先实现面向任意约束的通用引擎；当前候选点相关映射的导数不能套用固定约束公式而遗漏。

对线性问题 `Au=b`，以 `u=C û+g` 表示自由未知量到完整场的仿射映射，则缩减系统为 `CᵀAC û=Cᵀ(b−Ag)`。非线性对应 `R̂=CᵀR(Cû+g)`、`Ĵ=CᵀJC`（约束映射固定时）。本节 `C` 与上一节通信映射 `P` 不同；约束随未知量变化的情况需要另行推导。

实现可选择消元或一致的行列处理，不必构造 C。非零边界值修改 RHS/残量的方式必须与切线一致；只清零一行可能破坏 CG 所需对称性。field-split 的 IS、nullspace、图结构和恢复都使用最终有效的代数编号，不从原始 mesh ID 猜测。

## 求解 operator 与预条件器各有职责

### 多步预测与弹性 FSI 子域

`-nonlinear_krylov_predict` 使用前两个 Newton 序号独立保存的线性修正，`-nonlinear_krylov_history` 指定每个序号的深度，范围 1 至 6，默认 2。只有经过当前受约束方程的原始残差验证的修正才可保留。超过两列后，用当前算子 $J$ 重新构造 $J D$，对像空间做两遍正交化，对方向 $D$ 同步施加相同列变换。若某列的正交余量与其初始范数之比不超过 $\sqrt{\epsilon}$，舍弃该列。复算残差没有严格减小时使用零初猜。历史不替代物理状态，重试、跳步和缺失的 Newton 序号会使相关历史失效。较深的历史需要额外分布式向量、矩阵乘法与归约，应同时核对 `MatSolve`、预测和总时间。

默认在预条件器重建时清除预测历史。显式联合使用 `-nonlinear_adaptive_pc -nonlinear_krylov_predict -nonlinear_krylov_retain_on_refresh` 时，允许在复用到期、矩阵漂移或迭代数增长引起的数值刷新中保留修正向量。每次重算当前 Jacobian 下的像。任意进程发现时间系数变化、上次失败或强制失效时，全体进程同时清空历史。选项必须跨进程一致。参见[双域 FSI 单节点复现实验](../../benchmarks/kernels/fsi_server/README.md)。

`-schur_fsi_sweep` 需与 `-schur_pc -schur_local_ilu` 联用，要求速度、压力、网格和弹性结构四场。多进程结构块默认用一层重叠的 ASM 及局部 ILU(0)，速度和网格沿用进程内 ILU，压力保留 SELFP 与 GAMG。单进程沿用原子块策略。前缀子选项可覆盖默认值。该策略仅调整预条件器，单体残量、当前 Jacobian 和收敛门槛保持不变。

### 独立流体的固定 COO Jacobian

多步瞬态固定网格默认在本地构建有向节点对图，逐单元按原顺序累加每对节点的 4×4 密集块，
包括本地单元触及的 ghost 行。每个单元节点对只缓存一个 32 位槽位，块数值和槽位合计
每 rank 默认至多 64 MiB，`-fluid_matrix_cache_mb` 可调。建图临时数组、线程工作区和 PETSc 内部存储另计。任一 rank 超预算时全体回退。
显式 `-fluid_coo false` 使用逐单元写入，`-fluid_coo true` 选用未压缩贡献序列。

`-fluid_coo` 只在固定网格独立流体中启用。`NonlinearSystem::set_jacobian_coo` 在首次
solve 前 collective 调用一次，接收本 rank 的全局行/列贡献序列，允许重复项、远程行和空序列。
索引范围及行列长度在准备阶段共同检查；系统额外保留 owned 对角项，以支持仅有约束的行。
PETSc 可以重排准备数组，因此驱动向其传入副本，回调始终使用原始贡献次序。
拓扑、分区或代数编号变化必须重建系统；`-fluid_coo` 不涉及 FSI/ALE、在线重分区或动态稀疏图。

COO 回调看到非空 Mat 时只填借用的 `jacobian_coo_values()` 数值区，不调用矩阵插入或
COO collective。驱动在每次 Jacobian 评价前清零整个缓冲；所有 rank 完成局部评价并汇总
错误后，才用 `MatSetValuesCOO(..., INSERT_VALUES)` 共同覆盖矩阵。该操作仍对重复项求和，
同时恢复上次约束替换前的物理矩阵数值，然后再执行同一 `MatZeroRows`。
失败评价先排空残量 Vec stash，不发布部分 COO 矩阵；原有 domain-error、重试和共同状态
提交规则保持不变。回调不得保存/提交历史，残量-only 评价不触碰 COO 数值。

普通路径的 `assembly_finalize_seconds` 包含 Vec/Mat 最终装配；COO 路径改为包含 Vec
最终装配及集体 COO 数值更新。`callback_seconds` 仍包括局部物理计算和残量插入，COO
下还包含切线缓冲写入。`fluid_element_report.insert_seconds` 在 COO 下测量 Vec 插入及
局部切线复制或块累加，**不包含**后续 COO collective。这些指标不可称为纯通信成本，也不可通过
两种路径的 insert 时间直接推导总加速。一次性图准备在 solve/这些阶段计时之外，单独记录
在 `fluid_element_report.matrix_setup_seconds`，全贡献模式还输出 `fluid_coo_plan.setup_seconds`。
同一图的准备时间只计一次，端到端墙钟包括该准备成本。

此扩展采用 PETSc 的[固定 COO 图](https://petsc.org/release/manualpages/Mat/MatSetPreallocationCOO/)
和[批量数值更新](https://petsc.org/release/manualpages/Mat/MatSetValuesCOO/)，不新增另一套 MPI
贡献累加逻辑。数值/恢复验收及实测范围见 [HPC-02](../research/FLUID_COO_ASSEMBLY_2026-10-30.md)。

### FSI 固定图、贡献计划与数值更新

默认 AIJ 与显式 `-fsi_coo` 共用
[`fsi_coupling_pattern.hpp`](../../include/eonsim/fsi_coupling_pattern.hpp) 的物理依赖：
流体测试行依赖流体与 ALE 列，参考网格 Laplace 的每个分量只依赖同一网格分量，
结构测试行依赖结构速度。掩码先作用于物理局部槽，再分别使用 test-row 与 trial-column
映射；接口 mesh 的测试行丢弃，试探列仍通过结构速度或刚体速度的别名参与耦合。
分量约束只删除相应映射，不能把行列合成同一个有效编号集合。

| 未约束 Tet4 的物理依赖槽 | 支持规模 | 完整局部矩阵槽数 |
|---|---:|---:|
| 流体与 ALE | `16*28 + 3*4*4 = 496` | 784 |
| 固体 | `12*12 = 144` | 144 |
| 同一单元评价流体与结构的旧弹性模式 | `496 + 144 = 640` | 1600 |

这些是物理依赖槽数，约束、接口别名和相邻单元合并后才得到代数图。绝不根据某个
Newton 状态的数值零删图。所有 owned 对角项、固定 RCR 的速度与压力耦合、移动 RCR 的
压力/速度行对面内几何列的导数均保留；刚体行列通过同一接口映射和其自身对角项进入图。
两种矩阵路径具有相同的唯一坐标集合，不能把贡献条数当成最终唯一 `nnz`。

默认路径由 reduced layout 的 PREALLOCATOR 直接填充最终 AIJ，并将所有权转给
`NonlinearSystem`，不从完整图反查容量后重建矩阵。数值写入按同一物理掩码打包紧凑矩形，
过滤负行列并保留重复代数 ID 与物理行列次序；当前接口 `mesh_dt` 只在打包时应用。
准备期检查别名测试行的块次序，不能证明贡献累加次序保持时，该单元回退 dense 插入。
最终图填充完成后才开启 `MAT_IGNORE_ZERO_ENTRIES`；该选项不用于推导图。
`MAT_NEW_NONZERO_LOCATION_ERR` 继续拒绝未声明的非零位置；未提供完整图的通用计数
预分配路径仍使用 allocation 检查。紧凑块必须和完整局部切线的物理依赖同步维护。

`FsiAssemblyPlan` 缓存活动分量、测试行、试探列、接口 mesh trace 掩码和接口相邻单元。
拓扑、分区、有效编号与约束支撑固定时计划有效；当前 ALE 坐标变化不重建图。
每次时间步尝试重新使用 `mesh_dt`，不会缓存 generalized-alpha/BDF2 或缩步后的旧链系数。
端口的符号准备和数值评价共用枚举函数，其数值使用本次 trial 几何、压力和时间系数。

`-fsi_coo` 跳过默认 PREALLOCATOR 图。准备阶段把本 rank 的 `K` 条单元/端口/刚体贡献
按 reduced local row 分桶，再按全局行号遍历各桶、在桶内按全局列号排序，合并为 `U`
个不同坐标。输出仍按全局 `(row,column)` 排序，保留 `uint32_t` 的原贡献到数值槽映射。
所有发出的非负测试行须存在于 `local_to_global`；缺失时共同报错。K 项临时行数组在
分桶后释放，随后仅积累 U 项唯一全局坐标；分桶不改变数值贡献的原始累加次序。
超过该索引宽度的本地贡献数共同报错，不截断索引。每次评价先清零 `U` 个值及额外 owned
对角值，再按固定单元、端口、刚体次序累加；接口别名和跨单元重复值在本 rank 合并，
跨 rank 的贡献继续由 PETSc 求和，不额外复制 MPI 反向累加。
`K` 个 scatter 索引及单元局部 tangent 槽仍需存储，值缓冲按 `U + owned` 增长。
图准备的排序、临时坐标、PETSc 内部计划和长期数值缓冲须分别核算。

FSI 残量默认独立启用固定 Vec COO 计划，`-fsi_residual_coo false` 恢复逐单元
`VecSetValues` 对照路径，与矩阵是否使用 COO 无关。残量序列包含单元测试行、每个端口
的牵引与流量行以及 owner 上的刚体项；负行忽略，重复/远程行由 PETSc 累加。
所有 rank 的回调成功后，代数驱动才共同发布 Mat/Vec COO 缓冲；失败缓冲不发布，
已有普通插入的 stash 仍排空。约束替换、原始反力、域错误和时间步提交规则保持一致。
装配模式不是物理状态，可在同分区 checkpoint 恢复时切换。
`NonlinearSystem` 为每个实际发布的回调 Vec 准备残量 COO；不能假定 `VecDuplicate` 会复制
通信计划。持久 residual Vec 在 setter 中准备，SNES 线搜索工作 Vec 首次使用时准备，
后续按对象身份复用；借用 Vec 不被额外保有。Jacobian-only 回调的 scratch 残量没有消费者，
不建立 COO 计划、不发布该残量或替换其约束；物理回调、零缓冲和矩阵约束仍保留。
普通 Vec 插入模式仍共同排空 stash，初始化需要 J 和 R 时仍发布完整残量。

仿射 Tet4 固定稳定化且无活动回流面时，FSI 流体块复用当前几何上的解析速度与压力切线。
12 列 ALE 导数按 P1 一、二阶矩计算，保留体积、梯度以及逐节点网格速度对位移的导数。
当前度量或回流面保留速度与 ALE 的 Dual 路径和解析压力列，残量 VMS 仍传播全部 28 列。
若材料或稳定化依赖压力，必须同时扩展解析列或恢复相应 AD 方向。
参考网格 Laplace 系数按单元缓存并直接填写同分量切线，当前压力面积项直接使用解析导数。
当前体积和面几何有效性仍检查，零压力不能绕过面检查；FD 参考路径保留。
界面力从接口相邻流体/结构单元的原始物理残量重放，端口牵引另外纳入，不能用已投影残量替代。

默认 `-fsi_threads 1`；OpenMP 构建可显式增加线程数，采用最多 64 单元的有界批次。
线程只评价纯 kernel 并写各自工作区或不重叠的贡献缓冲，主线程按固定次序做 compact
COO 累加和 PETSc 插入。失败在线程 join 后再进入 rank 间错误同步。详见
[线程与通信契约](L2_PARALLEL_MEMORY_AND_BACKENDS.md)。

`FSIFluidAleJac` 包含融合残量，`FSIFluidRes` 只包含独立残量评价；线程批次用
`FSIElementBatch` 记录批次总成本，worker 不调用 PETSc 事件记录。
`FSIInsert` 包含主线程的残量写入/Vec 插入、切线 scatter/Mat 插入，不包含随后的 COO
collective；线程直接写入的不重叠残量缓冲属于批次区间，不另计到主线程 insert。
这些事件有包含关系，不能相加解释为总装配时间。

`-fsi_assembly_report` 在系统构造时输出 `fsi_assembly_plan` 和 `fsi_execution_plan`。
`pattern_seconds` 包含 reduced 编号、ghost 和默认图准备；`plan_seconds` 包含贡献计划、
本地 COO 去重和共同错误检查；`system_seconds` 包含矩阵接管、Mat/Vec 计划准备和临时
索引释放。`setup_seconds` 是各 rank 本地三个区间之和的最大值，不包括中间的物理数据、
边界和输出准备，不能把各区间独立最大值相加代替它。
`cells/interface_cells/coo_entries/coo_value_bytes` 为 rank 求和，`coo_entries` 是 `U`，
值字节数包含额外 owned 对角值；`coo_value_bytes_max` 为最大 rank 的值缓冲量。
`fsi_execution_plan` 另报原始 `coo_contributions=K`、`coo_scatter_bytes`、残量值缓冲字节数、
请求线程数和批次容量。这些数值不包含 PETSc 内部计划、临时坐标及单元局部槽索引。
`solver_report` 的 `nnz_allocated/nnz_unneeded/matrix_mallocs` 仅描述主矩阵。
同输入前后版本的计时入口是 `scripts/benchmark_fsi_assembly.py`；实现契约不替代数值与性能收据。

在接口语义上区分 `J_op`（Krylov 使用的 Jacobian 作用）和 `P_mat`（构造预条件的矩阵）；首版二者可就是同一个 Mat。后续采用 matrix-free 时，可保留低阶/简化系数 assembled 预条件矩阵，无需强求完整 Jacobian 存储。近似矩阵仍须满足布局、约束、压力规范和尺度的一致性。

多物理残量按字段报告缩放后的收敛量；温度、速度、压力、位移的原始数值不能直接混成一个无量纲意义不明的总范数。首版在 case 中明确各字段特征尺度或绝对/相对容差，不开发通用单位推理器。

### 非线性求解器会话与每次验收

`NonlinearSystem` 除固定 Mat/Vec 和本地 trial 缓冲外，默认复用成功调用的 SNES/KSP/PC
会话、字段分组、归约工作区和诊断 Vec。reuse key 精确比较完整 `SolverConfig`、
`PetscOptionsGetAll` 的完整字符串以及 owned 约束行列表；任何 rank 的 key 改变时全部
rank 共同重建。`SolverConfig` 包含 PC recipe、总容差/迭代上限及各字段尺度/容差。
初值、prescribed 约束值、时间步系数和 Jacobian 数值变化不改变 key，每次调用仍重新
施加约束、计算初始字段范数并更新数值。约束行改变后仍须满足既有图的支撑要求；
分区、布局或图改变则重建整个 `NonlinearSystem`。

跨调用复用只适用于 `SNESNEWTONLS`、Jacobian 与 PC lag 都为 1、未启用显式
reuse-preconditioner 的路径；包括子 PC 在内的相关显式选项也保留每次新建语义。
`-snes_ksp_ew true` 和 `-verify_operator_permutation true` 同样使用每次新建会话。
`-nonlinear_reuse false` 强制每次创建新会话，作为同方程/同容差的对照；关闭复用或不符合
上述资格的会话在成功返回时也立即释放，不保留到下一次调用。
新会话在首次需要 Newton 求解时配置 PC 计划；该次起点 Jacobian 可由首个普通
Newton Jacobian 回调消费一次。必须是相同 Vec/Mat、全部 owner 的初值逐项相等，
并且中间没有残量/Jacobian 评价；任何评价先清除资格，所有 rank 共同决定消费。
已配置的合资格 Schur 会话每次从新残量开始，将初始数值 Jacobian 延后到首个
正常 SNES 回调；每次成功的受约束 Jacobian 都刷新其 USER Schur 矩阵，PETSc
根据当前 Mat 数值状态更新数值 PC。`-nonlinear_initial_jacobian_reuse false`
保留预装配与首个回调各自装配的对照，不将旧时间步 Jacobian 当作新起点切线。
复用对象/符号结构不等于沿用旧 Jacobian 或旧数值因子，也不改变物理验收条件。

求解器回调通过稳定 holder 只在本次 solve 内绑定当前 Context，退出即解除借用，不保留
物理回调、初值或 prescribed 的栈引用。SNES/KSP/PC 先于所引用的 Schur USER 矩阵销毁。
任何异常或最终 `StepRejected` 使会话失效，下一次调用重新创建；同一次线搜索中已恢复的
domain rejection 不使最终成功的会话失效。fatal callback 遗留的 trial Vec 只读锁通过
替换该 Vec 隔离；matrix-free action 失败还隔离 KSP 残量 RHS 并重新准备其 COO 计划。
不手工修改 PETSc 的锁栈，固定矩阵图保留。每次调用重置计数与线搜索初始系数。

显式 matrix-free 路径通过 `NonlinearAssemblyPhases::jacobian_action` 提供精确方向作用；
回调须在所有 rank 一致存在。求解器冻结当前 Newton 状态并更新独立方向 ghost，物理回调
只做局部计算及向量插入，不通信、不结束装配、不提交历史。驱动完成共同错误传播、
向量装配及约束行的单位作用。`-nonlinear_matrix_free_pc_interval` 只控制 assembled P 的
刷新；每次新的非线性 solve 必须首先刷新 P，物理残量及 Jv 始终使用当前状态。
当前 P 仍是完整 AIJ 图，不能从使用 MatShell 推导总矩阵存储已经下降。

matrix-free 仅接受 FGMRES/PIPEFGMRES；PIPEFGMRES 使用右预条件。方向回调发生共同 fatal
错误后，MatShell 暂填有限零值使流水线完成已经发出的 split reduction；KSP 收敛回调在
归约完成后设置负停止原因，驱动无条件抛出原 fatal 错误。错误状态粘滞，后续物理 kernel
不再执行，临时向量从不成为已接受解。正常收敛调用原配置的 PETSc convergence test，
不更改容差或接受条件，不直接访问库内部 split-reduction 状态。

`solver_report` 的 `solver_reused=0|1` 表示本次是否复用成功会话，`solver_generation`
是同一 `NonlinearSystem` 的 SNES 创建序号，从 1 递增；这些字段是生命周期证据，不是
性能结论。约束按 owned 行直接替换；全局约束行数为零时跳过无效的 `MatZeroRows`。
报告另计实际完成的 `jacobian_assemblies`、SNES 的 `jacobian_callbacks`、
起点预装配/复用/延后，以及应用自建 nodal USER 矩阵的 `user_schur_updates`；
后者不表示 PETSc 所有内部 PC setup。显式 `-solver_rank_report` 在原报告同步阶段
附加 rank-local 时长与 owned/ghost 规模，默认关闭，不在热回调另加报告规约。

当前 `NonlinearSystem::solve` 从 `AlgebraLayout::fields` 建立 owned 行分组，并检查字段覆盖且互不重叠。剔除 Dirichlet 替换行后，物理方程按 `sqrt(sum((R_i/residual_scale)^2)/N) <= atol + rtol*initial_rms` 接受；约束替换行按 `max(abs(x_i-g_i)/constraint_scale) <= constraint_tolerance` 接受。只有约束而没有物理方程的字段 RMS 为 0；本地空字段仍参与规约。默认用 `(scale,sumsq,constraint_max)` 的可合并状态将所有字段放入一次归约，避免直接平方的溢出/下溢；`-nonlinear_fused_reductions false` 保留两次归约对照。各 rank 共同验证协议，不收集全局向量。

SNESSolve 返回后始终做一次独立的全新原始残量组装，不复用 SNES 已接受的函数值。
先保存该次原始残量的 owned+ghost 反力，再替换 owned 约束行，执行原有范数和字段验收。
解从该次组装已同步的 local trial 缓冲复制；只有验收成功才返回解与反力，失败仍使会话失效。
原始反力不进入约束误差范数，也不再另做第二次相同物理组装。

`solver.fields` 非空时要求完整列出实际字段，并显式提供每字段的 `residual_scale`；物理 atol/rtol 默认继承外层 solver，允许字段 rtol=0。约束尺度默认 1，约束绝对容差默认外层 absolute_tolerance。省略整个映射时使用尺度 1 及外层容差，仍执行逐字段检查；这只是原数值单位下的默认值，不是自动无量纲化。每次非线性调用在施加 prescribed 后计算初始范数，尺度与阈值冻结到该调用结束；重试时重新计算初始范数。固体静载的未知量为位移、撤载为速度，约束尺度应按当前求解阶段理解。

默认自定义收敛回调先调用 `SNESConvergedDefault`，其返回正停止原因时再检查字段条件；字段未达标则继续迭代。PETSc options 可以覆盖该回调，最终的重新装配检查始终保留，未达标抛 `StepRejected`，共同状态提交发生在成功返回之后。字段配置错误属于输入错误，不进入缩步。显式字段配置或 `-solver_report` 输出逐字段诊断；最终验收失败总会输出诊断。[PETSc 自定义收敛接口](https://petsc.org/release/manualpages/SNES/SNESSetConvergenceTest/)、[默认收敛测试](https://petsc.org/release/manualpages/SNES/SNESConvergedDefault/)。

当前实现仅缩放接受范数，不改变 J、R 或未知量的求解表示，也未缩放线搜索。`cases/fsi/domains/case.yaml` 给出动量 1 N、连续性 0.01 m³/s、人工网格 0.01 m² 的具体小算例尺度。`nonlinear_acceptance` 的 1/2 rank 检查覆盖 10⁻⁸/10⁸ 方程系数、空本地字段、全约束字段、非零反力及正 SNES reason 的最终拒绝；双域例检查逐块达标、失败不提交及重启。

`-solver_report` 在成功求解后按 rank 顺序输出 `solver_node` 层级：路径、PETSc options prefix、KSP/PC 类型、停止原因数值及名称、该层最后一次迭代数、PETSc 记录的范数及 norm_type。顶层 `linear_iterations` 仍是 SNES 本次调用的累计线性迭代数，子层 `last_iterations` 不作累计解释。`reported_norm` 不是重新计算的物理块残量；`norm_type=0` 表示未计算范数，零值不能作为收敛证据。reason=0 表示没有完成该层求解。

`solver_node` 同时报告 `operator_set` 与 `operator_rows/columns`、`operator_local_rows/columns`，对应此 KSP 的 A 算子（不是可能不同的 P 预条件矩阵）。全局尺寸相对于该算子自身 communicator；local 尺寸是当前 rank 的布局，可为 0。未设置 A 时尺寸为 -1；先用 KSPGetOperatorsSet 判断存在，再读取元数据，不为诊断创建矩阵、装配或做规约。子层 global 尺寸不能按 world rank 相加；这些尺寸不代表非零元、内存或累计工作量。

当前遍历 FieldSplit、ASM/BJacobi 本地块和 MG/GAMG 的粗层/下平滑器；默认共用的上平滑器不重复输出。用户另设的独立上平滑器、额外 Schur A00 求解器和其他 PC 类型的子对象尚未枚举。诊断不调用 PCSetUp 或会创建上平滑器的 getter；未建立或不可读的子树输出 `solver_node_unavailable`，不覆盖原求解结论。识别到顶层 KSP 未收敛或 SNES 线性失败时，本地输出层级并抛出带rank、phase、PETSc返回码与原始reason的异常；失败诊断不引入collective。PETSc <3.20的顶层KSP postsolve独立于诊断开关归约PC失败布尔标志，阻止旧PREONLY局部原因码分叉进入SNES或残量诊断；负PC枚举也表示失败，不能对原始枚举作MAX推断。3.19.6/3.23.7的实证与边界见[INFRA-01](../research/INFRA_01_REPRODUCIBLE_MPI_CI_2026-10-30.md)。初始化/配置阶段的 PETSc 错误仍沿原路径报告。

`-linear_report` 同时开启 `-solver_report`，并在每次顶层 KSP 正常收敛后，使用该次实际算子、解与右端项重新计算 `A*x-b`。`linear_residual` 输出原始 L2 范数及右端项范数；`linear_field_residual` 使用与非线性验收相同的 owned 字段划分和尺度，输出方程 RMS 与约束最大值。其独立存储不改变非线性验收基线、解或右端项。这是顶层线性方程的字段残量，不是各子 KSP 的残量，也不作为新的接受条件。KSP 未收敛或开启 PETSc 对角缩放时输出 `linear_residual_unavailable`，避免把不一致的缩放坐标误报为真实残量。

计时输出均取 rank 最大值：`setup_seconds` 为本次 solve 的准备，包含新会话创建或既有会话检查/重绑定，不包含 NonlinearSystem 构造；`solve_seconds` 包含初始装配、Schur 配置/刷新与 SNESSolve；`schur_setup_seconds` 单独记录求解开始时的显式 Schur 配置/刷新；`linear_seconds` 累计顶层 KSP pre/post 回调之间的耗时，包含其中 PC setup 和内层求解；`linear_diagnostic_seconds` 为额外残量测量与输出耗时；`finalize_seconds` 包含最终验收、字段报告及原始反力提取。`linear_started/completed` 统计顶层调用。计时有嵌套关系，且各项最大值可能来自不同 rank，不能相加解释为总耗时；ghost 时间包含在 assembly 时间中。尚无逐子层累计时间或独立 PC setup 计时。

装配细分字段与 `assembly_seconds` 一样，只累计正常完成的 `Context::evaluate`，并在 SNESSolve 返回时冻结，不包含最终验收/原始反力重装配：`callback_seconds` 为物理 assemble 回调（包含 kernel、Mat/Vec 插入或 COO 值缓冲写入，不能解释为纯 kernel）；`failure_sync_seconds` 为正常评价路径上的错误状态 MPI_Allreduce 等待；`assembly_finalize_seconds` 为普通 Vec/Mat 最终装配，启用 COO 时包含实际回调 Vec 首次计划准备及对应的集体数值更新；`constraint_seconds` 为 owned 约束值替换及有约束时的 MatZeroRows。它们均是 assembly 的子区间，不覆盖清零等全部工作。每项独立取 rank 最大，不能相加还原总时间。失败评价的细分耗时被排除；已有 `ghost_seconds` 在评价开头累计，可能包含后来被拒绝的评价，不能用它与这些字段做严格分解。`assembly_finalize_seconds` 包括本地整理和通信等待，不是纯网络时间；远程插入的准备仍在 callback 内。阶段计时本身不提供 kernel/插入各自计时或拒绝评价成本；独立流体另有下述单元级诊断。


跨场材料依赖必须进入导数：例如黏度依赖温度时，一致单体 Newton 需要对应跨场导数。若先用滞后系数或 Picard，明确标记并按完整残量验收。AD 的引入不改变此义务。

依据：[libCEED、MFEM、deal.II、MOOSE 的研究](../research/UPSTREAM_ARCHITECTURE_REVIEW.md)。验证频率只按 [最小验证](../development/BUILD_AND_VALIDATION.md) 执行。


### 独立流体单元级诊断

`-fluid_element_report` 默认关闭，只作用于 `solve_fluid`，不覆盖 FSI/ALE 驱动。启用后每次成功返回的非线性 solve 输出每 rank 的 `rank`、`step`、`local_cells`、`residual_elements`、`jacobian_elements`、`kernel_seconds` 和 `insert_seconds`。两项计数分别是无切线/有切线的已完成单元计算及插入次数；有切线调用同样计算残量，不能把 residual_elements 当作所有残量调用总数。

`kernel_scope=cell` 仅测量单元调用，不含状态和编号收集。`-fluid_threads N` 大于 1 时使用有界的同类型单元批次，`kernel_scope=tile` 包括收集、并行求值、暂存和线程汇合。主线程按原顺序写入，节点对的四个分量独立累加，允许 SIMD。insert 区间包含体单元 VecSetValues 与可选 MatSetValues 或 COO 缓冲写入。两段都排除面载荷、最终 Vec/MatAssembly、COO 集体更新、约束、压力归一化后的反力修正与 I/O。跨线程模式应比较 `phase_total.assembly_seconds`。计时在物理驱动层，工作线程不调用 MPI/PETSc。

统计在每个时间步尝试前重置，覆盖该次 solve 中的全部已完成单元调用，**包含最终物理验收和原始反力重装配**；因此不能与 `callback_seconds` 直接相减。若同次 solve 有被拒绝的试探评价，已完成单元工作仍计入；整个 solve 抛错时不输出该次计数，重试重新计数。输出表示非线性 solve 成功，不代替随后时间提交/checkpoint 的成功状态。

时间是 rank-local，未取最大值或求和；使用 PetscSynchronizedPrintf/Flush 按 rank 输出。关闭时不执行单元级时钟读取、计数更新和报告同步；开启时每单元增加时钟读取，开关扰动已在 [HPC-01E](../research/FLUID_ELEMENT_OVERHEAD_2026-10-30.md) 的小算例上测量，不能外推固定开销或用本诊断直接证明加速。

## 编译期拓扑、布局与积分规则

`include/eonsim/discretization.hpp` 统一维护结构常量：

- `CartesianSpace<Dimension>` 给出向量、二阶/四阶张量尺寸及索引。
- `Simplex<Dimension>` 给出 P1 单纯形节点、面节点、Jacobian 体积因子和解析质量权重。
- `NodalLayout<Element, Components>` 推导单元自由度和矩阵尺寸，提供节点优先的 `dof` 与行优先的 `matrix` 索引。
- `FluidLayout<Element>` 定义速度—压力布局；`CoupledLayout<Element, Elastic>` 定义流体、网格及可选弹性结构的偏移。刚体/弹性 FSI 分别实例化，运行时配置选择入口。

现有内核通过 `Tet4Scalar`、`Tet4Vector`、`Tet4Flow`、`Tet4Ale` 等别名使用这些定义；全局节点索引保留调用者整数宽度。这些模板本身不提供新增物理能力；G1另实现原生Tri3/P1与Quad4/Q1二维标量，具体支持范围见[二维契约](../development/SCALAR_2D.md)。

`include/eonsim/quadrature.hpp` 独立维护积分数值：`GaussLegendre<N>` 提供区间 `[0,1]` 的 1–4 点规则，`SimplexGauss<Tet4Topology,4>` 提供二阶精确的四面体对称四点规则，`TetDuffyGauss<N>` 将每轴 Gauss 点映射到四面体，支持 N=2–4。点、重心坐标和权重全部采用 `inline static constexpr` 数组，不在装配过程中生成。四面体权重之和为 1，积分时乘物理体积。

当前 `FluidQuadrature` 选择对称四点规则，`ErrorQuadrature` 选择每轴四点的 Duffy 规则。改变积分策略应修改这些编译期别名并重新验证。`quadrature_moments` 测试按解析单项式积分检查各规则宣称的精确阶数、权重和与质量矩；既有单元导数和 MPI 算例检查装配行为。

数学系数、坐标轴索引、边界物理标签及外部文件格式类型码保留其原有含义，不作为节点数或自由度尺寸处理。

### 外表面几何（B0）

`build_boundary_facets` 为分区持有的每个外表面建立唯一相邻本地 Tet4、面节点局部编号和对顶点；分区将面交给相邻单元 owner，关联构造不需要通信。只在拓扑改变时重建。`triangle_geometry` 用实际三维坐标计算面积，并由对顶点确定单位外法向，不依赖 Gmsh 三角形的排列方向。固定网格驱动缓存面积/法向；FSI 局部残量使用当前 trial 坐标重新评价，因而几何导数仍进入完整耦合切线。

`BoundaryQuadrature=SimplexGauss<Tri3Topology,3>` 在静态模板中维护三点二阶精确规则，权重和为 1，物理面积在调用处相乘。解析线性面载荷仍可用相同拓扑的质量积分矩。局部几何测试覆盖旋转/缩放、闭面法向和、散度定理及非法邻接；不把局部邻接检查当作分区间完整网格拓扑审计。

### 固定网格的标签流体边界（B1）

`fluid.boundaries` 启用显式标签路径。每个外表面标签都须配置，同一标签上的多条条件使用互不重叠的笛卡尔分量。网格中找不到已配置标签时报错。省略该字段时使用原有的单位立方体通道基准。标签路径支持速度 Dirichlet、给定牵引与法向压力载荷。分量合并规则见 B2。

- `velocity` / `traction` 使用 `value + gradient*(x-origin)`，坐标为物理坐标，`gradient` 为行优先三行矩阵。速度单位 m/s、牵引单位 Pa，梯度相应除以 m。
- `pressure` 的标量 `value` 表示外加压强 Pa，外法向 n 下 `t=-p*n`，装配残量贡献为 `-integral N*t dA`。它不等同于直接指定节点压力，也不包括黏性切向牵引。
- 非稳态每条条件可设置 `ramp_time`，乘 `min(t/ramp_time,1)`；省略或为 0 时立即施加，稳态使用最终值。初始内部场仍为零，初值字段配置尚未实现。
- 瞬态标签压力支持 `pressure_time: {amplitude, period, ramp_time}`。标量 `value` 为均值，振幅单位与均值相同。内层可选启动时间平滑缩放整个正弦加载，与外层线性 `ramp_time` 互斥。自然载荷按积分阶段时刻评价，单位压力面残量允许均值为零。命令行 `-fluid_boundary_history` 对每个接受步输出各标签的面积、外向体积流量和面积平均的离散压力。时间、符号与重启契约见[振荡圆管说明](../development/WOMERSLEY_FLOW.md)。
- 相交速度边界的节点值必须一致；瞬态非零分量还要求相同 ramp。相同约束合并后只在 owned 行施加。自然边界与速度边界共享边缘时，边缘节点仍执行速度约束。
- 按连续压力自由度的节点连通性划分流体域。对自由速度行 (a,c)，在节点 owner 合计相邻面的 `integral N_a n_c dA`。只要有一行的合计超出舍入界，该域压力已有基准。否则该域需定压，并对每个独立 ramp 检查净通量相容性。牵引或压力标签本身不能证明法向速度开放。

`prepare_fluid_boundaries` 在求解前准备约束和固定几何面载荷，时间步只缩放载荷；牵引不依赖 trial，无额外 Jacobian 项。`summarize_fluid_boundaries` 规约每个标签的面积、外向体积流量和面积平均压力，不收集全局场。边界的完整物理配置参与 checkpoint 签名；64 位规范点 ID 分段编码，避免转 double 丢失低位。

代表案例是 `cases/fluid/rotated_channel.yaml`：2×1.5×0.7 m 的旋转平移通道，标签 11/22/33/44/55/66，线性 Couette 速度及常压力。它检查坐标变换后的精确 patch，不替代非线性一般流动的网格收敛研究。

### 区域与分量约束（B2）

`fluid.regions` / `solid.regions` 是按体 `tag` 的材料列表；配置后要求双向完整覆盖，未配置则使用原有全域材料。流体每区域含 `density/viscosity`；固体含 `young/poisson/density/material`，单元内核不查标签。

边界 `components` 指定全局笛卡尔分量，省略为三个分量。未约束分量为零自然牵引；相交边界逐分量检查冲突。固体 `solid.boundaries` 使用 `type: displacement/traction/pressure`，静载和撤载复用同一约束/载荷准备；恒定位移在动态阶段对应零速度，目前不支持固体时间变化位移。

流体闭面净通量预检查使用与约束装配相同的合并节点值，逐分量按其 ramp 分组后积分。相交标签提供的法向分量必须参与检查，未选分量的占位值不得参与；固定 P1 三角形面采用节点均值精确积分。八顶点立方体的相交分量约束覆盖稳态/独立 ramp、未选分量扰动及真实不相容通量，1/2 rank 验证一致。

多域且有多个启动时间时，各进程先按实际的（域，启动时间）组合累计贡献。封闭域的组合经跨进程排序去重后按统一顺序规约。单域或单一启动时间沿用直接编号。可选 `-fluid_domain_report` 以同样方法为（域，标签）组合建索引，跨接受步复用。全局标签压力由各域压力积分之和除以总面积，各域散度 L2 范数由本域单元的散度平方积分规约后开方。

固体标签摘要使用参考面积平均位移/速度，P1 面积分为 `area/3 * sum(nodal_value)`，与节点算术平均区分。支座反力为边界替换前的离散残量，正号表示支座对固体的力；只在 owned 节点的实际约束分量求和，不乘面积。每标签只统计该标签位移条件指定的分量，自然载荷标签不输出反力；共享同一受约束 DoF 的标签反力有重叠，独立输出的总支座反力使用合并约束去重。面由相邻单元 owner 唯一积分，节点归属使用完整 `node_boundary_tags`，全部摘要仅规约小数组。未配置标签时保留单位块基准摘要。

`fluid.pressure_normalization: mean` 在每个封闭域以最小原始节点 ID 临时定标，接受步减去各域的体积平均压力，同时按时间积分阶段权重修正动量反力。开放域不平移。单个 `pressure_gauge` 仅适用于恰好一个封闭域，且规范点必须在该域。区域、分量和压力策略均加入重启签名，多域另加策略标记及域数，单域签名保持不变。

连通域编号在准备阶段计算。各进程先合并单元节点，再通过 PETSc SF 在共享节点上传递 64 位最小原始 ID，只汇集每域的代表 ID。各进程保留本地及 ghost 节点到域序号的映射。单元类型、材料标签与分区边界均不截断同一节点场。使用通用三维网格时，面不连通的域必须有独立节点，分区用 `disjoint_volumes` 标志阻止其他模型复用。纯 Tet4 独立流体要求内面两侧的诱导方向相反，且每个顶点关联的单元可经包含该顶点的共享面互达。该检查能排除仅共点、仅共边以及正定向相邻四面体的同侧重叠。它不检测任意非相邻单元相交。通过检查的分区保存 `verified_tet4_faces`。旧分区缺少标志时，将跨分区单元的节点编号发给相关节点的 owner，补齐各自的局部邻接后检查。

稳态标签流体另按域检查约束分量对三个平移与三个转动的秩。转动以域包围盒最小角为原点、最长边归一化。各进程只扫描自有行，通过 `MPI_MAXLOC` 选取剩余范数最大的行并重正交化。秩小于六时，求解与预检都拒绝。该检查不用于带质量项的瞬态。

仿射速度按坐标差、乘积和累加的低位补偿求值。交线和分域通量判据中的舍入余量受该域内速度变化尺度限制。仿射牵引先在顶点求值，再插值到面求积点。二维 Stokes 按 P2 物理边迹用 Simpson 规则计算净通量，并在去除压力零空间前与连续性右端对照。

Prism6 流体体积分使用正权八阶对称三角形 16 点与轴向四点 Gauss 的乘积，保持每单元 64 点。对称性保证三角形重编号下的积分一致性。映射的有理被积项仍有截断误差。

`regions_verification` 使用两区域 E=100/200、nu=0 的分段精确杆，以及黏度 1/2、法向分量约束和零均压的均匀流，检查 1/2 rank 解及区域配置缺失；固体还包含平移双材料杆的面积平均与反力、旋转非单位几何和相交标签重复约束的总反力检查。


### Schur/GAMG 与一致 ALE 导数（B5）

`-schur_pc` 使用 FGMRES；独立流体分速度/压力，FSI 使用外层乘法 flow/mesh/structure（或 rigid）分裂，flow 内嵌速度/压力 Schur。全局 operator 始终为完整 Jacobian。PETSc FULL Schur 分解配 SELFP 近似 `D−C diag(A)⁻¹B`，不形成 A 的显式逆；速度/压力与网格/弹性块采用 GAMG，刚体块 Jacobi。GAMG 粗层默认 GMRES/Jacobi 并显式启用残差范数；主物理容差未改变。

`fsi_element_tangent` 用解析 `dV/dx`、`d grad(N)/dx` 初始化固定宽度 Dual，前向传播同一个 SUPG/PSPG 残量与网格速度；当前压力面积项用一致解析导数加入。参考 Laplace 块缓存并直接填写，接口链式系数由所选时间格式提供，默认 BE。局部状态大小由 Tet4Ale 模板推导，积分规则不包含运行时维护的数据。旧中心差分函数保留用于独立 Jv/轨迹/性能对照。

GAMG 当前只有低 Re 小算例运行证据，不宣称针对高 Re、近不可压结构或网格无关迭代调优完成。实际误差、迭代及 RSS 见 [B5 记录](../development/B5_ACCURACY_AND_PERFORMANCE.md)。

### G0B：语义分组接入

`AlgebraLayout::owned_semantics` 为 owned 存储行提供布局内的实体/域/量身份，`fields` 仍唯一负责物理验收。
`pc_recipe` 的三种树使用独立 `PcBlock`，递归保存根provenance与直接父算子全局编号；不改变root存储、图、残量或停止条件。
索引计划在solve准备阶段生成，Newton内仅更新数值。默认旧PC路径保持不变；配置与证据、空块/选项边界见 [实施记录](../development/FEM_INTEGRATION_VALIDATION.md)。

## G1二维标量依赖子集

MeshImportData先表达来源ID、拓扑、实体及physical groups，再适配到有所有权的MeshPartition。
二维P1/Q1共边节点空间使用独立语义space=2，单元核按实际类型评价映射，Quad4不拆分。
标量Dirichlet/Neumann/Robin及纯Neumann零空间仅服务该模型；不因此宣称完整G2已完成。
分区连接偏移、混合VTU/PVTU/PVD属于当前闭环必需的G4子集。
数学、边界符号、积分及运行时支持范围统一维护于[SCALAR_2D](../development/SCALAR_2D.md)。


### FEM-G2A：直边三角形 P2 字段

P2 几何继续使用 Tri3，ScalarP2Space 独立持有顶点/边中点的 cell-to-DoF、owned/ghost 和完整远程行邻接。DofEntity::edge 追加在现有枚举之后；space=3 区分 P2 与 P1/Q1 的 space=2。离线边 ID 按规范原始端点对排序，与代数行编号分离，不把坐标相同当作实体相同。

预处理写出可选 P2 HDF5 组，单个 rank 在求解中只读取本地文件；既有几何分区格式不承载新增场节点。支持范围和命令以 SCALAR_2D 文档为准；该切片不构成完整 G2。


### 可选的聚合粗空间和自适应数值预条件更新（HPC-05）

`-pc_plan_velocity_solver aggregate` 在约束消元后的联合速度图中构造 rank-local 连接聚合，
以 `-pc_plan_velocity_aggregate_nodes`（默认 16）限制每聚合节点数。按域/空间保留平移常数，
`rigid` 选项为结构补充参考旋转；在聚合局部做两遍正交化并剔除退化模态。第一层使用完整
`P^T A P`，粗层再用 GAMG；不强行赋予缩减 scalar AIJ 三分量块大小。默认 recipe 不变，
该构造的网格扩展表现由实际算例判定。

默认每个成功 Jacobian 仍更新数值 PC。显式 `-nonlinear_adaptive_pc true` 仅用于合资格
默认 Newton/FGMRES、当前精确 Jacobian、未设置手动 lag/reuse/EW 的会话。每次仍重新
组装 J；只允许数值 PC 和其 USER Schur 近似滞后。每行 diagonal/absolute-row-sum 变化均以
该行新旧绝对行和的最大值归一化，避免很小的压力对角项独占变化尺度；这是一种采样指标，
不是完整矩阵差范数。该变化、
最大复用次数、上次 KSP 迭代增长、拒绝试探或时间系数 context 变化触发重建。
默认最大复用 4 次、相对变化门槛 .1、迭代增长系数 1.5；各项可显式配置并报告原因及监测成本。
未提供物理 context 时不跨 solve 复用；配置/options/约束或失败仍销毁整个会话。
一次确由复用 PC 引起的 KSP 迭代耗尽可在同一已接受 Newton 状态强制重建后重试一次，
不重试回调、NaN、breakdown 或 PC 错误，不改变字段初始尺度、容差或时间历史。
重试只使用原求解尚未消耗的 Newton 迭代与 PETSc 计数的函数评价预算；以实际 SNES
设置为准，保留命令行覆盖和无限函数评价设置。重试退出后恢复原始上限，成功保留的
会话不会将减少后的预算带入下一时间步。显式初始/重试起点及最终物理验收组装不属于 SNES 函数计数。

`-nonlinear_lu_reuse` 是显式的整体 LU 复用策略，使用已装配的当前 Jacobian、FGMRES 右预条件和真实残差检查。
每代数值分解默认允许再用 16 次。新鲜因子通常只需一次迭代，故首次复用校正完成后，
以其迭代数截到 [1, 4] 作为该代增长基准，包含首次复用在内的迭代数超过
`max(基准 + 2, 基准 × 增长系数)` 时下一次重建。沿用时间系数、矩阵漂移和失败恢复检查。
普通 `-nonlinear_adaptive_pc` 的上限与增长策略保持原值，PREONLY 直接解不使用过期数值因子。

### RCR 端口低秩响应（RCR-PC-01）

显式 `-pc_plan_rcr_ports true` 在现有语义recipe外包一层端口PCSHELL，按boundary-pressure
实体识别端口，bulk保留全部其他自由度。完整约束后Jacobian与验收字段不变；U和V必须
分别从真实矩阵提取，不能对移动出口或只替换约束行的矩阵强加V=-Uᵀ。

端口层缓存Y=HU及S=D-VY，应用z=H r_bulk、q=S⁻¹(r_port-Vz)、x_bulk=z-Yq。
H=A⁻¹时是原J的精确块逆；固定可逆线性H对应将A替换为H⁻¹的块逆。
含残量相关内层求解时为响应近似；外层要求FGMRES。
bulk必须以PREONLY执行一次现有语义PC；前缀按原根KSP前缀、rcr_bulk_、原子树前缀组合。
固定索引/图可跨数值刷新复用，bulk、U/V/D、响应和小矩阵必须同代刷新并整体发布；
失败generation不可应用，成功重建后才清除PC failure。缓存随已有PcSchurUpdates决策，
不因单次J数值状态变化擅自绕过自适应复用，也不进入物理checkpoint。
端口层每apply/每generation各一次合并投影归约，基础PC内部通信另计。
实际支持范围、基础GAMG/BoomerAMG配置和证据见[RCR预条件器](../development/RCR_PORT_PRECONDITIONER.md)。

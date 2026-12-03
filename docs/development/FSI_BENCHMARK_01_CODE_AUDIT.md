# FSI-BENCHMARK-01 · 源码兼容性审计

EONSim 基线 `22c7320`，svFSI Fortran 审计版本 `7bdb74c`。表中 PASS 针对明确列出的已有能力或本次局部证据。完整跨软件门槛见[验证记录](FSI_BENCHMARK_01_VALIDATION.md)。

| 功能 | svFSI pipe_3D | EONSim 对应路径 | 状态与必要改动 |
|---|---|---|---|
| 3D 流体 | Tet4 等阶速度/压强，ALE 对流与 VMS | `src/physics/fsi_element.cpp`、`include/eonsim/fluid_residual.hpp` 已实现 3D 等阶 Tet4、当前几何、SUPG/PSPG 和 grad-div | BLOCKED。需比较积分点 VMS 与当前 cellwise τ、亚尺度应力项、回流路径 |
| nHK 固体 | `struct` 参考构形，`GETPK2CC` 的等容项 | 基线 `src/physics/hyperelastic.cpp` 为对数体积型。新增 `fsi.material: nhk_m94` 进入 assembled `solid_element` | PASS。本地能量与一致切线检查 |
| M94 | `GETSVOLP` 用 κ(1−1/J) | 新增 κ(J−1−ln J) 并对一阶 Piola 应力求解析切线 | PASS。本地纯体积压缩和拉伸检查 |
| ALE 流体 | 在 X+dₘ 计算梯度，以 u−w 传输 | `src/physics/fsi_element.cpp`、`src/physics/fsi.cpp` 有当前构形残量及 ALE 导数 | PASS。离散 GCL 与完整连续性待算例验证 |
| 网格方程 | 在步首构形求位移增量的线弹性，`MESH.f:CONSTRUCT_MESH` | 默认固定参考构形的分量 Poisson。选择 `fsi.mesh_elasticity_poisson: 0.3` 使用官方步首几何、弹性和积分权重 | PASS。本地和 node01 Release 定向单元应力、能量及组装 Jv 通过 |
| FSI 界面 | 面投影后共享速度，自然平衡由两个域的残量共同形成 | `src/mesh/fsi_domains.cpp` 验证双域坐标、三角面和法向，`src/fem/reduced_layout.cpp` 消元速度和网格约束 | PASS。原始 VTU 抽样确认交线运动。两侧原式作用反作用待验证 |
| Generalized-alpha | FSI 共用一阶 αₘ，网格二阶 αₘ，首步执行 predictor/corrector | `include/eonsim/time_integration.hpp`、`src/physics/fsi.cpp` 分流体/固体权重，有 BE 冷启动与事件恢复 | BLOCKED。须明确固体映射和首步差异，对照独立时步收敛 |
| 边界条件 | Neumann 压力、z 向固体约束、ALE 端面固定节点与交线投影优先级 | `src/core/config.cpp` 读取 `pressure_tags` 与分量约束。新增显式交线优先级 | PASS。交线语义通过 1、2 rank Release 定向验证，原始同条件轨迹仍待核验 |
| VTU 网格 | 两个 VTU、七个 VTP，接口投影 | `src/mesh/fsi_domains.cpp` 读独立 Gmsh 网格，网格转换收据见数据目录 | PASS。仅针对原件和已检查的转换路径 |
| 多物理场输出 | endpoint `Yn/Dn` 的空间点场 | `src/physics/fsi.cpp` 的流/固 VTU 和时间序列，`src/io/vtu.cpp` 的 ID、owner 和场 | PASS。原生对接通过排序、MPI 复制和失败注入夹具。生产轨迹和双侧离散力重建待验收 |

## 流体与压力

两套 Tet4 速度和压力均为 P1。两者使用当前 ALE 坐标求梯度，以物理速度 u 和网格速度 w 的差作为对流速度，质量项对应 ρ，黏性应力为 μ(∇u+∇uᵀ)。界面速度和自然牵引决定流固耦合。固体单元的压力不作流体压力比较。

svFSI 在积分点从强动量残量构造细尺度速度 u′=−τM Rm。τM 使用 4(ctM/Δt)²、对流度量二次型及黏性度量二次型。细尺度速度还进入动量方程的附加应力和 τB 项。EONSim 的 `regular_tet` 版本在仿射单元上用基于四个形函数梯度的度量，并用单元平均相对二次速度计算 τ，残量含 SUPG、PSPG 和 grad-div。普通 `volume` 版本使用另一单元尺度。选择 `regular_tet` 可减少度量定义上的差异，剩余的积分点 VMS 差异必须进入空间误差分析。 [svFSI 体方程](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/FLUID.f#L370)

Neumann 入口在官方 `BFLUID` 中还带回流应力 `ρβ min[(u−w)·n,0](u−w)`，β=0.2。EONSim 通过 `fsi.backflow_stabilization: 0.2` 在定压面装配这项。采用同种三点 Tri3 规则，经局部迎流/出流和含网格变量的切线测试。无压力 Dirichlet 节点，自然牵引条件给出物理压力基准。 [官方入口 Neumann 装配](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/EQASSEM.f#L90) · [官方回流项](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/FLUID.f#L1293)

## 网格方程

svFSI 在步首 X+dₘ,n 求物理梯度，取试探网格位移增量 dₘ,stage−dₘ,n。线弹性使用 E=1、ν=0.3、零惯性。网格方程把 Tet4 的四个参考积分权重 1/24 直接传入 `LELAS3D`，其离散权重合计为 1/6。结构单元线弹性使用的 Jac 因子出现在独立 `CONSTRUCT_LELAS`，网格方程此处省去 Jac，因此小网格单元相对更硬。EONSim 选项按步首几何缓存完整的三分量耦合刚度，并在拒步后重用相同已接受几何。AIJ、COO 和约化矩阵图都保留三个分量的交叉项。 [官方网格方程](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MESH.f#L89) · [参考积分权重](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/NN.f#L269)

## 固体本构

令 F=I+∇ₓd，J=det F，I₁=F:F，G=F⁻ᵀ，μ=E/[2(1+ν)]，κ=E/[3(1−2ν)]。无纤维和主动应力时，固定官方源码支持以下能量和应力，其中 a=μJ⁻²ᐟ³，c=κ(J−1)−aI₁/3。

    W = μ/2 (J^(-2/3) I₁ − 3) + κ (J − 1 − ln J)
    P = a F + c G
    S = F⁻¹ P
    σ = P Fᵀ / J
    ∂P_iJ/∂F_kL = a δ_ik δ_JL − (2a/3)(F_iJ G_kL + G_iJ F_kL)
                  + (κJ + 2aI₁/9) G_iJ G_kL − c G_iL G_kJ

svFSI 把二阶 Piola 应力及材料切线送入 `STRUCT3D`。EONSim 以 P 直接装配参考构形虚功。Tet4 中 F 为常量，单元切线包含位移对求解速度的时间链系数和一致质量矩阵。J≤0 进入拒步路径。新增模型显式选用 assembled；旧 `linear` / `neo_hookean` 的 checkpoint 材料编号仍为 0 / 1。位移、速度、应力与能量都从同一试探状态计算。 [官方材料模型](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MATMODELS.f#L136) · [M94](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MATMODELS.f#L539)

近单位变形时，直接求 P 会相减两个量级约为 μ 的项，同时 J−1 会消减单位项。`ad02a92` 从单元的 H=∇d 直接计算 J−1，使用恒等式 J−1=tr H+二阶主子式和+det H。等容应力改写为 aF⁻ᵀ dev(H+Hᵀ+HᵀH)，能量余项在 J→1 时用消去低阶项的等价表达计算。本地优化编译通过 ±1e−18 单轴应变、有限变形 Jv 和能量导数测试。候选输入与接受门槛保持原值，重新执行结果见[验证记录](FSI_BENCHMARK_01_VALIDATION.md)。

## 时间层和耦合

两套代码均以 α 表示新时刻权重，αf=1/(1+ρ∞)，γ=1/2+αm−αf，位移映射的 β=(1+αm−αf)²/4。ρ∞=0.5 时，αf=2/3。

| 子块 | svFSI αm / γ / β | EONSim 进入二阶阶段后的 αm / γ / β |
|---|---|---|
| 流体 FSI | 5/6 · 2/3 · 49/144 | 5/6 · 2/3 · 速度一阶映射不使用 β |
| 固体 FSI | 5/6 · 2/3 · 49/144 | 1 · 5/6 · 4/9 |
| 网格 | 1 · 5/6 · 4/9 | 1 · 5/6 · 4/9 |

一阶速度积分的惯性映射用 αfγΔt/αm，二阶位移对于阶段速度的链系数为 βΔt/γ。svFSI 每步交替使用 FSI 和 mesh 块做校正，原始块迭代和停止逻辑见 `MAIN.f`。EONSim 求同一组残量内的主 Newton 修正。静态源码检查无法给出该非线性耦合问题的有效耗散或稳定裕度，需从一致初始状态比较首步、相位和衰减，逐次减半时间步至可确认的收敛区间。[时间参数](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/INITIALIZE.f#L75) · [时间循环](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MAIN.f#L109)

共享 αf 要求两套权重采用同一 ρ∞。此时二阶 αm 与一阶 αm 相差 (1−ρ∞)/[2(1+ρ∞)]。ρ∞=0.5 时差为 1/6，单独调 ρ∞ 无法同时匹配两个权重。

用无阻尼线性弹性模态 d″+ω²d=0 隔离时间离散效应。令 z=ωΔt，状态为 (d,b,c)=(d,Δt v,Δt²a)，从阶段平衡和位移重建得到

    c_new = −[z²(d + αf b) + (1−αm + αf z²(1/2−β)) c] / (αm + αf β z²)
    d_new = d + b + (1/2−β)c + β c_new
    b_new = b + (1−γ)c + γ c_new

令 δ=αm−αf。z→∞ 时，一个放大因子为 −(1−αf)/αf，其余一对为 −(1−δ)/(1+δ)。代入官方 `struct` 在 FSI 中的系数得到高频谱半径 5/7，EONSim 二阶权重得到 1/2。用 NumPy 对上述三阶放大矩阵求特征值，z=1、10 时官方模态的谱半径约为 0.99644、0.81306，EONSim 约为 0.98931、0.68253。该计算检查孤立线性固体模态的耗散，耦合管道的误差仍须由实际时间步收敛定量。

## 边界与输出

官方入口法向指向 −z，压缩牵引 `−p n` 指向 +z。管壁端面约束结构 z 位移。svFSI 的 FSI corrector 随后把结构加速度、速度及位移写入界面共享节点的网格变量。作业 772 第 1、40、80 步独立抽样确认每端 64 个交线节点的网格位移等于结构位移，每端其余 349 个网格节点位移为零。第 80 步入口交线最大横向位移 0.0274557。EONSim 可用 `fsi.domains.mesh_interface_overrides_constraints: true` 在已投影节点使网格位移随结构变化。流体约束冲突检测仍生效。流体出口使用自然牵引条件。比较前按原生牵引规则核实压力基准。 [官方输入](https://github.com/SimVascular/svFSI-Tests/blob/c38514ff7d7128583ec530971080dd0fac8026bf/07-fsi/ale/03-pipe_3D/svFSI.inp) · [边界装配](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/SETBC.f#L251) · [corrector 覆盖](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/PIC.f#L217) · [逐样本原件复核](../research/data/fsi-benchmark-01/baseline-772-fields.json)

| 观测 | svFSI 节点场 | EONSim 节点场 | 比较空间与约定 |
|---|---|---|---|
| 流速 | 流体域 `Velocity` | 流体 `velocity` | 全局 xyz 物质速度，终点，原始速度量纲 |
| 压力 | 流体域 `Pressure` | 流体 `pressure` | 同一自然牵引基准和终点，正压力为压缩，原始压力单位 |
| 结构速度 | 壁域 `Velocity` | 固体 `velocity` | 全局 xyz 物质速度，终点 |
| 结构位移 | 壁域 `FS_Displacement` | 固体 `displacement` | 相对官方参考坐标 X 的全局 xyz，原始长度单位 |
| ALE 位移 | 流体域 `Displacement` | 流体 `mesh_displacement` | 相对 X，同一终点，同一流体分区，原始长度单位 |
| 界面运动 | 上述结构/网格与速度的界面迹 | 对应场的界面迹 | 独立检查两侧；端面交线单列 |
| 界面作用力 | 由原始场及离散残量重建 | 由原始场及离散残量重建 | 比较同一参考/当前构形及同侧法向；另检验作用反作用 |

svFSI 的 VTU 按 mesh 拼接。作业 772 的三个原始样本坐标和点序与输入逐个对应，Tet4 输出行经 MPI 重排后仍与原始分域拓扑完全一致。归一化用坐标、`Mesh_ID` 和单元连接独立注册。EONSim 的 VTU 坐标随解移动，定位使用参考网格、单元及 joined ID 映射，并收集 owner 数据。共形界面作用力从双域残量或同面双侧应力重建。[官方 VTU 写出](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/VTKXML.f#L484)

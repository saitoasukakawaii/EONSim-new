# 官方 ALE pipe_3D 首步运动学

在原始算例的零初值和 ρ∞ = 0.5 下，svFSI 壁位移满足 **d₁ = (49/96) h v₁**。EONSim 作业 796 的默认冷启动满足 **d₁ = h v₁**。两边的 v₁ 均是壁材料在第一步接受端点的速度。以下系数来自源码中的时间积分参数。作业 772 与 796 提供了待解释的历史观测。[既有证据](FSI_BENCHMARK_01_VALIDATION.md)

## 源码归因

参考源码为 svFSI `7bdb74c`，原始输入为 svFSI-Tests `c38514f`。输入在同一 FSI 方程下指定 fluid 与 **struct** 域，另设 mesh 方程。步长 h 为 10⁻⁴，入口阶跃牵引为 5×10⁴，壁端面约束轴向位移。冷启动初始化 Ao、Yo、Do 为零，原始输入未给定初速度、初始位移或非零加速度。由零历史开始校正，预测零加速度不代表第一步接受的加速度为零。[管道输入](https://github.com/SimVascular/svFSI-Tests/blob/c38514ff7d7128583ec530971080dd0fac8026bf/07-fsi/ale/03-pipe_3D/svFSI.inp#L5) · [初值](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/INITIALIZE.f#L419)

用 α 表示**新时刻权重**。两类方程均取 αf = 1/(1+ρ∞)，γ = 1/2+αm−αf，β = (1+αm−αf)²/4。svFSI 在初始化每个方程时先设 αm = (3−ρ∞)/(2(1+ρ∞))。phys_FSI 保留这个值，包括 struct 域；phys_mesh 改取 αm = (2−ρ∞)/(1+ρ∞)。[INITIALIZE.f 75–139](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/INITIALIZE.f#L75)

| 方程/节点 | αm | αf | γ | β | β/γ |
|---|---:|---:|---:|---:|---:|
| svFSI FSI 动量及壁位移 | 5/6 | 2/3 | 2/3 | 49/144 | 49/96 |
| svFSI 流体内部网格 | 1 | 2/3 | 5/6 | 4/9 | 8/15 |
| EONSim 默认首步 BE，所有活动分量 | — | 1 | — | — | 位移增量系数为 1 |
| EONSim 默认次步壁与网格 | 1 | 2/3 | 5/6 | 4/9 | 8/15 |

**svFSI 的预测与校正。** 设已接受的端点为 (dₙ,vₙ,aₙ)。PICP 取 v* = vₙ，a* = (γ−1)aₙ/γ。在本例 struct 分支，化简后 d* = dₙ+h vₙ+h²(1/2−β/γ)aₙ。壁与内部 ALE 节点分别使用上表对应参数。每次 PICC 以求得的校正 R 更新 a ← a−R，v ← v−γhR，d ← d−βh²R。PICI 插值 aₘ=(1−αm)aₙ+αm aₙ₊₁、v_f=(1−αf)vₙ+αf vₙ₊₁ 和 d_f=(1−αf)dₙ+αf dₙ₊₁。流体与结构在这些阶段量上装配。网格弹性在步首构形 X+dₙ 上用 d_f−dₙ 装配。[预测与阶段](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/PIC.f#L80) · [校正](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/PIC.f#L178) · [流体几何](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/FSI.f#L94) · [网格增量](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MESH.f#L83)

消去 R 得到端点递推

    vₙ₊₁ = vₙ + h[(1−γ)aₙ + γaₙ₊₁]
    dₙ₊₁ = dₙ + h vₙ + h²[(1/2−β)aₙ + βaₙ₊₁]

在第一步，v₁=γh a₁，d₁=βh²a₁，故 c=β/γ。第二步取 q=β/γ，用本步实际步长 h 得到

    a₂ = (v₂−v₁)/(γh) − (1−γ)a₁/γ
    d₂ = d₁ + h[(1−q)v₁ + qv₂] + h²(1/2−q)a₁

这两个等式说明次步所需的历史量包括 **a₁**。仅按 c 对首帧位移做比例变换，无法预测次帧的速度和位移。svFSI 在 FSI 校正后把结构节点的端点加速度、速度及位移同时复制到网格分量，界面因此继承壁的端点关系；流体内部网格保留自己的 q。步末 Ao、Yo、Do 接收 An、Yn、Dn。[界面复制](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/PIC.f#L217) · [接受端点](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MAIN.f#L275)

**输出时间层。** svFSI 向 WRITEVTUS 传 An、Yn、Dn；Velocity 写 Yn 的 FSI 速度分量，FS_Displacement 写 FSI 的 Dn，Displacement 写 mesh 的 Dn。位移除以网格缩放系数，本例使用默认值 1。EONSim 在状态提交后，snapshot 从 physical 提取固体速度、从 solid_d 提取固体位移。两套适配器均按相应域取接受端点。svFSI 输入没有请求独立输出网格速度，EONSim 的 mesh_velocity 则来自端点网格运动学映射。[VTU 调用](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/MAIN.f#L261) · [VTU 数据](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/VTKXML.f#L538) · [网格缩放](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSI/READMSH.f#L111) · [EONSim 源码](../../src/physics/fsi.cpp)（926c8ba，第 814–834、1768–1804 行） · [svFSI 适配](../research/data/fsi-benchmark-01/audit_svfsi_fields.py)（第 219–231 行） · [EONSim 适配](../research/data/fsi-benchmark-01/adapt_eonsim_fields.py)（第 31 行）

## EONSim 候选源码 926c8ba

配置保留原有 `time.scheme: generalized_alpha` 与 `time.rho_infinity: 0.5`，在现有 `fsi` 节点内加一行 `svfsi_time_integration: true`。仅接受弹性 FSI 与 generalized-alpha 组合。当此选项缺省时，首步在 t₁ 解 BE，速度与位移初始历史为零，a₁ = v₁/h，d₁ = h v₁；次步用默认壁/网格的二阶 αm 与第一步接受的 a₁。候选从第一步在 tₙ+αf h 解 FSI 阶段方程，并在后续 alpha 步持续使用参考壁参数。官方 YAML 没有显式 events。若配置 time_control.events，接受命中事件的端点后清除 alpha_ready，紧接的一步采用 BE，随后重新进入 alpha；在事件端点存盘也会保存这个恢复标志。候选有独立的 checkpoint 签名，重启读回 alpha_ready 与各场历史。[配置](../../src/core/config.cpp)（第 528–532 行） · [驱动](../../src/physics/fsi.cpp)（第 450、676–690、706、805–811、1010–1024、1771–1794 行）

EONSim 的 Newton 初值取已接受的 reduced 向量。独立标量包括阶段壁速度、流体速度、压力与自由网格位移；界面网格位移从阶段壁速度展开。令 q=β/γ，则阶段壁速度 v_f 已知时

    aₘ = (v_f−v_ref)/τ,     τ = αf γh/αm
    v_ref = vₙ + αf h(1−γ/αm)aₙ
    d_f = d_ref + qh v_f
    d_ref = dₙ + h(αf−q)vₙ + αf h²(1/2−q)aₙ
    vₙ₊₁ = vₙ + (v_f−vₙ)/αf
    dₙ₊₁ = dₙ + (d_f−dₙ)/αf

因此 Newton 校正 δv_f 对应 δaₘ = δv_f/τ 与 δd_f = qh δv_f，端点校正再除相应阶段权重。自由网格节点以 δd_f 为未知量，通过 δw_f=δd_f/(qh) 恢复速度。横跨界面的四面体逐节点选择 q，流体相对速度、回流项、组装导数、缓存 Jv 和压力输运辅助算子使用同一分母。界面端点网格速度直接由共享速度自由度重建，以避免小步长下两次位移相减。[阶段映射](../../include/eonsim/time_integration.hpp)（第 57–100 行） · [驱动](../../src/physics/fsi.cpp)（第 1036–1062、1091–1100、1152、1567、1612–1632 行） · [流体单元](../../src/physics/fsi_element.cpp)（第 125–142、399–415、515–523 行） · [压力输运](../../src/physics/fsi_pressure_operators.cpp)（第 118、167 行）

## 定向验证

| 层次 | 检查对象 | 判据 |
|---|---|---|
| 单自由度 | `time_integration` 的 prescribed-acceleration 测试 | ρ∞ 取 0、0.5、1，先后给定不同加速度和步长，对照 Newmark 端点与插值惯性。ρ∞=0.5 时另检首步有理数 49/96 |
| 单元导数 | `fsi_element_jacobian` | 在节点时间系数不同的 Tet4 上，缓存批量方向导数与完整组装切线乘积一致 |
| 双域集成 | `fsi_svfsi_time_integration` | 默认和候选分别推进两步。检查所有活动壁/网格节点的端点递推、共享界面的 d/v/a、阶段时间及端点几何。候选从首步 checkpoint 重启，复核壁、网格和流体速度、压力、算法加速度 |

同一集成脚本另设非线性拒步回归。在小双域使用 neo_hookean、压力 20 和名义 h=0.04，限制 Newton 为两次迭代。测试要求在 t=0 出现可恢复拒步并接受较小的首步，保存 checkpoint，再重启到第二个接受端点。从日志读取两个实际接受 h，从相同零初值按该步长表重放。逐节点比较两条轨迹的流体速度、压力、流体算法加速度以及壁和网格的位移、速度、加速度。此拒步测试的负载与迭代预算用于检查回滚。官方短窗使用 796 的物理参数和容差。

```sh
cmake --build build-release --target eonsim verify_time_integration verify_fsi_element
ctest --test-dir build-release --output-on-failure -R '^(time_integration|fsi_element_jacobian|fsi_svfsi_time_integration)$'
```

## 官方短窗的验收范围

以 796 的直接解、同一网格与分区、步长、边界、容差和逐步输出重放，候选加上述配置并使用 `-stop_after 8`。单自由度和集成测试检验映射自洽；跨软件六场的差值还取决于实际求得的 vₙ₊₁、压力及空间离散。按相同物理时刻从原始场复算各场绝对 RMS 与相对 L2；壁内部、界面及端面交线分别令 b=h v₁，报告 c=(d₁·b)/(b·b) 和 ‖d₁−cb‖₂/‖d₁‖₂。v 与 d 全为零的约束子集应标为无可识别系数。若壁系数吻合而压力或速度仍有显著差异，以固定空间离散做同终点步长加密，检查误差随 h 变化。实测判据、成绩与作业号由运行和独立核验收据给出。

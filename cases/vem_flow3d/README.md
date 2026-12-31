# 三维流体 VEM、Matrix-Free 与 NURBS 血管壁

`eonsim-vem-flow3d` 独立求解常密度、常黏度的不可压缩流动。网格由程序构造，下面十四个小算例无需外部数据。使用仓库的 Release 依赖环境，在仓库根目录运行

```sh
cmake --preset release -DBUILD_TESTING=ON
cmake --build --preset release --parallel 2 --target eonsim-vem-flow3d \
  verify_vem_flow3d_element verify_vem_flow3d_wall verify_vem_flow3d_mpi \
  verify_vem_flow3d_reconstruction verify_vem_flow3d_robust verify_vem_flow3d_rotation_ale \
  verify_vem_flow3d_matrix_free verify_vem_flow3d_quadratic verify_vem_flow3d_stokes2 \
  verify_vem_flow3d_transport2 verify_vem_flow3d_ns2 verify_vem_flow3d_vessel \
  verify_vem_flow3d_ale2 verify_vem_flow3d_transient2 verify_vem_flow3d_bdf2 verify_vem_flow3d_vessel2 \
  verify_vem_flow3d_vessel_fsi verify_vem_flow3d_coupled verify_vem_flow3d_petsc
ctest --test-dir build/release -R '^vem_flow3d_' --output-on-failure
mkdir -p results
mpiexec -n 1 ./build/release/eonsim-vem-flow3d shear results/shear
mpiexec -n 2 ./build/release/eonsim-vem-flow3d ale results/ale 3 2
mpiexec -n 4 ./build/release/eonsim-vem-flow3d membrane results/wall 3 2
mpiexec -n 2 ./build/release/eonsim-vem-flow3d centroid results/centroid
mpiexec -n 2 ./build/release/eonsim-vem-flow3d gradient results/gradient
mpiexec -n 2 ./build/release/eonsim-vem-flow3d vortex results/vortex 3 4
mpiexec -n 2 ./build/release/eonsim-vem-flow3d ale-rotation results/stretch 3 2
mpiexec -n 4 ./build/release/eonsim-vem-flow3d membrane-balanced results/balanced 3 2
mpiexec -n 2 ./build/release/eonsim-vem-flow3d quadratic results/p2 3 1
mpiexec -n 2 ./build/release/eonsim-vem-flow3d quadratic-ns results/ns2 3 1
mpiexec -n 4 ./build/release/eonsim-vem-flow3d vessel results/vessel 8 2 --matrix-free
mpiexec -n 2 ./build/release/eonsim-vem-flow3d quadratic-ale results/ale2 3 2
mpiexec -n 2 ./build/release/eonsim-vem-flow3d quadratic-vessel results/tube2 8 2
mpiexec -n 2 ./build/release/eonsim-vem-flow3d quadratic-vessel results/split2 8 2 --petsc-fieldsplit
mpiexec -n 2 ./build/release/eonsim-vem-flow3d quadratic-ale results/grid 3 4 --bdf2
mpiexec -n 2 ./build/release/eonsim-vem-flow3d quadratic-vessel results/bdf 8 3 --bdf2 --step-sizes=.04,.032,.048 --petsc-schur-gmres
```

输出前缀之后的两个整数为网格分辨率和步数。立方体默认每方向 3 个单元，直管默认周向 8 个扇区、轴向固定两层。稳态只做一步，瞬态默认两步。时间步长为 0.05，涡流为 0.025，直管为 0.04。每个进程把末步归属单元写入 `<prefix>.rank<rank>.csv`。跨分区比较按 `cell_id` 对齐。进程 0 报告每步真实非线性残量、单元散度的全域 L² 范数、最大相对扫掠体积误差、总体积、界面功率差和膜壁控制变量。若 Newton 迭代或几何检查失败，程序返回非零状态。

| 算例 | 驱动 | 检验内容 |
|---|---|---|
| shear | 单位立方体全边界给定水平速度 y | 仿射速度再现、零均值压力 |
| ale | 内点沿 x 正弦运动，外表面固定 | 匀速流保持，逐元体积与解析几何相符 |
| membrane | 顶面四个内部控制量受不同的广义力，其余壁面固定 | 流体反力、非零位移、闭腔体积、功率传递 |
| centroid | 非均匀网格，纯梯度体力，体心采样 | 复现虚假流速，作为对照 |
| gradient | 相同网格和体力，BDM1 检验函数重构 | 静止流体与正确的单元平均压力 |
| vortex | 固定域无滑移边界、零体力、初始涡 | 旋转形式对流零功与动能收支 |
| ale-rotation | 箱体高度 H=1+0.4t，给定速度 (y,0.3,0) 和体力 ∇(2xy+z³) | 拉伸时的静压、伯努利压力、非零动压边界功和网格功 |
| membrane-balanced | 与 membrane 同载荷，开启重构、旋转形式和能量修正 | 闭腔的流体、膜壁、外载和耗散收支 |
| quadratic | 二次速度、一次压力、常体力 | 二阶 Stokes 约化求解、恢复单元压力 |
| quadratic-ns | 同一解析场附加三次对流体力 | 二阶 Navier–Stokes 的 Newton 切线、非零对流功 |
| vessel | 两端给定不同流速，无外加壁力 | 低阶流体与实体壁双向耦合、三分量运动及界面传力 |
| quadratic-ale | 匀速流，内部顶点移动 | 二阶质量、扫掠通量、常值保持 |
| quadratic-vessel | 不等端面速度驱动实体壁 | 二阶瞬态 NS、ALE、压力恢复、界面功与 PETSc 对照 |
| quadratic-rcr | 脉动入口与三元 Windkessel 出口 | 有符号流量、绝对压力、储能、回流功和管壁反馈 |

## 脉动入口与 RCR 出口

`quadratic-rcr` 在三维实体直管上给定抛物线入口，中心速度为 $0.012(1-\cos(2\pi t/0.32))$。出口牵引由流量及下游状态确定。按开头步骤构建后，以下命令在每周期 8 步的时间网格上推进 10 周期，输出每周期的极值和相邻周期同相位最大绝对差。

```sh
mkdir -p results
mpiexec -n 2 ./build/release/eonsim-vem-flow3d quadratic-rcr results/pulse 8 80 --bdf2 > results/pulse.log
python3 cases/vem_flow3d/rcr_cycles.py results/pulse.log > results/cycles.csv
mpiexec -n 2 ./build/release/eonsim-vem-flow3d quadratic-rcr results/split 8 3 --bdf2 --step-sizes=.04,.032,.048 --rcr=.35,1.4,.2,0,0 --backflow=.5 --petsc-schur-gmres
```

- `--rcr=Rp,Rd,C` 可追加两个值 `,reference,initial`，依次为近端阻力、远端阻力（Pa·s/m³）、顺应性（m³/Pa）、恒定远端参考压力和相对参考值的初始电容压力（Pa）。算例默认取 0.35、1.4、0.2、0、0。前三项须为正。这些是验证参数。
- `--backflow` 是非负无量纲牵引系数，算例默认 0.5，设为 0 可关闭。局部反向速度影响牵引，仍以有符号净流量更新电容。两个额外选项仅用于 `quadratic-rcr`。C++ 直接设置 `p.outlet=RCR{.35,1.4,.2}`，`p.backflow` 默认 0。
- `outlet_flow` 以流出为正。压力输出包含出口总压力 `outlet_pressure` 和电容相对压力 `capacitor_pressure`。`outlet_residual` 是压力关系偏差的绝对值（Pa）。求解器的出口方程采用流量单位，阻抗较大时还须单独核查压力误差。
- `outlet_power` 为压力乘流量，`outlet_energy` 为储能。能量导数、阻性损失和有符号离散余项分别见 `outlet_energy_rate`、`outlet_loss`、`outlet_time_remainder`。三项加上参考压力乘流量可与出口功率核对。`energy_residual` 计入出口功率及额外的 `backflow_power`，`energy_rate` 仅含三维流体和管壁。
- 周期统计要求完整日志且每周期的时间网格重复。CSV 中 `delta_q`、`delta_p`、`delta_d` 分别比较出口流量、压力和全部管壁控制位移分量。首周期没有比较值。只检查末步或方程残量无法判断周期稳态。

仅支持最高 z 平面上单个连通的静止出口。固定网格可直接使用。管壁运动时出口环必须夹持，出口面随时间不动。其余端面和边缘保留速度约束。详见[离散推导、回流与验证](../../website/drafts/vem-flow3d-rcr.md)。

## 二阶瞬态 ALE 和血管壁

`quadratic-ale` 验证变形网格上的匀速流保持。初值已经满足残量时无需 Krylov 迭代。用 `quadratic-vessel` 验证实际流固分块求解。它与 `vessel` 共享几何、材料、端面速度函数和时间步长。低阶采用旋转形式，二阶采用直接投影对流和静压。两种离散的端面速度插值和流量不同，不能把它们的结果差直接当作离散误差。

包含 `eonsim/vem_flow3d_transient2.hpp` 并调用 `solve_quadratic_transient(comm,p)`。支持固定网格、给定 `motion` 或三维 `vessel` 驱动的网格。初始插值必须满足离散散度约束。仅在无管壁且无 RCR 的全速度边界下将压力体积均值归零。实体壁从静止启动，端面只在开口内部施加给定速度，两端边缘夹持，压力常数由耦合方程确定。管壁自由控制量和界面速度均由整体方程求解。该路径未支持低阶旋转形式、载荷重构和张力膜。

三个二阶瞬态算例默认用后向 Euler 和固定步长。指定 `--bdf2` 后首步仍用后向 Euler，从第二步起对流体速度、网格运动、结构速度和位移采用相同的变步长 BDF2。后向 Euler 在惯性项用旧质量，BDF2 使用当前质量和两段扫掠历史。轴向拉伸时网格输运单独处理一次和二次项的交叉作用，两种时间格式均采用这一修正。

- C++ 中可设 `p.bdf2=true`。给出正的 `p.dt` 或用 `p.step_sizes` 覆盖它。步长表长度须等于 `p.steps`。命令行 `--step-sizes` 可单独用于变步长后向 Euler，省略步数时从列表推断。
- 各进程须给出相同的步数、格式和步长，BDF2 相邻步长比不得超过 2。求解器拒绝无效输入，当前不做自动调步。两个时间选项仅供二阶瞬态使用。
- `bdf2` 记录本步是否实际使用双步公式。`step_size` 为当前步长。`energy_rate` 是流固总能量的离散时间导数。`fluid_time_remainder` 和 `wall_time_remainder` 为可正可负的时间离散功率余项。双步阶段的两个旧 BE 耗散字段置零。

两种求解方式都不组装完整 Jacobian。PETSc 方式在初始化后创建会话，在 `PetscFinalize` 之前销毁。链接 `EONSim::flow3d_petsc` 并额外包含 `eonsim/vem_flow3d_petsc.hpp`。

```cpp
using namespace eonsim::flow3d;
Problem p;
p.mesh = tube(8,2,1,3,true);
p.vessel = vessel(1,.15,3,1.1,2,4);
p.dt = .04;
p.steps = 2;
p.viscosity = .15;
p.boundary = [](Point x,double t) -> Point {
    return {0,0,(1-x[0]*x[0]-x[1]*x[1])*(x[2]==0?.3*t:.1*t)};
};
auto backend = make_petsc_fieldsplit_solver();
const auto result = solve_quadratic_transient(PETSC_COMM_WORLD,p,backend);
```

`--petsc-fieldsplit` 位于命令末尾，适用于三个二阶瞬态算例。FGMRES 通过 MatShell 计算方向导数。预条件矩阵保留质量、对称应变、结构切线与散度耦合。FieldSplit 的第一组为流体速度和管壁控制速度，使用 GAMG。第二组为单元压力均值，默认使用 SELFP 近似 Schur 补上的 Jacobi。用 `--petsc-schur-gmres` 替换 `--petsc-fieldsplit` 可对显式 SELFP 做左 Jacobi 预条件的 GMRES，内层相对容差 0.01，最多 12 次。每步的 `krylov` 和最终 `pressure_iterations` 分别统计外层和累计内层工作量。收敛以未缩放的完整方程残量为准。C++ 接口为 `make_petsc_fieldsplit_solver(PressurePC::gmres, stats)`，其中 `stats` 由 `std::make_shared<FieldSplitStats>()` 构造。参见[整体耦合](../../website/drafts/vem-flow3d-transient-schur.md)和[变步长推导与验证](../../website/drafts/vem-flow3d-bdf2.md)。

## 二阶固定域流动

包含 `eonsim/vem_flow3d_stokes2.hpp`，调用 `solve_quadratic_stokes(comm,p)` 或 `solve_quadratic_navier_stokes(comm,p)`。两者都使用 Matrix-Free 求解，要求全速度边界、`dt=0`、`steps=1`。Stokes 设置 `convection=false`，体力按单元体心采样。Navier–Stokes 设置 `convection=true`，对流和载荷使用二次 H¹ 投影，体力为至多三次多项式时积分精确。两者均未接入低阶重构、动网格、瞬态或结构。

算例的速度为 (x²,−2xy+z²,y²)，压力为 1.2(x−0.5)−0.7(y−0.5)+2.3(z−0.5)。速度空间包括顶点、面心和每条三角扇边中点的向量迹，另有三个内部散度矩。不可压缩约束使三个内部矩为零。全局只求常压力，随后用内部动量方程恢复另外三个压力系数。完整残量包括这些消元行。虚速度的散度与可视化投影的散度应分别理解。

`QuadraticResult::projections` 与 `local` 逐格对应，提供 `velocity_at`、`pressure_at` 与 `divergence_at`。CSV 中 X、Y、Z 是以体心为原点、按单元直径 `h` 缩放的坐标。压力为 `pressure + p_X*X + p_Y*Y + p_Z*Z`，每个速度分量有 10 个投影系数，后缀依次为 1、X、Y、Z、XX、XY、XZ、YY、YZ、ZZ。`mean_ux` 等列为单元平均值。这里的动能由投影场积分得到，黏性耗散采用全梯度形式。

## 分布式 Matrix-Free

低阶算例可在命令末尾增加 `--matrix-free`，或调用 `solve_matrix_free(comm,p)`。该选项使用原生 MPI 分布式 GMRES。每次算子作用按需求取共享自由度，按单元计算后将贡献加回方程所属进程。`actions` 还包括重启时的真实残量复核。求解不存储全局 Jacobian，低阶单元仍保留局部质量、刚度和可选的网格输运矩阵。低阶组装求解使用 `petsc_solve`，二阶瞬态可选上面的 FieldSplit 会话。

## 三维血管实体壁

`tube(8,2,1,3,true)` 构造 16 个三棱柱。结构采用 `vessel(1,.15,3,1.1,2,4)`，参数顺序为内半径、厚度、长度、参考密度、剪切模量和第一 Lamé 参数。该算例使用验证参数。两端夹持，周向 8 个、厚度方向 2 层控制点的轴向中间排可动，共 48 个标量自由度。控制量按内层再外层排列，每层从正 x 方向逆时针编号，点内顺序为 x、y、z。

在双端速度算例中，两端轴向速度分别取 0.3t(1−r²) 和 0.1t(1−r²)，入口流量较大，壁面可以扩张。该短时测试不含生理脉搏波和自然出口。内表面的 NURBS 位移插值到流体顶点，侧面中心取角点均值。网格位移沿半径线性延拓，运动学约束被消入整体 Newton 系统，反力用同一映射的转置传回结构。低阶使用 `solve` 或 `solve_matrix_free`。二阶使用 `solve_quadratic_transient`，三角片上的界面边中点随两端点作线性运动。

`wall_strain_energy` 为实体应变能，`wall_energy` 还含结构动能。对非线性材料，`wall_be_dissipation` 包含端点内力做功与应变能增量之差，符号依赖变形。计算总收支时保留两端约束反力功及相对动能通量。推导、验证结果和文献见[二阶虚元与实体壁](../../website/drafts/vem-flow3d-quadratic-vessel.md)。

## 怎样检验低阶压力鲁棒性

对照算例取势函数 φ=x³+2xy−z²，体力为其梯度，精确解为零速度和压力 φ−5/12。压力比较使用单元体积平均。每个坐标 s 按 s+c·s(1−s) 拉伸，三方向的 c 分别为 −0.52、0.32、−0.16。若直接使用均匀立方网格，体心采样的误差可能因对称性而抵消。用相同的进程数比较两次运行的 `kinetic_energy`，并按单元号对比 CSV 中的速度。

- `Problem::pressure_robust=true` 以保持法向迹和散度的分片线性场代替体力积分中的虚检验函数。固定网格缓存重构矩阵，ALE 或膜壁运动时按试算构形重建。积分规则对二次多项式体力与线性重构的乘积精确。更复杂的体力仍会有积分误差。默认为 false，沿用原有的体心采样。
- `Problem::rotational=true` 配合 `pressure_robust=true` 和 `convection=true` 启用旋转形式，适用于固定域、给定 ALE 和膜壁。CSV 的 `bernoulli_pressure` 近似 p+ρ|u|²/2，`static_pressure` 扣除用稳定化质量矩阵计算的单元平均动能密度。全速度边界下两列分别归零均值，闭腔膜壁保留由力平衡确定的压力常数。常规形式仍输出 `pressure`。
- 在固定网格无外力无滑移的涡流中，相邻步动能损失除以步长，应等于 `viscous_dissipation` 和 `be_dissipation` 之和，`convective_power` 应接近零。其他边界、体力或移动几何还需计入相应功率与质量矩阵变化。黏度和时间步长分别为 0.08 和 0.025。

更详细的构造与文献见[三维压力鲁棒重构](../../website/drafts/vem-flow3d-pressure-robust.md)。

## 怎样检验低阶 ALE 能量平衡

全离散修正需要正时间步、给定网格运动或膜壁，以及开启旋转形式。用以下设置复现 `membrane-balanced` 的输运方式。

```cpp
p.pressure_robust = true;
p.rotational = true;
p.energy_balanced_ale = true;
```

默认 ALE 使用新质量矩阵计算惯性和直接投影的网格输运。可选修正将旧质量矩阵与扫掠面通量配对。两者都输出以下量，功率单位为 W。

- `gcl` 检查单元体积变化与扫掠体积是否相符。`grid_power_defect` 等于 `mesh_power + mesh_boundary_power - mass_change_power`。开启修正后该差应接近舍入误差。
- `boundary_power` 是旋转形式的动压边界功。`mesh_boundary_power` 是按步内扫掠计算的网格通量功。顶面仅沿竖向运动的无滑移膜壁上，两者相消于总收支。在给定穿流的 `ale-rotation` 中应保留两者之差及速度约束反力做功。
- `energy_residual` 是计入网格项、压力功和外力功的代数功率残量。即使它很小，未修正的网格功率差仍可能非零。在 `membrane-balanced` 中可独立比较总能量变化率加黏性耗散、流体和膜壁的后向 Euler 耗散与 `wall_load_power`。

两种命令行膜壁算例的物理对流形式不同。只比较能量修正的影响时，运行 `verify_vem_flow3d_rotation_ale`，其中的两组膜壁都采用旋转形式。该测试还包含刚性平移剪切、三向膨胀匀速流、内部网格变形涡流和拉伸网格时间加密。见[算法、文献与判据](../../website/drafts/vem-flow3d-ale-energy.md)。

## 更换算例

在 [C++ 接口](../../include/eonsim/vem_flow3d.hpp) 中给出顶点和每个单元的面环。使用从零开始的全局顶点号，共享面的环序可整体逆转或循环平移。几何要求闭合、连通、相容，单元存在可分辨的星形核，每个面可由顶点均值向各边连成不重叠的扇形。翘曲面的几何由三角片定义。调用者仍需排除非邻接的自交和重叠。

```cpp
// Inside an MPI-initialized program linked against EONSim::flow3d.
using namespace eonsim::flow3d;
Problem p;
p.mesh = box(3, 3, 3);
p.viscosity = 0.1;
p.boundary = [](Point x, double) -> Point { return {x[1]*x[1], 0, 0}; };
const auto result = solve(MPI_COMM_WORLD, p);
```

该例精确压力为 0.2(x−0.5)，速度为 (y²,0,0)。`CellState::mean_velocity` 和 `velocity_slope` 给出以体心为原点的线性 L² 投影。其梯度与平均梯度是两种不同的量。报告的散度从单元闭合通量得到。将 `convection` 设为 false 可求 Stokes 流，动网格下保留网格输运项。给定 `motion` 时返回参考点在指定时刻的物理位置，速度边界仍需单独指定。体力默认按当前单元体心取值。

低阶默认线性求解采用分布式 CSR、双边缩放、重启 GMRES 和未缩放残量复核。还可链接 `EONSim::flow3d_petsc`，包含 `eonsim/vem_flow3d_petsc.hpp`，在 PETSc 初始化后调用 `solve(comm, p, petsc_solve)` 使用 COO、KSP 与按需散射。命令行默认使用原生 MPI，二阶瞬态可另选 PETSc FieldSplit。所有进程提供相同的输入拓扑和确定性回调，各自计算归属单元，按行分配方程，保留需要的解分量。网格输入与结构控制量仍在进程间复制。

## 耦合及范围

膜壁用单位方形上的二次有理张量积基函数表示横向位移，周边固支位移为零。示例采用每方向 4 个控制点、边界权重 1、内部权重 1.125、面密度 1、预张力 3。传递算子在流体顶点取值，面心取角点平均，竖向网格位移按参考高度线性延拓。膜壁方程使用流体约束反力的转置映射，压力常数随闭腔体积约束一同求解。每次 Newton 迭代均重建结构质量和刚度项，流体速度与压力用解析导数，结构方向对完整局部 ALE 残量取中心差分。

已支持小位移线性张力膜和直圆管可压缩 Neo-Hookean 实体壁。流体界面为分片平面，尚无任意 CAD 曲壁、自动重网格、大规模分区读入或临床工况验证。低阶 ALE 使用后向 Euler，二阶空间路径可选 BDF2。扫掠体积检查及步内体积极小值检查不能排除所有局部自交。高雷诺数稳定性与多节点扩展性还需独立评估。

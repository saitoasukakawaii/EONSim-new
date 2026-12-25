# 心脏瓣膜单体流固耦合示例

[源码 5335fb3](https://github.com/saitoasukakawaii/EONSim-new/tree/5335fb374d90cdae5385b5dfb407a1a231b9a04f/src/physics/valve) 提供独立的 `eonsim_valve` 入口，复用 EONSim 的 Tet4 流体、实体和 ALE 单元。该入口用于单进程研究与回归，采用三维理想化几何、后向 Euler 和稠密直接解。常规 `eonsim -case` 的配置及分布式求解路径保持原样。数据目录提供[弹性主动脉根部的两周期轨迹](../research/data/valve/root.125.csv)。

## 构建与运行

在已配置 EONSim 依赖的项目根目录运行，选择提供 LP64 `dgesv_` 的 BLAS/LAPACK。以下命令仅构建新目标及其依赖。

```sh
cmake -S . -B build/valve -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build/valve --parallel 4 --target eonsim_valve \
  verify_valve_shell verify_valve_contact verify_valve_dry \
  verify_valve_immersed verify_valve_seal verify_valve_coupled
ctest --test-dir build/valve -R '^verify_valve_' --output-on-failure

export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
output=$(mktemp -d)
for mode in single double triple elastic root
do
  build/valve/eonsim_valve "$mode" --steps 96 --closing-bias .05 \
    --check-jacobian --vtk "$output/$mode" --stride 4 > "$output/$mode.csv" || exit 1
done
echo "$output"
```

用 ParaView 分别打开 `root_volume_*.vtk` 和 `root_leaflets_*.vtk` 时间序列。体网格的 `domain` 为 1 或 2，分别表示流体和实体。只在流体域解读压力，外壁节点的零填充由 `pressure_valid` 标识。瓣叶按 `leaflet` 分组。坐标为变形后位置，无须再次叠加位移。写出时目标目录需存在，重名帧会被拒绝。

## 算例与边界条件

| 入口 | 模型 | 主要检查 |
|---|---|---|
| verify_valve_shell | StVK 平面应力膜与有符号二面角弯曲 | 150° 弯曲、刚体旋转、自由侧边悬臂板、全列差分 |
| verify_valve_contact / verify_valve_dry | 有厚度的离散接触和独立壳平衡 | 双叶和三叶压合、加载和卸载、接触切线 |
| verify_valve_immersed / verify_valve_seal | 固定网格浸入面，静压与给定运动 | 力和功率、宿主切换、滑移、漏流和流体动量 |
| single | 刚壁单叶 | 流致受迫振动 |
| double / triple | 刚壁双瓣或三瓣 | 压差换向、接触和释放 |
| elastic | 弹性管内单叶 | 管壁、网格和瓣叶的共同运动 |
| root | 三窦形弹性根部和三片瓣叶 | 单体 ALE + IB + Contact，三对瓣叶接触、再分离 |

五个动态模型均从静止开始。入口位于负 z 端，压力牵引为
$P[\cos(2\theta)-\cos(\theta)-b(1-\cos(\theta))]$，其中 $\theta=2\pi t/T$。出口零压力牵引，两端使用回流稳定化，限制横向速度。管壁端环固定，瓣叶通过参考附着线插值随环运动，位于腔内的瓣叶自由度完全由方程求解。中面厚度用于质量、弯曲和接触，浸入面积分按零厚度中面计算。

除封板实验的 SI 数据，示例量均按半径 R、参考流速 U、流体密度无量纲化。时间尺度 R/U，压力尺度为流体密度乘 U²，流量尺度为 R²U。给定的载荷只是数值算例波形，不能按生理左室压力直接解释。

| 选项 | 默认值 | 含义 |
|---|---:|---|
| --sectors | 12 | 周向分区 6–36。双瓣需偶数，其余需 3 的倍数 |
| --quadrature | 2 | 每个 Tri3 分成该值平方个子三角形，每片三点积分 |
| --dt / --steps / --period | 0.125 / 48 / 6 | 名义时间步、输出步数、载荷周期 |
| --pressure / --closing-bias | 0.12 / 0 | 压力系数 P 与合成波形偏置 b，本文两周期试验显式取 b=0.05 |
| --young / --wall-young | 110 / 700 | 壳和 Neo-Hookean 壁的模量 |
| --thickness / --viscosity | 0.04 / 0.002 | 壳厚和流体黏性系数 |
| --normal / --tangential | 30 / 1 | IB 速度罚系数 |
| --contact | 32 | 每个接触三角形对的罚刚度，网格改变后需重新评估 |

## 诊断与验收边界

- 每次 Newton 试算都重新定位浸入积分点并更新接触候选。壳、流体、实体、内部网格统一组装。非线性残量无穷范数低于 $10^{-9}$ 才接受，失败最多缩至名义步长的 1/128。只输出名义时刻，`newton` 累计各接受子步的校正次数，`retries` 记录该区间失败次数，`last_dt` 为最后一个接受子步的步长。
- `continuity_error` 是端口流量之差减当前网格速度的外法向积分。`imbalance` 改用末子步体积差商，包含几何时间截断误差。两者均无法单独说明瓣叶密封。应结合界面法向相对速度均方根 `slip_rms`、压力平台及独立封板结果。
- `ib_flux` 对运动中面相对法向速度 $(u-v)\cdot n$ 积分，法向按三角形顶点顺序确定。`ib_abs_flux` 先取绝对值再积分，以免正反穿流相互抵消。它们度量罚约束的穿流误差，均不含瓣叶之间的开放缝隙流量，也不等于端口反流量。参见[移动面导数](../research/data/valve/immersed.log)和[封板对照](../research/data/valve/seal.log)。
- `contact_pairs` 数接触三角形对，`leaflet_pairs` 数互不相同的接触瓣叶对。三对同时接触仍可能存在间隙。`tip_radius` 是各尖点到 z 轴的距离均值，不等于有效瓣口面积。`min_volume_ratio` 为流体各单元当前体积比与 1 的较小值。
- 对于 12 分区的 root，流体 540 个 Tet4，管壁 360 个 Tet4，瓣叶 36 个 Tri3。两周期、96 步下，三对瓣叶在第 12–30 步和第 69–78 步同时接触，之后分离。最大接触穿透量为 0.000647 R，约占厚度的 1.62%。载荷有两个周期，未证明运动已达到周期稳态。

### 自由侧边悬臂板

[弯曲对照](../research/data/valve/shell.log)采用长 1、宽 0.5 的平板，固定前两排节点，将夹持线置于两排的中线。各自由节点的横向位移独立。泊松比取零，弯曲刚度为 1，末端均布线载荷为 0.01，线性化的理论端挠度为 1/300。用逐排交替对角线剖分时，8×4、16×8、24×12 的最大端挠度相对误差依次为 0.981%、0.381%、0.202%。同向对角线对照由 21.25% 升至 25.51%。两种剖分均满足支承力和力矩平衡，但后者出现明显的人工扭转。回归检查交替网格的精度，并保留同向网格作为观察项。此问题限制了当前铰链模型在一般不规则网格上的应用。150° 大转动另以等距卷曲的离散能量验证。

### 时间步敏感性

固定终点 12 和偏置 0.05。将上面命令改为相应的 `--dt` 和 `--steps` 即可复算。三条轨迹的入口绝对峰值相近，瓣尖径向运动对时间步更敏感。

| 步长 | 总步数 | 入口流量绝对峰值 | 最大平均瓣尖半径 | 最大体积差商不平衡 | 中面绝对穿流峰值 |
|---:|---:|---:|---:|---:|---:|
| [0.25](../research/data/valve/root.25.csv) | 48 | 0.11437 | 0.05327 | 3.44e-6 | 0.00551 |
| [0.125](../research/data/valve/root.125.csv) | 96 | 0.11262 | 0.05903 | 1.92e-6 | 0.00718 |
| [0.0625](../research/data/valve/root.0625.csv) | 192 | 0.11009 | 0.06559 | 9.70e-7 | 0.00873 |

步长由 0.125 减半后最大平均瓣尖半径增加约 11.1%。以步长 0.125 为例，时刻 3.75 的三对瓣叶仍在接触，中面净穿流为 0.00167，绝对穿流为 0.00718。步长 0.0625 下同一时刻三对已分离，不能根据单帧认定接触持续时间。这组网格和步长只用于验证求解链。其他轨迹包括[刚壁单叶](../research/data/valve/single.csv)、[双瓣](../research/data/valve/double.csv)、[三瓣](../research/data/valve/triple.csv)和[弹性管单叶](../research/data/valve/elastic.csv)。

### 当前限制

壳弯曲用离散铰链，未实现通用高阶壳或纤维分布。接触按不同瓣叶之间的三角形距离计算，未处理同叶自接触、瓣叶撞壁、近接触液膜或密封重构。压力为连续 P1，体积 VMS 强残量不含奇异面力。静压封板采用单独的稳定化对照，参数没有直接移入动态模型。独立程序采用单进程稠密 LU，尚未接入生产分布式稀疏图、PETSc 瓣叶预条件、RCR、患者网格及重启。请勿用多进程同时写入同一前缀。

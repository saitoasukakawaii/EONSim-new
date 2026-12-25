# 三维瓣膜流固耦合

[源码 01c7f11](https://github.com/saitoasukakawaii/EONSim-new/tree/01c7f117743d4fb699b7ea9cc1f0998d16b80a1e/src/physics/valve) 在独立入口 `eonsim_valve` 中复用 EONSim 的 Tet4 流体、非线性实体、ALE、变步时间导数和 PETSc 分块求解器。默认用一个 Newton 系统同时求流体、管壁、网格、瓣叶和浸入牵引。常规 `eonsim -case` 解析及原有算例的默认值不变。

[回归日志](../research/data/valve/distributed/release.log) · [各工况汇总](../research/data/valve/distributed/summary.csv) · [四进程两周期轨迹](../research/data/valve/distributed/t96.csv) · [PETSc 分块树](../research/data/valve/distributed/schur.log)

## 复算

在仓库根目录配置锁定的 PETSc 3.23.7、MPI 和 LP64 BLAS/LAPACK。此处复算使用 Linux、GCC 14.2、C++17、CMake 3.31.10、Ninja、Open MPI 5.0.7、实双精度和 32 位 PetscInt，单机 Release。按本机安装目录设置 PETSc、METIS、HDF5 和 BLAS 搜索路径。

```sh
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
b=build/valve
cmake -S . -B "$b" -G Ninja -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
  -DEONSIM_VERIFY_LOCKED_RUNTIME=ON -DEONSIM_BLAS_LAPACK_PROVIDER=SYSTEM
cmake --build "$b" --parallel 4 --target eonsim_valve \
  verify_valve_shell verify_valve_contact verify_valve_dry verify_valve_immersed \
  verify_valve_seal verify_valve_coupled verify_valve_distributed
ctest --test-dir "$b" -j4 -R '^verify_valve_' --output-on-failure

v="$b/eonsim_valve"
out=$(mktemp -d)
echo "$out"
mpiexec -n 4 "$v" root --steps 96 --vtk "$out/t96" --stride 1 > "$out/t96.csv"
for r in 1 2
do
  mpiexec -n "$r" "$v" root --steps 96 --vtk "$out/p$r" --stride 24 > "$out/p$r.csv"
done
for mode in single double triple elastic
do
  mpiexec -n 2 "$v" "$mode" --steps 96 --check-jacobian > "$out/$mode.csv"
done
mpiexec -n 2 "$v" root --steps 48 --dt .25 > "$out/t48.csv"
mpiexec -n 4 "$v" root --steps 192 --dt .0625 > "$out/t192.csv"
mpiexec -n 4 "$v" root --steps 384 --dt .03125 > "$out/t384.csv"
```

VTK 对照另用 Python、NumPy 和 VTK 9.3.1。ParaView 中同时打开 `t96_volume_*.vtk` 和 `t96_leaflets_*.vtk`。点位已变形，勿重复叠加位移。`domain` 的 1、2 分别表示流体、实体。压力只在 `pressure_valid=1` 的流体节点有意义。目录须已存在，重名输出帧会被拒绝。仅 CSV 输出不汇集全场。并行模式由 0 号进程在 `--stride` 指定的帧和最后一帧写 VTK。

```sh
python3 tests/valve/compare_vtk.py "$out/p1" "$out/p2" "$out/t96" > "$out/vtk.csv"
mpiexec -n 2 "$v" root --steps 1 --petsc -valve_ksp_view -valve_ksp_rtol 1.e-10 > "$out/ksp.txt"
mpiexec -n 2 "$v" root --steps 96 --quadrature 2 --vtk "$out/fixed" > "$out/fixed.csv"
for n in 6 9 15 18
do
  mpiexec -n 2 "$v" root --steps 96 --sectors "$n" > "$out/sectors$n.csv"
done
for n in 96 192
do
  dt=$(awk -v n="$n" 'BEGIN {print 12/n}')
  mpiexec -n 1 "$v" root --steps "$n" --dt "$dt" --metric-dt 0 > "$out/metric$n.csv"
  mpiexec -n 1 "$v" root --steps "$n" --dt "$dt" --scheme be > "$out/be$n.csv"
done
mpiexec -n 1 "$v" root --steps 96 --normal 3000 > "$out/n3000.csv"
```

`--petsc` 放在应用参数最后，后面只接受 PETSc 参数。`-valve_ksp_view` 会向标准输出写求解器树，启用时不能直接按纯 CSV 解析。首个线性系统的实际输出见 [schur.log](../research/data/valve/distributed/schur.log)。`--check-jacobian` 在小模型上检查同一局部装配的串行方向导数，分布式归并另用逐节点解和界面重积分验证。

## 七个算例层次

| 阶段 | 入口 | 检查 |
|---|---|---|
| 1 | verify_valve_shell | 自由侧边悬臂板，150° 等距卷曲，刚体转动，能量梯度和切线 |
| 2 | verify_valve_contact、verify_valve_dry | 有厚度双瓣和三瓣压合、卸载、最近特征切线及防穿越 |
| 3 | verify_valve_immersed、verify_valve_seal | 静压封板、给定运动、斜切与共面、力和功 |
| 4 | [single](../research/data/valve/distributed/single.csv) | 刚性管内柔性单瓣受迫运动 |
| 5 | [double](../research/data/valve/distributed/double.csv)、[triple](../research/data/valve/distributed/triple.csv) | 刚性管内两瓣和三瓣启闭 |
| 6 | [elastic](../research/data/valve/distributed/elastic.csv) | 弹性管、网格和单瓣共同运动 |
| 7 | [root](../research/data/valve/distributed/t96.csv) | 理想化三窦弹性主动脉根部、三瓣接触与释放 |

五个动态模型从静止开始。入口位于负 z 端，压力牵引为 $P[\cos(2\theta)-\cos(\theta)-b(1-\cos(\theta))]$，其中 $\theta=2\pi t/T$。出口零压力牵引，两端使用回流稳定化并限制横向速度。管壁两端固定。瓣环位置与速度按物质附着线插值，虚功映射同时作用在行和列。中面厚度用于质量、弯曲和接触。浸入积分使用零厚度中面。

除封板实验用 SI 单位，长度、时间、压力、流量分别以 $R$、$R/U$、$\rho_f U^2$、$R^2U$ 为单位。给定的是合成压力波，不能直接解释成生理左室压力。

| 选项 | 当前默认 | 用法 |
|---|---:|---|
| --solver | petsc | dense 仅限单进程的小规模 LAPACK 参考解 |
| --sectors | 12 | 6–36，双瓣取偶数，其他取 3 的倍数。进程数不超过分区数 |
| --scheme / --metric-dt | bdf2 / 0.125 | BE 启动，变步 BDF2。be 取一阶。0 让 VMS 尺度随实际子步改变 |
| --dt / --steps / --period | 0.125 / 48 / 6 | 名义步长、输出步数、载荷周期。两周期需显式给 96 步 |
| --pressure / --closing-bias | 0.12 / 0.05 | 压力系数 P 与偏置 b |
| --young / --wall-young | 110 / 700 | 壳与 Neo-Hookean 管壁的模量 |
| --thickness / --viscosity | 0.04 / 0.002 | 壳厚和流体黏性系数 |
| --ib / --quadrature | multiplier / exact | 每片 Tri3 一个常法向乘子。penalty 仅用罚项。1–12 为固定细分积分对照 |
| --normal / --tangential | 300 / 1 | 法向增广与切向罚系数 |
| --contact | 32 | 每对接触三角形的罚刚度，改变表面分辨率后需重新评估 |

## PETSc 装配与预条件

- 体网格按周向切分，Tet4 各有唯一积分所有者。体节点与瓣环锚点按本地和幽灵节点存储。膜、边弯曲、弯曲交叉项、集中质量及接触三角形对分配给不同进程。接触对按较大面编号分配，最短安全步长取全局最小值，最大穿透取全局最大值，接触瓣叶对取并集。
- 完整的小型壳几何和连接表在各进程保留，初始化会临时构造完整体网格。每个进程只在本地四面体积分 IB，逐面覆盖率全局求和。由 `VecGhost` 反向累加残量，正向同步迭代增量。`MatSetValuesCOO` 装配 AIJ 矩阵，出现新耦合位置时才集体重建符号结构，失活项清零，矩阵数值和分解随 Newton 更新。
- [分布式入口](../../src/physics/valve/distributed.cpp) 通过 `EONSim::algebra` 复用 `AlgebraLayout` 和 [configure_schur_solver](../../src/algebra/schur_solver.cpp)。弹性模型外层按 flow、mesh、structure 乘法分裂。刚壁模型直接使用流体分裂。自由瓣叶速度归入 velocity，法向乘子归入 pressure，壁面共享速度归入 structure。流体块用 FULL Schur 和 SELFP，外层 FGMRES。默认单进程子块 LU，多进程子块 block Jacobi 与局部 LU。检查显式的 $b-Ax$，必要时在同一 KSP 内校正。
- 6 分区、458 自由度的 48 步根部逐节点对照覆盖速度、压力、位移、壳运动和诊断量。1、2、4 进程相对稠密解的最大 $|x-x_{ref}|/(1+|x_{ref}|)$ 分别为 5.07e-13、4.30e-13、1.17e-13。每个 MPI 测试另对 60 个分区配置核查所有权。
- 12 分区根部含 540 个流体 Tet4、360 个壁 Tet4、36 个瓣叶 Tri3，共 866 个未知量。96 步含 323 次 Newton 校正。1、2、4 进程累计 KSP 迭代分别为 8404、23427、26591，COO 分别建图 21、23、23 次。真线性相对残量峰值均小于 1e-9。[24 个 VTK 文件](../research/data/valve/distributed/vtk.csv) 的连接和标签一致，连续场最大绝对差 1.28e-12。迭代数随进程数增长，这些小算例不能证明并行加速或多节点可扩展性。

## 误差和复核

### 壳弯曲

固定长 1、宽 0.5 的薄板前两排，以两排中线为夹持线，保留自由侧边，泊松比为零，弯曲刚度为 1，末端均布线载荷为 0.01。线性化理论端挠度为 1/300。旧的逐边独立铰链在 24×12 同向网格的最大端挠度误差为 25.51%。现在以相邻面面积分配二面角变化，重建曲率张量并保留同面边之间的交叉项。同向、镜像和交替剖分在 8×4、16×8、24×12 下分别得到约 0.4444%、0.1041%、0.04527% 的最大相对误差。斜网格曲率能量误差在 8²、16²、32² 为 3.24%、1.48%、0.708%。检验范围限于这些网格。

### 时间离散

每个子步在两层已接受历史上计算试算值。失败时回滚、缩步，不向历史或输出提交试算值。速度、网格、壁和薄壳位置使用一致的实际变步导数。VMS 的 `metric_dt` 只控制稳定化，不能拿来推进物理时间。Newton 残量无穷范数小于 1e-9 才接受。`last_dt` 为末子步的步长，`newton` 统计各接受子步的校正次数，`retries` 记录该区间失败次数。平滑接触前的三档末端高度差比为 4.00854。另一个强载荷算例分别触发 1、8 次回滚，与相同已接受时间序列的对照在两个公共时刻逐节点一致。

固定终点 12、压力偏置 0.05、周向 12 分区。变化率以粗一级的峰值为分母。四档均经历两次接触和释放，全程无回退。

| 步长 | 步数 | 入口流量绝对峰值 | 最大平均瓣尖半径 | 与粗一级之差 | 三对接触时绝对穿流峰值 |
|---:|---:|---:|---:|---:|---:|
| 0.25 | [48](../research/data/valve/distributed/t48.csv) | 0.104683 | 0.0587122 | — | 0.0016430 |
| 0.125 | [96](../research/data/valve/distributed/t96.csv) | 0.110442 | 0.0607978 | 3.552% | 0.0017081 |
| 0.0625 | [192](../research/data/valve/distributed/t192.csv) | 0.112297 | 0.0612844 | 0.800% | 0.0017335 |
| 0.03125 | [384](../research/data/valve/distributed/t384.csv) | 0.112787 | 0.0614016 | 0.191% | 0.0017385 |

在新版壳和 IB 上只改一个选项，比较 0.125 和 0.0625。固定 VMS 尺度、使用 [BE](../research/data/valve/distributed/be192.csv) 时变化为 2.931%。保留 BDF2、[让尺度跟随子步](../research/data/valve/distributed/metric192.csv) 时变化为 12.288%。旧串行实现同组步长的 11.1% 包含壳和 IB 变化，不能全部归因于时间格式。固定 VMS 尺度用于比较同一空间稳定化下的时间误差，其他流速和网格仍需单独定标。

### 接触、漏流和质量平衡

1. **完整封板。** 20 mm 立方体、距底面 11 mm 的静止封板、120 mmHg 压差、无滑移侧壁。旧的局部稳定化加罚项给出端口流量约 0.05945 mL/s。只加整板乘子时板上净流近零，端口仍有 40.876 mL/s。对完整分隔面加入压力跳跃的正则梯度，同时修正动量和 PSPG 后，两端流量绝对值的较大者为 9.53e-10 mL/s，板上绝对穿流为 4.15e-10 mL/s。滑移壁加速封板末步端口流量从 237.18 改善至理论 240 mL/s。该压力修正仅用于可分隔整个计算域的测试。
2. **运动瓣叶。** 每片 Tri3 一个法向乘子，逐一与当前 Tet4 相交，检查每片覆盖面积相对误差小于 1e-9。连续分片线性速度在各交片上仿射，计算绝对值积分时处理过零线。[固定 12 点对照](../research/data/valve/distributed/fixed_audit.csv) 的求解器净穿流峰值只有 2.47e-11，独立重积分得到 1.32e-4。[相交积分的 96 帧复核](../research/data/valve/distributed/audit.csv) 中，净值和绝对值与独立 long double 重积分的最大差分别为 5.42e-18、5.01e-15。回归还对 6 分区的每个 MPI 接受帧用 [独立裁剪实现](../../tests/valve/flux_audit.hpp) 检查逐面约束。
3. **量的含义。** `ib_flux` 是按面定向的相对法向速度积分。逐点取绝对值再积分得到 `ib_abs_flux`，用来发现正反穿流抵消。`slip_rms` 是法向滑移均方根。三者不包含瓣叶间隙中的真实过流。`continuity_error` 使用端口流量差减网格速度外法向积分，`imbalance` 使用末子步体积时间差分，含几何截断误差。它们都不能证明闭合密封。
4. **两周期根部。** 96 步四进程算例中，第 11–26 和 65–75 步三对瓣叶同时接触，随后释放。最大穿透 0.00014595 R，占厚度的 0.365%，最小流体体积比 0.997787。净穿流绝对峰值为 4.21e-11，绝对穿流峰值为 0.0023923。只看三对接触期间，这两个峰值为 3.66e-12 和 0.0017081。时间加密未消除局部相对穿流。`contact_pairs` 数三角形对，`leaflet_pairs` 数不同的瓣叶对。`tip_radius` 是瓣尖距轴线的均值，不能代替有效瓣口面积。

将法向增广系数从 300 提高到 [3000](../research/data/valve/distributed/n3000.csv) 时，三对接触期间的绝对穿流峰值降至 0.0006221，但最大平均瓣尖半径增至 0.06396，较默认值变化 5.21%，Newton 校正从 323 次增至 421 次。仅靠增大罚系数会改变运动响应。

### 适用边界

周向 6、9、12、15、18 分区均完成两个载荷周期，最大平均瓣尖半径分别为 0.07692、0.05843、0.06080、0.06019、0.05958。该对照同时改变几何、接触面数量和流体周向离散，轴向和径向未同步加密。未证明三维空间收敛、周期稳态、患者特异性精度或临床反流量。

当前使用连续 P1 流体压力和中面 IB。相交积分没有拆分流体压力自由度，也没有引入完整 CutFEM。开口瓣叶无全域两侧指示函数，禁止直接套用整板压力跳跃。仍需验证闭合区的局部压力跳跃、近接触液膜、真实缝隙流量、瓣叶自接触与撞壁。入口尚未覆盖患者网格、RCR 及重启。旧串行结果保留在 [上级目录](../research/data/valve/)，用于追溯 547c0cb 的比较基线。

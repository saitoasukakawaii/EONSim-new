# EONSim Codex Session Log

## 2027-01-01 | FSI 分块近零空间及压力 Schur 刷新

服务器验证以 2e9e4292 为基线，初版 7066cf40，修正后代码 0303c8a4521153561e970ce7bc1b04e60666ae95。独立提交至主线评审时移除 #253 的离线预测依赖，基线 63732916，代码提交 e3037520 和 c35593ad083555babef06d3863aa581f8d6d6b7b。两个阶段涉及的 9 个实现与测试文件分别与原提交完全一致。[使用说明](FSI_FIELD_NEAR_NULLSPACE.md)列出模型选择、分量约束、端口处理和日志判读。服务器目录 `~/workspace/fsi-near-FAe53P`，GCC 11.5、Open MPI 4.1.8、PETSc 3.23.7、Release，OpenMP 和 BLAS 均为单线程。服务器的 9 个相关文件与本机提交逐个核对 SHA-256 一致。最终 `out/verify_pc_plan` 的 SHA-256 为 `6d8335fe81932f456835dbbc2e833b7a612db3df7ea01b85edd03028f2483874`。

Slurm 作业 2869 通过 `cmake --build out --target verify_pc_plan eonsim_fem -j24` 编译，首次 `ctest --test-dir out -R '^pc_plan_mpi(1|2|4)$' -V --timeout 180` 在三种进程数下均报告矩阵刷新后缺少近零空间，见 `verify-2869.log`。PETSc 的 FieldSplit SELFP 更新时替换了显式压力预条件矩阵，新矩阵没有继承近零空间。修正在 PETSc 原生 Schur 预条件矩阵构造结束后、子块建层前恢复压力模态。保留原来的数值判据。

服务器低优先级增量编译和复验使用以下命令。MPI 进程共享一个核，仅检查正确性。

```bash
source ../fsi4-motion-v1/env.sh
nice -n 19 cmake --build out --target verify_pc_plan -j1
nice -n 19 timeout 25 out/verify_pc_plan -pc_test_fsi_near_only -pc_plan_report
for r in 2 4; do
  timeout 45 nice -n 19 mpiexec --bind-to none --mca mpi_yield_when_idle 1 -n "$r" taskset -c 0 out/verify_pc_plan -pc_test_fsi_near_only -pc_plan_report
done
for r in 1 2 4; do
  timeout 60 nice -n 19 mpiexec --bind-to none --mca mpi_yield_when_idle 1 -n "$r" taskset -c 0 out/verify_pc_plan
done
```

专项 `refresh-run.log`、`near-2.log`、`near-4.log` 及完整 `full-1.log`、`full-2.log`、`full-4.log` 全部通过。后者包含预期的错误输入诊断，退出状态见 `full.status`。按速度、压力、固体、网格顺序，Laplace 网格保留 3、1、6、3 个模态，弹性网格保留 3、1、6、6 个，重合点退化情形保留 3、1、3、3 个。验证覆盖分布式正交性、受限物理场的张成空间、压力端口掩码、矩阵刷新及已知解的真残差。本次仅验证合成分块系统，未启动患者模型的三维求解或性能对比。

## 2026-12-31 | 复用矩阵自由插值与独立壁厚细化

[b5044cc1](https://github.com/saitoasukakawaii/EONSim-new/commit/b5044cc1ad7ac6fd4667e811055073763ae49537) 在剪切流中加入共速平移方向，用两个步长核对惯性合力及 ALE 反力。[7044992c](https://github.com/saitoasukakawaii/EONSim-new/commit/7044992cb62d10216515532139430697e0461d83) 用三行固体块的显式 Jacobi 递推检查两种残量实现、数值重建与进程选项一致性。[4dbab72c](https://github.com/saitoasukakawaii/EONSim-new/commit/4dbab72cb8ea5a8a3828268f960c40e9c606f6f4) 增加三级厚度二分及两级支管轴向二分。复用历史 0054abe1 的粗、细两级对照作为问题背景。此前两个方向同时改变，单从两级位移之差无法识别壁厚影响。

GCC 14.2，C++17，单进程 Release，复用未改源文件的 PIC 对象。执行方式如下。

```sh
flags="-Iinclude -std=c++17 -O3 -DNDEBUG -Wall -Wextra -Wpedantic -Werror"
g++ $flags tests/verify_nurbs.cpp src/fem/nurbs.cpp -o /tmp/verify_nurbs && /tmp/verify_nurbs
for name in fsi low_order transfer branched; do
  g++ $flags tests/verify_nurbs_${name}.cpp src/fem/{nurbs,nurbs_orientation}.cpp \
    src/physics/{nurbs_fsi,nurbs_low_order,nurbs_projection,nurbs_transfer,nurbs_inverse,nurbs_port,hyperelastic}.cpp \
    -o /tmp/verify_nurbs_${name} && /tmp/verify_nurbs_${name}
done
```

纯值插值、转置及二阶导数测试最大缩放误差 1.14e−13。四种本构的最大 Jv 相对误差 5.43e−10，Q1 仿射作用误差 5.44e−16 以内，逆传递及 Q1 缩放误差低于 9.28e−15。分支测试覆盖四组原始布局及五组额外组合，含两个厚度轴各八层、支管轴向四段的 8338 行网格。以历史 3844 行脉动试验的第八步进行局部 A/B 检查，八个体块共 6552 个未合并槽位，残量逐项相同，Jv 最大绝对差 2.23e−16 以内。共享执行环境计时波动较大，不据此推断整步加速。

[a7245da1](https://github.com/saitoasukakawaii/EONSim-new/commit/a7245da1d0937b1d37929de8edaf4646225e1afa) 补充 `-nurbs_mouth_level`。使用上面的 branched 命令连接新物理核后，13 组网格及 4×3 个面板柔度校验通过。独立参考取初始面板控制网及齐次权重，按方向进行 B 样条插结。SciPy BSpline 直接求导，按三维小应变各向同性本构组装，四边位移固定，稀疏直接求解。实体积分 3×3×2，内表面单位法向压载积分 9×9。参考参数 E=200，ν=0.3。矩阵自由双模量差与独立中心位移最大绝对差低于 1.3e−15。四组分别为基准、仅二分厚度、仅二分支管流向、仅二分面板横向。基准上只二分面板横向时，静力柔度增加 78.69%–79.97%。该指标不等同于脉动 FSI 位移。以相同周期设置分别运行 `-nurbs_mouth_level 0` 和 `1`，其余独立等级均置零，可对照流固算例。

下面的并行测试由 PR 的 PETSc 3.23.7 Release 运行，结果见对应 CI 记录。未在本地运行 PETSc，未运行手动 Debug 或 3.19.6。

```sh
ctest --test-dir build -R '^nurbs_(fsi_solver_mpi[12]|cycles_layers_mpi2)$' --output-on-failure
mpiexec -n 2 build/verify_nurbs_cycles -nurbs_cycles 8 -nurbs_steps_per_cycle 16 \
  -nurbs_elastic_branches true -nurbs_flow_frequency true -nurbs_fluid_gauss 4 \
  -nurbs_trunk_wall_level 0 -nurbs_panel_level 1 -nurbs_branch_axial_level 0 -nurbs_phase_trace true
```

## 2026-12-31 | ALE 流动频率与三支管弹性侧壁

[b217b69e](https://github.com/saitoasukakawaii/EONSim-new/commit/b217b69efe2813321d6927a7fd00ee2726f5aa14) 新增当前构形体积分及全局归约，检查变步长剪切层精确质量、无体块进程和模式冲突。[fa38b7e7](https://github.com/saitoasukakawaii/EONSim-new/commit/fa38b7e712fd641a6c3c637352ea5111bdeb5651) 新增支管面板、端部钳固、体积收支和联合回归。GCC 14.2.0 单进程 C++17 的局部测试命令如下。

```sh
for name in fsi low_order branched; do
  g++ -std=c++17 -O3 -DNDEBUG -Wall -Wextra -Wpedantic -Werror -Iinclude \
    tests/verify_nurbs_${name}.cpp src/fem/{nurbs,nurbs_orientation}.cpp \
    src/physics/{nurbs_fsi,nurbs_low_order,nurbs_projection,nurbs_transfer,nurbs_inverse,nurbs_port,hyperelastic}.cpp \
    -o /tmp/verify_nurbs_${name} && /tmp/verify_nurbs_${name}
done
```

复用上述源文件的 PIC 对象，三个测试均通过。四种本构 Jv 最大相对误差 5.43e-10，Q1 仿射作用最大缩放误差 5.44e-16 以内。移动体积解析积分覆盖共速平移、稳态与停止，固定和滞后模式在相同频率下核对残量、方向作用和 Q1。粗、细两级刚性支管为 3817、12208 行，开启面板为 3844、12388 行。检查支管根部几何对合、受约束边、两侧导数及自由 ALE、固体和流体行响应。

本地另用原生 C++ 物理核和单进程 SciPy GMRES、Q1 LU、四出口修正探索脉动。在粗网格、四点求积、16 步每周期、弹性支管和动态频率下，前两周期重算自由行最大绝对残量 2.29e-12，第二周期相对体积差 −3.19e-4，端口变化 0.827，仍在启动。PETSc 3.23.7 Release 的实际并行结果以本次 PR 检查为准。未运行旧版本兼容测试。短测与延长试验命令如下。

```sh
ctest --test-dir build -R '^nurbs_(fsi_solver_mpi[12]|cycles_elastic_mpi2)$' --output-on-failure
mpiexec -n 2 build/verify_nurbs_cycles -nurbs_cycles 8 -nurbs_steps_per_cycle 16 \
  -nurbs_elastic_branches true -nurbs_flow_frequency true -nurbs_fluid_gauss 4 -nurbs_phase_trace true
```

## 2026-12-31 | 分离稳定化时间尺度

[78ebd2a6](https://github.com/saitoasukakawaii/EONSim-new/commit/78ebd2a620d08702b038acf547c848612c4a764e) 在三分支试验中比较时间步影响。对每个步数分别省略和启用 `-nurbs_stabilization_dt 0.25`，维持无量纲周期 4。参数 0.25 取自 16 步基准，目的是固定稳定化项做受控试验，并未标定其物理最优值。原生 C++17 四种本构方向导数最大相对误差低于 5.43e-10，Q1 仿射作用最大缩放误差低于 5.44e-16。检查零值回退、非有限或负值拒绝、同一速度下壁位移积分不变。

```sh
for steps in 16 32 64; do
  mpiexec -n 2 build/verify_nurbs_cycles -nurbs_cycles 8 -nurbs_steps_per_cycle "$steps" -nurbs_fluid_gauss 4 -nurbs_stabilization_dt 0.25 -nurbs_require_periodic true
done
```

## 2026-12-31 | 三分支弓的联合细化与求积对照

[c4169202](https://github.com/saitoasukakawaii/EONSim-new/commit/c41692028f75215fec7563fd6261585e52f1b21f) 扩展矩形张量积，[346aced2](https://github.com/saitoasukakawaii/EONSim-new/commit/346aced22756f2f3ecfdda3ab55f7f83715833f1) 同步二分三分支弓和实体壁。两级共 3817 和 12208 行，分别约束 966 和 2232 行。入口单位峰值流量 1.57181298452，三支管端面面积 0.409656、0.215046、0.275456。开口控制网从 3×3 变为 4×4。两级均检查主管、支管和实体厚度插结，接缝、口面和双侧方向导数。控制量到物理位置的变换使弓顶位移输出始终对应 (0,0,2)，与原始单个控制量的读数有区别。

独立复核使用相同的 C++ 高阶残量及方向作用、自由行 Q1 SuperLU、四列阻抗修正和 SciPy 右预条件 GMRES。下表取粗网格第 8 周期。体积差指净流入减去管腔容积增量，再除以流入体积，有正负号。两种时间步均维持周期 4。

| 流体每轴点数 | 步/周期 | 相对体积差 | 降主动脉平均流量 | 分支 1 | 分支 2 | 分支 3 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 16 | +0.71915% | 0.01758955 | 0.00304327 | 0.00129013 | 0.00147508 |
| 4 | 16 | −0.03327% | 0.01752160 | 0.00316733 | 0.00134891 | 0.00153773 |
| 3 | 32 | +0.52919% | 0.01844337 | 0.00263535 | 0.00109843 | 0.00126321 |
| 4 | 32 | −0.02933% | 0.01826079 | 0.00279713 | 0.00117064 | 0.00134415 |

四点积分两档时间步均在第 7 周期首次满足 0.5% 周期判据。第 8 周期端口最大变化 0.09733% 和 0.11141%，固定流量重放压力误差 0.02455% 和 0.03312%，最大自由行残量均不超过 2.29e-12。步长减半仍会改变分支平均流量，不能判定时间步无关。下列命令运行 PETSc 分块多重网格版，独立数据仅供交叉检查。

```sh
cmake --build build --target verify_nurbs verify_nurbs_fsi verify_nurbs_low_order verify_nurbs_branched verify_nurbs_cycles
ctest --test-dir build -R '^nurbs_(branched|cycles)' --output-on-failure
mpiexec -n 2 build/verify_nurbs_cycles -nurbs_fluid_gauss 4 -nurbs_cycles 8 -nurbs_steps_per_cycle 32 -nurbs_volume_tol 0.001 -nurbs_require_periodic true
mpiexec -n 2 build/verify_nurbs_cycles -nurbs_fluid_gauss 4 -nurbs_branch_level 1 -nurbs_cycles 2 -nurbs_steps_per_cycle 16 -nurbs_phase_trace true
```

未设时间步时取 4 除以每周期步数。显式 `-nurbs_cycle_dt` 覆盖该规则。双进程八周期测试使用四点积分和 0.1% 的末周期体积差限值。四进程保留默认积分。联合细化的 CI 短测用每周期 4 步、步长 0.25 验证耦合，周期为 1，不参与上表的时间收敛对照。

## 2026-12-31 | 三方向细化、阻抗修正与八周期验证

[b76585bd](https://github.com/saitoasukakawaii/EONSim-new/commit/b76585bd5e5a53f53307e6cc886bc7483182306e) 和 [c716e00d](https://github.com/saitoasukakawaii/EONSim-new/commit/c716e00d74503ef34f775f46a1a0b5a974c6a73f)。本地 C++17 Release 的 verify_nurbs_branched 检查分支方向、几何和导数，3817 行中固定 966 行。12 种无分支细化组合的入口有向面积绝对值为 π，单位峰值流量 1.57181298452。相同 C++ 高阶物理核、自由行 Q1 SuperLU、SciPy 右预条件 GMRES 独立求解，自然出口两个时间步，1575、5200、23772 行的第二步入口中心压力分别为 0.24240197、0.21114270、0.20003194，弓顶内壁位移分别为 −1.42437e-5、−2.29369e-6、−9.82345e-8。最大自由残量二范数低于 9.82e-14。尚未得到壁响应的网格无关解。

四端口独立试算采用相同物理核、张量变换、四列低秩更新及自由行 Q1 LU，128 个状态在 2 和 4 进程重放的最大自由行残量低于 2.35e-12。第 8 周期平均流入 0.0235772，降主动脉及三分支平均流出分别为 0.0175895、0.00304327、0.00129013、0.00147508。进出口差约占流入 0.760%，扣除端点间管腔容积变化后仍为 0.719%。这些是无量纲离散问题的复核。原生 PETSc 运行结果见 [PR #236](https://github.com/saitoasukakawaii/EONSim-new/pull/236)。

```sh
cmake --build build --target verify_nurbs_fsi_solver verify_nurbs_aorta verify_nurbs_branched verify_nurbs_cycles
ctest --test-dir build -R '^nurbs_(fsi_solver|aorta_joint|branched|cycles)' --output-on-failure
mpiexec -n 2 build/verify_nurbs_cycles -nurbs_cycles 8 -nurbs_steps_per_cycle 16 -nurbs_cycle_dt 0.25 -nurbs_require_periodic true
```

## 2026-12-31 | 主动脉弓的细化敏感性和固定端口

[d58fc682](https://github.com/saitoasukakawaii/EONSim-new/commit/d58fc6828c85d11ef7dfff6381a1d7b528f80890) 与 [36d964f6](https://github.com/saitoasukakawaii/EONSim-new/commit/36d964f6eb86ec8f860bfc0b804b2de3276cd11b)。GCC 14、C++17、-O3 -DNDEBUG，verify_nurbs 的张量、转置、几何和延拓最大归一误差 9.15e-14 以内。verify_nurbs_port 的仿射体、圆柱与五面端口检查最大绝对误差 1.43e-14 以内。独立 SciPy GMRES 以同一物理核、自由行 Q1 LU 和相对容差 1e-9 求解。自然出口第二步入口压力在 1575、2275、3675、6475 行上分别为 0.242402、0.206227、0.189948、0.195533，弓顶位移接近零且变号。粗层固定 RCR 两步流量为 −1.20857e-5 和 −1.23121e-5。以这些离散状态作 1/2/4 进程重放，四档网格和两种出口的 24 组检查最大自由残量低于 2.44e-14。重放只复核分片与残量，PETSc 执行结果见 [PR #236](https://github.com/saitoasukakawaii/EONSim-new/pull/236)。

```sh
cmake --build build --target verify_nurbs verify_nurbs_port verify_nurbs_aorta verify_nurbs_fsi_solver
ctest --test-dir build -R '^nurbs($|_port|_aorta_|_fsi_solver_)' --output-on-failure
```

同一内存预算下的基线可在 `verify_nurbs_aorta` 设 `-nurbs_aorta_level 2 -nurbs_q1_full_residual true`。默认缓存四个行块，比较计数、最大进程耗时和全状态。固定 RCR 用 `-nurbs_aorta_rcr true`。无量纲脉冲只有两步，不用于临床或网格无关性推断。

## 2026-12-31 | Q1 分块预条件与五块流体弓

[6237d5fd](https://github.com/saitoasukakawaii/EONSim-new/commit/6237d5fdb7ddc1d2143aa14b822b3ed4ab4c3db0) 与 [7ec28709](https://github.com/saitoasukakawaii/EONSim-new/commit/7ec2870934ea4117637bd03c1778405c467afa93)。GCC 14、C++17、-O3 -DNDEBUG，分别链接张量核、几何认证、流固、传递、投影、逆变换、低阶装配和材料对象运行 verify_nurbs_transfer、verify_nurbs_fsi、verify_nurbs_low_order。纯流体 ALE 核心块中心差分 Jv 最大相对差 1.43e-9，共形双体 5.43e-10，仿射 Q1 作用最大归一差 8.20e-16。独立 SciPy GMRES 对同一离散问题以自由行 Q1 直接分解作预条件，两个载荷步各 3 次 Newton，入口中心无量纲压力 0.2002229492、0.2424019713，弓顶内壁 z 位移 −7.897898512e-6、−1.424365375e-5。双进程重放核对共享行和反力。这些数据只作离散回归参考。

PETSc Release 增量复现命令见下。核实四个场的自由残量、约束反力、逐步接受的位移、真实线性残量检查、实际层数以及相对串行张量 LU 的全状态差异。原生执行记录以 [PR #236](https://github.com/saitoasukakawaii/EONSim-new/pull/236) 对应提交的 Core numerical validation 为准。

```sh
cmake --build build --target verify_nurbs_transfer verify_nurbs_fsi_solver verify_nurbs_aorta
ctest --test-dir build -R '^nurbs_(transfer|fsi_solver_mpi[12]|aorta_mpi[12])$' --output-on-failure
```

## 2026-12-31 | 把 Greville 逆传递移到低阶预条件的两侧

同步主线 f5d134aa 时，两侧均在 solve_blocks 入口新增限制。0cb5422a 保留矩阵自由 PC 包装器和向量 Jacobi 的两项检查。[269a3b4b](https://github.com/saitoasukakawaii/EONSim-new/commit/269a3b4be5d2d270d16f1e6d934bf53dd8b49da4) 通过 `FsiPreconditioner::vector_jacobi` 复用主线 `Storage::vector_jacobi`。求解器在冻结数据更新时把原有场缩放累加到分布式 Vec，沿用原物理行和真实残量约束，不创建预条件 AIJ。场缩放是 P 的对角量，不等于 J 的精确对角。跨进程及脉冲算例要求向量更新次数为正、矩阵装配次数为零，并比较历史与反力。

基于 67806f56。[70ecc8a9](https://github.com/saitoasukakawaii/EONSim-new/commit/70ecc8a949dbec893c26b3980e66c02fac4e95ea) 在各轴用半带宽 2 的一维 LU 求解 Greville 插值，保留三维权重和配点分母两个对角因子。[a9de8c55](https://github.com/saitoasukakawaii/EONSim-new/commit/a9de8c559d64ef24196a00f84571ae35ac233a9a) 把逆转置、原 PETSc Q1 预条件和试函数逆传递串联。高阶 Jv、物理残量和接受条件不变。Q1 仍需装配。默认对角模式保持不变。

上轮显式投影需要存储更宽的图和分解填充。改为分开求逆时有三个容易漏掉的条件。第一，任意 NURBS 权重未必能按方向拆分。第二，试增量必须扣除壁速在网格内部点的贡献，转置端只能回传真实固体载荷。第三，共享面上先平均原变量还是先分配对偶量会改变结果。实现采用配对的计数权重，约束分量在变换前后投影，最后恢复单位行。任意内部约束下只作为近似 P 使用。

### 执行证据

GCC 14.2，C++17、-O3 -DNDEBUG、单进程。复用同一工作区未改动的 6 个 PIC 对象（下文编译命令），新增或重编以下对象。

```bash
flags="-std=c++17 -O3 -DNDEBUG -Wall -Wextra -Wpedantic -Iinclude"
for k in nurbs_transfer nurbs_inverse; do
    g++ $flags -fPIC -c src/physics/$k.cpp -o ../build/$k.pic.o
done
g++ $flags tests/verify_nurbs_transfer.cpp ../build/*.pic.o -o ../build/verify_nurbs_inverse_test
../build/verify_nurbs_inverse_test
```

通过。两种时间步的投影算子消去、逆变换往返和对偶验证最大缩放误差 9.28e-15 以内。临时驱动 `/tmp/verify_inverse_all` 对四个方向次数的 81 组组合做了额外复核，正向和转置误差均小于 2.34e-15。测试含重复结点及非可分权重。正权重归一化后若下溢为零则拒绝。

同一工作区父目录临时驱动执行 `bash bench2/build.sh && bash bench2/campaign.sh`、`python3 bench2/table.py`。NumPy 2.3.5、SciPy 1.17.0，单线程，固定 CPU 4，SuperLU 求自由行系统，右 GMRES 的相对、绝对容差 1e-10、1e-14，重启长度为自由行数。四步脉冲，12 次 Newton 更新，每项三次独立进程中位数。下表每对数均按显式投影 → 分方向求逆排列。

| 总行 / 自由行 | 迭代 | 完整 CSR 与逆因子 (B) | 末次自由行 LU 与置换 (B) | 峰值 RSS (MiB) | 建图、装配、分解 (s) | PC 应用累计 (s) | 全程 (s) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 465 / 221 | 407 → 407 | 1314128 → 352888 | 333160 → 205900 | 53.92 → 50.84 | 0.144 → 0.045 | 0.021 → 0.043 | 0.441 → 0.363 |
| 1023 / 587 | 473 → 473 | 4149056 → 839656 | 1877260 → 823192 | 67.05 → 59.18 | 0.397 → 0.099 | 0.106 → 0.101 | 1.183 → 0.807 |
| 1767 / 1075 | 528 → 528 | 7195136 → 1488680 | 4642536 → 2319660 | 164.27 → 93.69 | 0.952 → 0.281 | 0.363 → 0.231 | 2.736 → 1.694 |

CSR 计数按双精度及 64 位下标计算，分解方案加上两体的轴向因子、权重和分母，未计其他缓存。RSS 包含 Python、SciPy 及求解器工作区。108 个逆作用与独立样条投影直接解的最大相对二范数误差小于 5.77e-13。状态与位移最大绝对差低于 6.85e-15 和 2.79e-17。最小算例的变换成本超过单次三角回代节省的时间。以上时间只反映独立驱动。不能从这些数据推断多节点性能。

原生重放在 PETSc 3.23.7 Release 运行 `ctest --test-dir <build> -R '^nurbs_(transfer|pulse|fsi_solver_mpi[12])$' -V`。脉冲管默认 465 行，`mpiexec -n 1 <build>/verify_nurbs_pulse -nurbs_pulse_level 3` 为 1767 行。单、双进程检查共享面反力、含空积分进程的变步长盖板和真实 PC 调用。原生检查以 [PR #236](https://github.com/saitoasukakawaii/EONSim-new/pull/236) 对应收据为准。本机未运行 PETSc、Debug 或兼容锁。

## 2026-12-31 | 高阶 NURBS 的低阶预条件与壁面传递

**脉冲算例的正交化复核** 8c694300 的 [PETSc 3.23.7 Release](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/52916293563) 通过 227 项，失败 1 项，跳过 0 项。单、双进程制造解与变步长盖板通过。单进程 `nurbs_pulse` 在 Jacobi 基线达到 1200 步时报告残量 1.2521e-12 并返回 DIVERGED_ITS。用下述临时驱动的 465 行首步、首个 Newton 点复查，执行 `python3 pcbench/orth.py`，在自由行上固定右对角缩放，分别做一遍和两遍经典 Gram-Schmidt。第 136 维时，基向量 Gram 矩阵相对单位阵的 Frobenius 差为 50.08 和 6.30e-15，重算线性残量为 1.52e-7 和 4.86e-12，目标 1.45e-11。该实验检查失正交机制，与 PETSc 的失败迭代分开记录。[889d0876](https://github.com/saitoasukakawaii/EONSim-new/commit/889d08769f870f9138792ff63e740a8c20c5044c) 对此算例的三种 P 统一加 `-ksp_gmres_cgs_refinement_type refine_always`。保留真实残量核验、迭代上限、全部容差和应用默认配置。复测见 PR 的最新收据。

[PR #236](https://github.com/saitoasukakawaii/EONSim-new/pull/236) 基于 ecd8d8ea。cbd9cbc3 增加三线性稀疏近似，[6f02f735](https://github.com/saitoasukakawaii/EONSim-new/commit/6f02f735dce065d3214186f54e409fd2532eb5ad) 引入有理 Greville 传递。沿用精确的矩阵自由高阶 Jv，单独按需刷新 P。流体冻结相对输运速度和稳定化系数，保留速度压力耦合、SUPG/PSPG、散度控制及混合黏性导数。固体取冻结的材料切线。P 省略网格向流体的反馈及额外 VMS 交叉项。按高阶参数空间邻近积分点取几何与物理数据，避免将控制网当作有效六面体网格。

直接在控制系数上使用 Q1 使两组曲管的迭代都增多。加入有理配点后发现对称使用同一传递会破坏刚体平移。内层网格配点仍受壁面基支撑，试函数列须计入 Δt 乘壁速。网格测试函数保持零界面迹，避免引入人工反力。补上这项后，两组试算的网格平移残量最大绝对值从 1.43e-2 降至 7.66e-17 以内。

### 本地验证

GCC 14.2，C++17 单进程。用以下命令编译对象，随后分别链接运行。五项通过，张量作用最大缩放误差 9.14521e-14，几何翻转检查通过，Jv 最大相对误差 5.4262e-10，仿射一次体 Q1 最大缩放误差 8.19661e-16，传递系数最大绝对误差 2.22045e-16。另检查非均匀与重复结点、非可分权重、变步长投影、错误几何复用及刚体平移。

```bash
mkdir -p ../build
flags="-std=c++17 -O3 -DNDEBUG -Wall -Wextra -Wpedantic -Iinclude"
for src in src/fem/{nurbs,nurbs_orientation}.cpp src/physics/{hyperelastic,nurbs_fsi,nurbs_low_order,nurbs_transfer,nurbs_projection}.cpp; do
    g++ $flags -fPIC -c "$src" -o "../build/$(basename "$src" .cpp).pic.o"
done
for t in nurbs nurbs_orientation nurbs_fsi nurbs_low_order nurbs_transfer; do
    g++ $flags tests/verify_$t.cpp ../build/*.pic.o -o ../build/verify_$t && ../build/verify_$t
done
```

另从工作区父目录通过临时驱动 `python3 pcbench/curved.py --levels 0 2 --repeat 1 --production --compare --lift` 调用同一批 C++ 对象。NumPy 2.3.5 与 SciPy 1.17.0，单线程，右预条件 GMRES 在自由行上求解，重启长度为自由行数，相对和绝对容差分别为 1e-10 和 1e-14，核查真实残量。两种稀疏 P 均用 SuperLU。四步入口脉冲从静止开始，轴向插入结点，几何保持不变。两组均每步三次 Newton 更新。

| 缩减未知量 / 自由行 | 对角迭代 | Q1 迭代 | 投影迭代 | Q1 / 投影完整 CSR 槽数 | 投影相对对角最大状态差 / 位移差 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 465 / 221 | 1467 | 1589 | 407 | 21658 / 81900 | 1.59e-12 / 7.90e-14 以内 |
| 1023 / 587 | 2282 | 2574 | 473 | 51646 / 258804 | 4.12e-12 / 1.43e-14 以内 |

24 次 C++ 投影与 SciPy 独立样条稀疏乘积的最大相对 Frobenius 误差 9.66e-16 以内。完整投影 CSR 约 1.31 / 4.15 MB，按 64 位索引及双精度数值计算，未计入传递、辅助图、PETSc 和分解存储。该比较只度量此处的小例，不能推断多节点加速或内存峰值。

### 原生回归

临时 SciPy 驱动不进入依赖。本机缺少 PETSc 开发环境。仓库中可直接运行的等价物理算例为 [verify_nurbs_pulse.cpp](../../tests/verify_nurbs_pulse.cpp)，在 PETSc 3.23.7 Release 中使用 FGMRES 和 Jacobi 或 LU，显式约束行、绝对容差及停止准则与上述独立驱动有别。默认 465 行，另可运行 `mpiexec -n 1 <build>/verify_nurbs_pulse -nurbs_pulse_level 2`。比较三种 P 的状态、位移历史和重算的自由行残量，迭代次数只记录。单、双进程制造解还比较反力和 P 复用，三步变步长盖板验证独立厚向积分及仅持有方程的进程。使用 `ctest --test-dir <build> -R '^nurbs' --output-on-failure`，本次原生执行结果以 PR 对应的 Release 收据为准。未执行手动 Debug、3.19.6 或患者模型。

## 2026-12-31 | 三维 NURBS 单体 FSI 与精确方向作用

源码 [474a9634](https://github.com/saitoasukakawaii/EONSim-new/commit/474a963494c97d10d2b8ebf22d51b6134a17de2d)，基于 e6aec7aa 开发并同步 31c8cebf。固定拓扑流体核的节点数组及混合二阶导数假设不适用于有理样条。沿用点响应和固体材料，将参数 Hessian 的六个分量及坐标曲率一起拉回。初版在刷新 P 时重复计算残量和检查构形，现将原始残量、冻结系数和缩放合并，方向应用直接读缩减增量。调和网格反力在回传处丢弃。

本地 GCC 14.2.0，C++17，单进程，无 PETSc。以下为等价的独立编译命令，物理核实际先逐个编译对象再链接。

```bash
flags="-std=c++17 -O3 -DNDEBUG -Wall -Wextra -Wpedantic -Iinclude"
g++ $flags tests/verify_nurbs.cpp src/fem/nurbs.cpp -o /tmp/verify_nurbs && /tmp/verify_nurbs
g++ $flags tests/verify_nurbs_orientation.cpp src/fem/nurbs.cpp src/fem/nurbs_orientation.cpp -o /tmp/verify_nurbs_orientation && /tmp/verify_nurbs_orientation
g++ $flags tests/verify_nurbs_fsi.cpp src/fem/nurbs.cpp src/fem/nurbs_orientation.cpp src/physics/nurbs_fsi.cpp src/physics/hyperelastic.cpp -o /tmp/verify_nurbs_fsi && /tmp/verify_nurbs_fsi
```

三项通过。直接张量展开对照的最大缩放误差 9.14521e-14。全区间检查拒绝端点和高斯点均为正的内部翻转。曲面双域按速度、压力、界面、ALE、固体五组方向和四种材料比较中心差分，最大相对误差 5.4262e-10。合并残量、拒绝试探、切线线性、调和网格刚度隔离及六步剪切流层合力通过，参考峰值壁速 0.0184094 m/s。

本机缺少 PETSc 与 MPI 开发头，未本地运行原生求解器。锁定 Release 环境的选测为 `ctest --test-dir <build> -R '^nurbs' --output-on-failure`，包括 1/2 rank 制造解、共享反力和历史。以 [PR #236](https://github.com/saitoasukakawaii/EONSim-new/pull/236) 对应提交的检查为准。未执行大网格、Debug 或旧版本资格验证。见[算法草稿](../../website/drafts/nurbs-matrix-free-fsi.md)。

## 2026-12-28 | 运动初场和四套主动脉网络

基于 539d0ce 工作区及服务器留存的预应力快照。该批次的 version.sha256 记录构建来源。复用 Release PETSc 3.23.7、GCC 11.5、OpenMPI 4.1.8、AVX2、MKL 投影。原网格的比例检查确认原始坐标为 mm。初次树导出遇到 NumPy 布尔类型，改用原生 bool 并重建四例。sbatch tune.sh、compile.sh、probe.sh 分别对应 2623–2625。python3 test_fsi_motion.py -v 五项通过。sbatch init4.sh 中三例通过，206W 出口速度全固定时弱投影残差停在 0.0012。保留端口积分并允许项内调整，sbatch liinit.sh 复算后原方程残差 5.73e-11。使用 smoke.sh 对四例分别试跑两步，128 rank，作业 2628 通过。verify4.py 核对入口与活动壁面收支、雅可比和 Pc，见 check4.log。未做全量回归，未将启动验证解释为三周期完成。

## 2026-12-28 | 双破口 WK3 周期初始化和联合修正

工作从 80e77a6 开始。模块随后由并行开发提交 a965223 收录。验证采用既有服务器预应力版本和本模块的固定快照，未编译并行开发的其他改动。该批次的 src.sha256 和 accelerated/study.sha256 固定源码、算例和初始场。Python 模块和 C++ 头文件的 SHA-256 与工作区一致。

- 运行 python repo/tests/test_periodic_rcr.py -v，6 项通过。python -m fsi_1d.periodic 重放原始 8000 步和两组三周期的 Pc，最大差小于 1.4e-10 Pa。原 1D 单相位初压已与周期解接近，最大差约 0.0013 mmHg。固定第一周期流量独立外推会给第一支增加 4.244 mmHg，故只将它用作诊断。
- 复用 2610 已完成的前两个周期，sbatch baseline/run.sh 对应 2613 从第 8000 步续算。sbatch probe.sh 对应 2614 运行 16 次一周期扰动，步长减半的响应矩阵相对差为 2.21e-8。sbatch compile.sh 对应 2615，PETSc 3.23.7、OpenMPI 4.1.8、GCC 11.5 Release AVX2。sbatch accelerated/run.sh 及 check3.sh 对应 2616、2617。各脚本均在其所在目录运行。AMD EPYC 7763 单节点，动态求解 128 rank、dt 0.25 ms、每组 12000 步。新组仅于第一周期末应用一次更新，第二和第三周期之间保持连续。sbatch guard/run.sh 对应 2618，故意给旧 Pc 增加 50 Pa，进程组按预期在推进前拒绝，测试脚本正常退出。
- python -m fsi_1d.convergence、python summarize.py 和 sacct 的结果见两组 three.json、metrics.csv 及 summary.log。第二、三周期间最大压力误差 0.683% → 0.446%，最大流量误差 4.626% → 3.273%，但左锁骨下流量误差 2.145% → 3.128%。三周期作业总时长 8 h 04 min 17 s → 8 h 28 min 55 s，重启次数、输出频率和运行时段不同。没有证据支持按固定倍数节省计算时间。未做全量回归。结果图中的比较符已转义，解析 XML 及核对传输摘要通过。

## 2026-12-28 | 原生 Prism6 薄层的装配与两种三角代入

在 `codex/fsi-newton-matnest` 的 `80e77a6d2bc3770876f7caa900aa88450aed1157` 与原有未提交工作树上实现。旧版程序另存 `build/fsi-vol/prism/prior`，摘要 `aec407c7`。首版构建输入 `9388087e`，双向显式 AVX2 为 `96ec5b95`，增加非 M5 选项检查后为 `8bcce783`。详见[输入、计时、核验与命令](../research/data/fsi-prism6/README.md)。

- Prism6 试探状态复用几何曲率、节点增量与四路插值，物理 Hessian 按对称性计算，检验行成对累加。`verify_fsi_mapped` 的常规与高阶七槽对十槽最大差为 0。首轮微测误换了 physics 静态库，映射核实际在 kernels 中，弃用该计时。改用本轮补丁前的内核单独编译并在归档前显式链接，四轮对照热单元。第一次自动提取 Ninja 编译行失败，改用已核对的目标 Release 参数。
- 速度与网格代入都保留原 PETSc 因子。初测速度路径 8/8 激活，ALE 0/8。小型独立 ICC 探针查明 SeqSBAIJ 在每行逆序回代，修正后 8/8 启用。首版混合薄层的速度块配对慢 15.9%。反汇编确认逆代非对角项为标量，改成显式 AVX2 后复核了两个方向的乘加指令。计时保留回退保护，正式组要求所有非空进程均走优化代入。另在构建目录临时复制 PC 工作区，在相同因子、右端和迭代位置交替比较 PETSc 和新代入，不用该程序测完整步。
- WSL 混合薄层、常规组各四轮并复核旧程序。速度和 ALE 在 1、2、4 进程的 6 个专项 CTest 均通过，改为显式 AVX2 后重跑 3 个速度测试。`tests/verify_fsi_volumes.py --kinds arch tet-prism hybrid` 通过，合成弓、双单元直管、四单元直管最大场差分别为 `6.781e-13`、`6.23501e-13`、`4.46336e-12`。非 M5 误用两项开关均被拒绝。保留既有 PETSc 弃用警告。仅做 Release 的受影响测试，未运行全套、PETSc 3.19、Debug、GPU 或多机。
- 薄层只切换速度块的四轮附加测试中，两条优化都开启时混合/纯 Tet4 整步比 0.963，仅 ALE 为 1.015。混合速度块本身用时增加 2.6%。最终同程序单开关与首版、主测合计 80 次正式四步计算，640 次真残量复核均通过。首轮末场也与新增 M5 选项检查前相同配置的两种拓扑分别核对，差异小于 4.89e-15。
- 弓形测试使用无分支合成几何，未读取或发布患者数据。默认测试在有 SciPy 时生成三维散点网格，已有输入可在无 SciPy 环境复核。Windows 小网格检查了薄层坐标匹配和无效厚度拒绝，CI 选择器 50 项通过。

## 2026-12-28 | 全矩阵 SpMV 和耦合块的等精度对照

在 `codex/fsi-newton-matnest` 的 `80e77a6d2bc3770876f7caa900aa88450aed1157` 和既有未提交工作树开发，构建输入摘要 `341c38da`。上轮程序另存于 `build/fsi-vol/spmv/prior`。详见[环境、精度、分项计时及命令](../research/data/fsi-spmv/README.md)。

- 从 8 个进程的本地行块截取真实面板做临时回放。首次 `mpicxx` 链接缺少 PETSc，补充 `-L"$PETSC_DIR/lib" -lpetsc` 后通过逐位比较。转置打包、刷新和手动预取未表现出稳定优势。移除截取代码后重新编译，以完整四步运行验收。
- `NestBlockSpMV` 仅在图匹配后压缩列号。相同系数与严格零块分类随每次精确矩阵发布失效，保留四路归约及余项，非有限输入禁止跳零。保留下三角与探针需要的标量图。`CouplingHalo` 复用压力远程输入，在两组交换中执行原局部矩阵作用。
- WSL Release 选跑 `nest_simd`、`bipn_product_mpi1/2/4` 共 4 项通过，覆盖索引边界、重复发布、极小非零、非有限输入和批宽 2–6。`tests/verify_fsi_volumes.py --kinds hybrid` 通过，612 单元，`parity=4.46336e-12`，覆盖掩码 5147 与 5131。Windows 的 `python tests/test_ci_selection.py` 50 项通过，驱动和混合检查脚本通过 `py_compile`。保留既有 `trace_response.hpp` 的 PETSc 弃用警告。未运行完整套件、Debug、PETSc 3.19、GPU 或多机测试。
- 主对照、单项试验和同程序复测分别 16、8、16 次正式计算，逐轮核验两域终点输出和日志摘要。Hex8 主对照 SpMV 节时 19.1%，完整步节时 5.3%。Tet4 的跨版本完整步增加 7.1%，同程序复测节时 8.6%。Hex8 同程序四轮的完整步有两轮变慢。没有将短测推为全周期收益，两个选项保持独立且默认关闭。

## 2026-12-28 | 速度块、ALE、MatNest 直接读取和原容差验收

基于 `codex/fsi-newton-matnest` 的 `80e77a6d2bc3770876f7caa900aa88450aed1157` 及既有未提交的混合单元、周期 RCR 和 Schur 工作树。主测源码 `fd02bfbb`，最终源码 `06c69044`。构建、命令、原始数据和适用限制见[圆管记录](../research/data/fsi-hex8-blocks/README.md)。未改变缺省求解路径。

- 逐项复核上轮四轮日志。装配均值从 0.580 增至 0.747 s，首步 0.732 增至 1.473 s，第 2–4 步从 0.514 降至 0.500 s。旧程序仅改扩展宽度开关时首步相差 0.719 s。`publish_split` 的自检与矩阵收尾一起计时。按同一代输入向量复用参考值，22 项对照需要 6 次 MatMult，标准 5 项只需 4 次。Hex8 完整切线提前组合逆映射与子尺度导数，七分量路径成对累加检验节点。
- 在 M5 增加速度节点块 ILU(0) 和 ALE 三分量共享 RAS(1) / ICC(1)。首次速度测试失败，经 GDB 和 PETSc 错误栈定位到 `MatCreateSeqBAIJWithArrays` 不支持所用块大小，改成 CSR 预分配和可写 BAIJ 数组。8 进程 ALE 逐位相等的假设被真实网格推翻，打印三行归一化偏差后测得最大 `2.20e-16`，改为不超过 `32ε` 的同向检查，仍拒绝任意非零跨向系数。该容差仅用于共享预条件因子。原方程各向系数保持不变。
- 直接从当前叶矩阵和冻结快照借用数值。BIPN 及下三角乘法在通信前取视图，局部读取失败时先完成本次交换。检查发现禁用首次切线复用时，首个回调可能与快照相同而未建因子，现首次修正强制构建。首个混合回归假设每次发布都有 Newton 修正日志，关闭复用后两步有 6 次发布和 4 次修正。改成逐项核对实际 Jacobian 发布、验证序号以及首次因子位图。
- PETSc 3.23.7 Release 的 11 项 CTest 全通过，含速度、网格、BIPN 各 1/2/4 进程、`nest_simd` 和 `fsi_mapped_jacobian`。`verify_fsi_volumes.py --threads 2 --kinds hybrid hex tet-prism` 中 hex、tet-prism 通过，修正上述日志断言后以 `--kinds hybrid` 复测通过。三者最大对照指标分别为 `2.34e-10`、`6.24e-13` 和 `4.46e-12`。`python tests/test_ci_selection.py` 50 项通过。未运行全量 CTest、Debug、PETSc 3.19.6、GPU、多节点和完整周期。仍有原有 `trace_response.hpp` PETSc 弃用警告。
- 单轮预测初筛中 Hex8 对前版四轮配对节时 14.9%，但网格加速度在常规线性容差下差 `2.07e-7`，收紧千倍才低于 `2e-9`。在同一最终程序和相同块选项下只把预测范围恢复到前三次修正，网格加速度差降至 `9.14e-15`。据此将三轮预测保留在推荐预设中，单轮预测只供复核。
- 再次执行 `--kinds hybrid`，将掩码从 5131 改为 5147，覆盖冻结下三角块的合并通信与冲突的网格重叠选项，最大对照指标仍为 `4.46e-12`。63 次正式四步计算、504 次线性真残量检查全部通过。推荐组四轮新旧 Hex8 同网格全场最大差均为 `1.45e-14`，速度块和 ALE 配对节时 31.5% 和 43.7%，装配节时 31.7%。完整步比前版节时 10.3%，比原参数 Tet4 慢 7.0%，比同预设 Tet4 慢 37.5%。缓存刷新明显缩短，全矩阵单向量乘法的配对比为 1.003。负载波动和首步占比限制了外推。[技术草稿](../../website/drafts/fsi-hex8-block-costs.md)留待人工审核。

## 2026-12-28 | 213,390 自由度圆管和 Hex8 求解优化

在 `codex/fsi-newton-matnest` 的 `80e77a6d2bc3770876f7caa900aa88450aed1157` 与已有混合体单元、周期 RCR 和 Schur 本地改动上开发。编译输入、可执行文件、运行命令和逐步记录见[等自由度数据](../research/data/fsi-hex8/README.md)。未改变原生 Tet4 入口或默认选项。

- 先检查直接 VMS、COO、四场 M5、合并 halo、Krylov 历史以及按漂移更新的预条件器。等自由度下 Hex8 物理矩阵存储项多 79.2%，原压力近似多 89.1%。增加真实列图匹配的分块乘法、常量作用保持的稀疏压力辅助矩阵、沿等距直列半粗化的 PCMG 以及矩阵自由 Hex8 的张量积作用。新增 `native-tube.opts`，未将 GMG 设成默认。
- Release PETSc 3.23.7 选测通过。`nest_simd`、`bipn_product_mpi[124]`、`fsi_mapped_jacobian`、`pressure_low_order_mpi[124]`、`pressure_gmg_mpi[124]`、`fsi_volume_verification` 共 12 项。后者含 Tet4/Prism6 的两层 GMG、混合过渡区 M5、弯曲界面、重启及独立的矩阵自由对照。Hex8 全列张量作用最大归一化差 `6.35e-16`。CI 选择器最初对新增代数头文件和所属模块选择不一致，按模块通配规则补足覆盖后 `python tests/test_ci_selection.py` 50 项通过。
- 四步圆管共 39 次正式运行，逐条复核 312 次原方程残量与各场接受。主计时四轮成对中位数显示，优化 Hex8 用时减少 18.5%，仍比原 Tet4 多 28.7%。原始逐场比较发现网格加速度差约 `2.57e-7`，内部网格由位移恢复速度并再次求速率。保留原记录和 `2e-9` 门槛，分离严格复算。相对和绝对线性容差各收紧千倍后 Hex8 最大场差 `5.79e-10`，矩阵自由分支最大场差 `1.37e-9` 以下。严格容差下另做四轮 Tet4 对照，耗时比中位数 1.171。
- [知识草稿](../../website/drafts/fsi-hex8-equal-dofs.md)待审。单机时钟与负载波动，依赖单次测量的分项仅作诊断。未覆盖长周期、多节点、GPU、Debug、PETSc 3.19.6 或全量 CTest。后续优先测试减少速度、ALE 因子及全矩阵系数读取的成本。

## 2026-12-28 | 共形一阶体单元单体 FSI

在 `codex/fsi-newton-matnest` 的 `80e77a6d2bc3770876f7caa900aa88450aed1157` 上开发。开始时已有 Schur、周期 RCR 与一维初始化等本地改动。先将当时的编译输入和 Release 主程序单独存入 `build/fsi-vol/baseline`，保留原有代数层和 FSI 初始化。新版计时源码树标识 `8e5207a413e7cbb7312253814456e33b79a629d56d02496b6a9f69f40872c326`。见[开发与复现](FSI_VOLUME_ELEMENTS.md)和[分组原始计时](../research/data/fsi-volumes/README.md)。

引入非拥有的体单元和面视图、变长物理槽位、按拓扑特化的 ALE 体切线和真实参考面。共形接口逐面匹配 Tri3 与 Quad4，支持两域异型以及原生 Tet4 快路径。接入 COO、AIJ、M5、线程与重叠、方向作用、部分装配、SIMD、可选 CUDA、PCD、RCR、结构壁、构形检查、重启及 HDF5/VTU。保留显式限制，参考投影、非线性网格四面体保护、独立弱式导出及灵敏度观察器仍限原生 Tet4。`-fsi_mapped_high_order` 参与并行选项一致性和检查点签名。

### 定位与修正

- 初版 `-inspect` 未填实际图大小，改读 PETSc 图后又出现两进程重复求和。改用局部 `MatGetInfo` 并只汇总一次。两种进程数的场、约束、图与面统计相同，`case_schema` 通过。
- 短时混合管在早期 PCD 尝试中达到外层 400 次上限。集成对照改用 hybrid 分裂及压力子问题的 FGMRES，内层相对容差 0.01、上限 12，外层仍为 1e-10，末态与直接解核对。性能组始终用固定的 `physics / nodal_trace`，未混用这组 PCD 参数。
- 初次 M5 计时检查把持久图当成逐步重建。检查器改为核对当前和冻结的两套 16 块图、非零元总数，以及每次 Jacobian 原生 COO 写入及无根 AIJ。开发中的 AIJ 和早期 M5 探测仅作排查，正式结果取固定程序和输入的 `cylinder` 目录。
- WSL 隐藏 GPU 的失败路径出现 `free(): double free`。用 GDB 检查最小复现，栈经过 `PMPI_Init_thread`、UCX CUDA 插件及 `cuInit`，见 `build/fsi-vol/cuda/hidden-driver-backtrace.log`。该环境的 GPU 测试设置 `OMPI_MCA_pml=ob1 OMPI_MCA_osc=^ucx OMPI_MCA_btl=self,sm,tcp OMPI_MCA_accelerator=null`，保留真实 CUDA 体积分，主机通信。未声称修复第三方驱动或验证 GPU-aware MPI。

### 分阶段 Release 选测

WSL2 Ubuntu 24.04、GCC 15.3、Ninja、PETSc 3.23.7、Open MPI 5.0.8、AVX2、OpenMP，`B=build/fsi-vol`。使用 `ctest --test-dir "$B" --output-on-failure -R '<选择式>'`。以下各组在相应修改后执行，名称有重叠，未执行全量 CTest、其他 PETSc 版本或全量 Debug。详细列表及分阶段耗时见[验证摘录](../research/data/fsi-volumes/verification.json)。

| 选择式 | 进程 | 结果 |
|---|---|---|
| `^(fsi_volume_verification\|fsi_coo_verification\|domains_verification\|rigid_fsi_verification\|elastic_fsi_verification\|nonmatching_fsi\|fsi_moving_plane_rcr)$` | 1/2 | 7/7 |
| `^case_schema$` | 1/2 | 1/1 |
| `^(fsi_element_jacobian\|fsi_mapped_jacobian\|fsi_pressure_operators(_mpi2)?\|fsi_diagnostics(_mpi)?\|parallel_hdf5(_mpi)?\|scalar3d_element\|fsi_volume_verification)$` | 1/2 | 10/10 |
| `^(fsi_mapped_jacobian\|fsi_volume_verification\|fsi_coo_verification\|fsi_svfsi_grad_div\|fsi_metric_stabilization\|fsi_time_verification\|fsi_alpha_verification\|matrix_free_mpi2\|fsi_tube_rcr\|gpu_solver_contract)$` | 各项按需 1/2/4 | 10/10，CPU 构建检查 GPU 拒绝契约 |

`-DEONSIM_ELEMENT_SIMD=0` 另编译 `mapped_element.cpp` 与 `verify_fsi_mapped.cpp` 局部探针，非 SIMD 结果通过。扭曲体几何矩最大有尺度误差 3.68e-16，逐列中心差分 6.21e-10，精确作用 1.82e-15，移动四边形 RCR 6.71e-11。2 rank 的四类混合管用 `-vtu_format hdf5 -vtu_boundary true` 对照 ASCII VTU。两步及终点的两域分别有 372 和 240 个体单元、各 72 个外边界面，按代数 ID 核对坐标、字段、连接、标签和编号，最大绝对差为 0。

CUDA 12.9.86、主机 GCC 13.3、RTX 4060 Ti、SM 89，`ctest --test-dir "$B/cuda" --output-on-failure -R '^gpu_solver_contract$'` 通过。混合 2 rank 末态场最大绝对差 7.08e-16。`compute-sanitizer --tool TOOL --error-exitcode 79 "$B/cuda/verify_gpu_volume"` 分别使用 memcheck、synccheck、racecheck，零错误或风险报告。

### 圆管实测与补充检查

按[复现步骤](FSI_VOLUME_ELEMENTS.md)运行四轮八组、八对新旧 Tet4、三轮 64 点 Hex8 与 Tet4。使用 8 rank、每进程一线程、主组四步，54 次正式运行共 216 步和 12 次单步预热。核对源树、可执行文件、选项、分区、日志和历史 SHA-256、逐步验收和汇总。新旧 Tet4 逐对装配比中位数 1.0006，四轮末态所有场最大绝对差 1.03e-13。整步配对比中位数 0.9708，原始中位数之比 1.0077，跨次波动大。按体单元数、共同节点、每百万自由度分开报告。等自由度时 Hex8 非零元多 79.2%。同一份 20 万单元 Hex8 网格 8 点与 64 点的流速、压力、壁位移相对节点差为 1.55e-7、6.59e-8、2.44e-8，未测等精度速度或收敛阶。

计时后扩展弯管生成器与集成脚本。执行 `python3 tests/verify_fsi_volumes.py --executable "$B/eonsim" --mpiexec mpiexec --work "$B/bend-check" --threads 2 --kinds bent-tet-prism bent-mixed-trace`，1/2 rank、原系 AIJ 对旋转平移后的 COO，两个算例通过。变换后场差最大 9.99e-16，外表面积分复核差最大 2.49e-14。四类混合管有 48 个三角形和 24 个非平面四边形界面单元。

`compare_fsi_aligned_nodes.py` 发现同基础网格下各组壁位移相对纯 Tet4 有 7.10% 至 7.21% 差异，追加固定流体与固定实体的分离对照。补充实验首个分区已成功生成，准备程序没有采到非零 RSS，原计时包装提前结束。在不作性能统计的补充脚本中改为校验进程返回值与成功标志，复用已核验的分区，求解核验规则仍调用相同的 `check`。原 54 次正式计时的 RSS 检查和结果保持不变。`study_fsi_volume_wall.py` 新算五个组合均通过。固定三棱柱边界层流体后，2、4、8 层壁的两种离散在界面分别相差 5.24%、4.95%、4.84%。

两层壁在入口后第一个截面集中了 77.7% 的界面位移差平方和。按[附加分辨率脚本](../research/data/fsi-volumes/README.md)新算四个组合，轴向从 80 段加至 160 段后两壁界面位移差为 3.44%，周向从 32 段改至 64 段后为 5.10%。只比较同一流体网格上的两种壁，未据此推断精度优劣。`python tests/test_ci_selection.py` 50 项通过。算法和实测写入[待审草稿](../../website/drafts/conforming-fsi-volume-benchmark.md)。

## 2026-12-19 | FSI 一维初场映射

基线 00a6d87，新增 scripts/fsi_1d 与 tests/test_fsi_1d.py。现有工作树另有并行开发改动，本任务不修改求解内核。初次仅固定外部流量导致旁路方向失真，增加单张面约束后邻面偏差仍在，采用节点阶跃梯度积分控制环路。全 Dirichlet 边缘支撑无法调整散度，在端口归一化前延长零速过渡。针对舍入引起的入口法向误差，只在给定容差内投影副本并同步共享节点。原环境 PyAMG 5.1 与 NumPy 2 不兼容，改用局部 PyAMG 5.4.1。

Python 3.11、NumPy 2.4.6、SciPy 1.16.1、VTK 9.2.6、PyAMG 5.4.1，单进程离线。执行 `python tests/test_fsi_1d.py -v` 7 项通过，Ruff 检查通过。以 scripts 为 PYTHONPATH，使用 `python -m fsi_1d <case.json> --reuse-mesh` 后加 `--reuse-projection` 复用已核查的第一轮结果。两套外部输入的文件回读均通过，净通量绝对值小于 1e-12 mL/s，最大节点弱残差小于 2e-11 mL/s。单元散度仍非零。病例与字段保存在仓库外。没有执行 PETSc、MPI、FSI 时间步、结构预应力或周期验证。

## 2026-12-27 | CUDA-02 单体 Schur 和大网格 FSI

基线 `00a6d8718490079c248eca85e2240fc59910ba73` 加本地 CUDA-01 和本次未提交改动。保留已有 BIPN、PackSolo、Schur P0 试验。使用 PETSc 3.23.7、Release、Open MPI 5.0.8、单线程 OpenBLAS、WSL2 和 RTX 4060 Ti 8 GiB。构建、基准命令和结果见 [CUDA Schur](CUDA_SCHUR.md)。未跑全量、PETSc 3.19.6、多卡或多节点。

### 迁移和故障调查

- PETSc 继续在主机设置 FULL / SELFP、ILU 和 GAMG。设备接管分场、块求解、压力 V 循环和整体选行残差。多进程结构扫掠保留一层限制型 ASM。刚体的全局标量用 Jacobi。CPU 和原 `-eon_gpu` 的默认 PC 路径不变。
- 首次 ILU 读取报 `invalid ILU row`。GDB 的 `catch throw` 没有停到目标。改用 `break __cxa_throw` 和 `bt 14` 定位 `VectorBlock::prepare`，用小矩阵核对 L、逆序 U 和主元倒数。向后寻找行界时会把合法的相邻列误判为下一行主元。现改为按存储顺序读取 U，校验上下三角列序、有限性和非零数量。
- 修复 CUDA 12 的图实例化签名。Nsight Systems 在本次 WSL 环境只提供了运行时调用记录。设备应用改用同流 CUDA 事件，完整进程通过外部驱动计时。
- 全 GAMG 的第二次 `gpu_schur_check` 相对误差升到 `2.03e-4`。GDB 捕获主动抛出的不一致异常。逐层比较矩阵身份、值状态、谱界和 `-ksp_view`，发现复用插值时 Chebyshev 用 GMRES 重估谱界，GAMG 数组仍保留初值。现在读取该次已完成的 Ritz 估计，没有重估时读取 GAMG 对应层。`build/release-cuda/eonsim -case cases/fsi/elastic.yaml -fsi_coo -schur_pc -eon_gpu -eon_gpu_schur -eon_gpu_schur_check -eon_gpu_report -linear_report -nonlinear_true_residual -ksp_type fgmres -ksp_gmres_restart 100 -log_format kv -stop_after 3 -output build/gpu-1227/dev/allmg.vtu` 的六次整体相对误差均小于 `3.80e-16`。
- CPU 构建曾缺少已注册目标，已补构建。无 CUDA 的 CTest 曾收到空字符串参数，改用显式列表。刚体算例用后向 Euler，测试改读 `fluid_force` 和 `body_balance`。隔离构建首次漏提取 `docs/schema`，已从同一基线补齐。
- 百万自由度首系统第 500 次迭代未达到原方程判据。保持 `1e-9 / 1e-13` 的相对和绝对容差，计时各组共同上限设为 1100，求解器默认值不变。首步的两个系统在第 735 和 262 次迭代通过。

### 回归和测量

- `cmake --build build/release-cuda -j 8 --target eonsim verify_gpu_krylov verify_gpu_volume` 和 `ctest --test-dir build/release-cuda -V -R '^gpu_schur_contract$'` 通过。单体流体、全 GAMG、刚体、部分分量约束、单进程和双进程 VMS 的整体预条件相对误差最大 `1.01e-15`，分场相对误差最大 `1.41e-15`，物理解最大绝对差低于 `4.17e-16`。
- `cmake --build build/gpu-1226/cpu -j 8 --target eonsim verify_schur_vector verify_nonlinear_acceptance` 和 `ctest --test-dir build/gpu-1226/cpu -V -R '^(gpu_schur_contract|gpu_solver_contract|nonlinear_acceptance(_mpi)?|schur_vector_mpi[124])$'` 共 7 项通过。
- 首批局部 ILU 的 444,078 自由度试验使用 `--schur --steps 2 --wall-layers 2 --sectors 64 --radial 12 --axial 80 --max-it 1100 --restart 100 --rounds 3 --keep-fields`。9 次均为 541 和 478 次迭代。CPU、主机 Schur、设备 Schur 的整次中位秒数为 526.40、387.08、178.52。设备相对 CPU 的 22 组数组最大绝对差 `6.07e-14`，CPU 时间范围 489.47 到 1205.66 秒。此批早于后加的全 GAMG、刚体和应用期分方向计数，保留在 `build/gpu-1227/evidence-pilot`。装配时间差促使后续增加 CPU 装配配合设备 Schur 的对照。
- 计时外的全场与历史检查器对相同文件给出零误差。截断、长度错、非有限坐标、偏移坐标、错误连接与 ID、错误压强和两种坏流量共九种异常均被拒绝。首个负例提前报偏移错误，已纠正测试对长度错误的预期。
- CUDA 版 `gpu_solver_contract` 也已通过。`python3 tests/verify_gpu_schur.py --cuda --extended --executable build/release-cuda/eonsim --mpiexec mpiexec --work build/gpu-1227/dev/restart-fixed` 通过四进程两步 VMS 和双进程 VMS、块 Jacobi、全 GAMG、刚体。复测的四进程整体相对误差最大 `4.75e-15`。首次续算比较器遗漏文件名中的 `_restart1`，按 `history_stem` 规则修正。双进程 CPU→GPU 与 GPU→CPU 重启前后每步及终态的流体和固体分区均与连续 CPU 同解，最大绝对差分别为 `5.83e-16` 与 `6.81e-16`。
- 无报告和无探针的刚体默认 Schur 通过。单体流体的 `-schur_velocity_block3` 三次对照整体相对误差小于 `5.38e-16`。本地 `build/gpu-1227/run-schur.ps1` 启动弹性示例两步通过。以上多进程使用一张卡。
- 以 `00a6d87` 为底的独立合并补丁排除了既有 BIPN 等无关修改。干净源码用同一套锁定 Release 环境构建，`runtime_mpi` 与 `gpu_schur_contract` 通过。选测清单核对涉及 234 个测试名，未全量运行。原混合工作区另有 3 个 BIPN 测试名不在干净版清单内。
- 弯管小算例 2,954 自由度两步的四种配置均通过。出口面标签、流量、功率、质量残差、电容压力及导数、壁耗散、出口压力共八个附加故障注入均被拒绝。
- 本地 WSL 的 Compute Sanitizer 2025.2.1 改用 Linux 默认临时目录，指定挂载盘 `TMPDIR` 时初始化失败。VMS 和部分分量消元的双域用例 `memcheck` 各为零错误，VMS 的 `synccheck` 为零错误。第一次运行途中修改本地脚本影响了后续行的读取位置，已将未完成部分单独运行。
- VMS 的未过滤 `racecheck` 返回非零，汇总为 308 个错误与 176 个警告，显示的 100 条均在 `cusparse::csrmv_v3_kernel`。此处的 `cusparseSpMV` 使用 `beta=0`。参见 [NVIDIA cuSPARSE 12.9.1 第 6.6.6 节 的工具说明](https://docs.nvidia.com/cuda/archive/12.9.1/cusparse/index.html#cusparsespmv)。独立 `build/gpu-1227/san/spmv-only.cpp` 不加载 PETSc 或 EONSim，11 个稀疏矩阵各 521 行，用整数值 FP64 核对全部输出。`beta=0` 时复现同名内核 21 个报告，零初值配 `beta=1` 为 0 个，22 组输出均逐项等于 CPU。此对照不改变求解器算法。另在 VMS 全步加 GPU 装配，用 `compute-sanitizer --tool racecheck --kernel-name-exclude kns=csrmv_v3_kernel --error-exitcode 86` 只排除该库核，0 错误、0 警告。三类日志分别为 `san/racecheck-vms.log`、`san/spmv-0.log` 与 `san/spmv-1.log`、`san/racecheck-except-csrmv.log`。
- 单进程 `80 × 16 × 112`、两层壁的预条件对照使用 `-stop_after 2 -ksp_monitor -eon_gpu_schur_check` 和下述统一线性设置。`build/gpu-1227/study/million/verified.log` 中四次 Jacobian 的迭代数依次为 735、262、643、287，原方程二范数残差依次为 `3.77234e-12`、`9.60653e-14`、`1.31586e-11`、`9.93271e-14`。整体相对误差最大 `2.44e-15`，分场无穷范数相对误差最大 `4.20e-15`。单次求解的显式设备缓冲为 3,439,778,600 字节，其中预条件器 812,197,148 字节。早期使用通用 SpSV 的同网格 `capture.log` 为 4,458,171,992 字节，减少约 22.8%。首次导出探针表时压力算法名与压力误差同名，已将前者单列为 `pressure_scheme` 并复核全部 1,931 个监控样本。该次开启诊断，未参与性能统计。
- 百万网格正式四轮完成，16 个进程均显式使用相同容差和两遍正交化，Newton 均为 2 + 2，FGMRES 为 997 + 930。四组整次中位时间依次为 1417.80、644.85、440.08、386.76 秒。保持设备装配不变，主机到设备 Schur 的整次比值为 1.4653，线性阶段为 1.6869。每次运行移除 31,699,674,144 字节完整向量往返，设备 PC 设置上传量仍有 2,437,921,656 字节。额外开启探针的设备解与第 1 轮关闭探针的设备解在全部输出中逐项相同。
- 后续按要求接入 [SELL-C-σ](CUDA_SELL.md)。改变设备主矩阵、Schur 矩形耦合块、多重网格乘法及选行残差的存储方式。保持 CPU 参考矩阵、原分场、三角因子与粗层不变。之前已启动的计时使用固定副本，格式对照另用同一份新版二进制。
- `verify_gpu_sell` 的 343 个布局组合均通过两次系数测试，另拒绝 7 个非法输入。Windows MinGW 与 WSL 锁定环境都通过。新增测试后，原隔离清单缺少 `gpu_sell_layout`，重新配置后核实 235 个名称。更新 `release-cuda` 的预设构建目标，加入 `verify_gpu_spmv` 和 `verify_gpu_sell`。
- 新版 CPU 选测 8/8，CUDA 选测 3/3，独立补丁的 `runtime_mpi`、`gpu_sell_layout` 和 `gpu_schur_contract` 3/3。单卡双进程含零行进程的 CG/FGMRES 使用 `C=7, sigma=1`，图不变、仅系数更新和模式变化的上报正确。77 × 41 矩形乘法与选行残差分别比对 PETSc，最大相对无穷范数差 `3.26e-16` 和 `2.66e-16` 以内。CSR 与 SELL 并测的内存和同步检查通过，排除上述 cuSPARSE 库核的竞争检查通过。双进程 VMS 用 `C=16, sigma=57` 通过。
- `--extended --sell` 在单卡 4 进程 VMS 上的预条件相对误差为 `2.64e-15`，解场最大差为 `2.62e-14`。双进程 CPU 到 GPU、GPU 到 CPU 重启、块 Jacobi、全 GAMG 和单轴刚体均通过。PowerShell 包装器成功完成带 SELL 和独立对照的两步演示。
- 小网格 VMS 完整一步同时开启 CUDA 体积分、SELL 矩阵与 GPU Schur，Compute Sanitizer 的 `memcheck`、`synccheck`、`racecheck` 均未过滤任何核，零错误、零警告。CSR 的上述库核报告仍单独保留。
- 从百万自由度网格以 `-ksp_view_mat` 导出两个实际 Jacobian，独立读取 PETSc 二进制行长，最短 9、最长 1,141。默认 SELL 主矩阵槽数 84,240,480，预条件稀疏块 28,425,056。首步稠密对照相对误差不超过 `1.35e-15`，对照 CPU 首步 22 组场和历程的最大绝对差分别为 `1.25e-16`、`1.03e-18`。
- `64 × 12 × 80`、两层壁的 444,078 自由度直管正式四轮 16/16。主矩阵 33,145,983 项。各组两步均为 `541 + 478` 次线性迭代。CPU、主机 PC、设备 PC、CPU 体积分配设备 PC 的整次中位时间分别是 348.36、247.93、159.28、111.85 秒。固定 CUDA 积分后单独迁移预条件整次为 1.557 倍，线性部分为 1.885 倍。四轮主机 PC 均慢于设备 PC。迭代期 PC 完整向量传输从 7,240,247,712 字节变为零。所有场的最大绝对差 `6.07e-14`。
- 实际百万自由度矩阵首轮设备事件试验中，七种切片配置均与 `MatMult` 一致。原实现 `C=32、σ=256` 中位 8.80 ms，同组 CSR 8.51 ms。不把填充减少直接当作加速。随后的算子调优独立进行。试验驱动直接用 PATH 中的 GCC 15 时被 nvcc 拒绝，改回项目的 `-ccbin /usr/bin/g++`（GCC 13），保留编译器版本检查。
- 列偏移方案先离线读取百万矩阵的列跨度。默认布局 32,130 片中 1,918 片须保留完整列号。试验比较原始核、循环展开和每行多 lane 共 25 种，再对候选的列压缩做 18 轮交替。默认参数下一行一线程的压缩版与原版相同求和次序，16/18 轮更快。`C=16` 采用两个半 warp 分摊一行的完整乘法，保留相同的分场残差读取方式。实际应用依据切片跨度分配无损 16 位偏移和 32 位完整列号，并且只在整个块节省字节时启用。列编码和双精度系数分离。
- Windows 与 WSL 各通过 343 组布局、每组两轮数值和 8 个非法输入，包含 65535 与 65536 的边界。新增 `531 × 131072` 矩形混合索引检查。最新版 CUDA 三项选测通过，独立补丁重新选测布局和 Schur 两项通过。双进程 `C=16、σ=57` VMS 的预条件相对差 `7.45e-16` 以内，解最大差 `4.86e-17` 以内。`gpu_solver_contract` 继续覆盖 `C=7、σ=1`。包装脚本两步四次对照均低于 `2.49e-16`。
- 期间工作区又出现其他任务的 FSI 一维初场条目。打包时仅选取共享日志内本节，保留其他条目和原始源码。基线和接手时文件各自的独立副本均检验正向、逆向和最终内容。
- 采用相同输入和 GPU 发布构建，`--extended --sell` 的四进程 VMS、双进程双向重启、块 Jacobi、全 GAMG 和刚体均通过。四进程的预条件相对误差 `5.51e-15`，解场最大差 `6.44e-16`。压缩版 `C=1、256` 与 `σ=1、INT_MAX` 的四组组合及 `C=64、σ=13` 覆盖两张矩形矩阵和数值刷新。
- 压缩版 `C=16、32` 分别用完整 FSI 小网格跑一步，均未排除任何核。两组三类 Compute Sanitizer 检查均为零错误、零警告。额外的混合索引算子测试调用 CSR 参考，竞争检查仅排除此前单独复现的 `csrmv_v3_kernel`，其他检查无过滤。所有原始日志分开保留。
- 压缩版百万自由度首步复核两次原方程和稠密对照。相同排序参数的压缩前后 22 组场逐项一致，CSV 内容逐字节一致。主矩阵列号含描述符 177,484,368 字节，11 个 PC 稀疏块列号 57,060,520 字节。显式设备求解缓冲含 PC 为 3,360,891,108 字节。

## 2026-12-26 | FSI Schur P0

基于 PackSolo CPU 试验快照完成 Schur P0。12 项 CTest、14 组小网格和 15 项批次脚本检查通过。修正计划生成入口并补命令行测试。服务器源码不含并行开发的 CUDA 实现，本地合入时保留已有 CUDA 支持，禁用 GPU 装配与 CPU 直接 VMS 同时启用。

## 2026-12-26 | CUDA-01 可选 GPU 求解、体积分和误差验收

在 `codex/fsi-newton-matnest` 的 `00a6d8718490079c248eca85e2240fc59910ba73` 工作树开发，开始时已有 42 个修改或新增路径，含 BIPN、PackSolo。保留原始副本，单独提取 CUDA 差异。结果未提交，未推送，未发布网站。实现与可复制命令见 [CUDA 计算说明](CUDA_COMPUTE.md)。以下 `b` 指仓库根目录下的 `build/gpu-1226`。

### 关键排查

1. 空 `CUDA_VISIBLE_DEVICES` 和 `-1` 在此 WSL 驱动触发初始化崩溃。独立 `count.cpp` 仅调用设备计数即可复现，用 `gdb --batch -ex run -ex bt` 定位到驱动初始化。两种掩码在进入运行时前集体拒绝。保留 `count.gdb.log`、`count-minus.gdb.log`。
2. 521 行双进程 CG 出现非正曲率。检查本地/远列顺序与 memcheck 后，用 `one-entry.cpp` 隔离 cuSPARSE。在 260、261、521 行仅末行含 1 个非零元的试验中，`CSR_ALG2` 配合 `beta=1` 得到 2，预期 5，同环境 `ALG1` 得到 5。保留 `one-entry.log`。自有块改用 `beta=0`，远列单独在非空行累加。空分区的值刷新测试用 `MatScale`，因为 `MatShift` 可能重建空对角块。
3. 查看 `build.ninja` 发现单文件 CUDA 宏覆盖已有的 AVX2 VMS 宏。改为 `APPEND PROPERTY COMPILE_DEFINITIONS`，确认两个宏同时保留。两个 Hex8 的小网格可能全部归给一个 rank，导致通信量断言测不到共享行。改用 3×2×1 的混合边界网格，另保留显式空分区探针。曲网格测试首次把直网格的坐标映射用于输出读取，传入对应几何模式后独立验证通过。
4. 显式 Hex Jacobi 原先仍生成 Q1 预条件矩阵。先解析选项再决定是否装配，以日志和测试验证 Jacobi 的粗矩阵与插值非零元均为零。FSI 批次区分填入、传输和可读状态，提交异常先同步，失败批次不交还旧值。
5. 主机 PC 返回状态必须在零空间投影前达成一致，否则单个 rank 的回调错误会让其他 rank 进入投影。分离 `PCApply` 和 `KSP_RemoveNullSpace`，增加奇异 Laplacian 的故障注入。双进程与四进程均通过错误设备、`PC_SUBPC_ERROR` 与 `PETSC_ERR_USER` 测试，探针内预期的错误输出后有 `gpu_rank_failures ... pc_error=ok`。
6. 小规模基准首次用外部 `awk` 从 CRLF 算例抽取文件名，路径带回车，程序明确拒绝打开。改为直接传 `--mesh cases/poisson/cube.msh`，并在基准脚本启动前检查文件。高阶和 FSI 网格在各自新建的实验目录生成。

### 实测

WSL2 Ubuntu 24.04，RTX 4060 Ti 8 GiB 一张，CUDA 12.9.86，GCC 15.3 和 NVCC host GCC 13.3，Release，锁定 PETSc 3.23.7 实双精度与 Open MPI 5.0.8。OMP、OpenBLAS、MKL 每进程各限 1 线程。

- `cmake --preset release-cuda`（前缀、编译器和架构见使用说明），`cmake --build --preset release-cuda --parallel 8`，`ctest --preset release-cuda -V`。实卡契约通过，见 `$b/gpu-final.test.log`。另编译 `verify_runtime` 后用 `ctest --test-dir build/release-cuda -V -R '^runtime_mpi$'` 验证双进程 ABI。PowerShell 经本地 WSL 启动器实跑泊松、Q3 与 3 步弹性 FSI，均写出结果。
- `ctest --test-dir "$b/cpu" --output-on-failure -R '^(fsi_element_jacobian|fluid_element_jacobian|fsi_metric_stabilization|fsi_coo_verification|elastic_fsi_verification|poisson_parallel|scalar_time_series|stokes2d_verification|scalar_hex_verification|gpu_solver_contract|linear_lifetime(_mpi)?|nonlinear_acceptance(_mpi)?|bipn_product_mpi[12])$'` 选测 16/16，通过后只补选了受选项处理和 Hex 粗层修改影响的项目。见 `$b/cpu-final.log`、`$b/cpu-options.log` 和 `$b/hex/cpu-pc-check.log`。`ldd` 确认 CPU 可执行文件无 cuBLAS、cuSPARSE 和 cudart 依赖。
- `mpiexec -n 4 build/release-cuda/verify_gpu_krylov -eon_gpu` 通过。`mpiexec -n 2 compute-sanitizer --tool memcheck --error-exitcode 86 build/release-cuda/verify_gpu_krylov -eon_gpu` 和单进程 `verify_gpu_volume` 内存检查为 0 错误。Q3 小算例另做 memcheck、racecheck、synccheck，0 错误、0 竞争。见 `$b/fault-probe4.log`、`$b/fault-mpi-memcheck.log`、`$b/final-volume-memcheck.log`、`$b/hex/guard-*.log`。
- 对 `00a6d87` 提取不含原 BIPN/PackSolo 修改的副本，独立构建 GPU 并核对 233 个 CTest 名称与选测清单一致。混合工作树额外 3 个既有 `bipn_product_mpi1/2/4` 用例尚未登记在其原清单，未替其他任务改变映射。核对清单没有运行这些全部测试。
- 泊松与 Q3 基准以独立 CPU 和 CUDA 程序进行 3 组交替比较。FSI 大管道初测发现 CPU 默认 FGMRES 和 CUDA 使用不同正交化。`-ksp_view` 验证 PETSc 默认一次，`-ksp_gmres_cgs_refinement_type refine_always` 改为两次。另用统一的两遍正交化运行同一 VMS 网格，保存各步迭代和真实残差检查数。原始摘要目录为 `$b/perf/final72`、`$b/perf/hex16`、`$b/perf/tube24`、`$b/perf/tube48`、`$b/perf/cgs2-mini`、`$b/perf/cgs2-large`。

- 扩展后 `ctest --preset release-cuda -V` 通过双向续算。CPU 写出第 1 步后改用 GPU 到第 3 步最大差 2.48e-12，反向为 2.75e-14。见 `$b/gpu-restart.test.log`。另用 `mpiexec -n 4`、`cases/fsi/elastic.yaml`、同一四分区及 `-fsi_coo -stop_after 3` 比较 CPU 与 `-eon_gpu -fsi_gpu_assembly -fsi_overlap`，最大场差 2.47e-12。`$b/elastic4/compare.log` 记录四进程 24 条 GPU 求解事件。`$b/cli-final.log` 另确认 `-fsi_coo false`、显式设备 0、隐藏设备后的默认 CPU 路径和三个基准脚本模式。
- `python3 benchmarks/solvers/benchmark_gpu_fsi.py --cpu "$b/cpu/eonsim" --gpu build/release-cuda/eonsim --work "$b/perf/cgs2-large" --sectors 48 --radial 8 --axial 40 --rounds 4`，每组均为 201+188 次线性迭代。四种配置的整次进程中位数为 41.57、48.88、28.81、25.40 秒，三种 GPU 配置相对 CPU 的最大场差为 1.67e-15。归档 [38 次 FSI](../research/data/cuda-2026-12-26/fsi.csv)与 [14 次标量](../research/data/cuda-2026-12-26/scalar.csv)进程级读数。

未运行项目全量、旧 PETSc 兼容矩阵、多卡、多节点或临床模型长时间窗。保留[技术草稿](../../website/drafts/cuda-krylov-fsi-hex.md)供审阅。

## 2026-12-26 | FSI-PackSolo

基于 00a6d87 及保留的 BIPN 工作树。WSL Release、PETSc 3.23.7。批次目录执行 bash local.sh rebuild 的 12 项 CTest 通过，含 MPI 1/2/4 秩测试。bash smoke.sh smoke2 完成双进程小网格 40 组独立 9 步，末态各字段最大相对 L2 差 1.51e-7 以内。bash screen.sh screen1 选测 7 组 5 步通过。Python 单测 56 通过、1 跳过。目标机 11 项脚本测试通过。小算例中行和集总全部截断到原值，增加节点实际覆盖率。原生 MatNest 另行应用 H 与 B，拒绝不一致的缺陷修正。批次总步数替换误及预检摘要，首次预检在提交前停止。核对历史资产与现有清单相同，恢复摘要并新增按文件校验。 两种大网格结论待单次 Slurm 批次 fsi-pack-00a6d87-1226 的最终归档。

## 2026-12-25 | FSI-BIPN

基于 00a6d87 的开发工作区。WSL Release、PETSc 3.23.7、OpenMP，bash local.sh rebuild 的 CTest 12/12。bash smoke.sh smoke2 两套参数各 17 组，双进程小网格独立 9 步均通过。Python 53 项通过、1 项跳过。修复了测试双向标签恢复和零余弦重启，另加 5 组筛选路径复验。目标主机通过脚本测试 8 项。 大网格结论待单次 Slurm 批次 fsi-bipn-00a6d87-1225 汇总。

## 2026-12-26 | 跨算例求解器配置与回归

在 5404665 的 PackSolo 工作树开发，保留另一工作树的 BIPN 修改。编译时修正 refresh 名称冲突及旧调用的默认容差来源。旧 Compact 合成测试未提供物理字段名，补齐名称并增加打乱分块与句柄顺序的测试。局部验证脚本曾在参考解生成前读取历史目录，改在独立临时目录使用同批参考解。

PETSc 3.23.7 Release 的相关 CTest 共 13 项通过，涵盖 portable_solver、portable_profiles、scalar3d_element、scalar_p2_verification、pc_plan 和 adaptive_pc 各 1/2/4 rank、fsi_element_jacobian、arnoldi_simd、nest_simd。后续物理角色增量复验 12 项通过，配置测试扩至 8 项后再验通过。fsi_server Python 49 通过、1 跳过。双进程小网格专用验证中，常规 Opt / PackSolo / Ritz / Strong / Joint / Full 通过，Krylov 总数 255 / 255 / 255 / 248 / 255 / 256。改用 1e-10 和 1e-13 并改变 EW、Ritz 间隔、低秩能量及刷新条件后，Opt / PackSolo / Ritz / EW / Joint 通过，迭代数 275 / 275 / 274 / 275 / 277。

[跨算例结果](../../benchmarks/portable/validation.csv)按同批空配置对照。单进程固体 recycle 配对退化触发阈值，保留结果并在相同门槛下复测七轮。无实际投影时禁止入选。未运行服务器长时程、独立历史版本全场对照或全量 CI。

## 2026-12-25 | P0 装配与三角求解分线程

独立目录 `fsi-p0-split-7951cd7-1225`。本地 Release 选测 6 项、Python 50 项（其中历史报表交互用 Windows Node 补测）与双进程 26 组小算例通过。一组小算例出现 MPI 诊断日志交错，逐秩分流后重跑通过。Slurm 2574–2577 一次提交，验收 15,730 步、40,937 次线性校正，未放宽末次检查。峰值 RSS 取三轮最大值，34 万最快组合 6.243 GiB，257 万最快组合 33.973 GiB。并行物理验算每组 15 进程。逐项复核了运行配置哈希和汇总统计。

## 2026-12-25 | Compact H4 与并行验算

基于 7951cd7 及已有本地改动。保留 MatNest 使用的原乘法入口。WSL Release 下通过 1/2/4 进程 PC、FSI 单元 Jacobian、Arnoldi 和 Nest SIMD 选测。双进程 3,360 单元小网格测试覆盖 25 组、225 步，实际融合 3,438 次，完整报告和串行验算逐项相同。采用独立 Slurm 批次，未改生产求解默认值。

Slurm 2570–2573 一次性提交并全部正常退出。17 组筛选、12 组分项和 51 组正式计算共 10,645 步，每组用 15 个进程进行物理验算。没有放宽末次校正。257 万单元 64×2 上 Core 相比已有 Opt 的装配中位耗时由 113.889 降为 111.595 秒，线性求解由 235.768 增为 240.754 秒，结构三角求解由 57.726 增为 61.827 秒。仅调整 ALE 参数的组比 Core 多 1,029 次 Krylov 迭代，保留原配置。数据目录为 `fsi-p0-7951cd7-1225/report/`。

## 2026-12-24 | AVX-512F / AVX2 双进程验证

`7951cd7` 加本地 M5/N4 和 SIMD 改动。首次新增选测规则使拆分模块和原模块的覆盖不一致，调整为同一组代数测试后 `python tests/test_ci_selection.py` 50 项通过。原生 Windows CMake 以 −1073740791 退出。默认 WSL 在 i9-12900K 上的独立 CMake 检查选择 AVX2，PORTABLE 和 AVX2 Arnoldi 通过，AVX512 只编译，非法值被拒绝。

在独立目录用 GCC 14.3 和同一 PETSc 3.23.7 执行 `bash build.sh AUTO` 与 `bash build.sh AVX2`。新增 nest_simd 后旧 Makefile 找不到目标，显式执行 `cmake -S EONSim-new -B EONSim-new/build/$isa` 后重新构建专项测试。两版的流体、结构、Arnoldi、M5 单测均通过。执行 `python3 bench.py` 与 `python verify.py runs`。弹性 FSI，MPI 2，每进程单线程，40 次正式运行全部成功；相对直接解最大绝对差 5.64e-12。原始归档 results.tgz 的 SHA-256 为 1d39212256aad7dc8f2dd338040a8f3f82e122f8d9b2a726fd85ecd81004e820。未测多节点或全量回归。见[报告草稿](../../website/drafts/fsi-simd-isa.md)。

## 2026-12-24 | 下三角远端索引与 N4

按叶块发现远程列时，顺序不同于 MPI 按所有者分组的接收顺序。原先忽略了 FixedExchange 返回的置换。加入逆序双所有者测试和系数刷新复测。四秩 9 步小算例，M5N4 修复前后 Krylov 次数为 382 和 282，M5N9R5 为 390 和 289。两组均与关闭融合对照一致。首轮本地解析误把 PointData/velocity 当作两个键，已纠正并重放所有本地验收。服务器另行验证收敛与性能，未修改生产默认参数。

## 2026-12-23 | M5 原生分块实现与对照

基于 7951cd7 本地开发。以直接四场扫描替代 M5 对整体矩阵行的依赖。pp 对角块的单独阈值、隔离构建缺失的运动算例均已处理。3,360 单元 RCR 使用倍率 0.04 时 AIJ 和 M5 均耗尽线性预算，增大预算未解决。改为倍率 1，恢复 90 重启与 320 上限，保持残差门槛。最终 17 项 CTest、36 项 Python 测试、32 组 360 单元与 18 组 3,360 单元测试通过求解器验收。见[四场 MatNest 开发记录](../../website/drafts/fsi-matnest-m5.md)。

## 2026-12-23 | 原生分块装配与独立子块刷新

基于 7951cd7 开发。远端重复 COO 项需要使用所有者约束标记，压力探测另存快照以保护保留期的旧矩阵。独立更新从叶块读取，M4 延后整体 AIJ 写入。禁用自适应 PC 时先前的跨刷新保留选项触发配置保护，移除后 3 组均通过。另有 18 组 9 步 RCR 对照，末场各物理分量最大相对 L2 为 9.26e-10。PETSc 3.23.7 Release 的 11 项 CTest 和 36 项 Python 测试通过。见[原生分块开发记录](../../website/drafts/fsi-native-matnest.md)。

## 2026-12-23 | H4 提前返回与嵌套矩阵诊断

将 EW 更新移到预测分支前，原始 AIJ 独立复核残差。PETSc 3.23.7 的 Nest 不支持 MatGetInfo，改从子块读取。小通道压力 AMG 耗尽迭代预算，局部 LU 验证了三种路径。11 项 Release CTest 和 36 项 Python 测试通过。见[开发记录](../../website/drafts/fsi-newton-matnest.md)。

## 2026-12-22 | 固体求解数值审查修复

基于 `85c47ee`，先修复四个高优先级问题。原弧长法在 E=10⁸ Pa、牵引 −10⁶ Pa 的线弹性立方体上只接受 4 步，单改结构场 residual_scale 仍失败。初始切线平衡后再用预测点误差设基准会受舍入限制。`e3d9a3f` 为校正器、线搜索、载荷列和 Jv 统一力尺度，反力恢复为 N，并通过共享节点和分布式约束行空间检查每个连通体。仅约束左侧 x 分量时原首步 λ 在 1、2 进程分别为 0.66026 和 0.06175，现均报告秩 3/6。充分支撑后均为 0.699403314。`6bc2a0f` 保留原始位移梯度并用主子式计算近旋转能量。`aac93c9` 更正了测试中重复舍入 H 的参考路径，以及传给 subprocess 的整型进程数。首次两项回归失败后均已通过。

其余六项中，`894b486` 从 Tet4 梯度及方向导数中去掉公共平移，保持质量项，并合并 HO 门函数指数。`0067a46` 在节点计算相对载荷原点的仿射面力，拒绝标签与内置牵引混用、velocity 别名和固体时变流体字段。`1f4b092` 将事件容差改为局部时间尺度并校验恢复历史。只采用几十个机器精度会在近邻事件留下约 10⁻¹⁴ s 的残步，旧求解器实测线搜索失败。因此另按名义步长与已走时间的较小值留出 8192ε 的近邻容差。`891bf7c` 增加支座速度及 BDF2 前一时刻速度核验。

PETSc 3.23.7、GCC 15.3、Open MPI 5.0.8，Release，最多本地 4 进程。在 `0067a46` 对应源码上分组执行以下命令，8+16 项通过。支座速度补充后在 `891bf7c` 复测最后一组 4 项，通过。测试过程文件位于 build/release 下相应测试目录，故障注入只改写新建的 HDF5 副本。

```bash
ctest --test-dir build/release --output-on-failure -R '^(time_integration|solid_element_jacobian|hyperelastic_element_jacobian|hex_solid_element_jacobian|solid_time_verification|solid_alpha_verification|generic_solid_verification|solid_verification)$'
ctest --test-dir build/release --output-on-failure -R '^(case_schema|checkpoint_publication(_mpi)?|hyperelastic_verification|elastic_fsi_verification|monolithic_fsi_solid_status_mpi[24]|generic_fluid_verification|tagged_fluid_verification|hex_mechanics_verification|hex_boundary_verification|regions_verification|time_retry_verification|fluid_time_verification|ale_time_verification|fsi_time_verification)$'
ctest --test-dir build/release --output-on-failure -R '^(solid_time_verification|solid_alpha_verification|hex_mechanics_verification|regions_verification)$'
python3 tests/verify_case_schema.py --exe "$PWD/build/release/eonsim" --mpiexec "$(command -v mpiexec)" --work-parent build/release/schema-audit --qualify-jsonschema
```

独立 Schema 检查使用带 jsonschema 的解释器和独立输出目录，66 条记录、79 次命令通过。审查复现包在仓库外。对 `0067a46` 执行 `python3 repro/sweep.py "$exe" scan`，45 组全部通过，其中 30 组弧长均接受 6 步且无缩步。对 `891bf7c` 执行 `python3 repro/run.py --exe "$exe" --out final --corrupt-copy`，43 次正常成功，10 次按预期拒绝，含 4 个损坏副本。延时重启和连续运行在 t=0.02 总能量均为 0.004385985024143137。未做全仓或多节点性能验证。见[推导与可复跑的仓库测试](../../website/drafts/solid-numerical-invariants.md)。

## 2026-12-23 | 约束后按块执行矩阵乘法

[PR #224](https://github.com/saitoasukakawaii/EONSim-new/pull/224) 基于 `25b72f88`。首版 `aad306af` 在 `src/algebra/linear/block_operator.cpp` 接入 PETSc BAIJ、显式 VBR 存储和 PetscSF。`src/algebra/nonlinear/snes_callbacks.cpp` 先完成原装配与约束，再刷新求解算子。物理场、装配回调和预条件矩阵的编号不变。测试与实现见 [0003114f](https://github.com/saitoasukakawaii/EONSim-new/tree/0003114f576ff3c7d2dfeafb7860df97e52ba9af)。

[首轮 Release](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/51230479806) 编译成功，202 项中 200 项通过。`block_operators_mpi1` 与 `block_operators_mpi2` 在故意扩展 AIJ 参考矩阵时失败，报错位置分别为 (1,8) 和 (1,20)。堆栈指向 `MatSetValue(src.get(),...)`。首次组装已压紧预分配，参考矩阵禁止为新位置重新分配。仅在该测试的参考矩阵上显式允许结构增长，并让两个格式分别触发新增列，保留生产装配检查和原容差。补入单向 halo、OuterSpMV 同源对照、三维拉伸、旋转通道和双域 Neo-Hookean FSI 验证。

本地使用 GCC 14.2.0，环境中没有 PETSc。运行以下命令，优化与 ASan/UBSan 两种构建各通过 600 组局部矩阵，三个选测规则检查通过。当前沙箱下 LeakSanitizer 无法在跟踪进程内运行，关闭泄漏检测后重跑，未验证内存泄漏。

```bash
g++ -std=c++17 -O3 -DNDEBUG -Wall -Wextra -Werror -pedantic -Iinclude tests/verify_block_rows.cpp -o ../verify_block_rows && ../verify_block_rows
g++ -std=c++17 -O2 -Wall -Wextra -fsanitize=undefined,address -fno-omit-frame-pointer -Iinclude tests/verify_block_rows.cpp -o ../verify_block_rows_san
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 ../verify_block_rows_san
python3 -B tests/test_ci_selection.py SelectionTests.test_extracted_modules_keep_their_original_coverage SelectionTests.test_existing_production_paths_have_mappings SelectionTests.test_unknown_never_falls_back_to_all
```

[PETSc 3.23.7 Release 选测](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/51233301974) 202 项通过，0 失败，0 跳过。云端在锁定环境运行 `scripts/cloud/run.sh '3.23.7' 'release' explicit .cloud build/ci/plan.json`。GitHub 合并测试提交 `8fe580dc` 的 CTest 日志路径为 `build/cloud-3.23.7-release/evidence/ctest.log`，增量证据检查也已通过。新增算子的 MPI 对照为 1 和 2 个进程，三项物理场扩展均为 2 个进程。选择变块边界和刷新零系数是可复用的实现细节，已整理[草稿](../../website/drafts/bsr-vbr-operators.md)。未运行旧版 PETSc、Debug、GPU 或多节点计时。涉及 `scripts/cloud/selection.json`，须人工审查。

## 2026-12-26 | 瓣叶中面穿流和游离缘间隙通量

基线 54491be。[571d829](https://github.com/saitoasukakawaii/EONSim-new/commit/571d829589cb54b630b3ce66db675f64cf2b0be6) 和 [c4617bc](https://github.com/saitoasukakawaii/EONSim-new/commit/c4617bc4cf52a68409513193d69173a9e8226a17) 更新牵引、切线、诊断及并行积分。[7203971](https://github.com/saitoasukakawaii/EONSim-new/commit/72039713c8f48f5c303351a09e5482a83d3a17e9) 增加独立离线核验。Linux 单机 GCC 14.2、Open MPI 5.0.7、PETSc 3.23.7、LP64 Release 增量构建，`ctest --test-dir build/valve -j4 -R '^verify_valve_' --output-on-failure` [9/9 通过](../research/data/valve/moments/release.log)，含 1/2/4 进程。另核验 480 帧及补面细分。命令与结果见 [VALVE.md](VALVE.md)。复用 01c7f11 的旧时间步及周向分区扫描，本次未重跑整套历史扫描。未运行全量、Debug、3.19.6 或多节点测试。

初次并发启动多个 MPI 作业时出现异常退出和停滞，未定位到单一原因。每个作业隔离 TMPDIR 和 Open MPI 共享内存目录后完成复算。个别启动器将 `--check-jacobian` 的标准错误写在 CSV 标题前，已核对帧号、数值和独立重积分，归档使用标题完整的数据。高罚系数下曾因近共面交片覆盖检查中止，改为公共平面裁剪后原工况通过，未放宽容差。P1 硬约束首周期失去接触，保留对照数据，不用它评价密封。

## 2026-12-26 | 瓣膜分布式求解与穿流复核

基线 547c0cb，当前数值源码 [01c7f11](https://github.com/saitoasukakawaii/EONSim-new/commit/01c7f117743d4fb699b7ea9cc1f0998d16b80a1e)。在 PR #229 的原分支继续。实际运行的 [Release 构建、选测与算例命令](VALVE.md) 使用 GCC 14.2、Open MPI 5.0.7、PETSc 3.23.7 实双精度与系统 LP64 BLAS/LAPACK。CMake 增量构建后运行 `ctest --test-dir build/valve -j4 -R '^verify_valve_' --output-on-failure`，单机 9/9 通过，见[原始数值输出](../research/data/valve/distributed/release.log)。未执行全量、Debug、3.19.6 或跨节点验证。远端检查状态以 PR 最新提交为准。

- 独立铰链忽略同面不同边的弯曲交叉项。改用面曲率张量后，24×12 悬臂板同向误差从 25.51% 降到 0.04527%，交替和镜像网格一并纳入验收。
- 单纯压低板面净流仍留下端口流。完整封板对动量及 PSPG 同时加入压力修正，120 mmHg 无滑移静板端口绝对峰值 9.53e-10 mL/s。运动瓣叶没有全域分隔面。固定采样点上的乘子残量误导了第一次判断，按实际 Tri3–Tet4 交片重新积分后发现净穿流达 1.32e-4。让求解器也按交片积分，四进程 [96 帧独立复算](../research/data/valve/distributed/audit.csv) 净穿流峰值降到 4.21e-11。三对接触时绝对穿流仍有 0.001708。法向增广从 300 提高到 3000 后降至 0.000622，瓣尖峰值同时变化约 5.21%，故保留 300。
- 步长减半会同时改变 VMS 参数。新版保留 BDF2，跟随子步与固定尺度时的峰值变化分别为 12.29% 和 0.80%。固定尺度、改用 BE 为 2.93%。另测真实回滚，公共时刻逐节点差为零。
- 初期并行线性求解的估计残量不能保证真残量。FGMRES 加正交化修正，并显式检查、按需校正缺陷。动态接触与交片会改稀疏图，复用 COO 位置并清零失活贡献。CSV 输出不收集全场。壳与接触从单进程装配改为分配各项，并归并全局能量、穿透、安全步长和接触对集合。1、2、4 进程 458 自由度 48 步与稠密参考最大归一化差 5.08e-13 以内，866 自由度 96 步的 24 个 VTK 文件之间节点最大绝对差 1.28e-12。并发启动时一次临时会话目录冲突，隔离 MPI 临时目录后完整重跑成功。

## 2026-12-26 | 弹性主动脉根部与浸入式瓣叶

算例代码 [5335fb3](https://github.com/saitoasukakawaii/EONSim-new/commit/5335fb374d90cdae5385b5dfb407a1a231b9a04f)。本地 GCC 14.2、C++17、单进程，独立编译相关源文件。未在此环境配置完整 PETSc 工具链。测试命令及可复用数据见 [VALVE](VALVE.md)。

- `g++ -O2 -std=c++17 -Wall -Wextra -Iinclude src/physics/valve/shell.cpp tests/valve/shell.cpp -o shell && ./shell` 对应薄壳测试使用额外的 `-DNDEBUG -Wpedantic`。圆柱约束悬臂的 8、24 段相对误差分别为 0.00444 和 0.000453。早期单排且自由侧边的壳随单元长宽比变化，误差未收敛。梁解析式对照仅验证约束后的圆柱弯曲。另以二维板网格验证独立自由侧边，24×12 交替和同向剖分的最大端挠度误差分别为 0.202% 和 25.51%，保留取向偏差对照。
- 以 `immersed` 替换薄壳文件名构建界面测试。两种导数误差分别为 5.68e-11 和 3.02e-11。独立接口测试沿用已验证源码。装配相关单元后，使用系统 LP64 LAPACK 运行 [压合与卸载](../research/data/valve/dry.log)、[接触](../research/data/valve/contact.log)、[静止及运动封板](../research/data/valve/seal.log)和[全系统测试](../research/data/valve/coupled.log)。较大干态压力 0.025 的双瓣探索曾在线搜索失败，回归明确限于 0.01。移动板给定速度跨层，末步流量 237.18 mL/s，对照为 240。
- 对原 6 分区根部执行共享面邻接检查能复现重叠。主因是环向首尾壁层对角线选择导致棱柱翻折。重排之前检查符号，修复后 11 个周向分区均通过。先前正弦压力在一周期末未完全释放，采用双谐波压差并保留压力偏置参数。零偏置下刚壁三瓣第二周期可能不再接触。两周期对照显式使用偏置 0.05。
- 五种动态算例用同一源码的 OpenBLAS LP64 运行，动态批量检查本地以 `-Ddgesv_=scipy_dgesv_` 指向运行环境的 OpenBLAS 符号。静态验证和六分区耦合另使用系统 LAPACK。三瓣在 96 步内有一次缩步，记录末子步时间并同时输出瞬时通量及体积差商。该测试未覆盖极薄膜或分布式预条件。5335fb3 新增运动中面有符号与绝对穿流。复算七组共 720 个名义步，原 23 列与 d0c807e 一致。VTK 9.3.1 回读三档步长 14 组体网格和瓣叶帧，时刻、分区、尖点坐标与 CSV 一致。

## 2026-12-26 | 结构拓扑优化与跨分区方向导数

基线 `0afe92d`，固体接口 `b965dcc`，滤波及 OC `c6ecef9`，驱动和算例 `0984ab5`，独立复算 `5fcbb81`。GCC 14.2、Open MPI 5.0.7、PETSc 3.22.5 实双精度，Release -O2，单线程。仓库指定的 3.23.7 未在本地运行。

- `cmake --build build --target eonsim topopt_density topopt_halo -j 3`。用 `ctest --test-dir build -R '^(topopt_|generic_solid_verification$)' --output-on-failure` 选测，四项新增检查及既有混合固体回归通过。更新验证脚本后另跑 `ctest --test-dir build -V -R '^topopt_verification$'` 通过。单独的 4 进程滤波转置对照通过。
- `build/eonsim -case cases/topopt/cantilever.yaml` 和[双进程命令](../../cases/topopt/README.md)均在第 88 次更新停止，整条柔度历史最大相对差 2.10e-13 以内。串行最大体积分数绝对偏差 1.43e-14 以内。独立中心差分通过，见[推导草稿](../../website/drafts/solid-topology-optimization.md)。
- 初次检查发现验证目标名与源文件名不符，且构建入口与模块的选测集合有差异。统一目标名，补全入口映射并区分静力拓扑优化与标量时程的依赖。补齐稀疏检出缺失的检查文件后，`python3 tests/test_ci_selection.py` 51 项、`python3 tests/test_case_schema.py` 7 项均通过。一次 MPI 启动因共享临时目录已存在而中断，改用独立 TMPDIR 和 PRTE_MCA_prte_tmpdir_base 后通过。

## 2026-12-26 | 三维热弹性与绝热反馈

基线 `0afe92d`。单元核 `ef149c7`，求解与输入输出 `089f298`，非均匀场回归和量纲算例 `59bba32`。用同一网格的四个自由度装配热与力，保留节点反力和定温边界功率。四分量布局原先会进入流体压力基准检查，现显式选择热弹性位移边界路径，只复用分域与刚体约束检查。首编缺少控制台摘要的命名空间，修正后重新链接。增量选测最初发现目标和测试文件名不一致、CMake 触发范围不全，已改为同名验证源文件并补齐映射。

本地 GCC 14.2.0、PETSc 3.22.5 实数双精度 32 位索引、Open MPI 5.0.7、yaml-cpp 0.8.0，Release `-O2 -DNDEBUG`，每进程单线程。以下为从仓库根目录复现的相对路径，构建目录为 `../build`。

```bash
cmake --build ../build --target eonsim verify_thermoelastic_element verify_thermoelastic_config verify_fsi_diagnostics verify_solid_element verify_hyperelastic_element verify_scalar3d_element -j 5
ctest --test-dir ../build -R '^(thermoelastic_.*|solid_verification|generic_solid_verification|fluid_verification|generic_fluid_verification|case_schema|fsi_diagnostics(_mpi)?|solid_element_jacobian|hyperelastic_element_jacobian|scalar3d_element|console_output)$' --output-on-failure -j 3
cmake -S . -B ../build -DEONSIM_VERIFY_LOCKED_RUNTIME=ON
cmake --build ../build --target verify_runtime
ctest --test-dir ../build -R '^runtime_mpi$' -V
ctest --test-dir ../build -R '^thermoelastic_' --output-on-failure
```

- `089f298` 的 14 项选测全过。另开运行时检查后 2 进程 ABI 测试通过，233 项 CTest 清单与增量选测目录一致。扩展到 `59bba32` 后重跑 3 项热弹性测试全过，原有回归未重复执行。增量规则选中的 8 个 Python 脚本用 `python3 tests/test_*.py` 对应的各自文件逐个执行，共 105 项通过。本地未执行锁定的 PETSc 3.23.7、旧版 3.19.6、Debug 或全量数值测试。
- 测试生成的 `thermoelastic_verification/run-*/slab*.vtu` 含非均匀瞬态板的单、双进程结果。独立一维消元、三维直接法和两进程分块 FGMRES 对照通过。另按[算例说明](../../cases/thermoelastic/README.md)运行 4 进程自由升温，末态温度误差不超过 1.3e−12 K，最大位移分量误差小于 3e−13 m。
- 附加试算将自由升温材料改为 E=210 GPa、ν=0.3、α=1.25e−5/K、k=55 W/(m·K)、定应变体积热容 3.8e6 J/(m³·K)、热源 2e6 W/m³。默认未缩放的初始力残量为零，线搜索因力场绝对容差低于舍入量级而失败。以 1e6 N、1e4 W 分别缩放两个场的残量后，1 s 温度 300.5162851668852 K 与解析值一致。全局求解器默认值未改。项目所附 `heated_block.yaml` 显式给出另一套匹配其量级的分场尺度，Hex8 平均轴向应力与 −131.25 MPa 的最大绝对差为 1.69e−6 Pa 以内。

[推导草稿](../../website/drafts/thermoelastic-feedback.md)未发布。未测多节点扩展性。

## 2026-12-26 | 温度与单溶质的三维联立输运

基线 `0afe92d`，计算源码 `51d1b7a`。GCC 14.2、C++17、Release `-O2 -DNDEBUG`、PETSc 3.22.5、Open MPI 5.0.7、每进程一个 OpenMP 线程。复用本地开发依赖，未在本地运行仓库锁定的 PETSc 3.23.7。

初次链接恰逢线性系统接口和 CMake 目标更新，旧对象缺少新构造函数。重新生成并编译依赖后通过。UCX 的 VFS socket 报错混入了 schema 标准输出，关闭本地 VFS 后 JSON 检查通过。系统 mpiexec 处理多程序参数时崩溃，两个 echo 进程也能复现。改用同一 Open MPI 环境的 prterun，通过原始 Poisson 多程序测试。项目默认配置和测试断言保持不变。

在 `362a969` 上使用有量纲系数和相对容差 1e-12，出现 GMRES 递推残差与重新计算残差不一致。单独按行缩放后浓度最大节点误差为 2.35e-9，继续按场缩放后温度误差为 4.80e-9，均未通过 2e-9 门槛。有量纲算例收紧相对容差至 1e-13 后通过。其余算例保留 1e-12。矩阵复用时只缩放新右端，并同时检查两种残差。两进程有量纲算例温度误差 7.53e-11 K，浓度误差 8.07e-13 mol/m³，4 步复用 3 次。FieldSplit 同样通过。

以下为分批执行的 10 个不同 Release CTest 及 59 个 Python 检查，全部通过。算例证据位于构建目录的 `heat-mass3d-verification/run-*/`。

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 UCX_VFS_ENABLE=n HWLOC_COMPONENTS=-linux
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS_RELEASE="-O2 -DNDEBUG" -DBUILD_TESTING=ON -DMPIEXEC_EXECUTABLE=/usr/bin/prterun
cmake --build build --target eonsim verify_heat_mass3d_element verify_scalar3d_element verify_linear_lifetime
ctest --test-dir build --output-on-failure -R '^(heat_mass3d_element|heat_mass3d_verification|linear_lifetime(_mpi)?|scalar3d_element|case_schema|scalar3d_verification|poisson_parallel|poisson_verification|scalar_assembly)$'
python3 -B tests/test_case_schema.py
python3 -B tests/test_ci_selection.py
```

命令假定已提供本机的 PETSc、MPI、HDF5、METIS 和 yaml-cpp 搜索路径。详见[算例](HEAT_MASS_3D.md)与[守恒分析](../../website/drafts/heat-mass-balance.md)。

## 2026-12-26 | 独立流体的强制对流传热

从 `0afe92d` 开始，`d97e007` 加入局部单元，`ffd65f4` 集成独立热求解器，`2c4fc13` 接入二阶时间历史，`19c8f36` 加入热收支，`79b8827` 增加可选集中热容。温度使用流体评价阶段的速度，只有两场均成功才提交。分布式真残量不合格的解进入现有拒步流程。详见[算法与数值对照](../../website/drafts/flow-heat.md)。

本地 GCC 14.2，C++17 Release，PETSc 3.22.5，Open MPI 5.0.7，1、2 进程。最终代码执行下列选测，6 项 CTest、7 项输入结构检查和 50 项选测规则检查通过。三个 YAML 算例另经 Draft 2020-12 校验。仓库锁定的 PETSc 3.23.7 由 PR 工作流另行验证，本地未运行。

```bash
cmake --build build -j5 --target eonsim verify_flow_heat_element verify_linear_lifetime
ctest --test-dir build --output-on-failure -R '^(flow_heat_verification|flow_heat_element|linear_lifetime|linear_lifetime_mpi|fluid_verification|poisson_verification)$' -j4
python3 tests/test_case_schema.py
python3 tests/test_ci_selection.py
```

初次选测发现稀疏检出缺少 Poisson 生成器、工作流文件与入口清单。补齐同一基线后，给 `petsc_runtime.cpp` 和 `linear_system.cpp` 保持相同热测试映射。一次 MPI 启动遇到会话目录重名，改用独立临时目录后正常。HDF5 需要 `-vtu_format hdf5`，在 `19c8f36` 用原生 HDF5 读取加热通道 125 个温度值，范围为 300–304.487008 K。

`79b8827` 的启动算例将一致热容与行和集中对照，最低温度由 299.883722 K 变为 300.000000 K。单进程再设 `time_control: {max_retries: 5}` 和 `-heat_ksp_max_it 6`，第一步被拒，步长从 0.005 s 改为 0.0025 s。与按接受时间序列设置 `time_control.step_sizes` 的直接计算对照，最终温度最大差为 4.55×10⁻¹³ K。该迭代次数与具体环境相关，未将其设为跨平台硬门槛。

## 2026-12-23 | 独立压力更新与完整消元核验

计算源码 d95ad85。两种 WSL Release 构建各通过 9 项选测。66 轮正式生产试验共 15,600 步，真残差验收通过。修复显式 hypre 类型切换、病态共享投影和 CI 头文件映射。8,000 步尝试的内存采样遇到进程退出，父脚本终止后 MPI 仍运行。停止残留启动器并排除该轮和受干扰的确认轮，修正采样及善后，未再复测。见[实验报告](../../website/drafts/fsi-selective-schur.md)和[配置说明](../../benchmarks/kernels/fsi_server/selective_schur.md)。

## 2026-12-22 | 200 步压力漂移与 ALE 复测

在 #213 基线上验证 e7e73a9、d752da3 改动。增量构建因归档时间早于旧对象而复用错误二进制，通过哈希和未消费选项发现，重新构建并重跑受影响的 22 轮短测。WSL Release 的 MPI 与 FSI 8 项选测、13 项 Python 测试通过。服务器有效 77 轮短测、61 轮诊断、63 轮生产。全部 24,800 步和 64,356 次线性修正验收通过。独立构建 c2c0961 和 db6dc7a，在同一节点完成 27 轮 200 步复测。9 项 WSL Release 选测通过，包含 FSI 单元 Jacobian。合入 #222 的独立流体压力校正后，d56c65a 再次通过这 9 项选测和 13 项 Python 测试。最终两套网格各复核 200 步，合计有效长测 153 轮、30,600 步、78,972 次线性修正。见[实验记录](../../website/drafts/fsi-pressure-refresh.md)和[复现说明](../../benchmarks/kernels/fsi_server/README.md)。

## 2026-12-22 | 三维独立流体的五种压力校正方法

从 #215 合入后的 `c2c0961` 新建分支。`957a4c9` 接入 FEM-PISO 和 SIMPLE，`1c5162f` 接入三种投影，`a8c0528` 添加通道、压力规范、重启回归。原 SNES 全耦合仍是默认，原检查点签名不加新字段。五法面向固定网格独立三维流体，瞬态支持 BE 与变步 BDF2。方法、专属参数和验收语义见 [README](../../README.md#速度与压力如何求解)。

### 从失败定位到修正

- 牵引出口、每边八等分、首步 0.05 s 时，未加速的 PISO 在 Tet4 和混合网格的第 12、13 次外迭代出现非正动量对角元。单纯提高迭代上限无效。`7a7fc26` 对压力增量差做重启 Anderson 加速，用同一组系数更新两场，按原方程重新验收。`-fluid_anderson_depth 0` 可复现未加速路径。加速后 PISO 用 16、15 次，SIMPLE 用 20、22 次，四组对照最大节点速度差 1.003e-11 以内，压力差 6.61e-10 以内。
- 正弦压力驱动的均匀加速流中，Chorin 预测用一致质量、投影用集中质量时，BE 时间步由 0.037 s 减到 0.004625 s，速度最大误差由 4.74e-3 增至 7.56e-3。`5869ccc` 在离散压力与最终速度校正中都使用一致质量求解，保留集中近似作为 FGMRES 的压力预条件。Chorin 速度误差降为 6.51e-4 至 1.67e-4，三法四级时间步的速度和压力误差均逐级下降。详见[算法草稿](../../website/drafts/fem-pressure-correction.md)。
- 投影压力求解改用 FGMRES 后，单独指定 PCNONE 仍能解对，原失败测试的前提失效。`321d392` 明确指定 PREONLY 和 PCNONE，确认单位映射冒充校正解时真实残量检查将其拒绝。新增[通道示例](../../cases/fluid/piso.yaml)。`5154235` 补齐混合网格 BDF2 三种投影单进程与双进程对照，包括原始反力，最大节点差 2.23e-15 以内。

### 本地验证

GCC 15.3，PETSc 3.23.7，Open MPI 5.0.8，Release，单机 1/2/4 进程。按改动选择验证，未运行全量、Debug、旧 PETSc、多节点或性能测试。

```bash
cmake --build build/release -j4 --target eonsim verify_nonlinear_acceptance verify_fluid_element verify_hex_fluid_element
ctest --test-dir build/release -R '^(case_schema|console_output|nonlinear_acceptance(_mpi)?|(hex_)?fluid_element_jacobian|fluid_(lu_reuse|pressure_time|stabilization_time|element_report|((time|alpha|coo)_)?verification)|generic_fluid_verification|tagged_fluid_verification|womersley_flow|layout_policy_verification|restart_block_verification)$' -j4 --output-on-failure
python3 -B tests/test_case_schema.py --source-root "$PWD"
ctest --test-dir build/release -R '^(fluid_verification|case_schema)$' -V -j4
ctest --test-dir build/release -R '^(generic_fluid_verification|fluid_verification)$' -j4 -V
./build/release/eonsim -case cases/fluid/piso.yaml -output ../scratch/comparison/documented.vtu
```

`5869ccc` 首轮 18/19，唯一失败为上述 PCNONE 负例。7 项 Python 配置单测通过。`321d392` 复跑 2/2，`5154235` 增补后再跑 2/2，累计 19 个不同 CTest 通过。RIPCS 双进程 BDF2 重启与串行连续解最大压力差 1.78e-15。通道示例入口和出口流量均为 0.078125。通过替换 `fluid.coupling` 对照六法，其余物理参数相同，末步全耦合、PISO、SIMPLE 压降均约 2.558131，Chorin、IPCS、RIPCS 分别约 2.352095、2.555859、2.593835。该结果依赖网格与步长，不能当作普遍排序。测试产物包括 `build/release/fluid_pressure_time/run-*/summary.json` 以及 CTest 工作目录中的通道日志和 VTU。

## 2026-12-22 | 流体求解审查 01–15

从 `735d6a0` 出发，先交付两项高风险检查及 Prism6 对称求积，再分批修复其余项。`fd94813` 同步主分支 `85c47ee`，保留固体弧长法与流体两侧的记录。以下验证使用 GCC 15.3、Open MPI 5.0.8、PETSc 3.23.7、Release、单机 1/2/4 进程，按测试使用 OpenMP。

| 编号与实现 | 原因、修复和观测 |
| --- | --- |
| 01、02 `915929f` | 仅检查全局存在速度标签，未排除个别域的刚体运动。全压力腔、只固定 z 分量的腔体在原算例中分别只达 0/6、3/6。大原点还会放大仿射舍入裕量。补偿求值、按域尺度限幅并逐域判秩后，原全自然、部分约束、净通量 −1 和角点冲突四例在 1/2 进程的预检及求解均拒绝。保留小数舍入合法例。 |
| 03 `54b7c11` | 原三角形 Duffy 变换对重编号不对称。改用 16 点八阶对称规则，乘以四点轴向规则。上下三角形同步循环两位、双边还原切线，顶高 (0.1,1,1) 时固定 τ 的相对差由 2.7865% 降至 2.23×10⁻¹⁶。独立 48×48×6 积分参考下仍约有 0.523% 切线误差，不能外推全局误差。 |
| 04、05 `bf12493` | 共节点会合并互相抵消流量的腔体，面计数会放过同侧四面体。校验顶点邻域连通和诱导面方向。已制分区可复用验证标志，缺标志时按节点归属补齐邻接。共点、共边、重叠输入失败，合法对侧输入通过。 |
| 06 `ee61463` | 压力零空间投影前校验 P2 物理边迹净通量。两种速度基、1/2 进程拒绝 10⁻¹² 单边外流，同时保留平衡小流量。 |
| 07 `0673595` | 原先按全程终点缩放容差，会吞掉早期事件。按下一目标截断、终点按相邻浮点值归一。10¹⁰ 长时程首步到 10⁻⁵，0.3×3 末事件被接受。 |
| 08、09 `01ac399` | 内置剖面和误差取实际区域黏度，均匀黏度 2 的四种输入流量均为 0.0390625。库入口提前核对报告、预检和相关开关。双进程原来单边打开报告会超时，修正后两边均返回选项不一致。 |
| 10 `b204a1a` | 旧索引可能指向两代分片。先分阶段写入临时目录，确认成功后替换，失败回滚。只读分片和只读索引的故障注入均保留原六个文件。范围为独立流体并行 VTU，未模拟掉电、强杀或并发读取窗口。 |
| 11 `6d670d4` | 补齐非线性 ALE 网格对已接受几何、材料权重及增量的导数。零态网格 x 行列从 0 修正到 −0.2592844964892，中心差分为 −0.2592844964893。回归还检查非零变形的 12 列。 |
| 12 `4ab377a` | 三角形先插值绝对坐标会丢失小坐标差。改在顶点求仿射牵引。平移 0、10¹²、10¹⁵ 后的零牵引压力均为 0。 |
| 13 `9f843d6` | 预检签名原只报告 rank 0。改按 rank 顺序列出各本地签名。仅改变 rank 1 的面编号时，首项相同、第二项不同，磁盘重启格式未改。 |
| 14、15 `8d80c77`、`039653c` | 直接、缓存和批量梯度统一使用节点差，恒速网格扰动的流体行均为零。以 hypot 合成频率，四拓扑黏度 10⁻¹⁷⁰ 与 10¹⁵⁵ 的单元探针均给出正有限 τ，驱动对无效 τ 集体报错。 |

在 `bf12493` 合并后的代码上执行下列命令。两个构建目标组均成功，27 项选测通过，配置单测 6 项通过。`99e04fd` 仅新增声明阶次的三角形重心矩验证，最后两条命令另通过 1 项，未重跑无关测试。独立高阶求积和原始失败输入为本轮审查对照，仓库回归用解析压力二次型及重编号、有限差分、错误码与字段值复核。

```bash
cmake --build build/release --target eonsim verify_fsi_element verify_fsi_diagnostics verify_time_integration verify_hex_fluid_element verify_checkpoint verify_fluid_element verify_stokes2d_element -j4
cmake --build build/release -j4 --target verify_boundary_geometry verify_stokes2d_layout
ctest --test-dir build/release -j4 --output-on-failure -R '^((generic_|tagged_|hex_)?fluid_.*|fsi_element_jacobian|fsi_diagnostics(_mpi)?|stokes2d_.*|checkpoint_publication(_mpi)?|case_schema|time_integration|console_output|regions_verification|solid_verification|boundary_geometry|time_retry_verification)$'
python3 tests/test_case_schema.py --source-root "$PWD"
cmake --build build/release --target verify_quadrature -j4
ctest --test-dir build/release -R '^quadrature_moments$' --output-on-failure
```

补充验证。远端 `e171376` 在选择测试时发现新增拓扑声明头和两个辅助测试模块没有路径映射，Release 尚未执行。`6bb6cd7` 把拓扑声明放回网格导入接口，把旧分区的 MPI 补验放到流体层，将两个测试函数并入 `tests/verify_tagged_fluid.py`。未改选测规则或断言。以下命令成功，生成 155 项候选计划，8 个 Python 检查脚本通过，针对受影响路径实际运行的 7 项 CTest 均通过。和上轮合计 31 个不同 CTest。候选计划数量不代表已运行数量。

```bash
python3 scripts/cloud/selection.py --offline --base origin/main --output ../scratch/review-plan.json
cmake --build build/release --target eonsim verify_fsi_diagnostics -j4
ctest --test-dir build/release -j4 -R '^(tagged_fluid_verification|fsi_diagnostics_mpi|generic_fluid_verification|fluid_verification|mesh_import_verification|domains_verification|poisson_parallel)$' --output-on-failure
```

未运行全量、Debug、历史兼容锁或多节点性能测试。正式 PR 状态以远端最新提交的检查为准。

## 2026-12-22 | 三维固体球面弧长法

基线为 #218 的 `f0aba67`。`9751ec7` 将静力载荷因子加入分布式未知量，按节点均方根度量建立球面约束。`ed01100` 修正起步和弧长场验收，发布 CSV 并验证缩弧及指定位移。`87fb821` 验证峰后应力、最小体积比与 HGO 解。[算法推导与边界](../../website/drafts/solid-arc-length.md)及[用户入口](../../README.md#静力弧长法)。

将示例 E 和名义牵引同乘 10⁶，原起步切线在 15 次迭代内失败。初始载荷增量为零时，结构场的初始残量恰为零，导致只剩绝对容差。改为单位载荷增量、零自由位移起步后通过，末态 λ 为 0.412551175849。放宽全局绝对容差至 1e−4 且禁用重试时，原后验半径门槛会拒绝已被 Newton 接受的点。给无量纲弧长残量单独设定场容差并去除重复门槛后，首步保持原半径通过。

沿用 PETSc 3.23.7、GCC 15.3、Open MPI 5.0.8 Release。分批执行以下命令。8 项不同的 CTest 通过，最多本地 4 进程。后续弧长调整重跑 solid_verification，通过。另有 6 项 Python 测试通过。独立 Draft 2020-12 分类与原生检查通过，61 条记录、74 次命令，使用带 jsonschema 的解释器。

```bash
cmake --build --preset release --target eonsim -j4
ctest --preset release -R '^(solid_verification|case_schema|generic_solid_verification|regions_verification|hyperelastic_verification|solid_time_verification|solid_alpha_verification|hex_mechanics_verification)$' -V
ctest --preset release -R '^solid_verification$' -V
python3 tests/test_case_schema.py
python3 tests/verify_case_schema.py --exe "$PWD"/build/release/eonsim --mpiexec "$CONDA_PREFIX"/bin/mpiexec --work-parent "$PWD"/build/release/case-schema --qualify-jsonschema
```

`build/release/solid_verification/` 中 `arc_arc.csv` 与 `arc-mf_arc.csv` 的 10 步载荷因子最大差为 2.78e−17。组装路径相对弧长误差最大 4.45e−14 以内，反力与解析值差小于 5e−15 N。设置 `-snes_max_it 3` 触发 3 次缩弧并接受 10 步。非零指定位移、牵引和随动压力组合的 PETSc 有限差分最大相对 Frobenius 差为 1.75e−9 以内。HGO 第 6 步 λ 为 1.18810844，直接静力对照逐节点误差小于 2e−10。未运行全量、Debug、历史依赖和多节点性能测试。

## 2026-12-31 | SFVEM 非仿射平衡与压力误差

基于 `f681edb`。`0784b4b` 为仿射体力和节点外功，`c17b133` 为基准压力的参考体积加权输出，`5809c7a`、`9efa372` 和 `74b7081` 为加密、混合棱柱及连续平衡核验。见[推导、复现命令与验证数据](../../website/drafts/vem3d-pressure-shear.md)。

- 仅调整给定面心位移无法得到平衡压力。采用全边界二次剪切及分裂 NHK 制造解。中间步将终态压力线性缩放会漏掉二次项，改用随载荷因子变化的压力式。四点差分核验 225 组参考体力，最大绝对误差低于 7e−12 N/m³。首次改动 PVTU 索引参数时调用点残留旧参数，局部编译报错后统一传递 Options，复编通过。
- 本地 g++ 14.2 Release，`g++ -std=c++17 -O2 -DNDEBUG -Wall -Wextra -Wpedantic -Iinclude tests/verify_vem3d_element.cpp src/physics/vem3d_element.cpp src/physics/hyperelastic.cpp -o unit && ./unit`（实际分对象编译链接）。单元测试、`python3 -m py_compile tests/verify_vem3d.py` 和 `git diff --check` 通过。临时 MPI 驱动用 Open MPI 5.0.7 在 1/2/4 进程对六档网格和换基准算例读取真实分区，按 owned 节点检查合力和一次矩，误差在 1e−10 内。混合柱体另在 2 进程核验载荷。未绑核，无计时结论。
- 单进程独立稠密 Newton 驱动使用实际单元、随动映射和 LAPACK。均匀 N=3、4 从零内点一次施加全部边界值会在第一次更新前出现非正投影 J，改为两步和四步均收敛。六档两步加载最大相对体积误差低于 1.45e−14，压力观测阶 1.057 与 1.002。10 单元混合柱体参考与末态 β 分别为 0.457669、0.446405，均为一个常压零模，无额外零模。与本次 PR 的 PETSc 3.23.7 Release 选测分开记录。未运行 Debug、GPU 和多节点验证。
- [首次 PETSc 选测](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/52960395694)中 8 单元串行通过，27 单元双进程默认 PREONLY/LU 路径报 `DIVERGED_LINE_SEARCH`。同一双进程分区和实际生产 COO 回调搭配临时 LAPACK 解算后，两步各 4 次更新，终态残量 7.98e−14、压力 L² 误差 22.00843。未从原日志确认直接解失效的具体原因。制造解组装路径改为右预条件 FGMRES，以原 LU 为预条件器并开启真实残差检查，原有网格、步数、误差限制和通用求解器默认配置不变。
- [第二次 PETSc 选测](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/52961208830)通过均匀三级加密、非均匀前两级和换基准对照。非均匀 64 单元第一步首次线性求解用了 1827 次迭代，第二步达到 10000 次上限。组装小算例改用无预条件 FGMRES，两遍正交化，重启长度 320。保留原方程残差检查和独立的 MatShell、GAMG、通信重叠对照。分布式 LU 路径有待单独排查。临时驱动对该网格用真实双进程分区及生产装配配合独立的无预条件 GMRES 验证，两步各 4 次 Newton 更新，每次线性求解至多 144 次迭代，最大相对残差 9.81e−13，终态压力 L² 误差 17.26233318 Pa。

## 2026-12-31 | SFVEM 局部折叠与等容验证

基于 `c73c033`。`5e6e2de` 复用边界通量叉积计算扇体积比，`719d23e` 增加读入、单元场和全局最小值，`63a1123` 补充压力谱、试步回退与等容加密验证。见[推导与复现](../../website/drafts/vem3d-boundary-fan.md)。

- 原检查漏掉底面自交的四棱锥。两个顶点的反向位移使有向底面积保持不变，压力残量为 0，最小投影 J 为 0.170310，最小扇体积比为 −1。仅用总体积或提高材料积分采样要求都无法直接检验分片边界。阈值作用于还原后的当前构形，方向向量不参与判定。
- 本机 g++ 14.2、C++17、`-O2 -DNDEBUG -Wall -Wextra -Wpedantic`。局部源码副本初编缺少新主线的 `thermoelastic_material.hpp`，补齐同版本头文件后通过。`g++ -std=c++17 -O2 -DNDEBUG -Iinclude tests/verify_vem3d_element.cpp src/physics/vem3d_element.cpp src/physics/hyperelastic.cpp -o unit && ./unit`（实际分对象编译链接）。鞍点作用最大缩放误差 1.832e−14 以内。折叠、塌边、刚体转动、强翘曲和压力谱拒绝测试通过。`python3 -m py_compile tests/verify_vem3d.py` 和 `git diff --check` 通过。
- 用 Open MPI 5.0.7 的独立辅助驱动检查实际分区、单元和输出。单进程压力基准 1、双进程基准 0 的三步剪切均得到末态最小比 0.422541792。双进程四棱锥的最小值来自 rank 1。临时驱动采用稠密 Newton 或解析平衡，未使用 PETSc。真实 PETSc 3.23.7 Release 的双进程 MatShell、GAMG、通信重叠及回退由本次 PR 的 `vem3d_solid` 检查。未运行 Debug、GPU 或多节点验证。
- 单进程[等容构形基准及命令](../../benchmarks/vem3d/feasible_trace.md)在 8、27、64、512 单元上通过，修正后最大单元相对体积误差 1.37e−15 以内。前三档常压零模各 1 个，额外零模 0 个，β 为 0.307367–0.431837。512 单元超过稠密谱限制，仅验证几何和体积。

## 2026-12-31 | SFVEM 几何体积与通信重叠

基于 `cd50e3d`。`2e39888` 增加独立 MPI 基准两阶段通信，`9b99baa` 为几何体积及切线，`7cb8d1d` 为输入输出与剪切算例，`a42100d` 接入 MatShell 分阶段回调。`4c17831` 修复新增测试中 3×3 剪切梯度多写一个零的编译错误。见[算法推导和测试命令](../../website/drafts/vem3d-boundary-volume.md)。

- g++ 14.2，C++17，`-O2 -DNDEBUG`。单元测试、`python3 -m py_compile tests/verify_vem3d.py` 和 `git diff --check` 通过。截锥与立方体一侧角点抬升 0.4 m，原压力列和 2.70105e−4 m²，几何体积列和为 0，β=0.364148。几何与投影两种压力的联合切线作用最大缩放误差在 1.84e−14 内。用分裂 NHK 与 HGO-MA 检查压力 Hessian、方向差分、仿射模式及微小体积变化。
- 单进程辅助程序用 `read_case` 和 `case_pressure_spectrum` 对 13 组网格施加三个非仿射剪切状态。旧投影约束 39/39 未识别出常压力，几何约束 39/39 均为一个常压力、无额外零模，β=0.268262–0.439336。给定位移诊断不等同于非线性收敛试验。
- [三步剪切](../../cases/vem3d/sfvem_boundary_volume.yaml)用独立标量消元和三未知量差分 Newton 交叉核验，临时驱动使用真实分区、单元和 VTU。1/2 进程、压力基准 0/1 各步均三次 Newton，最大相对几何体积误差 4.29e−16 以内。PETSc 3.23.7 Release 组装与同步、重叠 GAMG 求解见本次 PR 增量检查，未运行 Debug、历史版、GPU 和多节点验证。
- [通信基准](../../benchmarks/vem3d/normal_action.md#同步与重叠通信)在单机上测试 12 对小规模配置，另测 6 对百万及千万未知量配置。最大缩放分量差在 2.00e−15 内，120³ 上 4 与 8 进程的重叠中位时间均高于同步，保留同步默认。

## 2026-12-31 | SFVEM 随动算子 MPI 验证

`6de581c` 的 [#248 Release](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/52939606566) 通过 7/7，PETSc 3.23.7。翘曲双块转动前后 2 进程 GAMG 均有 21 次 MatShell 作用，幅值 0.03864918114 m。双块接触的串行组装与双进程 GAMG 解合力均为 40.48328707 N，最大约束误差 6.08e−13。

`6b7eb1b` 增加[随动算子 MPI 复现命令和数据](../../benchmarks/vem3d/normal_action.md#随动法向强扩展)。预试时发现只改变压力不能避免几何项相消，移走预试可执行文件后该轮的下一次 MPI 启动失败，整轮数据弃用。改用交替刚度并重新编译，原有三种模式用 4³ 双进程冒烟，随动两种模式正式测量共 16 组，全部通过虚功、范数和适用的积分对照。最大 120³ 用给定仿射态，1/2/4/8 进程的中位时间为 7.89/5.63/3.69/6.81 s。单机 Open MPI 5.0.7、g++ 14.2、`-O3 -DNDEBUG`。未测多节点、非均匀大网格完整积分或全局求解耗时。

## 2026-12-31 | SFVEM 随动面法向

基于 `fef442e`。`889913c` 为随动运动学和受限谱，`7b7a575` 为分布式约化残量与切线，`56b79ff` 为转动与接触测试，`4e9c038` 加入极小面修正和预条件器复用回归。见[随动法向推导](../../website/drafts/vem3d-follower-face.md)。

- g++ 14.2，`g++ -std=c++17 -O2 -DNDEBUG -Iinclude tests/verify_vem3d_element.cpp src/physics/vem3d_element.cpp src/physics/hyperelastic.cpp -o check && ./check`。90° 固定法向、随动法向、三分量的 β 分别为 0、0.522233、0.522671。翘曲五边形一、二阶导最大缩放误差 1.16e−11。
- 单进程辅助驱动以 `read_case` 和 `case_pressure_spectrum` 测试给定位移。上一轮 9 组截断 Voronoi、3 组六面体、1 组四面体在参考、90°、剪切 0.6 后转 90°、180° 四态中有 3 次误判。64 单元种子 1001 的微小内面上，高阶舍入误差在法向通量中占比超过 1e−11。保持原判据和全部 Schur 模态，只在常压判断中对机器精度内的仿射梯度使用解析通量。再加双截锥复核，56/56 均保留一个常压力且无额外零模。切向扰动能消除常压力。`small_face_pressure` 固化失效和扰动样例。
- 本地临时驱动用真实单元核和 MPI 分区，未调用 PETSc。两进程三组共 24 个裁剪多面体单元施加非零面心幅值、压力和面心载荷，组装切线与 Matrix-Free 作用最大相对无穷范数差 4.86e−15，与残量中心差分差 3.13e−10。独立稠密 Newton 在双块接触的三个载荷步得到合力 0、13.1207644、40.4832871 N，780 列体切线最大绝对差 5.97e−13。
- `python3 -m py_compile tests/verify_vem3d.py tests/verify_vem3d_interfaces.py` 和 `git diff --check` 通过。PETSc 3.23.7 Release 以本次 PR 的自动选测为准，指定命令见草稿。未执行 Debug、旧版本、GPU 和多机全流程。

## 2026-12-31 | SFVEM 法向面迹和变形谱

基于 `37a6580`，`c9fbf5b` 为变形谱及 MPI 基准，`b843ba0` 为法向混合解，`542e3a8` 处理小内面并支持给定仿射基态的精确作用，`548b7f6` 扩展四进程回归。见[算法及使用边界](../../website/drafts/vem3d-normal-finite-pressure.md)。

- g++ 14.2、C++17、`-O2 -DNDEBUG`，`g++ -std=c++17 -O2 -DNDEBUG -Iinclude tests/verify_vem3d_element.cpp src/physics/vem3d_element.cpp src/physics/hyperelastic.cpp -o check && ./check` 通过。双四面体恒容伸长 β 从 0.452267 变为 1.80907，四分之一转时固定法向 β 变为 0，三分量 β 为 0.522671。混合切线作用最大缩放误差 1.84e−14 以内。
- 单进程辅助驱动使用真实 `read_case` 和 `case_pressure_spectrum` 施加解析场 $u_x=\gamma Y$，不是 PETSc 解。沿用九组 8/27/64 单元的裁剪 Voronoi 网格。初测 64 单元中两组在极小内面误判常压力，直接逐点累加常量余子式时舍入噪声盖过微小通量。单独解析积分常量部分后，γ=0/0.2/0.4/0.6 的 36 个状态均为一个常压力、零额外模态。γ=0.6 的三档 β 分别在 0.364605–0.372537、0.299721–0.302871、0.277530–0.284473。保留原判据并以 `small_face_pressure` 固化两截棱锥回归。
- `python3 -m py_compile tests/verify_vem3d.py tests/verify_vem3d_interfaces.py`、`git diff --check` 通过。独立稠密 Newton 核验斜面非零法向修正幅值 0.03、体力例压力 7 Pa、大剪切三步能量 8/32/72 J。PETSc 3.23.7 Release 求解以本 PR 增量测试为准，包含单进程组装、双进程接触和四进程 216 单元剪切。未执行 Debug、历史版、GPU 或多机求解。
- 真实 MPI 用 1/2/4/8 进程运行 `normal_action`，计时范围、命令、环境与结果在[测量表](../../benchmarks/vem3d/normal_action.md)。线性 120³ 的 4 进程耗时最低，8 进程同步等待上升。已知恒定梯度时按正交模式收缩的路径与一般积分逐分量比较。

## 2026-12-31 | SFVEM 内面富集

基于 `0928f55`。`eb3efc6` 实现共享内面节点与 VTU 标记，`1a7b751` 增加谱、剪切及摩擦接触检查，`a390a8d` 加入通量图和双材料压力跳跃测试。[推导](../../website/drafts/vem3d-enriched-face-pressure.md)。

- 原网格固定压力只能消除常数基准。为检查几何不动时能否消除伪压力，先按内面原有顶点平均位置手工加点，再接通全网格自动处理。三角子面与其他顶点可能共面，原 VTK 测试任取面外顶点的方向判据会产生零行列式。改以严格位于单元内部的顶点均值检查外向，保留所有三角形方向和连接检查。
- 本地 g++ C++17 -O2 -DNDEBUG，沿用真实 YAML、几何、投影和 MPI 分区，单进程 CLI 辅助驱动以 MPI 初始化代替 PETSc 初始化。`eonsim-vem3d cases/vem3d/sfvem_enriched.yaml --pressure-spectrum` 的等价检查得到 β=0.458591，共享节点 12。27/64 单元 β 为 0.344445/0.333885。`--pressure-rank` 检查 216 个六面体为 215 秩、48 个四面体为 47 秩。九组沿用前次生成的 8/27/64 单元 Voronoi 网格富集后均只剩一个常压力模态。64 单元 Voronoi 富集后超过稠密谱的 1200 自由位移分量限额，改用通量图，并在外部独立组装小应变核对照。
- 单进程双材料仿射场核验压力 12/36 Pa、能量 1.62 J，节点平衡最大误差 3.55e−15。Open MPI 1、2 进程辅助核验共享面心唯一归属、P₂、剪切应变能 0.08 J 和 VTK 标记。独立稠密 Newton 使用 41 个自由度核验挡板与摩擦六个状态。这些辅助核验未运行 PETSc 非线性求解。
- `python3 -m py_compile tests/verify_vem3d.py tests/verify_vem3d_interfaces.py` 和 `git diff --check` 通过。实际 PETSc 3.23.7 Release 结果以本 PR 数值检查为准。未运行 Debug、历史版本、GPU 或多机测试。

## 2026-12-31 | SFVEM 联合求解和压力谱

以 `739ab53` 为基线。`5b3e947` 独立压力 Jv，`3fc4a3f` 压力谱，`d821a16` 分块求解和接触，`189489d` 联合算例。参见[推导与限制](../../website/drafts/vem3d-saddle-contact-spectrum.md)。

- 原位移 GAMG 假设每节点三个连续自由度，直接套用会混入单元压力。改为按进程的自有字段索引提取位移块，在子矩阵上绑定刚体模态。物理零压力对角保留，质量缩放只在 P 中使用。接触方向和已接受历史沿用位移顺序，方程索引单独重排。完整组装对照用预分配图包含所有初始未接触的候选主面。
- 单进程运行 `g++ -std=c++17 -O2 -DNDEBUG -Wall -Wextra -Wpedantic -I../deps/include -Iinclude tests/verify_vem3d_element.cpp src/physics/vem3d_element.cpp src/physics/hyperelastic.cpp -o ../joint_sfv && ../joint_sfv`。联合切线作用最大缩放差 1.30451e−14，中心差分 4.93349e−9。全边界固定位移，2³/3³/4³ 单元规则网格分别多出 4/7/10 个零模态。内面分片星形网格均只有常数核，β 为 0.456758/0.422634/0.405206。3³ 改变长度尺度后全谱通过。
- 本地 `python3 -m py_compile tests/verify_vem3d.py tests/verify_vem3d_interfaces.py` 通过。辅助稠密 Newton 验算双单元平面接触和滑移的六个解析状态，Open MPI 单、双进程辅助读取与分区核对通过。双体两种材料的辅助 Newton 在 1、2 进程上核对接触力 40 N、两侧压力 3.33333 和 13.33333 Pa。辅助测试用 PETSc 类型声明，不作为真实 PETSc 求解证据。实际 PETSc 3.23.7 Release 联合求解以本 PR 的 Core numerical validation 日志为准。未跑 Debug、历史版本、GPU 或多机。

- 把 `3fc4a3f` 的测试谱例程提升为按实际掩码逐分量装配的单进程诊断。优化编译重跑谱与单元测试。另用正式 YAML、MPI 单进程入口和替代 PETSc 初始化的辅助程序核对 `--pressure-spectrum`。27 个非均匀单元三面对称约束时自由分量 144、β=0.434252，改全边界固定位移后自由分量 24、常压力核 1、额外核 7，退出码 3。PETSc 3.23.7 的 `PCGAMGSetType` 会清理聚合数据，重复数值更新时仅在聚合类型确需变化时设置。

- `17e1ebb` 的 PETSc 3.23.7 Release [数值检查](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/52928664394)执行 68 项全部通过。两进程 27 单元联合算例实际两层，90 次线性迭代，92 次方向作用，最大约束残差 4.02e−14。两进程 GAMG 下挡板接触力 40.48328707 N、库仑滑移三节点合力 50 N、双体压力传递合力 40 N。上述记录早于命令行诊断和 Voronoi 算例。
- `6c759ee` 提供 `--pressure-spectrum`。单进程辅助检查以每轴 2、3、4 个分层随机站点生成单位立方体裁剪 Voronoi 网格，NumPy default_rng 种子 7、42、1001，每格偏移区间 [0.23,0.77)，SciPy 半空间求交。九组全边界固定位移均只有一个常压力核，β 范围 0.302431–0.352236。仓库保留 2³、种子 7 的坐标、面环和站点，不依赖 SciPy 运行。仅此算例接入正式联合求解测试，其余为临时谱抽查。

## 2026-12-31 | SFVEM 独立压力与接触

基于 `f5d134a`。`f75e596` 接触切线作用与对角，`58f4d27` 独立压力单元，`6a01d48` GAMG，`c860ac7` MPI 鞍点，`ab90c93` 接入算例与诊断。[算法草稿](../../website/drafts/vem3d-pressure-gamg-contact.md)。

有限体积模量的压力消元在 ν=0.5 时失效，改用跨进程位移重编号与单元自有压力，按 E/h 同时缩放压力行列。解析核验时按压缩为正修正拉伸压力符号，检查被压力基准替换的原约束。位移算子只替换约束行，GAMG 用的 P 同时消去约束列。接触对角需保留端点和扇区中心两个方向的交叉贡献。斜撞产生非仿射变形，最小 J 应和逐帧积分点最小值对照。

PR #244 首次选测因新增独立 GAMG 头文件缺少 CI 映射而停止。将单一调用方使用的近零空间函数并入 `src/physics/vem3d.cpp`，沿用该求解器原有测试映射。

本地 GCC 14.2.0，单进程，以下命令通过。独立压力联合切线最大缩放差 4.93e−9，原切线作用 2.03e−14。

```bash
g++ -std=c++17 -Iinclude -O2 -DNDEBUG -Wall -Wextra -Wpedantic tests/verify_vem3d_element.cpp src/physics/{vem3d_element,hyperelastic}.cpp -o ../verify_sfv
../verify_sfv
python3 -B tests/verify_vem3d.py --help
python3 -B tests/verify_vem3d_interfaces.py --help
git diff --check
```

仓库外辅助验证使用 Open MPI 5.0.7。`../saddle_newton` 用实际单元和独立稠密 Newton 驱动求 38 自由度双层杆，180 Pa 下分裂 NHK 压力 −70.48145 Pa，三步最大 |J−1| 为 2.23e−15。`cd ../contact_mf && bash build.sh` 用轻量插入容器验证 72 组实际接触接口，Jv、对角与中心差分最大缩放差分别为 7.83e−16、1.59e−17、4.51e−11。`cd ../gamg_mock && mpiexec --oversubscribe -n 4 ./test` 用替代 Vec 接口核对约束与空分区，最大正交误差 1.11e−16。以上辅助程序未入库。本地无 PETSc，正式层数、MPI 求解及多步接触对照以本 PR 的 PETSc 3.23.7 Release CI 为准。

## 2026-12-31 | SFVEM 向量 Jacobi

基于 `5373045`。`26e69c7` 增加单元切线对角和内力同步计算。`af08907` 增加 PETSc 向量 Jacobi。`2a85883` 接入静力、Newmark、YAML 和回归。原 MatShell 只替代 A，仍在系统构造时分配 AIJ 并对 P 插入完整单元矩阵。现在在构造时选择存储，用 Vec 归并共享行，约束后刷新独立 P shell 的状态，避免只改向量导致复用旧的 Jacobi 缩放。见[推导](../../website/drafts/vem3d-vector-jacobi.md)。

本地 GCC 14.2.0 单进程运行以下命令。单元回归通过，最大缩放误差为对角 3.38e−15、切线作用 2.03e−14、虚功 9.77e−9、切线差分 1.33e−8。

```bash
g++ -std=c++17 -O2 -DNDEBUG -Wall -Wextra -Wpedantic -Iinclude tests/verify_vem3d_element.cpp src/physics/{vem3d_element,hyperelastic}.cpp -o ../verify_diag
../verify_diag
python3 -B tests/verify_vem3d.py --help
git diff --check
```

本地缺少 PETSc。在仓库外运行 `cd ../scratch_jacobi && bash compile.sh && UCX_VFS_ENABLE=n python3 -B test.py`，用临时 Newton-PCG 驱动核对正式单元、分区和输出。Open MPI 5.0.7 双进程纤维三步共 9 次刷新，四进程含两个空分区的 Newmark 四步共 4 次。该临时驱动不验证 PETSc。双 MatShell、刷新间隔和求解器报告以 PR 的 PETSc 3.23.7 Release 回归为准。

## 2026-12-31 | 混合 SFVEM 纤维材料

基于 `8b278ff`。`f893329` 扩展固定压力材料核。`fc11739` 接入 SFVEM、单方向本构导数和 VTU/PVTU。`d0d53e6` 增加回归和算例。原凝聚式把曲率固定为 K，直接套用到 M94、ST91 会在平均 J 偏离 1 时给出错误切线。改为在当前平均体积比计算 U″，固定压力时保留余子式导数。用单元非仿射变形区分平均伸长、平均梯度和均方根，见[推导](../../website/drafts/vem3d-mixed-fiber-pressure.md)。

本地 GCC 14.2.0 单进程运行以下命令，通过。最大缩放误差为数值 9.37e−14、虚功 9.77e−9、切线 1.33e−8、切线作用 2.03e−14。

```bash
g++ -O2 -DNDEBUG -std=c++17 -Iinclude -Wall -Wextra -Wpedantic tests/verify_vem3d_element.cpp src/physics/{vem3d_element,hyperelastic}.cpp -o ../verify_sfvem_fibers
../verify_sfvem_fibers
python3 -B tests/verify_vem3d.py --help
git diff --check
```

本地没有 PETSc。另在仓库外用临时 Newton-CG 驱动和 Open MPI 5.0.7 调用实际读入、单元、分区和输出代码，运行 `cd ../sf_fiber_tmp && UCX_VFS_ENABLE=n python3 -B test.py`。1 进程组装及 2 进程方向作用的三步双层解析对照通过，压力为 −223.713831 和 −169.526324 Pa，后者调用 18 次，末步残量 4.25e−12。临时驱动不进入仓库。正式 PETSc 3.23.7 MatShell 与共享本构的验证以本次 PR 的数值 CI 为准，本地未运行。

## 2026-12-31 | 自适应混合 SFVEM

基于 `c9ecfab`。`f7f4f1e` 增加固定压力等容 nHK 响应，`a975ce5` 增加自适应梯度、P₀ 压力凝聚和单元切线作用，`a5544eb` 注册 MatShell、Newmark 与字段输出，`0ccea84` 接入严格星形几何。算法推导和失效模式见[草稿](../../website/drafts/vem3d-mixed-adaptive-action.md)。

固定 P₂ 在正八棱柱上秩亏。直接沿用纯位移的秩条件还会高估混合空间中可用的体积模态。改为仅对常数模态保留完整应变，其他模态投影到偏应变空间后再检查秩。高阶缩放试验中，旋转薄棱柱的仿射检查对舍入误差敏感。三阶以上改为先积三角形节点矩，再解正交模态并重新投影仿射补空间。极薄单元仍可能被拒绝。根进程的质量和载荷预处理改用相同的面扇检查，避免先按凸面条件拒绝合法凹单元。

本地 GCC 14.2.0 的复现命令如下。

```bash
g++ -O2 -DNDEBUG -std=c++17 -Iinclude -Wall -Wextra -Wpedantic tests/verify_vem3d_element.cpp src/physics/{vem3d_element,hyperelastic}.cpp -o ../verify_sfvem_adaptive
../verify_sfvem_adaptive
```

单元回归通过。最大缩放误差分别为数值 9.36654e−14、能量导数 9.76931e−9、切线 1.33072e−8、Jv 与组装乘积 2.06501e−14。覆盖 13 种纯位移本构和两种混合本构，正八棱柱选 P₄，正十二棱柱选 P₆。临时 Open MPI 5.0.7 驱动调用单元核，双立方体 1、2 进程稠密参考解最大位移差 5.93e−15 m，凹棱柱 2 进程压力 40 Pa，正八棱柱 2 进程非线性压缩压力 200 Pa。该局部核对不代替正式 PETSc 求解。

正式回归由本分支 PETSc 3.23.7 Release 选测运行。重跑 `ctest --preset release -R '^vem3d_(element|solid)$' -V`，检查 `matrix_free_actions`、分片输出和空分区。未执行 Debug、旧版本兼容和大型并行性能试验。

## 2026-12-31 | 三维固体 SFVEM

实现 `c75c896` 已随 [#237](https://github.com/saitoasukakawaii/EONSim-new/pull/237) 合入 `14b8d5b`。两者 Git tree 一致。参考 VEMHub 收录的三维线弹性和超弹性投影。仅删除一阶投影的稳定项会遗漏立方体 xyz 模式，整面一次投影也会消去该模式的混合面矩。选用分片线性三角扇计算二次通量矩，另以应变矩阵的数值秩检验闭合性。正八棱柱虽满足维数上限仍秩亏。此变体的假设、参考论文和推导见[算法草稿](../../website/drafts/vem3d-stabilization-free.md)。

本地 GCC 14.2.0 运行以下单元测试。

```bash
g++ -O2 -DNDEBUG -std=c++17 -Iinclude -Wall -Wextra -Wpedantic tests/verify_vem3d_element.cpp src/physics/{vem3d_element,hyperelastic}.cpp -o ../verify_sfvem3d_element
../verify_sfvem3d_element
```

合并测试的最大缩放误差分别为数值 8.32317e−14、能量导数 9.76931e−9、切线 7.49594e−9。检查四面体 P1 等价、立方体六个刚体模态和混合矩、变形后局部 J 非正但均值为正的拒绝路径、棱柱的秩及 HGO-MA 方向导数。

[PETSc 3.23.7 Release](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/52914758953) 执行 `scripts/cloud/run.sh '3.23.7' 'release' explicit .cloud build/ci/plan.json`。核对 `evidence/ctest.log`，7/7 通过，CTest 用时 9.57 s。`sfvem_twist` 在 1、2 进程末态均为 0.2 J，最小 J 为 1.00000129412。`sfvem_fiber_layers` 在 2 进程的两层伸长比为 1.0946999 和 1.05497513。该记录只覆盖 `c75c896`，未执行全量、Debug 和旧版本兼容检查。

后续 `9f1b66f` 在 `tests/verify_vem3d.py` 中增加 `sfvem_shear` 和仅一个进程拥有秩亏单元的拒绝用例。对解析位移直接调用 `project` 和 `evaluate`，两单元能量 1.6、6.4 J，平均法向应力 3.2、12.8 Pa，自由节点内力与 YAML 载荷一致。正式求解由后续 PR 的 `vem3d_solid` 检查，可用 `ctest --preset release -R '^vem3d_solid$' -V` 重跑。

同一后续分支补入 `sfvem_refinement`。用 `14b8d5b` 的单元核组装，SciPy 1.17.0 的 `spsolve` 在自由子块独立求解。三层网格的自由节点相对位移误差为 0.0058146281、0.0018462323、0.00044788414，分片常应力相对 L² 误差为 0.25234675、0.12686126、0.06370333。独立求解用于核对测试参考值。双进程 PETSc 的复现命令同上。位移指标只在自由节点取样，不能据此认定连续位移 L² 收敛阶。

## 2026-12-31 | 三维 VEM 分区材料

基于 `31c8ceb`。单元 `1ee48b3`、材料表和 MPI 分发 `d83b849`、附加验证 `0460aa9`。原先装配与应力恢复分别读取同一套全局参数，集总质量也只乘单一密度。现按单元预绑定材料，共享节点从各入射单元分别累加。材料表随分区去重，均匀输入保留旧路径。每项本构的能量、应力和切线均复用现有材料核，线弹性沿用 VEM 原公式。

本地 GCC 14.2.0 的单元检查命令如下。

```bash
g++ -O2 -DNDEBUG -std=c++17 -Iinclude -Wall -Wextra -Wpedantic tests/verify_vem3d_element.cpp src/physics/{vem3d_element,hyperelastic}.cpp -o ../verify_vem3d_element
../verify_vem3d_element
```

13 种材料通过。数值、能量导数、切线最大缩放误差分别为 4.57e−14、9.77e−9、2.14e−9。用独立两自由度加速度递推交叉检查双层杆的离散模态参考值，第 4 步界面位移 0.00131430352 m，端部 0.00887767775 m。

本地缺少 PETSc 和开发头。临时检查用 yaml-cpp 0.8.0 与 Open MPI 5.0.7 运行库、对应版本头文件及仅供类型声明的 PETSc 占位头。以下为工作区临时命令，辅助程序不纳入仓库，未调用 PETSc。使用 `bash deps/read_case/run.sh` 与 `bash deps/read_case/run_hgo.sh`，各以 `mpiexec --oversubscribe -n 1/2/4` 分别核查输入、分区和给定位移的响应。双层杆总质量 8 kg、应变能 1 J、应力 40 Pa，原拉伸案例 225 Pa。空分区、节点归属和 7 类非法输入检查通过。等容 HGO-MA 测试应力最大绝对偏差 1.14e−13 Pa。

`bash deps/read_case/compile_fiber.sh && bash deps/read_case/run_fiber.sh` 用两进程和真实单元内力、切线在两个截面位移组成的子空间迭代。40、80、120 Pa 各 4 次更新，末态伸长比 1.094699900 与 1.054975131，能量 9.042139402 J。与 `tests/verify_vem3d.py` 中独立二分解相比，三步侧向反力最大绝对偏差 2.31e−14 N。驱动与输出在本地只做语法检查。完整 PETSc 回归可按[手册](VEM3D.md)运行 `ctest --preset release -R '^vem3d_.*$' -V`。未做多节点性能测试。

GitHub [Release 选测 52912252803](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/52912252803) 对 `3ed7335` 与主线的测试合并版本 `caf3665` 执行 `scripts/cloud/run.sh 3.23.7 release explicit .cloud build/ci/plan.json`。核对 `evidence/ctest.log`，两项二维及五项三维 VEM 测试全部通过，无复用。双层杆 1、2 进程终态静力应变能 1 J、动态应变能 0.1152729562 J。两进程纤维层伸长比 1.0946999 和 1.05497513，异质双体接触峰值合力 129.411765 N。VTU/PVTU 材料编号读回与输入一致。

## 2026-12-22 | 三维 VEM 摩擦接触与并行验证

`61d85bc` 引入库仑摩擦、可变形体间接触、自接触、分布式接触图和规则块基准。`b483075` 加入自由超弹性双体碰撞及逐步独立验收。原有固体 FEM 驱动未改。接触点由从节点拥有者处理，主面可以在其它进程。开口时显式保留后续闭合用的矩阵条目。罚穿透使简单的重心反力分配留下切向力偶，用重心梯度给主面增加法向力矩补偿。切向历史只随已接受的时间步提交。整体投影 J 为正不能排除主面局部折叠，因此还检查扇区朝向。持续粘滑跨非邻接面及搜索位移越界会拒绝试算或该步。

使用锁定 GCC 15.3.0、PETSc 3.23.7、Open MPI 5.0.8、OpenBLAS，Release 单线程，`VEM_BUILD_DIR=/workspace/scratch/release`。执行

```bash
cmake --build "$VEM_BUILD_DIR" -j4 --target eonsim-vem3d verify_vem3d_contact verify_vem3d_element verify_vem3d_scaling
ctest --test-dir "$VEM_BUILD_DIR" -R '^vem3d_.*$' -V
ctest --test-dir "$VEM_BUILD_DIR" -R '^vem3d_scaling$' -V
ctest --test-dir "$VEM_BUILD_DIR" -R '^vem3d_interfaces$' -V
python3 -B tests/test_ci_selection.py
bash -n benchmarks/vem3d/scale.slurm
```

首轮 5 项 CTest 通过。更新分区和算例后分别复测受影响的 `vem3d_scaling` 和 `vem3d_interfaces`。选测单测 51 项通过。接触局部切线缩放差分最大误差 1.92103 × 10⁻⁸。接触集成共 12 次正例求解，9 项预期拒绝。平面摩擦耗散 0.375 J，串联双体受压合力 100 N。U 形体位移控制和释放 8 个接触法向自由度的力控解均为 50 N。两种材料的双体斜撞逐步检查节点平衡、接触力及力矩、动量与冲量、库仑上限、储能及分离。Neo-Hookean 法向峰值 54.88989 N，累计摩擦耗散 0.0351677 J。

初始基准沿两体厚度切分时，4 进程中只有一个进程处理全部接触点。改成沿界面切分，并按实际候选数和共享内存域审计。百万自由度组从单进程的 70.97 s 变为 4 进程的 111.62 s，加速比 0.64，效率 15.9%。小网格和弱扩展均有减速，未证实良好扩展性。只测了单节点 1/2/4 进程，Slurm 脚本仅检查 Bash 语法，未运行多节点作业。[命令及逐轮结果](VEM3D_SCALING.md)和[算法草稿](../../website/drafts/vem3d-frictional-contact.md)已记录。

## 2026-12-22 | 三维多面体固体 VEM

主线 `85c47ee`，实现 `3022e3c`，选测用例位置调整 `80fd1f2`。[手册](VEM3D.md)和[算法草稿](../../website/drafts/polyhedral-solid-vem3d.md)。三维驱动直接使用已有材料和分布式非线性求解接口，不调用固体 FEM 求解器。输入检查补了外表面节点环连通性。单看边计数无法排除两个实体只共用一个顶点的铰接情况。初次 CI 规则把非线性驱动的拆分文件覆盖范围分开，31 个子检查报错。补齐线性与预条件器目录的同等选测映射后，51 项选测单测通过。GCC 指出的 C++20 结构化绑定捕获已改用 C++17 引用。与二维开发分支的试合并曾在同一位置插入测试，调整位置后已消除冲突。

锁定 PETSc 3.23.7、GCC 15.3、Open MPI 5.0.8、OpenBLAS，Release，单线程，本地最多 4 进程。已激活锁定环境，以下 `VEM_BUILD_DIR` 指向工作区外置构建目录。

```bash
cmake --preset release -B "$VEM_BUILD_DIR" -DBUILD_TESTING=ON -DEONSIM_VERIFY_LOCKED_RUNTIME=ON -DCMAKE_PREFIX_PATH="$CONDA_PREFIX" -DMPIEXEC_EXECUTABLE="$CONDA_PREFIX/bin/mpiexec" -DEONSIM_BLAS_LAPACK_PROVIDER=OPENBLAS
cmake --build "$VEM_BUILD_DIR" --target eonsim-vem3d verify_vem3d_element -j4
ctest --test-dir "$VEM_BUILD_DIR" -V -R '^vem3d_(element|solid)$'
python3 -B tests/test_ci_selection.py
python3 -B tests/test_ci_selection.py SelectionTests.test_vem3d_solid SelectionTests.test_existing_production_paths_have_mappings
```

两项 CTest 通过。单元值、能量梯度和切线的最大归一化误差依次为 4.50×10⁻¹⁴、1.54×10⁻⁹、2.14×10⁻⁹。集成测试包括 6 个文件、13 次正例及 8 次预期失败。Neo-Hookean 拉伸 J=1.25，StVK 压入合力 171 N，M94 五棱柱 J=1.331，振动符合 Newmark 离散解。线性冲击和无约束超弹性斜面冲击峰值分别为 127.188656 N 和 127.199443 N。斜面 30 步在 1/2/4 进程下的能量、冲量和采样场与二分参考解相符。另以 VTK 9.3.1 从六个算例的 PVTU 读回 12 帧、26 片（含 2 空片），145 个面环方向正确。输出路径格式见手册。

在上述集成基线后新增四层正五棱柱，单独执行 `python3 -B /workspace/scratch/check-shaft.py` 调用 `tests/verify_vem3d.py::compressed_shaft`，使用 `mpiexec -n 4` 并启用 `-snes_monitor`。底层非正 J 触发一次共同回溯，5 次 Newton 后最小 J=0.393204686，残量 8.38×10⁻⁹。已编入同一 CTest。仅调整测试位置后再次执行的两个选测检查均通过。未运行 Debug、其他 PETSc 版本或大规模基准。

## 2026-12-22 | 流体分域报告与终点检查

`3cf0438` 的独立流体在 `dt=0.025`、`steps=7`、`step_sizes=[0.015]`、压降为零时，12 个接受步生成终点检查点。最后一步已按剩余时间截断，重复扣除前一步补偿却使保存时间从目标 0.17500000000000002 变成 0.17500000000000004，`-restart ... -inspect` 报时间越界。`b013eb8` 直接落到截断目标，保留普通步的补偿累加。旧文件携带正半间隔补偿，现可检查并返回准确目标时间。无补偿、负补偿、超出两个浮点间隔和普通模式的终点续算仍被拒绝。

`2a75a7f` 用 `-fluid_domain_report` 为各域及实际存在的边界标签建索引。两个封闭腔体同一入口的压力分别为 1 和 2，全局标签仍给出 1.5。混合开闭 Hex8 另核对面积权重不同的同名标签。逐步历史只记录接受步，续算不重放已保存步。`3826505` 移除多域多启动时间检查的稠密组合表。第二腔出口单独延迟时，1/2 进程均定位到最小节点 202、启动时间 0.2 和净流量 −1。

Linux Release，锁定 PETSc 3.23.7、Open MPI 5.0.8、GCC 15.3.0，单机 1/2/4 进程。执行的选测命令如下。

```bash
cmake --build --preset release --parallel 4 --target eonsim verify_time_integration
ctest --preset release -j 4 -R '^(tagged_fluid_verification|generic_fluid_verification|time_integration|case_schema)$' --output-on-failure
cmake --build --preset release --parallel 4 --target eonsim
ctest --preset release -j 4 -R '^(tagged_fluid_verification|generic_fluid_verification|case_schema|console_output|fluid_verification|fluid_time_verification|fluid_alpha_verification|womersley_flow|solid_time_verification|ale_time_verification|fsi_time_verification)$' --output-on-failure
d=build/release/tagged_fluid_verification
mpiexec -n 4 build/release/eonsim -case "$d/chambers.yaml" -partition "$d/parts4" -fluid_domain_report -fluid_boundary_history -log_format table -log_file "$d/report4.log" -output "$d/report4.vtu" > "$d/report4.txt"
```

首轮 4 项、第二轮 11 项均通过，去重后 12 项。时间单测沿用首轮结果。4 进程复用上一轮的双腔分区，对照 `report4.txt` 和 `report4.log`，筛出两个时间步及最终报告的 42 行分域数据，逐行一致。未跑全量、Debug、旧版 PETSc 或多节点。

单进程内存测量使用本地辅助脚本，在同一工作区的 `scratch/sparse-fluid` 中分别对两版执行 `./measure.sh before --profiles shared unique --counts 128 512 1024 --repeats 3` 和 `./measure.sh after --profiles shared unique --counts 128 512 1024 --repeats 3`。原始记录为 `before-co7hro0p/samples.csv`、`after-75e0e3ah/samples.csv` 和同目录检查日志。36 次检查均通过。1024 域独立曲线的峰值 RSS 中位数从 135280 降至 53424 KiB。见[数据、实验条件与复现脚本](../../website/drafts/fluid-sparse-ramp-check.md)。只衡量准备阶段。

验证期间主分支合入固体随动压力。`5aee058` 同步 `07ceff2`，保留固体面载荷及流体域索引，仿射边界继续使用带舍入界的求值接口。随后检查共用入口，发现直接给三分量位移布局传入压力基准可能访问空的域编号。现有 YAML 入口不会产生该组合。`1bf4d0d` 在准备阶段拒绝此类调用，另拒绝同时指定点定压和均值归零。增量复核命令如下。

```bash
cmake --build --preset release --parallel 4 --target eonsim verify_time_integration verify_fsi_diagnostics
python3 tests/test_case_schema.py
ctest --preset release -j 4 -R '^(tagged_fluid_verification|generic_fluid_verification|case_schema|fsi_diagnostics|fsi_diagnostics_mpi|solid_verification|generic_solid_verification|solid_time_verification)$' --output-on-failure
cmake --build --preset release --parallel 4 --target eonsim verify_fsi_diagnostics
ctest --preset release -j 4 -R '^(fsi_diagnostics|fsi_diagnostics_mpi|tagged_fluid_verification|generic_solid_verification)$' --output-on-failure
```

合并后 8 项 CTest 和 6 项 Python Schema 单测通过。增加入口检查后重跑 4 项，涵盖单进程和双进程下拒绝固体点定压及均值归零。四轮共 16 项不同 CTest 通过。

## 2026-12-22 | 独立流体多域验证

基线 `5adfb62` 把两个断开腔体的 +3 和 −3 通量相抵，单个定压点也能通过检查。改用匀加速边界后，两域共用均压使最大节点压力误差在 1 和 2 进程下分别达到 0.99556、1.04441。`2ec34b2` 为各连通域分别检查、定标和校正反力。同步 `a64af82` 的固体材料更新时只在四份日志的新增记录发生冲突，`e9a1335` 保留双方记录。

逐面检查仍会误判四面体上唯一自由的顶点 x 速度。两个面贡献 ±1/6，合计为零。原程序放行无基准输入，拒绝均值归零。`a32456d` 在节点 owner 汇总后判定，并检查域代表 ID。最初把四面体一分为二，METIS 将两个单元分到了同一进程，未覆盖跨进程相消。改用 16 个单元后，两个 VTU 分片各有 8 个单元。测试要求两个分片均非空。见[算法草稿](../../website/drafts/fluid-chamber-pressure.md)。

沿用仓库主锁 Linux Release、PETSc 3.23.7、Open MPI 5.0.8、GCC 15.3.0。首次增量编译期间边界声明先于定义更新，出现重载歧义，统一接口后编译通过。`2ec34b2` 先通过两项流体选测。同步主分支后执行以下命令。

```bash
cmake --build --preset release --parallel 4 --target eonsim verify_scalar3d_mesh verify_fluid_element verify_fsi_element
python3 tests/test_case_schema.py
ctest --preset release -j 4 -R '^(case_schema|scalar3d_mesh|mesh_import_verification|scalar3d_verification|tagged_fluid_verification|generic_fluid_verification|generic_solid_verification|regions_verification|fluid_time_verification|fluid_alpha_verification|fluid_coo_verification|fluid_verification|fluid_pressure_time|fluid_element_jacobian|fsi_element_jacobian)$' --output-on-failure
ctest --preset release -j 4 -R '^(tagged_fluid_verification|generic_fluid_verification)$' --output-on-failure
d=build/release/tagged_fluid_verification
build/release/eonsim -case "$d/chambers.yaml" -prepare "$d/parts4" -parts 4
mpiexec -n 4 build/release/eonsim -case "$d/chambers.yaml" -partition "$d/parts4" -output "$d/chambers4.vtu"
```

6 项 Schema 单测和 15 项不同的 CTest 通过。细分四面体并补充 Hex8 封闭域非零点定标后，只重跑两个受影响的流体脚本，均通过。测试还核对双腔反力虚功、同分区重启和开口压力。对 `chambers{1,2,4}` 的 VTU 场另用本地 Python 脚本读取 35 个 owned 节点，逐点比较速度 (0.2,0,0) 和压力 2(x̄−x)，左右两个中心分别为 0.5、3。最大绝对误差依次为 3.16036e−11、3.16023e−11 和 3.16021e−11，ghost 与 owner 一致到 1e−10 以内。未运行全量、Debug、旧 PETSc、多节点或性能测试。

## 2026-12-22 | 流体边界与均匀流

在 `9e0fa40` 的边界和时间驱动上，单位立方体 8 节点只在入口规定法向速度 1e−12，原程序在净流量 −1e−12、SNES 迭代数 0 时报告成功。稳态给定 `step_sizes: [0.01]` 会在物理时间 0 重复求解五次。`64e58f4` 改为相对通量检查、拒绝稳态时间表，并让检查和求解共用离散准备。偏斜 Tet4 常量场的误差来自分别累加梯度乘积，改成先取节点差，再求梯度。

追加检查发现，直接使用相对通量会把 `0.3 - 0.1 * 3` 的 −5.55e−17 舍入残差判为漏流。交线仍有 1e−12 绝对值下限，单层通道牵引出口也可能没有自由法向速度。`a2c4270` 加入仿射项尺度的舍入余量，去掉流体交线绝对下限并检查出口自由度。上述三个复现分别通过、拒绝、拒绝。见[技术草稿](../../website/drafts/fluid-flux-compatibility.md)。

Linux Release，仓库主锁 PETSc 3.23.7、Open MPI 5.0.8、GCC 15.3.0，单机 1/2/4 进程。首次 micromamba 因默认用户目录不可写而中止，将 HOME 指向可写的工作区目录后用原锁恢复。下列命令在锁定环境执行，CTest 详细输出在各轮构建树的 `Testing/Temporary/LastTest.log`。

```bash
cmake --preset release -DBUILD_TESTING=ON -DEONSIM_VERIFY_LOCKED_RUNTIME=ON
cmake --build --preset release --parallel 4 --target eonsim verify_fluid_element verify_fsi_element
python3 tests/test_case_schema.py
ctest --preset release -j 4 -R '^(case_schema|fsi_element_jacobian|fluid_element_jacobian|tagged_fluid_verification|generic_fluid_verification|fluid_verification|fluid_alpha_verification|fluid_time_verification|fluid_coo_verification|fluid_pressure_time)$' --output-on-failure
cmake --build --preset release --parallel 4 --target eonsim
ctest --preset release -j 4 -R '^(case_schema|tagged_fluid_verification|generic_fluid_verification|generic_solid_verification|fluid_coo_verification|fluid_pressure_time|fluid_time_verification|fluid_alpha_verification|fluid_verification)$' --output-on-failure
```

首轮 `64e58f4` 的 10 项 CTest 和 6 项 Schema 单测通过。第二轮 `a2c4270` 的 9 项 CTest 通过，包含共用边界准备的固体回归。两轮共 11 个不同的 CTest。两项单元雅可比测试沿用首轮结果，第二轮未改对应核。未运行全量、Debug、旧版 PETSc 或多节点验证。

## 2026-12-22 | 独立固体分级加载与随动压力

基线为 #216 的合并提交 `a64af82`。在 `e6b9bc5` 增加静力路径、Tri3/Quad4 随动压力、四类体单元方向导数与 VTU 单元场。在 `3b15166` 把线弹性输出的体积比从一阶近似改为实际 det(F)，补齐回退、输出与撤载重启回归。[算法和算例](../../website/drafts/solid-follower-pressure.md)给出公式、源文件及边界。

原版 `cases/solid/hyperelastic.yaml` 加 `-snes_max_it 3` 后满载牛顿法返回 DIVERGED_MAX_IT。开启 `load_control: {}` 后，相同迭代上限下出现 5 次减载，接受 6 个增量，端位移 0.232989374388 m，反力 −19.99999999996 N。首版检查点失败测试误用静态模式，被命令行提前拒绝。改为 unload 的预加载后，确认达到重试或增量上限都不写部分状态。线性材料在单侧压力下可能出现受力面仅平移、体单元翻转的情况。故加载时额外验证变形后的线性单元。静水压 10 Pa 的三个支座反力均约 9.27231089616 N，组装切线与 PETSc 有限差分的最大相对 Frobenius 差为 3.99765e−8。

锁定 PETSc 3.23.7、GCC 15.3、Open MPI 5.0.8，沿用已配置的 Release 和 BUILD_TESTING=ON。分批按以下命令选测，共 17 项不同 CTest 通过，最多 4 个本地进程。单元测试、通用固体、区域材料及超弹性在输出调整后重跑。另有 6 项 Python Schema 测试通过，独立 Draft 2020-12 分类和原生检查通过，记录 58 条、执行 71 个命令。未运行全量、Debug、历史依赖或多节点性能测试。

```bash
cmake --build --preset release --target eonsim verify_hyperelastic_element verify_hex_solid_element verify_solid_element verify_fsi_diagnostics -j4
cmake --build --preset release --target verify_parallel_hdf5 -j4
ctest --preset release -R '^(hyperelastic_element_jacobian|fsi_diagnostics|fsi_diagnostics_mpi|solid_element_jacobian|hex_solid_element_jacobian|case_schema)$' -V
ctest --preset release -R '^(solid_time_verification|solid_alpha_verification)$' -V
ctest --preset release -R '^(solid_verification|hyperelastic_element_jacobian|fsi_diagnostics|fsi_diagnostics_mpi|solid_element_jacobian|hex_solid_element_jacobian|generic_solid_verification|regions_verification|hyperelastic_verification|parallel_hdf5|parallel_hdf5_mpi|poisson_verification|poisson_parallel|tagged_fluid_verification)$' -V
python3 tests/test_case_schema.py
python3 tests/verify_case_schema.py --exe "$PWD"/build/release/eonsim --mpiexec "$CONDA_PREFIX"/bin/mpiexec --work-parent "$PWD"/build/release/case-schema --qualify-jsonschema
```

最后一条使用安装了 jsonschema 的 Python 解释器。两进程预加载后重启与连续组装解的位移 RMS 差为 2.87e−17 m（BDF2）和 3.03e−17 m（广义 α）。结果可在 `build/release/solid_{time,alpha}_verification/results.json` 和 `build/release/case-schema/run-*/` 复核。

## 2026-12-22 | VEM 边界值与单向温度传递

从 `9e0fa40` 开发 `a7f3f45`。参考 [VEMhub](../research/VEMHUB.md)，核对热边界函数与参数表的不一致，按外圈热、内圈冷验证。初版选测目标名与文件名不一致，按既有校验约定更正并登记应用，51 项选测规则测试通过。外部泊松网格另发现迭代误差进入规定值，首次检查 1.547e−12 超过 1e−12。`c2781c2` 保留原残量验收，在对称消元后恢复给定值，增加逐值检查，修正后偏差为零。Release、PETSc 3.23.7，数值算例 1 秩，另验多秩和求解失败的拒绝分支。[实测与复现](../research/data/vem-01/README.md)。

## 2026-12-22 | 三维被动固体材料

基线 `9e0fa40`。在 `b6371f6` 引入被动材料、参数、单元、FSI 和重启身份，`a09ed5b` 补[拉伸算例](../../cases/solid/hgo.yaml)及集成测试。`3647726` 分离纯体积导数，改善大转动下近零能量的计算，并在每个进程共享壁材料快照。

环境恢复首次因 HOME 下没有可写的 conda 注册目录失败。改用工作区 HOME 后，仓库锁定的 PETSc 3.23.7、GCC 15.3、OpenMPI 5.0.8 恢复成功。并行开发时第一次链接早于 `solid_young_derivative` 的实现，增量重建后通过。稀疏检出最初缺少 `research/experiments`，补齐后 `python3 scripts/cloud/selection.py --base origin/main --output /workspace/selected --offline` 的 5 个 Python 脚本共 42 项通过。该命令只生成数值选测清单，不代表已执行清单内全部 CTest。

用 `bash run.sh` 从 svFSI `7bdb74c` 编译材料子程序，`bash align_ho.sh` 单独生成开关导数对齐版，`bash compare.sh` 比较每组 9 个应力和 81 个切线分量。首次对照发现共同切线偏差约 355.21 Pa，定位为 nHK 的投影项重复求导。修正后原版 17 组非 HO 组合归一化差均低于 1.4e−15。原版 6 组 HO 的应力、切线差分别约 1.35e−4、1.02e−3，导数对齐后低于 9e−16。仅一个混合变形点，详见[推导与参数](../../website/drafts/passive-solid-tangents.md)。全矩阵驱动和输出随本次任务交付，仓库保留六组原版锚点和独立能量检验。

Release 配置 `cmake --preset release -DBUILD_TESTING=ON`，按目标增量构建 `eonsim verify_reference_interface verify_hyperelastic_element verify_solid_element verify_hex_solid_element`。三项单元 CTest 通过。`a09ed5b` 的 `ctest --preset release -R '^(hyperelastic_verification|solid_verification|regions_verification|generic_solid_verification|reference_interface|case_schema)$' -V` 六项通过，含 1/2 进程和参考界面检查。`3647726` 仅复测受影响的 `ctest --preset release -R '^(hyperelastic_element_jacobian|solid_element_jacobian|hex_solid_element_jacobian|hyperelastic_verification)$' -V`，4/4 通过。其余五项复用上述结果。HGO-ma 单进程组装与两进程矩阵自由末步位移分别为 0.012178187101099492 和 0.012178187101099493 m。另用 `python3 solid-sweep.py` 对 11 个独立固体新选项施加 60 Pa 名义牵引，单位立方体反力最大绝对误差 3.13e−9 N 以内。未跑本地全量、Debug、旧版 PETSc 或多节点性能测试。

## 2026-12-22 | FSI 界面响应采样与 H4 联合试验

在 #212 基线上新增可选界面响应模型。复测 1、2、4 秩 PC 计划和 12 项 Python 测试。原服务器完成 134 轮短测、90 轮百步诊断和 66 轮百步生产复测。核验 41,048 次修正的原切线真残差、四出口时程、末场与各层计时。257 万网格的均值收益主要来自复用，低秩联合方案未进入速度首选。见[完整记录](../../website/drafts/fsi-adaptive-trace.md)和[复现说明](../../benchmarks/kernels/fsi_server/README.md)。

## 2026-12-21 | ALE 通信、结构逆与自适应 BDDC 对照

相对 `ecc1882` 完成 110 次短程筛选与诊断、26 次百步诊断和 27 次关闭跟踪的百步复测。验收 14,470 次修正和所有 5,300 个时间步。原始辅助结构试验未收敛，已加入真残差检查。结构独立试验恢复原矩阵所有权后完成两轮，各重复 40 次。生产组使用固定阻抗倍率 0.04 和 0.10。见[完整记录](../../website/drafts/fsi-ale-interface.md)和[复现说明](../../benchmarks/kernels/fsi_server/README.md)。

## 2026-12-21 | 分块 Arnoldi 的数值修正和双域 FSI 百步复测

本地 PETSc 3.23.7 Release 的 `adaptive_pc_mpi[124]`、`pc_plan_mpi[124]`、FSI 流程与 COO 检查、结构、超弹性和 FSI 单元切线共 11 项通过。`python -B -m unittest discover -s benchmarks/kernels/fsi_server -p test_inner.py` 的 10 项通过。修复注册方法缺少 setup、延迟归一化误差积累、退化面板前缀验收和旧基再正交问题。首次 CI 的测试选择器未识别独立测试入口，将断言接入既有 MPI 测试。`ac71122` 的 PETSc 3.23.7 Release 与网站检查均已通过，未运行手动兼容版和 Debug 作业。

单节点执行 60 次短程筛选、32 次百步分块计时与 28 次关闭跟踪的百步复测。旧输入符号链接中断后，恢复同一输入的独立副本，核对 6 个文件的指纹，并用原参照解验证重跑。读入中断和早期启动失败均不计入结果。全部百步共 16,536 次真残差验收，无拒步。原始网格、节点日志、场和时程数据未入库。见[计时边界、结果和局限](../../website/drafts/fsi-outer-arnoldi.md)。

## 2026-12-21 | 合并归约、四列历史乘法与多重网格验证

PETSc 3.23.7 Release 通过 11 项本地回归，覆盖 1、2、4 进程下的预条件器、历史投影及 FSI 装配和切线。基准解析测试 6 项通过。服务器的多线程 ICC 诊断在 MPI 线程检查加入前后均确认 128 个局部因子的实际线程组大小为 2。

双路 EPYC 7763 独占节点完成 70 轮短测及 14 + 10 轮百步。6,584 次线性修正均满足原真残差要求，无拒步。首轮 H4 为同网格末步场与 400 条出口记录的参照。重新编译后复跑两个推荐配置和大网格仅调整压力 AMG 的方案。[完整记录](../../website/drafts/fsi-communication-kernels.md)含指纹、逐轮时间和子块成本分解。原始网格、场和节点日志未入库。

## 2026-12-21 | 子块持续回收与两次训练后冻结

从 `931b4ae` 出发，保留 H4 与右预条件 FGMRES 的真残差验收。早期试验强制内迭代用满预算，在 HPDDM 小矩阵探针中，单位阵精确闭合后继续迭代触发小型广义特征问题越界。通过退化矩阵、一般谱和 Valgrind 探针定位，改用内层 `rtol=1e-12` 与 `converged_maxits`。冻结训练对尺寸、空秩、非有限值、极小载荷和提前闭合做保护。每代矩阵重新训练，谐 Ritz 成对正交化，固定线性 PC 可预存校正差并重叠归约。以训练前缀和事件对象区分实际 PC 调用与外壳计时。

WSL PETSc 3.23.7 Release 的 `pc_plan_mpi[124]`、`fsi_flow`、`fsi_coo_verification` 和三项单元 Jacobian 测试共 8 项通过，Python 参数与嵌套事件测试 5 项通过。另用 PETSc 3.23.2 + HPDDM + MKL 验证 1、2、4 秩训练测试。该环境自带 METIS 改变了故障注入夹具的分区，首批次位置不符合测试预期。同一可执行文件改用项目锁定的 METIS 并重新分区后，原 COO 脚本 39 次求解全部通过，未放宽断言。

服务器 PETSc 3.23.7 + HPDDM 独占单节点，64 / 128 进程，完成 79 次筛选及 9 + 7 轮百步。4,364 次修正通过真残差检查，拒步 0。对每个网格的首轮 H4 核对末步场及每轮 400 条出口记录，七项最大相对 L₂ 差异为 1.24e−9。重复组采用 A、B、B、A 顺序，其余长程组各一次。[结果和统计方法](../../website/drafts/fsi-inner-recycling.md)记录了短测与长程的排序差异。未提交原始算例、场、分区或服务器日志。

## 2026-12-21 | 单体 FSI 分块成本与历史投影

从 `c44418d` 出发，沿用上轮核验的 H4 可执行文件与分区，补充相同分块诊断和 RSS 采样。原有 shell 和嵌套 FieldSplit 的 PCApply 使用相同前缀，简单求和会重复计时。新增解析器按对象核对每个进程每次牛顿修正的嵌套自耗时和调用数，只保留外层 PCApply。小网格 ICC(2) 达到迭代上限后排除，保留 ICC(3) 和原真残差门槛。子块 PREONLY 不接受历史初猜，用固定一步 GMRES 对比有无 Fischer 投影，额外成本超过收益。

WSL PETSc 3.23.7 Release 的 `adaptive_pc_mpi[124]` 和 `pc_plan_mpi[124]` 六项通过，覆盖投影、数值刷新、失配拒绝、所有权、子求解错误传播和局部三角回代。本轮独占单节点，短测后对两个规模分别执行一组基线与两组候选，逐步核对线性修正及出口时程，检查最终双域场。[试验和配置](../../website/drafts/fsi-block-krylov-costs.md)列出计时口径及局限。原网格、初值、原始场和逐进程日志未提交。

## 2026-12-21 | 服务器双域 FSI 的四轮优化与联合计时

从主线 `5c2ea10` 分离出同物理模型基线 `22a203c`，保留 M94，新增 ST91 和二次体积能，按坐标读取初值与入口权重。求解器 `74fae60` 含四列 VMS、COO 无迹写入、物理分块诊断及可选历史保留。初筛版只用于独立筛选，正式长窗核对编译产物和实际子求解器。全程保持真实线性残差与非线性验收。[双域 FSI 百步试验](../../website/drafts/fsi-server-krylov-100-steps.md)记录了八组各 100 步的累计计时、分区和误差范围。

本机 PETSc 3.23.7 Release 分批通过 12 项相关 CTest，包括 1、2、4 进程的分块与刷新策略、两种材料、入口和重启、配置、COO 与四列切线交叉检查。首次 CI 选测发现内核子模块被额外映射，恢复继承父模块后 50 项选测规则测试通过。公开仓库仅记录方法和汇总，原始网格、初值、解与逐步运行档案保留在计算环境。独立融合 CGS 实验只验证版本限定的实现与数值路径。

## 2026-12-20 | 流体装配内存与 FSI 三角求解、多进程长时程对照

从已合并的 `a35bbcb` 留存 Release 程序。以 `1230582` 为计时版本，新增单进程流体 SeqAIJ 槽位、FSI 结构子域一层重叠和 1–6 列预测。选择结构块前，短测比较了下三角因子、压力子求解器及全部子域重叠。全部子域重叠只在结构重叠基础上少量减少迭代，增加通信。保留显式开关和子求解器覆盖。随后 `4acb72a` 收紧参数和异常方向校验，改进计时范围和回归，并为新基准添加选测映射。

固定四个逻辑 CPU，10 万至近百万 Tet4 的 16 个主运行各 32 步。记录 `phase_total`、每进程 PETSc 事件、RSS、分片 VTU、线性修正和物理量。在小网格以反向顺序补测，含仅重叠方案。四进程 FSI 的结构重叠把 12,911 次迭代降到 6,475 次，完整方案复测为 4,805 次。小流体两轮耗时变化方向不同。各项结果、局限及复现见[32 步长时程试验草稿](../../website/drafts/flow-memory-fsi-parallel-long.md)。两次本地 Release 关联检查各通过 16 项，Python 选测及布局检查通过 64 项，代码提交的远端 PETSc 3.23.7 Release 选测通过 76 项。草稿只用于人工审阅。

## 2026-12-20 | 流体与 FSI 大网格迭代预条件器和装配

在上一轮本地提交 `63f524c` 的相同 Release 环境保留基线。初版 `7ef7524` 的 BoomerAMG 在十万级试跑减少了迭代，但 PCApply 代价高。一次 998,250 单元的流体试跑到 574 秒仍在第一轮线性求解，终止并保留记录。压力 Jacobi 试跑也增加了迭代数。改为 `2344c65` 的向量子块局部 ILU 和压力 GAMG，明确拒绝缩放方程或关闭真实残差。修正了初次 PC 设置清空刚标记的步号问题，改在成功返回后记录历史所属步。增加重试、跳步、两条独立修正方向及 MPI 数值对照。

以 1、2、4 进程检查流体、双域 FSI、预测、错误路径与写入。试验分支先后完成 5 项、25 项和 17 项本地关联检查。最终局部 ILU 实现重新编译后以下 15 项 Release 关联测试全部通过。各组有重叠。Python 选测、异步选测、证据及基准布局检查共 64 项通过。

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cmake --build build/release --parallel 5 --target eonsim verify_adaptive_pc verify_schur_vector verify_solver_failures verify_nonlinear_acceptance
ctest --test-dir build/release -j 4 --output-on-failure -R '^(schur_vector_verification|adaptive_pc_mpi1|adaptive_pc_mpi2|adaptive_pc_mpi4|fluid_lu_reuse|fluid_element_report|fsi_coo_verification|solver_failures|solver_failures_mpi|schur_verification|schur_vector_mpi1|schur_vector_mpi2|schur_vector_mpi4|nonlinear_acceptance|nonlinear_acceptance_mpi)$'
```

前期并发测量与调参造成明显资源争用。正式对照依次运行每个算例，固定 CPU 集合、网格分区和线性容差。四组均通过两步验收、原方程线性校验和网格一致性检查。整体墙钟加速比依次为流体 105,456 单元 2.04×、流体 998,250 单元 2.79×、FSI 111,135 单元 3.01× 和 FSI 954,087 单元 4.45×。两组近百万单元末场最大绝对差分别为 8.603e-9 和 1.646e-11。三角求解另在小网格相同 LU 复用条件下预热并交替测量。完整计时口径、峰值 RSS、逐场差异与复现入口见[大网格试验草稿](../../website/drafts/flow-fsi-krylov-assembly-scale.md)。本次没有做多节点扩展验收。

## 2026-12-20 | 流体矩阵写入、LU 复用与 ALE 解析切线

从 `83c00e1` 保留旧 Release 程序，`5dad8e9` 实现多步流体压缩 COO、常规 Tet4 的 12 列解析 ALE 导数和可选 `-nonlinear_lu_reuse`。单机 WSL、GCC 15.3.0、Open MPI 5.0.8、OpenBLAS、PETSc 3.23.7 双精度。两档网格、选项与计时边界见[大网格对照草稿](../../website/drafts/lu-reuse-fluid-blocks-ale-tangent.md)。

旧版已有通用自适应 PC。试跑发现 MUMPS 仅做一次符号分解，数值分解仍昂贵。刚建立的 LU 一般只用一次 FGMRES 迭代，按此判断迭代增长容易过早重建。新策略以首次使用旧因子的成功校正为参照并限制其上界，保留实际残差、时间系数、漂移和失败门槛。第一档旧版调参也可达到相同分解数，报告单列这个对照。新流体图启用后，原基准与重启测试中的隐式默认路径不再等于逐单元写入，已把原参考明确指定为 `-fluid_coo false`。首轮本地试跑脚本在两个求解结束后因对 FSI 输出检索独立流体计时行返回非零。核查两个输出后，正式脚本分物理类型解析。

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cmake --build build/release --parallel 7 --target eonsim verify_fsi_element verify_adaptive_pc verify_solver_failures verify_nonlinear_acceptance verify_fluid_element
ctest --test-dir build/release -j 6 --output-on-failure -R '^(fluid_element_report|fluid_coo_verification|generic_fluid_verification|fluid_lu_reuse|fsi_element_jacobian|fluid_element_jacobian|elastic_fsi_verification|fsi_alpha_verification|domains_verification|adaptive_pc_mpi1|adaptive_pc_mpi2|adaptive_pc_mpi4|fluid_verification|fluid_time_verification|fluid_alpha_verification|fluid_stabilization_time|tagged_fluid_verification|rigid_fsi_verification|fsi_coo_verification|fsi_metric_stabilization|hyperelastic_verification|nonmatching_fsi|solver_failures|solver_failures_mpi|nonlinear_acceptance|nonlinear_acceptance_mpi|console_output|fsi_time_verification)$'
cmake --build build/release --parallel 7 --target eonsim
ctest --test-dir build/release -j 6 --output-on-failure -R '^(fluid_coo_verification|fluid_lu_reuse|fluid_element_report|generic_fluid_verification|fluid_time_verification|fluid_alpha_verification|fluid_stabilization_time|tagged_fluid_verification|fluid_verification|console_output)$'
cmake --build build/release --parallel 6 --target verify_matrix_free
ctest --test-dir build/release -j 6 --output-on-failure -R '^(matrix_free_mpi1|matrix_free_mpi2|matrix_free_mpi4|rcr_port_fsi|meshopt_fsi_nonlinear|meshopt_fsi_tensor|fsi_pressure_state|generic_ale_verification|ale_time_verification|ale_alpha_verification)$'
```

第一组选测 28/28。补齐库入口的跨进程写入模式一致性检查、旧路径对照和拒绝测试后，第二组受影响项 10/10。追加 matrix-free、RCR、ALE、网格运动和压力状态等第三组 10/10。共 38 个不同测试，覆盖本机 1/2/4 rank。其余不受影响的单元及 FSI 项复用第一组通过证据。另单独核对 PREONLY、关闭残差检查、非 LU、关闭自适应、手工滞后、对角缩放和 Schur 七个互斥组合均失败退出。Windows 的 `python tests/test_ci_selection.py`、`python tests/test_ci_async_selection.py`、`python tests/test_cloud_evidence.py` 分别通过 50、6、6 项。

固定 CPU 2。第一档用 `taskset -c 2 python3 benchmarks/kernels/benchmark_flow_fsi_reuse.py --baseline "$OLD" --candidate "$NEW" --work "$WORK" --repeats 6`。第二档同一脚本使用 `--fluid 16 --fsi 12 --repeats 4`，调用时只取 `old_direct` 和 `new_reuse` 两组。之后将这个选择做成 `--pair-only`，对 `--fluid 4 --fsi 3 --repeats 1` 验证命令行和逐步有限值检查。另用 `build/largeflow-mpi.py` 核对第一档同分区 2/4 rank 的场，`build/largeflow-daily.py` 复测第一档普通简表。补充脚本和原始输出仅本地保存。正式求解前后未修改物理公式、时间步、非线性和字段容差。

证据在 `results/large-flow/` 下。测试记录为 `tests-A.log`、`tests-C.log`、`tests-D.log`。两档的 82 个正式样本生成 `report.html`，另有 16 个简表样本。本地报告用 `python build/largeflow-report.py` 汇总，`node build/largeflow-check.cjs` 通过 1685 种模拟页面渲染组合，未做浏览器截图验收。安装前比对 Linux 构建源和工作区，另存新旧 Release 可执行程序，复验无开发环境下的两个小算例。未运行 Debug、全量测试、远程 CI、生产网站构建或多节点测试。

## 2026-12-20 | SOLVER-PHASES 流体和 FSI 分阶段日志

基线 `b640c35`，实现 `cbb738e`。原有 `solver_report` 可以比较装配和线性回调时间，FSI 的装配计划只计初始化。核对 PETSc CSV 和内核调用处后，选用单线程流体与固体的 4 个独立事件统计 FSI 单元时间，插入与力回算分列。单独计时 KSP 和 PC，保留原有线性回调总时长。新增收敛、心跳、逐步键值记录、MPI 耗时分布及 FSI 质量监控。实现和观测边界见[计时对照草稿](../../website/drafts/solver-phase-profiling.md)。

使用锁定的 WSL Release、PETSc 3.23.7、Open MPI 5.0.8、GCC 15.3.0、OpenBLAS。测试前保存旧可执行文件，校验二进制与源文件。35 项关联 CTest 与另两项单元 Jacobian 测试全部通过，覆盖单机 1/2/4 进程。命令如下。

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cmake --build build/release --parallel 7 --target eonsim verify_solver_failures verify_nonlinear_acceptance verify_reference_interface verify_fsi_diagnostics verify_fluid_element verify_fsi_element
ctest --test-dir build/release --output-on-failure -j 6 -R '^(console_output|case_schema|fluid_time_verification|fluid_verification|fluid_element_report|elastic_fsi_verification|rigid_fsi_verification|fsi_coo_verification|fsi_alpha_verification|time_retry_verification|nonlinear_acceptance|nonlinear_acceptance_mpi|solver_failures|solver_failures_mpi|motion_verification|ale_alpha_verification|ale_time_verification|generic_ale_verification|scalar2d_space|reference_interface|poisson_parallel|solid_time_verification|fsi_time_verification|fsi_diagnostics|fsi_diagnostics_mpi|domains_verification|nonmatching_fsi|solid_verification|poisson_verification|fsi_flow|fsi_inlet|fluid_alpha_verification|tagged_fluid_verification|fluid_element|fsi_element|fluid_pressure_time|fluid_stabilization_time)$'
ctest --test-dir build/release -R '^(fluid|fsi)_element_jacobian$' --output-on-failure
python3 tests/test_profile_validation.py
python3 benchmarks/kernels/benchmark_solver_log.py --baseline "$base/before" --candidate build/release/eonsim --work "$work" --repeats 7
taskset -c 2 python3 benchmarks/kernels/benchmark_solver_log.py --baseline "$base/before" --candidate build/release/eonsim --work "$fresh" --repeats 15
```

`python tests/test_ci_selection.py`、`python tests/test_ci_async_selection.py`、`python tests/test_cloud_evidence.py` 在 Windows 分别通过 50、6、6 项。原有 `tests/test_profile_validation.py` 在 Windows 的 2 项路径比较使用 POSIX 分隔符而失败，锁定 Linux 环境重跑 30/30 通过。未调整这两项既有断言。`node website/scripts/check-content.mjs --source-only` 通过，未做生产站点检查。

初版 4 进程逐字节比较在压力字段发现末位差异。追加旧版自对照后，新旧程序最大绝对差为流体 3.33e-16、双域 FSI 2.22e-16，旧版重复运行分别为 4.44e-16、2.22e-16。2 进程逐字节一致。另查 5 次拒绝后的 32 步轨迹、双域重启和字段验收、双线程装配、MPI 负载及 PETSc 失败收尾。早期本地验证脚本的测试正则引号错误在开始测试前退出，修正后重新运行完整检查。

`results/phase-log/` 下留存 `tests.log`、`elements.log`、`profile-tests.log`、`*.precision`、`retry.kv` 和 `restart.kv`。7 轮和固定逻辑 CPU 2 的 15 轮分别记录在根目录及 `pinned/`。增加 100 步单线程对照，8 轮普通简表、分阶段、全步文件与旧版场文件一致。原始值见 `long.csv`。本地脚本 `build/phase-suite.sh`、`phase-complete.sh`、`phase-pinned.sh`、`phase-long.sh`、`phase-post.sh`，交互对照为 `results/phase-log/report.html`。保留 `build/console-release/eonsim-b640c35` 并更新本地 `eonsim`。本地验证未涉及多节点、生产环境和远端 CI。

## 2026-12-20 | SOLVER-CONSOLE 日志与线程默认值复查

日志基线 `0fded33`。复现了时间列舍入、ALE 未展示网格求解、PETSc 收尾失败前已写成功和标准输出写满后返回 0 的问题。`ca441bc` 在进度采样后才格式化，合并 ALE 诊断归约，准确区分 FSI 力的方向和评价阶段，统一由主程序在收尾后写成功标记。高阶 Hex 的解析器要求状态与指标在同一行，单独暂存整行。细节见[复现方法与数据](../../website/drafts/solver-console.md)。

在已激活的环境里比较通过，直接在 WSL 清空环境运行同一程序时弹性 FSI 变慢且 VTU 末位变化。先只指定 OpenBLAS 仍可复现，再仅指定 OpenMP 单线程，恢复与基准逐字节一致的输出。此前只在 `main` 中补写环境变量。`afb5f21` 同步运行时默认值，已有用户设置优先。对照无指定线程的三轮交错实测，整进程中位数为 5.156 → 1.327 s。显式单线程下七对实测，10 万步逐行输出为 321.57 → 177.75 ms，100 万步稀疏输出为 167.54 → 104.40 ms。三种短有限元算例未观察到稳定提速。计时不拆分装配与线性求解。

本地 WSL、PETSc 3.23.7、GCC 15.3.0、Open MPI 5.0.8、OpenBLAS、Release，除单独的环境实验外均显式设置 OMP、OpenBLAS、MKL 各一线程。关联回归命令如下。

```sh
cmake --build build/release --parallel 8 --target eonsim verify_reference_interface verify_solver_failures verify_nonlinear_acceptance
ctest --test-dir build/release --output-on-failure -j 6 -R '^(console_output|case_schema|fluid_time_verification|fluid_verification|elastic_fsi_verification|rigid_fsi_verification|fsi_coo_verification|fsi_alpha_verification|time_retry_verification|nonlinear_acceptance|nonlinear_acceptance_mpi|solver_failures|solver_failures_mpi|motion_verification|ale_alpha_verification|ale_time_verification|generic_ale_verification|scalar2d_space|scalar2d_time|scalar_p2_time|scalar_hex_verification|reference_interface|poisson_parallel|solid_time_verification|stokes2d_verification|scalar3d_verification|fsi_time_verification|fsi_diagnostics_mpi|domains_verification|nonmatching_fsi|scalar_p2_verification|solid_verification|poisson_verification)$'
python3 tests/verify_scalar_time_series_restart.py --executable "$PWD/build/release/eonsim" --mpiexec "$CONDA_PREFIX/bin/mpiexec" --work "$(mktemp -d)"
python tests/test_ci_selection.py
python tests/test_ci_async_selection.py
python tests/test_cloud_evidence.py
node website/scripts/check-content.mjs --source-only
```

两次 33 项 CTest 均通过，含 1、2、4 进程测试。单独的标量时间序列重启在 `ca441bc` 通过 106 个案例、122 条命令。三组 Python 检查通过 50、6、6 项。网站仅做源码结构和本地链接检查。测试目录为本地 `results/console-review/`，包括 `tests.log`、`final-tests.log`、`scalar-restart.log`、`omp-samples.csv`、`final-samples.csv`、`final-fem-samples.csv`。测量辅助脚本见本地 `build/review-omp-tests.sh`、`build/review-final-verify.sh`。

最终程序用间隔 4 的简表对照旧版键值运行，瞬态流体、弹性 FSI 两域、ALE 剪切、二维时间序列、三维高阶 Hex 和 Poisson 的最终 VTU 逐字节一致。前四种键值日志相同，后两种排除计时和内存字段后相同。双进程 ALE 直接运行、停在第 3 步后重启，两份分区 VTU 均与旧版连续运行一致。保留原可执行文件，验证了新 `build/console-release/eonsim` 在相同输入和空白线程设置下的双域输出。

## 2026-12-19 | SOLVER-CONSOLE 求解日志

基线 `ae1aa61`，本地实现 `0fded33`。直接启动时根据标准输出选择简表或全量键值。Open MPI 在管道内也可能为子进程分配伪终端，初版仅检查 `isatty`，30 项选测中有 23 项读不到原字段。检查 `mpiexec -n 1` 和 `-n 2` 的输出和进程环境后，改为初始化前检测启动器环境，结合 MPI 进程数选择模式。保留显式覆盖。第二轮 36 项通过。

为简表增加目标时间、双域结果路径和稳态摘要，并为缩步、重启和字段报告补充验证。手工比较发现 `-schema -log_format table` 的 JSON 尾部出现 PETSc 未用参数警告。提前读取日志选项后，带参数的导出与基线文件逐字节相同。关联复测 7/7，见本地 `build/console-last.log`。

WSL 使用 PETSc 3.23.7 锁定环境、Release、OpenBLAS，每进程一线程，覆盖本地 1/2/4 进程。以下 39 项第一次运行全部通过，记录见 `build/console-final.log`。修正 schema 后以 `-j 6` 复跑，38 项通过，`scalar_time_series_restart` 因上轮证据目录非空拒绝启动。保留原证据，另建空目录执行相同脚本后通过。见 `build/console-confirm.log` 和 `build/console-restart.log`。

```sh
ctest --test-dir build/release --output-on-failure -j 4 -R '^(console_output|case_schema|fluid_time_verification|fsi_time_verification|fsi_diagnostics_mpi|fsi_coo_verification|solid_time_verification|ale_time_verification|motion_verification|time_retry_verification|poisson_verification|poisson_parallel|fluid_verification|solid_verification|rigid_fsi_verification|elastic_fsi_verification|domains_verification|layout_policy_verification|fluid_alpha_verification|fsi_alpha_verification|scalar2d_space|scalar2d_time|scalar_p2_time|scalar3d_verification|scalar_hex_verification|stokes2d_verification|nonmatching_fsi|fsi_flow|fluid_element_report|tagged_fluid_verification|nonlinear_acceptance|nonlinear_acceptance_mpi|generic_ale_verification|generic_solid_verification|generic_fluid_verification|generic_poisson_verification|reference_interface|scalar_p2_verification|scalar_time_series_restart)$'
python3 tests/verify_scalar_time_series_restart.py --executable "$PWD/build/release/eonsim" --mpiexec "$CONDA_PREFIX/bin/mpiexec" --work "$(mktemp -d)"
```

对照基线使用 `eeb7ec5` 的 Release 程序，源码树与 `ae1aa61` 仅会话记录不同。同一锁定环境下，`cases/fluid/transient.yaml` 和 `cases/fsi/elastic.yaml` 重定向日志与旧版逐字节一致，`-log_format table -log_interval 4` 的最终 VTU 与旧版逐字节一致，包括弹性固体输出。按 `tests/verify_time_retry.py` 构造缩步，设间隔 10000，5 次重试均保留，显示第 1 步与第 32 步，终止时间为 0.04。本地样例保存在 `results/console/`。

选测策略测试发现 FSI 与非线性求解器拆分模块没有同步选中新回归。补齐对应目录后，`python tests/test_ci_selection.py`、`python tests/test_ci_async_selection.py`、`python tests/test_cloud_evidence.py` 分别通过 50、6、6 项。知识记录见[未发布草稿](../../website/drafts/solver-console.md)。本次仅做本地相关验证，未测性能与多节点运行。

## 2026-12-19 | Integration of PRs #194 through #200

The GitHub executable attached to the old micromamba tag no longer matched the pinned SHA-256. The conda-forge 2.10.0-0 archive supplied the exact original binary. In #194 (`d931805`), `scripts/cloud/restore.sh` now checks the archive before extraction and verifies the original binary digest. The local bootstrap test rejected a damaged archive and reproduced the cached executable byte for byte. The [Release run](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/50458297542) verified a clean restoration.

The combined preview at Git tree `6df8d6b0a4eeebce8eafba1753f0a903ca77aa28` includes the RCR and VMS derivatives, mapped cells, pressure diagnostics, frozen Schur replay, grad-div and the optional M94 cofactor audit. We checked that the original benchmark files and tests survived all overlays. A policy test caught missing coverage for extracted FSI modules and shared configuration inputs. Extending the paths retained the existing rules and brought the selector tests to 50/50. The incremental command `python scripts/cloud/selection.py --base 80640a6 --selection incremental --offline --output build/review-plan.json` ran 26 Python scripts in Windows. Two extended precision cases and four process-group cases skipped there were exercised on Linux.

The combined WSL build used the PETSc 3.23.7 Release lock with OpenBLAS and one thread per process. All 35 focused tests passed with the filter below. The PR checks on GitHub separately select the affected contracts for each base and head. The local pass does not replace those checks.

```sh
ctest --test-dir build/release --output-on-failure -j 4 -R '^(case_schema|pc_plan_mpi[124]|fsi_svfsi_grad_div|fsi_svfsi_time_integration|fsi_metric_stabilization|nonlinear_acceptance|nonlinear_acceptance_mpi|pipe3d_frozen_schur_mpi2|frozen_owner_exchange_mpi[124]|fsi_element_jacobian|solid_element_jacobian|hex_solid_element_jacobian|fluid_element_jacobian|hex_fluid_element_jacobian|adaptive_pc_mpi[124]|matrix_free_mpi[124]|fluid_verification|fsi_coo_verification|advanced_fsi_pc|fsi_branched_rcr|fsi_moving_plane_rcr|fsi_pressure_state|elastic_fsi_verification|hyperelastic_verification|nonmatching_fsi|generic_ale_verification|hex_mechanics_verification)$'
```

## 2026-12-19 | Isolated svFSI grad-div coefficient

The first three historical commits are shared with #198. Ported the final coefficient to the current metric kernel and preserved the VMS law, current-history derivatives, checkpoint signature and MPI configuration checks. A redundant local test variable failed the first combined build. Replaced the duplicate with a VMS incompatibility test. In the integrated PETSc 3.23.7 Release preview, `ctest --test-dir build/release -R '^(case_schema|fsi_svfsi_time_integration|fsi_metric_stabilization|fsi_svfsi_grad_div|pc_plan_mpi[124])$' --output-on-failure` passed 7/7. A follow-up `tests/verify_fsi_metric.py` run with the same executable measured a 1.12e-14 maximum difference between 1 and 2 ranks and refused a mismatched restart and partial assembly.

## 2026-12-19 | Pressure row provenance

The original diagnostic always opened files for a 1,027-row layout and assumed interface labels were present. The integration at `356b9a5` requires an explicit prefix, handles absent labels and agrees on failures across ranks. In a combined PETSc 3.23.7 Release build, `ctest --test-dir build/release -R '^pc_plan_mpi[124]$' --output-on-failure` passed including empty owners, nested row identities and mismatched enablement.

## 2026-12-19 | Frozen pressure ownership replay

The PR selection job rejected `tests/verify_frozen_owner_exchange.cpp` because it lacked a mapping and depended on offline records. Added an explicit CTest target, synthetic driver and CI catalog entries. The first policy regression passed a set to the list-only target resolver. Passing the actual selected list fixed the test. All eight mapped Python scripts passed, with four Windows process-group skips covered by rerunning `python3 tests/test_rigid_tube.py` in Linux. On WSL with the PETSc 3.23.7 Release lock, `cmake --build build/release --target verify_frozen_owner_exchange` and `ctest --test-dir build/release --output-on-failure -R '^frozen_owner_exchange_mpi[124]$'` passed. The original 1e-11 bound is unchanged. Target corruption, a truncated stream and duplicate inner rows each failed as expected. No full suite or historical Slurm job was run.
## 2026-12-19 | Fluid and FSI kernels

Baseline `cf243c07d588776320cb54da8ebf0b454e6138c5`, local source `cfa8fccc11badcd84c8de855d4c753ee7a9c9fdf`. See the [implementation, Release commands and results](FLOW_FSI_PERFORMANCE.md) and the [draft](../../website/drafts/flow-fsi-kernels.md). The WSL build used the locked PETSc 3.23.7 environment. A first 31-test selection passed 30. The fluid_lu_reuse harness could not import study_rigid_tube.py from the partial source export. Restoring research/experiments and its entrypoints from the baseline fixed the fixture. The follow-up six checks passed. After the last kernel change the complete selected set of 33 passed together.

The first timed harness looked for the outer timer in clean executables. The parser now omits that field only for uninstrumented runs. The exploratory clean and timed FGMRES comparison showed a 2.22e-16 difference. Four repeats of each binary reproduced their own fields. We kept exact direct comparisons, recorded clean and timed FGMRES deltas separately and required them below 1e-13. Physics tolerances, residual gates and PC policy were unchanged. In the final run the largest clean versus timed FGMRES field delta was 2.07e-25.

The initial standalone Tet4 median rose from 5.314 to 5.657 ms across 24 pairs. We replaced the branch per tangent entry with a SIMD integer reduction, added an overflow rejection case and sized fixed quadrature tables from their reference rule. The final 8 and 24 pair Tet4 studies disagree in sign, so no stable solve improvement is claimed. Source comparisons covered all 12 changed files. The final 320 main runs, 48 Tet4 follow-up runs and 64 scalar versus vectorized runs passed field and diagnostic checks. Longer pressure-face action preparation took 6.9% more time. The measured effect of enabling adaptive reuse is separate from the smaller reduction in monitoring cost. No full-suite, Debug, legacy or multi-node checks were run.

## 2026-12-19 | FE specialization P0 and P1

Base `34c2907`, local source `0d7f51e8f191c285c49a7970381002391ac97384`. The [study](FE_SPECIALIZATION.md) gives the exact Release flags, filters, problem definitions and timing boundaries. The WSL bootstrap initially read CRLF shell input, then the first source export lacked the case schema required by CMake. Normalizing the environment script and including docs/schema resolved both setup errors. A clean Release build used the existing PETSc 3.23.7 lock. No changes to the providers were needed.

The first 31 selected checks passed. In ten exploratory pairs, Tri3/P2 local assembly took 7.00% longer at the median and Hex setup barely changed. We moved symmetric updates to the end of each zeroed volume matrix, kept cached matrices untouched, shared Q1 geometry basis data and fused the diagonal evaluation with gradient generation. Of 14 affected checks, 13 passed immediately. The remaining scalar_time_reaction fixture refused a nonempty directory before solving. Preserving the first run in another directory and rerunning that check succeeded. The other 17 checks use the first run. All test gates were retained.

The final comparison isolated residual-only flow timings and recorded 16 alternating pairs per case on one logical CPU. The largest change was the 43.39% reduction in mixed 3D scalar volume time. Both pure fluid meshes had higher total solve medians. All compared field and diagnostic differences were zero, including comparisons of the two uninstrumented executables. Separate ALE output also matched. [Draft](../../website/drafts/fe-specialization.md) kept for review. No full-suite, Debug, compatibility or multi-node validation.

## 2026-12-18 | VOLUME-FE

Base 93bc61b, source `86b09390bbd7dcd995728516e31c5796aac34206`. Replaced repeated whole-equation dispatch with topology batches and common physics terms. The first timing exercise found that revisiting all quadrature points for an affine element increased Tet4 flow kernel time by about 63%. Restored exact affine moments, reused reference tables and removed dense tangent storage from solid residual callbacks. A review exposed a dependence on the first triangular vertex of a Prism6. The metric now includes all three barycentric gradients symmetrically. Added two cyclic permutations and checked all tangent entries. An active tau at zero must preserve its SUPG derivative. A frozen-state residual difference now checks that history lane. Two selection-policy expectations initially missed the new Poisson test. Updated the exact expected sets and added batch coverage assertions.

Rebuilt in a clean local Linux checkout with the existing locked environment. Ran `bash scripts/cloud/run.sh 3.23.7 release explicit "$state" "$tests"` with [these exact 46 names](../research/data/volume-fe/verification.json). All 46 passed, including mixed 1/2-rank runs and legacy 4-rank cases. The build log has the same warning categories and counts as the 4c6ad91 baseline, including GCC's array-bounds diagnostic on the three-entry outlet sort. The moving-face loop inserts at most one entry for each of three nodes. No warning flags were changed. Windows skipped four Linux-only solver-session checks. Reran all nine Python scripts under Linux, 105 passed without skips. Ran the four examples, the mesh override and two-rank COO example using the copied executable.

See [the paired benchmark commands, accuracy and timing tables](VOLUME_FE.md). The two sizes produced identical step and iteration counts across versions, with a maximum field difference below 5.56e-14. Tet4 solve times varied in both directions. A separate steady hybrid channel study showed decreasing velocity and pressure errors, though the mean pressure drop still fell 8.40% short at n=12. Time and accuracy claims are limited to these tests. No mixed monolithic FSI, full regression, multi-node run or public publication.

## 2026-12-18 | HEX8-01

Started at main 80640a6. The general 3D reader already preserved Hex8 but only scalar3d selected it. The early in-progress link lacked the new solid object. Registered both element sources and their tests in CMake. Added input and partition guards, distributed boundary integration, and topology-aware checkpoint identity. The selection test exposed different coverage for CMakeLists.txt and EONSimModules.cmake. Both now select the same five new tests.

During preliminary PETSc 3.23.2 development the volume-only stabilization length produced a 0.152813 Pa mean pressure difference for a 0.2 Pa straight pipe with 96 cells. Refinement and fixed-parameter probes distinguished stabilization sensitivity from net flow imbalance. Switched to the volume mean inverse-map metric for diffusion and transport. Kept the original 15% coarse pressure threshold, added a third refinement and checked centerline velocity. Added a negative test for incompatible Q1 end profiles.

Clean 4c6ad91cb35c22ab161afcfca0469642d3bb406e on Linux x86_64, GCC 15.3.0, Open MPI 5.0.8, PETSc 3.23.7 Release. Ran `bash scripts/cloud/restore.sh 3.23.7 "$state"` and `bash scripts/cloud/run.sh 3.23.7 release explicit "$state" "$tests"` with the exact 16 names in [verification.json](../research/data/hex8-mechanics/verification.json). All passed, including both Hex8 element kernels and three Hex8 driver suites (1/2 ranks). Some prior Tet4 cases also exercised 4 ranks. Local `python tests/test_ci_selection.py` passed 44 checks. The full suite, multi-node performance, mixed mechanics and Hex8 FSI were not tested.

## 2026-12-16 | Compact structural correction and reference reuse

Verified 7033ee1 with mpirun -np N verify_pc_plan -skip_petscrc for N in 1, 2, 4 on PETSc 3.23.7 Release. Eleven short comparisons retained all convergence gates. A separate 500-step run with the previous physical model passed all steps. A redundant reference job was stopped at step 130 after reviewing existing histories. Reuse evidence by file and check timing, inputs and outlet parameters before launching a new comparison. Raw case evidence remains private.

## 2026-12-16 | Endpoint RCR, residual VMS and verified Krylov corrections

Tested de0e452 on PETSc 3.23.7 Release with verify_solid_element, verify_fsi_element, mpirun -np {1,2,4} verify_pc_plan -skip_petscrc and python -B tests/test_case_schema.py. The first MPI test launch requested only one Slurm slot. A four-slot allocation passed both parallel runs. A two-rank tube needed explicit offline partitioning. Restart matched the uninterrupted result, and switching the closure was rejected. The benchmark uses private case adapters and a short cold start for the larger mesh. Uncorrected mixed and enlarged HPDDM candidates failed the original residual gate. The opt-in correction qualified both at additional cost.

## 2026-12-16 | Strong scaling and matched boundary diagnostics

The initial link omitted unchanged core objects and the first tube launch omitted Python mesh helpers. The corrected link and helper archive passed, including a second build with RCR face separation. Code commits 4547330 and b33aedc preserve existing defaults. The benchmark uses additional private adapters. The independent whole-system LU comparisons, short-window field integrations and Slurm records are in the local study package. No public article was published.

## 2026-12-16 | Pressure trace and HPDDM runtime checks

The first seven launches exited 127 before entering MPI solver code because the incremental link did not include the yaml-cpp runtime search path. The job-local LD_LIBRARY_PATH was extended to the linked version. Launch failures are excluded from timings. Fresh 32-rank runs showed 33 EPSSolve calls even with 24 controller reuses. PETSc 3.23.7 PCSetUp skips the setup callback on reuse. The wrapped FieldSplit saw the new matrix state and rebuilt its factors. Commit 2450c4a forwards the flag on apply as well.

Job 1442 ran mpirun -np N --bind-to core build/verify_pc_plan -skip_petscrc with N=1,2,4. All returned zero. Jobs 1439 and 1443 used identical options for HPDDM, as did 1440 and 1444 for the balanced variant. The matched logs and profiles in the private benchmark package quantify setup costs and the changed outer iteration counts. See the [benchmark draft](../../website/drafts/nested-fieldsplit-reuse.md). No long-cycle or scaling claim.

## 2026-12-16 | Pressure trace reduction and PETSc domain decomposition

From 5c0fc0a, commit 8dab2ac adds the paired operator/load reduction and HPDDM beneath the structure split. A matrix-only change misses the independent interface load. A first implementation copied the full RHS on every PC application. PETSc 3.23.7 FieldSplit scatters into a private fluid vector before its KSP pre-solve callback. Moving the pressure update there removes the full copy and keeps the pressure leaf's monitoring callback. Explicitly reject inner pressure Krylov solves targeting the fluid-only implicit Schur complement and packed use of HPDDM without a fixed-linearity guarantee.

With NumPy 2.5.3, `python -B docs/research/reproductions/trace_schur.py` passed 16 seeds times three states. The largest relative error across the dense identities was 4.0167e-16. The nonzero-load negative control detected omitted interface loads. These matrices cover the arrowhead model described in the [draft](../../website/drafts/nodal-trace-pressure-hpddm.md).

The build snapshot matches all 232 Git blobs in include, src and tests/verify_pc_plan.cpp after newline normalization. GCC 11.5, Open MPI 4.1.8, PETSc 3.23.7 with HPDDM, SLEPc and hypre. `mpicxx -std=c++17 -O2 -DNDEBUG -fopenmp` compiled 90 translation units, then recompiled the affected factory, option validation and test after the callback change. `mpicxx -fopenmp` linked both eonsim and verify_pc_plan using the remaining objects from the existing core archive. Three existing PetscContainerSetUserDestroy warnings appeared in the initial build. No executable, MPI regression, case or scheduler job was started. No solver performance is claimed.

## 2026-12-16 | PETSc balanced solid integration

Starting at 7f9f47f, commit 7acdc70 adds the shell, option checks and tests/verify_pc_plan.cpp coverage. A source snapshot of include, src and the PC test was checked against all 231 Git blobs after normalizing CRLF. With GCC 11.5, Open MPI 4.1.8 and PETSc 3.23.7 with hypre, mpicxx -std=c++17 -O2 -DNDEBUG -fopenmp compiled the changed objects. Incremental links for eonsim and verify_pc_plan passed against the existing core library. Two pre-existing PetscContainerSetUserDestroy deprecation warnings remain. No binary, simulation, MPI regression or scheduler job was launched.

python docs/research/reproductions/balanced_projection.py passed 48 basic and 256 bounded checks with NumPy 2.5.3. The largest scaled bounded action discrepancy was 6.34e-16. These independent matrices support the algebra. The [draft](../../website/drafts/bounded-balanced-solid-pc.md) records the right residual projection, rank bound, communication and missing runtime evidence.

## 2026-12-16 | Local kernel checks only

Base 80640a6, implementation 4f5d3a7. MSVC 19.35 and clang-cl 15 compiled the C++17 kernels with /O2 /fp:precise. The solid, hyperelastic and fluid verification programs passed without benchmark options. The solid dense check covered 7,776 entries with maximum scaled difference 3.07e-15. A standalone driver used the volume_oracle from tests/verify_fsi_element.cpp on all 28 columns at two metric settings, maximum scaled difference 6.18e-16. The extracted nodal kernels returned 3,904 bitwise identical inverses and 4,288 matching rejections with double scalars. MinGW 8.1 passed the inverse check but its filesystem header failed to compile the element dependencies. No PETSc build, MPI, simulation or timing runs.

Running python docs/research/reproductions/balanced_projection.py checked 48 in-memory partitions and rejected four dependent bases. The distinction between the local Hessian symmetry and the coupled operator, and the fixed-linear-map assumption for packed moments, are recorded in the [algorithm draft](../../website/drafts/tet4-tangents-and-balanced-projection.md).

## 2026-12-15 | Tube launcher and script inventory

At 14d50b1 all 12 selected Python files returned zero locally with PYTHONUTF8=1. Passing -X utf8 to only the parent caused a Windows child decoding error. Four Linux session cases require hosted Linux. VTK 9.2.6 read a synthetic two-step tetrahedron under 14df43a. The consistent endpoint passed and wrong pressure and nonzero velocity failed.

## 2026-12-15 | Compensated restart clock

Ported the 5d86e3f clock regression in 197fc91. MinGW 8.1 failed inside filesystem headers. MSVC 2022 /std:c++17 /EHsc /Iinclude passed the standalone 12800-step block from tests/verify_time_integration.cpp. The zero-correction control diverged. HDF5/MPI validation belongs to checkpoint_publication and checkpoint_publication_mpi.

## FSI | 2026-12-15 | Coarse conditioning

Job 1336 demonstrated a 0.00435 gap at nearly dependent synthetic columns. Stream one-norm probes through existing LU. Job 1338 confirmed 40 refreshes and 923 applications.
Release PETSc 3.23.7 f3a3057, 1337 `mpirun -np N ./verify_pc_plan` (N=1,2,4), 1338 residual and field gates passed.

## FSI | 2026-12-15 | Adjoint pressure projection

First version 2b7fc16 missed the two-rank four-block goal (209 vs 199). Compensated sums gave 208, still 34 vs 25 at correction 3. Job 1332 independently replayed all 239 adjoint returns below 1.67e-13. No speed claim.
Release PETSc 3.23.7, c8af325, job 1329 `mpirun -np N ./verify_pc_plan` (N=1,2,4), job 1330 four ranks 308/238/243, independent residuals and fields passed.

## 2026-12-15 | Velocity block metadata

Adapted 5d86e3f to the split inverse KSP callbacks at 788fc92. python -B tests/test_ci_selection.py found alias coverage differences. Mapping both entrypoints and extracted algebra modules restored all 44 checks.

## FSI | 2026-12-14 | Volume-model pressure audit

Job 1300 captured every endpoint in two diagnostic four-rank trajectories
with output_interval=1. Job 1303 recovered the missing moving boundary from
solid connectivity. Job 1304 tested 0582041 against all eight stages and
five synthetic or row attribution checks. The original output cadence in
1291 remains the acceptance run. No mass tolerance was inferred.

## FSI | 2026-12-14 | Pressure owner projection

Built 08a89bf with Release PETSc 3.23.7 in job 1290. Direct moments
and rank veto were exercised in verify_pc_plan on 1/2/4 ranks. Job 1291
checked ten four-step trajectories against independent replay and five
final fields. Jobs 1292 and 1293 checked restart, rebuild and injected
batch failures. Job 1295 corrected the RSS parser. Discard the result of
1289 because projecting before all columns were ready used stale vectors.
Job 1283 used the wrong recipe and left the option unused.

## FSI · 2026-12-14 · Rigid RAS workspace

At a39c118 the same rigid RAS shell received eight setups. Implemented opt-in
storage at 3391aca and direct action regression at 96da27c. Release PETSc
3.23.7 job 1268 passed verify_pc_plan and verify_adaptive_pc on 1/2/4 ranks
and verify_nonlinear_acceptance on 1/2. Earlier build 1257 had only one MPI
slot. The new test compares a changing operator against a fresh shell and
exercises a one-rank opt-out. A byte comparison failed in 1262. Even a fresh
control differed from the earlier executable. Compare true residuals, fields
and convergence separately. Job 1270 completed all solves but interleaved RSS
labels broke the parser. Job 1271 rechecked the original streams without a
new solve. See the draft for numerical scope. Fault injection in 1265 used
3391aca and matched the prescribed reduced first step. No performance claim.

## 2026-12-15 | Transient fluid diagnostics

At fd6ed81, MSVC 2022 compiled boundary_waveforms.cpp and an 11-step driver using TimeStepper, time_derivative and AlphaStep. The maximum absolute discrepancy across 33 velocity/pressure pairs versus tests/verify_fluid_pressure_time.py expected() was 1.84e-16. Six schema acceptance/rejection examples passed. python -B tests/test_womersley_checkpoints.py passed four local tests with NumPy/SciPy/h5py.

## FSI-08 · 2026-12-14 · Explicit Schwarz leaf

Skip GAMG-only option injection for an explicit ASM leaf. Reuse the
collective vote to reject inconsistent LU/ASM requests. Check
verify_pc_plan on 1/2/4 ranks and separate the monolithic RAS control
from the frozen spectral diagnostic. No change to the production default.

## FSI-07 · 2026-12-14 · Rigid-mode Schwarz residual correction

With rigid_ras, form E Q through E^4 Q for E = I - BA from constrained
rigid seeds Q and restricted Schwarz B. Reorthogonalize twice and project
onto at most 24 directions. Refresh on numeric setup. Reject whole-domain
patches. Only the projected solve is replicated. No default change.

Slurm 1213 and 1215, 397c1432, 1027 unknowns, four steps and 2+2 restart
on 1/2/4 ranks, eight patches with overlap two and local LU. Independent
residual ratios below 0.494. Continuous Krylov totals 386/436/536.
1214 rejected strict two-rank rollback parity with fluid GAMG, last step
107 vs 106. Investigate fluid leaves. No performance qualification.


## FSI-03 - Selected linear operator evidence

Use -linear_operator_step N with -linear_evidence_prefix and optionally
matching -fsi_weak_form_step N. Keep the original PETSc four-vector record.
Require every rank's .rows file and the final .petsc marker. EONSimRows1
stores global size, local half-open range, P alias flag, local initial guess
then J rows and distinct P rows as row, count and column/value pairs.
Only assembled unscaled equations without late guess plugins are eligible.
P describes the KSP matrix, not the internal preconditioner factors.
Historical four-vector archives remain incomplete.

## FSI-14 · 2026-12-14 · Swept Tet4 balance

Check signed determinant Bernstein coefficients before integrating moving
face flux over linear segments. Uniform dilation gives 7 versus 6.75 with
midpoint quadrature. Run tests/test_async_fsi_stage_geometry.py. This
diagnostic does not certify the generalized-alpha trajectory or MASS_LIMITS.



## FSI-19 - Reuse the initial Jacobian policy vote

Retain the collective permission in the nonlinear workspace. A successful
reuse already requires unchanged options on all ranks. Save one policy
Allreduce on each retained Schur solve. Neither a tangent nor an acceptance
decision crosses the solve boundary. Keep the configuration safety check.
Exercise a single-rank veto, unchanged veto, removal and subsequent reuse.

## FSI-01 · 2026-12-14 · ALE block derivatives

Separate velocity, pressure and mesh directions and output rows in
verify_fsi_element. Record three central difference scales, gate the
original step and retain the combined regression. Global constraints,
solid interface and history assembly require separate tests.

## MOPT-01～15 · 2026-12-13

CI selector fix 5692021 passed selection in run 49095643893; subsequent source commits d035742 (MPI/Huang), a340c22 (FSI tensor), b68a125 (curved Q2/Q3). Added MPI CLI and independent tests; no local compiled evidence. Formula checks are not production kernel evidence.


## FSI-11 · 2026-12-14 · Packed nodal Schur read map

Store compact node groups in one private vector and reserve the exact
COO pattern size. Preserve the plan, collective coverage validation and
fresh numerical inversion. Check verify_pc_plan on 1/2/4 ranks including
partial groups, empty owners and singular updates. Timing remains unmeasured.

## PC-II B · 结构单层与局部聚合

PC-II B（2026-12-13）a073278d 在 1111 通过 1/2/4 秩回归，1113 实际结构误差刚体投影范数比 0.9084。1114 rigid 和 1122 restart 60 均首校正触顶，1116 复核原门槛未过。1121 检查结构主块与消元响应。新增 -pc_plan_solid_modes aggregate，仅未缩放 physics；保持默认关闭，不作性能推荐。 1124 和 1126 的四秩单层 GMRES 发生 breakdown。仅对各秩一致确认的可逆数值对角阵用精确对角逆。非对角粗层仍用 GMRES。1131 的 1/2/4 秩回归通过。1133–1137 的 55 行聚合粗层能重现刚体方向，但外层仍触顶。点平滑器不再注入无效 ASM 子选项。 b50918e9 在 1139 通过 1/2/4 秩，1141 未消费选项归零，真残量仍未达标。


## FSI-17 / FSI-18 - Two adjacent correction directions

Optional -nonlinear_step_predict_history 2 with a positive prediction
ordinal. Reapply the current Jacobian, use two projection passes and
discard dependent history. Recheck the original residual. Preserve the
single-direction default and existing retry and context invalidation.
Slurm 1239 motivates a first-correction experiment. No timing claim.

## FSI-13 · 2026-12-14 · Incremental M94 diagnostic

Use invariants of the displacement gradient to avoid subtracting unit
determinants. Jobs 1175–1176 isolated the expression on eight B80 cells.
Check the standalone function against a 70-digit direct law. Keep the
original FP64 failures, solver and qualification paths unchanged.

## PC-II A · 冻结方程重放

a444a738 在 Slurm 1117 通过直接脚本回归，与 1109 输出一致。1075 和 1106 首次 J、b 字节相同。原结构方案 100 次触顶，局部算例整块 LU 八次残量比最高 0.496394。未恢复 P、初值或许可计时。


## FSI-10 / FSI-12 - Reuse the lower velocity response

Experimental nodal_correction in the unscaled physics split. Apply LOWER
once, then subtract H B p from the velocity in the PREONLY fluid result.
Reuse the current nodal inverse and reacquire B after numeric updates.
Reject FULL and auxiliary solves. Slurm 1230 found two velocity actions
per outer step even with an independent FULL upper solve. Validate this
replacement with per-object counters and independent residual replay.

## FSI-06 · 2026-12-14 · Local constrained interpolation

Preserve coarse moments by solving in the patch constraint nullspace. Job 1161
reproduced 1157 and reduced noncontracting RHS counts from 6/2/0 to 0/0/0
on one 357-row block (1113/1134/1141). Relative solution errors were
0.08480/0.10938/0.12562. These are Python diagnostics with a frozen
partition. Check the optional C++ setup kernel with verify_monolithic_fsi_mg
before PETSc integration. MPI and production speed remain untested.

## PC-II D · B80 舍入归因

b5f440bf 在 1115 通过 19 项回归，旧字段与 1071 一致。行 93410 在阶段位移舍入出现显著放大，单元 43544 的 M94 偏差最大。1.14925、1.29383 两处 FAIL 均保留。 关联结构证据 431bc885 的 1146 多秩回归通过，1148 仍触顶。1150–1152 在 100 组小例真实结构输入上验证前后平滑和 24 维粗校正，局部基底加一层重叠后仍有 8 组残量未收缩。未推广。


## FSI-07 · 2026-12-14 · Frozen structure PETSc regression

The optional verify_pc_plan -pc_test_frozen_spectral replay reads the fixed 357-row
block, 24 moment-preserving modes and 300 RHS via fsi_spectral.py.
Job 1193 passed the prototype at 1/2/4 ranks with one residual restart
inside the shared 100-iteration cap. Keep the negative controls 1187–1192.
Eight overlapping local factors reached 307 rows. This is a small
algebraic diagnostic, not evidence for production scale or FSI acceptance.

## FSI Block PC 验证进展 · 2026-12-13

1104 四步五场与同分区重启通过，1105 回滚通过，1106 独立重算八次校正通过。保留 1071 和 1100 失败。 [PC-01～18](FSI_PC_8W.md)

## PC-II D · ALE 阶段几何

84ecad4f 在 1120 对 204705 个四面体与 38214 条压力行复核 B80 瞬时关系。末态体积导数与面通量差峰值 3.60e−20。跨时间步质量预算仍待独立审查。

## FSI Block PC 初始记录 · 2026-12-13

只读核实 868、869～870 回收记录及 1044 输入，推送 deb41d3d、53f0be2c、7c9828e7，新增 Slurm 作业 0。 [PC-01～18](FSI_PC_8W.md)

## STABILIZE-01～08 · 2026-12-13

1022～1036 分项记录保留失败与补验。1031 只做真实筛查，未重跑 80 步。[验收记录](STABILIZE_01_08.md)

## FSI-QUAL-04～11 · 2026-12-13

985 以单核离线复算 320 个已接受区间。987 将四份原件持久保存并核对 53,416 个清单条目。988 在 PETSc 3.23.7 Release 编译两个受影响对象。PR #126 覆盖生产 MPI 错误处理。原始输出留在计算服务器。[结论与边界](FSI_QUAL_04_11_SUMMARY.md)

## FSI DEV-04～12 · 2026-12-12

Windows 管理源码，Linux Release 使用 GCC 11.5.0、Open MPI 4.1.8、PETSc 3.23.7。958～980 的局部公式、轨迹和域拒绝证据见[验证记录](FSI_DEV_04_09.md)和[决策表](FSI_DEV_12.md)。981 用单任务八核编译后仅 MPI1 通过，Open MPI 无足够进程槽。982 改为四任务，仅重试 ctest --test-dir R/release -R "^(matrix_free_mpi[24]|solver_failures_mpi)$" -j1 -V --timeout 120，三项通过。983、984 分开计时和统计行，见[诊断记录](FSI_DEV_10_11.md)。未注入 MPI 传输故障。

## ASYNC-19～22 与 FSI-QUAL-04 · 2026-12-12

75ae599b Windows 108 项、Linux 43 项通过。现场 Release 两个对象编译通过。未提交物理计算。 [技术记录](../development/ASYNC_19_22_FSI_QUAL_04.md)

## ASYNC-18 · 946 核账 · 2026-12-12

核对 43ea664a 和原账户。946 只读 reconcile 返回 marker_absent，无自动启动回执，未提交新作业。 [现场交接](ASYNC_18_946.md)

## ASYNC-13～18 · 2026-12-12

从 2e0bb5ed 开发。Windows CLI 的独立 stdio 将活动桌面轮次读为 interrupted，已按 BUSY 阻断。4078fe88 修复原子写入，27719f86 完成 Linux 56 项定向验证，583df16a 补交付时间记录。[验收和恢复](ASYNC_13_18.md)

## FSI-AUTO 接续 · 2026-12-12

03143ae2 原批完成 REVIEWING → ACCEPTED。f1ee0daf 绑定暂存前二进制，0042cad4 处理 Windows 导入故障，6b85831b 验证旧探针三项 REUSE、首步取证两项 RUN。详见现场预算与原件边界。[阶段记录](FSI_AUTO_01_12.md)

## FSI-AUTO-01～12 · 2026-12-12

从已合并 #118 的 8d4276c5 开发。938 发现旧 sacct 不接受 --array，a7f556c6 在原批次恢复，未重提。03143ae2 完成 941 三项参数探针。4f6a8ea4 修复范围、串臂、分区、暂存及直接解选项问题。b05ff71a 统一分片快照并纳入探针收据，规划 24 项、外部核验 22 项、驱动 25 项通过。Linux 早期 45/46，旧 Git 无 worktree。[实际命令、失败与交接](FSI_AUTO_01_12.md)

## ASYNC-01～12 · 2026-12-11

以 f56e065 为基线，先上传四批实现至 fc17679 后审查。复现作业 854 最后一步因终点裁剪触发严格步长比较误报，bb5f5d4 将时钟误差限制在浮点舍入范围，保留原数值门槛。首次 9 项端到端测试通过后查出 Slurm 分配仅来自计划、分区与实际任务数未核对，SPECIAL_EXIT 可能被误判为终态。a774e30 增加分配核对、同节点配对与挂起保护，12 项端到端测试通过。另用本地替身检查受限写入模式只修改新工作树以及损坏收据阻断后继。[完整命令与证据](ASYNC_01_12.md)

## REFINE-01～15 · 2026-12-11

从 e422e6d 开始先上传代码，随后运行 Release 选测。审查补充了各 rank 的 KSP、块预条件及报告分歧拒绝，补齐求解期间矩阵被改写时的失效策略。增量选测第一次在 schema 清单提取时报错，注册表取代了原来的根键字面量。df97d7d 修复检查器后 7 个脚本通过。命令、测试范围和不同阶段的提交见[验收记录](REFINE_01_15.md)及[计数复现](REFINE_PROBES.md)。

PR #117 交叉审查补丁 d9403c9 修复 MPI 参数分界、单进程非法 PC 选项、未完成组装及零空间残留，并恢复对角缩放前的系统用于真残差验收。10 项相关测试及标量计数复核通过。

## FSI OPT-09～13 · 2026-12-08

首先从已合入 #111 的主线推送代码，再补测试。回归中发现接受几何与回流边界需要一致的速度映射和法向量舍入顺序。原尺寸首步旧式输出把非零元数四舍五入成科学计数法，现按整数输出，并保留旧日志的原始精度。完整命令与数值范围见[开发记录](FSI_OPT_09_13.md)。

## FSI OPT-01～08 · 2026-12-08

从已合入 #110 的 0a8adf1 开发，先推送生产变更，之后上传原始计数、配对计时和跨版本检查点对照。复核发现六个物理刚体模态已经存在，这次将其创建与层级寿命绑定。分区 HDF5 中有空名称数组，比较同时核对 schema 与非空数据。一次本地 Stokes 测试漏建专用可执行文件，补建后原命令通过。[复现命令、源码与结果](FSI_OPT_01_08.md)


## FSI-VAL-01 · 官方 ALE pipe_3D 固定步长验证

从已合入 FEM-GEN-13 的 `aadcccc8` 接续，生产代码 `21b749d8`、定向回归 `a82ca9d8` 依次推送。审计、Slurm 执行、原始方程与跨软件比较的实际人员分工、构建、失败和大文件位置见[执行记录](FSI_VALIDATION_01_SESSION.md)。

## 2026-12-08 · 接续 PR #109 完成 GEN14–22 集成

原 PR 位于 `e6a4464`，已含时变边界、混合空间与非匹配求解的初始增量。续开发将保留的数值实现整合上传到同一分支，补齐固定扩散与弹性用户入口、真实阶段预检、独立通量、矩阵作用及求解成本证据。[阶段入口与数据](FEM_GEN_14_22.md)。

- 匹配 FSI 曾在 inspect 调用中进入步进。入口现于原生支持边界拒绝；投影 FSI 和静态原生模型使用各自的计划。曾被常规时钟拒绝的最终 checkpoint 现可只读检查，恢复推进仍保留原条件。高阶预检报告实际 PC 和阶段。
- 对自交的 Quad4，旧实现仅按点集匹配，会吞掉错误环序。现先验证边界环与单元面一致，再处理外向绕序。节点和区域重排、合法反向及交换顺序均有对应正例。高阶 Hex 还共同拒绝全域没有匹配面的边界输入。
- 首次续跑的 14 项选测中，历史工作目录占用使 `stokes2d_layout` 在运行算例前退出。保留旧目录后该项单独通过。原生门槛现向 CTest 提供独立的每次运行目录，并保留显式目录的保护。随后同一集成树的 25 项定向 Release 检查全部通过。[运行记录](../research/data/fem-gen-14-22/integration.json)。
- 初次远端源码上传缺少 4 个新 Hex 测试文件的增量选测映射，选择器按设计拒绝。补齐相应目标、运行和公共图使用者映射，并核对选测单测。最终远端状态及合并提交以 [PR #109](https://github.com/saitoasukakawaii/EONSim-new/pull/109) 为准。

## 2026-12-07 · FEM-GEN-10 显式三次数据与兼容性验收

核对最新 main 为 GEN09 的 `a53ecae`，无开放 PR；队列没有预设 GEN10。独立审查指出现有仿射反应/Robin 乘二次场产生三次已知载荷，而显式配置仅支持二次，因此领取这一有界缺口。生产、独立 GL5/Fraction/endpoint 参考和只读审查并行；先上传生产 `6ba2d85c`，最终源码/测试 `df3edcaa` 跟踪 [PR #105](https://github.com/saitoasukakawaii/EONSim-new/pull/105)。普通 Git push 因没有终端凭据失败，使用已授权 GitHub 连接创建同树提交和有 expected SHA 的非强制分支更新；没有改动权限或 main 保护。各次远端完整 tree 与本地相同。

### 实现、检查与实际失败

只扩展 ScalarFunction 的已知数据：原六项后增加四个三次单项式，两驱动共享求值；不改变空间、积分、阶段时间和材料。新签名完整记录所有函数/边界/K/c/r，零高阶分支保持旧参数次序及旧算术。静态审查核查了 Duffy Jacobian、Q1 载荷次数、完整恢复身份和 stage/endpoint 语义；不把载荷积分结论推广到畸变 Q1 刚度。

锁定 PETSc 3.23.7 Release 的基线和候选构建成功，候选 `runtime_mpi`、`scalar_assembly` 两项 CTest 通过；37 个选测 unittest 和 4 个精确有理参考通过。新数值首次 7 场景/14 命令通过：480 场/率值最大差 `1.976062646846799e-09`，P2 二次 patch 节点误差 `4.440892098500626e-15`。独立数值参考不是生产装配或内部 MMS 的自比较。

首次恢复运行完成 82 条结果后，在 zero-tail 夹具构造失败：旧夹具共享 Python 字典，原地扩充系数导致其他槽也被改变。逐槽复制后仅补尚未覆盖的 22 条结果；收尾发现 initial/left 的 PROFILE 列表别名让 16 条变更同时改两槽，再以独立列表构造补 16 条单槽拒绝。原失败状态、原耦合变更记录和补测均留档，生产程序没有为这些夹具错误修改，容差未调整。原始 120 条结果/163 应用命令；有效目标 104 条结果内含 12 条轨迹记录（14 次恢复）和 92 个拒绝，不把轨迹条数与恢复次数混加。最终脚本的完整运行留给当前源码 CI。

两代表族 GEN09 双向探针另有 4 次恢复，快照、末场、历史及检查点 dataset 全零差。真实 mixed YAML 已用独立 VTU 读取和稠密 FE 复查，误差 `7.210676500335467e-12`；其积分 `3.777846512838877` 与连续解 `3.75` 的差属于现有 P1/Q1 空间的离散误差，未写成精确解。精确命令、二进制/输入/日志指纹、适用驱动/历史域及未执行范围见[证据](../research/data/fem-gen-10/validation.json)。本地没有为提交号变化或文档收尾重复数值。

### 知识沉淀与交付

使用 `eonsim-knowledge-capture` 与 algorithm-note 模板，新增[输入次数与积分草稿](../../website/drafts/cubic-input-data-and-quadrature.md)，更新输入说明、离散契约、进度、队列和知识索引。文章说明高次已知载荷与场次数的区别，以及完整配置身份和输入样本等价的区别，保留未发布。最终源码 [源码 run 47782258534](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47782258534) 已实际通过 **104/104 项 Release CTest 与 69 项 Python**，数值失败、跳过、超时和历史复用均为零。plan、summary、selected inventory、JUnit、CTest dashboard 与 receipt 六路名称集合完全一致；全部来源指向该 run 的实际 checkout `aaa4288812783feb334baf3874a7b991353f0dbb`，其 tree 与源码 head 相同。最终恢复脚本在该次 CI 完整通过 **104 场景/146 命令**，数值脚本通过 7 场景/14 命令；本地分次覆盖及原失败记录继续独立保留。旧 head 的 run 47781873001 虽完成 104 项数值检查，整体被后续提交取消，最终选测没有复用它。最终文档 head 的数值来源复用、完整网站/草稿隔离与合并事实以 PR #105 为准。 原本地网站 source-only 检查因 sparse checkout 未物化历史证据链接而失败；169 处引用的 79 个唯一目标均在 Git 树中，新 18 处链接和 4 个锚点实际存在。没有修改 checker 或历史链接；最终完整 checkout 的网站 CI 负责真实构建与隔离。

## 2026-12-07 · FEM-GEN-09 仿射 Robin、优先上传与边界验收

用户再次要求直接开发下一步、优先上传代码、最后 PR 合并。核对 GitHub main 已含 GEN08 合并 `0986f25b1f36e8d3ddc1463c742cd972812a1af1` 且没有开放 PR后，在隔离 worktree/分支 `codex/fem-gen-09-affine-robin` 领取静态仿射 Robin 增量。按当前 FEM 路线扩展既有边界定律，不增加通用表达式或材料框架。独立代理分别完成材料/解析/局部算子、数值参考和恢复验证；两次只读交叉审查覆盖生产集成、身份/拒绝测试和增量选测，没有发现阻塞问题。

### 实现与数学边界

`ScalarRobinCoefficient2D` 保存物理 XY 截距和两梯度；默认零构造仅供非 Robin sentinel，显式正标量或零梯度对象继续要求正有限。非零梯度允许非正截距，但实际闭 Robin 直边上必须严格正。端点凸组合论证依赖直边几何，不依赖可能为负的 P2 场迹基；四个实际边积分点仍复验有限性。检查位于原 geometry `local_stage`，没有新增可能与异常错序的 collective，标签存在性仍在同步之后检查。

四点 alpha 缓存同供边矩阵和 MMS；显式 g 是完整 conormal 加 alpha*u。BE、变步 BDF2 与 generalized-alpha 保留原 stage/端点时刻、lifting、历史接受和恢复，Robin 没有历史项或 grad(alpha)。新最高优先级身份保存全部规范边界 tag/type/alpha/value/rate 和完整 K/c/r 配置，包含未使用材料默认值；即使 a0/ax 同时变化而 x=1 整条边的 alpha 不变，也必须拒绝旧 checkpoint。所有 Robin 梯度为零保留七类旧域的原参数次序及常量算术。

### 本地真实验证

锁定 PETSc 3.23.7、Open MPI 5.0.8、GNU 15.3.0、Release，构建 eonsim/verify_runtime 成功。实际 CTest 是 runtime_mpi、scalar_p2_verification、scalar_affine_diffusion 三项；新数值/恢复脚本直接执行，不另算 CTest。standalone C++ 算子编译/执行和配置语法编译通过；选测 36 项与精确 Fraction 参考 4 项 unittest 通过。命令、源码/helper/锁/二进制与原日志指纹见[validation.json](../research/data/fem-gen-09/validation.json)。

独立数值使用 GL5 边积分加既有 volume/time oracle，不调用生产 kernel。724 个场/率对最大差 `3.2473357336471054e-11`，144 个必需诊断值最大差 `1.6009416015094757e-12`；32 个 Robin 交换比较最大差 `3.8898662069186685e-11`。8 个瞬态场景的中心采样错误参考均可被原容差区分。全自然 alpha 的实际输出弱式交换平衡最大差 `1.2878587085651816e-14`；梯度重构 flux_balance 最大约 `1.076e-3`，未将其替换为边界施加载荷或误报为弱式守恒误差。

恢复 gate 首次完整 139 结果/193 命令：72 个 rc0、121 个预期 rc1（86 身份、29 输入、6 单 rank 几何）。4 次新域恢复比较 172 场/率和 92 历史值，14 次七域同版恢复比较 602 场/率和 316 历史值，均零差。唯一 Robin 边在 rank 1、两 rank 各有单元的实际断言成立；负/零端点但内部 Gauss4/5 正、有限系数求值溢出都共同拒绝，原 checkpoint/输出/分区不变。负截距仅实际边支撑正的对照成功。

另以既有 GEN08 binary 做 Q1 仿射扩散与 P2 统一系数两场 MPI2 双向探针，22 命令全成功、4 次恢复；完整比较组 602 场/率、230 历史值和 20 对 HDF5 dataset 共 132 数值全零差，metadata/schema 一致。七域同版与两代表跨版范围分开，不重建旧基线。真实 mixed 示例 24 单元/25 节点，prepare 与 MPI2 两命令成功，最大节点误差 `1.0191625321454012e-11`；输出积分 u=`2.5000000000003832`、alpha*u=`15.333333333326728`，分别对应 2.5 和 46/3。

### 保留的失败与修正范围

- 数值主脚本首轮前 10 场景通过，随后 n=1 的 singleton 夹具虽然求解成功，却没有使两 rank 都持有单元，因此 owner 断言正确失败。保留原失败 receipt/日志和 22 个成功生产命令；仅将这两个目标场景改为 n=2 八三角、单独重标记一条左上外边为 Robin，补跑 2 场景/4 命令通过。目标 12 场景的有效覆盖是 24 命令，实际数值命令共 26；不是本地一次完整绿跑。前十个输入、积分、时间方程与容差未改，不为这次夹具修正重复运行。
- 真实 YAML 示例的 prepare/solve 首次成功；初次后处理误用要求 ID 大于 2^53 的测试 helper，而示例网格使用普通整数 ID。保留该后处理失败，换用原整数 ID 读取已有 VTU/PVTU，输出六文件哈希前后相同；没有新增生产命令。
- 初次全历史路径选测审计假定每个旧文件都已映射，在原有 docs/research/fem_g0a/check_artifacts.py 处停止。修正审计自身，明确报告四个既有未映射研究源码；2781 个原可分类路径覆盖均不减，166 条旧规则和 150 项旧 catalog 完整保留。生产选测策略未因此改变。

MPI 本地运行按窗口串行，避免混入 GEN08 记录中尚未确证根因的并发运行环境问题。本轮没有该 OpenMP 中止。未运行 Debug、旧 PETSc、本地全量、性能、收敛阶或多节点验证。

### 上传、远端证据与交付

生产本地 `4b464ccb06294de6523726a472b4183fee77bbe6` 同树上传为 `f25ed2da38282a302aac3b7beb47345913dcfac9`，tree `3940905f2da2857b6b8f530129bc95cf03fbd25d`；测试本地 `1436cbb61938b443a4f9706300df7bdb8fcd64eb` 同树上传为 `208f302b33c5c9ed89401b045e737b44aa6fe71d`，tree `680c3f8377bfe43a246fa1574f5962c6c06d53e7`。GitHub API 构树均核对完整 tree，更新分支限制 expected SHA，随后 fetch 同树对齐；[PR #104](https://github.com/saitoasukakawaii/EONSim-new/pull/104) 非 draft。没有修改工作流、保护、审批规则或跳过 CI。

远端[源码 run 47773363736](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47773363736)已实际通过 **102/102 项 Release 与 68 项 Python**，数值失败/跳过/旧复用均为零。选测、Release 和证据收据三个 job 均成功，102 个名称的计划与收据集合相同，所有来源指向本 run 的 Release。最终修正后的数值脚本由该次 CI 完整执行；本地分次覆盖和失败记录继续保留。 Python 实际分组为 36+6+6+3+4+13。根代理从原日志重新提取 receipt/Release notice，并从累计 diff 重算 102 项清单与策略指纹；每项 origin 均为 run47773363736 / preview `06fce52bdd1e5b6a5252baa875ba3273dcdd42a6`。该 preview 的 tree 为 `680c3f8377bfe43a246fa1574f5962c6c06d53e7`，与源码 head 相同，parents 为指定基线和源码 head。三份 artifact 的 ID/字节数/digest 与上传日志一致；未下载 ZIP，未声称独立读取 JUnit/Test.xml/summary 内容。源码网站 run47773363723 只完成范围判定，完整构建与草稿隔离按路径规则跳过；最终文档 head 单独验证。

按 eonsim-knowledge-capture Skill 形成[未发布算法草稿](../../website/drafts/affine-robin-traces-and-boundary-heat-balance.md)，同步架构、输入、进度、任务和知识索引。草稿保持 website/drafts/，不进入公开栏目。本节是合并前检查点；最终 head 四项必需检查和锁定 SHA 的 squash 合并事实从 PR 元数据核实，未执行项不预报通过。

## 2026-12-07 · FEM-GEN-08 仿射扩散、优先上传与闭域正定

用户再次要求直接执行下一步、优先上传代码、最后 PR 合并。核实 GEN07 已由 #102 合入 `main@f17d0f220a7c2092f3f501961d0264a1acd57b08` 且无开放 PR，从此建立隔离工作树 `codex/fem-gen-08-affine-diffusion`。材料/输入、独立 FE 参考、恢复/拒绝验证并行实现，装配和两个驱动由主任务集成；独立交叉审查未发现阻塞问题。生产代码先于测试和文档上传。

### 实现与决定

使用具体 `ScalarDiffusionLaw2D` 保存 K0/Gx/Gy，继续以 `ScalarDiffusion2D` 表示有限 SPD 点值。严格仿射对象与旧输入并存，常量法则保留原构造、缓存求值和算术。非零梯度允许非 SPD 截距和导数，只对实际使用的几何闭支撑要求严格 SPD。每个几何顶点、16 个体积分点和 4 个边积分点的检查均置于既有 geometry local_stage；先同步本地错误，再进行 tag 全局存在性检查。SPD 锥的凸性与非负 Tri3/Q1 几何形函数给出闭域依据，不能用可能为负的 P2 场形函数论证。

共用装配按点 K 形成弱式刚度，源回调与自然边界读取同一缓存。MMS 强式增加 `-div(K)·grad(u)`，显式 forcing 不计算未使用的导数和；溢出只在实际所需路径拒绝。显式 Neumann/Robin 数据已经是完整 conormal，不再乘材料。诊断边缓存顺序由 Gmsh 的 CCW 外边重排与 partition 顺序保留保证。质量历史、alpha 阶段、BDF2 接受状态、lifting、P2 整数身份和 checkpoint dataset 沿用。

任一配置 K 梯度非零即选择仿射扩散最高优先级签名，保存全部默认/规范 tag 排序覆盖的九个 K 系数及 c/r 三元组，包括未使用默认值和非本地区域。所有 K 梯度为零保持六类旧域、参数顺序和常量计算；同版六域验证与跨 GEN07 两类探针分别记录，未扩大跨版本资格。

### 真实执行与证据

锁定 PETSc 3.23.7、Open MPI 5.0.8、GNU 15.3.0、Release。正式 CMake 构建目标是 eonsim 和 verify_runtime，共 77 个任务通过；局部 verify_scalar_operators 由锁定编译器单独编译执行，另有 config.cpp 语法编译，不把它们记作 CMake 目标或 CTest。实际三项 CTest 是 runtime_mpi、scalar_materials_space、scalar_affine_reaction。新增 numerical/restart gate 各直接调用，最终成功的命令数分别为 26 和 143，不另计本地 CTest。精确有理参考 4 项、选测 35 项，共 39 项唯一 Python 检查通过。150 项 catalog/inventory 一致；全部 2779 条基线路径中，442 条显式匹配（441 条有测试/Python 覆盖）保留，没有削减旧映射。

数值 gate 13 场景含 8 个瞬态的 32 个接受步和 5 个稳态；681 个场/率比较最大差 `2.141931076948822e-10`，112 个诊断值最大差 `7.918998790046317e-12`，原门槛不变。独立 Gauss5 FE 与稠密时间轨迹由四项 Fraction 有理参考进一步约束；畸变 Q1 不声称刚度积分解析精确。P1 affine K 的中心平均可精确得到常梯度刚度，不能把此特例当作实现错误；Q1/P2、MMS 散度和边通量另有可区分错误参考。80 个分层界面 conormal 点最大差 `1.5765166949677223e-14`，两侧积分均 1.5；36 个 MPI1/2 场对最大差 `2.220446049250313e-15`。

恢复 gate 最终 95 结果/143 命令，64 命令成功、79 命令预期拒绝（52 身份、21 输入、6 几何）。新域 4 次恢复的 172 个场/率及 92 个历史值零差；六类旧域的 12 次同版恢复分别比较 516 与 270 个值，全部零差。单 rank 单例坏角点行列式约 `-0.002001`，而 Gauss4/5 最小值约 `0.09725049/0.06613370` 仍为正；奇异角点与坐标求值溢出也共同失败，不发布字段/checkpoint，原结果和分区保留。两项实际支撑合法的非 SPD 截距正对照通过。

跨 GEN07 另有 2 场景/22 命令/4 次双向恢复，602 个场/率、230 个历史值和 20 对 HDF5 dataset 共 132 值全零差，metadata/schema 精确一致。基线 binary 复用此前 GEN07 构建，候选 binary 的生产源码自正式构建起没有修改。mixed 示例复用 24 单元/25 节点网格，MPI2 两条命令成功；`u=1+x+2*y` 最大节点误差 `2.7342572650468355e-12`，独立 conormal 积分 `3.50000000000089`，阶段平衡 `-8.899547765395255e-13` 与真残量 `1.0793897281415803e-11` 分开报告。完整来源见[validation.json](../research/data/fem-gen-08/validation.json)。

### 保留的失败与验证边界

- 恢复 gate 初次在首个 prepare、任何结果产生前以返回码 -6 中止，报告 OpenMP Error #15。同期跨版本探针首次 22 命令均通过。保留原失败目录和日志，以同配置、同环境作最小 LD_DEBUG 重放成功，随后顺序完整 gate 通过；没有改源码、依赖、容差或设置 KMP_DUPLICATE_LIB_OK。锁定 libgomp.so.1 指向 libomp.so，单凭该名称关系不能认定加载了两份库；并发只是待证假设，根因仍未知。
- 初次选测 unittest 的两个 subtest 仍期待旧集合，遗漏新增两个 gate；修正预期精确集合，35 项通过。没有改成子集断言，也未减少任何旧映射。
- 数值 gate 后续审查发现诊断列条件判断可能容许缺列，最终测试改为要求全部 P1/Q1 五列和 P2 integral。对原八场日志核对 20×5+12×1 共 112 个值均存在，原日志哈希不变；本地未重跑 26 命令，最终脚本交由源码远端 CI 新执行。

未运行 Debug、旧 PETSc、本地全量、性能、收敛阶或多节点验证。范围限于现有二维空间和静态物理 XY 仿射 SPD 系数；未实现时变/非线性/更高次 K、半正定或不定扩散、新拓扑和分连通分量零空间。

### 上传与最终交付

生产本地 `94bd56931f0767dd6113e5a1bdeb7da7fd3d6401` 同树上传为 `6b2f2296b9539828f53a6f433576d7dd7d333ee2`，tree `99248bd647722010aca85908567f9a568832e01c`；验证本地 `7020545eb98c4d82ea03fd137c14122fca12d780` 同树上传为 `f5514687500557061227dc81b49249959e449f2a`，tree `3c1f509fd82dc69053fbf50533e534c082137475`。每次 GitHub API 构树核对完整 tree，移动分支时限制 expected SHA，随后 fetch 同树对齐；创建 [PR #103](https://github.com/saitoasukakawaii/EONSim-new/pull/103)。选测 JSON 上传前保留原格式，只增加依赖与 gate，没有 workflow 或保护变更。

源码 [run 47765497815](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47765497815) 的 100/100 项 Release 已全部本次实际通过，失败/跳过/旧数值复用均为零，六组 Python 实际 35+6+6+3+4+13=67 项通过；选测、Release 与收据三个 job 均成功。最终诊断列必需断言由此 run 完整执行。预览提交 `c7426000464dd09b9ad57520da9fae10a5627e34` 的 tree 与源码 head 相同，父提交精确为基线和源码 head。源网站 run 47765497842 仅完成范围判定，完整构建按路径规则跳过。文档收尾须在最终 head 核对来源复用、完整网站和草稿隔离，以及四项分支必需检查，再依据用户授权锁定 SHA squash 合并；此处保存合并前检查点，最终结果由 PR 元数据确认。

按 eonsim-knowledge-capture Skill 完成[未发布算法草稿](../../website/drafts/affine-diffusion-spd-support-and-conormal-flux.md)，同步架构、输入、进度、任务与知识索引。草稿不进入公开网站栏目。

## 2026-12-07 · FEM-GEN-07 仿射反应、优先上传与独立验收

用户要求直接开发下一步并优先上传代码、最后 PR 合并。重新读取 GitHub main、任务队列和工作规范，确认 GEN06 及文档补充已由 #100/#101 合入 `51e1916007040269653c1e560a30a94ee3b26769`，无开放 PR；从该基线创建隔离工作树 `codex/fem-gen-07-affine-reaction`。材料/配置、独立数值、恢复/拒绝验证并行实现；两次只读交叉审查未发现阻塞问题。

### 实现与决定

`ScalarReaction2D` 与已有容量/扩散值类型并列，保留具体 API，不新增通用材料框架。零梯度必须非负；非零梯度允许负截距，实际反应支撑在 solve 的 geometry local_stage 检查。角点非负论证使用 Tri3/Q1 几何形函数，不误用可能为负的 P2 场基。16 个积分点的 r 缓存同时用于矩阵、MMS 和 P1/Q1 阶段诊断；反应不进入 reference 历史，也不生成 grad(r)。全 Neumann 在同步局部错误与标签存在性之后对实际正积分点反应归约。新身份优先于仿射容量，保存完整 K/c/r 默认及排序覆盖，包括未使用默认值；旧零梯度保留所有历史域。

### 真实验证与归档

锁定 PETSc 3.23.7、Open MPI 5.0.8、GNU 15.3.0、Release，构建 eonsim/verify_scalar_operators/verify_runtime 成功。实际 CTest 为 runtime_mpi、scalar_operator_oracles、scalar_reaction、scalar_affine_capacity_restart 四项；新 numerical/restart gate 各直接运行一次，不另计 CTest。精确有理矩阵参考 3 项、增量选测 34 项 unittest 通过。源码/命令/binary/锁/原始日志 SHA256 及各结果汇总见[validation.json](../research/data/fem-gen-07/validation.json)。

新数值 gate 11 场景/24 命令：7 个瞬态场景有 28 个接受步，加 4 个稳态场景；520 对场/率最大差 3.1664448840729165e-11。显式载荷与 MMS 并用，独立五点 FE oracle 能区分单元中心取值、忽略梯度、省略反应及错误历史加权。负截距的平移域、零边界正内部、仅 rank 1 单例反应区和未使用默认被零覆盖均有实际场景。P1/P2 精确参考与畸变 Q1 的全部局部反应矩阵项由有理多项式积分另行校验。

恢复 gate 的 55 项结果/97 命令包括新仿射域四次恢复、五类旧域的十次零梯度同版恢复，以及 41 条预期拒绝；跨 GEN06 两场景另执行 22 命令、四次双向恢复。后者 602 个场/率、230 个历史值、20 对 dataset 的 132 个值全零差；完整 metadata/schema 一致。未把同版归一化冒充跨版本范围。单 rank 负角点约 -0.001，但独立 Gauss4/5 最小值仍为 0.10073737580974751/0.06826483788249038，证明只检查内部积分点会漏错。失败无字段/checkpoint 发布，原接受结果及分区不变。未使用容量 fallback 的完整序列化经源码审查，本轮未另作该特定动态用例。

mixed 示例复用原网格，16 Tri3+8 Quad4、25 节点、MPI2，独立输出积分 integral(r*u)=1.0000000000000033，真残量 1.9505680073109146e-12。stage_flux_balance=-0.007608626901327353 来自重构边界梯度，是独立诊断；没有将它误作弱式源汇误差。没有测试新收敛阶或性能，也没有扩展到时变、非线性反应与分连通分量零空间。

### 过程中的错误与修正

- 首次数值脚本启动误填不存在的 MPI 路径，在任何 MPI 求解前失败。按 CMakeCache 中实际锁定路径纠正，首次实际数值运行全部通过；启动失败记录单独保留，未计入成功命令。
- 材料局部独立编译首次列入两个不存在的 .cpp（对应实现实际位于头文件），改用真实源码后通过；正式锁定 Release 构建首次成功。
- Git 命令行推送因缺少 HTTPS 凭据失败，改用已授权 GitHub 连接器创建同树提交/分支。初次全文件读取超过输出预算，调整为有界分片后逐文件长度及完整 tree 核验；没有修改代码规避上传。
- 构建完成后仅修正 reactions 字段的一条说明注释，没有改动可执行 token；原 binary 的证据对应同一实现，收据明确记录该差异。

### 上传与 PR 接续

先将本地 `5a42b02804d4499658c79bd94e3664daf2deb191` 的同树生产代码上传为 `2ecfaec43ad14d0e794ff71c5d94362bef6244df`（tree c3461e40003710f855d0e1e856a0949e996e575f），后将本地 `dc4196a29b6834d961e10d5ad2bbdaa365018fd5` 的同树测试/示例上传为 `2a65ee6f806092f7306623921d86f12f79d5debc`（tree af326f60bf6731bdc345bc58c48a411ebf7b74be），再创建 [PR #102](https://github.com/saitoasukakawaii/EONSim-new/pull/102)。实际源码选测 run 47759771619 的预览提交 00838b63e8b15782849cf279ca17be369d2a76a8 的 tree 与上传源码相同，父提交精确为基线和源码 head。已从原始 job 日志核实 65 项 Python 与 98/98 项 Release 全部通过，失败、跳过、旧数值复用均为零；98 个选测名称与结果/收据覆盖一致，全部 origin 指向本次 run 和预览提交。已读取三个 artifact 的 ID、大小和 digest，未声称下载 ZIP。源码网站 run 47759771596 只完成范围检查，按路径规则跳过完整构建；草稿提交后必须重新核对完整网站和隔离步骤。此文档为合并前检查点，最终 head 与合并事实跟踪 PR 元数据。

按 eonsim-knowledge-capture Skill 形成[未发布草稿](../../website/drafts/affine-reaction-and-nonnegative-cell-support.md)，知识索引同步。选测文件仅增加依赖与新 gate，148 项 catalog/inventory 一致、437 条历史映射覆盖未减少；没有改变 workflow、保护、容差或跳过 CI。该 PR 最终 head 满足四项必需检查后，按用户已明确授权锁定 SHA 合并；合并事实由 GitHub 元数据确认。

## 2026-12-07 · FEM-GEN-06 工作区恢复、优先上传与 PR 接续

用户已明确允许将本次改动公开上传至 `saitoasukakawaii/EONSim-new`，并要求重新接续 FEM-GEN-06、优先上传代码、最后完成 PR 合并。此前两次自动审批拒绝的原始记录保留在下节和验证归档的 `delivery_history`；该公开授权阻塞现已解除。

中间会话无法访问上一轮的开发目录，因而只做只读恢复检查并报告源码尚未在远端。本轮实际工作区重新可读，确认原实现 `fdeef04685f63b743fa39c3450e2ad4eae7807da`、原文档 `0dfcfdb67a2a9354b40b4c546afc52a5d2d31686`、完整 patch 和原始数值证据均保留。根代理与独立代理逐字节核实 16 源码文件、33 条/31 个独立证据文件指纹、新数值/恢复/跨版本 commands/results、两个完整探针及 GEN05/06 双二进制身份。所有内容与原归档一致；直接接续已有真实实现，没有根据摘要另写替代实现。复用原 6 项唯一 CTest 和 33 项 Python 通过证据，本轮未重新运行本地数值或 Python。

先通过 GitHub connector 上传源码树，远端得到实现 `63cd861f73f98e9443d80d33f3537b45e81473f3`，tree `c174320bbd45188854f826680511b5cbc6837d7d`，唯一父提交仍为 `d8571036491501dc73b39cea4126320d5c1e6c3d`。随后 fetch 该远端提交，本地 Git 确认它与原实现完整 diff 为空。再创建 [PR #100](https://github.com/saitoasukakawaii/EONSim-new/pull/100)，包含 16 文件、922 行新增、54 行删除。未修改源码、容差、分支保护或工作流。源码远端 CI 已完成并核验，随后只补文档。

实现提交 `63cd861f73f98e9443d80d33f3537b45e81473f3` 的[源码增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47754037574) 已实际通过 **96/96 Release CTest、61/61 Python**，0 数值跳过、0 历史复用。plan/summary/selected-inventory/JUnit/CTest dashboard/receipt 六路 96 项名称集合相同，全部来源指向本 run 与 checkout `70f53398abcbd68acfac6c892d1640a69656fad5`，其 tree 与源码相同；合并预览的父提交精确为基线与源码 head。三个 artifact ZIP 的字节数和 SHA256 与 API 元数据相符，运行时锁一致。远端 JUnit 实际记录新增 affine gate 的 6 场景/12 命令（1.41102 秒）、restart 的 33 项结果/43 命令（6.45282 秒）；精细误差仍引用原本地独立证据。源码阶段网站任务只执行范围判定，完整构建与隔离步骤跳过。[PR #100](https://github.com/saitoasukakawaii/EONSim-new/pull/100) 已合并，其 96 项数值与 61 项 Python 资格固定于上述源码 run。后续文档独立成 PR，不改变已验证源码，按纯文档范围预期 required/new numerical 均为 0；不将源码资格计作跨 PR 复用。完整网站、Markdown、草稿隔离、最终 head 四项保护检查及合并事实见该文档补充 PR 的记录。

只读审查现有自动合并控制器确认，源码 PR 中的 `scripts/cloud/selection.json` 命中 `scripts/cloud/` 路径人工审查 hold。这只是控制器的静态规则审查，不能据此推断其他授权账户不会合并。远端 API 实际记录 PR #100 于 2026-12-07T05:27:49Z（北京时间 13:27:49）由账户 `saitoasukakawaii` 合并为 `9362bd2c2ab80f9400b73ad1d7a44b7afb69dd88`，随后源码分支被删除；本轮代理没有发起该源码 PR 的合并。合并提交唯一父为原基线 `d8571036491501dc73b39cea4126320d5c1e6c3d`，完整 tree 与已验证源码相同，main 四项保护及 everyone enforcement 未变。

文档树上传后更新旧分支时收到 GitHub 查询错误；立即只读复核，确认此时源码 PR 已合并且分支已删除，没有强制更新或重建旧分支。此前创建的文档 commit `5297b9d555266accfd343cd6ab7b0d170621d2a5` 未绑定分支。改为从最新 main `9362bd2c2ab80f9400b73ad1d7a44b7afb69dd88` 创建独立纯文档补充 PR，只提交 8 份文档与证据文件；源码 16 文件保持不变。新 PR 的 required/new numerical 应为 0，既有 96 项保留为 PR #100 的独立源码资格，不冒充跨 PR 复用。最终完整网站、Markdown、草稿隔离和四项必需检查，以及锁定 head 的合并结果，记录在对应补充 PR；不改变保护或控制器。

## 2026-12-07 · FEM-GEN-06 静态物理坐标仿射容量

用户要求直接进入下一阶段。先核实 GEN05 的 PR #99 于北京时间 12:11:03 合入 `d8571036491501dc73b39cea4126320d5c1e6c3d`，从该基线建立 `codex/fem-gen-06-affine-capacity`。本地实现提交 `fdeef04685f63b743fa39c3450e2ad4eae7807da`，tree `c174320bbd45188854f826680511b5cbc6837d7d`；16 个实现/测试/示例文件，共 922 行新增、54 行删除。本节只记录本地新执行证据；本次公开上传被自动审批阻止，PR、远端 CI 和合并尚未执行。

### 实现与审查决策

在现有 `ScalarDiffusion2D` 同一头文件加入具体容量值类型 `ScalarCapacity2D`。旧正数与严格的 `{constant, gradient: [gx, gy]}` 映射并存；所有系数有限，零梯度规范化后要求正数。非零梯度允许负截距，由实际单元支撑决定有效性；地区覆盖完整替换容量定律。没有添加通用材料框架、时变回调或隐式向 double 的转换。

物理坐标容量为 `c0+gx*x+gy*y`。Tri3/P2 使用直边三角形的几何重心坐标，Q1 使用非负几何形函数，仿射 c 因此也是角点值的凸组合；只要有效几何的所有角点严格正有限，数学上的整个闭单元为正。P2 场基函数可能为负，不参与这个几何论证。生产准备先检查实际角点，再在既有积分顺序缓存每个 `c_q`；后者也显式检查正有限以捕获实际浮点求值溢出。检查放在原 geometry local_stage 内，在既有 MPI 标签集合操作前共同拒绝，不新增 collective。未使用 fallback 不在虚构区域上求值，但仍属于完整配置身份。`-prepare` 对容量仅做语法/系数检查，solve 才验证容量的实际网格支撑；既有网格有效性检查和分区行为不变。

共享装配向 source evaluator 传递同一缓存 c_q。矩阵、历史质量载荷、MMS 源项和既有 P1/Q1 stage rate 诊断统一使用 c_q；r 仍只进入反应矩阵，时间状态接受/重试协议不变。零梯度走原单元容量除 effective_dt 的位置和旧签名序列；任一配置含非零梯度则进入 `scalar2d-affine-capacity-v1-` 或 `scalar-p2-affine-capacity-v1-`，记录完整 K/c/r 默认及区域声明，包括未使用 fallback 与冗余覆盖。+0/-0 规范化，checkpoint dataset 不变。每单元容量缓存增加 16 个 double，容量描述符增加两个梯度 double；没有性能或内存收益实测。

### 实际构建和数值验证

锁定 PETSc 3.23.7 Release 构建成功；6 项不同 CTest 均只运行一次并通过：`scalar_operator_oracles`、`scalar_capacity`、`scalar_capacity_restart`、`scalar_reaction`、`scalar_affine_capacity`、`scalar_affine_capacity_restart`。新增两个 gate 的 JUnit 时间为 1.5915 秒和 8.15738 秒。33 项 Python 选测测试通过；146 项 CTest inventory/catalog 一致，434 条原测试映射路径覆盖不减。没有调整门槛或重新运行已经通过的数值项。

独立解析 oracle 给出 c=1+x+2y 的 P1/P2/Q1 有理质量/历史矩阵，并在物理平移后改用负截距检查相同结果；畸变 Q1 梯形单独用精确多项式积分验证加权质量，未把其一般映射刚度误当多项式积分。独立稠密轨迹 gate 的 6 场景、12 prepare/solve 命令、24 接受步覆盖 BDF2/alpha、非零 D/N/Robin、MMS、区域标量/仿射混合及 K/c/r 组合。416 个字段/率对最大差 3.185229857649574e-11，80 个诊断值最大差 1.1022294188478554e-12；8 个实际输出储量点对 E=5+t 最大差 1.7763568394002505e-15，36 个 MPI1/2 对最大差 3.1086244689504383e-15。P1/Q1 2e-9、P2 2e-8 门槛不变，整数身份保留到超过 2^53 的节点。

六场景的参考中心采样误差范围为 0.0037064997491391694 至 0.24470943483490615；五个合法场景忽略梯度误差范围为 0.031773335369612354 至 1.22620230370908。这些是只修改独立参考质量矩阵的灵敏度检查，不能称作生产故障注入。负截距场景不求解非正常数容量反例。MMS 为离散/源项一致性证据，不构成空间或时间收敛阶研究。

恢复 gate 首次 33 项结果、43 命令通过，其中 14 命令成功、29 命令按预期以非零码拒绝。Q1-alpha/P2-BDF2 的 4 次正常/名称别名恢复在 172 个场/率值和 92 个历史值上零差，断点前 86 个场/率与 46 个历史也零差。12 项签名变化拒绝覆盖未使用默认值、区域定律及既有 K/r；13 项无效配置拒绝；4 项实际单 rank 几何拒绝覆盖 P1 零角点、P2 负角点和两空间有限系数求值溢出。实际 singleton 区域只在 rank 1 有一个单元，rank 0 没有；角点非法时 Gauss4/5 内部仍为正，证明仅检查内部积分点不足。两项合法对照成功，拒绝不发布字段或检查点；签名拒绝复用原输出目录并核对保护文件，其他非法配置/几何例使用新目的目录，二者没有混淆。

保留 GEN05 二进制 SHA256 `292911bf54cbde2a5dd8e6bdba15b22e1e14f3dc1bc286e59597f75dca59d79a`，其构建源码与 main 基线的相关实现/build/test/config 文件一致。新零梯度跨版本探针覆盖 Q1-alpha 旧容量域与 P2-BDF2 旧反应域，均为 MPI2、固定旧版准备的分区。两个场景新执行 22 命令：GEN05 2 prepare+6 solve、GEN06 6 solve、8 h5dump。602 个字段/率、308 个历史及 20 对 dataset 共 132 值全零差；4 次双向恢复、manifest、签名和整数元数据精确相同，原文件与双方二进制保持不变。探针完整源码及原始当时 dirty/source 元数据收入归档，未追改运行历史。

新增 mixed P1/Q1 可运行示例使用 c=1+x+2y、初值 2、单位源项、全 Neumann 零通量，24 单元/25 节点，MPI2 四个接受端点为 .03/.08/.10/.14。实际 VTU/PVD 读取后独立 Gauss5 积分得到 ∫c=2.5、E0=5、E(t)=5+t；终值 5.139999999999994，四点最大误差 6.217248937900877e-15，BE/变步 BDF2 储量率误差最大 4.598543767997398e-13。最终日志的物理 FE 边界梯度通量约 .002256073796911784、stage_flux_balance 约 -.002256073797067215、true_residual 约 1.8588248594322246e-10，是不同定义的量。独立 checker 验证体积储量、BDF 储量率、身份及场积分；它只保存边界梯度通量日志，没有独立重积分该边界通量。求解器使用原相对收敛准则，不能把 true_residual 报成低于绝对 1e-12。

主要实际构建/验收命令如下；原日志、JUnit、source/binary SHA、完整恢复和跨版 argv 见[结构化归档](../research/data/fem-gen-06/validation.json)。普通 Python 选测使用执行器默认解释器，CTest 使用锁定环境的 Python 3.15.2。

```sh
source /workspace/scratch/0d5888815205/eonsim-env.sh
cmake --preset release -B build/fem-gen-06-release -DBUILD_TESTING=ON -DEONSIM_VERIFY_LOCKED_RUNTIME=ON -DEONSIM_ENABLE_OPENMP=ON -DEONSIM_BLAS_LAPACK_PROVIDER=OPENBLAS -DCMAKE_PREFIX_PATH="$EONSIM_ARCH_DEPS" -DEONSIM_PETSC_ROOT="$EONSIM_ARCH_DEPS"
cmake --build build/fem-gen-06-release --target eonsim verify_scalar_operators --parallel 4
ctest --test-dir build/fem-gen-06-release -R '^(scalar_operator_oracles|scalar_capacity|scalar_capacity_restart|scalar_reaction)$' --output-on-failure --output-junit /workspace/scratch/758429c874c8/fem-gen-06-regression.xml
ctest --test-dir build/fem-gen-06-release -R '^scalar_affine_capacity$' --output-on-failure --output-junit /workspace/scratch/758429c874c8/fem-gen-06-affine-capacity.xml
ctest --test-dir build/fem-gen-06-release -R '^scalar_affine_capacity_restart$' --output-on-failure --output-junit /workspace/scratch/758429c874c8/fem-gen-06-affine-capacity-restart.xml
python -m unittest discover -s tests -p test_ci_selection.py -v
```

### 提交整理与交付阻塞

源码提交前发现用通用 JSON pretty-printer 写选测策略导致无关格式变化。按基线单行对象风格恢复，仅保留两个测试定义和三个映射规则，共 5 条新增行；解析后的 JSON 与已通过测试的策略严格相同，144 个旧测试定义和 155 个旧规则完整保留。格式前 SHA256 d6a70418a9dbec0239d7b1e440831cd5b22c31b56e790973584bfc2ada41f6e7，最终为 5a6073daa940581a0afb7b713a8cd1784d07391e1cf47f9463acca0e75da3439。保留原覆盖证明并追加语义等价记录；没有为纯格式或提交号变化重跑数值。只 amend 本次未发布源码提交。

GitHub connector 的 create_tree 上传遭自动审批拒绝，理由是未有显式授权将本次新增源码公开到指定仓库。随后只读核实该目的地为配置中的公开 origin `saitoasukakawaii/EONSim-new`，当前连接有 push/admin 权限，上一阶段 #99 已在同一仓库合并，受保护 main 未改变，16 个源文件新增行未命中凭据格式。按审批提示完成这些核实后正常重试，仍被拒绝，审核明确不接受一般开发授权或 AGENTS 派生授权替代针对该公开目的地的分享确认。因此停止上传，未创建远端分支/PR、未运行远端 CI、未合并、未变更保护规则；没有换通道绕过拒绝。待用户明确同意公开上传后接续当前同树源码，再按最新 head 四项保护门槛及锁定 SHA 合并流程完成。

遵循 eonsim-knowledge-capture Skill 的 algorithm-note 模板完成[未发布草稿](../../website/drafts/affine-capacity-and-positive-cell-support.md)，同步输入文档、离散契约、知识索引、进度和队列。独立代理交叉审查新数值参考与恢复/拒绝脚本，主代理复审生产 diff；未发现阻断项。环境为 PETSc3.23.7/OpenMPI5.0.8/GCC15.3.0，每 rank 单线程，候选 binary SHA256 `73166911b873f6c07dc41c0227a0129446bbd263fc7faf26fe3419cd33f61989`。未运行 Debug、旧 PETSc、全量、性能或新收敛阶研究。

## 2026-12-07 · FEM-GEN-05 静态区域反应与实际 Neumann 定解

用户要求直接进入下一阶段。核实 #98 于北京时间 11:30:13 合入 `c3007380e88b015986564b564fb23ad65e4ca314`，从干净主线领取队列中的反应项候选并创建 `codex/fem-gen-05-reaction`。实现提交 `10bccaa49642b9d48317e61ca80bbfdf9be4d396`、tree `61da93dfb104482273a2575b40e2553723e239e2` 已推送 [PR #99](https://github.com/saitoasukakawaii/EONSim-new/pull/99)。独立生产审查、离散参考、恢复/拒绝和跨版本兼容分别完成。

方程为 `c*u_dot-div(K*grad(u))+r*u=f`。新增默认零、有限非负的 reaction 与独立 reaction_regions；K/c/r 各自默认回退，准备期缓存本地单元 r，按配置标签排序并集统一检查存在。关键约束是旧质量参数同时控制矩阵与 reference RHS，不能简单将 r 加到该参数；局部 kernel 使用独立反应系数，仅增加矩阵，旧 r=0 路径跳过新增乘加。制造源项增加 r*u，P1/Q1 的反应积分使用 solved stage 场，历史和 checkpoint dataset 不增加反应状态。

稳态全 Neumann 的判断使用实际系数。正默认值可能被全部实际区域的零覆盖替代，另一个 rank 也可能独占所有正反应单元；因此在统一区域检查之后，仅对稳态全 Neumann 的反应声明归约实际 `any(cell_r>0)`。这个事实统一控制相容性检查、常数零空间及解/MMS 的减均值；原连通域范围保持。新反应签名域记录完整 K/c/r 默认与规范覆盖，包括冗余零声明和实际未使用的默认值。+0/-0 统一，默认零与空映射继续走 GEN04 身份序列。

Release 新构建与 6 项唯一 CTest、32 Python 检查通过。局部算子的有理质量/刚度矩阵验证新增 r*M 且历史 RHS 不变。独立反应 gate 首次10场景/22命令通过，6条四步轨迹加4个稳态，共28个接受状态；484个字段/率对最大差5.761169319384862e-11、36个MPI对最大差1.5543122344752192e-15、88个诊断值最大差3.869793374633446e-12。两条绝热轨迹和两个稳态的实际输出重积分共10点，汇项平衡最大9.636735853746359e-14。参考独立组合M/K/R、端点alpha和标准变步BDF2，不调用生产装配/时间公式。去除参考R的对照只证明夹具灵敏度，不是生产故障注入；没有空间/时间收敛阶主张。

单例P2反应区在rank0/1的实际计数为0/1，两者均有普通材料单元，证明全局定解不能依赖本地存在。P1/P2的默认r=7被两区零覆盖后，实际仿射解按FE体积零均值恢复，不相容source=1均被正确拒绝。恢复gate首次26场景/37命令通过：5次正常、别名或旧域显式零恢复的208个字段/率和116个历史值零差；10个签名拒绝保持原检查点/输出/分区不变；13个非法输入未发布字段或检查点。

已有GEN04 binary保留不动，SHA256为61158692c2a5832fc4efd07336010320a7fedff238f7999a850f8743a2aefce7。其实际源码b9d61323与合并基线c3007380的相关实现/build/test/selection/环境文件经git diff确认相同。原GEN03命名的兼容探针本次新执行3场景/31命令；1,810个快照字段、340个历史值和25对HDF5 dataset共350值均零差，6次双向恢复成功。该历史任务名不代表引用旧运行。

为覆盖GEN04新容量签名域，另以Q1-alpha/P2-BDF2两个MPI2场景新执行22命令（14准备/求解、8 h5dump），新版显式reaction=-0.0/空映射、旧版省略反应。602个快照字段、308个历史值及20对dataset共132值均零差，4次双向恢复成功，整数metadata/签名和manifest精确相同；临时探针全文、身份和命令收入结构化证据，不修改既有注册测试。

新增可运行 mixed P1/Q1 分层稳态例，全Neumann、r左1右4、source=1。MPI2实际积分 ∫r*u=1.0000000000000044，与单位源项误差4.440892098500626e-15；∫u=.41016327065087216，场值范围.37351625673433947至.44752922308757104。实际FE边界梯度重构给出通量-.005595450885184511，因此stage_flux_balance=.0055954508851889795。它反映另一种离散通量重构，不能要求与弱式自然边界平衡或KSP残量相等；本次没有为让该诊断归零而修改通量定义或求解器。

主要实际命令（每条数值gate只运行一次；Python选测在精化独立脚本依赖后重跑）：

```sh
source /workspace/scratch/0d5888815205/eonsim-env.sh
cmake --preset release -B build/fem-gen-05-release -DBUILD_TESTING=ON -DEONSIM_VERIFY_LOCKED_RUNTIME=ON -DEONSIM_ENABLE_OPENMP=ON -DEONSIM_BLAS_LAPACK_PROVIDER=OPENBLAS -DCMAKE_PREFIX_PATH="$EONSIM_ARCH_DEPS" -DEONSIM_PETSC_ROOT="$EONSIM_ARCH_DEPS"
cmake --build build/fem-gen-05-release --target eonsim verify_scalar_operators --parallel 4
ctest --test-dir build/fem-gen-05-release -R '^(scalar_operator_oracles|scalar_assembly|scalar_capacity|scalar_materials_failure)$' --output-on-failure
ctest --test-dir build/fem-gen-05-release -R '^scalar_reaction$' --output-on-failure
ctest --test-dir build/fem-gen-05-release -R '^scalar_reaction_restart$' --output-on-failure
python -m unittest discover -s tests -p test_ci_selection.py -v
python tests/verify_scalar_assembly_compatibility.py --baseline build/fem-gen-04-release/eonsim --baseline-commit b9d61323ab0f6f70799334d03979fd14d0541811 --executable build/fem-gen-05-release/eonsim --mpiexec "$EONSIM_ARCH_DEPS/bin/mpiexec" --work /workspace/scratch/758429c874c8/fem-gen-05-compatibility
```

环境为PETSc3.23.7、OpenMPI5.0.8、GCC15.3.0、CTest Python3.15.2、每rank单线程；候选binary SHA256为292911bf54cbde2a5dd8e6bdba15b22e1e14f3dc1bc286e59597f75dca59d79a。144项CTest inventory/catalog精确一致，431条完整基线测试映射路径覆盖保留。普通独立Python选测使用执行器默认解释器，远端版本/分组另以实际CI日志记录。没有数值失败、容差调整、Debug/旧PETSc/全量或性能运行；首次读取inventory时未激活环境导致ctest不可定位，激活已有环境后仅重新读取inventory，没有重跑数值。

按照仓库 eonsim-knowledge-capture Skill 的algorithm-note模板形成[未发布算法草稿](../../website/drafts/regional-reaction-and-neumann-anchoring.md)，区分弱式推导、源码、独立数值与未测性能。[结构化证据](../research/data/fem-gen-05/validation.json)保存原始测试结果、命令、SHA、跨版探针及示例差异。实现提交 `10bccaa49642b9d48317e61ca80bbfdf9be4d396` 的[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47745259936) 已实际通过 **94/94 Release CTest、60/60 Python**，0 数值跳过、0 历史复用。plan/summary/selected-inventory/JUnit/CTest dashboard/receipt 六路 94 项名称集合一致，全部来源指向本 run 与 checkout `e5724262ae88415455f3adaa3e2d363d484de945`，其 tree 与实现相同。三个 artifact ZIP 的字节数与 SHA256 已按 API 元数据核对；远端 JUnit 实际报告新增 reaction 10 场景/22 命令、restart 26 场景/37 命令。源码阶段网站任务仅执行改动判定，构建步骤跳过；最终文档 head 仍需完整网站检查。精细误差继续引用本地独立证据。文档收尾不改变已验证源码，最终 head 的四项必需检查及锁定 SHA 合并状态以 PR #99 为准。

## 2026-12-07 · FEM-GEN-04 区域容量与瞬态独立验收

用户要求直接执行下一阶段。通过 GitHub 核实 #97 已于北京时间 10:47:41 合入 `c6a8d7ee4fa1fb99e04bfd834fc02b05673987f1`，在干净基线上创建 `codex/fem-gen-04-capacity`，领取区域静态容量这一具体切片。实现 `b9d61323ab0f6f70799334d03979fd14d0541811`、tree `1c625d8bbded884db36e1767608d342f97be3190` 已提交 [PR #98](https://github.com/saitoasukakawaii/EONSim-new/pull/98)。独立生产审查、稠密 FE oracle 和恢复/非法输入验证并行完成。

容量只改变 `c(x)*u_dot`。新增独立 capacity_regions，保留原扩散 regions 格式；每单元缓存 c，排序 K/c 标签并集统一做存在性归约，不按本地是否含该区域决定 collective。质量矩阵与历史载荷继续使用同一个 c/effective_dt，避免改写为 c*(1/effective_dt) 造成旧路径舍入变化。MMS 和 P1/Q1 阶段容量率/源积分同步改用单元 c。历史仍是 u/du_dt，原 integral 仍是 ∫u；储能量 ∫cu 由独立外部积分检查。新容量域同时记录完整 K/c 配置，旧无覆盖域保持逐字参数序列和前缀。

最重要的验证设计是防止自洽假通过：若生产质量矩阵与 MMS 同时误用 fallback c，简单解析 patch 可能看似正确。因此独立代码用 Gauss5 重组一致 M/K/Robin/载荷，自由子矩阵 lifting、普通稠密消元及 endpoint 形式 alpha/标准变步 BDF2 计算参考轨迹；实际输出场另核对绝热 E=7+t，并要求故意忽略区域质量的参考轨迹显著不同。该反例是 oracle 灵敏度检查，不是生产二进制故障注入。

实际构建采用 PETSc 3.23.7 / Release / Open MPI 5.0.8 / GCC 15.3.0，每 rank 单线程，最多 MPI2。4 项唯一 CTest、31 Python 通过，142 项 inventory/catalog 一致，427 条基线已映射路径覆盖不减。既有装配与材料非法输入两项通过；capacity 最终 6 场景/12 命令/24 步中 416 场/率数值对最大差 7.423128778327737e-11，MPI 对照最大 2.220446049250313e-15，储能最大 5.329070518200751e-15。

第一次 capacity gate 已成功。复核发现本次新增的 K/c 标签并集只被单独系数场景间接覆盖，于是在既有 P2 BDF2 例中加入 K 独有 tag10 和 K/c 交叠 tag20，独立 dense oracle 按单元解析 K。场景总数与门槛均不变；保留第一次 184 个原始文件、脚本、stdout/JUnit 及逐文件 SHA 清单，再次执行该唯一 gate 通过。公共 make_problem AST 不变，不重复运行已不受影响的恢复 gate。

恢复 gate 的 20 个结果、29 条命令一次通过。Q1-alpha/P2-BDF2 共 4 次正常与名称别名恢复零差；7 个配置身份变更、10 个非法容量/区域拒绝均验证原 checkpoint、已接受输出和输入分区不变。P2 单例材料区域实证两个 rank 的 tag20 单元数分别为 0 和 1。旧已构建 FEM-GEN-03 二进制保持不动；3 个四步跨版本场景的 31 条新命令通过，1,810 对快照字段、340 对历史、25 对 checkpoint dataset 全部零差，6 次双向读取对方检查点恢复成功。基线实际实现 2852a887 的相关源码与合并 c6a8d7e 经 git diff 确认相同。

新增可运行 mixed P1/Q1 分层示例。初次示例使用 nominal dt=.03、steps=4，TimeStepper 正确将终时定为 .12，故第四步被截短；外部检查误按 .14 比较，产生 0.02 的储能目标差。实际四个时刻的储能都守恒。只把示例 nominal dt 修正为 .035（目标终时 .14），保留原输入/日志/失败记录，复制到新目录重新准备与求解；最终四步 E=7+t 最大误差 1.1546319456101628e-14。没有修改求解算法或放宽数值阈值。

本地验收命令与完整指纹见 [结构化记录](../research/data/fem-gen-04/validation.json)。主要命令：

```sh
source /workspace/scratch/0d5888815205/eonsim-env.sh
cmake --preset release -B build/fem-gen-04-release -DBUILD_TESTING=ON -DEONSIM_VERIFY_LOCKED_RUNTIME=ON -DEONSIM_ENABLE_OPENMP=ON -DEONSIM_BLAS_LAPACK_PROVIDER=OPENBLAS -DCMAKE_PREFIX_PATH="$EONSIM_ARCH_DEPS" -DEONSIM_PETSC_ROOT="$EONSIM_ARCH_DEPS"
cmake --build build/fem-gen-04-release --target eonsim --parallel 4
ctest --test-dir build/fem-gen-04-release -R '^(scalar_assembly|scalar_materials_failure)$' --output-on-failure
ctest --test-dir build/fem-gen-04-release -R '^scalar_capacity$' --output-on-failure
ctest --test-dir build/fem-gen-04-release -R '^scalar_capacity_restart$' --output-on-failure
python -m unittest discover -s tests -p test_ci_selection.py -v
python tests/verify_scalar_assembly_compatibility.py --baseline build/fem-gen-03-release/eonsim --baseline-commit 2852a887437292fe0f7ff2ed11cbae0c2cab9b9b --executable build/fem-gen-04-release/eonsim --mpiexec "$EONSIM_ARCH_DEPS/bin/mpiexec" --work /workspace/scratch/758429c874c8/fem-gen-04-compatibility
```

按照仓库 eonsim-knowledge-capture Skill 新增[未发布草稿](../../website/drafts/regional-capacity-and-transient-conservation.md)，说明储能、时间层、签名及独立验证的区别。未新增一般材料框架、时变容量或材料历史；未运行 Debug、旧 PETSc 或全量检查，未测性能、未验证新收敛阶。源码远端资格见下段；四项最终门槛与合并状态以 PR 实时记录为准。

实现提交 `b9d61323ab0f6f70799334d03979fd14d0541811` 的[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47740298063) 已实际通过 **92/92 Release CTest、59/59 Python**，0 数值跳过、0 历史复用。plan/summary/selected-inventory/JUnit/CTest dashboard/receipt 六路 92 项集合一致，全部来源指向本 run 与 checkout `85d269d0934885284172256bb524dd8f8a5bacb6`，其 tree 与实现相同。三个 artifact ZIP 的字节数与 SHA256 已按 API 元数据核对；远端 JUnit 实际报告新增 capacity 6 场景/12 命令、restart 20 场景/29 命令。精细误差继续引用本地独立证据。文档收尾不改变已验证源码，最终 head 的四项必需检查及合并状态以 PR #98 为准。

## 2026-12-07 · FEM-GEN-03 共享装配与约束

用户要求直接执行下一阶段。先通过 GitHub 核实 #96 已合入 `3304fc5898063237de5c33d4d745bd0cb09ad26f`，创建独立 `codex/fem-gen-03-assembly` worktree，并复用锁定依赖；旧 FEM-GEN-02 已构建二进制保持不动。代码审查确认 `LinearSystem` 已提供对称非零 lifting 与零空间，不再引入新的代数策略类。独立审查、MPI 故障测试和跨版本验证分别并行完成。

新增 physics 私有装配计划与工作区，两条真实驱动保留具体 source/flux evaluator，避免改变 P2 边向量表达与 P1/Q1 单位法向表达的浮点次序。缓存原序几何/trace/代数编号和 owned 约束来源；每次尝试完整清零贡献，源项/自然边界用 stage 时间，Dirichlet 仍从 endpoint 映射，试算缓冲不提交时间历史。P1/Q1 从即时插入变为 O(local cells) 暂存，获得与 P2 一致的数据错误同步边界；没有实测加速或内存收益。

审查发现一处非显然的准备次序问题：外边 owner 不一定拥有它的端点。若在同一个本地阶段同时检查缺外边 BC 与查询 owned 端点标签，另一个 rank 的 `map::at` 可能抢先成为首错误。已把 owned 约束支撑放在全部 rank 完成几何检查后的独立阶段；没有依赖 METIS 固定分配，也没有修改分区文件。该问题在数值验证前修正，只重编受影响目标。

实际执行 PETSc 3.23.7 Release 构建，4 项唯一 CTest（scalar_assembly、scalar2d_space、scalar_p2_verification、scalar_p2_failure）和 30 项 Python 选测/收据测试全部通过。没有数值失败或失败后重试。140 项 CTest inventory 与选测 catalog 一致，423 条完整基线已映射路径覆盖不减。新增测试通过真实输出确定单边与单角点 owner：三空间 MPI2 的非零 D/N/Robin 张量仿射解通过独立五点积分，9 个局部自然数据溢出、角点冲突和缺外边条件拒绝例均在预期 rank/phase 报错，0 输出/0 checkpoint，输入分区不变。

跨版本脚本显式使用基线 binary `49376483...` 和候选 `3fd906c8...`，本次新执行 31 条命令。基线构建来源为 `574ac73`，与 main `3304fc5` 的 src/include/cmake/tests/selection/cases 比较为空。三个四步场景分别为 P1 区域张量 generalized-alpha/MPI1、扭曲 Q1 张量 alpha/MPI2、P2 区域张量 BDF2/MPI2，包含 >2^53 的整数节点身份。30 对快照的 1,810 个字段标量、340 个历史值和 25 对 HDF5 dataset（350 个值）均零差；6 次双向恢复零差，原检查点、输出与分区不变。endpoint Dirichlet 最大误差 6.0393e-11，小于原 2e-9 门槛。区域场景是轨迹等价验证，不冒充区域 PDE 的完整解析真解。

CLI 推送缺少凭据入口，改用 GitHub connector 上传完整文件树；本地临时提交 `2b6b770` 与远端实现 `2852a887437292fe0f7ff2ed11cbae0c2cab9b9b` 的 tree 同为 `ae7cd89b0e3396ba438afbb739e66b45fd78008d`，核对相同后接续远端提交。[PR #97](https://github.com/saitoasukakawaii/EONSim-new/pull/97) 已创建，源码远端检查已通过，随后只补文档记录。本地原命令、日志哈希、生产指纹及完整新故障记录归档在 [FEM-GEN-03 验证记录](../research/data/fem-gen-03/validation.json)。未运行全量、Debug、旧版 PETSc 或性能实验。

按 eonsim-knowledge-capture skill 的 development-log 模板形成[共享装配草稿](../../website/drafts/shared-scalar-assembly-and-constraints.md)，区分弱式/非零消元理论、具体生产模块、独立解析 patch 与跨版本等价证据。草稿保持未发布，公开站点内容和工作流未修改。

实现提交 `2852a887437292fe0f7ff2ed11cbae0c2cab9b9b` 的[远端增量 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47735647385) 已实际通过 **89/89 Release CTest、58/58 Python**，0 数值跳过、0 历史复用。plan/summary/selected-inventory/JUnit/CTest dashboard/receipt 六路测试集合一致，三份 ZIP 字节数和 SHA256 与 API 元数据相符；实际 checkout `617c1fdd941983b6611a630357f292ef2f65aafb` 的 tree 与实现一致。新增 gate 在远端 JUnit 实际报告 12 场景/15 命令；精细误差继续标明来自本地证据。文档收尾不改变已验证生产代码，最终 head 的四项必需检查及锁定 SHA 合并状态以 PR #97 为准。

文档 head `23e52c2` 的[检查 47737061760](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47737061760)在选测阶段失败：新增 `docs/development/FEM_GEN_03_VALIDATION.json` 未登记，未执行新的数值测试；网站构建已成功。将纯证据 JSON 归入仓库既有 `docs/research/data/fem-gen-03/validation.json` 数据目录并更新全部引用，保留失败记录。没有修改选测规则、生产代码或容差；再次按累计 PR 差异及成功实现 head 之后的文档差异验证选测与证据复用。

## 2026-12-07 · FEM-GEN-02 合并冲突处理

用户明确要求解决合并冲突并直接合并。GitHub 核实 #95 已 squash 合入 `ee3f75561c73d2749d1555b0146fc9707197b102`，其完整 tree `a60d7ab9fd1c05a4f05cbe196f3c6c8918ab9a52` 与原 #95 head `190ba7a2a0ce0f4351335a52b72b8bd06a58a44a` 相同；#96 原 head `e1f010f3f0336622a5c52bf417e3c74872023ca8` 仍沿旧历史，导致 GitHub 判定冲突。采用双父提交接续 main，不强推、不覆盖任何主线独有内容，保留已验收的材料源码、测试及 CI 配置；仅补记依赖合并状态。main 变更后须按当前 head 的四项必需检查验证并以锁定 SHA squash 合并；实际合并状态及新验证来源以 [PR #96](https://github.com/saitoasukakawaii/EONSim-new/pull/96) 为准。不伪造批准、不更改保护规则。

## 2026-12-07 · FEM-GEN-02 静态区域张量与 P2 材料

从 PR #95 已验证的 `190ba7a2a0ce0f4351335a52b72b8bd06a58a44a` 创建 `codex/fem-gen-02-materials`；核实该 PR 未合入，main 仍 `aa492c334b619259eec320a2801bbd6061f67f7f`。下一纵向增量选择现有三个二维标量空间的真实材料能力：P1/Q1 原有标量 regions，P2 原来只接受均匀系数，统一扩展为静态 SPD 张量。没有把 3D 已共用的 Tet4 Poisson kernel 重复包装，也没有给 FSI 强加未实际需要的一般约束框架。

新增无 MPI/PETSc 的 `ScalarDiffusion2D` 值类型和 physics 私有材料计划；默认与覆盖值同型，按已有本地单元缓存。frexp/FMA 乘积比较避免正定校验溢出、下溢或将舍入相同的正/零行列式混淆。独立源码复审发现 parser 曾改变极大旧标量的接受边界，恢复原 `finite(k+capacity+dt)` 后增量重编 config/link，再开始全部数值验收。两个驱动保留原 state commit、重试和输出尾段；新签名域包含完整 K 与区域身份，kI 保留原路径。

实际执行锁定 PETSc 3.23.7 Release 构建与 11 项唯一 CTest，35 项选测/收据 Python；原有 364 条被跟踪路径的选测覆盖无删除，139 项 CTest 与 catalog 完全一致。新 27 个空间正例由独立 Gauss5 后处理从实际 VTU 恢复场和梯度，包含非零张量 D/N/Robin、二次 patch、双材料界面、P2 部分覆盖、quartic 加密和两驱动的 sine Hessian 交叉项。Int64 身份未经过 float，包含 >2^53 的输入 ID。

首次 `scalar_materials_space` 在 13 个成功求解后因夹具覆盖断言失败：METIS 将左/右材料均分给两个 rank，无法证明局部空区域。保留该失败证据，新增一个仅单个三角形属于 region20 的 P2/MPI2 常数解；实际 rank 区域计数为 [4,0]/[3,1]，不依赖分割方向。修后空间组通过；因共用 fixture helper 返回接口变化，仅补跑另外两个材料模式。没有改生产分区、阈值或把未覆盖写成通过。

新材料 MPI2 的 Q1 generalized-alpha 与 P2 BDF2 四步完整轨迹/第 2 步恢复零差；改变 Kxy 或区域系数被拒绝且原 checkpoint/输出不变。14 个 malformed、非对称、非正定、非有限及无效区域输入拒绝例通过。用户示例 `anisotropic.yaml` 原样在 2 rank 跑通，独立 L2/H1 半范数误差约 1.02e-12/2.31e-11。

保留上一阶段二进制后，四组 MPI1 固定分区跨版本探针实际执行 24 次求解、8 次 HDF5 读取（另有此前 4 次 prepare）。40 对接受步快照中的 1,940 个字段标量对、460 个历史数值对、20 个 dataset 对均零差；8 次双向恢复没有改动输入检查点。基线/候选 binary SHA256 分别为 `c7bcc055...` / `49376483...`；完整身份和命令见 [版本化证据](FEM_GEN_02_VALIDATION.json)。未运行 Debug、旧 PETSc、全量或性能实验。

按 eonsim-knowledge-capture 的 development-log 模板形成[静态张量材料草稿](../../website/drafts/static-anisotropic-scalar-materials.md)，分别说明弱式/通量理论、构造校验、真实生产消费和独立场证据。草稿未发布。实现以 `574ac739a787342b015dcd117d0542de90e5882a` 提交 [PR #96](https://github.com/saitoasukakawaii/EONSim-new/pull/96)，API tree 与本地 index 同为 `81e82154efa70991f12ca47e9c844fbe2ba0f8f5`。本次[远端 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47729778434) 实际执行 91/91 Release CTest、57/57 Python，0 数值跳过、0 旧结果复用。独立核对 plan、receipt、summary、selected-inventory、JUnit 和 CTest dashboard 六路集合及三份 ZIP API digest；实际 checkout `73c31d7` 对应相同实现 tree。远端三材料 gate 的 27/2/14 case、54/10/17 command 数由 JUnit 原输出确认；详细误差 JSON 未被现有 artifact glob 收录，继续明确引用保留的本地数据。

完整本地网站检查最初因稀疏检出缺少 72 个历史资料路径而阻塞，所有目标均证实存在 Git index，未改链接/检查器。随后完整 checkout 的[网站构建](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47729778432) 通过 11 份 Markdown 与草稿隔离检查。四项必需检查成功；[自动合并作业](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47730879292) 明确输出 PR #96 因 CI/权限/agent-policy 变更类别需人工审查，PR 保持 open/unmerged。此次只更新选测映射，未修改工作流或权限；文档收尾不改已验证生产源码。

## 2026-12-06 · FEM-GEN-01 共用二维 H1 空间与局部算子

确认 PR #94 已合入 `aa492c334b619259eec320a2801bbd6061f67f7f`，从最新主线建立 `codex/fem-g2-space-operators`。现有 G2A/B/C 已提供二维 P2，所以下一增量聚焦两个真实驱动中的重复空间访问与积分装配，不把已有 P2 重新当成新增功能。

新增纯本地 `ScalarElementSpec`、参考/物理 basis 与 trace、固定积分缓存和 `ScalarLocalSystem`；以 `ScalarSpace2D` 借用原网格/P2 实体，通过 `make_scalar_layout` 复用原所有权、语义与完整 CSR。`scalar2d` 和 `scalar_p2` 均接入共用体/边局部算子。三种支持组合、原质量乘法结合和边界累加次序、P2 局部失败汇总、时间接受/回滚、整数签名及输出格式保留。

在已锁定 PETSc 3.23.7 的 Release 目录增量构建，先保留源码等同当前 main 的旧版二进制作为对照。13 项唯一 CTest 全通过，覆盖新解析算子、MPI 空间 oracle 与原 scalar2d/P2 空间、时间、失败和重启脚本；35 项选测/收据 Python 通过。早期选测检查曾在空间测试文件未落盘时报告目标缺失，完成文件后原检查通过。最终注册与选测目录均为 136 项，没有降低阈值或替换原回归。

三组 `n=3`、高整数 ID、非零 D/N/Robin 的四步 generalized-alpha 对照共 27 条命令成功，完整字段、每步历史与第 2 步检查点双向恢复零差。五个 v3 dataset 的 schema、manifest、整数签名和全部数值一致。该追加探针为单 rank 固定分区，MPI 1/2/4 的其他覆盖由既有测试提供；不据此声称跨分区恢复或性能资格。详细命令、摘要与软件身份见[验证记录](FEM_GEN_01_VALIDATION.json)。

按 development-log 模板形成[空间与局部算子知识草稿](../../website/drafts/shared-scalar-finite-element-operators.md)，区分理论、实际接口、独立 oracle 与完整求解证据；未做性能测量，草稿未发布。以实现提交 `063d2c5fba38bff5255e37dfda5a14f920885c5f` 创建 [PR #95](https://github.com/saitoasukakawaii/EONSim-new/pull/95)，API tree 与本地 index 同为 `18d37d8c45cf3e6736d5133f8e5260a1023a8cf7`。本次[远端 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47660000661)实际执行 88/88 Release CTest、57/57 Python，0 跳过、0 旧收据复用；独立核对 plan/receipt/summary/JUnit 的唯一测试集合及三份 ZIP 的 API digest。网站和四项必需检查成功。`Agent PR Auto Merge` 实际输出 CI 变更需人工审查，PR 保持 open/unmerged；文档收尾不改变已验证生产源码。

## 2026-12-06 · ARCH-02–ARCH-06 完整实现

读取用户分享的阶段计划、仓库契约和 PR #94 的实际差异，从 ARCH-01 主线 `4d4fddd` 完成剩余职责拆分，并保留既有 `6dd3666`/`ee5ecea` 历史、兼容脚本和测试。没有改变公共头文件、物理公式、默认配置、容差、DoF 编号、checkpoint 布局或集合通信顺序。

用仓库锁文件恢复 PETSc 3.23.7、GCC 15.3.0、Open MPI 5.0.8，分别编译基线与候选 Release。首次整合暴露私有 boundary 头缺 MPI 声明和局部验证程序对 physics 符号的真实依赖；修正 include 与链接目标后完成构建。独立审查发现 FEM 的 `check_petsc` 定义原在 algebra，将原函数体下移 runtime 消除反向链接；HDF5 target 正确传递 MPI 使用要求。五个仓库外消费程序编译、链接、运行通过，完整归档与模块归档合计均为同一组 67 个对象。

本次已执行 23 项定向 CTest，全部通过，包括失败传播、nonlinear acceptance、adaptive PC、matrix-free、MG、FSI COO、RCR、时间重试、HDF5 与 checkpoint。脚本与 CI 选测的 12 个 Python 模块共 124 项唯一测试通过，另有 19 项 FSI runner 测试；重复执行的 profile 子类只计一次。72 个所需历史日志按基线 blob SHA 原样恢复。4 步 generalized-alpha 弹性壁+RCR 同分区对照中，837 个字段标量与 4×40 列历史零差；第 2 步 checkpoint 的双向跨版本恢复零差，12 个 dataset 的布局与值相同。详见[结构化证据](ARCH_02_06_VALIDATION.json)。没有运行 Debug、旧 PETSc、全量测试或性能实验。

本次远端[数值 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47650572680)以 merge `005a62f` 检出与实现相同的 tree，实际通过 95/95 Release CTest、124/124 Python，0 skipped、0 reused；[网站构建](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47650572683)和验证记录归档通过。仅文档收尾继续保留原执行来源，未重跑已验证的生产代码。

补齐源码移动的 CI 映射，逐个继承原文件的测试集合；保留旧 PR 被替代文件路径的增量分类。实现提交 `49a1b29fdf528056c729482eb30afe5bb3c5ed93` 的 GitHub tree 与本地 index 均为 `8c98b19587b2404baa74564e8f026e0e0e660595`，普通快进接续既有 PR，无强推。四份研发记录与架构契约一起更新。知识沉淀选择 development-log 模板，记录生命周期与编译依赖应分别验收的经验，文章保持在 [drafts](../../website/drafts/solver-modules-and-state-lifetimes.md)，待人工审阅。

## ARCH-02–06 · bounded refactor · 2026-12-04

Static refactoring from #93 main 4d4fddd; implementation 6dd3666. Checked moved method bodies, COO assembly constructor, inherited CI rules and relocated benchmark bodies. Local clone blocked by DNS; no compiler, CTest or server run in this session. GitHub CI pending. [Scope and validation](../architecture/ARCH_02_06_REFACTOR.md).

## 2026-12-19 · 合并 pipe_3D 回放与当前求解会话

`d19745f` 以 `4d4fddd` 为基础，旧的工作区、KSP 前后回调和报告都在同一文件。与 `80640a6` 整合时，将仅捕获标识的约束和输出移到当前的工作区与线性回调，保留原方程残量门槛以及 svFSI 时间格式不匹配时的重启拒绝检查。旧的作业日志和 PETSc 树输出保留原字节。恢复回放入口登记、选测映射和独立稀疏检查依赖。[四项 Release 选测与 Python 核对](PIPE3D_FROZEN_SCHUR.md)通过。正式集群结果沿用下列历史记录。

## 2026-12-06 · 官方管道的同状态残量重放

从交付树 `d4eddde` 接续 816/827 的 `926c8ba` 轨迹。将 772 的原生 restart 与 VTU 配准到官方节点后，对照共同阶段和两套端点重建，记录真实体单元、边界面、带符号的共享节点行和约束投影。初次构建 839 时补齐历史 HDF5、METIS 路径，独立的编译及定向回归通过。839 的八步负结果保留在试验补丁和运行收据中，后续预算优先检验入口压力面积法向的时间层。[报告与原始记录](../research/data/fsi-benchmark-01/residual-replay/README.md)

## 2026-12-06 · pipe_3D 启动积分和压力 Schur

全窗 827（80 步，54 分 12 秒）和加密 828/829（16/32 步）均完成。831 的初次后处理检测到参考与候选时刻数组不一致，改为抽取共同端点后完成对照。程序内层差和跨程序匹配误差分别记录。全窗的 320 条字段接受记录通过原始日志核对，首校正以外的原始矩阵和右端仍需单独重建。[最终收据](../research/data/fsi-benchmark-01/next-validation/pipe3d-full80-comparison.json)

从 `8f994cf` 接续，主线为 `4d4fddd`，#94 为开放 PR。源码推导和原件拟合将壁的首步关系定位到端点时间积分。作业 815/816 的构建、CTests 和八步运行使用 `926c8ba`，819 用 `2bf8080` 的回归脚本验证缩步及重启。构建与复现命令、原输入和候选单项差异见[启动记录](../research/data/fsi-benchmark-01/next-run-receipts/startup-case.diff)。

原型 807/813/814 可回放系统，但主程序与后处理尚未共同记录捕获输入的身份。正式实现为 assembled PREONLY/LU 增加仅记录身份的模式；原 true-residual 协议及 refinement 的条件保留。821 验证同 ELF 打开记录前后三流逐字节一致，822/823/824/825 完成捕获、回放和独立直接法复核。[运行收据](../research/data/fsi-benchmark-01/next-run-receipts/compact/821.out) · [分工](../research/data/fsi-benchmark-01/next-stage-execution.json)

## 2026-12-06 · pipe_3D 验收恢复

基于 `4d4fddd` 读取 796（`ad02a929`）原输出。797 的硬编码步长判据拒收了正确的终点截步；803 重查输出，804 规范化、比较全场，805 重建通量与合力，三项 Slurm 作业均正常结束。独立实现的时钟复算首版在第 7 步发现输出端点与内部补偿时钟相差一个 ULP，核对 FSI 输出位置后改为分别计算。node01 对 796 运行 `python -B audit_eonsim_history.py <run-superlu-dist>`，全部 80 步通过。`python -B -W error -m unittest discover -s docs/research/data/fsi-benchmark-01 -v` 在开发机通过 17 项，服务器对新时钟运行 3 项。当前代码改动属于后处理。[数值结果与后续验收](FSI_BENCHMARK_01_VALIDATION.md)

## 2026-12-02 · FSI-BENCHMARK-01

794 从失败的候选 ELF 定位首步结构残量。用 `ad02a92` 的应变变量避免近单位变形的浮点消减，795 通过 Release 定向回归并提交 796。790 的前八个全局压力峰值提供第三档时间步观测。独立核对 794/795 收据和原生样本的界面合力与 ALE 体积重建。

同步核查 GitHub PR #91、固定 svFSI-Tests `c38514f`。将等容应力及 M94 容积项接入 assembled FSI，材料提交 `4430302`，建立 [Draft PR #92](https://github.com/saitoasukakawaii/EONSim-new/pull/92)。本地 MinGW 8.1 在标准库 filesystem 头失败，改用 MSVC x64 优化编译通过本构验证。773、776 完成材料的 Release 定向选测。官方 770/771 发现 Intel MPI 初始化及绑核问题，重试 772 完成原始 80 步。独立核查 VTU 确认端面交线的实际位移优先级，补齐显式选项 `eb01e63`。场比较的九项制造测试与原始 VTU 转换通过。 [数值验证](FSI_BENCHMARK_01_VALIDATION.md)

继续核对 772 的全部 80 个 VTU，验证所有界面字段和正 Jacobian。对照独立 `CONSTRUCT_LELAS` 查明 svFSI 网格积分用参考权重 1/6，步首物理梯度与试探增量由 `7bf56de` 实现。回流活跃值和切线由 `d3fc827` 实现并在 787 定向验证。779、780 和 784 显示步长敏感性大于固定步长的代数容差敏感性，785 确认降低绝对门槛使 CG 在八步窗达到报告的相对限。新增 EONSim VTU/PVTU 适配测试连同既有比较测试共 14 项通过。 [轮次与收据](FSI_BENCHMARK_01_VALIDATION.md)

## 2026-12-02 · FSI-SCALABLE-10 正式 C20

720/721 两臂 20 步物理资格通过。722 独立复算生产候选两案冻结。723 由 721 的新检查点建立第一个完整周期。724/725 合格后，由 727 在相同独占节点完成两次 20 步预热和 AB/BA/AB 三对正式算例。独立脚本重新检查 SHA、实际绑核、原式验收与三对中位数。726 的 MS4 RHS 消融改善原生求解，原始物理残量仍高于声明门槛。728 发布并重核 64 个新检查点分片。729 重算两个构建的原式和全部 128 份 PMPI 逐 rank 文件。731 核验 16-rank 分区，732 同构建 legacy 单窗通过。730 以待运行的 733 为由在启动前退出，保留原 guard 和队列证据。733 完成四周期并重核 64 份第 128 步分片，独立复算汇总已覆盖从零启动到 4 秒。734 完成 A 网格三档步长和独立 LU 的七周期。735 的四个四步窗均通过原式和全场。739 的隔离回放首次通过 MS4 原坐标门槛，740 用原版捕获重现 COMMU 副本差，独立复算加法顺序逐位相同。741 完成粗层 Jacobi 的失败证据，SuperLU_DIST 子 KSP 因探针的 BLAS 身份检查延期。[研究证据](FSI_SCALABLE_10_VALIDATION.md)

## 2026-12-01 · FSI-SCALABLE-10

node01 直连 GitHub 超时，从本机归档读取精确合并对象。核对旧 PR tree 与 `3d4bceb` 一致后在服务器新建阶段检出。704–706 卡在验证入口、历史源码身份与亲和采样收尾，707 重试通过冻结和独立原式。710 建立基线 Release，711 在独立诊断版上复现原生 MS4 全返回。715–717 通过四步及直接法参考。718 比较 restart 100/140/180。719 的生产候选 Release 测试通过，保持与 710 独立的源码路径和构建目录。[失败和收据](FSI_SCALABLE_10_VALIDATION.md)

## 2026-12-01 · FSI-SCALABLE-09

服务器无现成的干净 #89 分支，`EONSim-new` 目录为旧源码展开。复用 stage 08 干净检出，从合并后的 #89 归档 SHA 恢复分支。普通宽 fetch 超时后定向获取 PR ref，所有编译和计算在 node01。Astra 确认 PETSc 子矩阵/IS 的顺序和数值更新语义，Sol 恢复原输入并执行 Release、冻结及完整轨迹。将结构 rank 局部失败先统一归约，增补晚期失败的原结构方程归档，并使两臂复用校验后的 ELF。689/691 定向测试通过。690 的首个配对汇总误判了各臂日志路径，保留原输出并用单独收据复核实际身份。692 保留了三个对照与同构建参考的原始日志。693/696 验证了原 C409 冻结与原 20 步轨迹。剖析 694 因重复选项元数据被拒绝，695 复跑通过。697 后以 698 在同分配完成三对粗层 16→4 ranks，比对全部原门槛，中位降幅 12.8866%。原方程复验与失败传播形成可复用知识草稿。[草稿](../../website/drafts/fsi-structural-near-space-qualification.md) · [数据](../research/data/fsi-scalable-09/)

2026-11-30，复用干净的 07 checkout 从 #87 建立 08 分支。先推送 `72960d1` 的无生产改动夹具和两臂清单。Copernicus 报回 678 的各秩日志后，`92999f8` 加入父域一致性判定。Nash 核对原件并发现冻结门最初未绑定实际子求解器，`72b6d39` 增加候选/对照身份核验，分别记录约束恢复前和真实子解入口残量。679/680 的独立分析在远端 fetch 中断后使用已存在的同一 Git 对象完成。681/682 诊断粗校正回传放大，683 的定向两层夹具通过。684 的旧版 Bash 空数组妨碍 MUMPS 启动，685 以单臂入口补齐正对照，并用旧 ELF 把严格内精度失败定位到 RCR setup。686 构建单次内精度修订，687 两臂同库同分区，候选后来耗尽 200 步并返回非有限 iterate。`dc40b36` 的离线分析在保存的 iterate 上重算 FP64 及宽精度原式，均为 101,085 行 NaN。688 单独验证 `67f308a` 在 2/4 秩全域拒绝非法内精度。原件和脚本按各自版本留档。[阶段收据](FSI_SCALABLE_08.md)

FSI-SCALABLE-07 从 main 8b7009869 起步。621–673 完成原分区 MG 捕获、分布式最小二乘、独立算子读回、原式验收和结构窗口。658–660 完成正式先导。668 与共享 654 参考完成结构 C20。677 在 216d210/651 二进制上完成 12 个独立合格窗口，其中 9 个进入排名。674–676 的画像 I/O 回归另锁定 7332e2d。[全阶段作业、时间与资格](FSI_SCALABLE_07.md)

658–660 在 216d210/651 上分别通过 C20 的三臂先导资格；674–676 在 7332e2d 上构建并验证画像 I/O 错误传播及拒收，对应不同二进制。[先导与错误路径回归](FSI_SCALABLE_07.md)

Slurm 601–612 对最终兼容修复重新构建，并完成 B4/B20、C4/C20 独立配对与 128 核三对计时。612 的同组终版中位耗时下降 10.01%。[终版证据](FSI_SCALABLE_06.md#终版-c20-同资源正式性能)

2026-11-29，Slurm 568/570 分别比较 live B505 与冻结 B416 原式；574 测试粗校正方向的受限残量最小化。575 区分了持久父 KSP 和重建的子 KSP 的调用次数。[第六阶段证据](FSI_SCALABLE_06.md)

2026-11-29，Slurm 562/563 从第 100 步推进至 224 步，565 归档。最后一段 LU 用时 18476.720 s，固定迭代用时 3859.012 s。离线复核了续算来源、校正、全部保存相位及两个算法各自的四项周期判据。[C 的连续时间轨迹](FSI_SCALABLE_05.md#c-的连续时间轨迹)

2026-11-28，svFSI 作业 527 的 128 个 rank 分片采集成功，首次解析在正约束权重处失败。545 按原生 PRECONDRCS 复核相同分片，555 验证第 7591 节点两个返回副本异号及第四次方程的 797 次单副本 CG。[源码与复跑](../research/data/fsi-scalable-05/native-ms.md)

2026-11-29，作业 539/540 通过 4/20 步候选审核，557 完成预热与交错三对，558 归档 11 份收据、14,740 份原件索引。C20 的 64-rank physics 基线为 633.107 s，单 rank 粗层为 606.148 s。[样本和复跑](FSI_SCALABLE_05.md#c20-的固定精度粗层通信)

作业 547 在相同 64 MPI 上交错测量 C20，561 校验八份计时样本及源文件哈希。forcing 降低了线性时间，总 T_job 中位数增加 9.954 s。[数值与复跑](FSI_SCALABLE_05.md#合格窗口的正式性能)

537/538 在 C64 双路线20步资格成立后各自生成新分区。输出和绑定核对通过后，以同一32-rank基准重新计算加速与效率，完整场仍保留在服务器。[C20 强扩展](FSI_SCALABLE_05.md#c20-的纯-mpi-强扩展)

2026-11-28，先核对作业 505 的原残量和 B20 合格树的每 rank 有效行数，再对四个单 owner 粗层显式使用 Telescope。521–523 取得分段资格，524 完成同精度预热与三对正式比较。归档器在原日志上复核 20 个树快照、实际内层容差和正的残量收敛原因。[阶段记录](FSI_SCALABLE_05.md#固定精度的真实管-gamg-粗层通信)

529/530 验证 A20 是合格代表网格。阶段 02 的同网格 868→305→46 行记录支持 533–536 的有界 owner 消融，4 MPI 上的 5 层子树实际执行了 Braess 平滑。归档器复核每步全部 rank 的 Schur 与平滑调用。[真实管通信比较](FSI_SCALABLE_05.md#a20-的两种通信比较)

2026-11-28，551/552 从 542/543 各自的第 32 步原生世代继续，均接受第 33–100 步的 136 次校正。固定迭代新增 22426 次 KSP，独立参考的进程树峰值为 151.132 GiB。554 归档新段的两份窗口、预算、资格和文件哈希。[收据与复跑](FSI_SCALABLE_05.md#c-的连续时间轨迹)

2026-11-28，从 #72 的 `592519586` 创建隔离工作树。466 重建公共头依赖并检验实际返回校正。468–493 分阶段核验 A/B 的直接与三档固定迭代；B20 在最宽容差下多了 20 次 Newton 校正。C 保存算子的字节核验另行记录。[第五阶段记录](FSI_SCALABLE_05.md)

2026-11-28，从 #71 复用了作业 416 的系统。434、436、448 分别测试幂缩放精化、邻点与联合舍入。437 核对 B/C 的分区和压力方向。PREONLY 原型使用了不生效的 KSP 容差，439/440 排除。最终二进制作业 455–461 覆盖 A4 内部资格、B 首校正拒绝与向量导出、空 owner 和失败传播。作业 462 完成两档大合成网格的 owner 配对，旧二进制上中断的 446 排除。[完整记录](FSI_SCALABLE_04.md)

2026-11-28，FSI-SCALABLE-03 从已合并 #70 的 `14d36940e` 开始。作业 409 原配置重放 C 首次失败，410–416 检查并行场、B 各候选及 LU 残量；417 原版 RCS 在首步产生 NaN。419–430 检查粗层通信域、交错计时、A 长窗及 B/C 系统布局。407 缺少生成器导入路径，408 的 Slurm 单任务分配只提供一个 MPI slot；两次均未进入求解。原算子、二进制和作业身份见[第三阶段报告](FSI_SCALABLE_03.md)。

2026-11-28 结项记录：395 的十组规模测试全部通过，403 的 C 网格通过前处理后在线性迭代上限处失败。404、405、406 完成，A 的三个窗口及独立诊断通过。最终数据见[第二阶段报告](FSI_SCALABLE_02.md)。以下排程是历史检查点。

FSI-SCALABLE-02 现场续跑点（2026-11-27 22:21，上海）：运行根目录 `$HOME/workspace/fsi-scalable-02-runs`。`squeue -u "$USER"` 核对作业；395 固定 `610eadd` 二进制运行五十万/百万级两种混合和三种纯 MPI 配比；403 使用 `f42faae` 修复的精确末端坐标重建 C 网格；404 汇总规模数据；405/406 构建及运行 `39e642e` 的额外诊断分离版。核对所有终态后读取 `large-scaling.json`、`C20-fixed/summary.json`、`screen-prefixed/summary.json`、`formal-{20,32,100}/summary.json`、`audited-{32,100}/summary.json`，归档各速度比、失败、源码和日志哈希，并更新 #70 的检查状态。该条为作业结束前的排程；#70 随后已合入 main，合并提交为 14d36940e。

FSI-SCALABLE-02 从已含 #69 的 `4974cb6` 开始。现场作业 383/384 为严格对照，389 为 128 核配比，390 为首轮物理筛选，391 为独立 profiling，392 为较宽的原版 GMRES。失败的 Slurm PMI 启动和 RCR 接口参数检查均保存在本轮独立目录。见[现场收据](FSI_SCALABLE_02.md)。

2026-11-27 核对：主线已合入 #65（`2463f717`）；以下历史记录保留实际执行日期、源码、失败与验收边界。当前能力与开放目标见 [当前能力矩阵](CURRENT_STATUS.md)。历史 review/Draft 不代表当前 PR 状态，历史证据不计为本次执行。

## 2026-11-27 · FSI-SCALABLE-01

先核对 GitHub `main@04e2af9` 和远端环境。远端 Git HTTPS 挂起或提前断开，改用已核对的公开 Git 对象包，在远端对比提交 SHA、树 SHA 和 checkout。基线 Release 下现有 `monolithic_fsi_mg_mpi2` 通过，`monolithic_fsi_mg_mpi4` 触发 120 秒超时，随后用指定核绑定完成小规模物理直接参考。

`855d6ad` 记录整组 RSS 和 OpenMP 参数。`f0f2be3` 实现压力像压缩并执行 1、2、4 rank 局部代数及 FSI 轨迹。`eec5e92d` 的粗层 MPI 制造解通过，但旧验收脚本仍强制单 rank，导致物理试跑被误判。保留日志并修正为按实际粗层行数核验，`78a90ad7` 的复跑通过。进展、原始失败及运行数据见[实验索引](../research/data/fsi-scalable-01/README.md)。

`78a90ad7` 的 108,379 自由度强扩展档全部通过场与历史对照，64 rank 的 1,046,979 自由度两种配置接受五步。`2694d24c` 的零提升块参考 1、2、4 rank 通过。`796153b6` 增加层级非零元、带权压力像及已有 supremizer 的联合验证。A/B 驱动起初从强扩展收据读取不存在的输出字段，修正为按已保存命令的 `-output` 取路径；修正后的交错三次复跑全部通过。含 RCR 的脉动 Robin 圆管在补齐端口 Schur 开关后成功。圆管回归的稀疏检出输入缺失已从公开归档恢复，校验采用测试定义的 SHA-256。

Open MPI 4.1.8 的动脉块回归仍遇到脚本覆盖 `vader` 为 `sm` 的错误。提交 `7242bc954` 保留环境已指定的传输，在干净目录重新执行并通过 60 条动脉块记录。2、4 rank 整体 MG CTest 在显式绑核下通过。128 rank 弱扩展及五种等资源配比均完成正式三次样本。

## 2026-11-27 · FSI-SADDLE-01 — 分层鞍点机制、真实故障与有界验证

由 GitHub 核实 #64 已合并，基线 `036f865e3570905a58da465c91873678de485119`。
独立 checkout 恢复 PETSc 3.23.7 主锁；普通 HTTPS push 无登录，使用已连接的 GitHub 对象/
引用接口同步，然后 fetch 并核对完整 tree，没有寻找或复制凭据。开发分支
`codex/saddle-point-multigrid`，对应 [PR #65](https://github.com/saitoasukakawaii/EONSim-new/pull/65)。

并行实现 MG、smoother、Krylov，集成跨 rank ownership helper、15个物理模式和选测映射。
审阅区分 `B delta(Pv)=0` 与真正交换关系，补压力像空间闭包；精确RCR限制使用零端口lifting，
bootstrap与当前shell作用分别计数；rank-local PC失败先统一传播，借用子向量在内层solve前恢复。

实际执行和修复按提交保留：

- `bfb5d0c` 先远端同步后构建，16项CTest中13通过、3个MG失败；19个Python runner检查通过。
  原因是 compatible 复用无条件要求压力满维，即使B不变也重建。`bd2f010` 加实际B全部系数的
  精确比较，并以改变B的负例验证必要重建；4项MG/原物理CTest通过，后者含24条轨迹。
- `bd2f010` 新增物理48次，45通过。两条失败为审计误把真实numeric drift/adaptive收缩重建
  当作复用未执行；后续加入真实reason计数并单独标注guard拒绝，单独mono_reuse仍要求正复用。
- 同批moving-RCR allmode真实失败。PETSc-info定位为128×128局部粗块第70行极小主元，
  粗GMRES第0步PC_FAILED。旧binary仅切换ASM局部MUMPS后通过3步，末步残量约6.107e-15。
  `24b8056` 共同检测backend、保留用户覆盖，默认启用可用主元；不加shift、不降门槛。
  GDB/LLDB不可用且安装权限被拒，保留PETSc原始info/view/reason诊断。修复后MG3/3、物理12/12。
- `24b8056` 固定网格18次，17通过；Braess alpha=1在5367DoF首修正1500次后残量4.21e-4。
  唯一变因alpha=2使首修正83次后残量8.80e-14，完整三步404次，保存场通过direct对照。
  `ccf1bd7b3727a6b3ddd3a85954a3a78c51a652ba` 仅修默认值与独立块oracle；先同步再构建，MG/smoother6/6及
  Braess-only default/moving/scaling12/12全部通过。Schur预算仍3，外层上限/精度未改。

最终有效集合是17个CTest、48条新增物理和18条网格配置；各行绑定真实源码和binary hash，
没有把旧记录改成最终源码的新执行。最大场差4.31688e-12、历史差7.99361e-15，真残量gate比
0.00948933。原失败收据、两次单因子诊断、原场/历史/mesh/命令均保留并逐成员校验SHA256。

n8 colored从baseline206次降到50次，实测总求解11.0836→7.2638秒；all降到46次，却需
18.8386秒，压力729→729→729，RSS最大rank值+86.19%。有限窗口增长比最优1.7037仍高于1.3，
保留OPEN；多节点/百万DoF未运行。没有为获得更好比例调整门槛、物理输入或增加无界搜索。
最终源码之外只补文档/证据；四项必需检查和锁定head合并结果由PR#65记录确认。
[证据索引](../research/data/fsi-saddle-01-2026-11-27/README.md)、[运行说明](FSI_SADDLE_POINT_MULTIGRID.md)
及[未发布算法草稿](../../website/drafts/fsi-saddle-point-multigrid.md)完成知识沉淀。

[最终源码 CI 45931896224](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45931896224)
实际新执行 **83/83 Release、54/54 Python**，没有复用数值记录。合并预览
`75bb86a0c5e668d497d0e95eb5ed0be4df824550` 与 `ccf1bd7` 的完整 tree 均为
`014a1de3199b7e476aec00aa63078a13adb60610`，dirty=false；
[源码网站检查 45931896258](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45931896258)
通过。远端检查与本地分源轨迹分别计数；最终文档 head 的四项检查及合并以 PR #65 为准。


## 2026-11-27 · FSI-SCALE-01 — 精确作用、紧凑存储与有界收敛验证

按北京时间记录，任务起始于 2026-11-26。用户指定十二项优化，并要求源码完成→远端同步
→算例验证→最后合并。从 `main@88257a9`（#63）恢复，分支 `codex/fsi-scalable-matrix-free`，
对应 [PR #64](https://github.com/saitoasukakawaii/EONSim-new/pull/64)。生产、驱动与独立审计
分别负责实现、执行和重读原件；每次修正均先同步完整 tree，再进行受影响的 Release 验证。
固定归档二进制与 source/hash 绑定，后续编译不会改变先前实验的执行身份。

实现 reduced P 的真实 AIJ/COO 图、积分系数缓存与批量精确方向核、owned/halo 方向重叠，
以及物理缩放/粗空间、adaptive patch、native FP32 紧凑存储、有限 K-cycle、inexact forcing
和当前算子下的修正子空间复用。规模驱动使用实际 host/DoF、原件哈希和磁盘全场拓扑比较；
串行 mesh/partition 准备与单机资源边界明确保留，没有模拟多节点或改变物理方程。

本轮实际故障及修复沿各自源码记录，未被最终通过覆盖：

- `e0edc6b` 的 MG 1/2 rank 暴露约束投影舍入被精确线搜索放大；`707a6a6` 只抑制机器精度
  量级的零投影，保持候选再现门槛。首批 physical 24 次中 9 次缺 action telemetry，离线
  数值通过也不改写其原 failed 收据；补启用报告后复验。
- `707a6a6` moving scaled 的原算子残差超限。初版 `8410818` guard 又过早发布正 reason，
  导致 `KSPBuildSolution` 读取旧 restart solution；MF 1/2/4 失败，weak smoke 被中断。
  `6378f4c` 在 ITERATING 状态构造当前残差后才发布原因，三 rank 档及 moving 对照通过。
  原失败、过度迭代诊断和 interrupted 收据分开保留；没有访问 PETSc 私有状态或改预算。
- PETSc current RSS 与 OS high-water 采样口径不同，曾出现 peak<current；保留 raw OS，
  归一化峰值明确取二者已观测最大值。`116836b` native-only n8 物理通过但峰值 RSS 增加
  约 35%；`30e2941` 释放旧 generation、压缩 patch/lifting/halo 后，一次同源 pair 的
  最大 rank 峰值 210,673,664→202,129,408 bytes（−4.0557%），206/205 次迭代均过原门槛。
- `30e2941` Python 负例预期 RuntimeError 而既有接口实际抛 ValueError，产生 13 条错误；
  `0641183` 仅修正测试异常类型，未改变拒绝条件。后续新增 supremizer 证据检查亦保持
  缺失、非有限和配对变化超限的拒绝。

GDB/LLDB 不可用的检测记录保留；实际 guard 故障通过最小复现、日志及 PETSc 3.23.7
公开源码定位。缩放回归由 `116836b` 的首层带权限制修复；后续有限 K-cycle 和压力
supremizer 都按独立制造例及真实窗口验证，没有增加粗化/平滑预算或进行参数扫描。
Supremizer 只替换原 spectral 名额，配对变化 ≤1e-10 只审 FP64 setup；不将其解释为
native 量化精度或全局 inf-sup 证明。累计 MG work 按 rank/path/generation 保留末次，
不跨接受步重复相加，也不要求 RCR 的 PC applications 等于外层迭代。

最终源码 `50b41ae19067bd8853a482ab853805e23c096ec5` 本地 MG 1/2/4 rank **3/3**、
Python **19/19** 通过。固定二进制 `eonsim-50b41ae` SHA256 为
`dea9ab78339d4d07a8a83bac11fb22f733898d45ef681d51b99f71adfa3522e7`。
两批串行实际执行的驱动选择如下；完整 wrapper、launcher、绝对路径及输入哈希见原收据：

```text
tests/verify_fsi_multigrid.py --sections scaling --modes mono_optimized mono_supremizer
tests/verify_fsi_multigrid.py --sections default moving --modes mono_optimized mono_kcycle mono_supremizer mono_all
```

第一批 direct 加两候选共 **9/9**；第二批 direct 加四候选共 **15/15**，涵盖双域 1/2 rank、
变步长 generalized-alpha、移动 NH/RCR 和全功能组合。独立标准库审计分别为
27/45 接受步、54/117 线性记录、480/643 原件哈希及 144/200 体场分片；最大场差
`2.9099984e-10`、历史差 `4.1689985e-12`，owner/ghost 差 0。严格残差比最大
`0.0087292162`，inexact 当次 forcing 比最大 `0.9962145449`，最终物理接受比最大
`0.5379066790`。原 `2e-9` 对照、字段/约束及各自线性门槛均保持；没有 J/b/dx 原件，
离线审计只核查求解时原算子诊断，不声称离线重新计算矩阵作用。

`30e2941` 的 MG/patch/smoother **9/9**、K-cycle 网格 **12/12** 和 native-only 同源 pair
按原 source 复用。该 K-cycle 的平均迭代比 2.0612；最终 `50b41ae` n4/6/8 优化 V
97/160/227 与 supremizer V 92/138/199 次迭代，平均最大/最小 2.3402/2.1630，均未达到
预声明 ≤1.3，近似网格无关保持 **OPEN**。`6378f4c` 的 17 次固定输入 PA/SIMD/overlap
成本对照和 8 次 strong/weak smoke 亦保留原来源；最大实际 10,387 DoF、一个 host，
百万 DoF、多节点、扩展效率及一般端到端收益未验证。没有继续做无边界参数尝试。

[最终源码 CI 45853312807](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45853312807)
实际执行 **4/4 Release、19/19 Python**，另复用 62 项既有 Release，合计覆盖 66。
merge-preview `3ca62ae4c0c037ca59c255fc8cd1754f1101f7ea` 的 tree
`7f66c8b02d62ed67606f7bf5f94fd5af34915f6e` 与 `50b41ae` 一致；
[源码网站检查 45853312823](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45853312823)
成功。最终文档 head 继续执行四项必需检查和锁定 head 合并流程，实际结果由 PR #64
记录确认；本节不以源码检查推定合并，不绕过保护。

[完整证据与失败分类](../research/data/fsi-scale-01-2026-11-26/README.md)、
[运行指南](FSI_SCALABLE_MATRIX_FREE.md)及
[未发布草稿](../../website/drafts/fsi-scalable-matrix-free.md)保存来源、数学边界和复核方法。
本轮未追加全量、常规 Debug 或旧 PETSc；文档与归档不算新的数值执行，草稿未公开发布。

## 2026-11-26 · FSI-MF-02 — 直接方向作用与已知零状态消除

用户要求继续 EONSim-new 开发，沿既有先源码同步、再算例、最后合并的顺序执行。
核实 main@6bb6f438b63c/#61 后发现：流体已直接计算 Jv，固体仍对每个方向生成完整
12×12 切线（NH 另生成9×9材料切线）、残量及能量；MG首次平滑还计算已知A*0。
选择该明确闭环，分别实现生产方向核、独立数值检查、MG优化，并交叉审查公式与MPI语义。

直接解析收缩 δF/δP、保留一致质量与独立位移/惯性时间系数，支撑使用固定参考面投影。
原装配内核保留。审查阶段将NH的F累加顺序对齐旧核；MG增加谱重建保留计数检查。
普通 Git 推送因没有 HTTPS 写凭据失败，使用已连接 GitHub API同步完整 tree，不修改权限。
本地b1931c2与远端b7d727b完整tree相同；API核对后开始构建。本地窄fetch未创建远程
tracking ref，之后用已经获取的同tree远端commit对齐本地分支；没有修改构建中的文件。

Release增量只构建 eonsim、verify_solid_element、verify_monolithic_fsi_mg。4项选测全部通过，
未出现数值失败或调整门槛。11次实际FSI通过；另进行9次固定moving输入的成本参考/
warmup/3对测量，基线二进制hash与#61归档相等。每次保存原log/CSV/VTU和命令收据，
独立审阅逐文件重算，不将日志中的真残量标量核查声称为离线重新计算J*dx-b。

固体/支撑方向核与旧切线分别差3.40e-16/1.49e-16；局部计时中位降低75.75%–82.08%。
350DoF、2rank小例MF阶段中位降低23.27%，迭代155与作用173不变，但wall中位+1.44%，
不能报告整程序稳定加速。完整P仍存储；没有修改网格、材料、非线性接受或线性容差。
本轮没有全量、Debug、旧PETSc、百万自由度或多节点新验证。相关原件见
[证据索引](../research/data/fsi-mf-02-2026-11-26/README.md)；[PR #62](https://github.com/saitoasukakawaii/EONSim-new/pull/62)
保留既有必需检查与锁定head合并。可复用推导及测量教训整理在未发布草稿中。

源码CI45832884735的42项Release及6项Python实际通过；直接读取官方job日志、选测JSON
和成功receipt，核对merge-preview 7eb6830与生产b7d727b的tree一致，0数值复用/失败/跳过。
PR#62已于北京时间21:57由既有自动合并流程合入194c96e。归档随后基于该main创建
`codex/fsi-mf02-evidence`纯文档分支，单独补齐原始数据、审计与状态，不重跑数值计算。

## 2026-11-26 · FSI-MG-01 — 完整混合层级与 Matrix-free 通信失败恢复

用户指定十二条优化及代码→远端→算例→合并顺序。从 main@3472a18（#59）恢复，三路
负责整体层级、压力与方向作用、逐层平滑/patch，根集成非线性会话、错误协议及证据。
沿既有多物理语义布局和共同状态提交开发，没有另设交替流固求解。只读交叉复核覆盖数学、
MPI/lifecycle、原件审计与性能解释；未更改物理容差或默认求解配方。

本地 Git 缺少 HTTPS 写凭据，沿已连接 GitHub API 同步 tree/commit。03b922c、4d3fd8e、
87c2456、3b5cbdd 的完整 tree 均远端相等后才构建/运行；最终生产 tree 为
2cca4aba25978f91a557dae538b2e056c2ab80c3。首次 wrapper 直接调用因执行权限未运行，
改为 bash 后正常；保留失败命令。首次构建前另补 PETSc source Mat 引用生命周期。

首轮 MG 1/2 rank 通过，4 rank 精确缓存断言失败。重复 PtAP 的舍入会改变粗层值，不能
把它与新矩阵混淆，也不能放宽精确缓存比较。87c2456 用共同源 Mat 数值状态守卫避免
未变化层级再计算，1/2/4 通过。后续源状态改变仍刷新完整 Galerkin 及数值因子。

MF 第一次故障复用发现 PETSc RHS read lock 遗留，先隔离 trial/残量并重建残量 COO。
扩展第二次 action 后，普通 FGMRES 的 insertion/COO 全过，PIPEFGMRES 的 split
reduction 报 Operation done in wrong order。环境没有 GDB/LLDB，依据监控轨迹与
PETSc v3.23.7 标记源码定位 Begin/End 间回调提前返回。最终保留共同错误、完成输出插入、
用有限零临时作用排空已启动归约，再由 convergence callback 负原因退出；正常路径转发
原收敛测试并只转交一次析构责任。post-SNESSolve 无条件抛原 fatal，不接受临时结果，不
读取库私有锁或 split 状态。最终 MPI 1/2/4 × 两种 Krylov × insertion/COO × 第一/二次
action 注入与恢复全部通过；两轮失败日志仍保留。

真实规模扩展在 n6/n8、FP64/FP32 各失败一次：Galerkin 粗图稠密，粗 patch 邻接重叠
超过 256 cap。最终保留细层 overlap=1，粗层默认额外 overlap=0，每个 patch 包含一个
完整混合聚合体的物理和谱列；完整矩阵仍含跨聚合体耦合，不截断行或提高 cap。新增小 cap
覆盖 oracle 与显式粗 overlap=1 拒绝检查；最终 patch/smoother/MG 共9项通过。5367 DoF
实际层级 5367→1354→178→42，两中间层覆盖1354/178行，最大 coarse patch 21。

最终受影响12项CTest重跑、早期未受影响10项复用；本地路径选择26Python通过。五批物理
分别4、21、11、15、13成功，第三批另4次已修复setup失败。最后两批28次、84步、177
真残量；累计64成功、192步、402真残量、384个保存状态。独立标准库脚本重读所有原件，
验证拓扑、owner/ghost、边界、RCR方程、时间及hash；最终1305个唯一审计文件/6136副本，
累计2881文件/11216副本。没有J/b/dx原件，真残量只重审原程序诊断标量和原门槛。
旧ELF已被增量构建替换，旧身份仅来自当时receipt，不宣称重新hash旧二进制。

2-rank三步六修正：MG迭代104/151/206（703/2299/5367 DoF），FP32相同；线性秒数
FP64为0.387775/2.524272/10.205967，FP32为0.770415/4.199273/15.263721，均慢于
直接解。5367的LU值数组40025728→20012864字节，但最大rank RSS 198.668→214.629
MiB；FP64 setup矩阵仍存储。703粗patch修复的solve 2.321530→0.741733秒仅为共享主机
观察；无重复独占benchmark。点/块Chebyshev在本例迭代更多，不改默认；MF小例P装配6→3，
完整P保留。实现完成与网格无关、总内存/普遍加速目标明确分开。

源码 [CI45819157827](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45819157827)
实际95/95 Release、54/54 Python，0数值失败/跳过/复用。merge preview 29f1ed80与3b5cbdd
完整tree相同，成功receipt和JUnit的95个名称逐一对应；官方下载ZIP独立核实SHA。
[完整命令、失败、原件及审计](../research/data/fsi-monolithic-mg-2026-11-26/README.md)随
[PR#61](https://github.com/saitoasukakawaii/EONSim-new/pull/61)归档；按 eonsim-knowledge-capture
完成[算法草稿](../../website/drafts/fsi-monolithic-multigrid-matrix-free.md)，保留draft未发布。
最终文档head只复用数值证据，四项必需检查及锁定head squash按GitHub核实；不追加全量、
常规Debug、旧PETSc或多节点验证。

## 2026-11-26 · FSI-PC-05 — 完整压力块、物理模态与界面校正

用户明确要求完成代码、同步远端、运行算例、最后合并 PR。恢复 main@af4a7fb（#58），
沿既有语义树而非另建求解框架开发，三路并行负责压力、界面/精度及层级/物理驱动，根集成
当前 ALE 压力算子、成功 Jacobian 回调、真实 interface 标记、RCR compact 辅助传播与选项。
独立代理交叉复核数学、MPI/lifecycle与实验原件。没有改变完整物理残量或接受门槛。

首次 CLI push 被自动审核要求核实公开仓库目的地；检索用户既有完整 URL 与明确推送授权，
核实连接账户对目标仓库的 push/admin 后再次请求，审核允许但 shell 缺少 HTTPS 凭据。
使用已连接 GitHub API 上传 blob/tree/commit，逐阶段核对同一完整 Git tree，未改变权限。
c5af27d、e565c98、9dfd8ac、19cd26f均先同步后执行，最后两次分别只改研究选择和PCD修复。

首轮 build 成功，压力/field各三项通过；interface1/2通过而4rank空owner报MPI_ERR_BUFFER
并超时。环境没有GDB/LLDB；使用错误轨迹和固定PETSc3.23.7源码确认MatIncreaseOverlap
对n=0提前返回，导致后续collective错序。e565只在setup暂补空IS到共同最大n，随后销毁；
强化2/1/0/0 patch数量回归并通过三rank档，原失败和abort/info诊断均保存。另补关闭convection
与每次PCD solve必须有当前after_jacobian producer的检查，包含旧composition、零Newton与恢复。

初始20真实求解全部通过；随后60次同网格/密度/时间步消融揭示PCD性能很差。64行压力辅助
改精确LU/MUMPS只让442→412，排除辅助AMG精度为主因。FP32局部门槛1e-6诊断仍有5001
次细化（原6406），未改1e-10默认，也未声称降精度就端到端加速。两条诊断的严格场/历史/
真残量门槛均过，单独记录，不混入三批20/60/38验收计数。

与FENaPack原始BRM2分项边界概念核对后，确认把Mp/K/F同时置单位破坏Stokes体积/黏度极限。
最终19cd保留物理Mp、Kbc=QK+E、Ftilde=mu*Kbc+QN，原完整D组合保持。限制当前FSI统一
正黏度并集体检查；没有用性能调参代替推导。独立oracle直接构造(Mp/mu+D)的长双精度逆，
3尺度/黏度×2稳定化块六种作用；新测试链接冻结e565库确实exit1并首先报告Stokes极限错误。
新实现2项CTest通过，4代ALE积分误差3.97763e-16、Stokes作用误差2.06789e-15。

定向PCD38次回放全过，108接受步、225Newton/已测线性修正。三个批次由独立标准库解析器
重读全部log/CSV/VTU、owner/ghost、拓扑与原pin，原件未被覆盖；最终1544历史pin全部匹配。
没有J/b/dx归档，残量复核只重算原程序显式诊断的norm/rhs门槛比，不假称离线J乘积。
旧c5af二进制未单独保留，明确身份仅来自当时receipt。跨源15case/38solve物理配置、mesh、
容差一致；26对HDF5容器原始hash不同，完整类型/数据/属性h5dump语义相同，两个事实都记录。

最终PCD+patch网格2rank825/1199/1731→144/166/225，但仍高于nodal82/99/131及BFBt
94/109/140；细/粗增长1.5625不能写成mesh-independent。BFBt六组强耦合patch减少2.44%–
11.96%迭代，小例额外成本仍高；PCD默认例无patch150、patch161，收益并非单调。FP32因子
值数组减半、FP64/FP32迭代相同；未做独占资源重复计时或普遍性能声明。

[命令、原件、来源及审计](../research/data/fsi-advanced-2026-11-26/README.md)和
[未发布算法草稿](../../website/drafts/fsi-field-amg-pressure-interface.md)已按knowledge-capture整理。
普通默认路径和未受后续修改影响的代数证据直接复用；未追加全量、常规Debug、旧PETSc或
多节点算例。最终源码CI、文档head必需检查与精确head squash合并以GitHub权威记录为准。

最终源码CI [45787454655](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45787454655)
实际85/85 Release选测、54/54 Python通过，0数值失败/跳过/复用；合并预览121e54bb与
19cd源码tree相同，成功增量receipt及官方artifact摘要均已核实。后续文档检查复用此来源。

## 2026-11-26 · RCR-PC-01 — 完整端口响应、基础AMG与缓存

用户要求继续六项P0/P1，并明确代码→远端同步→算例→合并顺序。从已合并#57接续，
主代理集成semantic root PCSHELL和BoomerAMG，独立代理负责端口核、代数/FSI驱动、
数学/lifecycle审查和使用/知识文档。实际U/V分别保留，不将移动几何和行约束强作转置；
三端口独立逆对照还在静态审查阶段补正了LU后续换行对RHS的作用次序。

首次git push被自动审核要求核实公开仓库授权；查到用户既有完整URL开发/推送授权，并
核实当前GitHub连接是仓库owner后重新按同一目标请求，审核通过但本地git无凭据。
通过已连接GitHub API创建与本地完全相同tree并同步分支，未改访问控制或使用旁路。
首版94046b1与PR#58先同步后构建，32Python通过、7CTest中旧4通过/新3失败。

失败来自not-ready PCApply直接返回跳过PETSc向量解锁；28e6d54改用PC_SUBPC_ERROR和
PETSC_INFINITY哨兵输出，成功刷新才清除fail状态。先推送再重建两目标，三项新代数均通过。
真实FSI第一次在restart步数断言失败：dt*steps=.06而给定计划和为.056，程序正确追加
.004步。ad08887只改驱动名义dt及时间一致性断言，先推送再单独复跑FSI通过，无C++重编译。
原物理/残差/字段门槛未放宽，首轮失败raw和最终raw分开保存。

最终13runs/43接受步；独立脚本重读109输入/脚本摘要、VTU/CSV/MSH及798solver记录，
96真残差最大/门槛.0997251725，场差7.577799499e-11、历史2.158273560e-12、
电路1.695484031e-13。114Newton总数含直接参考18次无诊断，严格分开计数。
直接重积出口面积/通量/TET4体积通过，最小记录J=.9961542。adaptive保持12新鲜J，
8刷新/4复用；每代k响应、setup/apply端口归约各1次由独立计数与原日志确认。

单出口GAMG迭代145→144，多出口53→53；一次短样本耗时只归档不作稳定加速证据。
683原件的xz重读哈希全部匹配，最终二进制/依赖/source provenance独立记录。
最终源码CI45776829333实际65/65 Release、54/54 Python，0数值失败/跳过/复用；
其合并预览cf648a39 tree与ad08887一致。5类原结果和成功receipt交叉核对，三个官方ZIP
digest均匹配，56项必要CI原件逐个重读通过。首两轮CI因新head取消，未算成失败或通过。
[完整证据](../research/data/rcr-port-2026-11-26/README.md)。最终文档head依成功receipt复用，
四项必需检查和锁定head合并以GitHub权威记录为准，不再追加无关数值重跑。

## 2026-11-26 · HPC-07 — 固定刷新结构与两阶段重复工作

先核实GitHub main为55a04f7、无开放PR，五项优化和预算修复已合并。三路审查未建立
新的AMG/adaptive数值缺陷，找到NodalSchur每次数值刷新重做固定分组/逐节点插入，以及
FSI overlap halo阶段重复展开owned槽位和创建空OpenMP团队的具体开销。输出审查发现
独立oracle的zip截断、dict覆盖、负索引和等形引用交换可以隐藏损坏数据。

节点逆改为固定COO图/值缓冲；保留新鲜MatGetValues、原主元/均衡和collective数值门槛。
未采用原始CSR偏移缓存，避免子矩阵复用内部表示假设。FSI只缓存远端物理槽位，保留
lifting/入口/时系数与halo端口刚体项。新增零值再恢复的独立Schur测试和9项输出损坏回归。
非实现者分别复查生产和验证代码，无阻塞。直接Git CLI无认证的已知状态通过连接的GitHub
接口完成同步，不重复要求登录；本地原提交e5ac7b8保留，远端4c7edc6完整tree相同后采用。

先推送后增量构建两个目标，本地4/4 CTest和30/30 Python通过。FSI原件的37次求解包括
34成功、2预期fatal、1预期重试耗尽，另有3CLI拒绝；83接受步，真缩步.1→.0125，worker/
insert注入各.008→.004，端口双向跨后端重启。独立回放24对场/历史，原2e-9门槛不变；
checkpoint前后字节保存是原驱动断言，独立归档无前置manifest，不夸大复核范围。

HDF5首个旧文件回放因锁定Python缺NumPy退出，保留失败日志，使用既有primary Python
加锁定原生h5dump后14/14精确通过，70原件哈希对上旧archive；没有源码修复或求解器重跑。
本机lscpu在锁定库环境不能运行，环境记录保留失败并从/proc/cpuinfo读取型号，不推断独占资源。

性能作业等待HDF5回放结束后串行执行：n8、1/2rank、两线程、hybrid/nodal、同分区，
每档预热一对加三对测量，16runs/80步/160修正。独立审计重读96状态/288VTU、861文件
摘要与原始残差；场和历史精确相同，max ratio=.0933858014。2rank线性中位−4.49%，
三对均降；wall中位−6.42%但范围含+14.38%，RSS中位+1.08%。1rank线程批次58→29，
清零少9次，MatAssembly未降（1rank239不变，2rank561→563）。不单独归因两项组合计时。

自动带入benchmark的build_receipt仍指历史7e8868e，原件保留但明确不是当前构建凭据；
本次身份由推送收据、incremental build.log、dirty=false的build-identity和ELF哈希固定。

首轮源码CI 45768153788的43项中42通过、1失败，无跳过。唯一失败为双线程worker_fatal
标记漏读；从artifact15093411877取回原件，另一rank的stderr半行在同一行前置
`EONSim rank `，完整注入仍为worker1/team2/batch1，fatal非零退出断言已先通过。
不改生产打印或数值逻辑，只在测试中增加严格完整标记解析；原通用records保持。
9066411先同步，独立审查再指出尾随重复键可能被前缀匹配接受，收紧行尾并加负例，
8e6c013再次同步并核对tree后才开始本地复验。8项Python与1项FSI（37solves）通过；
无重新编译或性能重复采样。两轮本地FSI、远程失败原件及独立回放均分别保留。

9066411远端CI45769825200实际43/43 Release、44/44 Python；最终8e6c013的
CI45769962561同为43/43及44/44，0failed/skipped/复用，receipt成功。后者选测启动时
前一收据尚未发布，因此自动选择了43项，未手工扩为全量。最终checkout为PR合并预览
2175136c5ef510b8c6b237864b652077f4972041，tree与8e6c013一致。两组绿色原件单独归档。

依eonsim-knowledge-capture形成固定结构/数值边界与oracle误验的[未发布草稿](../../website/drafts/hpc-fixed-structure-refresh.md)。
[原始证据与限制](../research/data/hpc-followup-2026-11-26/README.md)长期入Git；源码CI及
最终四项检查、锁定head合并以GitHub确认，不把文档证据复用计为重新执行。

## 2026-11-26 · HPC-06 — 自适应 PC 恢复的总预算

本轮先从 GitHub 核实 #55 已合并，main=`2d0e9b79`、最终源 head=`14d245fe`，四项必需
检查成功。最后一次 receipt 的 75 项全部继承 source run 45748579007，执行数为 0；网站
45752331533 实际完成构建和草稿隔离检查。原 PR 描述仍是创建时“未验证”，已按真实结果
补齐；没有再次合并旧 PR 或将历史运行写成本轮新执行。

三路审查覆盖 AMG/adaptive、MPI/SIMD、HDF5。发现旧 PC 在至少一次已接受 Newton 更新后
耗尽 KSP 次数时，第二次 SNESSolve 重置迭代/函数计数并重新取得全部预算。原有线性对角
恢复测试只在第一次修正失败，未覆盖这一分支；物理验收并未因此失效。

依据 PETSc 3.23.7 的 SNES 接口与 NEWTONLS 实现，修复读取有效 SNES 上限、扣除已用
Newton 与 SNES 函数评价数，并以作用域恢复原值。新增诊断保留原字段；C1 非线性对角
回归在第一步 x=0→1 后触发真实旧 PC/KSP 耗尽，分别验证总预算 4 拒绝、5 允许，函数
预算、PETSc 选项覆盖和下一物理 context 的同会话恢复。独立源码复查未发现阻塞。

本地提交 c30afede 直接 push 缺少凭据，改用已连接 GitHub 的 blob/tree/commit/branch。
新分支不能使用 update_ref 创建（返回 422），改用 create_branch。远端源码 bce292a 的
tree=`b997abe9417e67a0c763d875a67e2e95fc394c77` 与本地完全一致，才进入验证。
保留本地原提交分支；没有强推 main、放宽保护或覆盖其他改动。

验证包装脚本不带可执行位，改用 `bash build/locked.sh`；负对照首次归档命令引用不存在的
bin/ar，已编译对象保留，改用 CMake 配置的 gcc-ar 继续。二者为编排问题，非数值失败。
旧 main 的 nonlinear_system.cpp 重新编译，链接本轮新测试，1 rank 确实退出 1 并命中
指定预算断言。新源码随后增量构建三个目标，本地五项定向 CTest 全部通过（1/2/4 rank）。

仅补六次四步真实动脉对照，原公共 outer rtol=1e-11 与独立 max(1e-23,1e-10*rhs) 门槛
保持。24 步/48 修正全部通过；非实现者独立解析原始日志、owner VTU 与 22 条哈希，
最坏 ratio=.7453555129217156，最大五场差4.682969483404888e-13。实际动脉没有重建重试，
其作用是物理无回归检查，不冒充预算缺陷的自然复现；本轮不采性能重复样本。

源码 [CI 45757133771](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45757133771)
实际17项 Release全通过、无跳过/复用；source tree与本地一致。文档/证据在验证结束后
提交，最终四项检查和合并以PR#56的GitHub状态为准。完整原始数据、命令、JUnit、源码
身份及独立审计见[HPC-06证据](../research/data/adaptive-retry-budget-2026-11-26/README.md)。
按eonsim-knowledge-capture形成[预算草稿](../../website/drafts/adaptive-pc-retry-budgets.md)，
其复用价值是区分应用级求解预算与内部库重启计数；草稿保持未发布。

## 2026-11-26 · HPC-05 — 五项实现、失败闭环与证据审计

核实 #54 已合并、main 为 f8dbd699 后，在保留的 PETSc3.23.7 Release 工作区建立
`codex/hpc-five-track-optimization`。分工实现聚合AMG/自适应、SIMD/ghost验证及HDF5，
主任务集成真实FSI阶段拆分、稳定范数、输出路由和CI选测。初始30文件在eec28ec同步。
直接git push缺凭据，改用已连接GitHub的blob/tree/commit/ref工具；每次验证远端tree
与本地commit完全一致，普通expected-SHA更新分支，没有强推或绕过保护。

### 实现中发现并关闭的问题

- FieldAcceptance拥有MPI_Datatype/Op后不可复制，改成按layout/constraints重新构造诊断器。
- 不同rank选用不同归约协议或阶段回调会导致collective不匹配；复用原验证归约共同检查。
- 所有owned/halo异常都先End已发起ghost，再执行共同错误传播与stash排空，零owned避免空指针算术。
- HDF5成功替换会产生旧载荷，改为仅回收本进程创建且已被替代的payload；失败保留旧entry。
- 第一次构建仅测试代码混合auto推导string/path失败；bb4fd3b拆分声明，推送后增量重建。
- h5py缺失不阻断数据核验；2788970改为native h5dump XML、17位浮点和精确整数类型解析。
- 自适应很小压力对角项导致虚高相对漂移；改用同一行的新旧绝对行和归一化，保留年龄、
  迭代、上下文及一次重建保护。动脉仍几乎每次刷新，诚实记录其真实矩阵变化。

### 先同步、后执行的验证与性能

首轮15项定向Release全部通过，漂移改动只复验3项adaptive；21个profile Python检查通过。
9c4af0d把overlap开关嵌入既有真实FSI参考对照，37 次运行均符合预期，包含双线程、移动RCR、
重启、真实缩步、第二批recoverable/fatal；其中 3 次为预期失败（两次 fatal 注入和一次重试耗尽），
不计作正常收敛。共享CTest临时日志的覆盖副本标记为其他作业，独立日志
仍保留完整7项状态，没有重跑制造替代历史。

性能任务独占分时：SIMD24次调用/20测量对；组合装配32runs；同二进制MPI8runs；HDF5
较大输出24runs；AMG网格102runs加n12正确性10runs。核checksum一致，中位成本下降
30.99%～34.58%；MPI字段归约6→3，ghost阶段中位−41.34%，wall区间跨零。输出显著快于
ASCII却慢于binary。网格实际USER10→2–3，J仍10；n8/2rank adaptive配对线性−27.85%、wall−13.35%。
各实验完整物理/残差/输出/hash和统计由非实现者独立回放，不只检查exit0。

### 两种失败保留与严格动脉修正

8f7af90新规模驱动未请求pc_plan_report，30次进程虽退出成功，18个模式缺少所需粗层证据，
仍记为失败。a63aa2e补报告后直接执行带准入/预热的三重复完整研究，没有先重复一轮无关测试。

原5e-11请求的32步动脉粗网格fresh aggregate在第14步第二次修正出现FGMRES残差间隙：
报告7.35209e-20、CONVERGED_RTOL，但显式残差2.93746e-19超过2.42972e-19目标。按原门槛
保留失败，未用输出完整或物理场一致覆盖它。对照固定PETSc3.23.7源码/API，确认收敛检查
使用Hessenberg递推估计。ceaa680只增加公共--outer-rtol1e-11，默认5e-11及独立
max(1e-23,1e-10*rhs)门槛均保持；所有选择的迭代模式/网格共用更严格请求，唯一一次复测。

最终quick6/6、full30/30，312步624真实修正独立审计通过。最坏比.8439101351，场差
7.5813e-12<2e-6。六条完整32步轨迹通过；计时样本另为四步窗口，不能写成32步性能。
实际USER64→61/62、J64，四步计时无统一收益，没有继续参数搜索。

### 交付与适用范围

生产最终2788970，验证驱动ceaa680；docs在执行时处于编辑中，source_dirty如实保留，
独立审计确认实际helper/driver均与记录commit的Git内容哈希一致。归档原始失败、最终成功、
输入/分区、所有保存字段、完整日志与独立统计，并记录主程序基线88e6、候选b4fe7184。
微基准基线仅有保存时身份/哈希，不捏造其原始编译commit。

源码 `ceaa680c` 的 [Core run 45748579007](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45748579007)
实际 **75/75 Release、0 failed、0 skipped、0 复用**；选测阶段六组 Python 共 **75/75** 通过。
selection、Release、receipt 三项成功，merge checkout 为 `10bfcd6e4aaa2d592791bdb67cb08ef172189233`。
[Website check 45748578957](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45748578957)
成功，但该源码 head 没有网站改动，实际安装/构建步骤跳过，不声称新增 VitePress 构建。
最终证据/文档提交再核对最新 head 的四项必需检查，不把复用的 source 执行记为重新运行。

[完整证据](../research/data/hpc-five-track-2026-11-26/README.md)和
[知识草稿](../../website/drafts/hpc-five-track-optimization.md)随PR#55交付。main四项经典
保护已读取核实，最终head检查通过后按用户已授权的锁定head squash完成；不公开发布草稿。
证据只到共享单机性能1/2rank、代数1/2/4rank；本地未跑全量、Debug或旧PETSc。

本次接续完成独立源码审查和归档完整性复核：18 个分片、36,043,612 字节压缩包及
14,050 个成员（1,009,091,804 字节）均与 SHA256/大小清单相符，四个保留二进制身份一致。
修正 37 次运行的表述，区分正常求解与预期故障；仅文档更改，复用历史通过证据，本次未运行
构建、数值或性能测试。最终文档提交的 CI 按已有增量规则执行。

## 2026-11-26 · FSI-PC-04 — 实现、验收与独立审计完成

通过 GitHub 核实 main 为 `858f021`、#53 已合并且无开放 PR，恢复同一锁定 Release 工作区，
建立 `codex/fsi-block-amg-robustness`。工作区原 sparse checkout 排除了 `docs/research`，
恢复该目录后读取已有输入与证据；没有重新生成或改变历史材料。

源审查确认 twolevel 只有 rank/domain/component 常数列，尚无坐标旋转或完整多层 GAMG。
新增 owned 参考坐标的语义映射；旧镜像弹性示例须按 `x=1+thickness*(1-x)` 转换固体坐标，
独立双域直接使用实际 joined 参考位置。坐标只属于预条件器数据，不改物理残量/Jacobian。
检查 PETSc v3.23.7 的 `agg.c` 和 `gamg.c`，确认 scalar AIJ 支持显式多列近零空间，
插值复用仍更新 Galerkin 数值；不把 reduced xyz 设为固定 blocksize 3。

后续独立审查识别出 scalar-AIJ 多向量局部聚合的秩风险：全局正交不保证每个 aggregate
上的平移/旋转数据满秩。采用单活动标量常数的完整速度 GAMG，并将旋转富集限定于可显式
剔除局部依赖的 twolevel；`gamg + rigid` 明确拒绝，不静默删除用户请求的旋转模态。

在源审查中补齐无 `-pc_recipe` 时新粗空间选项的拒绝路径。首个源码推送前只做源阅读与
diff 完整性检查；首次实现 `e0703466` 及后续修复均同步远程之后才构建/执行。
交付 [PR #54](https://github.com/saitoasukakawaii/EONSim-new/pull/54)，其合并状态以 GitHub 为准。

### 实际失败与有界修复

锁定 PETSc 3.23.7 Release 增量构建完成后，三个代数检查共同报 PETSc wrong order：
GAMG 尚未构造层级，不能先调用 `PCMGSetCycleType`。a7e0 将 V-cycle 作为 setup 时生效的
默认配置，推送后重编；`pc_plan_mpi1/2/4` **3/3**、RCR/动脉/recipe/域布局 **4/4** 通过。
独立制造矩阵直接检查约束模态、刚体空间、退化/空 owner 和更新前后 Galerkin 数值。

初次远端 e070 run `45739848423` 的 workflow 最终 cancelled，但 numerical command 已运行
完成并 exit 8，实际 **50 通过、6 失败**。五个是上述 GAMG 顺序错误；另一个 `insert_fatal`
标记实际具有 `team=2,batch=1,thread=0`，但 stdout 被 stderr 的 `EONSim rank ` 前缀拼接，
验证器的行首匹配漏读。88e6 在 collective 错误传播前显式刷新标记，不改 parser 或门槛；
推送、重编后受影响 `fsi_coo_verification` **1/1**，37 solves/四类实际第二批故障通过。
最终原始 fatal 日志的完整标记均在 rank 错误诊断之前；不将此解释为所有 MPI stderr 已串行化。

短命令 wall 受 Python timeout wait 轮询影响，不能用于可靠细粒度比较。1ab 增加本地阻塞 wait
及独立 watchdog，保留 8/8 中间 quick 和 7/7 控制。进一步源审查指出默认 SIGTERM 会绕开
Python cleanup、Timer.start 抛错可能留下子进程；88e6 用 scoped handler、process-group 清理
与有条件 join 修复。推送后 **9/9** 离线控制通过，原部分日志、真实退出码、TERM/KILL 清理均保留。
没有改共享 Runner、方程、物理容差或 CI 规则。两个新选项另通过 1/2-rank 实际缩步、直接参考
及检查点重启；其子进程 stdout 未保存，独立复核范围明确限定到保留的字段、拓扑与 checkpoint。

最终 88e6 源码 CI run `45741570996` 及网站 run `45741571017` 全部 success，实际执行
**56/56 Release + 10/10 Python**，数值复用为 0；CI merge preview `3d83542b` 与源 tree 一致。
此前 a7e0 的三个执行 job 和 receipt 虽成功，workflow 仍为 cancelled，原记录保留该区别。
最终证据/文档提交另核对最新 head 的检查，不将其复用记录冒充新的数值执行。

### 最终测量与来源区分

最终生产/驱动源码 `88e6c3359b742735877177eb4584b987caae1790`，二进制 SHA256
`c57ab409a125d759fd51513cf5c03024feec2f67a0f224fd1aa40cc87be1cf09`。
原 a7e0 二进制和 1ab 驱动的来源分别保留。88e6 生产增量仅为故障诊断刷新，
此前代数/RCR/retry 的通过证据仍适用，本地不重复运行这些路径；未运行全量、Debug 或 3.19.6。

最终 quick **8/8**、full **40/40**、robustness **30/30**，共 **656 接受步、1,282 次修正**。
包括 8 条完整 32 步轨迹，以及 `rho_s/rho_f=1,.1,.01`、`dt=1/32,1/128` 的六组八步直接解对照。
独立重读每个原始 log/owned-VTU、输入/分区/源码摘要、实际 dt/压力 ramp、求解器观察、真实残量
和计时算术；所有 78 runs 通过。最大真实残量/门槛 `0.6010254969`，最大五场相对峰值差
`2.6170667e-9 < 2e-6`。a7e0 的 20 次筛选和 1ab 的 8 次中间准入另存，不冒充最终性能样本。

性能采用每配置一次预热与三个四步交替配对；共享主机，不并发数值运行。
细网格 rigid 完整轨迹外迭代 `5445→5050`，四步 wall 配对中位变化 `−10.79%`
（范围 `−13.14%～+0.44%`），linear `−15.10%`（范围也跨零）；粗网格无耗时收益。
GAMG 两档 wall 配对中位变化 `+5.35%/+4.83%`，不作为速度优化默认启用。
更丰富粗空间和真实多层能力已经验收，但通用加速、网格无关复杂度没有证据。

完整命令、初始失败、原始材料、独立统计与限制见
[验证索引](../research/data/fsi-block-multilevel-2026-11-26/README.md)。
[算法草稿](../../website/drafts/fsi-reference-modes-and-gamg.md)已补实际证据，保持未发布。

## 2026-11-26 · FSI-PERF-03 — 实现、测量与独立审计完成

用户授权顺序为代码完成、推送远程、算例验证、最后受保护合并。恢复分支
`codex/fsi-performance-runtime` 的 `47237a0`，基线是 #52 已合并的 `2dcb06c`；旧构建不可用，
先按锁文件恢复依赖，未在源码推送前编译或运行算例。生产实现推送为
`7e8868e433fb0040806a6faf3ba8cd289a2aa3f1`；带权 driver/收据为
`3e366c89e40af79019f31280dd2c47de02bda413`，输出校验修复为
`7d86f38b03e42615d7b1937580b105f3484f4eca`，两个 driver 提交未改变测量二进制。

### 实现与实际定位

独立审查覆盖压力解析列、AD 28→24、紧凑 AIJ alias/贡献次序、持久团队和主线程插入异常。
旧 threaded fault fixture 的每 rank 单元不足 64，无法验证下一批；改为 n=3 的 162 个单元，
四种故障均实际命中 `team=2 batch=1`：worker 来自 thread 1，insert 来自主线程。
两种可恢复故障各缩步一次 `.008→.004`；两种 fatal 两 rank 传播且无接受步/VTU。
最终验收与原始反力共用一次独立新组装，Jacobian-only 路径不发布无消费者的残量 COO。
合资格 Schur 起点复用/延后保留状态失效条件，新增真正的 J/USER 工作计数及 rank-local 报告。

分区改为稳定分桶、前缀编号和显式成本，非空权重把实际 cell_part 纳入指纹，默认身份不变。
VTU 默认压缩边界节点，流式 raw binary 使用 LittleEndian/UInt64 长度头；全部 ID/owner/字段按原 local
顺序重映射。单元与 IO 层未引入 PETSc/MPI 依赖。源码及配置见
[实现说明](FSI_RUNTIME_OPTIMIZATION.md)。

### 推送后的定向验收及来源复用

锁定 PETSc 3.23.7 / Open MPI 5.0.8 / GCC 15.3.0 Release，本地 **17/17** 通过，CTest 210.02 s。
其中 FSI COO/线程检查 37 solves、9.20 s；Poisson/输出检查 0.85 s，含 `2^53+1` 精确 Int64、混合
Tri3/Quad4 offsets、full/compact boundary 和 volume-only。全部实际命令及选测清单保存在
[本轮证据](../research/data/fsi-runtime-2026-11-26/README.md)。
源码 [7e CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45711876709) 实际执行
**48/48 Release、24 Python**；[3e CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45714273854)
实际 **1 Release、21 Python**，另 **47 项复用原通过证据，本次未运行**；
[7d CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45715315451) **0 项新数值执行、48 项复用**。
本地未运行全套、Debug 或 3.19.6，文档收尾不重算已验收路径。

### FSI 性能及独立重放

四组共 **88 runs / 880 接受步 / 1,760 次线性修正**。每配置一组预热和三个交替配对，
共享 AMD EPYC 9V74 主机，预算 9 CPU、10,451,427,328 B 内存，性能仅 1/2 rank。
独立审计核验 8,502 条文件哈希收据、968 个保存状态，按 domain+Int64 stable ID 重读体场、
拓扑、ghost/owner 和 CSV；逐步计时、配对变化和 median/min/max 全部一致，首次审计 0 errors。
最大场差 `4.440892098500626e-16`、历史差 `2.9841559419667343e-15`，真实线性残量/门槛最大
`0.0906395256835613`；前两组缺失历史 partition shard 哈希收据的限制没有事后补写为原始证据。

初始切线消融中，同一候选二进制/twolevel 的每次 10 步完整 J 与 USER 均 **30→20**：
callbacks 保持 20，预装配 **10→1**、一次消费 **0→1**、延后 **0→9**；场、历史差精确为 0，
迭代轨迹相同，wall 配对中位数下降 **12.060%–25.594%**。
显式权重 `10:5,20:1` 的 n=8/2-rank 本例 wall **−10.585%**、assembly **−29.089%**，
但 finalize **+24.555%**。默认收益混合，COO 双线程单 rank wall **+3.900%**，均保留真实回退。

### IO driver 失败、最小修复与输出证据

3e driver 已完成 **24 次离线 prepare** 后，首个输出求解返回 0、`reason=CONVERGED_RTOL`，
数值/成功标记正常，但验证器只解析数字键，读取文本 reason 触发 **`KeyError('reason')`**。
原失败 results/log 原样保留。7d 改为校验文本收敛理由，并增加分阶段入口；推送后只重跑
output，不重复已完成的 prepare，也未改方程或接受门槛。

独立核验 2/8/32 分片的 **168 对 P1 HDF5** 内容；4 组空 dataset 的 h5diff 提示进一步用零尺寸和
相同类型核实。分片数不是 MPI 求解 rank 数，也不代表 P2 分区验收。
修复后的 **32 output runs** 含 8 次预热，84 VTU / 28 PVTU 与源网格逐数组、稳定 ID、方向拓扑和
字段精确一致；有符号零按数值相等解释。Binary 对同样紧凑 ASCII 的 output 中位变化为
1/2 rank **−81.338% / −82.010%**，字节 **+0.815% / +3.060%**，不把更快写出等同于更小文件。
计时不含 fsync；分区 profile 不含 mesh import；各阶段 rank 最大值从未相加为 wall。

按 `eonsim-knowledge-capture` 的 development-log 模板更新
[未发布草稿](../../website/drafts/fsi-runtime-cost-and-output.md)，沉淀一次性数值复用、成本权重和数据身份的证据边界。
本记录最近核验 [PR #53](https://github.com/saitoasukakawaii/EONSim-new/pull/53) 为 open / Draft，
head `7d86f38`、mergeable clean，main 的四项保护检查配置正确；尚未声称 merged。
最终证据 head 检查通过后按既有授权受保护合并，后续权威状态由 PR 核验更新。草稿保持未发布。

### 接续交付审计

接续任务恢复上述完整工作区及待提交证据，`git fetch origin main:refs/remotes/origin/main`
确认 main 仍为 `2dcb06c`；远端 PR 源码仍为 `7d86f38`。三个独立审查分别核对
FSI/非线性求解器、分区/VTU 与原始证据，未发现阻塞交付的缺陷，未追加推测性源码改动。
复读九个归档分片，验证全流 SHA256、全部 14,435 个成员的摘要/大小/模式，
并从 88 份 FSI 日志重新核对 880 个接受步、1,760 次线性修正及全部配对统计；
32 次输出和 24 次准备的统计、二进制哈希及历史 driver Git blob 一致。
`git diff --check` 通过，`git diff 7e8868e..HEAD -- src include CMakeLists.txt environments`
为空，既有数值证据适用于最终生产源码。GitHub 回读确认 `7d86f38` 四项必需检查成功，
Release job 明确记录无新数值执行，保留原通过来源。此接续审计没有重新编译或运行求解器；
仅提交缺失的证据与文档，随后核验最终 head 的保护检查及合并结果。

## 2026-11-25–26 · FSI-PERF-02 — 适用优化、回退修复和证据交付

用户继续要求完成 EONSim-new 性能优化。核实 PR #51 已合入 main `4e25e2a7b1aa921dc473fe09cd5f9b3f09d4645f`，
从该点在 `codex/fsi-performance-completion` 开发并创建 [PR #52](https://github.com/saitoasukakawaii/EONSim-new/pull/52)。
7f3d12ed 与 2b0b30bc 两次实现均先推送后编译/验证；测量工作树与构建来源均 clean。
知识草稿仍留在 `website/drafts/`，没有晋升公开文章。本文不把 PR 提交写成已合并。

### 实现与独立审查

默认 AIJ/COO 共用精确物理图，保留移动 RCR 的速度行/压力行到面内几何列。
残量默认固定 COO，包括实际 SNES line-search Vec 的预分配；失败先同步，成功后才发布部分缓冲。
局部 COO K→U 保留 contribution→slot，主线程保持原贡献相加次序；OpenMP 仅执行纯单元核与私有暂存。
线性参考 mesh 和解析面积导数移出 AD，流体仍传播全部当前几何、metric 与跨场导数。
合资格 Newton 会话及 field/diagnostic 缓冲跨步复用，数值 Jacobian/PC 始终刷新。

审查在推送前发现 keep/release 判断是 rank-local，而 SNES 析构需要 collective 一致。
修为 MPI_MIN 共同决定，增加仅 rank 0 关闭复用的普通/双 COO 连续求解测试；未声称曾实测死锁。
另外审查 callback 借用范围、Workspace 析构顺序、实际 Vec ID、失败 stash 清理和 USER PC 数值刷新。
BAIJ 因异构有效编号不采用；真正 halo/内部单元计算重叠因历史细网格 ghost/solve 仅 0.015%–0.023% 不新增。

### 实测回退与修复

7f3 首轮 local Release **13/13** 通过，构建 43.153 s / CTest 73.414 s。
首批 default/COO/threads 共 80 次、1,600 步运行全部通过数值门槛，但 COO 细网格单 rank
一次性准备配对中位数 **+23.03%**：plan 29.445→207.212 ms，system 156.877→33.014 ms。
压缩仍带来 RSS −6.28%，因此保留 K→U，把 K 项全局间接排序改为 local-row bucket 和桶内列排序，
owned 算术索引、ghost 二分与重复行查找缓存；生成唯一坐标的全局顺序、value_slots 与数值 scatter 保持。
填好 permutation 后提前释放 K 项临时行数组。

修复 2b0 推送后，只运行受影响的 `fsi_coo_verification` **1/1**（31 commands，1 个预期失败），
构建 26.815 s / CTest 9.151 s；107 个共有数值摘要与 7f3 相同。
重跑最终 COO 的 32 次/640 步，初始化四组中位数下降 20.17%–47.72%，细网格单 rank **−39.90%**、双 rank **−47.72%**。
未重复不受影响的默认/线程性能，也未将其来源改写为 2b0。

### 最终证据及审计修正

最终三组共 **80 次运行、1,600 接受步、3,200 线性修正**，含 20 次预热；另外保留旧 COO 32 次/640 步。
默认 assembly 配对中位数 −9.47%～−20.34%；COO RSS −2.13%～−8.89%。
默认细网格单 rank RSS +4.01%；部分 wall 配对范围跨零，多线程和矩阵 COO 维持显式选择。
新版每次首步新建、后 19 步复用；全部每步 SNES/KSP=2/2，物理方程与接受门槛未改。

独立审计核验 13,787 份哈希、985,204,950 B，重读 1,680 个状态/5,040 体 VTU，
最大字段差 6.661338147750939e-16、历史差 2.609024107869118e-15、ghost 差 0，
最大真实线性残量/门槛 0.00019408852157546064。两次审计辅助程序修正均保留原尝试：
首步 RSS 六位有效数字产生 12 B 表面下降，改按原 token 的半末位区间核验，聚合仍严格取原打印值 max；
Python 3.12 的 sum 与逐项 += 相差 1 ULP，改按统计定义 sum(raw steps) 重算。均未更改物理或统计门槛、原始数据或重新求解。
GCC Tri3 sort 小数组警告经静态边界审查属不可达大范围分支，未关闭警告或增加无关 Debug。

源码 CI 7f3 在 merge `9393f27` 实际 **51/51 Release、65 Python**，
2b0 在 merge `a071ed2` 实际 **28/28 Release、6 Python**，另 23 项复用首轮证据。
四项必需检查的来源与状态均读取 GitHub；分支前进而 PR head 曾滞后，通过重新打开同一个 PR 刷新，
未将旧 head 的成功检查当作新源码已验证。

归档 21,848 份原始逻辑文件、4,421 个内容对象和三个实际二进制，压缩流 19,946,772 B，
分为五块并核验全部对象/清单/重组 SHA。后到的 2b0 CI 收据单独保存相邻 JSON，未冒充已在压缩包内。
[完整命令、逐组统计、限制与重放](../research/data/fsi-performance-2026-11-25/README.md) ·
[审计](../research/data/fsi-performance-2026-11-25/independent-audit.json) ·
[知识草稿](../../website/drafts/fsi-performance-completion.md)。
本地未运行全量、Debug 或 PETSc 3.19.6；本任务未证明多节点/GPU 或生产网格普遍加速。

## 2026-11-25 · FSI-ASSEMBLY-01 — 实现与验证完成，待用户 review/merge

基线为 GitHub 已核实的 main `f7acccb7a8239c60a2d2be193a158ac430851dcf`。
独立分支 `codex/fsi-assembly-performance`，交付 [Draft PR #51](https://github.com/saitoasukakawaii/EONSim-new/pull/51)。
生产实现 `df6e9ac63f8b2d47c05b98ac3839c07c28e40a2e` 和计时驱动修复
`b2ccd96419091c669b8dceae4369c5b255f47f57` 均先推送再执行相应验证。
实现与本地验收完成，保留 Draft，合并留待用户审核。

### 实现和独立源码审查

消除 PREALLOCATOR→临时 AIJ→逐行容量→第二 AIJ 的重复准备，直接转移最终 AIJ 所有权；
physical-slot ghost 编号交换不再生成无用 nodal adjacency/field 元数据。
缓存单元测试行、试探列及 trace 掩码，融合 AD primal/Jacobian，可选压缩 COO 含全部刚体／RCR 项。
界面反力重放仅遍历两域实际接触界面的单元并复用缓冲，仍采用未投影的物理残量。

独立静态审查核对局部结构零、不同的 test/trial 映射、变步长链系数、出口几何导数和贡献顺序。
固定拓扑缓存不缓存 `mesh_dt` 对应的权重；每次尝试按当前时间参数刷新，保留 retry/restart 语义。
COO 重复 alias 由 PETSc 累加，残量单独求值不更新矩阵，失败同步后才发布数值矩阵；
材料、端口及时间历史仍只在完整接受步提交。方程、时间离散与数值接受门槛未改。
推送前静态审查修复了空 rank 隐患：COO 模式按 `coo && j` 判断，不能依赖可能为空的值缓冲指针。
该问题没有伪称发生过运行时失败。

### 推送后的本地 Release 验收

在 clean df6e9ac 源码与锁定 PETSc 3.23.7 / Open MPI 5.0.8 / GCC 15.3.0 环境执行：

```bash
OMPI_MCA_smsc=^cma bash scripts/cloud/run.sh 3.23.7 release explicit \
  /workspace/scratch/6d25aa929185/pr42/.cloud \
  /workspace/scratch/d56ec93a621c/assembly-tests.json
```

**8/8 通过，零失败、跳过或超时**；构建 41.015 s，CTest 35.443 s。
实际选测为 `nonlinear_acceptance`、`nonlinear_acceptance_mpi`、`fsi_element_jacobian`、
`fsi_coo_verification`、`fsi_metric_stabilization`、`time_retry_verification`、
`domains_verification`、`fluid_coo_verification`。
新矩阵所有权测试包含仅由远程 rank 产生的图、移出 owner 为空、Mat 对象身份不变与重复 solve。
融合单元在 24 组配置下对独立 double 残量作 48 个 fluid/ALE 方向比较，最大相对差 `2.23866e-10`。

新增 FSI COO 验证的 27 次 solve 覆盖刚体、共享网格弹性、独立双域 Neo-Hookean、固定/移动 RCR，
以及 1/2 rank、变步长、跨后端 restart、真实 nonlinear retry 和失败后 checkpoint 不污染。
最大 owned 字段差 `4.617972670928339e-13`、归一化历史差 `5.920530605376608e-14`；
移动 RCR 全局 Jacobian 相对 FD 差 `1.98755e-08`。真实 retry 缩步 3 次，接受 dt=0.0125。
metric 检查包含 BE/BDF2/generalized-alpha；既有 Neo-Hookean retry 恢复到 dt=0.00125，1/2 rank 均完成 32 步。
共享 NonlinearSystem 的既有独立流体 COO 检查覆盖 1/2/4 rank。

### 性能驱动缺陷、修复与固定来源

实际基线二进制来自 clean `c4fb266edec94afbf610cb1379dd1595ed96ae40`，
其 src/include/tests、CMake、依赖锁和 cloud 构建输入与 f7acccb 无差异；候选二进制来自 df6e9ac。
各 campaign 保存二进制 SHA-256、源码与驱动版本、环境、输入、命令、原日志、保存场和退出状态。
两组首轮 pilot 各 32 次运行的数值检查通过，但外部 wall 呈约 50 ms 台阶。
独立检查和源码审查定位到 POSIX `Popen.wait(timeout=...)` 的轮询等待。

b2ccd 改为阻塞 `wait()`，由独立 watchdog 负责超时及进程组清理，正常计时不再轮询；
失败和超时仍保存原始收据。修复先推送，再串行重做默认与 COO 两个正式 campaign。
`perf-default`、`perf-coo` 原始 pilot 完整保留，wall 数据不用于最终结论；
正式结果仅来自 `perf-default-final`、`perf-coo-final`。
生产 C++ 未改变，复用 df6e9ac 的 8 项本地收据，没有为驱动修复重复编译或重跑该选测。

### 最终成对基准与实际取舍

共享主机的 CPU 标识为 Intel Xeon Platinum 8573C，可见 CPU 0–8，未验证独占物理核绑定。
每 rank 一线程，两套网格共 771/6,147 单元、703/5,367 DoF，1/2 rank，每次五个 BE 步。
双方显式 PREONLY/LU/SuperLU_DIST，使用相同输入、solver/linear report；候选另有一次装配计划报告。
驱动参数为 `--subdivisions 4 8 --ranks 1 2 --steps 5 --repeats 3`，
第二个 campaign 最后追加 `--candidate-options -fsi_coo`；每组一对预热、三对交替测量，串行执行。

两次正式 campaign 合计 **64 次运行（48 次测量、16 次预热）、320 个接受步、640 次线性修正**。
每步 SNES/KSP 次数均为 2/2，逐步时刻、物理接受、全部保存场和 ghost、接口平衡与 CSV 历史一致。
默认最大场及历史差为零；COO 最大场差 `2.220446049250313e-16`，历史差 `1.8158547268845473e-15`。
真实线性残量保持 `norm <= 1e-12 + 1e-10*rhs_norm` 门槛，最大 residual/limit 为 `0.000160287150638544`。

默认 assembly 的四组配对中位数下降 **2.72%–11.81%**，COO 下降 **30.16%–43.37%**。
统计量是逐对 `candidate/baseline−1` 的中位数，不能用双方独立中位数之比替代。
所有 COO 整次 wall 变化范围均跨过零；细网格单 rank 峰值 RSS 配对中位数增加 **27.81%**，
2 rank 增加 **12.29%**。因此默认保留 MatSetValues，COO 继续显式开启，没有宣称普遍整次加速。

COO 唯一 nnz 从 36,643/364,635 降为 27,226/260,010，减少 25.70%/28.69%；
对应贡献值缓冲合计 1,271,880/12,765,704 B，不含映射及 PETSc 内部存储。
所有候选记录 `matrix_mallocs=0`、`nnz_unneeded=0`；唯一 nnz、贡献数与峰值 RSS 必须分开解释。
新 `fsi_assembly_plan` 给出候选初始化细分；旧通用 solver setup 不包含图和系统构造，
因此本轮没有测得可比较的旧/新图初始化百分比收益。各 rank 最大分项还可能重叠，不能相加当作整次 wall。

### 独立证据重放与源码 CI

独立重放读取最终两组证据，核对 3,328 份运行文件哈希、1,152 份 VTU、384 个保存状态、
3,118,848 个 owned 标量值、1,280 条字段接受记录及全部 640 次线性修正，并重算配对统计，未发现不一致。
归档初审发现已登记的保留二进制尚未对应最终内容对象，随后补齐两个实际可执行文件、审计和 CI 收据。
[最终归档校验](../research/data/fsi-assembly-2026-11-25/archive.json)的 `final_packaging_verification` 已通过，
核对所有内容对象哈希、大小及清单引用，缺失和孤立对象均为零，两个实际二进制字节流也已核对。
该最终校验关闭独立审计中保留的中间 `pending packaging` 状态，没有重新执行数值求解。

b2ccd 源码的 [Core numerical validation #104](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45632206852)
在 PR merge commit `ad0cbf5965c6d83e7d578d9ffe549f0e6c84e9b0` 上实际执行
**55/55 项 PETSc 3.23.7 Release 数值选测**，零失败、跳过，`executed=55`、`reused=[]`。
选择脚本的 **65 项 Python 检查（26+6+6+11+3+13）**通过；
[Website Build Check #124](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45632206859) 通过。
Debug 和 PETSc 3.19.6 手动 job 跳过；本地只运行上述 8 项定向检查，未运行全套、Debug 或 3.19.6。
55 项是 CI 的实际选测范围，不作全量推断，文档后续提交也不记为新数值执行。

[实际命令、完整性能范围和归档](../research/data/fsi-assembly-2026-11-25/README.md) ·
[独立审计](../research/data/fsi-assembly-2026-11-25/independent-audit.json) ·
[CI 来源](../research/data/fsi-assembly-2026-11-25/ci-source-b2.json) ·
[算法草稿](../../website/drafts/fsi-sparse-assembly-plan.md)。
单机小网格和五步成本不证明多节点扩展、GPU 收益或长时间生产算例加速；草稿未发布，PR 待用户 review/merge。

## 2026-11-25 · FSI-PC-03 — nodal 结构反馈与有界内层响应

从 PR #49 已合并的 `296246e53d895f29ea3d0f7e5c960dc26b1426dc` 开始，
分支 `codex/fsi-block-efficient-schur`，交付 [PR #50](https://github.com/saitoasukakawaii/EONSim-new/pull/50)。
本轮用户明确授权“代码先同步远端、再运行算例、最后合并”，取代上一轮人工合并限制。
每次源码及验证器修订均先推送后运行；四项必需检查与 head-locked squash 规则继续适用。

### 实现和独立审查

`664a6238ab08a42639a6c180addc99ddbf38886b` 实现可选的结构 USER 矩阵 `K−G H_F E`。
混合小块同时包含活动流体速度和压力，区分 mode、space、domain 及 boundary/vertex；
RCR tag 与数值相同的体节点 ID 不混组。行、列最大值平衡后选主元求逆并恢复原单位；
不因压力和动量数量级不同而直接误判奇异，也不加压力钉点、正则或隐式回退。
共享状态复用 IS、乘积图和 P handle；每个约束后成功 Jacobian 只刷新一次。
默认 nodal 结构应用一次 GAMG/Jacobi。压力 nodal 原算术与完整根 Jacobian 保持原路径。

独立代数 oracle 含非对称交叉块、4/3/1 维局部块、缺分量、不同 mode、约束行、
同 ID 的 RCR 实体、跨约 30 个数量级的混合尺度、数值刷新、奇异/非有限拒绝与恢复。
1/2/4 rank 三项通过；RCR、nodal retry 和初筛三个 CTest 也通过。
两名交叉审查者核对了缩放还原、所有权、矩阵生命周期和 collective 次序，没有发现阻断项。

### 性能筛选的负面结果与方向调整

初筛细网格原 a11/结构 FGMRES20 的线性时间 49.117077 s；结构 PREONLY 下 a11/nodal
分别为 68.456574/65.788333 s。节点矩阵正确不等于效率提高，故不提升为默认。
两项粗网格有界探测分别给出 nodal 加回结构 FGMRES 的 6.716347 s，
以及 a11 保留结构迭代、只把流体改成 PREONLY 的 0.907051 s；这些仅为单次四步探测。

随后固定同一 664a623 二进制，采用 `66b0a62af6575d8a98d85b7c90d88d6e22666439`
驱动显式比较旧/新 added_mass 和 twolevel 响应，另保留 direct、coupled_nodal。
72/72 次运行通过，含 12 条完整 32 步轨迹、预热和三次交替四步计时。
细网格线性中位数 added_mass `44.477524 → 6.506006 s`，twolevel `3.931200 → 0.609956 s`；
外层迭代从 354→661、563→682，说明只看外层次数会误判。
最大真实残量/目标比 0.5547250921，最大相对场峰值差 3.1382040814e-11；全部接受条件保持原值。
直接法在这两套小网格上仍最快；不作强扩展或一般问题加速结论。

### 验证器缺陷和修正

首轮纯 Python 正负对照 21/22 符合预期：早期错误的 KSP 类型会被后续正确的最后一次快照掩盖。
66b0a62 改为检查每个目标 prefix 的所有观测，并核对每 rank 的观测总数等于接受步数；
修复后扩展至 25/25，含缺失、重复和错 rank 的早期观测。原失败与其输入保留。
独立重放进一步按接受步区间核验每 rank 恰有一份目标观测。
独立重放的静态复核另发现只记录 KSP reason 而未限制的问题，在推送前补为
根正成功原因、目标正成功或有界迭代 ITS、PC_NOERROR 的检查；该项没有伪称发生过运行时失败。

### 最终源码的重新编译与验收

`c4fb266edec94afbf610cb1379dd1595ed96ae40` 仅把 added_mass 流体响应和 twolevel 速度响应
的默认 KSP 类型改为 PREONLY；保留显式 FGMRES 的 1e-4/20 预算，结构 a11 仍为 1e-2/20。
新的近似结构作用是 `K v−G B_F(E v)`，不能把完整 Schur 容器当作精确流体逆；
一次 PC 作用内仍可能有依赖右端的粗层迭代。外层完整 Jacobian 继续用 FGMRES。
`linear_report` 是诊断，严格真实线性残量门槛由验证器执行；生产物理接受条件未变。

推送并与远端树核对一致后，执行
`scripts/cloud/run.sh 3.23.7 release explicit /workspace/scratch/6d25aa929185/pr42/.cloud build/ci/fsi-efficient-defaults.json`。
clean Release **9/9 通过**：pc_plan_mpi1/2/4、fsi_tube_rcr、pc_added_mass_retry、
pc_added_mass_nodal_retry、pc_twolevel_retry、pc_recipe_restart、pc_recipe_hybrid。
新增物理变体涵盖 rigid、domains、hyperelastic 的结构 nodal 和 quantity-twolevel；
默认实际 KSP/PC 类型、非零 RHS 的一次 PCApply 等价、独立 main/inner/upper overrides 均通过。

同一推送中的独立标准库重放退出 0，核对 2,635 份文件、72 份日志、1,248 次修正、
2,028 个必要求解器观测、468 份体 VTU 和 156 个保存时刻的 780 项字段比较。
该比较数含 130 项直接参考自身对照；其余 650 项对应候选。重放仅重算记录时间的中位数，不重建实际墙钟。
初筛与历史失败仅核对哈希，未混入最终 72 次数值重放通过数。

[源码、环境、每条命令、CI 与原始归档](../research/data/fsi-block-efficiency-2026-11-25/README.md) ·
[配置指南](FSI_BLOCK_PRECONDITIONER.md) · [算法草稿](../../website/drafts/fsi-schur-response-cost.md)。
c4fb266 的数值 run `45622859538` 与网站 run `45622859337` 四项必需检查均通过。
CI 在 GitHub merge commit `aa248d65` 上新运行 15 项数值检查，全部通过，另复用 39 项兼容来源收据；
head/base 和逐项来源保存在 `ci-source-c4fb266.json`。最终文档 head 仍必须获得自己的四项检查。
历史证据复用按来源记录；文档后续提交不计为新的数值执行。
本地未运行全量、Debug 或 PETSc 3.19.6；知识文章未公开发布。

## 2026-11-25 · FSI-PC-02 — 本地及源码 CI 通过，待用户审阅

基线 `f50a4a4338689c9a065bee30ae4a7f3f52c5002e`，分支 `codex/fsi-block-completion`，PR #49。
本轮遵循用户要求：源码先推送远程，再运行相应数值验证；最终由用户审核并合并。
PR 保持 `manual-review`、`no-automerge` 标签，不执行自动合并。
**最终验证 head `b52281d7585ead08e545f29f8d83eca9177e7eac` 推送后，本地 clean Release 8/8 通过；该源码远端 53 项 Release、58 项 Python 及证据/网站检查通过，待用户审核。**
[实际命令、原始收据与复现](../research/data/fsi-block-2026-11-25/README.md)中的归档保留原 `build/...` 路径；下述工作路径可据此对应。

### 实现与审查范围

- `added_mass` 在 dynamics 内消去完整流体速度/压力块，构造结构 Schur 作用；结构 A11 用作预条件，外层继续保留完整 Jacobian 和 ALE 耦合。流体及结构内层采用有界迭代，外层要求 FGMRES。
- `twolevel` 在 hybrid/quantity 的联合流固速度块上建立稀疏分区常数插值和 Galerkin 粗校正；恒等约束行不进入粗空间，允许空本地块和全恒等退化。它不等同于完整多层 AMG 或网格无关迭代证明。
- 使用 PETSc 公共 API 分别配置 Schur main、interior、upper，按对象身份去重并保留各自 prefix；独立 upper 仅适用于 FULL。完整 fluid 的辅助子树也递归配置与验证。同一语义节点的 nodal USER 压力矩阵共享并按 Jacobian 装配刷新一次。
- interior postsolve 通过公开 `KSPCheckSolve` 传播真实 breakdown/PC failure，同时允许有界 ITS；失败报告保留原 field0/field1 路径并增加独立 inner/upper。最终源码只读审查未发现当前固定布局、共形 FSI 范围内新的 collective、对象寿命或算子替换阻塞问题。

### 首轮失败、根因与生产修复

统一采用锁定 PETSc 3.23.7 Release，经 `scripts/cloud/run.sh 3.23.7 release explicit <locked-prefix> <selection.json>` 运行增量选测，不执行全量或 PETSc 3.19.6。

| 源码提交 | 实际检查与结果 | 原始证据 |
|---|---|---|
| `d9f58572e67ffa3636460e21d6d864ea560c8329` | 编译成功；`pc_plan_mpi1/2/4` 全部失败，0/3 | `build/validation-history/algebra-d9f5857`；原收据记录 `dirty=true`，保留原值，不称 clean-head 验收 |
| `0f16d567fa908de9c374621fef2a8ebc48f24dfc` | 增加失败专用诊断后，仅复测 mpi1/2，仍 0/2；没有放宽原断言 | `build/validation-history/algebra-0f16d56` |
| `b8ac03ab162715fca24009f18903da8116ef4ecc` | 修复后 `pc_plan_mpi1/2/4` 3/3 通过，包含独立 Schur/粗空间 oracle、数值更新、空 rank、辅助 KSP、零残量拒绝及故意 PC 故障 | `build/validation-history/algebra-b8ac03a`，clean Release 收据 |

MPI 故障根因为 PETSc GAMG 创建时设置 `useAmat=true`，该状态在用户将 PC 改为 BJacobi 后仍保留。
MPI BJacobi 因而在隐式 Schur 算子上提取不支持的对角子块；串行路径避开该调用。
对已推送二进制加 `-fieldsplit_dynamics_fieldsplit_structure_pc_use_amat false` 后，原奇异局部 ILU 正确传播为
`FACTOR_NUMERIC_ZEROPIVOT` / `DIVERGED_PC_FAILED`。生产修复在语义及 legacy 默认创建后明确选用已装配 P，用户 options 仍最后生效。
串行 `twolevel_identity` 的失败实际发生在压力 GAMG；联合速度的全恒等退化本身正确。
对数值上严格对角且对角项有限、非零的叶子默认直接使用 Jacobi，保留原测试及精度标准。

### b8 物理批次与 retry 精度诊断

`build/ci/fsi-block-physical.json` 的 7 项选测结果为 **5 passed / 2 failed**。
通过：`fsi_tube_rcr`、`pc_twolevel_retry`、`pc_recipe_restart`、`pc_recipe_hybrid`、`schur_verification`。
失败：`fsi_tube` 的双 rank added_mass 32 步轨迹达到旧子进程 130 s 预算；`pc_added_mass_retry` 在串行 t=0.005 的后续重试耗尽。
原始收据和输入/输出保存在 `build/validation-history/physical-b8ac03a`，不能把整批记为通过。

retry 保持原 Neo-Hookean 物理、0.04 终止时间、字段接受条件和 `-snes_max_it 2`。
原外层默认 `rtol=1e-9, atol=1e-13` 接受 4 步后，在 `t=0.005` 的第二次 Newton 线性求解以 RTOL 结束，
真实线性残量为 `3.04444e-13`，mesh 无量纲 RMS 为 `1.45523e-12`，超过该字段约 `1.23e-12` 的接受限值；
缩步后的 mesh 线性 RMS 仍为 `1.47726e-12`。这些是独立线性残量，不冒充失败路径未打印的最终非线性 mesh 残量。
只追加 `-ksp_rtol 1e-11 -ksp_atol 1e-15`，原已推送二进制即完成 32 步至 0.04，`dt=0.00125`，仅有原先 5 次 t=0 缩步。
原失败位置的第 5 步 mesh 非线性 RMS 为 `2.47253e-14`，限值 `1.23476e-12`。
复用同网格既有直接解参考，最终流体/固体全部 Float64 VTK 最大差分别为 `6.04e-14` / `2.62e-15`。
确切 argv、源码/二进制/log SHA256、两次退出码及残量在 `build/diagnostics/retry-b8ac03a/summary.json`；原始日志分别为 `baseline.log`、`tighter.log`。
据此只收紧 retry verifier 各 recipe 变体的外层线性精度，不由这个刻意限制 Newton 次数的 fixture 改动全局默认值。

### 未采用的性能选项与保留的验收预算

在同一 b8 二进制、双 rank 细动脉管、固定外层真实残量目标下，尝试结构内层 max_it=4/2、
结构与流体速度 ASM/ILU(1)、三个 GAMG 粗层 MUMPS LU。
四次定向运行均在 80 s 诊断预算终止，退出码 124；请求 4 步时分别只接受 3、3、1、2 步。
这些组合没有提供可接受的性能改善证据，未进入默认或最终验收选项，也不计为通过。
详见 `build/diagnostics/arterial-budget-b8ac03a/results.json`、`arterial-asm-b8ac03a/results.json`、`arterial-coarse-lu-b8ac03a/results.json`。

保留新增完整 32 步与交替 timing 样本，将 added_mass 32 步子进程预算由 130 s 调至 600 s，
整个 `fsi_tube` CTest 由 600 s 调至 1200 s；其余子进程仍为 130 s。
物理参数、步数、每次修正的真实残量目标 `max(1e-23, 1e-10*rhs_norm)`、字段相对峰值门槛 `2e-6` 均未放宽。
运行更久不等于性能改善，本轮不提前宣称 added_mass 或 twolevel 比直接法更快。

### 最终复验完成与证据复用

`ff81e5bb1a8e02a3f484d855ea074461b716ff66` 加强 VTU 数组/长度/有限性和完整线性日志审计，
已用既有输出及篡改负例独立验证检查器，证据在 `build/diagnostics/validation-guards/summary.json`，没有新增求解器运行。
`b52281d7585ead08e545f29f8d83eca9177e7eac` 仅调整上述 retry 线性精度及实际工作预算；生产求解器自 b8 后未改变。
该 head 推送后执行 `scripts/cloud/run.sh 3.23.7 release explicit <locked-prefix> build/ci/fsi-block-final.json`。
clean Release 收据确认 `fsi_tube`、`fsi_tube_rcr`、`pc_added_mass_retry`、`pc_twolevel_retry`、
`pc_recipe_retry`、`time_retry_verification`、`pc_recipe_hybrid`、`schur_verification` **8/8 通过，零失败/跳过**。
原始收据冻结于 `build/validation-history/physical-b52281d`，持久化报告及归档见
[FSI-PC-02 验证记录](../research/data/fsi-block-2026-11-25/README.md)。

两套动脉网格的 60 次运行全部通过，其中 12 条完整 32 步轨迹共 768 次 Newton 修正。
全部样本最大真实残量/目标比 `0.5600385063731746`；最大相对场峰值差 `1.0712628632823266e-11`，
保留原真实残量和全场接受标准。
三次交替重复的 4 步墙钟中位数：粗网格 direct/twolevel/added_mass 为 `0.416/0.967/7.240 s`，
细网格为 `0.767/4.378/46.404 s`。这些测量未显示新路径普遍提速，不将外层迭代减少等同于端到端收益。

精确复用 b8 clean Release 的 `pc_plan_mpi1/2/4` **3/3** 和 `pc_recipe_restart` **1/1** 通过证据；
生产源码及相关输入未受后续检查器修改影响，这四项不记为 b522 本地新运行。

b522 源码 [数值 CI run 45606963270](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45606963270)
已完成：选测、PETSc 3.23.7 Release 和增量证据收据均为 success，**53 项数值选测、58 项 Python 检查通过**。
[网站 run 45606963330](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/45606963330) 的
Build VitePress 与未发布内容隔离检查成功；Debug 和 PETSc 3.19.6 手动专项按策略 skipped。
[源码 CI 元数据](../research/data/fsi-block-2026-11-25/ci-source-b522.json)保留实际 job 状态，
这些是 b522 源码的运行结果，本次文档补记不计为额外数值执行。

最终归档为 7,180,452 bytes，SHA256 `03990426bfc193038353da504f38119cd006cf8ea7fd95743cb1ccb66f4bccdf`，
含 2,557 份数据文件及 3 份 manifest/generator 文件，保留原 build 路径。
全部 12 条完整轨迹与 60 份运行日志已核对文件哈希和输出新鲜性；归档和重放入口见上述持久化报告。
归档与独立复核脚本先推送为 `370358f3c9210eec8a1699dcd1db2c67f7702d74` 后执行复核，退出码 0。
2,557 份文件哈希通过，60 份日志的 1,152 次线性修正与 288 份完整轨迹体 VTU 的
96 个保存状态、480 项字段对照全部复现；回执为 `replay-result.json`，没有新增 MPI 求解。
本地实现、源码审查与目标验收已完成；本轮未执行全量或 PETSc 3.19.6，也不扩大为多节点可扩展性结论。
PR #49 保持人工审核和禁止自动合并；最终由用户审核并合并，知识文章保持草稿。

## 2026-11-24 · 弹性管与 RCR 连续开发记录

- 基线为 main 的 `6a5ac96`，工作分支为 `codex/fsi-smooth-load-six-hour`。沿用 PETSc 3.23.7 Release 和仓库编译脚本，外部 svFSI 固定为 `94a2ff5`。外部数值干预各有独立程序、输入和原始求解历史。[外部编译方法](../research/data/fsi-pressure-faces-2026-11-24/build-svfsi.sh)
- 先在两端同步升压的圆管中核对载荷时间层、镜像截面、角点空间加密、不同时间尺度和单元度量。随后加入固定几何的独立线性 DAE 与圆形子午面，分别检查离散方程和物理几何。[时间尺度控制](../research/data/fsi-linear-transient-2026-11-24/time-scale.md) · [空间和时间证据](../research/data/fsi-smooth-load-2026-11-24/README.md)
- 实施固定与面内移动的多 RCR、流量入口曲线、组织支撑、独立储液压力和压力采样曲线。每项检查涵盖实际接受步和端面场，关键路径包括同分区续算及缩步重试。[端口与流量符号](../research/data/fsi-rcr-2026-11-24/README.md) · [外壁边界功](../research/data/fsi-wall-support-2026-11-24/README.md)
- 以 20 mm 物性管分别复核双端增压、有反向流量的正弦灌流、全周期正向灌流。保持同网格同边界，只改外部程序 RCR 牵引的时间层，分离了端口阶段误差与轴向网格误差。[实测端口压力与流量](../research/data/fsi-linear-transient-2026-11-24/perfusion.md)
- 对 Tet4 精确矩、单体分块预条件和接受步质量历史作配对测量，保存两域场和每次求解状态。单机测量期间存在资源竞争，阶段时间与端到端时间分别报告。[阶段成本](../research/data/fsi-phase-costs-2026-11-24/README.md) · [质量守恒诊断](../research/data/fsi-phase-costs-2026-11-24/mass-history.md)
- 核对 20 mm 管真实的 $Ax-b$ 与四组物理行 RMS 的合成值，区分线性迭代用尽、非线性线搜索停滞、消减误差和进程信号。按相同输入检查修改正交化后的解与直接解；外部 BIPN 在同一上游提交上保留独立的观察、重算及 QR 版本。[可运行网格与 PETSc 参数](../research/data/fsi-linear-transient-2026-11-24/arterial-solvers.md) · [BIPN 各步证据](../research/data/fsi-linear-transient-2026-11-24/bipn-residual.md)
- 核对分叉两端的频率响应和容积谐波。曾有两个不同周期数的研究进程使用同一输出目录，原始摘要发现输入已改变。用单独目录重新运行 16 周期计算，增加输入与程序摘要、写入锁和完成结果校验。同输入复用、不同周期数拒绝均已实测。[刚性及弹性分叉](../research/data/fsi-rcr-2026-11-24/junction-harmonic.md)
- 单机四进程独立复算内径 20 mm 的压力管，逐秩退出码和启动器退出码均为零。32 个物理步内的 64 次线性修正全部满足真实残量界限，8 个输出时相的各场与直接解的最大差为对应场峰值的 1.99e−10。固定上游 svFSI 的粗、细两网格各做五种 BIPN 对照；收紧两个内层绝对容差后，粗网格 120/120、细网格 129/129 次修正达标。[四进程逐步记录](../research/data/fsi-linear-transient-2026-11-24/arterial-four-ranks.json) · [原始 BIPN 真实残量](../research/data/fsi-linear-transient-2026-11-24/bipn-residual.csv)
- 用原始 VTU 重新核对七个镜像截面并复测 #46 的四种负对照。单点应变加 0.001、缺失截面、移动截面和错时刻均在对应检查处失败；正例复现已归档的每项节点场指标。[镜像验证与失败原因](../research/data/fsi-smooth-load-2026-11-24/README.md#axial-reflection-control)
- 双进程周期回归曾在第 28 步后发出信号 11。用同一程序和分区三次跑完 80 步，三次均逐字节复现故障前的 224 份两域与边界 VTU。另在单进程小计算中由父进程和各秩分别记录退出码，区分求解器返回零与 MPI 启动器退出异常。[周期回放](../research/data/fsi-smooth-load-2026-11-24/mpi-periodic-replay.json)

单列圆管入口、组织支撑、RCR 耦合与 RCR 谐波/重试后，原 50 条断言的语法树与数量逐项一致。四项在记录子进程实时输出的版本上全部通过。同一单机采用不同的绑核及共享内存选项时，仍观察到测试超时。复用结果与新运行分别标出提交、目标与原日志摘要。[最终 Release 收据与历次失败](../research/data/fsi-smooth-load-2026-11-24/release-validation.md)

## 2026-11-24 · 压力端面历史、惯性缩步与独立管壁对照

基线为 `951064d`。受压面与装配共享标签和相邻流体单元，开关独立于 VTU 写出，缩步与续算均在接受步写记录。按倾斜面解析解检查面积、法向黏性项及流量，再从瞬态 VTU 的节点场独立重建 stage 和 endpoint。编译使用 `scripts/cloud/run.sh 3.23.7 release explicit`。[选测、版本和复现](../research/data/fsi-pressure-faces-2026-11-24/README.md)

首次四项选测中，原 `fsi_pressure_state` 在 generalized-α 第三步耗尽了 16 次重试。单独检出原主线，复现同一故障和一个速度增量为 1 ULP 的单元反例。分别插值两个大致相等的速度、随后相减，会让短步长放大舍入误差。改为先在节点作差，原求解容差、Newton 上限和重试预算下通过。数值提交 `ae6c8f6` 的 36 项增量选测通过，最终 `3697204` 的 4 项针对性检查通过。单独提取旧归档的部分文件时遇到跨目录硬链接，完整解包后按输入摘要验证。[原失败及通过收据](../research/data/fsi-pressure-faces-2026-11-24/validation.json)

固定上游 `94a2ff5` 后重新编译 svFSI，先复现 0.25 s 工况前四步的全部已保存场，再运行 0.125 s。12 组 EONSim 计算区分了阶跃、光滑升载和默认/固定稳定化。svFSI 场的时间层取其 VTU 输出时刻，EONSim 的阶段由相邻节点场按算法权重独立重建。首步 BE 求积处理解释了累计流入的一部分偏差，1 s 的跨程序截面差仍存在。[原始场、逐端面记录与判据](../research/data/fsi-pressure-faces-2026-11-24/README.md)

## 2026-11-24 · 知识网站选编、公式渲染与教程复核

原网站构建返回成功，但静态 HTML 中公式所在处只有空注释。将手动加载的 Markdown 数学插件改为 VitePress 1.6.4 的 `markdown.math`，以便 Vue 在服务端保留 MathJax 元素。四个新数值页面已生成 18、13、23、6 个公式，原单体 FSI 专题的公式也已恢复；生产内容检查新增对已渲染 SVG 公式的回归断言。

运行 `npm run docs:build`、`npm run docs:check`，核对 50 个上游条目、所有 34 份草稿的归类、波形图资源及新栏目链接。使用 `replay.py --verify` 复算 Womersley 归档，使用仓库 `scripts/cloud/run.sh 3.23.7 release explicit` 和既有 P2 教程清单编译，5/5 项通过。数值性能和网格加密表引用主线归档。

## 2026-11-24 · HPC 开源项目复查、仿射 Tet4 黏性积分

基线 main `89a1a3d823396df02fa9e8acb5ded36b70938e9c`，本地分支 `codex/hpc-survey-tet4-tangent`，数值提交 `4095e4bd4e18a350e62fd2e295d88de3a6d48640`。抽查上游实现/接口和公开说明，恢复锁定 PETSc 3.23.7。用 `scripts/cloud/run.sh 3.23.7 release explicit` 编译与选测，对照 4/4、候选 9/9；独立合成 #41 `10197d0` 与 #42 `0c8f6fb` 后应用数值改动，圆管选测 2/2。在畸变四面体上检查简单剪切和刚体转动的解析节点力，保留 FSI 几何种子求导。实际命令、选测文件和逐项结果见[复现记录](../research/data/tet4-viscosity-2026-11-24/README.md)。

首轮通过带超时的文件重定向子进程测量墙钟，发现短算例读数在轮询时间隔附近聚集。改用管道等待输出结束，将日志写盘置于计时区间外，重新执行全部 6 对和预热，报告仅用修正后的样本。最终逐对比较全部 owned 节点数据，流体、弹性 FSI 各 1/2 rank，各步迭代数一致。1 rank 固定流体单元核变化 −29.6%，弹性 FSI 的端到端配对范围跨零。后续先对齐 #42 的瞬态，再实测 FSI 各子阶段成本。[完整报告](../research/HPC_UPSTREAM_REVIEW_2026-11-24.md)

提交审阅前同步已合入 #41 的 `main@f7ec770`。以该主线为基准运行 `scripts/cloud/selection.py --offline` 得到 10 项增量选测，加入 `womersley_flow` 后用 `scripts/cloud/run.sh 3.23.7 release explicit` 编译并执行，11/11 项通过。公开数值提交 `7a0416d` 的源码树与配对测量使用的本地提交相同。

## 2026-11-20 / FSI-PROD-02B / 振荡刚性管

从 `89a1a3d` 建立独立分支，求解器实现为 `62c0b2f`，场审计与跨程序工具为 `bef75bd`。
执行锁定 PETSc 3.23.7 Release 相关小算例，核验三种格式的压力加载时刻、1/2 rank
重启、参数变化拒绝和旧 main 的真实检查点。同一旧检查点按原分区在新程序上续算，
1 和 2 rank 两组终点场的最大差均为零。归档了粗网格误差超过事前门槛的结果、
svFSI 输入和迭代失败，以及两处已修复的本地回归脚本故障。

独立从正负峰值与周期终点 VTU 积分速度、压力、散度、分截面通量。固定版本 svFSI 在相同
几何、负载、时间步和端面分量约束下跑完三个周期。细化后的 59,616 个四面体给出 0.7554% 幅值误差，压力迹的幅值偏差仍有 5.68%。该网格上 EONSim 与 svFSI 的复流量差为 1.3046%。20 组 EONSim 和 3 组外部运行共归档 200 个文件。默认稳定化的相邻步复流量变化为 0.3694%、0.3659%、0.6522%，固定 τ 的独立时间细化给出 1.960 和 1.991 阶。两、四进程均与串行端点吻合。源提交 `f802fa3` 的 Release 增量检查和证据收据已通过。[数值 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/44724492072)
[刚性管 PR #41](https://github.com/saitoasukakawaii/EONSim-new/pull/41) · [静压管壁 PR #42](https://github.com/saitoasukakawaii/EONSim-new/pull/42) ·
[数值、命令、失败记录与原始场](../research/data/womersley-2026-11-20/README.md)

## 2026-11-13 / CI-DEBUG-ON-DEMAND / 源码修改

基线 main `f34658082644eb5238ee4cc651d71823fe5d1587`。发现 core-numerics 双模式测试、receipt.py 强制双模式、selection.py 双模式历史来源、agent 自动合并五项必需检查彼此关联；不能简单删除 Debug job。同步修改 Release-only PR、手动 Debug、收据复用和自动合并检查。未执行 PETSc/MPI 求解，CI 结果须读取实际工作流，不能从文件存在推断通过。

## 2026-11-20 / FSI-PROD-02C / pressure–area study

Base `89a1a3d823396df02fa9e8acb5ded36b70938e9c`. Study source
`d08958e1e968640a35315b0571a849fc234ef36a`. The wall branch adds an optional
layer count to the existing tube generator, with byte-identical default
output. Thirteen isolated wall solves include single-direction refinements,
two pressures and 1/2/4 ranks. Coupled runs include two BE step sizes,
an MPI repeat and separate generalized-alpha pairs. Local locked Release
receipts cover `fsi_tube` and `lame_wall`. EONSim/svFSI cases use identical
volume cells and projected conforming interfaces. The archive preserves
failed numerical cases and the native predictor diagnosis. Five paired runs include
two common-pressure time steps with all saved wall states. The largest startup
difference is 9.947% at Δt=0.5 s and 8.444% at Δt=0.25 s. All 547 inputs and
fields are included in the expanded archive. [PR #42](https://github.com/saitoasukakawaii/EONSim-new/pull/42) · [Results](../research/data/lame-wall-2026-11-20/README.md)

The initial PR policy mapped 31 Release CTests. GitHub completed the
selection, locked Release job, evidence receipt and website checks for the
expanded data at `749739d`. A fresh extraction reproduced every recorded
field metric with the original external binary VTUs. The selection mapping
requires human review under the repository's merge rules.
[Initial numerical run](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/44723204965)
· [Expanded data numerical run](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/44724685272)

## FSI-PROD-02 continuation / in_progress / 2026-11-07

Continued the same `codex/fsi-tube-qualification` branch from `92d63f1`, main
`dc37852`; PR #38 remains open. Source `4113ab8300410459dbfb057db5d4978e7d106aa7`.
Restored locked PETSc 3.23.7 in an 8 GiB Linux container. Added exact pressure/velocity
field and local divergence diagnostics, plus a seed-mesh runner. Five actual serial
solves: 96/12/24 sectors/radial/axial gives flow error 0.546409%, velocity L2 0.320760%,
pressure RMS/drop 0.489014%, end-pressure-drop error still 5.140012%. A 96/8/16
1/2/4-rank comparison has maximum field difference 5.31e-16. These isolated results
are not full PROD-02 acceptance; Womersley, elastic walls, default transient tau,
svFSI, error budgets and full review remain pending. No new PR or merge.
Release tube regression 1/1 and Python 6+3+26 checks passed; historical Debug
results reused, not rerun. Root MPI rejection and initial test-oracle arithmetic
mistake are recorded. [Evidence and replay](../research/data/rigid-tube-seeds-2026-11-07/README.md).


Execution notes: original EONSim workspace connector returned internal errors twice.
A fresh checkout of the existing branch was used; old uncommitted work could not be
inspected. Git HTTPS push dry-run lacked credentials; repository objects are uploaded
through the connected GitHub API, with tree equality checked. No auto-merge.
The new numerical solves use unchanged source at 92d63f1; postprocessing source is
4113ab8. Commands, initial failures and raw inputs/fields are in the evidence link.


## 2026-11-06 / FSI-PROD-02A 刚性管稳态流量基线

- 恢复：远端已合并PR #36/#37，基线dc378529538259567a78cea9820a202a6187809c。
  复用当前checkout，未修改旧WSL工作区。Windows Git报告295个M但diff空；逐文件确认原始blob
  与索引一致后刷新这些路径的索引，确认暂存diff为空，才建立独立分支；没有reset或丢弃用户修改。
- 实现：a0d228764850fa838229acb6a6e613933070490f。原接口每tag单一条件不能表达相容的
  Poiseuille端面：只允许按互斥笛卡尔分量组合流体条件，压力可选分量；规范检查移至实际法向
  trace，唯一标签诊断避免重复计数，签名涵盖全部条目。固体仍要求tag唯一。
- 验证设计：R=1/L=2/rho=mu=1/Delta p=.02，Re=.0025/alpha=0；充分发展稳态解，
  red细分保持多边形边界；几何变化单列。事前设定流量2%、末档变化1%、MPI2e-9、净通量1e-10。
- 首轮七个串行状态和MPI完成，但level-2场变化5.670926%/2.479559%失败；继续12边形到level4、
  48边形到level3、补24边形level3，不重复原状态。最终流量1.264676%、末档变化
  0.410813%/0.024769%、MPI2.78e-17、净通量4.12e-17通过；压力3.993089%仍未资格化。
- 实际构建与检查：仓库run.sh、PETSc3.23.7、WSL2、单线程/单MPI队列；首轮Release
  tagged_fluid/regions 2/2；扩充重启分量/规范检查后Release tagged_fluid/rigid_tube 2/2；
  Debug三项3/3。网格与重算3项、CI选择26项。此前CI选择在Windows遇到Git所有权保护，
  仅为当前进程设置该checkout safe.directory后通过；无全局配置修改。无数值求解失败。
- 证据：[原始数据、命令、校验和及迁移重算](../research/data/rigid-tube-2026-11-06/README.md)。
  构建原SHA/dirty字段保留，以实际数值源码哈希与二进制身份关联实现提交。未做性能测量。
- 自审：流量通过不能掩盖压强和局部散度误差；几何界适用于连续多边形解，不是FE约束。
  没有独立审查者。未重跑无关FSI/时间研究；PROD-02的Womersley、弹性管、瞬态tau、svFSI待后续。
- 知识沉淀：按eonsim-knowledge-capture生成[草稿](../../website/drafts/rigid-tube-geometry-and-mixed-boundaries.md)，
  区分理论、实现、实际验证和未测性能，保持draft；本地验收完成，已创建
  [PR #38](https://github.com/saitoasukakawaii/EONSim-new/pull/38)，未合并。
- 云端最终验收：[run 42236840428](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/42236840428)
  PETSc3.23.7 Debug/Release各26/26，零失败/零跳过；Python26+6+3=35项与增量receipt通过。
  网站run42236840526通过。测试合并预览3f4625c394cb487a17b00a400ea98d2b9eb53375的tree
  2802d32421aa6c6c9ec49ac0146862b3de0d7853与已审查head d1c4be0完全一致。
  Debug运行较久，期间日志尚未发布，结束后读取实际成功计数；没有假定提前通过。
  最终补记仅文档/证据，后续CI应复用同PR成功收据。完整11状态研究仍是本地证据，CI只做小回归。

## 2026-11-06 / FSI-QA-01 质量预算有效性修复

- 基线：main `815755eb15ffb63299487e8f9163ddc9d242a2f2`，PR #35已合并。工作区连接两次内部错误，改从GitHub核对后克隆主线；未修改原连接工作区。
- 源码：`80571b102e31dd2e7664a64a39a92efc8402045c`，分支 `codex/fsi-mass-history-validation`。
- 复现：一条t=.1、dt=.1、进出流均0、体积1的历史，传入`initial_volume=NaN`，旧函数返回`final_defect=NaN`而`max_absolute_defect=0`。t=1e-12、accepted_dt=-1e-12也通过旧绝对容差检查。
- 根因：初始质量状态未验证；NaN在max归约中可被掩盖；时间一致性容差没有单独约束接受步长符号。有限输入也可在积分中溢出。
- 修复：验证初始三标量有限/体积正值，接受体积和步长正值、时间差有限；积分和缺陷在归约前验证有限性。梯形积分公式和既有时间一致性容差不变。
- 实际测试：`python tests/test_fsi_cycle_metrics.py` 10/10；`python tests/test_fsi_archive.py` 2/2；`python tests/test_fsi_field_cycles.py` 8/8；`python tests/test_fsi_space_metrics.py` 6/6。均为系统Python、无MPI/无PETSc依赖、无C++构建配置。`git diff --check`通过。
- 归档重算：以下命令实际执行，9组22400行、36个质量预算值精确一致；这是旧求解输出的新后处理验证，不是新的数值求解。C++/PETSc 3.23.7 Debug/Release、MPI以及3.19.6均未运行。
- 自审：volume_budget所有调用者共享修复；正常非零起始时间/非零初始通量续算通过；归档和原收据未改写。无独立审查，不推断既有数值证据曾含异常状态。
- 文档生成曾因嵌套here-document结束标记冲突失败，确认无文件变更后改用结构化补丁。代码修复没有失败尝试。
- 知识：补入既有周期FSI草稿，保持draft，无新架构决策。

```sh
python - <<'PY'
import csv,gzip,json,sys
from pathlib import Path
sys.path.insert(0,'scripts')
from fsi_cycle_metrics import volume_budget
root=Path('docs/research/data/fsi-next-03/time-accuracy-final')
count=0
for expected in json.loads((root/'mass-convergence.json').read_text()):
    name=f"{expected['scheme']}-{round(.1/expected['dt'])}"
    with gzip.open(root/name/'flow.csv.gz','rt') as stream:
        rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(stream)]
    result=volume_budget(rows)
    assert all(result[k]==expected[k] for k in result),(name,result,expected)
    count+=len(rows)
    print(name,len(rows),'rows: exact match')
print('PASS: 9 archived histories,',count,'accepted rows; all 36 budget values unchanged')
PY
```


## 2026-11-05 / FSI-NEXT-03 验收与PR #35交付

固定τ=.05的n=2/4/8、dt=.001/.0005六状态分别在77/88、39/49、31/31周期达到连续三周期判据。
全部完成三个十周期尾项区间和两周期真实100相位采样；时间/瞬态/采样预算的逐字段最大比分别为2.765560%、0.589428%、0.001042%，均严格小于10%。
空间五场差均递减，但观测阶不统一，不能宣称全场二阶或连续模型渐近误差已证明；默认随dt变化的τ候选仍未通过。
18个可恢复包迁移后核验49305文件，实际尾项与完整预算重算完全一致，原receipt未改写。
全部周期与追加研究审计77100行接受历史，质量/流量/正几何和100相位边界约束通过。
本机构建及fsi_periodic 1/1（含1/2/4 rank）、迁移修正e4bda86的6项检查通过；其余未受影响历史检查复用，本机未重跑。
本地验收与自审完成；[PR #35](https://github.com/saitoasukakawaii/EONSim-new/pull/35)已创建，[云端数值CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/42049457299)主锁Debug/Release各29/29通过，零失败/零跳过；54项Python检查与[网站/草稿隔离](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/42049457283)通过。状态review，未合入main，不自动合并。[本轮证据](../research/data/fsi-next-03/local-recovery-2026-11-05/README.md)。

新执行命令及阶段退出码见证据matrix-status.json；归档重算见relocation-audit.json及relocated-budget.json。
原始失败未删除，冻结的生产输入74份逐字节匹配Git，二进制SHA保持不变。
n=8尾项交付包明确只保留每个区间末周期实际场；全部标量历史保留，迁移后从这些场重算验证。
本轮自审没有未解决阻塞项；不声称独立外部审查。按eonsim-knowledge-capture收敛既有草稿，未发布。

## 2026-11-05 / FSI-NEXT-03 本地接续与归档迁移修正

- 恢复最新分支`1b33db8`，核对main仍为`4f3a995`；保留已有Linux旧项目的未提交修改，复用其锁定PETSc依赖。
- 仓库完整下载无有效进度，按需取源码/相关归档；Windows换行导致首轮shell入口失败，恢复LF后用仓库run.sh成功编译。
  Release只执行`fsi_periodic`，1/1通过；构建dirty标志原样保留，74份生产输入逐字节匹配Git。
- 固定τ粗网格归档878文件、7700行接受历史和研究指纹核对通过；本地二进制完整周期重放最大场差2.21e-15。
  n=2半步长从初态计算88周期收敛；n=4两步长39/49周期收敛；n=8原步长31周期收敛；五状态尾项和100相位采样完成，n=8半步长继续。
- 发现原误差估计仅用绝对目录名和generation绑定，导致完整数据换机器后不能审计。
  `e4bda86`改为generation、完整检查点SHA、网格SHA和研究定义校验；`python tests/test_fsi_space_metrics.py`6/6通过。
  不改原receipt，不允许用路径迁移跳过不同构建的重放验收。
- 原固定n2续算包仅含30份索引/日志，没有实际场片段；本轮真实重算尾项/密集采样，并归档全部引用文件和SHA。
  归档辅助脚本最终打印的st_size调用错误已修正，重新生成并回读验证；未涉及求解。
- [本轮命令、日志及数据](../research/data/fsi-next-03/local-recovery-2026-11-05/README.md)。
  五状态15个归档迁移后45833文件SHA匹配，三个区间场差和尾项全部重算一致；10组续算的22400行接受历史质量/几何检查通过。
  n=8尾项包保存各区间最后周期的实际场及全部标量历史；大采样包4 MiB分片后重组SHA匹配。完整原件保留本机。
  无新Debug或全量检查；其余历史证据在未改数学/输入路径的前提下复用。整体尚未完成，无PR。
  使用eonsim-knowledge-capture更新既有误差分离草稿，未发布。

## 2026-11-04 恢复与串行补验

2026-11-04 已从远端 a67f329 恢复同一分支，核对 main 仍为 4f3a995。默认三网格归档逐文件校验通过（923/743/678 个文件），重新审计 8600/5000/3700 条接受步。使用仓库 restore.sh 和 run.sh 恢复 PETSc 3.23.7 Release，所得可执行文件 SHA-256 为 b4de28ffc6481701b533ec4772f4f0f604cfc18bc15bc63c858ebebae38352da。单一 MPI 队列的 fsi_periodic、fsi_flow、fsi_inlet、fsi_pressure_state 均通过。旧固定 τ 算例缺少原始场和 checkpoint，固定 τ=.05 的三网格与两步长研究从初态重算。完整误差预算、证据审查及 PR/CI 仍待完成。 原始日志、JUnit、构建摘要及归档复核见 docs/research/data/fsi-next-03/recovery-release/。

## FSI-NEXT-03 环境中断检查点 / 2026-11-03

执行环境被标记 unavailable，exec-server恢复超时；当前无法确认后台进程存活。不是预算耗尽，也不是整体完成。最后完整远端源码/证据检查点20ac3af；本提交通过GitHub API保存断开前已验证的两项Python修改和恢复记录。未创建PR。

默认稳定化n=2半步长dt=.0005在136周期达到周期判据，但20相位压强场差0.08908已超过末档100相位空间差0.03899的10%；候选拒绝，阈值不变。默认tau显式依赖integration_dt，时间加密同时改变稳定化；不能把全部差异解释为积分截断误差，也不据此宣称程序错误。固定tau=.05的三网格、半步长、尾项和100相位对照已排入单一MPI队列，尚未取得完整结果。n=4默认半步长最后确认在第28周期。

旧队列重复启动造成额外Release回归4项OpenMP启动断言失败、3项通过；失败日志在本地duplicate-worker-release，尚未确认推送。旧worker已退出，4项串行补验已排队。底层断言及旧描述符再次出现的精确原因未证实。n=4跨构建完整周期重放全部场差0；固定tau n=2旧状态7700行完整历史、压降/质量/几何/无滑移独立审计通过。断开前执行 `python tests/test_fsi_space_metrics.py`，5/5通过，包括新增固定tau一致性与不一致拒绝；不代表完整数值预算通过。

恢复顺序和未上传证据见 `docs/development/FSI_NEXT_03_RECOVERY.md`。恢复环境后继续同一分支，全部验收/证据/审查前不创建PR。

## FSI-NEXT-03 自审修正与实测尾项

阶段检查点已推送 `4119d8622a708997d25b66453957f33d178fdb6b`，与本地对应tree一致，无PR。随后自审修复连续但末尾截断历史可能被误复用的问题：原因是仅验证相邻时间连续性，没有验证达到声明终点；新增终点/步数/精确相位校验，并排入截断历史负例。时间矩阵原始数据在SHA和配置核对后显式迁移定义并重新分析，全部门槛仍通过，无重算/补造数据。

n=2在原86周期状态之后追加三个十周期块，完整场块间收缩率约0.54–0.57；得到经验尾项估计，非严格误差界。n=4追加周期与n=8周期检测继续。审查同时区分了波形重建与相位积分误差：正式空间/时间场差采用真实100相位，50/100统计差作为采样误差；20相位插值诊断另列。用户要求的时间/剩余瞬态10%阈值未改变。

## FSI-NEXT-03 时间精度与质量预算已验证，空间研究继续

本地基础提交 `96f232f`，后续改动尚在同一分支实施。三格式完整第二周期的时间精度矩阵已通过：BE 最小受检阶0.864，BDF2 1.882，generalized-alpha 1.981；参考加密差占最小候选误差3.17%–3.21%。累计质量预算的最大误差阶分别约1、2、2。它们是固定tau、n=2的瞬态验证，不替代稳态空间研究。原始配置、压缩CSV/日志和第二周期场已归档 `docs/research/data/fsi-next-03/time-accuracy-final/`。

新增可选 `fsi.checkpoint_interval`，默认仍每个接受步保存，指定停止点/最终接受步必保存；周期研究仅需每周期保存。仓库编译脚本完成 Debug 7/7 受影响回归，证据 `cadence-debug/`；后续纯Python相位采样/压降检查仍继续针对性验证。默认稳定化n=2已在第86周期通过，n=8仍在运行；从已收敛状态追加周期的瞬态估计和真实100相位输出复核正在实施。没有创建PR，也未声称48小时预算耗尽。


## FSI-NEXT-03 连续实施进展（未整体完成）

完成完整场参考体积加权周期比较、实际时间插值（禁止外推/大间隙）、周期checkpoint续算及定义/历史拒绝、独立Tet4移动体积与通量oracle、跨网格P1比较初版。Debug/Release新增fsi_periodic各1/1通过，涵盖1/2/4 rank、恢复、未收敛和修改定义拒绝；后续相位插值改动仍需针对性回归。固定tau n2第77周期、默认tau n4第50周期达到连续三周期1e-3判据，不能混合作为空间序列。

首次60周期上限正确拒绝；并行续算遇PMIx初始化及LLVM OpenMP启动断言，改用独立临时目录、串行MPI研究与PID隔离，保留失败日志。发现两段持久CSV尾部缺失：从相同初态/物理checkpoint真实重放，重放终点全部比较字段与原快照差为0，已有重叠行一致，保留原件后恢复完整历史；精确文件截断根因尚未确认，不归咎于求解器或平台。

时间粗矩阵及首轮加密仍有BE固体速度未进入渐近区，门槛未放宽；继续加密时间步和独立参考。完整网格序列、时间/瞬态10%污染、相位采样、最终复核和PR/CI未完成，无PR。可复用知识草稿：website/drafts/fsi-periodic-state-and-error-separation.md（未发布）。

## FSI-NEXT-03 启动检查点

已核对 PR #33 合入 main `4f3a995`；其下方未合并表述保留为历史。用户授权48小时计划实施，独立分支 `codex/fsi-next-03-periodic-convergence`，状态 in_progress。首先核查周期剩余瞬态和稳定化尺度；尚无新的数值通过或收敛结论。全部本地验收与审查完成前不创建PR。验收清单及剩余项见 CODEX_TASK_QUEUE.md。

本文件记录有实质代码、算法、验证或知识产出的开发会话。只记录事实，不写无法复现的“已优化”“性能显著提升”等结论。

### 首个实施检查点：尚未整体完成

新增 `scripts/fsi_cycle_metrics.py` 和四项合成历史验证（全部通过）；仅标量后处理，不能据此宣称完整场周期性。仓库编译脚本完成 Release 编译和 fsi_flow 1/1；首次 LLVM OpenMP 启动断言失败原样保留，使用上一轮PID隔离办法后通过，精确底层根因未证实。30周期2-rank/n=2/dt=.001固定tau与默认tau对照已完成，末周期位移归一化RMS差分别1.77e-4/1.55e-4（尺度1e-4），均值约4.489e-4/5.642e-4，差约26%。这不是空间收敛、完整场周期性或稳定化错误的证明。

证据 `docs/research/data/fsi-next-03/`。下一步：完整场多相位采样与停止/续算，再建立稳定化受控的时空误差矩阵；剩余验收仍见任务队列。没有创建PR。48小时预算未声称耗尽，当前也没有已确认不可解决的阻塞。

## 2026-11-03 / FSI-NEXT-02 — 周期流量、无滑移与移动域质量预算

- 用户授权20小时预算、同一独立分支持续实施、阶段检查点；全部本地验收/审查之前不创建PR，完成后唯一汇总PR且不自动合并。基线main `b2755b6`，分支 `codex/fsi-next-02-periodic-flow`，实现 `9bde79765ee57a2c42eb2964ac8297ec6246e3a7`。
- 首先读取 main/仓库契约；此前20小时计划原文未检索到，未以其它仓库历史计划替代。按本次明确目标在队列落实可执行验收。
- 现有仿射入口不能表达四边为零的非零截面形状；新增P1矩形形状的离散通量归一化与平滑周期波形，复用既有整体求解、端点/stage映射和签名机制。
- 新诊断独立积分当前表面通量与体散度，分开stage预算、secant体积变化及后处理累计预算。无滑移通道用真实弹性顶壁和夹持边界，非预设运动。
- 使用 `scripts/cloud/restore.sh` 和 `scripts/cloud/run.sh` 编译；Debug/Release 新增1项、旧入口/压力2项均通过；三格式/1和2rank/恢复/Jv/9次真实缩步重放。六周期研究完成三网格和三步长，原始数据与局限见[验收](../research/data/fsi-flow-2026-11-03/README.md)。没有全量和3.19.6编译，也没有性能研究。
- 重要失败：空环境恢复；MPI root拒绝；LLVM OpenMP启动断言在串行重试仍复现，保留失败且不冒充正确非法参数拒绝；避开残留注册PID名字后完整复验通过，底层断言精确原因仍未回溯确认。Git push无凭据，使用GitHub API保存相同tree后同步本地。详细命令、失败尝试、解决范围见验收，不将环境规避写成数值修复。
- 本 agent 完成源码diff自审、26项CI选择器测试；无外部独立审查。知识稿 `website/drafts/fsi-periodic-flow-mass-budget.md` 保持草稿；长期架构未变，不改架构契约。
- 本地验收/证据/自审后仅创建 [PR #33](https://github.com/saitoasukakawaii/EONSim-new/pull/33)。[数值CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/41626424335) Debug/Release各29/29通过，零失败/零跳过；[网站/草稿隔离](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/41626424264)通过。 增量证据job也成功；不需要代码修复。合并预览tree与本地/PR head完全相同，精简证据见 `delivery-ci.json`。PR #33 随后于 2026-11-03 合入 main，合并提交 `4f3a995de45dc1221a5303d7ed8a8a0104bd9f2e`；任务状态更新为 done。后续纯文档更新不重新运行未受影响的数值测试，保留并引用原 CI 来源。
- 同时核对前置 FSI-NEXT-01 已由 PR #32 合并为基线 `b2755b6`，纠正队列旧 in_progress，历史记录明确标注。

## 2026-10-31 / DOCS-01 — 全仓 Markdown 进度同步

- 用户要求审查全部 Markdown 并按当前进度更新；基线 `a508e3d`，在 `codex/markdown-progress-audit` 工作。本次只修改文档，未推送、合并或部署。
- 清点 88 份既有项目 Markdown，覆盖根入口、架构、研发/研究、Skill、环境、网站正式页面/草稿/模板；逐文件处理清单见 [审查记录](MARKDOWN_AUDIT_2026-10-31.md)。依赖包、构建产物与 Git 内部文件不属于项目文档。
- 根因：多个文档保留不同检查点的“当前”描述。同步 PR #24 已合并、G0/G5/G1 已交付、旧 PETSc 手动专项、Doxygen 实际输入和平台范围；明确 G2/G4 子集及历史 BE/测试计数。
- 按源码确认 checkpoint 容器仍 v3、二维分区 v3/三维 v2，并补充二维标量 LinearSolveFailure 的重试边界，未改数学模型。
- 用 eonsim-knowledge-capture 修订既有草稿和知识索引，补后续验收来源；没有新增数值/算法成果，不另造教学文章，不将草稿转为发布。
- 静态检查脚本首次把数据目录误判为网站页面、把首页 layout: home 判为缺标题；修正检查器的路径/页面分类后复查。旧研究中不可移植的 Windows 链接改为原工程相对路径与行号，保留来源提交。
- 实际执行 `python3 /tmp/eonsim_md_audit.py` 检查全文结构、本地链接/锚点和固定 Git 源码目标，`git diff --check` 检查空白；最终结果见审查记录。`command -v node` 未找到 Node，本次未执行网站构建或产物隔离检查。
- 未运行 CMake、编译、CTest、MPI、数值或性能实验；未访问外部文献链接或远程 PR Checks。PR #23 测试数字引用已归档证据，不是本次新结果。

## 2026-10-31 / G5 — generalized-alpha ALE与单体FSI

- 以25e0945为基线，独立alpha云端CI三环境成功。共同af、一阶流体/二阶运动学、各自算法历史接入单体残量和checkpoint；明确stage力/功率输出。
- 新增提交前端点几何检查，rank局部失效先allreduce再共同拒绝。
- 主锁Debug10项针对性CTest全部通过（324.63秒），rho=0/0.5/1的速度/压力/位移趋二阶，整体J差分约1.8e-9；1/2/4rank完整历史、事件重启、接口运动与功率通过。
- 首次极小步重试对照因时间戳相减及接口位移消减而算法网格加速度不一致；改为17位实际步长重放、接口直接共享stage速度，保持原容差后通过。
- ALE rho0.5粗步启动误差抵消，改用更细同问题网格时间步进入渐近区；未改阶数阈值。
- ALE补充实测stage有效/endpoint反转，坏单元rank分布3/1/2/0；缩步恢复与失败checkpoint哈希不变通过。FSI独立端点反转分支仅审查，未直接触发。
- 独立审查两轮无剩余源码阻塞项；更新知识草稿，未发布。证据alpha-coupled.json。继续G1，G5最终集成验收与整体主线交付仍待完成。

## 2026-10-31 / G5 — 独立场generalized-alpha

- BDF2耦合检查点`bab4fda`云端CI三环境成功（run41192856614）。
- 核对PETSc3.23.7 alpha1/alpha2版本源码、一阶原始预印本§3–4与压力评价论文。Chung1993出版社全文403，仅核实出版信息，不声称读过全文。
- 新时刻权重参数分别实现一阶流体与二阶结构；独立stage速度/压力、端点恢复、完整算法历史及rho checkpoint。接受一个BE启动步的策略明确不同于PETSc探测启动。
- 结构惯性q与位移beta*h/gamma分离；局部线弹性/Neo-Hookean方向导数通过。物理端点加速度由卸载模型一致质量方程恢复，算法加速度独立输出/保存。
- 独立审查发现stage残量与端点输出混用风险，已将流体字段命名stage_momentum_residual，结构保留stage字段但端点反力/残量使用质量恢复方程，日志标记evaluation_time。
- 主锁Debug7项针对性CTest全部通过，26.82秒CTest墙钟；包括rho=0/0.5/1的真实流体早期/终点速度与压力阶、结构位移/速度/物理加速度阶、rho=1启动后能量保持、阻尼、1/2/4rank、事件checkpoint、算法历史和真实拒绝。
- [alpha-standalone.json](../research/data/fem-integration-2026-10-31/alpha-standalone.json)保留实际源码/二进制、命令、退出码和结果。alpha ALE/FSI尚未接入并明确拒绝；G5不关闭，继续下一增量。

## 2026-10-31 / G5 — BDF2 ALE与单体FSI

- 独立场提交`c923387`的云端CI三环境成功（run41181938354）。
- FSI流体惯性、结构/刚体位置与加速度、ALE网格速度、reduced.slot位移试探列和lifting统一使用当前BDF2映射；各层历史只在共同接受后提交。
- ALE新增同分区checkpoint，保存当前与前一流体/网格状态及步长；重试重建trial几何不污染accepted。
- 独立审查指出测试遗漏压力MPI/重启与非均匀接口功率，已补齐。接口功率按全分量离散残量与共享速度内积计算，不声称总能量守恒。
- 主锁Debug6项针对性CTest全部通过，138.35秒CTest墙钟；包括3个新验收和旧motion/刚体FSI/弹性FSI回归。整体Jacobian差分相对误差约1.4e-9，MPI最多4rank。
- 弹性FSI压力阶1.86/1.97、刚体压力阶2.00/2.02，速度与网格位移趋近2；粗时间步压力未达门槛后保持物理问题和容差继续细化。ALE网格速度BE阶0.95/0.98、BDF2阶2.02/2.01，均匀/剪切流保持及重启通过。
- 高压超弹性真实拒绝压力测试：从两步accepted检查点限制Newton为2次，15次缩步后以原容差接受下一BDF2步，并与无拒绝相同轨迹一致。测试显式允许16次重试，只推进一个恢复步；不作为实用步长建议。原8次上限耗尽的结果不是生产回归；3次Newton上限没有触发拒绝，未拿它替代恢复证据。
- [bdf-coupled.json](../research/data/fem-integration-2026-10-31/bdf-coupled.json)保存实际源码/二进制/日志哈希、命令、退出码和数值结果。G5仍未关闭，继续generalized-alpha；G1未实施。

## 2026-10-31 / G5 — 独立流体和固体BDF2增量

- 从`e9e4d30`继续；该G0补强提交云端三环境CI成功（run41180022722）。
- 统一BE/BDF2导数映射、实际历史步长、比率上限2、事件后启动、两层accepted checkpoint；独立固体位移重建同步使用当前格式。
- 真实流体首次320步测试暴露累计舍入制造极短末步，时间控制器补偿求和修复，320/10000步oracle通过。
- 独立审查指出步长相关tau使时间加密同时改变空间离散；新增显式固定tau并保持旧BE默认。压力驱动实测速度/压力BDF2阶约2；不是Python参考替代生产验证。
- 固体粗步未进入渐近区，保持问题和门槛继续细化，位移/速度/加速度BDF2阶接近2。没有声称非线性材料阶数或BDF2逐步物理能量单调。
- 主锁Debug编译退出0；针对性CTest9项全部通过，42.23秒CTest墙钟。选择包含time_integration、fluid/solid_time_verification、fluid/solid_element_jacobian、time_retry_verification、restart_block_verification、fluid/solid_verification。
- 新测试覆盖变步长、1/2/4rank、事件处重启、最后短步、BDF2启动后的真实Newton拒绝与同轨迹对照；签名拒绝更换积分器/候选步计划。独立审查公式与状态无阻塞缺陷，建议的schedule签名已补齐。
- [证据清单](../research/data/fem-integration-2026-10-31/bdf-standalone.json)记录实际dirty源码哈希、基线SHA、二进制哈希、命令、退出码及结果；不是把新结果归给旧提交。新增知识草稿保持draft。
- G5未关闭，后续继续ALE/FSI及两类generalized-alpha，G1尚未实施；此处只记录可复现增量。

## 2026-10-31 / FEM-INTEGRATION — 从已合入的G0检查点接续

- fetch核实main为47b5bd46c992fcf64cf163361053ceb0091fa5a5，工作区起始干净，无开放PR；建立codex/fem-time-mesh。
- 读取主线CI作业日志，主锁Debug/Release各43项、旧锁Release 10项均成功；独立审查核对原g0.json的100份源码哈希全部匹配。
- 本轮明确追加授权WSL2开发验证、CI云端复验。两套仓库依赖锁成功恢复；主锁Debug编译与链接检查通过。首次MPI预检被沙箱socket策略拒绝，沙箱外同命令预检与完整43项通过。
- G0补强真实J/R跨rank置换、已知离散解与真实Newton右端检查，三recipe物理量及压力规范对照；独立审查发现辅助PREONLY失败分叉并修复为共同拒绝。
- 当前Release/兼容检查、受控性能、新提交CI尚待完成。整体任务继续，未将G5/G1标记完成。

## 2026-10-30 — ARCH-01 — 通用 FEM 架构与上游学习规划

- 用户要求审查 EONSim-new，并进一步规划多网格/空间、边界、非一致界面、DoF/预条件、时间格式与高性能执行；明确暂不开发、不编译。本轮遵守此范围。
- 独立本地 checkout 从旧审查基线同步 main 至 `38a5e516ffe129d1b70c7c1bd8365deb5ded101a`，确认 PR #21 已合并；建立 `docs/general-fem-architecture-plan`。未修改只读 sources/。
- 静态阅读当前拓扑、Gmsh、DoF、FSI、COO、VTU 及 L1/L2；确认 Tri3 只是 Tet4 边界、体域仅 Tet4，BE/共形接口仍为实现边界；现有独立流体 COO 与分片 VTU 不重复安排为全新功能。
- 新增 `docs/architecture/GENERAL_FEM_ARCHITECTURE_PLAN.md`：明确拓扑/几何/空间分离、一般 BC、K/W 与非匹配传递、三类 DoF/PC 排列、约束后图、两类 generalized-α 与变步长 BDF2、输出和 native 批次执行；提供 G0–G8 依赖和验收候选。
- 新增 `docs/research/FEM_FRAMEWORK_LEARNING_2026-10-30.md`：访问官方文档和作者论文，覆盖用户列出的 20 组项目（Elmer 与 oomph-lib 分列）；给出具体迁移产物和不照搬部分，没有逐库源码全审或性能横评。
- 同步 L0/L1/L2、下一阶段设计、README、ROADMAP、进度与任务队列；纠正旧文档中持久 SNES/PC 的优先级，保留根据已有测量暂缓的决定。HPC-02 按 PR #21 标 done；所有新增实现任务 deferred，无新增 ready。
- 使用仓库 eonsim-knowledge-capture 技能，新增未发布草稿 `website/drafts/general-fem-dof-architecture.md` 与知识登记。证据为理论/设计和静态实现对应；lastVerifiedCommit 留空。非匹配稳定性、stage 相容性及 PC 语义为后续审阅重点。
- 文档检查：`git diff --check`；以 Python 标准库检查所有变更/新增文件仅为 Markdown、UTF-8、围栏闭合、相对文件/站点路径存在及新文件尾空白；通过。此为文档结构检查，未构建网站或声称渲染验证。
- 未运行 CMake、编译、CTest、MPI、求解器、性能实验、上游原型或网站发布。没有修改 src/include/tests/cases/scripts/CMake 等实现；历史数值与性能记录保持原有证据范围。
- 初次交付为本地文档草案，当时未创建 PR、未推送、未发布。下一步开发需用户另行启动；本轮不擅自领取候选。
- 用户后续明确要求将上述 16 份 Markdown 文档推送远程；交付目标为 origin 的 `docs/general-fem-architecture-plan` 分支，提交范围仍限这 16 份文档。保持不编译、不创建 PR、不合并 main、不发布网站；提交标识及交付结果以 Git 远程引用为准。

## 记录模板

~~~markdown
## YYYY-MM-DD — TASK-ID — 简短标题

- Branch / PR:
- Base commit:
- Objective:
- Changed files:
- Implementation:
- Commands executed:
- Tests and results:
- Performance evidence (if applicable):
- Knowledge draft:
- Limitations / unresolved issues:
- Next task:
~~~

## 2026-10-30 — HUB-01 — 持续研发与知识生产基础设施

- Branch / PR: feat/codex-continuous-development-workflow；[PR #3](https://github.com/saitoasukakawaii/EONSim-new/pull/3)。
- Objective: 为 EONSim 建立跨 Codex Task 的进度恢复、任务队列、会话记录和公开知识草稿模板。
- Changed files: CODEX_PROGRESS.md、CODEX_TASK_QUEUE.md、CODEX_SESSION_LOG.md、website/templates/ 下的文章模板、知识采集 Skill，以及 AGENTS.md 入口。
- Implementation: 定义状态语义、任务领取规则、SOLVER-01 下一任务边界和知识文章证据分级。
- Commands executed: 通过 GitHub 仓库接口创建/更新文档；未在 Codex Cloud 本机执行命令。
- Tests and results: GitHub Actions Website Build Check 在 PR #3 分支上成功；执行了依赖安装和 VitePress 生产构建。未运行 EONSim C++/PETSc/MPI 测试（本次未修改求解器）。
- Performance evidence: 无，本次未进行性能实验。
- Knowledge draft: 本次新增的是模板和工作流，不将其伪装成已验证的数值研究文章。
- Limitations / unresolved issues: 尚未实现自动从测试日志提取数据或自动发布；Codex 需按 Skill 和 AGENTS 规则执行草稿生成。
- Next task: SOLVER-01 PETSc NonlinearSession 生命周期审计。

## 2026-10-30 / SOLVER-01

- 基线：0828f41（PR #3 已合并）；分支 docs/solver-baseline-audit。
- 变更：新增 docs/research/PETSC_LIFECYCLE_AUDIT_2026-10-30.md、website/drafts/petsc-object-lifetime.md；更新 CODEX_PROGRESS、CODEX_TASK_QUEUE、本日志和 KNOWLEDGE_LOG。
- 审计：读取 linear_system/nonlinear_system/schur_solver、PetscOwner 及 fluid/solid/fsi 调用链；主 Vec/Mat 跨步保留，SNES 每次 solve 创建；Context 为借用栈引用；计时不完整覆盖构造析构。结论为需要额外测量，SOLVER-02 保持阻塞。
- 实际验证：仓库根目录 `git diff --check` 通过；`git diff origin/main -- src include CMakeLists.txt CMakePresets.json` 为空；website 目录 `npm run docs:build` 成功；仓库根目录 `test ! -d website/.vitepress/dist/drafts` 成功。
- 数值测试/性能实验：未运行；本任务为静态审计，不能据此声明性能收益。
- 知识沉淀：有，已按 eonsim-knowledge-capture 形成草稿并登记；证据为源码分析，数值与性能仍待测量。
- 下一步：人工审核审计报告，再开展固定 transient case 的重复 profiling。

## 2026-10-30 / SOLVER-01B

- 基线 c1c7508，PR #4 已合并；分支 perf/nonlinear-setup-baseline。
- 新增 scripts/benchmark_nonlinear_setup.py、docs/research/NONLINEAR_SETUP_BASELINE_2026-10-30.md、data/nonlinear-setup-2026-10-30 的结果 JSON/原始日志及 website/drafts/nonlinear-setup-baseline.md；更新进度、队列与知识日志。
- 仓库根目录激活 /workspace/.eonsim-tools/activate.sh；`cmake --preset release -DBUILD_TESTING=ON -DCMAKE_PREFIX_PATH="$CONDA_PREFIX" -DMPIEXEC_EXECUTABLE="$CONDA_PREFIX/bin/mpiexec" -DEONSIM_BLAS_LAPACK_PROVIDER=OPENBLAS` 和 `cmake --build --preset release --parallel 4` 退出0。
- `python3 scripts/benchmark_nonlinear_setup.py --executable build/release/eonsim --mpiexec /workspace/.eonsim-tools/env/bin/mpiexec --work /tmp/eonsim-nonlinear-baseline` 退出0：12个样本、2个预热、2个预处理成功；同rank输出差0。raw日志已入Git，不依赖临时目录恢复。
- `ctest --preset release -R '^(solver_failures|solver_failures_mpi|nonlinear_acceptance|nonlinear_acceptance_mpi)$' --output-on-failure`：4/4通过，耗时4.57秒；未运行全套。
- website目录 `npm run docs:build` 成功；草稿目录未进入dist。求解器及CMake未改。
- 知识沉淀：已生成测量边界草稿并登记。构造析构独立计时仍未完成，无持久化优化收益结论；SOLVER-02保持blocked。
- PR：https://github.com/saitoasukakawaii/EONSim-new/pull/7，等待人工审核。文档末尾空行已修正。

## 2026-10-30 / SOLVER-02

- 同步基线8c8a4af，PR #7已合并；分支perf/multistep-setup-profile。按最新队列将旧SOLVER-02“设计原型”表格描述统一为正文规定的测量任务。
- 新增scripts/profile_multistep_setup.py、docs/research/MULTISTEP_SETUP_PROFILE_2026-10-30.md、data/multistep-setup-2026-10-30的JSON及16份原始日志、website/drafts/multistep-setup-profile.md；更新进度/队列/知识日志。
- 仓库根目录激活已有环境后 `cmake --build --preset release --parallel 4` 退出0（no work to do，求解器相对前一基线无变更）。
- `python3 scripts/profile_multistep_setup.py --executable build/release/eonsim --mpiexec /workspace/.eonsim-tools/env/bin/mpiexec --work /tmp/eonsim-solver02` 退出0：fluid与elastic、1/2rank、各3次，共120接受步，同rank重复输出差0。
- 对实际日志的解析检查：有效10步通过；删除一条报告、负SNES reason、NaN三个错误输入均被拒绝。website目录 `npm run docs:build` 通过；草稿未进入dist。未运行全套CTest，未改求解器/容差。
- 使用eonsim-knowledge-capture流程形成测量草稿；原始证据入Git。结论为暂缓持久化原型，首步成本不可外推后续；独立构造析构成本仍未知。
- 下一步：人工审核；未来只有业务需求或更大规模测量支持时重新打开优化任务。

## 2026-10-30 / SOLVER-05

- 同步 origin/main 至 a48de95，确认 PR #8 已合并；分支 fix/linear-solve-ksp-lifetime。SOLVER-02 标记 done。
- 修改 src/algebra/linear_system.cpp、include/eonsim/linear_system.hpp，将 KSP owner 从成员移到单次 solve 作用域；新增 tests/verify_linear_lifetime.cpp 和两项 CTest 注册。代码提交 c47f00d。
- 更新进度、队列、本日志、KNOWLEDGE_LOG；使用 eonsim-knowledge-capture 生成 website/drafts/linear-solve-ksp-lifetime.md，记录理论、实现、数值/生命周期验证及性能证据缺失。
- 激活 `/workspace/.eonsim-tools/activate.sh`；`cmake --build --preset release --target verify_linear_lifetime --parallel 4` 成功。旧实现 `ctest --preset release -R '^linear_lifetime$' --output-on-failure` 预期失败，提示 solve 返回后 PC 未释放。
- 修复后 `cmake --build --preset release --target eonsim verify_linear_lifetime --parallel 4` 成功；`ctest --preset release -R '^(linear_lifetime|linear_lifetime_mpi|poisson_verification|poisson_parallel)$' --output-on-failure` 4/4 通过（14.05 秒）。
- `cmake --build --preset debug --target verify_linear_lifetime --parallel 4` 成功；`ctest --preset debug -R '^linear_lifetime(_mpi)?$' --output-on-failure` 2/2 通过。每 rank 四次 PC 创建/销毁，覆盖成功、失败、恢复和 owned/ghost 解。
- 未运行全套 CTest；未测量内存字节数、耗时收益或大规模并行。下一步人工审核本修复；持久化优化保持延期。
- 文档验证：`git diff --check`、五份 Markdown 的解析/围栏配对检查通过；`npm run docs:build --prefix website` 成功；`test ! -d website/.vitepress/dist/drafts` 成功，草稿未进入生产构建。
- Markdown 检查最初直接导入 markdown-it 失败（非顶层依赖）；改用已安装 VitePress 的 createMarkdownRenderer 后五份文件解析及围栏检查通过，无新增依赖。

## 2026-10-30 / SOLVER-03

- `git fetch origin` 同步 main 至 717b25b；`gh pr view 9 --json state,mergedAt,url` 确认已合并；SOLVER-05 标记 done。新分支 docs/newton-scaling-spec。
- 领取原队列 SOLVER-03 的审查/规格任务；审查 FieldAcceptance、Context、convergence、NonlinearSystem::solve、Schur 配置和非线性验收测试。现有字段尺度仅用于验收，未实现完整 Newton 坐标变换。
- 新增 docs/research/NEWTON_SCALING_SPEC_2026-10-30.md、scripts/verify_newton_scaling.py、website/drafts/newton-scaling.md；更新 CODEX_PROGRESS、CODEX_TASK_QUEUE、本日志及 KNOWLEDGE_LOG。
- `python3 scripts/verify_newton_scaling.py` 通过：两组尺度，Newton/Jv、非零约束、试探点/加权 merit、逆预条件作用和 Schur 恒等式；两个错误公式负对照均被识别。规格/脚本提交 6dc2baf。
- 使用 eonsim-knowledge-capture 形成算法草稿，明确当前实现、候选理论、独立验证及性能证据缺失。未修改 C++、CMake、case 或容差；未运行 C++ 构建/CTest、MPI 或性能实验。
- SOLVER-03 标记 review，新增 deferred 的 SOLVER-03B 并列明实现验收条件与触发需求；不将候选规格描述为已实现能力。
- `python3 -O scripts/verify_newton_scaling.py` 同样通过；`git diff --check`、六份 Markdown 解析/围栏/相对链接检查通过；`npm run docs:build --prefix website` 成功；草稿目录未进入 dist。核对 src/include/CMake/cases 相对 origin/main 无差异。
- 相对链接检查最初误将既有 `/learning/cfd` 网站路由视为本地文件；限定为相对文件链接后通过，未修改已有网站路由。

## 2026-10-30 / SOLVER-04

- `git fetch origin` 同步至 a4957e0；`gh pr view 10 --json state,mergedAt,url` 确认合并，SOLVER-03 标记 done。分支 perf/schur-mesh-profile。
- 新增 scripts/profile_schur_mesh.py（79eb826）、docs/research/SCHUR_MESH_PROFILE_2026-10-30.md、data/schur-mesh-2026-10-30 的 38 个证据文件、website/drafts/schur-mesh-profile.md；更新进度/队列/会话/知识日志。
- 激活 `/workspace/.eonsim-tools/activate.sh`；`cmake --build --preset release --target eonsim --parallel 4` 退出 0（no work to do）。
- `python3 scripts/profile_schur_mesh.py --executable build/release/eonsim --mpiexec /workspace/.eonsim-tools/env/bin/mpiexec --work /tmp/eonsim-schur-mesh` 退出 0：2/4/6 subdivisions、1/2 rank、6 个直接参考及 18 个 Schur 重复；最大字段差 4.0834e-12。
- 对实际日志解析的有效输入、缺报告/NaN/负 SNES reason 三种变异，以及节点集合/非有限值/超阈值差三个负对照检查均通过。
- 版本采集中的非提升权限 mpiexec --version 输出 pmix socket 警告但返回版本；实际 MPI 测量在允许本地通信的执行权限下全部成功。
- 使用 eonsim-knowledge-capture 形成 benchmark 草稿；完整计时范围与限制见报告。未修改求解器、CMake、既有案例或容差；未运行全套 CTest、FSI 或跨节点测试。下一步人工审核；大网格/粗层进一步测量需明确需求。
- `git diff --check`、六份 Markdown 解析/围栏/相对链接检查通过；`npm run docs:build --prefix website` 成功，草稿未进入 dist；src/include/CMake/cases 相对 origin/main 无差异。

## 2026-10-30 / SOLVER-04B

- `git fetch origin` 同步至 f1e9594；`gh pr view 11 --json state,mergedAt,url` 确认已合并。SOLVER-04 标记 done，新分支 feat/solver-level-dimensions。
- 修改 src/algebra/nonlinear_system.cpp，使用 KSPGetOperatorsSet 后读取已有 A 的全局/本地行列；修改 tests/verify_schur.py 验证各层尺寸及顶层分布总行数；更新 L2 离散诊断契约。实现提交 124bed3。
- 更新 CODEX_PROGRESS、CODEX_TASK_QUEUE、本日志和 KNOWLEDGE_LOG；按 eonsim-knowledge-capture 生成 website/drafts/solver-level-dimensions.md，区分元数据理论、实现、数值验证与性能证据缺失。
- 激活 `/workspace/.eonsim-tools/activate.sh` 后，`cmake --build --preset release --target eonsim verify_solver_failures --parallel 4` 成功；`ctest --preset release -R '^(schur_verification|solver_failures|solver_failures_mpi)$' --output-on-failure` 3/3 通过（36.97 秒）。Schur 含四类问题的 1/2/4 rank 对照。
- `cmake --build --preset debug --target verify_solver_failures --parallel 4` 成功；`ctest --preset debug -R '^solver_failures(_mpi)?$' --output-on-failure` 2/2 通过（2.36 秒），包含初态收敛和故障路径。
- 未跑全套 CTest、性能基准；不宣称诊断零开销。尚无 P 尺寸/逐层非零元或累计成本；未设置 A 的哨兵分支未单独构造测试。下一步人工审核，本次不调参。
- `git diff --check`、六份 Markdown 解析/围栏/相对链接检查通过；`npm run docs:build --prefix website` 成功；草稿未进入 dist。CMake 和 case 未更改。

## 2026-10-30 / HPC-01A

- 同步 origin/main 至 615af36，确认 PR #12 已合并，SOLVER-04B 标记 done；分支 feat/assembly-phase-timers。
- 修改 src/algebra/nonlinear_system.cpp：累计正常完成评价的 callback/failure_sync/assembly_finalize/constraint 时间；在 SNESSolve 后冻结，沿用原有报告规约。修改 tests/verify_schur.py 检查有限非负及外层时间界；更新 L2 计时契约。实现提交 fff4895。
- 更新进度/队列/本日志/知识登记；按 eonsim-knowledge-capture 生成 website/drafts/assembly-phase-timers.md。HPC-01A 是有界实现增量，HPC-01 的纯 kernel/插入分离与重复测量仍未完成。
- 激活 `/workspace/.eonsim-tools/activate.sh`；`cmake --build --preset release --target eonsim verify_solver_failures --parallel 4` 成功；`ctest --preset release -R '^(schur_verification|solver_failures|solver_failures_mpi)$' --output-on-failure` 3/3 通过（37.19 秒），含 Schur 四类问题的 1/2/4 rank 对照。
- `cmake --build --preset debug --target verify_solver_failures --parallel 4` 成功；`ctest --preset debug -R '^solver_failures(_mpi)?$' --output-on-failure` 2/2 通过（2.28 秒）。
- 未修改物理方程/容差/CMake/案例；未跑全套 CTest 或性能实验；新增时钟读取开销未知。失败评价的细分成本未纳入，详见契约。下一步人工审核，不能将计时接线报告为完整瓶颈结论。
- `git diff --check`、六份 Markdown 解析/围栏/相对链接检查通过；`npm run docs:build --prefix website` 成功；草稿未进入 dist。

## 2026-10-30 / HPC-01B

- 同步 origin/main 至 7f2bc51，`gh pr view 13 --json state,mergedAt,url` 确认合并；HPC-01A 标记 done；分支 perf/assembly-phase-baseline。
- 修改 scripts/profile_schur_mesh.py，新增四阶段及 assembly/ghost 汇总、缺字段/阶段越界/拒绝计数检查；脚本提交 d1708e1。
- 新增 docs/research/ASSEMBLY_PHASE_BASELINE_2026-10-30.md、data/assembly-phase-2026-10-30 的 32 个日志/JSON 文件、website/drafts/assembly-phase-baseline.md；更新进度、队列、会话与知识日志。按 eonsim-knowledge-capture 整理证据边界。
- 激活 `/workspace/.eonsim-tools/activate.sh`；`cmake --build --preset release --target eonsim --parallel 4` 退出 0（no work to do）。
- `python3 scripts/profile_schur_mesh.py --executable build/release/eonsim --mpiexec /workspace/.eonsim-tools/env/bin/mpiexec --work /tmp/eonsim-assembly-baseline` 退出 0：6 个直接参考、18 个 Schur 样本，无拒绝评价；最大节点字段差 4.0834e-12。
- 有效日志解析及缺 callback/NaN/阶段越界/非零 domain_rejections 四个负对照均通过。本轮未修改 src/include/CMake/cases，未跑全套 CTest 或时钟开销 A/B。
- n=6 callback 中位数由单 rank 25.487 ms 降至双 rank 13.779 ms，最终装配由 0.138 ms 增至 9.609 ms；不把最终装配全解释为网络时间。完整设置与范围见报告。下一步人工审核，HPC-01 未完成的分离与规模测量仍延期。
- `git diff --check`、六份 Markdown 解析/围栏/相对链接检查通过；`npm run docs:build --prefix website` 成功，草稿未进入 dist；已核对 src/include/CMake/cases 相对 origin/main 无差异。

## 2026-10-30 / HPC-01C

- 同步 main 至28c60da，PR #16已合并。用户在上一轮提出 transient fluid/FSI 1/2/4 rank 候选后要求继续，本轮执行该有界任务；分支perf/transient-assembly-profile。
- 修改scripts/profile_multistep_setup.py：新阶段校验/统计、1/2/4 rank参数、主输出按owner/原始节点ID跨rank对照、独立固体输出检查及逐步/逐次分布。新增研究报告、26份日志/JSON证据、知识草稿；更新进度/队列/本日志/知识登记。
- 激活/workspace/.eonsim-tools/activate.sh后 `cmake --build --preset release --target eonsim --parallel 4` 成功（no work to do）。
- `python3 scripts/profile_multistep_setup.py --executable build/release/eonsim --mpiexec /workspace/.eonsim-tools/env/bin/mpiexec --work /tmp/eonsim-transient-phases --ranks 1 2 4` 成功：18次运行、180接受步，主输出跨rank最大差6.6614e-16，同rank重复差5.5512e-16。
- 运行启动版本82081d5；确认FSI单独输出固体场后，用0f90585的verify_solid_outputs对全部已生成输出补验，最大跨rank差2.4287e-17。f92e57b的detailed_statistics补充18个逐次和60个逐步统计。无需重新运行物理求解；版本来源分别记录在JSON。
- 有效日志与缺phase/NaN/非零拒绝计数/超外层时间四个负对照通过。采用eonsim-knowledge-capture整理草稿，保留统计与计时边界。未修改C++/CMake/案例，未跑全套CTest；未测量时钟开销。
- 下一步人工审核，性能结论为暂缓重构，必要时按目标规模补更细事件；没有擅自激活其他deferred任务。
- `git diff --check`、六份Markdown解析/围栏/相对链接检查通过；`npm run docs:build --prefix website`成功，草稿未进入dist；src/include/CMake/cases相对origin/main无差异。

## 2026-10-30 / HPC-01D

- 同步origin/main至2e7e9a9，PR #17已合并，HPC-01C标记done。用户在上一轮提出独立流体kernel/插入分离建议后要求继续，本轮执行该有界任务，分支feat/fluid-element-timers。
- 修改src/physics/fluid.cpp，新增显式-fluid_element_report开关、单元kernel/Vec+Mat插入时间、逐rank/逐步单元计数；关闭时无单元时钟读取。新增tests/verify_fluid_element_report.py及CMake注册，更新README和L2契约。实现提交1722265。
- 新增website/drafts/fluid-element-timing.md；按eonsim-knowledge-capture区分理论/代码/验证与性能证据缺失；更新进度、队列、会话和知识登记。
- 激活/workspace/.eonsim-tools/activate.sh后，`cmake --build --preset release --target eonsim --parallel 4`及Debug同命令成功。
- `ctest --preset release -R '^fluid_element_report$' --output-on-failure` 1/1通过（21.34秒）；Debug同测试1/1通过（22.73秒）。每个构建覆盖三案例、1/2 rank、开关共12次求解；主物理字段/动量残量保持、计时有限非负、报告和单元计数有效。
- 本轮不跑全套CTest或性能基准；未修改方程、容差或PC策略。计时包含最终验收/原始反力回调，不可与callback_seconds直接相减；整个失败solve不输出，拒绝评价的专门计时路径未新增测试。FSI/ALE与owned/remote插入仍未分离。
- 下一步人工审核，无新增ready任务；如继续测量需明确目标规模并考虑计时扰动。
- `git diff --check`、六份Markdown解析/围栏/相对链接检查通过；`npm run docs:build --prefix website`成功，草稿未进入dist；README新增选项说明及契约链接已核对。

## 2026-10-30 / HPC-01E

- 同步main至f232b07，PR #18已合并；HPC-01D标记done。用户在上一轮提出计时开关扰动测量后要求继续，本轮执行该候选；分支perf/fluid-element-overhead。
- 新增scripts/benchmark_fluid_element_report.py（1423b99）：每配置预热两模式，5对交替顺序，固定solver_report，仅切换fluid_element_report；检查字段、逐步迭代轨迹、单元计数及报告完整性。
- 新增研究报告、data/fluid-element-overhead-2026-10-30的41份日志/JSON、website/drafts/fluid-element-overhead.md；更新进度/队列/会话/知识登记。使用eonsim-knowledge-capture标注证据及局限。
- 激活/workspace/.eonsim-tools/activate.sh后 `cmake --build --preset release --target eonsim --parallel 4` 成功（no work to do）。
- `python3 scripts/benchmark_fluid_element_report.py --executable build/release/eonsim --mpiexec /workspace/.eonsim-tools/env/bin/mpiexec --work /tmp/eonsim-element-overhead --repeats 5` 成功：1/2/4 rank，共30个计量样本/15对，另6次预热。最终字段同rank差3.3307e-16、跨rank差4.4409e-16，逐步迭代轨迹及计数一致。
- 有效报告及缺报告、重复报告、NaN、错误单元计数、关闭模式出现报告五个负对照通过。
- 单rank配对solve变化中位数+3.56%，范围-0.10%至+27.68%；2/4rank范围跨零。详细耗时/统计口径见报告；不将负值称为加速，不作纯时钟成本归因。
- 未修改C++/CMake/案例，未跑全套CTest；仅小规模独立流体，完整HPC-01未完成。下一步人工审核，无新增ready任务。
- `git diff --check`、六份Markdown解析/围栏/相对链接检查通过；`npm run docs:build --prefix website`成功，草稿未进入dist；src/include/CMake/cases相对origin/main无差异。


## 2026-10-30 / QA-01

- 同步origin/main至25e49af，PR #19已合并；HPC-01E标记done。用户继续上一轮日志校验候选，分支fix/profile-log-validation。
- 实现7b91030修改scripts/profile_multistep_setup.py、scripts/profile_schur_mesh.py，新增tests/test_profile_validation.py与CMake注册。原因/计数严格整数校验、计时和残量有限非负、报告/步顺序配对、稳态必需统计字段及逐rank根节点/重复层级校验。
- 修复前负对照发现NaN原因、非法迭代计数及缺失根节点等误接受；修复后 `python3 tests/test_profile_validation.py` 与 `python3 -O tests/test_profile_validation.py` 均11项通过。真实数据覆盖18份瞬态、18份稳态、36份开关测量/预热日志，共72份。
- 激活/workspace/.eonsim-tools/activate.sh后，`cmake --build --preset release --target eonsim --parallel 4` 与Debug同命令均成功；CMake重新生成，C++无需重编译。
- `ctest --preset release -R '^profile_log_validation$' --output-on-failure` 与Debug同命令均1/1通过（各0.09秒）。未执行全套CTest或新MPI/性能实验，测试读取已提交证据，不重新证明数值正确性。
- 更新进度/队列/本日志/知识登记；使用eonsim-knowledge-capture新增website/drafts/profile-log-validation.md，区分浮点语义、实际实现、解析器验证与性能未测量。
- 待人工审核；无新增ready任务。此解析协议限于现有固定十步、零拒绝评价的测量，不作为任意PETSc运行的通用成功判据。
- `git diff --check`、五份Markdown解析/围栏/相对链接检查通过；`npm run docs:build --prefix website`成功（3.37秒），dist未包含草稿或模板；未修改src/include/cases。

## 2026-10-30 / HPC-02

- 用户要求依据规划设计并完成预计 5 小时以上任务，然后创建 PR。核对指定 EONSim-new 与旧 EONSim 是不同仓库，在独立 checkout 从 `24eae62`（PR #20）建立 `codex/fluid-cached-coo`；旧工作区及未提交修改未改动。
- 任务队列登记 7–9 小时工程工作量估计及具体验收；实现 `ceea57d` 增加独立固定网格流体 `-fluid_coo`，一次准备图、复用数值缓冲，在错误同步后调用 collective COO 更新。默认装配、物理公式、停止条件、残量/反力与 FSI 路径保留。
- WSL Ubuntu24.04/GCC13.3/PETSc3.19.6/OpenMPI4.1.6 下 Release 和 Debug 完整构建成功。新增 COO 代数测试 1/2/4 rank 通过；真实流体每构建 87 个命令，最大字段差 5.190625707029994e-12。
- Debug 6/6 通过；Release 首轮 7/8 通过，`solver_failures_mpi` 60 秒超时在独立未修改基线构建中相同复现。共享求解器的 Schur/FSI、真实缩步、计时及日志回归额外 4/4 通过。不宣称整个 CTest 通过。
- `benchmark_fluid_coo.py` 完成两档网格、1/2/4 rank、36 次计量及12次预热；所有18对迭代轨迹一致，字段最大差 6.661338147750939e-16。装配中位变化约 -45% 至 -62%，solve 约 -8% 至 -44%，wall 约 -11% 至 0%；多组 wall 范围跨零，明确记录准备和内存成本。
- 原始测量使用 `ceea57d`；后续仅修正跨 Windows/WSL Git status 的 CRLF 元数据噪声。58 个编译源文件归一化哈希与提交相符，可执行哈希与测量一致；原始 JSON 未改写。
- 独立 deep review 对 `ceea57d` 为 PASS，无阻塞发现。报告、原始日志、字段证据、审查记录及 source provenance 已归档；按 eonsim-knowledge-capture 添加 website/drafts/fluid-coo-assembly.md 并登记知识日志，未发布网站。
- 代码、验证、性能测量和评审完成后创建 [PR #21](https://github.com/saitoasukakawaii/EONSim-new/pull/21)，人工决定是否合并；无新增 ready 任务。创建后的提交仅登记 PR 链接与 review 状态。此任务不提供 FSI/ALE/残量 COO、GPU、多节点或大规模扩展证明。
- 交付前代码/文档的 `git diff --check`（排除原样归档的日志）、8 份 Markdown 围栏/相对文件及站点路由链接检查、JSON 证据解析、测量脚本语法检查通过。两份构建日志保留 CMake 原始输出中 8 行尾空白，完整 diff 检查因此会报告这些空白；不改写原始证据。后续文档/元数据修改未改变已审查的 src/include/CMake/tests；未重复运行数值测试，未构建或发布网站。


## 2026-10-30 / INFRA-01

- 用户明确授权14–18小时估计工程量的云端基础设施任务；未将估计写实际耗时。仅远程Linux，main基线38a5e51，PR #21已核实合并，纠正HPC-02状态。独立分支codex/infra-reproducible-mpi-ci。
- 读取根AGENTS/L0、工程总纲/路线/构建/进度队列、并行/状态/求解契约及两份历史报告。用户指定architecture下L0路径不存在，实际入口在根目录。
- 新增environments两份SHA256显式锁及版本说明，scripts/cloud恢复/运行/证据入口、核心GitHub Actions、runtime探针；复用presets/provider和34项原测试（新增后35项），添加选择/rank标签。
- src/algebra/nonlinear_system.cpp修复旧PREONLY局部PC失败，在诊断前统一布尔失败标志，保留负枚举原因；本地失败树不额外collective。已共同传播的fatal callback早退后更换trial Vec，隔离PETSc残留读锁，COO图/矩阵保持。
- tests/verify_solver_failures.cpp覆盖三个诊断模式、fatal Jacobian、accepted不变及恢复；tests/verify_checkpoint.cpp补破坏指针前读者同步；tests/verify_runtime.cpp验证real/double/int32及实际MPI运行。
- 未改main隔离构建在PETSc3.19.6下原60秒超时（60.07秒），最小纯PETSc复现rank0 reason4、rank1 reason-11；上游3.20.0已加入归约。保留最小复现源码，详细归因见INFRA-01报告。
- 最终锁在/tmp/infra-pristine恢复；随后在/tmp/eonsim-cold-I3bOY2显式隔离所有包缓存、独立检出c07f94a，完成干净恢复/构建/7项故障回归，再重复restore与7项测试通过；云机4CPU/32GiB。旧hwloc CPUID启动问题及容器CMA限制分别适配，不混同应用死锁。
- 两套环境mpi-failure各7/7通过；主环境Debug全35/35通过474.17秒、Release全35/35通过409.08秒。d3f69d1分支CI三任务全部成功（41060786421），均上传诊断产物。最终入口/文档提交仍须head CI通过，尚无正式PR。
- 首轮主环境全套暴露COO Vec锁与checkpoint竞态并修复；CI四rank失败进一步定位OpenMPI5忽略旧映射变量，模拟两槽位前后验证后加入PRRTE设置及四rank预检。
- 独立审查指出负PC枚举、嵌套cgroup和超时残留，均修正并复核无源码阻塞；真实MPI超时清理与多层后代终止/reap通过。数值Python优化明确禁用。
- 使用eonsim-knowledge-capture新增未发布草稿，更新README/L2契约/BUILD_AND_VALIDATION/进度队列/知识登记。Markdown八文件解析及链接、网站构建3.94秒、草稿排除检查通过。精简机器证据见INFRA-01报告旁data目录；正式PR状态待验收后更新。


## 2026-10-30 / BRANCH-01 — 已合并分支清理与主线整合

- 用户明确授权删除已完全合并的 18 个远程分支，并审查剩余 6 个、优先架构与 CI、合入 main；明确禁止编译。以 38a5e51 为起点，在 integration/review-branches-2026-10-30 逐次整合。
- 18 个 tip 均为原 main 祖先，保存 SHA 后按精确旧值保护原子删除，复核只剩 main 与 6 个待整合分支；没有删除未审查引用或强制改写 main。
- 架构 16 份文档完整保留。CI 审查到 d3f69d1 后，推送前发现远程新增 c07f94a/5745fd3，继续审查并保留环境恢复与证据增量。其余旧分支按整合报告保留有效补充、维护主线状态，不复活过时任务。
- 新修正：锁定 ABI 的 runtime 探针改为云端显式启用；JUnit 解析按名称严格匹配并识别 error；文档检查支持 source-only 与 CRLF；网站 CI 增加模板哨兵；修正文档与真实 CMake target 的不一致。
- 工作目录为 EONSim-new checkout。执行 python -B tests/test_cloud_evidence.py（6 项通过）、node website/scripts/check-content.mjs --source-only（10 文件通过）、Python AST、bash -n、YAML/JSON/锁结构检查、Markdown 围栏和本地链接检查、git diff --check 及祖先关系核验。
- 本轮没有 CMake 配置/编译、CTest、MPI、数值/性能或网站构建；没有启动 GitHub 数值 CI。读取的历史成功状态只对应原分支 d3f69d1。最终推送含 [skip ci]，不把已有证据当作最终集成通过。
- 使用 eonsim-knowledge-capture 更新原 INFRA-01 草稿和知识登记，分开原分支执行记录与本次脚本验证；没有新性能证据，草稿未发布。
- 完整源提交、删除清单、冲突取舍和验证边界见 BRANCH_INTEGRATION_2026-10-30.md。INFRA-01 最终集成验收待执行，G0–G8 均 deferred；不自动开始新开发或构建。

- 推送前又检测到源 CI 分支新增 1497137/787372e：保留 PR #22 与 5745fd3 成功 CI 的证据、以及 ob1 单机传输适配。只读 GitHub 确认 CI 41063030121 三个 job 成功；核对 OpenMPI 官方 sm/vader 命名并检查脚本语法，未执行 MPI。最终整合范围以 branches.json 中的六个 tip 为准，INFRA-01 保留最终集成验收待完成。

- 第一次推送前置检查发现 main 已并发合入 PR #22（281699c2e86eb4eb0f9d0db7ca1bc891892c90dd），因此未执行推送；复核其唯一新增提交为已审查 CI tip 的 merge commit，纳入主线历史后树内容不变。继续采用正常快进推送与 [skip ci]，未覆盖并发提交。


## 2026-10-30 / FEM-G0A — DoF 与 FSI 分块详细设计（本地 review）

- 用户授权预计 10 小时工程量的有界设计/参考验证任务；预算不作实际耗时。开始 fetch origin/main 后 HEAD 与远程均为 `f44c3e0e81f090637f6f21a7b63a9d12d3e30424`，工作区干净；GitHub 开放 PR 查询为空。新建本地分支 `docs/fem-g0a-dof-design`，队列单独登记 in_progress。
- 阅读当前 AGENTS/L0、进度/队列/分支整合、通用 FEM 规划、L1/L2 离散/FSI/状态/并行、INFRA-01/HPC-02 证据边界；逐项审计 DoF/constraint/fields/嵌套 Schur、checkpoint/输出和既有测试源码，未执行既有数值检查。
- 新增 [专题设计](../architecture/FEM_G0A_DOF_AND_BLOCK_DESIGN.md)，固定提交源码映射、六项契约、三种配置/14 行示例、父编号公式、PETSc 3.19.6/3.23.7 官方 tag 静态核对、容量复杂度与 C++ 切片。总纲只加链接和 G0A 范围说明。
- 新增 docs/research/fem_g0a/ 下参考模型、unittest 与只读文档/语法检查器。模型没有求解器/进程调用，全部标准库；Fraction 手算 oracle 含非对称矩阵、非零 lifting、K/W 不同、置换与 dt 更新，另覆盖三树/刚体/1/2/4 模拟分区/空 local block/错误编号。
- 实际执行 `python3 -B docs/research/fem_g0a/test_reference_model.py`：首轮 18/18；交叉审查新增真实语义 alias 键、三层子矩阵元素 oracle 和单孩子拒绝后，最终 20/20 通过。原始输出及源码哈希见 [证据目录](../research/data/fem-g0a-2026-10-30)。这是分区索引逻辑验证，不能称 MPI 测试。
- 同一作者交叉核对源码/契约/手算/反例，修正普通保留行 Dirichlet 与 FSI 消元的区别、结构内部 BE 系数避免双乘、joined ID 和含 rank 的 fingerprint、checkpoint 缺失 reduced 排列版本、旧 PETSc prefix 长度与 Schur 内部 KSP 的接线范围；不冒称独立多人审查。
- 官方源码直接临时下载超时，改用浏览工具读取版本 tag 源码；未安装依赖。`check_artifacts.py` 首次把既有站点路由误当文件路径，补上源码路由解析后通过；没有修改旧文章链接来规避检查。
- 实际执行 `python3 -B docs/research/fem_g0a/check_artifacts.py`（Python AST、7 份 Markdown 围栏/本地文件与站点路由、固定 EONSim SHA/路径/行号、14 份审计源码哈希）、`git diff --check`，并检查新文件空白和生产路径零差异。最终输出见 [checks.txt](../research/data/fem-g0a-2026-10-30/checks.txt)。检查不证明远程链接存活或网站渲染。
- 使用 eonsim-knowledge-capture 的 algorithm-note 模板新增 [未发布草稿](../../website/drafts/dof-semantics-and-nested-fsi-blocks.md)，登记 KNOWLEDGE_LOG；分开理论、基线实现、独立参考验证与性能未测量。值得沉淀的知识是 K/W 区别、共享代表唯一归属与父编号空间，待人工审查。
- 未执行配置/编译器/编译、CTest、MPI、EONSim、性能基准或网站构建；未修改生产 C++、CMake、既有数值测试/算例、CI 或 sources/；未 commit、push、创建 PR、合并或发布。FEM-G0A 转 review（本地交付），FEM-G0 整体和其它阶段仍 deferred，INFRA-01 review 与其真实数值验收状态不变。
- 未解决事项为人工审查、真实 PETSc/MPI 接入及物理验收；下一最小候选 G0-B1 仅将现有语义适配到 IS、保持 root 编号与默认行为，未启动。

## 2026-10-31 / FEM-G0A — 后续提交推送授权

- 用户明确要求将改动推送到远程；提交目标为 `docs/fem-g0a-dof-design`，保持 FEM-G0A review、FEM-G0 deferred 和 INFRA-01 原验收状态。
- 提交前 fetch 确认 origin/main 仍为 `f44c3e0e81f090637f6f21a7b63a9d12d3e30424`，远程目标分支尚不存在；工作区仅含此前 FEM-G0A 交付文件。
- 核对两个工作流：数值工作流 push 仅匹配 main/codex/**，网站工作流 push 仅匹配 main，均不匹配本设计分支；提交另加 `[skip ci]`。不创建 PR、不合并、不运行或重跑构建。
- 更新当前状态中的“本地未提交”说明，保留 2026-10-30 的基线、检查证据与会话历史；不改变参考模型、生产代码或知识草稿的未发布状态。


## 2026-10-31 / BRANCH-02 — 合并 G0A 与清理远程分支

- 用户明确授权合并远程分支并清理多余分支。基线 f44c3e0；6 个历史分支已完全合并，新增 docs/fem-g0a-dof-design 的 b674d5a 多 1 个提交；远程无开放 PR。
- 在 integration/merge-cleanup-2026-10-31 审查合入 G0A 设计、标准库参考模型与历史证据，重跑 20 项参考测试通过；源码、CMake、数值测试、算例和 CI 未变化。
- 检查工具首次执行因 GBK 解码 UTF-8 失败，启用 UTF-8 后发现 14 份源码仅因 CRLF 检出被误判修改。显式 UTF-8 读取并仅归一化 CRLF 后全部基线哈希匹配；代码及其他空白变化的负例仍被识别。没有改写审计源码或旧证据。
- 更新 G0A 的设计交付状态和本轮合并清理清单；G0 生产实现及 G0B/G5/G1 未执行，INFRA-01 最终集成验收仍 review。此次是维护已有知识成果，不新增重复知识文章，原草稿未发布。
- 实际检查：20 项参考测试、AST/Markdown/固定源码引用/14 份哈希、LF/CRLF 与修改负例、Git 差异和祖先关系；结果见 BRANCH_CLEANUP_2026-10-31.md 与对应 checks.txt。
- 远程更新采用原子正常快进 main 加 7 个精确 SHA 保护的分支删除；推送前再次核对各 tip，保留 main 与完整可追溯历史。提交使用 [skip ci]，本轮未配置或编译项目、未运行 CTest/MPI/性能/网站构建。

## 2026-10-31 / FEM-INTEGRATION — 基线恢复与G0检查点

- 用户已明确解除纯设计限制，授权G0B→G0→G5→G1整体实现/测试/推送及按规则主线交付。main复核为72a3356，无开放PR；分支codex/fem-g0-g5-g1。旧快照未提交G0A工作已stash与归档保护。
- 在4CPU/32GiB云环境复用锁恢复3.23.7与3.19.6；移走引用失效临时路径的旧构建目录，从空产物重建。基线主环境35/35各模式、兼容7/7通过。
- 实际修改：DoF语义头、field/reduced布局、显式slot K/W映射、PC树与SNES接入、配置/CMake；新增pc_plan及pc_restart测试，复用schur/time_retry脚本；文档/队列/知识草稿同步。没有G5/G1能力。
- 当前G0主环境 `scripts/cloud/run.sh 3.23.7 {debug,release} all /workspace/eonsim-cloud` 分别43/43通过；兼容mpi-failure 10/10及三recipe/重启7项通过。最后补验状态见实施记录。精简结果、来源清单和原始日志位置见FEM_INTEGRATION_VALIDATION.md。
- quantity首次失败定位为原始压力块AMG粗层问题，固定使用Jacobi后通过；没有改变物理方程、精度门槛或超时。独立审查指出并修正rank局部输入错误、子KSP数组生命周期、Schur命名options漏检、零初态配置绕过与PC负例假通过条件。
- 权限：仓库API报告push可用，main保护规则读取403（integration缺少该端点权限）；尚未尝试合并或绕过规则。正式PR等待全部阶段完成。
- 下一步：保存并推送经验证G0检查点，检查CI，随后统一时间映射/accepted历史，从BE迁移进入G5。预计工程量不是实际耗时。

- 接续验证：主锁Release完整43项通过；旧锁三recipe补验3项通过。主锁Debug及旧锁Release新增奇异诊断失败/恢复10项均通过。性能两算例/1、2、4rank/四模式/三重复共72样本，最大场差3.307e-12，直接解在此小问题中solve中位数较低。证据入g0-supplement.json及pc-recipes-benchmark.json。
- 使用知识采集Skill生成真实装配置换与PC验收草稿并登记；尚未发布。当前准备提交推送检查点并进行新提交云端CI，之后进入G5。

## 2026-10-31 / FEM-INTEGRATION — G5与G1最终集成

- 用户明确授权WSL2真实构建/MPI，并由云端CI复验；继续使用两套Linux显式依赖锁、原presets与恢复入口，没有另建构建系统。实际资源24逻辑CPU、约32GiB，编译并发4、每rank数学库单线程。
- G5依次推送c923387（独立BDF2）、bab4fda（ALE/FSI BDF2）、25e0945（独立一阶/二阶alpha）、2fcd2fd（共同stage ALE/FSI alpha）；四个检查点云端三环境CI均成功。局部/整体切线、速度/压力/结构与网格时间阶、能量/阻尼、接口运动与功、事件/拒绝/完整历史重启见阶段JSON，不能将BE启动或参考ODE单独当作FSI精度证据。
- G1增加独立规范化导入层、Gmsh4.1 ASCII子集、Tri3/P1与Quad4/Q1相容混合二维标量Poisson/扩散；贯通命名材料和D/N/Robin、纯Neumann、METIS/owned/ghost/AIJ、G5时间与checkpoint、VTU/PVTU/PVD。二维分区版本3，三维保留版本2及旧Tet4读取。
- 独立审查发现并修复导入partition tags静默丢弃、名称维数检查、线性PC局部失败集体传播、不连通域零空间和restart输出时间片覆盖。新布局配置独立声明固定语义/存储策略；不把PC树变化或诊断MatPermute称为生产排列。
- 数值检查包括独立解析Q1质量/刚度、角点反转、外部编号/方向、三拓扑patch/MMS/畸变/边界法向通量、双材料、纯Neumann、空间与时间加密、1/2/4rank重启和真实失败恢复。对称矩阵成对计算消除极小步长舍入导致的假非对称；未降低rank、放宽容差或延长失败超时。
- 配置补充前主锁Debug/Release各59项及兼容13项通过；这份中间证据保留于build/pre-layout-policy-evidence。配置补充后的最终清单为主锁各60项、兼容13项，运行结束结果与源码哈希归档fem-final.json；不将中间结果冒充最终通过。
- 使用eonsim-knowledge-capture生成二维规范化/双线性单元草稿并登记，所有文章仍在website/drafts。当前环境没有node，本地网站命令未运行成功；网站构建及草稿隔离交由PR云端检查。Markdown本地链接检查通过。
- 最终主线与PR状态以后续交付记录为准；G2/G4仅实施必要子集，其余阶段不关闭。未测二维性能，也未把G0原检查点72样本性能结果归到新源码。

- 最终配置补充后Debug60/60、Release60/60、兼容13/13全通过；CTest墙钟574.87/213.11/18.50秒。fem-final.json保存109份源码哈希和实际清单，独立审查无确定源码阻塞；准备最终G1提交、PR及云端验证。


## 2026-10-31 / FEM-INTEGRATION — 主线交付完成

- 最终提交9e5a1ed经独立复核：109/109源码哈希一致，实际inventory/JUnit为60/60/13，所有命令退出0，无超时/失败/跳过，日志及二进制哈希匹配。
- PR #23云端三环境同样60/60/13通过（41199182613），push CI成功（41199162462），网站及草稿隔离成功（41199182529）。云端4CPU约16GiB，未混同WSL2资源。PR合并预览300a7544与功能提交tree一致。
- GitHub按expected_head_sha=9e5a1ed正常merge成功，main为9cc2e102e8e32f929de1c9a790c1ae527b931fa2。未绕过检查、未强推、未覆盖他人修改。
- 完成状态、队列、用户指南和交付JSON归档；G0B/G0/G5/G1及INFRA-01关闭，G2/G4只含必要子集，其余阶段保持deferred。知识文章仍为草稿。
- 完成状态归档为文档变更；生产源码及测试保持已验收版本，最终远程同步与main CI由交付时再次核对。

## 2026-10-31 / CI-DEPENDENCY-POLICY — 主力 PETSc 与按需兼容验证

- 按用户要求，将 PETSc 3.23.7 确定为日常主力构建版本；PETSc 3.19.6 不再参与每次 Push/PR 的自动编译和链接检查。
- 更新 `AGENTS.md`：规定第三方差异优先通过能力检测、官方版本宏和集中兼容层处理；需要 Patch 时必须版本限定、可追溯、可重复应用；仅在相关兼容路径变化时做针对性验证。
- 更新 `.github/workflows/core-numerics.yml`：日常矩阵保留 PETSc 3.23.7 Debug/Release；3.19.6 仅在手动触发并勾选 `run_legacy_petsc` 时执行 Release `mpi-failure` 专项检查。
- 更新 `docs/development/BUILD_AND_VALIDATION.md`，使构建说明与工作流一致。保留 3.19.6 锁文件和运行脚本，未删除历史环境。
- 在工作流文件完成调整前，首个内容提交曾短暂触发旧矩阵的一次过渡 Push CI，其中 PETSc 3.19.6 Release 专项 job 已通过；随后最终工作流改为独立可选 job，当前 PR CI 中 3.19.6 job 明确 skipped，不执行编译/链接。最终 3.23.7 Debug/Release CI 正在验收；不将过渡运行解释为未来日常策略。

## 2026-10-31 / DEV-PROCESS-POLICY — 长期知识积累规则

- 用户明确提供“EONSim 持续知识积累要求”，将其固化为根目录 `AGENTS.md` 的项目级规则；Codex 新 Task 应读取该文件执行，不要求用户每次重复粘贴。
- 规则要求每项实质任务记录重要错误与根因、真实测试证据，更新 `CODEX_SESSION_LOG.md`、`CODEX_PROGRESS.md`、`CODEX_TASK_QUEUE.md` 和 `KNOWLEDGE_LOG.md`；有复用价值的技术成果使用 `eonsim-knowledge-capture` Skill 形成 `website/drafts/` 草稿。
- 明确边界：普通 typo/纯格式/机械小改动不强制生成文章；没有复用技术成果时不制造草稿；文章未经人工审核和 PR 合并不得发布。
- 同步更新进度和任务队列，将本项记为 review，并更新知识索引。相关文档提交：AGENTS `54cba2e`、进度 `04b334a`、队列 `389fc5b`；后续会话日志和知识索引提交由本条记录的 Git 历史追溯。
- 验证范围：通过 GitHub 仓库内容接口复读并检查目标文件，确认规则文本和链接路径存在；本任务没有修改 C++/CMake/数值测试，没有运行编译、CTest、MPI 或性能测试。PR #24 的 GitHub Actions 结果以实时 Checks 为准；未完成项目不标记为通过。
- 未生成技术文章草稿：本次交付是研发流程规范，不是新的算法、数值方法或可复用技术错误分析；该决定已登记在 `KNOWLEDGE_LOG.md`。


## 2026-10-31 / DOCS-01 远程交付授权

用户追加要求推送并合并到远程。再次 fetch 后 origin/main 仍为 a508e3d；89 份 Markdown 的静态检查与 git diff --check 通过。准备提交并通过 PR 合并；远程检查结果待实际完成后记录，草稿不转正式栏目。

## 2026-10-31 / DOCS-01 远程交付完成

- 功能提交 `40f87c0989cde56d085f3b05eea31b90116dc9e9` 已推送，并通过 [PR #25](https://github.com/saitoasukakawaii/EONSim-new/pull/25) 合并为 `be21882b589735ff449b472e8efc76555cffb9fb`；没有强推。合并 tree 与功能提交一致，已用 `git diff --exit-code 40f87c0 be21882` 核对。
- [PR 数值 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/41207324586) 实际日志确认：PETSc 3.23.7 Debug/Release 各 60 passed、0 failed、0 skipped；测试对象为合并预览 `8e835ecb5b9475e2e70f802b9944554e13f4e2cb`。PETSc 3.19.6 手动兼容 job 本次 skipped，不计为通过。
- [网站 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/41207324560) 的生产构建与草稿/模板隔离均成功。此为远程补验，前序本地缺少 Node 的记录仍成立。没有新增性能结论，也没有将草稿转为正式栏目。
- 本地 main 已快进至合并提交；仅补记任务完成状态和上述证据链接。本补记不改源码/网站，静态复核后使用 `[skip ci]` 提交，避免重复数值套件；不把前述结果标记为补记提交的新运行。


## 2026-10-31 / TEST-POLICY-01 — 增量验证与历史证据复用

- 用户明确要求仅改约束，不开发和编译项目，并停止每次开发结束后的全量测试及无关历史测试重跑。源码基线 `3df1c31f8f3b6c995e00368782a94971a92371c3`；本次变更仅为 Markdown；用户随后授权本地提交，分支 `codex/incremental-validation-policy`，未推送。
- 静态检查发现旧规则虽写“最小验证”，仍在基础设施交付、公共接口和最终集成处要求 `all`，且“代码继续变化”重跑条件未限定影响范围。已统一 AGENTS、L0、构建与验证、路线及 Goal 流程：只检查新增/受影响行为，复用未受影响的历史通过证据，全量仅在用户明确要求时运行。
- 历史证据保留原提交、命令/环境/结果或归档链接；本次未运行须明确标注，不计作当前提交新通过。受影响路径不能仅用改动前的通过记录代替必要检查。
- `.github/workflows/core-numerics.yml` 仍配置 Push/PR 的主锁 Debug/Release `selection: all`；本次按“仅改约束”限定未修改工作流、测试或脚本，没有实现 CI 自动选测，也没有触发远程验证。
- 验证仅限文档阅读、`git diff --check`、改动 Markdown 本地链接目标检查和差异范围核对；没有运行 CMake 配置、编译、CTest、MPI、性能实验或网站构建。无数值结果或性能结论，未生成知识文章。
- 进度、队列及知识索引同步；任务为 review（本地分支交付，未推送、未合入 main），不改写历史交付记录。


## 2026-10-31 / CI-INCREMENTAL-01 — PR 增量执行（进行中）

- 用户选择并批准：仅 PR 自动增量检查，分支 Push/main 不重复数值 CI；脚本验证加一次小型云端验收；不改生产求解器、不跑全量、不自动合并。基线 ef20e03，分支 codex/pr-incremental-ci。
- 原入口只有 core/all/mpi-failure，先编译所有目标且重复做 2/4 rank 预检。新增显式路径/测试/目标映射、精确 JSON 清单执行、同 PR 成功 receipt；保留原必需检查名称与手动全量/旧锁专项。
- 复用前检查 workflow 成功、repo/PR/base/规则及依赖指纹、head 祖先关系、完整双模式来源；找不到有效证据只重新计算 PR 相关项，不能落回 all。artifact 下载跨域时去除 Authorization；ZIP 只读取单个有界 receipt.json，不解压到工作区。
- 首轮选测脚本测试发现 include/eonsim/fsi_element.hpp 未映射；补齐后 24 项 Python 测试通过。共享 reader、流体边界对固体的使用者及 profile 日志输入也纳入显式规则。
- 已执行 python3 tests/test_ci_selection.py（24 项通过）、python3 tests/test_cloud_evidence.py（6 项通过）、bash -n scripts/cloud/run.sh、actionlint 1.7.7 的 core-numerics.yml 语法检查及 git diff --check；尚未运行本次生产构建/数值测试，云端 smoke 待 PR 验收。旧数值记录不计为本次通过。
- 使用 eonsim-knowledge-capture 记录 CI 选测/证据复用草稿，不发布；后续补充真实云端证据及文档提交的复用结果。

### CI-INCREMENTAL-01：首轮云端精确清单验收

- 实现提交 `8f695cc6ed17fcbbd2736cceba38e7984de2b67e` 已推送并创建 [PR #26](https://github.com/saitoasukakawaii/EONSim-new/pull/26)，未合并。主数值 [run 41214961025](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/41214961025) 成功，实际测试 merge preview `9ce31f9f869770e5672b01a1dfa39b4788710c6f`，tree 与功能提交相同。
- PETSc 3.23.7、OpenMPI 5、GCC 15.3，云端 4 CPU/约 16 GiB；Debug/Release 仅运行 poisson_verification，各 1 passed、0 failed、0 skipped，rank=1。构建 targets 仅 eonsim、verify_runtime；锁定运行时探针 rank=1 另计，不冒充数值测试数。JUnit 与清单一致，receipt 已生成。
- 实际入口：`scripts/cloud/run.sh 3.23.7 <debug|release> explicit .cloud build/ci/plan.json`；CTest 使用 `-R '^(poisson_verification)$'`。完整命令、退出码及精简结果见 [initial.json](../research/data/ci-incremental-2026-10-31/initial.json)。本地未编译或运行求解器，主锁全量及旧锁未执行；旧锁 job 为 skipped。
- 网站 run 41214961032 成功，草稿隔离通过。GitHub runs 查询确认该提交只有两个 pull_request 事件，没有 Push run。
- 下一笔仅补记文档/证据，将用于实际验证同 PR receipt 复用；复用结果尚未计为完成。

### CI-INCREMENTAL-01：历史证据复用验收与交付

- 文档/证据提交 `00722958b64df7cb65821269a08e510c5214834b` 的 [run 41215264515](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/41215264515) 全部成功；selection 明确 `tests=[]`、`python=[]`、`reused=[poisson_verification]`。Debug/Release 的依赖缓存、restore、checkout、build/test 和数值 artifact 上传步骤均 skipped，不是重新通过一次数值测试。
- 新 receipt 指向 previous_run_id=41214961025，每个模式的原始来源仍为首次 merge preview `9ce31f9f869770e5672b01a1dfa39b4788710c6f`。精简证据见 [reuse.json](../research/data/ci-incremental-2026-10-31/reuse.json)。网站 run 41215264596 也通过；旧锁专项未运行。
- 补充两个标准库测试验证手动 all/explicit 清单生成及 PR 禁止请求手动全量，执行 `python3 tests/test_ci_selection.py SelectionTests.test_manual_all_and_explicit_cli_only_plan_requested_names SelectionTests.test_pr_cannot_request_manual_full_suite`，2 项通过；没有执行任何全量数值测试。选测/receipt 测试文件现共 26 项。
- 本地直接查询 api.github.com 曾超时；改用已连接 GitHub 的只读 fetch/log/artifact 接口取得证据，没有修改网络策略或把查询失败计为测试失败。
- 交付为 PR #26 review，未自动合并。代码、规则、状态及知识索引同步，文章保持 draft。已验证范围为新 CI 路径；不扩大为现有 60 项套件的新通过记录。最后补记只涉及状态/证据及上述脚本测试，数值执行链与规则指纹保持不变。


## FEM-G2A — 局部 P2 检查点（未完成）

- 用户批准完整 P2 稳态 D/N、1/2 rank 闭环，本地开发及云端相关检查；10 小时为估计，闭环完成优先。
- 已将 main 快进至 PR #26 合并提交 `35bf1a1`，新分支 `codex/fem-g2a-p2`。
- 新增纯参考 P2 tabulation，节点顺序为顶点及 01/12/20 边中点；不修改网格几何、生产模型或依赖。
- 实际命令：`c++ -std=c++17 -Wall -Wextra -Wpedantic -Iinclude tests/verify_tri_p2.cpp -o build/p2-local/verify_tri_p2 && build/p2-local/verify_tri_p2`，退出 0；独立六个二次空间单项式的值/梯度重现、节点插值、反向边迹通过。无 MPI/PETSc；不是求解器验收。
- `python3 tests/test_ci_selection.py`：26 项通过；`git diff --check` 通过。新增 CMake 注册项尚未通过 CMake 构建执行，不将直接编译结果称为 CTest 通过。
- 未完成：实体边空间、分区存储、装配、D/N、输出、数值收敛和真实 1/2 rank、云端 CI、PR。任务继续 in_progress。源码检查点由本记录所在 Git 提交追溯。
- 暂不生成完整知识文章：只有局部基础函数证据，完成真实闭环后按知识采集 Skill 汇总，不能提前写成生产能力。


## 2026-11-01 / FEM-G2A — 分布式 P2 实现与本地验证

- 源码提交 edfc73c；基线 35bf1a1，分支 codex/fem-g2a-p2。新增独立 ScalarP2Space，以原始顶点 ID 对规范化边，在现有 METIS 单元分区之后建立 owned/ghost 和包含远程单元贡献的完整图。HDF5 可选组 version=1，原几何版本不变。
- P2 稳态统一系数 Poisson、非零 D/N、原生二次三角形 VTU/PVTU 已接入；geometry/space 分离。缺失空间、非法连接/owner、非有限坐标明确拒绝。未支持模型在配置/准备阶段报错。
- 本地命令 `scripts/cloud/run.sh 3.23.7 debug explicit .cloud build/p2-local/plan.json` 首次执行 p2_space_oracles、tri_p2_oracles，2/2 通过；随后 `scripts/cloud/run.sh 3.23.7 debug explicit .cloud build/p2-local/solve-plan.json` 只执行 scalar_p2_verification，1/1 通过。空间身份/读取校验修改后，仅重跑受影响的 P2 求解项，通过。
- 真实 1/2 rank 畸变 patch L2 约 3e-12、H1 约 5e-11；n=4/8/16 正弦最细 L2/H1 阶 2.9699/1.9711；双 rank 使用节点/单元反排输入，场按实体身份对照。配置拒绝和强制 KSP 失败均通过。
- 直接 C++17 编译执行 verify_tri_p2 补充解析刚度/载荷矩阵 oracle，及 verify_p2_space 的实体/远程邻接验证，均通过；26 项 CI 选择脚本测试通过。未执行全量、旧锁或本地 Release。
- `python3 build/p2-local/check_corruption.py` 使用 h5py 3.14 修改 rank_1.h5，分别删除 P2 组、篡改连接和 owner；真实双 rank 明确失败且未生成索引。该额外本地检查脚本与结果已归档。新补入自动脚本的旧 P1 分区拒绝场景尚待云端执行。
- 编译发现 signedness 和 misleading-indentation 警告，已修正并重新编译，无新增警告。未降低数值门槛或放宽测试超时来隐藏失败。
- 证据 docs/research/data/p2-2026-11-01；摘要记录实际执行时的 dirty 状态，不能把后来新增测试标为此前已执行。云端验收及 PR 仍待完成，任务 in_progress。


### FEM-G2A 云端验收完成

- PR #27：功能提交 6327c189b9cd936159fb11c5f472934047fa2f0e，生产实现 edfc73c。run 41283957039 的实际 merge preview 为 60ee8e26a0ccf8f1b11aad8fe1906c17f67cd87c。
- PETSc 3.23.7 Debug/Release 各 19 passed、0 failed、0 skipped；selected checks 包含 P2 三项及共享配置/分区/语义入口的代表回归，未运行全量。最终新增的 missing-space 自动负例与解析刚度/载荷 oracle 已随此次 CI 验收。旧锁 job skipped。
- 云端 4 CPU、约 16 GiB，网站 run 41283957245 通过；草稿保持未发布。来源摘要 docs/research/data/p2-2026-11-01/cloud.json。
- 状态 review，未自动合并。文档收尾只复用上述通过证据，不将其记作新提交重新运行。Markdown 本地链接与 git diff --check 通过。


## 2026-11-01 / FEM-G2A 合并状态接续

用户要求继续推进。通过 GitHub PR 信息及 git ls-remote 确认 PR #27 已于 2026-11-01 合并，main 为 c0745ea88c89ab08bb5babbcae530ee2008a49cf；本地 main 已快进。审核时间线没有待处理的代码审查意见。任务改为 done，数值证据复用既有 run 41283957039，不重新编译或运行测试。后续新增范围正在确认。


## 2026-11-01 / FEM-G2B — P2 Robin 与纯 Neumann

- 用户要求继续推进；上一任务 PR #27 已合并。提出后续范围选择，在等待期间完成主线同步；未收到其他选择后按已说明的推荐项推进边界扩展。未自动合并 PR。
- 实现 d6ec4244a73adbcbfd839b93cc595260a0138447。Robin 复用三节点边迹，增加正系数边界矩阵和相应制造解载荷；纯 Neumann 复用现有 LinearSystem 常数零空间及载荷相容性检查。无新配置键、依赖、分区格式或主求解器后端。
- 非直观数学细节：P2 顶点基函数的体积积分为零，节点均值不是物理体积均值；归一化使用积分后的全局均值，并同步规范制造解的误差参考。
- 执行 `scripts/cloud/run.sh 3.23.7 debug explicit .cloud build/p2-local/solve-plan.json`，清单仅 scalar_p2_verification：1/1 通过，真实 1/2 rank 全 Robin 与纯 Neumann patch、用户显式源项/Robin 数据、MPI 场值对照及不相容载荷拒绝均通过；相关已有 P2 路径随受影响测试复验。
- 双 rank 纯 Neumann L2=6.2481e-13、H1=9.2768e-12，物理积分=-9.9920e-16。没有放宽容差；编译无新增警告。没有执行全量、旧锁或本地 Release。精简数据与原摘要归档 docs/research/data/p2-boundaries-2026-11-01，原摘要保留实际 dirty 状态。
- 使用知识采集 Skill 更新现有 P2 草稿，不制造重复文章；云端相关验收待执行。


### FEM-G2B 云端交付

PR #28 的 run 41287626201 成功，实际 merge preview bbf494b84af62b904a7821355d75fab982831b16，功能提交 41547fa，生产源码 d6ec424。PETSc 3.23.7 Debug/Release 各 10 passed、0 failed、0 skipped；旧锁专项 skipped。网站 run 41287626208 成功。摘要 docs/research/data/p2-boundaries-2026-11-01/cloud.json；本次无全量测试。状态 review，未自动合并；收尾文档复用上述成功证据。


## 2026-11-02 / FEM-G2C — 启动检查点（未完成）

- 用户授权按约 10 小时规划实施，验收完成后才创建 PR。基线 `1bc87a7`，分支 `codex/p2-transient-diffusion`；当前改动未提交。
- 核对 P2 装配、P1/Q1 时间驱动及 checkpoint 接口。P2 空间身份尚未纳入 checkpoint，P2 输出局部 I/O 异常的集体传播需完善；这些是待实现事项。
- 增加独立解析 P2 一致质量矩阵 oracle（参考三角形面积 1/2，整数矩阵除以 360），同时保留刚度、载荷和二次重现检查。顶点行和为零，不采用行和集总质量。
- 实际执行 `c++ -std=c++17 -Wall -Wextra -Wpedantic -Iinclude tests/verify_tri_p2.cpp -o /tmp/eonsim-verify-tri-p2-g2c` 及 `/tmp/eonsim-verify-tri-p2-g2c`，均退出 0。独立 C++17 检查，无 PETSc/MPI，不计为 CTest 或瞬态生产验收。`git diff --check` 通过。
- 首次创建分支因沙箱中 .git 只读失败，按工具授权升级后创建成功；没有绕过文件系统权限。
- 尚未实现生产时间推进、恢复及时间序列，未构建求解器、未跑 Debug/Release 或 MPI 验收；未创建 PR。任务保持 in_progress。尚无完整可复用成果，不新增文章草稿。


## 2026-11-03 / FEM-G2C — P2 瞬态闭环本地验收

- 用户要求继续实施，完成后提交 PR；源码 `d19a03268577b33ddfb41177037d9bbc1f76d273`，基线 `1bc87a7`。上次只完成质量矩阵 oracle 后停止的检查点不代表完整交付；本轮继续实施，没有后台任务或绕过额度限制。
- 生产 P2 接入一致质量矩阵、BE/变步 BDF2/一阶 generalized-alpha、时变 D/N/Robin、事件、真实 KSP 失败后的有限缩步。历史只在求解成功后更新，瞬态 Neumann 保留均值。
- 复用 v3 checkpoint，附加 P2 实体整数身份、编号、owner、连接及边界标签签名；不能把大整数 ID 转 double 后散列。恢复时局部读取异常集体传播，校验跨 rank 时钟/历史元数据一致。P2 输出加入算法导数、接受步序列和 XML 转义，分片失败不发布全局索引。
- 初次沙箱 MPI 预检因 PMIx socket errno=1 失败，按工具授权在沙箱外重跑；不是数值失败。首次新增 time 测试误向 BE/BDF2 配置 rho_infinity，配置器正确拒绝；修正测试仅在 alpha 设置 rho，未改校验规则或放宽容差。其余 restart/failure/质量 oracle 已通过，未因该测试错误重复运行。
- 实际命令：`bash scripts/cloud/run.sh 3.23.7 debug explicit .cloud build/p2-local/solve-plan.json`，原 P2 steady 检查通过；`... debug explicit .cloud build/p2-local/transient-plan.json` 首轮 3 passed/1 failed；随后 `... debug explicit .cloud build/p2-local/time-only-plan.json` 仅时间项通过。补充变步时间阶和用户边界后重跑该时间项通过；签名加入语义身份与标签后仅 `... debug explicit .cloud build/p2-local/restart-only-plan.json` 重启项通过。
- `bash scripts/cloud/run.sh 3.23.7 release explicit .cloud build/p2-local/release-plan.json`：scalar_p2_verification/time/restart/failure、tri_p2_oracles 共 5 passed/0 failed/0 skipped；应用 Release，锁 PETSc 3.23.7/OpenMPI，单 rank 单线程，数值 MPI 为 1/2 rank。环境为本地 WSL2，不能称云端运行。各步命令、依赖和结果保留于证据 JSON。
- 独立质量矩阵逐项对照解析值；恒定与交替步长时间加密、rho=0/0.5/1、时变端点 D 与自然 N/Robin、绝热积分、乱序输入 1/2 rank 对照通过。重启覆盖事件处和有效多步历史，输出原时间片/序列保持；真实 KSP 限制触发缩步，重放到相同实际步长结果一致，重试耗尽不改 checkpoint。
- `python3 build/p2-local/check_history.py`（系统 h5py 3.14.0 + 锁定 MPI/求解器）：双 rank 缺失 previous/rate、非法 time_metadata、非有限 scalar、改变边实体语义身份均拒绝，8/8 通过；该脚本作为本地补验归档，不新增日常 Python 依赖。
- `python3 tests/test_ci_selection.py` 26 项通过；`python3 tests/test_cloud_evidence.py` 6 项通过；新增文件路径分类无未知项，PR 预计选取 15 个相关 CTest（最终以实际 PR 差异为准）；`git diff --check` 通过。没有全量、旧锁、性能或超过 2 rank 的本轮运行。
- 测试执行时 HEAD 为基线且源码 dirty，随后提交为上述实现 SHA；原始摘要保留真实状态。Debug 时间/失败结果早于仅签名补充，复用未受影响路径；最终 restart/Release/故障补验覆盖完整签名。不因为后续文档提交重跑。
- 使用 eonsim-knowledge-capture 整理 P2 瞬态历史草稿，保持未发布；已更新状态、队列及知识索引。PR 与云端检查尚待后续记录。


### FEM-G2C — PR #29 云端验收与交付

- 实现 d19a032，交付 head e5900a169d079c82b4af8509d1aa4af4fd199a88；[PR #29](https://github.com/saitoasukakawaii/EONSim-new/pull/29) 已创建，未合并。实际 merge preview b8c1642f08ef5333f55e874fa5c83157e7ba2a59 的 tree 284e3497681e54af1949869fee3c963e597deca3 与本地 head 一致。
- [数值 run 41582475827](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/41582475827) 的 Debug/Release 日志及 receipt 均确认：PETSc 3.23.7，各 15 passed、0 failed、0 skipped。清单包含 P2 新增三组及配置/CMake 影响入口代表回归；不是全量。P2 新验收为 1/2 rank；共享旧检查 scalar2d_space 等保留自身最多 4 rank，不扩展 P2 验证结论。
- 云端 4 CPU、约 16 GiB；每模式构建、运行时链接和 CTest 命令退出 0；receipt 核对测试清单与双模式来源后成功。3.19.6 手动专项 job skipped。选测脚本的合成 failure/error/skipped XML 是负例输入，26/6 项脚本测试均通过，不将日志里的负例文本误认为数值失败。
- [网站 run 41582475766](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/41582475766) 构建和草稿/模板隔离成功；文章仍是 draft。
- 精简机器证据、15 项清单与每项原始来源见 docs/research/data/p2-transient-2026-11-03/cloud.json。收尾仅补状态和证据，复用同 PR 上述通过记录，本次不重新编译或运行数值测试，不使用 skip ci 绕过检查。


### FEM-G2C 远端合并与补记竞态

最终状态查询发现 PR #29 已在 2026-11-03T05:16:50Z 合并，merge commit 为 dff911648e54507e9cca80ad1880c20b867a0c75，实际合并 head 为 e5900a1；本 agent 未调用合并工具。补记 87f6df0 在该时间之后推送到原分支，没有进入已关闭 PR，因此查不到它对应的新 PR CI，不属于检查失败或绕过。修正队列为 done；最终证据与合并状态单独提交纯文档补记 PR，不修改数值源码，不重跑历史已通过检查。


## 2026-11-03 / FSI-LOAD-01：时变压力与接受步历史

用户批准计划后执行；先 fetch origin，基线 `417e6f9`，独立分支 `codex/fsi-periodic-pressure`。
实现提交 `a6c6761084f2003c72593107c6aa5cbc351d75bb`。
新增 smoothstep 启动正弦压力、共同阶段评价、缩步重算和波形签名；
抽取既有场重建实现接受步 CSV/流固 PVD，集体传播写出失败，保留最终场路径。

实际验收命令、配置、rank、误差和失败尝试见 [本地验收](../research/data/fsi-pressure-2026-11-03/README.md)。
Debug state/convergence 直接脚本通过，局部切线/刚体 CTest 2/2；Release convergence 直接脚本通过，state/局部切线/刚体 CTest 3/3。
Python CI 选择器 26/26。Release 双 rank 示例 100 步完成，并实际生成检查响应图。
BE 粗步未达门槛后细化，保持原阶数标准；其他初期失败为测试配置/比较器/错误字符串问题，具体根因已归档。
未执行全量、旧 PETSc、新 4 rank 或性能基准；10 小时是计划估计，不宣称实际运行 10 小时。

使用 eonsim-knowledge-capture，形成 [阶段载荷与接受历史草稿](../../website/drafts/fsi-periodic-pressure-history.md)，未发布。
进度/队列/知识索引同步，任务 review；所有本地验收及记录完成后才创建 PR，未自动合并。

本地验收与记录提交 `38a83c9` 后创建 [PR #31](https://github.com/saitoasukakawaii/EONSim-new/pull/31)。自动增量 CI 数值 run `41589294783`，网站 run `41589294782`，开始时均 in_progress；最终结果另行记录。

云端数值 run `41589294783` 最终 success：PETSc 3.23.7 Debug/Release 各 24/24、零失败/跳过；3.19.6 按策略 skipped。网站 run `41589294782` success。数值检验提交为合并预览 `6bed816adfa8090d174c335da36b283b47d25f87`，PR head `38a83c9`，不是已合并 main。精简日志摘要见 [ci.json](../research/data/fsi-pressure-2026-11-03/ci.json)。仅补记录，不重跑本地检查。

## 2026-11-03 / FSI-NEXT-01：固定入口、可靠性与受控研究

- 用户要求实施下一步完整 FSI 任务，全部完成后才提交 PR；20 小时是工程量估计。fetch 确认 PR #31 已合并为 `06b05c4`，从该 main 创建 `codex/fsi-inlet-reliability`。未自动合并任何 PR。
- 生产实现 `0d93d41`，界面真实双域邻接补强 `69692ee`；最终性能脚本 `32783a5`。固定仿射三分量入口及 smoothstep 启动，BE/BDF2 终点规定值与 alpha 终点插值，冲突检查和 checkpoint 签名；新增共形弹性顶壁算例。
- 界面三角片按稳定节点 ID 分布式路由，只接受恰有一个流体与一个固体邻接单元的面。按参考面积积分位移/速度、另报当前面积；几何检查同时覆盖阶段和外推终点，失败必须早于历史提交。夹持反力不混入自由界面残量平衡。更新单体 FSI 长期契约。
- 实际本地 PETSc 3.23.7 Debug/Release 构建受影响目标，CTest 正则 `^(fsi_diagnostics|fsi_diagnostics_mpi|fsi_inlet|fsi_pressure_state)$` 各 4/4，零失败/跳过。含 1/2 rank、三时间格式终点、恢复、装配切线及真实拒绝重放；线性/Neo-Hookean Jacobian 最大差 1.54187e-8/1.54813e-8。
- 入口 Neo-Hookean 两格式各真实缩步 16 次；刚体 alpha 周期压力第四步阶段收敛而终点反转，失败 checkpoint SHA256 不变，失败步无历史发布。缩步 1 次后成功，与相同步长重放一致。
- `scripts/study_fsi_next.py --study inlet-time` Release 分场 RMS 比较：BE .905–1.056、BDF2 1.892–2.091、alpha 2.000–2.223。`--study accuracy` 最初时间污染为最后空间差 6.98 倍，统一细化后为 .09509；n=2/4/8 轨迹差减小，不宣称预定空间阶。旧进程超时不足，主动取消为退出 143；只复用已成功样本，以归档的 `finish_accuracy.py` 完成参考解，取消样本不计通过。
- `--study performance` 最终为 10 预热 + 30 正式样本，1/2/4 rank、n=4/8、625/5057 DoF。三次交替重复且同容差；最大场差 6.16e-11。直接法在小网格及 n=8 的 2/4 rank 更快，分块最大进程 RSS 更低；没有稳定加速证据，不改变默认求解器或引入推测性优化。
- 重要失败：BE/BDF2 误带 rho 参数；重复负例沿用输出前缀留下旧 PVD；粗 BE 固体位移阶 .844；仅按流体外表面计数缺少固体邻接。分别修正测试配置/前缀、细化时间、补强邻接及 oracle，未降低验收标准。性能首轮位移差 2.20e-14 经 dt^-2 放大为加速度差 1.027e-8；统一收紧非线性后旧 KSP atol 又导致 SNES -6，最终同时收紧所有 recipe 的线性容差，重新测量完整矩阵，失败数据单独保存。
- [验收 README](../research/data/fsi-next-2026-11-03/README.md) 记录完整命令、配置、依赖、rank、源码沿革、失败尝试及 JUnit/CSV/JSON/图。空间历史来自原方程提交，后续邻接修订不改变该平面共形算例，复用已有通过证据；没有全量或 PETSc 3.19.6 运行。
- Python 选测器 26/26；`git diff --check` 通过。使用 eonsim-knowledge-capture 形成 [知识草稿](../../website/drafts/fsi-inlet-endpoint-and-resolution.md)，未发布；更新进度、队列与知识索引。PR/云端结果另行记录。

FSI-NEXT-01 最终审查发现旧镜像弹性体使用单独参考几何分支，追加 Debug/Release `elastic_fsi_verification` 各 1/1（不重复前述已通过检查），并补 CI 映射；本地各累计 5 项。选测器 26/26、证据解析 6/6 通过，新文档链接检查通过。

## 2026-11-03 / WEBSITE-KNOWLEDGE-REFRESH — 网站与知识资产同步

- 基线 main `4f3a995de45dc1221a5303d7ed8a8a0104bd9f2e`；在独立分支 `codex/website-knowledge-refresh-2026-11-03` 更新网站首页、研发总览、知识索引、单体 FSI 专题及 FEM 学习页。
- 根据已合入 PR #31/#32/#33 更新 FSI 能力说明；根据 PR #27/#28/#29 更新 P2 标量有限元范围。相关测试数量只按已归档证据记录，不将选测描述为全量测试。
- 补记 FSI 与 P2 技术文章草稿的合并状态、CI 来源和限制；所有文章继续留在 `website/drafts/`，未自动发布。
- 同步 `KNOWLEDGE_LOG.md`、`CODEX_PROGRESS.md` 和 `CODEX_TASK_QUEUE.md`，修正 FSI-NEXT-02 已合并后的状态。
- 本任务只改文档，不运行 CMake、编译、CTest、MPI、数值或性能实验；网站构建/草稿隔离检查待本 PR 的 GitHub Actions 结果确认。

## 2026-11-06 — FSI-PROD-01 circular inlet / solid-wall tube

User asked to advance toward production FSI. Rechecked/fetched main `dd27eef`
(PR #36 merged), isolated branch `codex/fsi-production-tube`. Read architecture,
state, build and knowledge contracts. Implementation local `31a04e6`, remote
`718b7a6bb97fbb5eed09829a0bb7225d3963ee5f`, identical tree
`8b0adc8bd3b206576cefd9a0e90e5314397d24ec` verified before branch creation.
CLI push failed for missing HTTPS credentials; uploaded code via GitHub API.

Implemented circle profile with discrete MPI flux normalization and geometry
checkpoint signature, preserving rectangle default/signature; deterministic
independent disk/annulus Tet4 meshes with matching interface triangulations;
actual coupled tube acceptance and independent mesh oracles. Review performed
by the implementing agent, no independent external review claimed.

Important failure: an enlarged inlet radius violates zero velocity on clamped
interface rim nodes before restart compatibility is checked. Initial negative
test expected the wrong failure category. Split geometry-conflict and waveform
signature tests without changing solver tolerances. The test script was edited
while the first Python process retained its old code, so traceback source lines
can show a newer label; preserve the failed log and rerun the entire corrected
tube test. No production fix was needed for this failure.

Validation commands, source hashes, metrics, first failure and final logs:
[FSI-PROD-01 evidence](../research/data/fsi-tube-2026-11-06/README.md).
Restored pinned PETSc 3.23.7 with `scripts/cloud/restore.sh`; compiled using
`scripts/cloud/run.sh`, explicit affected tests only. Release tube and old
rectangle flow checks passed. Independent mesh tests 2/2 and CI-selection
checks 26/26 passed. Debug tube first failed at a negative-test process startup (LLVM OpenMP
assertion/PMIx error), while rectangle flow passed. Retained the failure,
reused the historical bounded PID-isolation workaround and reran the complete
tube check: 1/1 passed, zero skips. Thus Debug/Release each accumulated two
distinct affected checks passed. No tolerance or equation changes.

Additional signed radial-field inspection shows both local contraction and
expansion on this coarse transient mesh. Do not describe response as physically
qualified; PROD-02 must separate spatial/geometric/time effects and compare
against analytical limits and a pinned svFSI case. No default-tau, production
scale, patient accuracy, RCR, external Robin or multi-node claim.

Reusable derivation and failure lesson captured in unpublished draft
`website/drafts/fsi-circular-inlet-discrete-flux.md`; roadmap and task queue
advance toward quantitative tube qualification, vascular boundaries, real
geometry and multi-node scaling. Do not auto-merge main or publish the draft.

PR #37 acceptance: remote head `29d8082`, merge preview `92a28b5`, identical
accepted tree `8ef42cd7e716aa995b03030fa7ed0617e7e2c449`. Core run
42170183765 Debug/Release each 31 passed, zero failed/skipped; website run
42170183717 and incremental receipt passed. Final update only records evidence
and PROD-02 dimensionless-scale scoping (Re .006366, alpha 12.533 for current
coarse case); no numerical rerun or new physical accuracy claim. PR remains
unmerged and the knowledge article unpublished.


## 2026-12-02 · 七周期及新实验

744 从 733 生成的 64 份检查点完成 C224，重新计算八项末两周期判据和全轨迹原式。745 的两条直接法诊断隔离体积稳定化时间项。747 补齐固定 32 rank 的 A/B/C 启动场，独立用共同参考点复核。748 的 legacy 四步两臂通过，启动时间差异和诊断埋点由正式入场条件处理。750 完成实测启动前选型和 C409 原式回放。[验收明细](FSI_SCALABLE_10_VALIDATION.md)


## 2026-12-02 · 20 步 restart 与等核 legacy 正式验收

760 的清洁环境对照完成两条合格 C409 轨迹。761 在 `1304419` Release 上采用两个预热和三个正式配对，分配 128 个不同物理核。763 在同一阶段原件上独立重算全场、历史和计时，六个正式样本和两个预热全部通过。保留新增内存与启动筛选证据。[性能和原件入口](FSI_SCALABLE_10_PERFORMANCE.md)


## 2026-12-02 · C409 同布局双路径正式结果

766 在共用 128 物理核、Release、分区和物理参考的同一分配完成两次预热和三个正式配对。767 复读全部八个原始窗口，直接复核原式、全场、压力面、历史、子解布局及计时。两条整配置的正式时比保留在阶段性能报告。[性能报告](FSI_SCALABLE_10_PERFORMANCE.md)


## 2026-12-02 · B416 同网格布局补测

768 保留系统加载库诊断误判和原始退出日志。769 以同一锁定 Release、B416 原始物理输入与独立 608 直接法补齐四档启动强扩展。在归档 32-rank 排序下首个 RHS 字节完全一致。其他布局在 101,085 个物理自由行的规范顺序上做同一首校正的 RHS 对照。[验收与原件](FSI_SCALABLE_10_VALIDATION.md)

### 2026-12-12 · FSI DEV 01–03

[约束方向展开与 MPI 失败传播](../development/FSI_DEV_01_03.md) · dfb5186 已上传。待核对 Release、独立方向导数和单因素计时。

## PERSIST-01～18 · 2026-12-13

当前执行环境的 git ls-remote 因 DNS 无法解析 github.com 失败，未连接用户本地 Windows/WSL 与 HPC。经 GitHub 连接器从 cbdd3204 创建独立分支，先上传生产代码，再上传测试并建立 draft PR #127；未触碰 main、#126 或旧 946。首轮 CI 选测日志 150909280853 显示 Python 各组 16、8、12、28、12、42、6 共 124 项通过，精确 head fd859ea3；新增 test_async_persist 12 项包含临时 Git commit/push、Git-free snapshot、替身 Slurm 丢失提交回复恢复和模型替身失败修复。选测 JSON 首次编辑格式错误，随后 1d4a2e89 修复并解析验证。33fe5dd7 增加账本合法转换与 PASS/审查双门禁，59d7161d 添加反例测试。未执行真实站点、实际模型调用、C++ 全量计算或原始计算结果传输。

## CLOSURE-01/02 · 2026-12-13

06ad2ee 在 89d2641 的 ALE 三次通量制造例上增加弱式舍入顺序对照。Job 1038 离线复核仍 FAIL，未改生产代码或门槛。继续检查阶段位移增量表达及区间质量预算。详见 [诊断记录](../development/CLOSURE_01_02.md)。

## CLOSURE-03/04 · 2026-12-13

Job 1039 在 2e726cf 上复核四个 32 秩功率重放步。缺历史 8 秩逐项证据，保留跨布局 FAIL。独立反推 C4 加速度系数，C20 逐步历史仍有缺口。[范围及误差表](../development/CLOSURE_03_04.md)

## CLOSURE-05/06 · 2026-12-13

89fb413，Job 1040 复核五截面和单步 RCR 端口。静压差误差 2.644% 仍 FAIL，端口功率误差 −1.80e−19。继续审查端部离散残量及含支承、非零边界的全系统预算。[核验记录](../development/CLOSURE_05_06.md)

## CLOSURE-07～12 · 2026-12-13

a764ffb8 的证据冲突检查和四任务账本回归通过。862～865 的分区身份缺失，941 仅复用配置检查。保留 946 UNKNOWN，生产双轮未运行，正式性能未放行。参见[阶段资格审查](../development/FSI_QUAL_12_FINAL.md)。

## CLOSURE-01 追加 · 2026-12-13

86209c4，Job 1041。先对节点历史取差再作时间映射，候选相对高精度偏差约 −1.57e−15，历史 RHS 仍 FAIL。下一步须检查生产 M94、切线、Jv 与重启。补齐阶段审查索引。[候选比较](../development/CLOSURE_01_02.md)

## CLOSURE-01 C++ 材料核 · 2026-12-13

4b07150，Job 1042。生产 FP64 材料核相对参考量方案误差 −1.6784e−13。局部 Jv 对照完成，历史 B80 仍 FAIL。[支撑单元复核](../development/CLOSURE_01_02.md)

## CLOSURE-01 生产候选 · 2026-12-13

84dbf2ee 的 M94 相对参考量经 1043～1051 验证。B79 到 B80 的第二校正 93410 行独立 60 位差降至 −1.81e−14，扩展精度四次全行检查通过，原 FP64 核验两项仍 FAIL。保留历史和限定窗口，未放行整轨迹或性能。[计算记录](../development/CLOSURE_01_02.md)

## CLOSURE-02 区间复核 · 2026-12-13

cc6e5ba9，Job 1052 使用原件重新积分 320 个区间。累计有符号缺陷约 −3.72018e−6，累计绝对缺陷约 6.52079e−6。未批准质量限值。[数据与方法](../development/CLOSURE_02_INTERVALS.md)。另附 [Tet4 阶段梯度草稿](../../website/drafts/tet4-relative-stage-gradients.md)，未发布。

## CLOSURE-05 离散残量 · 2026-12-13

97f8e996，Job 1053。原生数值解的自由动量残量约 1.13e−16，解析插值的端面 PSPG 残量约 3.92e−7。保留静压差 FAIL 和原边界实现。[核验记录](../development/CLOSURE_05_06.md)

PC-II C/D（2026-12-13）新增路径 A 独立 GAMG 回代与 nodal_upper 的身份核验，要求固定主速度、预登记协议和实际 shell。仅结构检查，站点禁筛，未签发资格。

## FSI-09 - 2026-12-14 - Per-object Krylov totals

Read the PETSc object ID and total iterations in existing rank reports.
Difference totals only within one process lifetime and object ID. A shared
Schur velocity KSP includes its other uses. Do not add totals across ranks
or treat Krylov steps as timings. Verify against four successive solves
with changing numeric values in verify_pc_plan.

## FSI · 2026-12-14 · Shared trace audit

At ec4df8c the weak bundle suite passed 9 tests. In job 1277 all 12 current and 8 lagged action records matched the separate owner/trace analysis from 1260 within 1e-12 relative. Direct endpoint comparisons had failed because the solver stores stage values. Shared mesh trace slots refer to velocity.

## 2026-12-15 | Snapshot evidence tools

Recovered 11 files from 5d86e3f at 2babf4b. Ran python -B -X utf8 tests/test_NAME.py for pressure_tube_audit (11), svfsi_convergence (7), svfsi_export (7), svfsi_restart_evidence (16) and womersley_reference (3). All 44 cases passed in the checkout.

## 2026-12-19 | M94 cofactor audit

Compared `b5b9c8c` with `80640a6`. The first six commits are already represented by #126. The forward endpoint check in `1a8b661` and its cancellation test also match #126. Kept the newer FSI solver and verification history. Reintroduced the independent cofactor calculation as an explicit mode while preserving the ALE interface lift. In WSL, `python3 docs/research/data/fsi-qual-01/weak-form/test_verify.py -v` passed four manufactured checks. The eight selected `tests/test_async_fsi_*.py` files covered 67 tests, including two in `python3 -m unittest discover -s tests -p test_async_fsi_spectral.py`. Windows NumPy has 52 explicit mantissa bits, so two extended tests skipped there and the unavailable-mode guard passed. No B80 production capture was rerun.

## 2026-12-23 | FSI-MX | 非精确 Newton 与四场装配

基于 7951cd7 和未提交的 M3～M5。作业 2534 的 58 次计算均为 64 秩，257 万网格 M0N4 的 KSP 总次数首轮从 12781 降至 9058。新批次采用 12 个 afterany 依赖作业。3,360 单元 9 步 RCR 共 50 次，49 次满足严格终步，旧 N6 有 6 个宽松终步。单秩 AIJ 对照明确关闭打包和 SpMM。小算例阻抗倍率为 1，生产保持 0.04 和 0.1。生产结果未审查。

## 2026-12-23 | FSI-MP | 原生 MatNest 与 N9 的配对试验

工作区基于 7951cd7 与上一批未提交文件，均纳入快照。3,360 单元 RCR 九步 1、2、4 秩及混合线程共 36 次，终步均严格通过。单秩 AIJ 关闭打包和 SpMM。双秩 M5N9R5 的六种历史宽度分别调用 3、3、1、1、1、2 次，24 次校正复用真实残差。三种配置与各自关闭开关的基线相比，末步六场最大相对 L2 差 1.475e-14 以内。压力后平滑强制用例触发 159 次，ALE 在此算例保持常量，另用合成 ALE 对角变化验证。局部结果不能推断生产速度。正式试验采用独立 200 步三轮，主方案 M0N9、M3N9 和 M5N9R5，详细开关见网站草稿。

## 2026-12-30 | FSI-W1

保留工作树中同期 GPU 和初场开发。仅将本轮预条件器、MPI 测试、试验脚本及协议叠加到 539d0ce 的 CPU 快照。WSL Release 使用 PETSc 3.23.7。修复结构粗校正与外层 PC 的计时前缀重叠，去除独立诊断继承的未用选项，分开核验私有集总探测行。最终归档复验 19 项脚本用例通过。独占作业以 fsi-w1-539d0ce-1230 的 submit-once/job 和本地交接为准。服务器提交后停止，不自动轮询或重投。

## 2026-12-30 | FSI-P1

在 2636 的 CPU 快照叠加受控改动，保留并隔离并行开发的 GPU 和初场文件。WSL Release、PETSc 3.23.7、3360 单元通道、2 MPI × 2 线程。34 个九步方案、8 个五步筛选、4 个强制刷新和 8 条独立诊断通过。修正本地五步对照的参照路径后直接复核原始输出。独立诊断中 144 次校正的最终真实残差保持一致。10 项 CTest 覆盖 1、2、4 进程及单元路由。解包复核 20 个脚本测试和两份冻结计划。远程批次 fsi-p1-2636-1230，凭据和回执在版本库之外，提交仅一次。

## 2026-12-31 | FSI-P1 归档与分支同步

已复核 CPU 批次 2636、2637 的逐文件校验，记录分网格基准。为新增 COO 路由、Schur 壁面响应、结构 ASM 和初场运动补全增量选测。初场流量积分测试改用 SciPy 的梯形积分接口，原有断言和容差不变。

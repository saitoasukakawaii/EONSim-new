# 官方 pipe_3D 首步 Newton 方程的压力 Schur 回放

## 捕获与重放

在包含 PETSc 3.23.7、Open MPI 和 SuperLU_DIST 的 Release 环境中运行。下列 `src` 是源目录，`build` 是已配置的 Release 构建目录，`case796` 和 `part32` 分别指向 796 的实际算例 YAML 和 32 rank 分区。正式数据目录应在计算节点之间共享。新建子目录由脚本负责。

```bash
cmake -S "$src" -B "$build" -DBUILD_TESTING=ON -DCMAKE_BUILD_TYPE=Release
cmake --build "$build" --target eonsim pipe3d_frozen_schur -j
ctest --test-dir "$build" --output-on-failure -R '^pipe3d_frozen_schur_mpi2$'

tool="$src/scripts/pipe3d_frozen_capture.py"
python3 "$tool" run "$build/eonsim" "$case796" "$part32" "$work/capture" --ranks 32
python3 "$tool" extract "$work/capture" "$work/selected" --step 1 --correction 1
for arm in diagonal nodal; do
    python3 "$tool" replay "$build/pipe3d_frozen_schur" "$work/selected" "$part32" "$work/$arm" "$arm"
done
```

捕获按 core 映射及绑定，记录 Open MPI 绑定报告。原始时间配置保存在 YAML；`-stop_after 1` 使新进程在第一个接受步后退出。启动器使用 `PREONLY/LU/SuperLU_DIST` 和 PETSc 二进制追加 viewer，顺序记录外层 KSP 收到的矩阵、右端和返回的校正。参考直接求解满足的方程按 PETSc 的实际符号写作 $Jx=b$。每个对象都保留原始字节。两个序号 `correction`（步内）及 `ordinal`（流内）从 1 开始。

`capture-start.json` 在 MPI 启动前记录实际输入路径、可执行文件/YAML/逐分区文件 SHA-256、rank 数和 Slurm 作业号。其 SHA-256 经 `-linear_capture_only true -linear_protocol_hash HASH` 送入求解器。原生 pre/post 回调和步报告标识步、尝试及 Newton 校正。此模式只给已装配、未缩放的 PREONLY/LU 附加诊断身份，要求残量门控及 LU 迭代精化关闭。fixture 使用同一二进制和分区重跑带标记和普通的直接求解，逐字节比较三条完整输出流。

成功退出后启动器复查输入并发布 `capture-finish.json`。提取器拒绝 `step_retry=`、不完整线性求解、非正收敛原因、尝试或校正身份冲突，以及对象数与接受记录不符。选出的 `capture.json` 关联三个对象的流内范围、摘要和对应的原始日志行。每臂启动前，规范入口重新读取原始运行和选中对象，并检查传给该进程的 YAML 和分区；退出后再次检查实际输入。每臂的 `arm-receipt.json` 记录完整命令、输入摘要、同一接受序号和产物摘要。带收据的目录通过同文件系统重命名发布。失败的 `.partial` 可供诊断。重跑使用新目录。收据证明数据身份及执行完成，数值通过条件见下文。

## 行号与算子

`physics` 外层对 fluid、solid、mesh 依次做乘法 FieldSplit。流体子系统保留活动的流体速度和压力。界面速度归入结构侧主自由度，界面 ALE 试函数通过位移－速度关系映射到主自由度。双域装配在建立 reduced layout 时去除非活动和本质边界分量。该 FSI 路径向 `NonlinearSystem::solve` 传入空的额外 Dirichlet 行列表。每臂的 `rows-<rank>.csv` 将根行号、叶块紧凑行号及语义键关联。`slots-<rank>.csv` 枚举各 owned 节点的物理槽，0–2 为流速、3 为压力、4–6 为 ALE 位移、7–9 为结构速度；结合区域标记、边界标签和 YAML 可核对消元与共享行。[双域编号](../../src/fem/reduced_layout.cpp) · [FSI 装配](../../src/physics/fsi.cpp)

设约束后流体子系统为 $F=\begin{bmatrix}A&B\\C&D\end{bmatrix}$。数学目标为 $S=D-CA^{-1}B$。PETSc 的隐式 `MatSchurComplement` 对压力向量 $x$ 先算 $t=Bx$，调用配置的速度 KSP 得 $z$，然后返回 $Dx-Cz$。程序直接对真实压力 KSP 的两个 operator 执行 `MatMult`。每个探针保存输入、实际速度响应、隐式动作及显式矩阵动作，文件后缀依次为 `-x.petsc`、`-z.petsc`、`-Sx.petsc`、`-Px.petsc`。`z` 来自该次隐式动作的内部求解。`dense1` 和 `dense2` 在全部压力行上取值，`interface` 仅在标记为界面的压力行取非零值。[PETSc 3.23.7 实现](https://github.com/petsc/petsc/blob/v3.23.7/src/ksp/ksp/utils/schurm/schurm.c)

两臂都显式形成压力预条件矩阵 $P=D-CHB$。diagonal 走 PETSc SELFP，默认 $H=\operatorname{diag}(A)^{-1}$。nodal 使用 EONSim USER 矩阵，把同一实体、域、量、实体类型、模式、空间上的活动速度分量组成 1–3 阶小块，逐块求逆构成 $H$。随后稀疏乘出 $HB$、$C$HB$$，加上压力稳定化块 $D$，保存结果于 `pressure-P.petsc`。该文件是整张稀疏预条件矩阵。[生产组装与分组](../../src/algebra/pc_plan.cpp) · [Schur KSP 的配置](../../src/algebra/schur_solver.cpp)

在本配置的 FULL 因子中，流体校正先求速度预测，用 $C$ 消去其对压力右端的贡献，以压力子 KSP 求校正，再用 $B$ 和速度子求解完成回代。压力 KSP 为 PREONLY 时只施加已配置的压力 PC 一次。回放单独在外层求解结束后执行三次显式压力探针。`tree.txt` 保存运行时 KSPView 与 PETSc 选项。[PETSc FULL 因子实现](https://github.com/petsc/petsc/blob/v3.23.7/src/ksp/pc/impls/fieldsplit/fieldsplit.c)

## 结果判读

用 `subrow` 排序后从真实 $J$ 独立切出四个块。将导出的 $Sx$ 与 $Dx-Cz$ 比较，以检查算子实现。另以直接解得到 $z_*=A^{-1}Bx$，检查 $Az_*-Bx$ 的真残量，再用 $Dx-Cz_*$ 衡量速度求解近似和两种 $P$ 的误差。nodal 的 $H$ 从语义键和原矩阵独立重建。同时比较 $Px$ 以及导出 $P$ 的全部稀疏系数。

`outer-x.petsc` 和原始 $J,b$ 用于独立复算整体残量。比较门槛为 `max(atol,rtol*norm(b))`，并检查 PETSc 收敛原因。`metrics.json` 的 setup 时间包含生产 PC 配置、KSP setup 和块 setup；`outer_pc_apply_seconds` 为 PETSc 单独的外层求解 stage 内 PCApply 事件时间。耗时取 rank 最大值。速度求解计数以实际 KSP 对象去重，位置次序为 main、inner、upper，别名关系见 `velocity_handle_ids`。`outer_velocity_calls` 与 `probe_velocity_calls` 分别记录求解与探针调用。独立报告给出两种近似的算子误差及实际收敛；一次冻结校正的计时只描述这次回放。

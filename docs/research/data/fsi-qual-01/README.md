# QUAL-01 共形弹性界面反力功审计

基线为 `c75fecabdbc7e1d837805652980cbedf74de1af9`。生产补丁 `qual01-signed-interface-power.patch` 仅涉及 `src/physics/fsi.cpp` 和同目录下的 `fsi/power_audit.hpp`。SHA-256 为 `ac892134483699cc600bbebcc83e3d1d2ab08d1bcb4c5b390b5434871d91fb94`。已在指定 main 工作树只读执行 `git apply --check --whitespace=error-all`。

## 启用与取数

在现有 EONSim 命令上加 `-fsi_power_audit_step 13`，只导出绝对步号 13。取值 0 为默认关闭，−1 导出全部接受步。所有 rank 必须设置相同值。实现覆盖共形弹性界面，以及出口权重落在该界面上的功。刚体及 reference projection 在显式启用时给出错误。使用独立输出前缀区分运行，同名前缀的重跑会覆盖对应步文件。

每个选中的接受步、每个 rank 写出 `<历史前缀>_power_step<N>_rank<R>_{terms,sums}.csv`。重启沿用主程序 `_restart<K>` 历史前缀。即使 `output_interval=0`，审计仍可单独使用。文件在 `clock.accept()` 后写，时间、步长和 `evaluation_time` 直接取自当前步。拒绝的尝试丢弃缓冲区。采样会增加分配、序列化及 I/O 耗时，性能计时使用关闭配置。

* `terms` 按本 rank 的生产遍历顺序保存。同一单元/节点的不同分量各有一行。单元用网格全局单元号，出口用约简压力 DoF，节点用网格全局节点号。出口对固体的两个字段留空。对双域单元保留生产循环实际经过的零分量，所以 count 可以大于非零贡献数。空 rank 也发布两侧计数。
* 两侧使用 `assembly.expand_into(solved.values,...)` 得到的阶段速度。流体项为 `fᵢ = −rᶠᵢ vᵢ`，固体项为 `sᵢ = +rˢᵢ vᵢ`。出口行的 `fluid_residual` 为原代码中的 `weight * solved.values[port.local]`。离散反力的测度与方向已经进入残量；重算这些乘积时直接使用所存因子。应力面分、法向和面积的独立验证需要另外的场与网格原件。
* `sums` 中 `local_fp64` 和 `mpi_fp64` 分别来自既有 `local[2/3]` 和同一次四分量 `MPI_Allreduce` 的 `global[2/3]`。`local_compensated` 对导出的带符号 binary64 乘积按原顺序做 Neumaier 补偿求和，`abs_sum` 以同样算法累计乘积绝对值。双精度以 17 位有效数字写出，可往返还原。MPI 结果在每个 rank 重复，取一份即可。

## 独立重算

```sh
python replay_power.py run/solution_power_step13 --history run/solution.csv
```

脚本只用 Python 标准库，从 CSV 重算乘积及符号，并以二进制浮点数的精确有理表示求和。每侧设 `T` 为所有已舍入乘积的精确和，`L` 为各 rank 原有 `local_fp64` 的精确和，`G` 为实际 MPI 返回值。程序给出的 `local_error=L−T` 和 `mpi_error=G−L` 是两种可分开的有符号差额。`compensated_error` 用各 rank 的补偿结果替换 `L`。允许 FMA 的构建中，局部差额可能同时包含乘加融合的影响；保留的原始因子支持单独重放 FMA 或精确乘法。读者可用同一组 `local_fp64` 模拟不同的 MPI 求和树；导出文件记录实际树的结果。

单次运行的生产净功率为 `N=fl(G_s−G_f)`，精确项参考为 `T_s−T_f`。脚本还核对步号、阶段时间和原历史 CSV 的三列。跨运行筛查在相同阶段取 `|N_candidate−N_history|`，按原门槛 `1e−7` 判读。四个官方步的历史/候选数据须分别重跑或取原件。

## 最小回归与本机记录

在应用补丁后，可从交付目录编译单文件回归。

```sh
c++ -std=c++17 -O2 -I"$REPO/src/physics" test_power_audit.cpp -o test_power
./test_power synthetic_power_step13
python replay_power.py synthetic_power_step13
```

合成数据包含正负项、出口项和一个空 rank。它显式模拟 FP64 的 rank 顺序规约。预期 fluid 的 local_error 和 mpi_error 各为 −1，compensated_error 为 0；solid 三者均为 0。生产式净值为 3，精确有符号项净值为 1。

本机回归使用 MSVC C++17 /O2、Windows PETSc 3.25.5 和 Intel MPI，按此提交的模块源表编译。Windows 临时构建适配了 HDF5 宽路径、标量模块的 RSS 查询、MSVC 的 schema 字符串长度及整数 MPI_Comm 的 trace search 名字查找。生产补丁仅含上述两个 FSI 文件。测试 EXE 的 SHA-256 为 `ada66fd0920e55de9a5339a949809202fa3858928ea95a8cc8b8bc910f82a8a8`。本机 MinGW 8.1 的标准库在自身 filesystem 头中编译失败，独立回归使用与生产 TU 一致的 MSVC 完成。

| 小型共形弹性双域，2 步 | 结果 |
|---|---|
| 1 rank，PETSc 内置 LU，关闭 / 只审计步 2 | 15/15 个 CSV、VTU、PVD 逐字节一致。审计只出现在第 2 步。每侧 288 项。 |
| 4 rank，COO、GMRES、无 PC，关闭 / 只审计步 2 | 63/63 个常规输出文件逐字节一致。每侧共 288 项。步 2 的端点为 0.04，评价时间为 0.033333333333333333。生产净值 −3.4694469519536142e−18；精确项净值 −1.6084936202963928e−18。流体 MPI 差额 +6.5052130349130266e−19，固体 MPI 差额为 0。 |
| 4 rank，普通装配，同一小算例 | 两次均完成，开关两次独立求解的历史有末位差异；开启运行的导出值与其自身历史完全一致。 |

`local-regression.zip` 含小算例输入、四 rank 分区、原始 CSV 和日志。解压后可复算 `coo-on/solution_power_step2`。复跑使用各自的新输出路径。

```sh
mpiexec -n 1 eonsim -case input/case.yaml -output on/solution.vtu -pc_factor_mat_solver_type petsc -fsi_power_audit_step 2
mpiexec -n 4 eonsim -case input/case.yaml -partition input/part4 -output coo-on/solution.vtu -fsi_coo -ksp_type gmres -pc_type none -ksp_gmres_restart 160 -ksp_rtol 1e-12 -ksp_atol 1e-15 -fsi_power_audit_step 2
```

正式 PETSc 3.23.7 Release 构建、官方 pipe_3D 的第 13、51、64、80 步归因和性能资格由集成运行验证。

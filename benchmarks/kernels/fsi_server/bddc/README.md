# 结构 BDDC 的独立验证与 FSI 接入

## 适用范围

本地 WSL 单节点，Intel i9-12900K，GCC 15.3、Open MPI 5.0.8、实双精度 PETSc 3.23.7、hypre 2.32、MUMPS，单线程 BLAS。源码基于 `25b72f8`，包括本次工作中的结构 BDDC 与独立刷新改动。实测程序 SHA-256 为

- 独立薄壁结构 `5fd3e2b702a235a276f7eb66efd4628656a21fabdb6cfec433fb056a2a52f776`。
- FSI 联测 `e6d99d18098e4250542364511c168dedc1b378f1594b48c1c43622082389b180`。

这是小规模正确性与候选筛选。表中耗时为一次诊断运行，包含 PETSc 事件统计，不能据此判断服务器上生产 FSI 的速度。所有 BDDC 方案默认关闭。

## 独立装配和判据

`wall.cpp` 使用项目的 Tet4 线弹性动力学切线和一致质量项。长、宽、厚分别为 2、1、0.06 的薄壁分成 16 × 8 × 2 个六面体，每个再剖为 6 个四面体，共 1,536 个单元。左端固支并从两个离散算子中消去。时间步长 0.01，泊松比 0.35，密度 1，基准杨氏模量 1,000。高反差试验将贯通两条纵向带的杨氏模量乘以 10⁴。该基准用厚度方向的细长单元考察几何各向异性，材料本身是各向同性的。

8 个 MPI 秩各自只组装分配给该子域的单元。通过实际单元连通关系构造重叠局部编号和 MATIS 映射，另走独立 AIJ 加和路径形成全局参考矩阵。各子域有 180 至 225 个局部自由度，全局 1,296 个，其中界面 360 个。按 Frobenius 范数归一化的重装配差最大 2.18×10⁻¹⁶，阈值 10⁻¹²。六个刚体候选附为近零空间。局部质量项和正定材料保证本例的局部块正定。

对每个配置连续求解三个不同的制造右端，使用同一矩阵和预条件器。右预条件 FGMRES 的 Restart 为 90。每次用独立组装的原始 AIJ 重新计算真残差，要求相对范数不超过 10⁻⁹，且 PETSc 收敛原因为正。物理解误差另外以已知解为参考检查。三次右端试验没有时间推进。

| 算法 | 均匀总迭代 | 均匀建立 / 求解 ms | 高反差总迭代 | 高反差建立 / 求解 ms | 高反差单秩峰值 MiB |
| --- | ---: | ---: | ---: | ---: | ---: |
| B0 PETSc ASM，重叠 1，ICC(3) | 59 | 2.20 / 3.21 | 362 | 2.14 / 22.31 | 35.1 |
| B1 两级 BDDC | 24 | 6.25 / 5.59 | 111 | 6.68 / 34.75 | 37.5 |
| B2 自适应 Deluxe，阈值 10 | 21 | 11.23 / 8.70 | 33 | 12.62 / 14.19 | 41.1 |
| B3 三层 BDDC | 36 | 1544.98 / 14.25 | 114 | 1515.30 / 26.91 | 39.3 |
| B4 递归四层 BDDC | 33 | 1843.98 / 10.08 | 114 | 1808.60 / 50.60 | 39.9 |
| B5 BDDC 与 GAMG 粗解 | 30 | 10.31 / 9.40 | 拒绝 | — | — |
| B6 BDDC 与 BoomerAMG 粗解 | 33 | 6.52 / 7.02 | 拒绝 | — | — |
| B7 自适应 BDDC 与 BoomerAMG 粗解 | 32 | 12.68 / 13.27 | 677 | 11.84 / 267.34 | 42.4 |
| B8 局部 ICC(1) 与 BoomerAMG 粗解 | 497 | 6.04 / 74.75 | 拒绝 | — | — |

B1 的第一级粗问题为 75 维，AIJ 存储 2,887 个非零元。B2 均匀材料仍为 75 维，高反差为 99 维，存储 4,987 个非零元。这是粗问题总维数，维数净增不等于新选特征向量的直接计数。B2 高反差下 PETSc 的 PCBDDCAdap 事件耗时约 0.744 ms，粗求解 PCBDDCCoaS 累计约 1.952 ms。两者各自嵌于建立和求解时间中。B3 粗维度依次 75、1，B4 为 75、5、1。均按 PCView 实际层数验收。B5 至 B8 以 AMG 近似求解粗问题，属于不精确 BDDC。B3 和 B4 递归调用 BDDC。不同层嵌套时间不得相加。MATIS 粗矩阵的非零元统计可包含重叠局部项。

均匀材料的 B0 最快。高反差时 B2 的三次求解累计 14.19 ms，较 B0 的 22.31 ms 更低，但连同建立开销仍为 26.81 ms，高于 B0 的 24.45 ms。B2 的最大相对解差为 5.54×10⁻⁷，B0 为 7.80×10⁻⁶。高反差下 B5 和 B6 的原始相对残差分别达到 4.00×10⁻⁹、1.54×10⁻⁹，虽报告 Krylov 收敛仍被拒绝。B8 第一个载荷在 500 次上限时相对真残差 2.45×10⁻⁵。失败配置不参加耗时排名。独立程序的 B0 使用原生 PETSc ICC，不能代替生产版 eon_icc 的基准测量。

## 完整 FSI 接入

`-pc_plan_solid_modes bddc` 仅用于物理场分裂的结构叶节点，依赖 `-fsi_coo true`、右预条件灵活 Krylov、PREONLY 和 SHELL。启用前去掉旧结构 ASM、子求解器和冻结内层选项。保留原始全局切线、牛顿准则和线性验收。B1.opts 与 B2.opts 是可叠加的结构配置。前缀 `-fieldsplit_solid_inner_pc_bddc_*` 作用于内部 PETSc PCBDDC。结构模式与配置在进程间检查一致性。自适应阈值应为大于 1 的有限数，同时启用 Deluxe 和支持 Schur 提取的分解库。B2 使用 MUMPS，阈值 10，每个连通分量至少选择 1 条约束。

数值建立时，将根切线在 MPI 汇总之前的本地 COO 项按两个下标投影到结构自由度。该路径保留界面别名、试探与检验权重、时间系数、材料和质量项。局部到全局映射用 PetscSF 查询远程编号。对强制行，将单位对角按子域重数分摊。每代先将原始 MATIS 重新组装并逐项与当前结构块比较，相对 Frobenius 差大于 10⁻¹¹ 时拒绝。只有在重装配核验后，才为预条件器消去约束列并取局部对称部分。优先使用 MUMPS 惯性计数认证正定性。不可用或未认证时，用严格对角占优修正并二次检查。额外存储只供所选算法使用。初次映射后释放完整索引副本。分解随结构子块刷新，保留代只调用缓存。单个活动子域明确报告 Jacobi 回退。

`solid_bddc` 行记录实际方法、活动子域数、代数编号、重装配差、SPD 代理相对原始算子的变化、最大对角修正和最大秩建立耗时。代理误差和原始切线残差分开统计。该模式仅改变结构预条件作用，不替换压力参考响应中的完整结构求解。

联测使用 `cases/fsi/domains/case.yaml`，每个秩数推进 5 步、10 次线性修正、零拒步。1 秩验证单子域回退，2 秩标准 BDDC 保留一代。4、8 秩同时测试自适应 BDDC、结构周期 2、压力周期 3、ALE 周期 4、压力最大年龄 6、增量秩 2，均观察到结构建立 5 次、压力增量更新 2 次、压力完整刷新 1 次、ALE 独立刷新 2 次。最大重装配差 7.42×10⁻¹⁷，最大 SPD 代理相对偏差 5.36×10⁻⁶。另以 2 秩验证关闭 COO、冲突的 ASM 配置和非法自适应阈值均被拒绝。

## 复现

在已激活项目锁定的 PETSc 环境中，以下命令使用新的工作目录。若使用已构建库，先确认当前源码和对象一致。

```bash
d=benchmarks/kernels/fsi_server/bddc
work=build/wall-bddc
cmake -S . -B "$work" -G Ninja -DBUILD_TESTING=OFF -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE='-O3 -DNDEBUG -mavx2 -mprefer-vector-width=256 -ffp-contract=off' \
  -DCMAKE_PREFIX_PATH="$CONDA_PREFIX" -DEONSIM_PETSC_ROOT="$CONDA_PREFIX" \
  -DEONSIM_BLAS_LAPACK_PROVIDER=OPENBLAS
cmake --build "$work" --target eonsim -j6
mpicxx -O3 -DNDEBUG -std=c++17 -Wall -Wextra -Iinclude "$d/wall.cpp" \
  "$work/libeonsim_core.a" $(pkg-config --libs --cflags PETSc) -o "$work/wall"
python3 "$d/sweep.py" "$work/wall" "$work/uniform" --ranks 8
python3 "$d/sweep.py" "$work/wall" "$work/stiff" --ranks 8 --contrast 10000
for n in 1 2 4 8; do
  python3 "$d/smoke.py" "$work/eonsim" "$work/fsi$n" --ranks "$n"
done
```

`sweep.py` 在任一候选未通过时返回非零值，先写出每项的日志、事件、统计和失败状态。高反差组本次有 3 项拒绝。独立测试用 `-pc_view` 检查实际层级，用 `-log_view` 记录各层事件。`PCBDDCAdap` 包括自适应选择相关工作，不能视为独立广义特征求解器净耗时。单秩峰值为各秩 PETSc 进程最大 RSS 的最大值。未测各层单独分配量和逐次纯通信等待。

## 故障记录与边界

- 最早的 2 秩联测使用 10⁻¹² 的绝对线性阈值，微小右端已被零修正满足，随后牛顿线搜索失败。小算例统一收紧到 10⁻¹⁸，未改变生产算例阈值。
- 旧对象和新工作区布局混用时，GDB 定位到首次 SNESGetKSP 调用异常。更新归档解压时间后重新构建 114 项目标，核验程序哈希并重新运行。
- 8 秩极小分区试验遇到子域 MUMPS INFOG(1)=-8。GDB 发现其他进程等待子 Schur 汇总。B2 显式设置子 Schur 分解的 ICNTL(14) 为 300 后本次通过。某些秩无内部消元时该选项可能报告未消费，8 秩测试中秩 0 有该提示。没有改变安装的 PETSc、hypre 或 MUMPS。测试脚本只允许这一条局部工作区选项出现未消费提示，并明确输出。
- 上述离散及小规模收敛证据不能证明大网格生产优势。仍需检查跨步保留、子域碎片、内存峰值和不同布局的分解稳健性。

## 算法资料

PETSc 的 MATIS、局部约束和自适应配置见 [PCBDDC 官方文档](https://petsc.org/release/manualpages/PC/PCBDDC/) 和 [3.23.7 实现](https://github.com/petsc/petsc/blob/v3.23.7/src/ksp/pc/impls/bddc/bddc.c)。递归层与自适应约束的区分参考 [Adaptive-Multilevel BDDC and its parallel implementation](https://arxiv.org/abs/1301.0191) 和 [多级 Deluxe 方法](https://doi.org/10.1137/16M1080653)。论文包含其他方程类型，本文的具体数值均来自本次实测。

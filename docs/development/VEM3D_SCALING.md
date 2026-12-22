# 三维 VEM 摩擦碰撞的 MPI 扩展测试

## 测的是什么

[双块基准](../../benchmarks/vem3d/blocks.hpp)在每个进程本地生成所需的几何、节点、候选和矩阵图。随后调用与 `eonsim-vem3d` 相同的 `vem3d::solve`。计时包括规则网格生成、投影预计算、接触搜索与反力同步、非线性装配、线性求解、收敛步应力和能量计算。普通 YAML 的根进程读取、候选包围盒预处理、分发和 VTK 输出不在基准内。普通输入与该基准的分区策略也不同，测试结果不能直接推算任意网格的端到端性能。

- 两个三维 Neo-Hookean 块各有 `nx × ny × nz` 个单位六面体，水平错开 (0.25, 0.39) m，初始间隙 0.00005 m。上块速度为 (0.10, 0, −0.2) m/s。E = 10,000 Pa，ν = 0.25，密度 1 kg/m³。法、切向刚度分别为 40,000 和 20,000 N/m³，摩擦系数 0.25。每个投影在下块内的从节点权重取 1 m²，按已知几何建立一对一候选，未覆盖的外沿不参加接触。
- 每个进程按 (x, y, z, 体号) 顺序分到连续的单元。相同水平位置的两块尽量分给同一进程。单元数和接触点数各相差至多 1，边界节点使行数可能不等。JSON 记录每个进程拥有的最少、最多节点数，最多候选数、共享副本数和参与接触的进程数。
- 时间步为 0.0006 s，采用隐式 Newmark 和 Newton 法。用 GMRES + Jacobi，KSP 相对、绝对容差分别为 10⁻¹⁰、10⁻¹⁴。该惯性占优问题不代表大时间步或近不可压缩静力的迭代难度。
- [驱动](../../tests/verify_vem3d_scaling.cpp)核对实际步数、网格总量、非空单元分区、质量、动量变化、末态接触力平衡、正 J、迭代次数和摩擦耗散。[计时脚本](../../benchmarks/vem3d/scaling.py)再比较同网格下的应变能、动能、耗散、最小 J 和力，使用相对容差 2 × 10⁻⁸、绝对容差 10⁻¹⁰。按 `MPI_COMM_TYPE_SHARED` 分组复核节点数和每节点进程数。

## 单节点结果

源码 `b4830751ec2717ef04cf76f5846c0be6ae943e5b`，Release，Linux x86-64，GCC 15.3.0、PETSc 3.23.7、Open MPI 5.0.8、OpenBLAS。云主机可见 5 个逻辑 CPU，cgroup 配额为 4 核，内存上限 16 GiB。每进程绑定一核，BLAS、OpenMP 线程数均为 1。只有一个共享内存域。没有独占物理节点或跨节点网络测试。

取同步后各进程从建网开始至求解结束的最大用时 `total_s`。重复测试按进程数交替正序、逆序，列出中位数和范围。`wall_s` 另含进程启动和退出。内存为 Linux 进程峰值 RSS 在各进程和重复间的最大值。强扩展用固定网格，加速比为 T₀/Tₚ，效率再乘 p₀/p。弱扩展按 p/p₀ 增加 x 方向单元数，每进程 5,760 个单元、240 个从节点，效率为 T₀/Tₚ。边界导致每进程自由度略有变化。

| 模式 | 进程 | 总自由度 | 单进程最多接触点 | 秒 | 最短至最长 (s) | 加速比 | 效率 | 最高 RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 固定网格 | 1 | 48,750 | 576 | 3.87 | 3.43–6.24 | 1.00 | 100.0% | 125 |
| 固定网格 | 2 | 48,750 | 288 | 4.81 | 3.36–4.99 | 0.81 | 40.3% | 89 |
| 固定网格 | 4 | 48,750 | 144 | 9.96 | 7.05–14.55 | 0.39 | 9.7% | 69 |
| 弱扩展 | 1 | 21,450 | 240 | 1.98 | 1.62–2.06 | — | 100.0% | 73 |
| 弱扩展 | 2 | 40,950 | 240 | 3.78 | 3.31–9.01 | — | 52.5% | 81 |
| 弱扩展 | 4 | 79,950 | 240 | 7.07 | 5.82–15.44 | — | 28.0% | 84 |
| 百万自由度 | 1 | 1,039,350 | 4,096 | 70.97 | 单次 | 1.00 | 100.0% | 2089 |
| 百万自由度 | 2 | 1,039,350 | 2,048 | 69.20 | 单次 | 1.03 | 51.3% | 1139 |
| 百万自由度 | 4 | 1,039,350 | 1,024 | 111.62 | 单次 | 0.64 | 15.9% | 648 |

前两组各跑 4 步，每个配置重复 3 次。百万自由度组含 327,680 个单元、4,096 个从节点，每个配置仅跑一次 3 步，不能由单次测量给出置信区间。三组原始数据均含命令和每轮结果，分别见[强扩展](../research/data/vem3d-contact-01/strong.json)、[弱扩展](../research/data/vem3d-contact-01/weak.json)和[百万自由度](../research/data/vem3d-contact-01/million.json)。

百万自由度组从单进程的 70.97 s 变为 4 进程的 111.62 s，加速比 0.64，效率 15.9%。4 进程各处理 1,024 个接触点，累计 6 次 Newton 迭代和 30 次 Krylov 迭代。末态两侧接触合力向量和的模为 3.12e-13 N，动量变化量的模为 3.98e-14 N·s。小网格的 4 进程比单进程慢，弱扩展效率为 28.0%。重复间波动很大，不能据此推算多节点效率。

### 分区对照和开销

开发阶段曾按体号、z、y、x 顺序均分，4 进程时全部 4,096 个接触点落在一个进程。该次[探索性计时](../research/data/vem3d-contact-01/by-body-million.json)的单进程和 4 进程分别用 71.62 和 61.93 s。表中的侧向划分消除了接触点数失衡，但单次结果更慢。两轮执行时段不同，原型计数项也少于最终版本，没有足够证据将差异归因于分区方式或证明加速。

另对小网格单独开启 PETSc 事件计时。4 进程总计 9.89 s，其中 8 次 `SNESJacobianEval` 的进程最大累计时间为 3.96 s，8 次 `MatAssemblyBegin` 为 1.30 s，8 次 `KSPSolve` 为 1.18 s。矩阵装配开始阶段占 PETSc 记录的消息字节数约 83%。事件可能嵌套，时间不可相加，消息字节占比也不等于等待时间占比。这组数据支持优先检查雅可比组装和非本地行累加，无法单独解释百万自由度组的耗时变化。

## 本地复现

按[手册](VEM3D.md)构建 Release 测试目标，在仓库根目录执行。以下使用 Open MPI，先确认分配给作业的物理核心数至少为 4。

```bash
export VEM_BUILD_DIR="${VEM_BUILD_DIR:-$PWD/build/release}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset OMPI_MCA_rmaps_base_oversubscribe PRTE_MCA_rmaps_default_mapping_policy
args=(--executable "$VEM_BUILD_DIR/verify_vem3d_scaling" --mpiexec "$(command -v mpiexec)" --bind-cores --ranks 1 2 4)
python3 -B benchmarks/vem3d/scaling.py "${args[@]}" --mode strong --shape 24 24 12 --steps 4 --repeat 3 --output strong.json
python3 -B benchmarks/vem3d/scaling.py "${args[@]}" --mode weak --shape 10 24 12 --steps 4 --repeat 3 --output weak.json
python3 -B benchmarks/vem3d/scaling.py "${args[@]}" --mode strong --shape 64 64 40 --steps 3 --repeat 1 --output million.json
mpiexec -n 4 --map-by core --bind-to core "$VEM_BUILD_DIR/verify_vem3d_scaling" \
  -nx 24 -ny 24 -nz 12 -steps 4 -ksp_type gmres -pc_type jacobi \
  -ksp_rtol 1e-10 -ksp_atol 1e-14 -log_view :petsc-summary.log
```

## 多节点测试入口（未实测）

[Slurm 脚本](../../benchmarks/vem3d/scale.slurm)要求共享文件系统、站点 PETSc 和兼容 `srun --mpi=pmix` 的 MPI 环境。使用站点互连配置。勿沿用本地只启用共享内存和 TCP 的 MPI 传输设置。按实际分区设置账户、时间和每节点物理核心数。以下示例申请 4 个节点，每节点 32 个进程，强、弱扩展都测 32、64、128 个进程，起点 p₀ 为 32。提交命令会占用集群配额。

```bash
export VEM3D_EXE="$PWD/build/release/verify_vem3d_scaling"
export VEM3D_NX=128 VEM3D_NY=64 VEM3D_NZ=32
export VEM3D_STEPS=6 VEM3D_REPEATS=3 VEM3D_TIMEOUT=1800
sbatch --exclusive --hint=nomultithread --nodes=4 --ntasks-per-node=32 \
       --cpus-per-task=1 --time=02:00:00 benchmarks/vem3d/scale.slurm
```

弱扩展的 `VEM3D_NX` 表示每节点的 x 单元数，强扩展固定使用该值乘以分配节点总数。输出目录 `vem3d-scaling-作业号` 包含版本、可执行文件校验和、分配信息、逐次日志和 JSON 汇总。对照主机清单、实际进程布局、迭代数和守恒量，再解释性能曲线。日志中含站点和作业信息，公开前需按站点要求处理。

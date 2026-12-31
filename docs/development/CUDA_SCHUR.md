# 单体 FSI 和流体的 CUDA Schur 预条件

`-eon_gpu_schur` 把右预条件 FGMRES 中反复调用的 Schur 分块运算放到 GPU 上。它沿用 PETSc 在本次 Jacobian 上建立的分场、压力层次和局部因子。CPU 负责数值设置、MPI 暂存、外层小规模 QR、原方程复核及时间步验收。运行时需显式启用，CPU 默认值和 `-eon_gpu` 原有的主机预条件路径都保留。

## 快速运行

先按 [CUDA 构建说明](CUDA_COMPUTE.md) 构建 `release-cuda`。在同一个已激活的 PETSc 3.23.7 实双精度环境中，从仓库根目录运行。

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
exe=build/release-cuda/eonsim
mkdir -p build/schur-demo
"$exe" -case cases/fsi/elastic.yaml -output build/schur-demo/elastic.vtu \
  -stop_after 2 -fsi_coo -fsi_gpu_assembly -eon_gpu -eon_gpu_report \
  -schur_pc -schur_local_ilu -schur_fsi_sweep -eon_gpu_schur -eon_gpu_schur_check \
  -log_format kv -linear_report -nonlinear_true_residual
```

- `-eon_gpu` 启用设备 Krylov 和 AIJ 乘法。保留 `-schur_pc` 配方、去掉 `-eon_gpu_schur` 及 `-eon_gpu_schur_check` 即可对照主机 Schur。
- `-fsi_gpu_assembly` 只控制流体 Tet4 体积分，可以独立关闭。`-fsi_coo` 选择主机的全局矩阵插入方式。
- `-eon_gpu_sell` 改用 [SELL-C-σ 布局](CUDA_SELL.md)，包括主算子、两个矩形耦合块、GAMG 的非粗层矩阵和转移。三角因子沿用 PETSc 数值。默认设备稀疏乘法为 CSR。
- `-eon_gpu_schur_check` 用一个确定的稠密右端，在每次线性求解前额外调用一次 PETSc `PCApply` 和一次 CUDA Schur。输出整体相对二范数误差以及四个分场的无穷范数误差。参考范数为零时使用绝对误差。任一结果非有限或超过 `1e-8` 都会报错。性能测试关闭此开关。
- 单独求解单体流体时可以用 `cases/fluid/transient.yaml`，删掉 `-schur_fsi_sweep` 和两个 `-fsi_` 开关。分区准备只用 `-prepare` 和 `-parts`，实际多进程求解再加 GPU 开关。
- 单轴刚体 FSI 可用 `cases/fsi/rigid.yaml`。删掉仅适用于弹性结构的 `-schur_fsi_sweep`。刚体的一个全局运动自由度沿用 Jacobi，只在其所有者上施加。
- 设备选择、构建依赖和一般参数限制见 [CUDA 计算路径](CUDA_COMPUTE.md)。CPU 构建、缺少前置参数、不兼容的子求解器覆盖或滞后预条件配置均会报错。

## 每次预条件做什么

设流体的速度与压力子系统为
\[
J_f=\begin{bmatrix} A&B\\ C&D\end{bmatrix},
\quad
S=D-CA^{-1}B,\qquad
\widehat S=D-C\,\operatorname{diag}(A)^{-1}B.
\]

这里的块由物理场索引定义。MPIAIJ 在进程内按列所有权拆成的两部分分别服务于各块矩阵乘法。主机根据 SELFP 构造压力预条件矩阵 \(\widehat S\)，由 GAMG 建立层次。右端分量记为 \(f,g\)，速度块近似解算记为 \(M_u\)。设备执行 FULL 分解的顺序为

\[
u_*=M_u(f),\qquad
p = \operatorname{Vcycle}_{\widehat S}(g-Cu_*),\qquad
u = M_u(f-Bp).
\]

对于弹性 FSI，先把流体修正写入 \(z\)，再依次更新 ALE 网格与结构。每步只计算对应行 \((r-Jz)_i\)。结构残差使用已经修正的流体与网格解。单体外层算子始终为完整 Jacobian。强约束和界面自由度继承原分场映射，不凭节点顺序重新推断场编号。

### 局部因子和多重网格

- `-schur_local_ilu` 使用 PETSc 原生 SeqAIJ ILU(0)。单进程直接使用局部因子，多进程使用块 Jacobi。弹性 FSI 另加 `-schur_fsi_sweep` 时，结构块使用一层重叠的限制型加性 Schwarz。设备先扩充右端，再在本地求解，只把自有行写回结果。
- 对每个完整三行组，检查相同的有序列模式和完整的 \(3 \times 3\) 对角块。通过时构建前、回代依赖层，每个 warp 计算三行，用协作网格同步保证依赖。分量约束破坏行组或设备不支持协作启动时使用 cuSPARSE SpSV。在两条分支上都使用相同的标量因子。图不变时保留调度，数值每次刷新。
- 压力块始终使用 GAMG。省略 `-schur_local_ilu` 和 `-schur_fsi_sweep` 时，速度、网格和结构也使用 GAMG。每个非粗层使用两步第一类 Chebyshev 与 Jacobi。设备读取本次 PETSc 层次的谱估计，限制使用预构造的 \(P^T\)，延拓使用 \(P\)。粗层按原配方执行右 Jacobi 的 GMRES(30)，相对容差 `1e-10`，最多 200 次。
- 设备粗解限制为 1 到 128 行。粗层在多个 rank 上分布时，设置时仅汇集这个有界矩阵，应用时仅汇集和散发粗层向量。细层和主算子始终按分区计算。MPI 通过主机暂存交换边界数据，可在没有 CUDA-aware MPI 的环境中运行。
- 单进程首次应用完成后捕获固定的设备计算，用 CUDA Graph 在当前数值设置内重放。更新 Jacobian 后重建图实例。MPI 模式保留显式通信顺序。
- 复用插值时，GAMG 的初始谱界可能早于当前矩阵。设备优先读取 Chebyshev 已经完成的当次 GMRES 谱估计。没有运行该估计时才取 GAMG 对应层给出的值。

## 读报告

在 `-log_format kv -eon_gpu_report -linear_report` 下检查以下量。

| 输出 | 核对内容 |
|---|---|
| `gpu_solve` | `pc=fieldsplit pc_path=schur`、正原因码、`pc_calls=iterations`、`host_pc_bytes=0`。使用主机 Schur 时单进程 FP64 往返为 `16 × rows × pc_calls` 字节 |
| `gpu_schur` | `flow=full pressure=selfp_gamg`、`vector_pc`、四个分场行数、压力层数 `levels` 及粗层行数 `coarse_rows` |
| `*_levels`、`*_mg_levels`、`factor_analyses` | 三行组前代依赖层数、向量块 GAMG 层数以及本次重建的局部因子分析数。SpSV 不使用三行组调度 |
| `setup_h2d_bytes`、`apply_h2d_bytes`、`apply_d2h_bytes` | 设置时上传量和应用期间方向字节数。单进程两项应用传输量均为零。多进程两者之和等于 Schur 的 `halo_bytes`。Krylov 另有基向量归约、主算子 halo 和解向量等传输 |
| `setup_s`、`apply_s` | 设备预条件准备的主机计时、应用期间同一 CUDA 流的事件累计时间。准备不包括 PETSc 之前构造因子与层次的全部耗时。应用包括流上等待、通信间隙及首次建图可能产生的空隙 |
| `calls`、`graph_replays` | 设备应用总数和图重放数。启用独立对照时 `calls` 比迭代调用多 1，探针主机调用不算作迭代期 `host_pc_bytes` |
| `buffer_bytes` | 只计显式设备缓冲容量。`gpu_solve` 已包含 `gpu_schur`，勿重复相加。CUDA 上下文、库内部存储和页锁定主机内存另计 |
| `linear_residual`、`solver_report`、`fsi_step` | 各次原方程残差、Jacobian 和接收步历史、流固几何、体力与功率平衡。以实际验收为准 |

## 大网格实验

使用同一工作区的 CPU Release 构建和 CUDA Release 构建。以下各组均为单进程，BLAS 和 OpenMP 线程数固定为 1。为每次实验选择新目录。`--keep-fields` 保留二进制输出，便于事后复核。百万自由度或多步实验会占用数 GB 磁盘。

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
common=(--cpu build/release/eonsim --gpu build/release-cuda/eonsim
        --schur --include-cpu-assembly --rounds 4 --restart 100 --max-it 1100 --keep-fields)
python3 benchmarks/solvers/benchmark_gpu_fsi.py "${common[@]}" \
  --work build/bench-schur-444 --steps 2 --wall-layers 2 --sectors 64 --radial 12 --axial 80
python3 benchmarks/solvers/benchmark_gpu_fsi.py "${common[@]}" \
  --work build/bench-schur-1028 --steps 2 --wall-layers 2 --sectors 80 --radial 16 --axial 112
python3 benchmarks/solvers/benchmark_gpu_fsi.py "${common[@]}" \
  --work build/bench-schur-bend --steps 20 --curved --sectors 48 --radial 8 --axial 48
```

[驱动程序](../../benchmarks/solvers/benchmark_gpu_fsi.py) 轮换执行顺序，四轮中每种配置各排一次第一。所有配置均使用双精度、FGMRES(100)、两遍经典 Gram–Schmidt、相同迭代上限和同一组残差条件。

| 配置 | 流体体积分 | 线性迭代 | Schur 应用 |
|---|---|---|---|
| `cpu` | CPU | CPU | PETSc |
| `host_pc` | CUDA | CUDA | PETSc |
| `device_pc` | CUDA | CUDA | CUDA |
| `device_pc_cpu_assembly` | CPU | CUDA | CUDA |

第二、三组只差 `-eon_gpu_schur`，用于衡量迁移预条件的收益。第三、四组只差 `-fsi_gpu_assembly`，用于衡量设备体积分的收益。省略 `--include-cpu-assembly` 可仅测试前三组。

程序在每次进程启动前开始计时，退出后停止。整次时间含网格读取、设备初始化、装配、求解、输出和资源释放。Linux 峰值 RSS 来自各子进程的 `wait4`。每轮结束后在计时外[逐个比较原始二进制 VTU 数组和 CSV 历程](../../benchmarks/solvers/benchmark_gpu_fsi_fields.py)，流体、固体及两域边界的每步和最终输出都参与。网格连接、标签、所有权与编号必须完全相同，坐标和各物理场逐项容许绝对差 `2e-9`。压力出口固定了参考值，比较时没有平移压力。相对二范数按节点分量计算，参考数组全零时只记录绝对误差。

每次线性求解都要满足 \(\lVert b-Jx\rVert_2\le\max(10^{-13},10^{-9}\lVert b\rVert_2)\)。直管步长为 `0.002`，弯管步长为 `0.01`，不接受缩步。端点流体和固体最小 Jacobian 必须为正。阶段质量、体力与功率平衡绝对值均须小于 `1e-9`。流体力与 CPU 的绝对差不超过 `2e-9`。几何体积割线变化率对应的质量差单独报告，时间处于不同位置，不能用它代替阶段质量平衡。

[75° 弯管](../../cases/fsi/generate_curved.py)包含一层弹性管壁、弹簧阻尼支撑以及三元 Windkessel 出口。20 步覆盖从静止起动的一个驱动周期，含前四步的入口渐增段。除了比较两域及边界上所有场，还使用出口三角面独立积分核对通量、施加压力与压力功率，并检验电路在同一积分阶段的两个残差

\[
P-P_c-R_p Q,\qquad C\dot{P}_c + (P_c-P_d)/R_d-Q .
\]

两项均要求绝对值小于 `1e-9`。这里的 \(P\) 是模型施加的压力，出口面数值压强的面积均值单独比较。支撑耗散要求非负。

`summary.json` 的 `comparison` 给出整次运行时间范围、峰值主机 RSS、最大误差和各基线到 GPU Schur 的速度比。速度比使用基线中位时间除以 `device_pc` 中位时间。`sha256` 记录输入及程序摘要。`rounds` 保留每次执行的先后顺序及原始读数。

## 实现与检查入口

[设备 Schur](../../src/algebra/linear/gpu_schur.cpp)使用 PETSc 3.23.7 的 MG 内部结构和原生因子的特定存储布局。与该版本匹配的头文件和库是复核条件。更换 PETSc 或 CUDA 后应重新跑设备数值检查。[CUDA 核](../../src/algebra/linear/gpu_schur.cu)、[GPU Krylov](../../src/algebra/linear/gpu_krylov.cpp)、[主机 Schur 方案](../../src/algebra/schur_solver.cpp)和[回归测试](../../tests/verify_gpu_schur.py)提供对应实现。

```bash
ctest --test-dir build/release-cuda -V -R '^gpu_(solver|schur)_contract$'
python3 tests/verify_gpu_schur.py --cuda --extended --executable build/release-cuda/eonsim \
  --mpiexec mpiexec --work build/release-cuda/schur-extended
```

CPU 构建的同名测试只验证显式 GPU 请求的拒绝行为。需要 CUDA 构建与可见 GPU 才能验证数值路径。

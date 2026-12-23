# AMG 混合平滑与逐层诊断

这里的程序只生成实验配置、执行独立探针和构建单独的计时程序。主程序默认值不变。生产轮使用未插桩的 Release 程序，保留非线性验收、FGMRES 真残差和物理输出。诊断轮和生产轮分开统计。

## 生成配置

从仓库根目录执行。参数依次为网格、替换的子块和方案。使用完整的 `--profile`，避免仅叠加选项时残留另一个 PC 的设置。生成文件已经合并两列原始配置与 #214 的相应 drift 配置。

```bash
d=benchmarks/kernels/fsi_server
m=$d/multigrid
python3 -B "$m/profiles.py" 257 ale restrict --overlap 1 > build/ale-ras.opts
python3 "$d/run.py" 257 "$EXE" build/257/metric.json build/257/parts128 build/run-ale-ras \
  --profile build/ale-ras.opts --steps 5 --ranks 128 --overlap 1 --reuse 480 \
  --history 4 --retain --block-trace
python3 -B "$m/profiles.py" 34 pressure ilu0 > build/pressure-ilu.opts
python3 "$d/run.py" 34 "$EXE" build/34/metric.json build/34/parts64 build/run-pressure-ilu \
  --profile build/pressure-ilu.opts --steps 20 --ranks 64 --overlap 2 --reuse 12 \
  --history 4 --retain --block-trace
```

生成器的 overlap 控制 HMG 层内 ASM 重叠，允许 0、1、2，默认 1。启动器的 overlap 仅控制原有结构 ASM。若将整个 solid 换成 AMG，启动时省略后者。所有进程共用相同参数。每次使用新输出目录，核对运行日志的 PC 实际类型、选项剩余、失败码和最终残差。对失败方案保留日志，在新一轮切回 base。不要在同一时间步内静默更换算法。

| 方案名 | 含义 |
| --- | --- |
| base | 原样合并两份基线，34 万 ALE 保留 ASM，257 万 ALE 保留四层上限和双向 L1 平滑 |
| boomer | 直接 BoomerAMG。ALE 与结构使用三分量 PMIS，压力使用标量设置 |
| schwarz1、schwarz2、schwarz3 | A1 至 A3，最细的 1、2、3 层用 hypre 类型 6 的 Schwarz。四层且仅含三个非粗层时，A4 与 A3 相同。必须先确认实际层数 |
| node | A5。三分量最细层，每节点一块，零重叠。要求每个进程完整持有连续的三分量节点。只传 nodal_relaxation 的整数 1，避免布尔与整数解析冲突 |
| basic | A6。HMG 各非粗层使用 PETSc ASM basic 及 ILU(0) |
| restrict | A7。HMG 各非粗层使用 RAS 及 ILU(0) |
| multiplicative | A8。每秩两个局部子域乘法组合，跨秩限制加法交换。仅在各层均能有效分块时使用 |
| icc0、icc1 | HMG 的 RAS 局部因子替换为 ICC(0)、ICC(1)，只用于适于 ICC 的向量算子 |
| hmg-fine、hmg-jacobi | 前者只在最细层使用 RAS，其余非粗层用 Jacobi。后者全部非粗层用 Jacobi |
| hmg-fresh | HMG 关闭插值复用，与 restrict 对照 |
| hmg-lu | HMG 粗层改用 MUMPS 直接解，需要相应依赖 |
| ilu0、hmis、gaussian、agg2、sweeps2、p3 | 分别单独测试最细层 ILU(0)、HMIS、粗层高斯消元、两层激进粗化、上下各两扫、插值每行至多 3 项 |

A6 至 A8 通过 [PCHMG](https://petsc.org/release/manualpages/PC/PCHMG/) 的 hypre 内层构造插值，使用 PETSc 多重网格和 [PCASM](https://petsc.org/release/manualpages/PC/PCASM/) 平滑。默认复用插值，固定一步 Richardson 平滑，粗层两次 Jacobi。和原生 BoomerAMG 比较时，层次生命周期、平滑及粗解均有差别。可用 hmg-jacobi、hmg-fresh 分离影响。已有 HMG 实例在矩阵数值更新时才可能复用插值，重新创建 KSP/PC 不会跨对象复用。没有通过切分全局行模拟单元子域。尚未验证单元块、粗层进程重分布和非 SPD 真实算例的普适性。

## 锁定版本注意事项

- [PETSc 3.23.7 hypre.c](https://github.com/petsc/petsc/blob/v3.23.7/src/ksp/pc/impls/hypre/hypre.c) 把 smooth_type 的 Schwarz-smoothers 设置为 6。显式传入 smooth_num_levels，否则包装会写入 25。nodal_relaxation 取 1 时设置节点域、零重叠、仅第一层。原生 BoomerAMG 的插值和粗矩阵提取接口会转移所有权，不能用于旁路观察正在使用的 PC。
- [hypre 2.32 接口](https://github.com/hypre-space/hypre/blob/v2.32.0/src/parcsr_ls/HYPRE_parcsr_ls.h) 与 [局部因子实现](https://github.com/hypre-space/hypre/blob/v2.32.0/src/parcsr_ls/schwarz.c) 默认使用局部 Cholesky。标量压力及非对称结构必须另行检查。SPD 探针成功不足以证明真实算子适用。可独立比较 ILU 与 RAS。
- 在 #214 的 34 万压力和 257 万 ALE 初筛中，原生 Schwarz 触发 SIGSEGV。34 万压力回溯与 WSL 单秩最小复现一致。先用 PCSetFromOptions 配置 hypre Schwarz，接着在首次 PCSetUp 前用 PCSetType 切到 GAMG，会在 PCDestroy_HYPRE 内调用 [hypre_BoomerAMGDestroy](https://github.com/hypre-space/hypre/blob/v2.32.0/src/parcsr_ls/par_amg.c#L819-L868)，此时平滑层数已经非零，平滑器数组仍未分配。应保留已经选择的 hypre 类型，避免中间切换。WSL 独立验证中，维持原类型并执行两次建立与应用成功。失败轮没有完整物理结果，禁止纳入时间和精度比较。

## 独立接口检查

在锁定的 PETSc 3.23.7 与 hypre 2.32.0 环境中运行。探针是合成各向异性七点 SPD 系统，分量间用正惩罚耦合。每个方案先求原算子，再将对角平移 0.02 进行第二次数值建立。每代对同一右端独立调用五次 PCApply，计时取最慢进程的均值。记录单次应用的相对残差 ‖b−AM⁻¹b‖₂/‖b‖₂，不能代替 FSI 收敛或速度排名。

```bash
m=benchmarks/kernels/fsi_server/multigrid
mpicxx -O2 -std=c++17 "$m/probe.cpp" $(pkg-config --cflags --libs PETSc) -o build/probe
python3 -B "$m/screen.py" build/probe build/probe-results --ranks 2 4 --field ale pressure solid
```

WSL i9-12900K，GCC 15.3.0，Open MPI 5.0.8，12³ 网格，标量 1,728 行，三分量 5,184 行。2 和 4 秩共 126 项均完成两次建立，PC 类型与关键平滑器检查通过，没有遗留命令行选项。ale 和 solid 使用同种合成三分量算子。独立程序 SHA-256 为 07baae92dec6eb044c78d5723e821ba98f259476f91e1a660ef19901aff47f12。输出 probe.csv 及各轮 PCView 日志。

## 逐层计时

仅用于单线程 CPU、标量 CSR 存储、共用相同进程集合的标准 V 循环。沿用原 CMake Unix Makefiles 创建的可执行程序链接参数。传入匹配的 PETSc 构建目录、现有 EONSim 构建目录、尚不存在的诊断输出目录。依赖动态链接的 libHYPRE、PMPI 和未修改的 [hypre 2.32.0 par_cycle.c](https://github.com/hypre-space/hypre/blob/v2.32.0/src/parcsr_ls/par_cycle.c)。校验 SHA-256 后仅在诊断目录生成源文件副本及独立程序，安装目录、现有对象与产品程序保持不变。若安装目录没有源码，可通过 --source 指向同版本原文件。编译生成的第三方派生源码及二进制留在本机。

```bash
m=benchmarks/kernels/fsi_server/multigrid
python3 -B "$m/link_probe.py" "$PETSC_DIR/$PETSC_ARCH" build/release build/trace
# 将上文 run.py 里的 EXE 改为 build/trace/eonsim-amg-trace，继续使用 --block-trace。
python3 -B "$m/levels.py" build/levels.csv build/run-trace/rank.*.log
```

按秩在标准错误输出 eon_amg 记录。也可将各秩行以 rank=N 空格为前缀合并。聚合器接受普通文本或 gzip，拒绝缺失、重复秩和非标准循环。若运行环境不能绑定诊断符号，缺失记录会报错。HMG 仅借助 hypre 建层，其 PCMG 循环不能通过原生计时器观察，需要单独启用带子块前缀的 pc_mg_log 并查看 PETSc 日志。

- generation 是所有原生 BoomerAMG 建立的顺序编号，用 functions、global_rows 及配置区分压力和 ALE。level 为 0 时表示最细层。要分辨同维度算子，请分轮运行。建立与循环总时间只在最细层行写出。
- 每层 pre、post、coarse、residual、restrict、interpolate 互斥。前后平滑时间含该次访问的循环控制。cycle 还包括少量准备与清理。waitall 是这些事件内部的 MPI_Waitall 时间，含负载不均导致的等待，不能加入总和，也不覆盖全部 MPI 代价。各秩最大时间不能跨层直接相加。
- 矩阵内存为各秩 ParCSR 有效载荷之和，含数值、行指针、列索引和远端列映射。R 与 P 共用存储时 r_bytes 为零。它不含分配器开销、工作向量和通信缓冲区，不能等同 RSS。多代矩阵可能复用，不跨代相加。
- WSL 原生诊断探针在 1、2、4 秩完成了两代四层 V 循环。实际服务器基线诊断中，34 万的 64 秩压力共 7 代 35 行层次记录，257 万的 128 秩压力和 ALE 各一代，共 9 行层次记录。完整日志均通过聚合器的秩与循环计数检查。

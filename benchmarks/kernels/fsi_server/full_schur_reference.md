# 完整压力 Schur 补的低频参考审计

此诊断只用于已装配的 `nodal_trace` 详细压力审计。默认关闭。它在当前切线上解一个额外的、通常很大的非压力系统。请单列审计开销，生产计时应关闭诊断。

## 启用

向现有诊断配置加入以下选项。同名选项只保留一行。

```text
-pc_recipe physics
-pc_plan_schur_approx nodal_trace
-pc_trace_audit_interval 17
-eon_pressure_error_report true
-eon_full_schur_interval 6
-eon_full_schur_scale true
```

`-pc_trace_audit_interval N` 按非线性校正计数。`-eon_full_schur_interval M` 按已有详细审计次数计数，默认 0 关闭。两个均为正时，从第 1 次校正开始，每隔 $NM$ 次校正求一次完整参考，上例对应 1、103、205……。每次只使用一个归一化压力探针。优先采用前一次校正的真实压力子求解右端 `residual`。首次、历史样本不可用或右端过小时使用 `holdout`。这里的右端用作算子探测方向，不能解释为物理压力解。没有配置详细审计时，完整参考选项不会独立触发求解。

所有进程传入一致的 PETSc 参数。附加求解器使用独立前缀 `full_schur_`。默认右预条件 GMRES、restart 60、ASM、相对容差 $10^{-12}$、绝对容差 $10^{-30}$、迭代上限 1000。可调项包括 `-full_schur_ksp_type fgmres`、`-full_schur_ksp_gmres_restart 90`、`-full_schur_pc_type bjacobi`，或保留 ASM 并使用 `-full_schur_pc_asm_overlap 1 -full_schur_sub_pc_type ilu -full_schur_sub_pc_factor_levels 1`。增加填充与重启长度会提高峰值内存。未通过真残差验收时，请保留失败记录。

## 算子与验收

压力索引集 $p$ 取自当前压力预条件器在根切线中的行号，$u$ 为各进程拥有行中 $p$ 的补集，覆盖速度、结构、ALE 和它们的交叉项。对于带有独立外层消元的配方，参考范围止于传入此压力分裂的根矩阵。记

$$
J=\begin{bmatrix}A & A_{up}\\ A_{pu} & D\end{bmatrix},\qquad
Ax=A_{up}q,\qquad S q = Dq-A_{pu}x .
$$

$A_{up}$ 和 $A_{pu}$ 分别从根矩阵提取。默认在审计私有矩阵上做对称缩放，$L_{ii}=|A_{ii}|^{-1/2}$，求 $LALz=LA_{up}q$ 后还原 $x=Lz$。对角含零时会拒绝该次缩放，可用 `-eon_full_schur_scale false` 复查。每次结束立即释放私有矩阵、向量和 KSP，主求解的预条件器及刷新策略不读取该结果。

从原始未缩放的 $J[x,0]^T$ 提取非压力分量，显式复算 $\|Ax-A_{up}q\|_2/\max(\|A_{up}q\|_2,10^{-30})$。只接收 KSP 收敛原因大于零、该比值不超过 $10^{-8}$、参考范数大于 $10^{-30}$ 且各误差有限的结果。此门槛检验线性真残差，病态系统仍可能放大解误差。

读取日志中以 `full_schur_audit` 开头且 `valid=1` 的行。

| 字段 | 含义 |
| --- | --- |
| `probe`、`correction` | 方向及对应非线性校正序号 |
| `reason`、`iterations`、`true_rel` | 独立求解收敛原因、迭代数和原量纲真残差比 |
| `reference` | $\|Sq\|_2$ |
| `schur_rel` | 实际保留的压力近似（含已应用的低秩项）与 $Sq$ 的差范数除以参考范数 |
| `target_gap_rel` | 当前节点速度逆加独立结构响应的近似相对完整参考的差异 |
| `two_solve_gap_rel` | 分开求解速度和结构两块的近似相对完整参考的差异 |
| `seconds` | 本次完整参考的各进程最大耗时，含提取和销毁 |

这三个误差均为同一探针上的相对作用误差，分母都是完整参考范数。它们与 `pressure_audit`、`trace_drift` 中使用不同参考分母的误差不能直接相减。失败行包含 `valid=0` 及 `status`，包括 `diagonal`、`setup`、`solve`、`diverged`、`residual`、`action` 等。未计算字段可为 -1。失败样本不参与误差统计。

## 小算例复现

从仓库根目录使用 PETSc Release 构建产物运行。指定尚未使用的输出目录。将 `n` 改为 4 可复查四进程结果。单进程运行时省略制备命令及 `-partition`。

```bash
exe=./build/eonsim
casefile=cases/fsi/domains/case.yaml
n=2
work=$(mktemp -d)
"$exe" -case "$casefile" -prepare "$work/parts" -parts "$n" -skip_petscrc
mpiexec -n "$n" "$exe" -case "$casefile" -partition "$work/parts" \
  -output "$work/sol.vtu" -skip_petscrc -ksp_type fgmres \
  -pc_recipe physics -pc_plan_schur_approx nodal_trace -pc_trace_compact true \
  -pc_trace_audit_interval 1 -eon_pressure_error_report true \
  -nonlinear_true_residual true -log_format kv -options_left \
  -eon_full_schur_interval 1 > "$work/run.log" 2>&1
grep '^full_schur_audit ' "$work/run.log"
```

同一分区分别用间隔 0（关闭）、间隔 1 和间隔 1 加 `-full_schur_ksp_max_it 1`（故意限制迭代）复核。WSL、PETSc 3.23.7 Release 的 99 单元双域示例共 5 步，各进程数均产生 1 个 holdout 及 9 个 residual，限迭代时 10 个探针均被拒绝，主求解照常完成。

| MPI 进程数 | 正常审计最大真残差比 | 正常与强制失败两组相对关闭时的最终 VTU 各数组最大绝对差 |
| ---: | ---: | ---: |
| 1 | 1.10e-12 以下 | 0 |
| 2 | 3.38e-13 以下 | 0 |
| 4 | 1.04e-12 以下 | 2.22e-16 |

四进程单独重复两次关闭诊断的基准，最终压力差最大为 4.44e-16。以上只验证小算例诊断隔离与残差门槛。另有 `tests/full_schur_reference_test.hpp` 的交错索引非对称矩阵对照，手算 $Sq=(-32,24)^T$，覆盖缩放开关、虚假收敛拒绝、原矩阵与右端不变、恢复及探针调度。

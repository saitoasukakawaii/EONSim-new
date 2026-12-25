# 结构两级校正与混合 AMG

在 `-pc_recipe physics` 下使用 `-pc_plan_solid_modes coarse`。仅修改结构主子块的预条件器，沿用现有结构 IS、强约束消元、局部 ASM 选项、单体物理切线与真残差验收。默认不启用，保留既有 `balanced`、`rigid_ras`、`hpddm` 等路径。配置入口在 [pc_factory.cpp](../../../src/algebra/preconditioner/pc_factory.cpp)，数值实现在 [solid_coarse.hpp](../../../src/algebra/preconditioner/solid_coarse.hpp)。

## 算子及缓存

用 $S$ 表示本次结构子块的受约束算子，$B$ 表示局部或混合预条件操作。候选模态先在无约束分量上构造。对每个几何候选归一化，历史模态保留原幅值。各秩通过批量点积归约小型 Gram 矩阵，单秩分解后广播特征对。只保留特征值大于最大值 $10^{-11}$ 倍的方向，按能量、列数上限截断。覆盖率是候选快照的能量比例，不能据此估计完整解的误差。

记 $Z$ 为保留的正交基，$E=Z^T S Z$，$Q=ZE^{-1}Z^T$。通过稀疏矩阵与稠密面板相乘预存 $SZ$，另算 $S^TZ$，各进程冗余 LU 分解小型 $E$。零秩、非有限 Gram、LU 失败或 1 范数条件数超过 $10^{10}$ 时退回 $B$，输出原因。预条件器的一次应用为

| type | 作用 |
| --- | --- |
| `off` | $B$ |
| `additive` | $B+Q$ |
| `post` | $B+Q(I-SB)$ |
| `balanced` | $Q+(I-QS)B(I-SQ)$ |

加法模式将非阻塞投影归约与 $B$ 的计算重叠。后校正和打包平衡型将左右矩合并到同一批归约。打包平衡型预存 $R=(I-QS)BSZ$，用 $B b+ZE^{-1}(Z^Tb-(S^TZ)^TBb)-R E^{-1}Z^Tb$ 计算结果。仅对 Jacobi 或经检查的固定 ASM 局部因子启用，其他基求解器执行直接复合。开启第二个 AMG 后取 $B b=B_{loc} b+B_{AMG}(b-SB_{loc}b)$。AMG 使用私有矩阵，近零空间元数据不覆盖主矩阵。局部因子刷新后即使保留原粗算子也会重新计算 $R$。

这里使用相同的左右试探基，但不对 $S$ 作对称化。可逆 $E$ 保证直接平衡型与后校正的残差在对应粗算子下满足 $Z^T(b-Sx)=0$。这并不保证非对称、强非正规结构算子的收敛率。实际使用右预条件 FGMRES，并由原始物理切线决定是否接受。算法背景参见 [Tang 等的两级方法比较](https://link.springer.com/article/10.1007/s10915-009-9272-6)，该论文关于正定问题的收敛性结论不直接推广到这里。

## 选项

以下后缀均加前缀 `-eon_solid_coarse_`。外层使用右预条件 FGMRES 或 PIPEFGMRES。结构 KSP 使用未缩放 PREONLY，基求解器选 ASM 或 Jacobi。局部因子、重叠及排序沿用 `-fieldsplit_solid_*`。同一结构子块与 `-fieldsplit_solid_frozen_*` 互斥。在所有 MPI 秩上使用一致的设置。

| 后缀 | 默认值 | 说明 |
| --- | --- | --- |
| `type` | `balanced` | 见上表 |
| `rank` | 12 | 1 到 64。几何、界面和历史的候选列数上限也是保留秩上限。刚体候选恒为 6 列 |
| `energy` | 1 | 大于 0 且不超过 1。刚体模式保持全部独立方向，仍受秩上限约束 |
| `modes` | `geometry` | `rigid`、`geometry`、`trace`、`pressure` 或 `history` |
| `refresh` | `periodic` | 固定、冻结或四种触发策略，见下节 |
| `period` | 1 | 正整数。两次粗空间重建至少相隔的结构数值建立代数 |
| `threshold` | 0.1 | 有限非负值，见下节 |
| `packed` | true | 是否尝试打包平衡型。由日志 `packed` 判断实际路径 |
| `amg` | `none` | `none`、`gamg` 或 `hypre`。AMG 控制项使用 `-eon_solid_global_pc_*` |
| `near` | false | 仅开启 AMG 时允许。附加受约束刚体模态为候选近零空间 |

`hypre` 选 BoomerAMG。若同时使用 `near`，每个进程必须拥有完整、同坐标的顺序三分量节点，并显式设置非零的 `-eon_solid_global_pc_hypre_boomeramg_nodal_coarsen` 与 `-eon_solid_global_pc_hypre_boomeramg_vec_interp_variant`。可先用 1 和 3。分量约束造成不完整节点时改用 GAMG 或关闭近零空间注入。详见 [PETSc 的 PCHYPRE 说明](https://petsc.org/release/manualpages/PC/PCHYPRE/)及 [MatSetNearNullSpace](https://petsc.org/release/manualpages/Mat/MatSetNearNullSpace/)。

## 基向量来源

- `rigid` 使用三平移和绕参考包围盒中心的三旋转。固定边界和动力学质量项会破坏真正的刚体零空间。
- `geometry` 延伸刚体候选，依次加入径向膨胀、轴向伸缩、两个方向弯曲、扭转、截面椭圆化、分区相对运动及低频谐波。以参考包围盒最长轴代替中心线，分区没有使用解剖标签。
- `trace` 的前六列为刚体，后续对界面径向、周向和轴向分布应用局部结构求解器，采用同一几何近似。
- `pressure` 需 `nodal_trace`，使用该代压力到界面的实际交叉块 $B_\Gamma$。每个候选为 $B_{loc}R^T B_\Gamma p$。压力探针包含单位压力、余弦低频模式和按三段划分的法切向分量，方向取单位压力载荷代理。退化几何采用单区。跳过留作验证的编号 13、41。压力回耦块保持独立。日志提供耦合块 Frobenius 范数。使用压力共享时另加 `-eon_trace_share_solid_basis true`，保留既有共享路径的容量和互斥检查。
- `history` 首次以几何模态启动。每代保存前 `rank` 次结构 PCApply 的输出，用紧邻重建前一代的样本作 POD。该样本是 Krylov 中实际的预条件响应，不代表接受时间步的位移增量或 Newton 解。若完全冻结，第二代不会训练。

## 刷新及诊断

仅在结构数值建立时判断。结构布局改变必须重新创建计划，矩阵身份或非零图变化强制清空该窗口并重建。冻结指保留投影使用的 $Z,SZ,S^TZ,E$。局部因子、可选全局 AMG 和必要的打包修正仍可刷新。局部结构更新由父预条件器或独立结构刷新操作触发，单次 PCApply 不更改粗空间。

| refresh | 判断 |
| --- | --- |
| `frozen` | 有效粗空间始终冻结 |
| `periodic` | 达到 `period` 即重建 |
| `drift` | 保留首列的算子作用相对变化超过 `threshold` |
| `load` | 紧邻前代首个结构右端在保留空间外的相对范数超过 `threshold` |
| `growth` | 当前监测窗的平均外层迭代数相对重建后的首个窗口增长超过 `threshold` |
| `work` | 用每窗实测外层时间除以迭代数，乘以相对参考窗的增量迭代数。将该值累计并以零为下限，超过上次粗建立时间的 $1+\text{threshold}$ 倍时重建 |

`growth`、`work` 依赖外层迭代监测。按迭代编号增量计数，包含批量 FGMRES 中一次监测代表多次迭代的情形。监测窗覆盖达到 `period` 前的各代，之后每代检查。耗时触发使用跨进程最大值，只用于决策，不能据此宣称获得实际加速。

加 `-eon_coarse_report true` 输出建立代、触发原因、重建次数、保留秩和覆盖率。建立分项以进程 0 秒数记录。`solid_coarse_cost` 在上个建立周期结束和累计调用次数达到 2 的幂时报告累计时间的进程均值及最大值，不能将连续两条累计记录相加。最后一个未封闭周期可能没有完整记录。`wait_s` 是归约完成阶段的墙钟时间，包含 PETSc 的结束处理。生产复测应关闭诊断。

## 运行

以下示例保留 34 万单元的已选算法，只加结构研究配置。可替换为 `solid-pressure.opts` 或 `solid-hybrid.opts`。257 万使用 `257-drift.opts`、128 秩、重叠 1 和独立验证过的复用上限。

```bash
d=benchmarks/kernels/fsi_server
cat "$d/34-drift.opts" "$d/solid-coarse.opts" > build/solid-34.opts
python3 "$d/run.py" 34 "$NEW_EXE" build/34/metric.json build/34/parts64 build/test-coarse \
  --ranks 64 --history 4 --retain --overlap 2 --steps 200 --reuse 12 --tuning build/solid-34.opts
ctest --test-dir "$BUILD" --output-on-failure -R '^pc_plan_mpi[124]$'
```

回归测试以非对称稠密系数构造分布式 AIJ，包括空所有者，逐项核对显式组合、保留算子、迭代及成本触发、降秩和奇异投影回退。该测试不能替代实际网格的性能验证。

## 小算例筛选数据

在仓库根目录下使用本次数据包中的 `solid.csv` 即可重放各配置。算例是周期流量通道，每轮 2 秩、172 自由度、4 步，物理时间从 0 至 0.008 秒。各轮独立重置，输出与诊断均开启。选项列保留每轮参数。记录中的 `phase_*` 取阶段最大进程计时，`*_rank0` 取结构各次建立的进程 0 累计值，`field_max_abs` 为末场各导出分量、坐标相对同一分区基准的最大绝对差。不同量纲混合的最大值仅用于筛查。`max_residual_ratio` 是各次真残差与 $\max(10^{-12},10^{-9}\Vert b\Vert_2)$ 之比的最大值。该小算例只验证分支是否执行及结果是否一致。

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PYTHONPATH=tests python3 - "$NEW_EXE" build/ps-aux/solid.csv <<'PY'
import csv, json, sys
from verify_fsi_inlet import Runner, error, generate
run = Runner(sys.argv[1], 'mpiexec', 'build/solid-replay')
cfg = json.loads(generate(run.work, n=3, periodic_flow=True).read_text())
cfg['fsi']['steps'] = 4
with open(sys.argv[2], encoding='utf-8-sig') as f:
    for row in csv.DictReader(f):
        result, _, log = run.solve(row['profile'], cfg, 2, row['options'].split())
        if row['profile'] == 'base':
            reference = result
        print(row['profile'], error(reference, result))
PY
```

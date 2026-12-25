# 单体 FSI 的压力局部刷新与独立复用

[试验入口](README.md) · [完整压力消元的独立参考](full_schur_reference.md) · [结构粗空间](solid_coarse.md) · [AMG 和 Schwarz](multigrid/README.md) · [BDDC](bddc/README.md)

## 一次线性化中哪些量会变化

父预条件器继续用现有矩阵漂移、迭代增长、复用上限、时间步拒绝和上下文变化判据。全量更新优先，清空局部年龄和增量历史。仅当父级决定复用时，以下策略才有机会运行。所有周期都按雅可比线性化次数计，单步可含多次线性化。更新发生在进入 FGMRES 前。

| 操作 | 更新内容 | 继续使用 |
|---|---|---|
| 检测 | 在独立工作区提取当前速度节点逆、两个耦合块和压力自块，比较同一方向两次作用 | 运行中的所有子求解器 |
| 压力数值刷新 | 写回当前节点逆与速度一侧的耦合，复用符号乘积并重算压力近似，重建该压力 PC | 结构局部因子、ALE 层次、旧界面项、速度子求解器和父级跨块耦合 |
| 增量 | 以压力解历史建正交基，更新投影及压力 PC 对增量列的作用 | 原压力矩阵与压力 PC，同时保留其他子块 |
| 结构或 ALE 到期 | 按各自索引集独立抽取方块，以相同图拷回 PETSc 已有子矩阵，重新建立该子 PC | 其他子块及原耦合矩阵 |

这里的“局部”表示只更新选定子块。更新覆盖该子块的全部分布式行。压力数值刷新把速度节点逆与依赖它的压力乘积作为一致的数值状态提交，避免新逆和旧乘积同时生效。矩阵对象或非零图变更、子矩阵不一致、节点奇异或出现非有限数据将拒绝不安全的复用。

## 参数

使用 `-pc_recipe physics -pc_plan_schur_approx nodal_trace -pc_trace_compact true -nonlinear_adaptive_pc true` 及右预条件 FGMRES。压力采用固定、线性的单次 PC 作用。本轮为 BoomerAMG。保留原始切线、Newton 标准与真残差验收。以下局部选项必须在 MPI 各秩一致。局部策略与额外压力投影、界面 coarse 或保留的界面低秩修正互斥。

| 选项 | 缺省及可选值 | 意义 |
|---|---|---|
| `-eon_pressure_refresh_interval` | 整数 ≥ 0，默认 0 | 0 关闭。正值是压力刷新或探测的最小间隔 |
| `-eon_pressure_refresh_tolerance` | 有限非负数，默认 0 | 0 固定周期。正值为相对作用漂移阈值，0.01 表示 1% |
| `-eon_pressure_max_age` | 0 或不小于间隔的整数 | 默认 0。非零时达到上限直接刷新基础压力矩阵，越过检测和增量 |
| `-eon_pressure_delta_rank` | 0 至 8，默认 0 | 非零时尝试压力增量，0 时到期直接更新压力块 |
| `-eon_solid_refresh_interval` | 整数 ≥ 0，默认 0 | 结构独立刷新，0 仅随父级刷新 |
| `-eon_ale_refresh_interval` | 整数 ≥ 0，默认 0 | ALE 独立刷新，0 仅随父级刷新 |
| `-eon_refresh_report` | 布尔，默认 false | 记录父级、压力、结构及 ALE 事件，包含漂移、秩、回退和进程 0 的耗时 |
| `-eon_pressure_error_report` | 布尔，默认 false | 需正的 `-pc_trace_audit_interval`，增加高精度速度参考解和误差分解 |
| `-eon_trace_share_solid_basis` | 布尔，默认 false | 结构 coarse 模式下共享最多 12 列，不能同时使用上述局部策略或另一套低秩校正 |

压力阈值、最大年龄和秩非零时须同时指定正的压力间隔。改变父级 `--reuse` 时，试验脚本会一并设置复用上限和探测周期。若父级提早重建，计数从零开始，局部事件可能一次都不发生。应按日志中的实际计数解释试验。

## 漂移、更新和回退

用 $H_v$ 表示当前节点速度块逆，$G_0$ 表示父级保留的界面贡献。分别抽取 $B_v,C_v$，不假定二者互为转置。检测目标为
$$
P_*=D-C_vH_vB_v-G_0.
$$
上一线性化的首个压力右端 $q$ 仅用于检测。比较 $\|(P_*-P_{eff})q\|_2/\|P_*q\|_2$。方向缺失或分母过小时保守地刷新压力块。该判据不感知结构变化造成的界面误差。触发阈值只约束检测方向，不是全算子误差界。

取每次线性化中第二次压力求解的结果作为训练样本。双遍正交化过滤近相关列，得 $Z$。以最近一次实际重建的压力矩阵 $P_0$ 为基准，令 $U=(P_*-P_0)Z$，$P_{eff}=P_0+UZ^T$。用基础压力 PC 的作用 $Q$ 构造 $W=QU$。对 $y=Qb$ 应用
$$
y\leftarrow y-W(I+Z^TW)^{-1}Z^Ty.
$$
因 $Q$ 只是近似逆，上式是对该预条件作用的修正。新拟合替换旧增量。每秩复用最多 $4k+1$ 个压力向量、稠密小矩阵 LU 及探测工作区。缺秩、倒条件数过小或增益过大将回退到压力数值刷新。启用阈值时对拟合结果再次用 $q$ 验收，`after_fit` 仍超限也会回退。日志中的 -1 表示未测。只有局部压力实刷或父级更新才重置压力年龄。

共享结构基走另一条独立路径。令 $E=Z^TSZ$，$R$ 限制到界面。用
$$
H_0+(RZ-H_0RSZ)E^{-1}(RZ)^T
$$
替换界面响应，在压力矩阵和右端同时扣除重复项。这是先粗后局部的残差校正，不等价于任意平衡两级预条件器。维数越限或共享投影不稳定时退回 $H_0$。底层 PCApply 错误仍报告为失败。

## 复现

在双路 EPYC 7763 上，200 步正式计时中 34 万和 257 万都优先使用 64 秩、每秩单线程。分别选 [34 万保留配置](34-pressure-retained.opts) 和 [257 万保留配置](257-pressure-retained.opts)，后者需要真正的 64 秩分区。设置 `--ranks 64`，分别传 `--reuse 12` 或 `--reuse 480`。34 万的 `--reuse 16` 与 12 近似持平。257 万的 500 步结论仅覆盖 128 秩。

同前缀的 `pressure-adaptive.opts`、`pressure-periodic.opts` 分别为阈值和定期局部刷新方案。257 万的局部刷新正式对照使用 128 秩。各文件都是完整的两列求解器选项，作为 `--profile` 使用。H4 与保留设置由 `series.py` 统一启用。生产用 `run.py` 时须同时传 `--history 4 --retain`。

```bash
d=benchmarks/kernels/fsi_server
python3 -B "$d/run.py" 34 "$NEW" inputs/34/metric.json inputs/34/parts64 run34 --profile "$d/34-pressure-retained.opts" --ranks 64 --history 4 --retain --reuse 12 --steps 200
python3 -B "$d/run.py" 257 "$NEW" inputs/257/metric.json partitions/257/parts64 run257 --profile "$d/257-pressure-retained.opts" --ranks 64 --history 4 --retain --reuse 480 --steps 200
```

用同一初值，分别指定参考可执行文件和待测可执行文件。目录中应有对应的 `metric.json` 和真实 `partsN`，私有输入不随仓库发布。每轮使用新名字，参考和测试保持相同步数。脚本保留 CSV 和压缩日志，参考场以 gzip 存储。生产轮自动去掉诊断开关。

```bash
d=benchmarks/kernels/fsi_server
python3 -B "$d/selective_profiles.py" controls
python3 -B "$d/series.py" 34 ref "$OLD" inputs/34/metric.json inputs/34/parts64 controls/34-base.opts results --steps 200 --reuse 12 --save-reference 34/ref200
python3 -B "$d/series.py" 34 t5 "$NEW" inputs/34/metric.json inputs/34/parts64 controls/34-t5.opts results --steps 200 --reuse 12 --reference 34/ref200
python3 -B "$d/series.py" 34 check "$NEW" inputs/34/metric.json inputs/34/parts64 controls/34-detailt5.opts results --steps 200 --reuse 12 --reference 34/ref200 --diagnostic
python3 -B "$d/scale_series.py" 257 "$NEW" --inputs inputs --partitions partitions --profile controls/257-base.opts --results results --launcher mpirun
sha256sum "$OLD" | cut -d' ' -f1 > results/baseline.txt
python3 -B "$d/selective_report.py" --results results --aux aux --out index.html
python3 -B "$d/selective_tables.py" results tables
python3 -B -m unittest discover -s "$d" -p 'test*.py'
```

257 万生产试验改用 128 秩、`--reuse 480`。主要比较 `base`、`p48`、`t48` 和 `dt2`，34 万为 `base`、`p6`、`t5`、`d2`。名称只是配置代号，具体周期由程序生成。特别是 t48 每 24 次探测，阈值 1%，上限 192。t5 每 3 次探测，阈值 5%。d2 是固定每 3 次尝试二秩增量，dt2 在 t48 上尝试二秩增量。s 和 a 分别控制结构及 ALE 周期。诊断轮可加 audit 前缀测结构参考，detail 前缀再做速度参考。两者均沿用相同的生产阻抗标定容差。PSS 及每层计时只用于诊断。报告的 aux 目录可放入独立多重网格插桩产生的层次 CSV。

## 界面功和自由分量残量

200 步以上的 detail 诊断在最后一步重放两侧同节点、同分量的有符号残量。用 `h5dump` 读取每个独立 HDF5 分区的全局节点号和边界标签，再按 `fsi.domains.solid_constraints` 逐分量区分自由行与支座。自由界面不平衡为 $\|r_f+r_s\|_2/(\|r_f\|_2+\|r_s\|_2)$，分子分母都只取自由分量。支座反力单列。若分区不支持、缺少工具或无法对齐，`constraint_status` 给出原因。不能用含支座反力的全量归一化值代替自由界面不平衡。

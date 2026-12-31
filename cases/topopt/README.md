# 三维悬臂梁拓扑优化

算例使用 250 个 Hex8 单元。梁长 2 m，截面为 1 m × 1 m，左端固支，右端沿负 y 方向施加 1 Pa 均布牵引。目标是在材料体积分数为 45% 时最小化静力柔度。初始设计为均匀密度 0.45。

## 运行

在仓库根目录使用已有的 Release 构建。单进程直接运行随附网格。

```bash
./build/release/eonsim -case cases/topopt/cantilever.yaml
```

双进程先分区，再指定另一个输出文件名以保留串行结果。

```bash
./build/release/eonsim -case cases/topopt/cantilever.yaml -prepare results/topopt/parts -parts 2
mpiexec -n 2 ./build/release/eonsim -case cases/topopt/cantilever.yaml \
  -partition results/topopt/parts -output results/topopt/beam2.vtu
```

在 ParaView 打开 `results/topopt/cantilever.vtu` 或 `results/topopt/beam2.pvtu`，按单元场 `physical_density` 着色。用 Threshold 查看高密度区域。阈值截取会改变材料体积，制造前需要重新检查几何和刚度。

## 配置自有模型

在已有静力固体算例的 `solid` 下加入 `topology_optimization`，参考 [cantilever.yaml](cantilever.yaml)。保留原来的网格、材料、显式边界和 PETSc 选项。支持 Tet4、Pyramid5、Prism6、Hex8 及相容混合网格。使用线弹性、零位移约束和固定参考面载荷。随动压力、非零给定位移、非线性材料、延拓与瞬态问题不适用。

| 参数 | 含义 | 缺省或限制 |
|---|---|---|
| `volume_fraction` | 全部体单元的材料体积分数，含固定实心区 | 必填，(0, 1] |
| `filter_radius` | 参考坐标中的滤波半径，与网格长度单位一致 | 必填，0 关闭 |
| `penalty` | SIMP 惩罚指数 | 3，至少 1 |
| `minimum_stiffness` | 空洞相对本区域实体的刚度下限 | 1e-6，(0, 1) |
| `move_limit` | 一次更新允许的最大设计密度变化 | 0.2，(0, 1] |
| `change_tolerance` | 设计变量最大绝对变化的停止阈值 | 0.001，须为正且小于移动上限 |
| `max_iterations` | 最多允许的 OC 更新次数 | 100，正整数 |
| `solid_tags`、`void_tags` | 固定实心、固定空洞的 Gmsh 体物理标签列表 | 默认空，标签须存在且互斥 |

固定区域的物理密度分别为 1 和 0，不参与邻域平均。其他区域的设计变量按单元体积与距离加权。材料不足以容纳固定实心区，或固定空洞挤占了所需体积时，计算报错。零密度保留刚度下限。支座和载荷连接区域可单独标记为固定实心。

## 结果核对

- `*_topopt.csv` 每行对应一次完成的平衡求解。第 0 行为初始设计。看末行 `converged`，1 表示达到变化阈值，0 表示用完更新次数。程序正常退出只表示计算和输出完成。
- `compliance` 为外力功，等于两倍应变能，SI 制下单位为 J。`volume_fraction` 由滤波后的密度按体积积分。`max_change` 是设计变量变化量的全局无穷范数。
- 最终位移与单元场属于同一次平衡。单元场包括设计密度 `design_density`、物理密度 `physical_density`、杨氏模量倍率 `stiffness_scale`、柔度和体积分数对设计变量的导数 `compliance_gradient` 与 `volume_gradient`。支持 ASCII 与二进制 VTU。
- 本例实测 88 次更新，柔度从 3.92680839e-4 J 降至 1.23859980e-4 J。按相同材料用量的均匀初始设计计算，降幅为 68.46%。该数值对应随附粗网格和停止阈值。更换网格后应独立检查收敛性。

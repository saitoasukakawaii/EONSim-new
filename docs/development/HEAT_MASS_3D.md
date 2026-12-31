# 三维传热传质

`heat_mass3d` 同时求解温度 $T$ 与单一溶质浓度 $C$。适用于固定网格、常物性和给定的均匀速度。速度默认取零。使用连续 Galerkin 离散，支持 Tet4、Pyramid5、Prism6、Hex8 及其共形混合网格，要求单个面连通域。

## 运行

在仓库根目录执行，以下命令假定 Release 可执行文件位于 `build/release`。

```bash
exe=./build/release/eonsim
casefile=cases/heat_mass3d/steady_patch.yaml
"$exe" -case "$casefile" -inspect
"$exe" -case "$casefile" -log_format kv -output results/patch.vtu
"$exe" -case "$casefile" -prepare results/heat-mass-parts -parts 2
mpiexec -n 2 "$exe" -partition results/heat-mass-parts \
  -case cases/heat_mass3d/dimensional_reaction.yaml -output results/reaction.vtu \
  -pc_type fieldsplit -pc_fieldsplit_type multiplicative \
  -fieldsplit_temperature_ksp_type preonly -fieldsplit_temperature_pc_type jacobi \
  -fieldsplit_concentration_ksp_type preonly -fieldsplit_concentration_pc_type jacobi
```

示例共用 [45 节点的混合网格](../../cases/scalar3d/hex_prism.msh)，包含 8 个六面体和 16 个棱柱。更换网格后请重新分区。单进程打开最终的 `.vtu`，多进程打开 `.pvtu`。节点场为 `temperature`、`concentration`、`reaction_rate`。只在最后一步成功后发布结果。`-inspect` 仅装配和检查首个系统。

## 模型与单位

令 $D_t=\partial_t+\mathbf v\cdot\nabla$。稳态去掉时间导数。反应速率 $R$ 为正表示消耗溶质并放热，负值对应逆过程。

$$
R=\lambda(C-C_0-sT),\qquad
c_v D_t T-\nabla\cdot(k\nabla T)=Q+H R,\qquad
D_t C-\nabla\cdot(D\nabla C)=S-R.
$$

| YAML 键 | 符号和 SI 单位 | 约束 |
|---|---|---|
| `heat_capacity` | $c_v$，J/(m³·K) | 必填，正的体积热容 |
| `conductivity` | $k$，W/(m·K) | 必填，正值 |
| `diffusivity` | $D$，m²/s | 必填，正值 |
| `velocity` | $\mathbf v$，m/s | 三分量常向量 |
| `heat_source`、`mass_source` | $Q$，W/m³ 和 $S$，mol/(m³·s) | 静态，默认零 |
| `rate`、`heat_release` | $\lambda$，1/s 和 $H$，J/mol | 非负，默认零 |
| `equilibrium_offset`、`equilibrium_slope` | $C_0$，mol/m³ 和 $s$，mol/(m³·K) | 斜率非负，两项默认零 |

`mode` 默认为 `steady`。在 `heat_mass3d` 内指定 `mode: transient` 时，须同时给出正步长 `dt`、正整数 `steps`、`initial_temperature` 和 `initial_concentration`。初始场按节点插值，从第一步起施加给定的静态边界。时间离散采用定步长后向欧拉。初值、源和边界值均可用常数或 `{polynomial: [a0, ..., a9]}`，系数顺序为 $1,x,y,z,x^2,xy,xz,y^2,yz,z^2$。

## 边界与求解

两组必填列表 `temperature_boundaries` 和 `concentration_boundaries` 分别覆盖每个外表面。每项含 `region`、`type`、`value`。区域用物理名称或正整数标签。下表对温度取 $(u,a)=(T,k)$，对浓度取 $(u,a)=(C,D)$。$n$ 指向域外。

| 类型 | 条件 | 输入含义 |
|---|---|---|
| `dirichlet` | $u=g$ | 指定温度或浓度，交角处应一致 |
| `neumann` | $a\nabla u\cdot n=g$ | 正值表示向内的扩散通量，零值不封闭对流 |
| `robin` | $a\nabla u\cdot n=h(g-u)$ | `value` 为环境温度或浓度，另填正的 `coefficient`。传热单位 W/(m²·K)，传质单位 m/s |

建议稳态每场至少有一个 Dirichlet 或 Robin 边界。若只有温度场有此类边界，需 $\lambda>0$。若只有浓度场有此类边界，需 $\lambda Hs>0$。双场纯 Neumann 稳态存在自由常量模态。瞬态允许两场封闭。

默认 GMRES/Jacobi。每个节点对应一对交错自由度，反应项在同一矩阵内隐式耦合。固定步长下复用矩阵、Dirichlet 消元列和求解器，发生矩阵状态变更时重装配。缩放系统和按原方程单位还原的残差都需满足同一相对与绝对容差。日志中的 `true_residual` 与 `rhs_norm` 对应后者。三项 `*_integral` 分别给出温度、浓度及反应速率的体积分。热量需将温度积分乘以体积热容，并指定能量参考温度。

## 验算与适用范围

- [稳态线性场](../../cases/heat_mass3d/steady_patch.yaml) 给出 $T=4+x+2y-z$、$C=3+0.5x-y+z$。积分依次为 11、7、1.125。
- [封闭反应](../../cases/heat_mass3d/closed_reaction.yaml) 满足 $T+2C=11$，后向欧拉离散解为 $C_n=13/6+(11/6)(8/11)^n$。
- [有量纲反应](../../cases/heat_mass3d/dimensional_reaction.yaml) 检查两场量级差异。示例系数用于数值验证，未按实验数据标定。

当前模型不联立流体动量方程，不包含多组分、相变、变物性和重启。对流项未加上风稳定化，高网格 Péclet 数下可能出现振荡。使用时应检查网格收敛性、浓度非负性和边界通量。

# 三维小应变热弹性

`thermoelastic` 在同一网格上求温度和准静态位移。稳态热传导驱动热膨胀。瞬态另计体积应变率对热平衡的可逆贡献，热与力在同一个 PETSc 系统中求解。当前使用均匀、各向同性、常系数线弹性材料。支持 Tet4、Pyramid5、Prism6、Hex8 及其共形混合网格。

## 运行

从仓库根目录使用 Release 构建，网格已随仓库提供。

```bash
cmake --preset release -DBUILD_TESTING=ON
cmake --build --preset release --target eonsim verify_thermoelastic_element verify_thermoelastic_config
exe=build/release/eonsim
"$exe" -case cases/thermoelastic/free_heating.yaml
"$exe" -case cases/thermoelastic/restrained.yaml
"$exe" -case cases/thermoelastic/heated_block.yaml -solver_report
ctest --test-dir build/release -R '^thermoelastic_' --output-on-failure
```

| 算例 | 载荷和约束 | 可核对的末态 |
|---|---|---|
| [free_heating.yaml](free_heating.yaml) | 绝热体热源，三个坐标平面分别限制法向位移 | 1 s 时 302 K，位移为坐标的 0.004 倍，应力为零 |
| [restrained.yaml](restrained.yaml) | 单面恒温 305 K，其他面绝热，整块外表面固定 | 三个正应力均为 −2.4 Pa，剪应力为零 |
| [heated_block.yaml](heated_block.yaml) | 单位立方体六面限制法向位移，左端输入 550 W/m²，右端对流 | 温度为 325 − 10x K，轴向热流密度 550 W/m²，单元平均轴向应力 −131.25 MPa |

示例使用演示参数。前两例使用 Tet4，第三例使用 27 个一阶 Hex8。第三例的轴向位移在节点处与解析解一致，单元内部采用线性插值。

默认沿用直接求解。使用下列命令可在同一方程上比较 FGMRES 与位移、温度乘法分块预条件。改变进程数时需重新分区。

```bash
casefile=cases/thermoelastic/free_heating.yaml
"$exe" -case "$casefile" -prepare build/thermal4 -parts 4
mpiexec -n 4 "$exe" -case "$casefile" -partition build/thermal4 -block_pc -ksp_rtol 1e-11 -solver_report -output results/thermoelastic/free_mpi.vtu
```

## 输入与输出约定

- 统一采用 SI 单位。`young` 用 Pa，`poisson` 为泊松比，`expansion` 为线膨胀系数（1/K），`conductivity` 为热导率（W/(m·K)）。`source` 是正值加热的体热源（W/m³），默认为零。
- `reference_temperature` 为无应力参考温度（K）。`mode: steady` 为默认值。`mode: transient` 从该温度和零位移出发，第一步同时加载全部边界数据，给定 `dt`（s）、`steps` 和定应变**体积**热容 `heat_capacity`（J/(m³·K)）。只支持定步长后向欧拉。不计结构惯性、塑性耗散、温度相关材料或流体换热域。
- `boundaries` 对每个外表面物理标签指定一次 `displacement`（m）、`traction`（Pa）或向内为正的 `pressure`（Pa）。分量 0、1、2 对应 x、y、z。固定法向分量时未选择的切向分量自由。每个独立连通域必须消除六个刚体模态。
- `thermal_boundaries` 可以复用力学标签。未列出的面绝热。`temperature` 的 `value` 为绝对温度（K）。`heat_flux` 的 `value` 为向内为正的热流密度（W/m²）。`convection` 的 `value` 为环境温度（K），`coefficient` 为换热系数（W/(m²·K)）。每个稳态连通域需要定温或对流边界。相交的定温面必须有相同温度。
- `solver.fields` 可分别指定 `structure` 和 `temperature`。高刚度材料建议参照第三例，根据代表性节点力（N）和功率（W）设置 `residual_scale`，按位移（m）和温差（K）设置 `constraint_scale`。缩放用于分场收敛判断，输出保留物理单位。纯加热起点的力残量可为零，此时相对容差无法补偿绝对容差和浮点舍入误差的量级差异。
- 输出为末次收敛状态的 ASCII 或二进制 VTU/PVTU。节点场包括绝对温度 `temperature`、位移 `displacement`、原始力残量 `momentum_residual` 与热残量 `heat_residual`。受约束分量上分别对应支座反力（N）和定温边界输入功率（W）。统计时每个节点只取 owner 一次。体单元场包括行主序九分量平均应力 `cauchy_stress`（Pa）和三分量平均热流密度 `heat_flux`（W/m²），后者沿热量流动方向。当前入口不支持 HDF5 结果、重启或 `-inspect`。

[单元核](../../include/eonsim/thermoelastic_element.hpp) · [装配与时间推进](../../src/physics/thermoelastic.cpp) · [数值回归](../../tests/verify_thermoelastic.py)

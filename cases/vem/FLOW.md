# 二维不可压缩流体虚单元

`eonsim-vem-flow` 使用直边、星形、共形多边形。速度采用二阶增强协调虚单元，压力是逐单元间断的一次多项式。当前支持固定网格、常密度和常动力黏度、全速度 Dirichlet 边界及单进程 PETSc。入口与原有 `eonsim-vem` 和三维 FSI 分开。

## 运行

在已配置仓库依赖的根目录执行

```sh
cmake --preset release -DBUILD_TESTING=ON
cmake --build --preset release --target eonsim-vem-flow verify_vem_flow_element verify_vem_flow verify_vem_flow_petsc
ctest --preset release -R '^vem_flow_' --output-on-failure
build/release/eonsim-vem-flow cases/vem/flow_channel.yaml channel.vtu
build/release/eonsim-vem-flow cases/vem/flow_cavity.yaml cavity.vtu
```

- [通道流](flow_channel.yaml)检验混合绕向的五边形和四边形。给定两端抛物线速度和上下壁无滑移，解析解为 $u=(4y(1-y),0)$ 和 $p=2.8(1-x)$。只规定速度，压力梯度由 Stokes 方程恢复。
- [顶盖方腔](flow_cavity.yaml)在单位正方形上取 $\rho=1$、$\mu=0.01$。顶盖沿 x 方向的速度为 $16x^2(1-x)^2$ 在顶点和边中点的二次插值，其余壁面静止。4×4 网格用于非线性回归，不能据此断言网格无关。
- 将 `dt: 0.1` 和 `steps: 2` 作为两个顶层字段加入方腔 YAML，即可从静止推进两步。只输出最后一个收敛时间层。

## 输入和输出

`points` 与 `cells` 使用[原有多边形编号](README.md)，均从零开始。必须给出 `model`（`stokes` 或 `navier_stokes`）、正的 `density` 和 `viscosity`。使用 SI 制时坐标单位为 m，速度为 m/s，密度为 kg/m³，动力黏度为 Pa·s，压力为 Pa。

| 字段 | 约定 |
| --- | --- |
| `velocity` | 每个边界顶点恰好一个 `[id, ux, uy]`，包括孔洞边界 |
| `midpoints` | 可选 `[i, j, ux, uy]`，边端点顺序不限。缺省取两端速度的算术平均 |
| `force` | 可选常体力密度 `[fx, fy]`，默认零，单位 N/m³ |
| `dt`、`steps` | 成对指定正时间步长和正整数步数，使用后向欧拉。省略时求稳态 |
| `max_iterations`、`tolerance` | 每步最多 20 次 Newton 更新，默认绝对容差 1e-10 |

离散边界总通量按二次迹精确积分，净通量不相容时拒绝计算。压力按面积加权均值归零。每次更新后检查自由动量方程与全部连续方程组成的原始残量，并单独检查全域散度的 $L^2$ 范数。两项分别与给定的绝对容差比较，对有量纲或大尺度问题应先考虑归一化。默认 PETSc 使用顺序 AIJ 和直接 LU，命令末尾可追加 KSP 选项。线性更新还要通过原矩阵残量检查。

VTU 保留每条边的共享中点。`velocity` 存储顶点和中点的直接自由度，显示软件的面内插值不等同于虚速度。`pressure` 为单元平均压力，`pressure_gradient` 是物理坐标梯度，`divergence_l2` 是各单元虚速度散度的积分范数。C++ 入口见 [vem_flow.hpp](../../include/eonsim/vem_flow.hpp)，可传入空间变化的体力和时间不变的边界函数。

## 验证

[局部算子](../../tests/verify_vem_flow_element.cpp)用独立边积分检查二次多项式、压力散度配对、质量和黏性、稳定化、对流功与切线。[全局测试](../../tests/verify_vem_flow.cpp)分别使用稠密参考解和 PETSc 求解同一组问题，包括非零对流制造解、时间层推进、净通量拒绝和零更新拒绝。

制造解另用三层三角形、四边形和八边形组成的混合网格检验。时间自收敛测试在固定 4×4 网格上，以无滑移封闭方腔中的解析无散涡旋为初值，在 0.1 s 时比较 8、16、32、64 步所得的速度迹向量。后两组观测阶应处于 0.90 到 1.10 之间。

不依赖 PETSc 的两项测试可单独编译运行

```sh
mkdir -p build
g++ -std=c++17 -O3 -DNDEBUG -Iinclude src/fem/vem.cpp src/fem/vem_flow_element.cpp tests/verify_vem_flow_element.cpp -o build/element
build/element
g++ -std=c++17 -O3 -DNDEBUG -Iinclude src/fem/vem.cpp src/fem/vem_flow_element.cpp src/mesh/vem_mesh.cpp src/physics/vem_flow.cpp tests/verify_vem_flow.cpp -o build/flow
build/flow
```

理论和本地实测详见[离散说明](../../website/drafts/vem-flow-p2.md)。当前未覆盖自然出流、对流占优附加稳定化、曲边、三维多面体、ALE、FSI 或分布式求解。

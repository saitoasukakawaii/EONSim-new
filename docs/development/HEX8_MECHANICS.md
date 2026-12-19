# 原生 Hex8 流体与固体求解

在 Gmsh 文件中使用 **Hex8 体单元和 Quad4 外表面**。独立 `fluid` 和 `solid` 读取网格时自动选择单元，不需要增加 YAML 开关。体单元在分区、装配和输出时都保留八个节点。在 ParaView 中可以核对体单元类型 12 和边界类型 9。

| 入口 | 本次支持 | 验证重点 |
| --- | --- | --- |
| `fluid` | 固定网格，稳定化 Q1/Q1 Stokes、稳态及瞬态不可压 Navier–Stokes | 管道流量、压力、通道加密、畸变面、双进程 COO 装配、BDF2 重启 |
| `solid` | Q1 线弹性、可压缩 Neo-Hookean，静力与卸载动力学 | 位移、反力、能量、一致质量、有限变形、广义 α 重启 |
| `scalar3d` | 沿用[原有离散与混合规则](SCALAR_3D.md) | 本次没有改变标量方程 |

## 跑通两个算例

以下命令在仓库根目录执行，假定已按项目要求配置 MPI、PETSc、METIS、HDF5 和 yaml-cpp。已有 Release 可执行文件时可跳过构建。示例网格由 Python 标准库生成。

```bash
cmake --preset release -DBUILD_TESTING=ON
cmake --build --preset release --target eonsim verify_hex_fluid_element verify_hex_solid_element
exe=build/release/eonsim
python3 cases/hex8/generate_pipe.py --refinement 2
"$exe" -case cases/hex8/pipe.yaml
python3 cases/scalar3d/generate.py --kind hex --version 4.1 --subdivisions 2 --output cases/hex8/bar.msh
"$exe" -case cases/hex8/extension.yaml
```

在 `results/hex8/` 下打开 `pipe.vtu` 的速度和压力场，以及 `extension.vtu` 的位移场。带 `_boundary` 的文件是边界面。将 `--refinement` 改为 4 可生成 6144 个单元的圆管网格。生成新网格后，重新做分区。

```bash
"$exe" -case cases/hex8/pipe.yaml -prepare build/hex8-pipe-2 -parts 2
mpiexec -n 2 "$exe" -case cases/hex8/pipe.yaml -partition build/hex8-pipe-2 -output results/hex8/pipe-mpi.vtu
ctest --test-dir build/release --output-on-failure -R '^hex_(fluid_element_jacobian|solid_element_jacobian|boundary_verification|mechanics_verification|pipe_verification)$'
```

### 圆管流量

[直管输入](../../cases/hex8/pipe.yaml)沿正 z 轴，半径 5 mm，长度 20 mm，压降 0.2 Pa，动力黏度 0.004 Pa·s。壁面无滑移。端面施加解析解对应的完整牵引，包含法向压力和切向黏性应力。若替换为纯压力边界，端部流场会改变。

解析流量为 `π R⁴ Δp / (8 μ L) = 6.13592315 × 10⁻⁷ m³/s`，轴心速度为 `0.015625 m/s`。日志的 `outward_flow` 以流出为正，入口取负值。比较每个端面上的 `mean_pressure` 之差、出口流量和中截面轴心速度。圆截面用内接多边形离散，误差同时包含几何和有限元离散误差。

### 受拉直杆

[直杆输入](../../cases/hex8/extension.yaml)使用 2 m × 1 m × 1 m 的长方体，弹性模量 100 Pa，泊松比 0.3，右端沿 x 方向施加 1 Pa 牵引。三个坐标零面各约束法向位移。解析位移为 `(0.01x, −0.003y, −0.003z)`，右端位移为 0.02 m，支座合反力为 −1 N。

## 自有网格

- 使用 Gmsh 2.2 或 4.1 ASCII，一阶体和外表面分别用元素类型 5 和 3。每个单元和外表面都需要一个正的物理标签。共形内面由相邻体单元共享，避免重复标为外表面。
- 自定义几何请显式提供 `boundaries`，并覆盖全部外表面标签。省略时启用内置单位立方体基准。闭合速度边界需要给定 `pressure_gauge` 或 `pressure_normalization: mean`，所有速度边界还需满足离散净通量相容性。
- 在同一分区上使用 `-checkpoint`、`-stop_after` 和 `-restart`。几何、单元连接、物理标签和模型参数参与重启匹配。分区文件用 HDF5，结果输出用 ASCII 或二进制 VTU，MPI 用 PVTU 索引。
- 后续[通用体单元装配](VOLUME_FE.md)已支持独立流体和固体、给定运动的 ALE 使用 Tet4、Pyramid5、Prism6、Hex8 及其共形混合网格。单体 FSI 仍使用 Tet4。标量高阶 Hex 功能不适用于 Hex20/27 流体和固体。
- 验证范围为小算例。大变形单元的当前构形必须保持正 Jacobian。对近不可压缩材料，位移型 Q1 可能发生体积锁死。细长或严重畸变网格、高雷诺数流动和复杂血管几何需要额外的网格与时间步收敛验证。

## 锁定环境复现

源码提交为 `4c6ad91`。[验证记录](../research/data/hex8-mechanics/verification.json)中的 `tests` 可直接作为显式选测列表。在 Linux 仓库根目录执行以下命令。验收脚本会检查依赖哈希、CTest 名称和运行时链接。

```bash
state="$PWD/.cloud"
bash scripts/cloud/restore.sh 3.23.7 "$state"
bash scripts/cloud/run.sh 3.23.7 release explicit "$state" "$PWD/docs/research/data/hex8-mechanics/verification.json"
```

本轮 16 项选测全部通过。三个直管网格分别含 96、768、6144 个单元，流量相对误差依次为 14.42%、3.53%、0.87%。最细网格的端面均压差为 0.19434 Pa，相对给定压降仍低 2.83%。[实现推导与验证范围](../../website/drafts/hex8-mechanics.md)

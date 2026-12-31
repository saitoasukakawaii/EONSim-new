# 用一阶虚拟元求解二维多边形问题

本页介绍标量及固体静力入口。不可压缩流体使用 [二阶流体 VEM](FLOW.md) 的独立入口和速度边界格式。

`eonsim-vem` 是 EONSim 的 C++17 单进程入口。它沿用项目的 PETSc 实数双精度后端和 YAML、VTU 依赖。构建前按[项目说明](../../README.md)准备发布环境。在仓库根目录执行下列命令。

```sh
cmake --preset release -DBUILD_TESTING=ON
cmake --build --preset release --target eonsim-vem verify_vem_element
ctest --preset release -R '^vem_' --output-on-failure
build/release/eonsim-vem cases/vem/poisson.yaml poisson.vtu
build/release/eonsim-vem cases/vem/elasticity.yaml elasticity.vtu
build/release/eonsim-vem cases/vem/thermal.yaml thermal.vtu
```

三个输入采用同一块 2 × 1 的板，含一个五边形和两个四边形，6 号点在域内。用 ParaView 查看 VTU，选择 Surface With Edges 可见原始多边形。以下各式沿用输入坐标和统一单位制。

| 算例 | 边界与解析结果 | 主要检查 |
|---|---|---|
| [泊松](poisson.yaml) | 左边规定值，其余边给定通量，解为 `1 + 2x − 3y` | 节点 `u` 和单元 `gradient = (2,−3,0)` |
| [平面应力](elasticity.yaml) | 右拉 1000，左缘水平位移 0.0001，左下角竖向固定 | `displacement = (0.0001 + 0.001x, −0.00025y, 0)`，`stress = (1000,0,0)` |
| [自由热膨胀](thermal.yaml) | 左缘 60，其余绝热，参考温度 20，仅消除刚体模态 | `temperature = 60`，位移为坐标的 0.0004 倍，各应力为零 |

## 自定义输入

一份 YAML 文档描述一个边连通平面域，可带孔。映射不接受重复键和未知键。所有节点、单元和分量从 0 起算。

- `points` 按编号列出 `[x,y]`。每个 `cells` 条目沿简单多边形边界列出顶点，不重复首点。允许顺、逆时针混合、同向共线分段和可见核有内域的凹形。相邻单元必须共享整条边和编号。细边在粗边中部接入时，把交点同时加入两侧连通表。
- `model: poisson` 要求正 `conductivity`，求解 −div(k∇u) = f。`model: plane_stress` 或 `plane_strain` 要求 `young > 0`、`−1 < poisson < 0.5`，求解 −div(σ) = b。均为各向同性常系数、单位厚度。
- `dirichlet` 每行 `[顶点,分量,值]`。标量只允许 0，位移分量 0、1 分别沿 x、y。标量至少固定一点。位移必须消除两种平移和一次旋转，例如固定左下角的两个分量，再固定左上角的水平分量。
- `source` 可选，标量取 `[f]`，弹性取 `[bx,by]`，常量按单元面积均摊到各顶点。`traction` 可选，标量给 `[i,j,k∇u·n]`，弹性给 `[i,j,tx,ty]`。边必须在外轮廓或孔周上，端点顺序任意。牵引是全局分量的密度，边长只乘一次。未指定的自然边界取零。
- 仅 `plane_stress` 可选 `thermal`，包含 `conductivity`、`expansion`、`reference`、`dirichlet`，可选 `source` 和 `flux`。这里 `flux` 与标量 `traction` 同号，取 k∇T·n。先求温度，以各单元顶点温升的算术平均计算各向同性热应变，再求位移。力学不会反过来改变温度。

输出中 `stress` 的三个分量按 xx、yy、xy 排列，属于单元常量。不要将其解释成空间向量或节点平均应力。平面应变没有输出 σzz。末尾可追加 PETSc 选项，默认 CG/Jacobi，线性系统以真实残量复核收敛。程序会拒绝多 rank、退化网格、约束不足和非有限输入。求解失败时不写新结果。

## 适用边界

本入口单独使用变长多边形连通表，保持原 `eonsim` 的 Gmsh、FEM、重启文件与 FSI 路径不变。当前未实现网格自动修复、近不可压混合元、三维、多材料、动力学、接触、超弹性和 MPI 分区求解。单元公式见[源码笔记](../../docs/research/VEMHUB_CODE.md)，实测见[验证记录](../../docs/research/data/vem-01/README.md)。

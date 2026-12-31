# 让求解器从网格识别一阶三维单元

源码 `86b0939`。算例继续指定物理方程、材料、边界、初值和求解器。只要区域与边界标签的含义一致，替换 `mesh` 或用 `-mesh` 覆盖路径即可切换网格，YAML 无需指定单元类型。求解开始时，根进程打印各类体单元的全局数量。

## 同一张网格，四个算例

在仓库根目录运行。下面以已构建的 Release 程序为例。网格生成器只依赖 Python 标准库。

```bash
exe=build/release/eonsim
python3 cases/mechanics/generate.py
"$exe" -case cases/mechanics/shear.yaml
"$exe" -case cases/mechanics/extension.yaml
"$exe" -case cases/mechanics/ale.yaml
"$exe" -case cases/mechanics/poisson.yaml -diagnostics full
```

默认生成单位立方体 `cases/mechanics/mixed.msh`，含 126 个节点、133 个体单元和 120 个外表面。运行时应看到 `volume_cells Tet4=48 Pyramid5=6 Prism6=48 Hex8=31`。区域 10 覆盖体域。标签 1 至 6 顺序对应 x、y、z 三个方向的下、上边界。结果在 `results/mechanics/` 中。

| 算例 | 可独立检查的结果 |
| --- | --- |
| [剪切流](../../cases/mechanics/shear.yaml) | 速度为 `(y,0,0)`，压力为 2。两端带符号外向流量分别为 −0.5 和 0.5 |
| [单轴受拉](../../cases/mechanics/extension.yaml) | 杨氏模量 100、泊松比 0.3、单位拉力，位移为 `(0.01x, -0.003y, -0.003z)` |
| [给定剪切运动](../../cases/mechanics/ale.yaml) | 网格位移为 `(0.2ty,0,0)`，流体和网格速度相同，三步后 t=0.12 |
| [Poisson](../../cases/mechanics/poisson.yaml) | `u=1+x+2y+3z`，体积为 1，积分为 4。可加 `-inspect` 查看识别结果和实际离散空间 |

也可以生成别的网格。生成器接受 `tet`、`hex`、`prism`、`pyramid`、`mixed` 和 `hybrid`。其中 `mixed` 使用三种体单元，默认的 `hybrid` 再加入金字塔。下面先替换网格，再对默认混合网格做两进程计算。每个 MPI 进程只读本地分区。

```bash
python3 cases/mechanics/generate.py --kind prism --output results/mechanics/prism.msh
"$exe" -case cases/mechanics/shear.yaml -mesh results/mechanics/prism.msh -output results/mechanics/prism.vtu
"$exe" -case cases/mechanics/shear.yaml -prepare results/mechanics/parts -parts 2
mpiexec -n 2 "$exe" -case cases/mechanics/shear.yaml -partition results/mechanics/parts -fluid_coo -output results/mechanics/mpi.vtu
```

## 网格约定

| 体单元 | Gmsh | VTK | 形函数与相邻面 |
| --- | ---: | ---: | --- |
| Tet4 四面体 | 4 | 10 | P1，四个三角形 |
| Pyramid5 四棱锥 | 7 | 14 | 折叠坐标，双线性底面与四个线性三角形侧面 |
| Prism6 三棱柱 | 6 | 13 | 三角形 P1 乘轴向 P1，两个三角形与三个四边形 |
| Hex8 六面体 | 5 | 12 | 三线性 Q1，六个四边形 |

- 使用 Gmsh 2.2 或 4.1 ASCII，遵循 Gmsh 节点顺序。每个体单元和 Tri3、Quad4 外表面都要有一个正的物理标签。自有几何需要给出相应的边界条件和材料。内置通道与杆件的默认约束只适用于约定的几何。
- 共形内面必须完整配对。一个四边形直接接两个三角形会被拒绝。网格生成时可用 Pyramid5 等匹配两侧面型。求解器保留原连接、全局 ID 和标签，不自动剖分体单元、插入过渡层或线性化高阶网格。
- 多进程运行需要先分区。HDF5 分区包和同分区重启沿用既有流程。一般三维混合网格采用 ASCII 或二进制 VTU / PVTU 输出。并行 HDF5/XDMF 结果格式没有扩展到混合体网格。
- 适用范围为独立流体、线弹性与[三维被动超弹性固体](../../README.md#三维固体材料)、给定运动的 ALE、Poisson 和一阶 `scalar3d`。标量 Hex Q2/Q3 维持专用路径。[单体 FSI](FSI_VOLUME_ELEMENTS.md)支持这四类单元的共形耦合，保留原生体单元和三角形、四边形界面。

## 离散层和物理层的分工

[批处理](../../include/eonsim/mechanics_cells.hpp)只在准备几何时按单元类型分组。连续数组内的节点数在编译期确定。每个单元仍引用输入网格中的原始位置，COO 偏移、材料与历史使用相同的原索引。分区按完整共用面构造邻接关系。

[体积分](../../include/eonsim/volume_fe.hpp)提供形函数、物理梯度、必要的二阶导数和体积权重。[面积分](../../include/eonsim/mechanics_faces.hpp)提供外法向、面形函数和面积权重。流体、固体、运动延拓和 Poisson 使用这些信息。仿射 Tet4 保留解析矩与常梯度计算。映射单元预先列出参考积分点，独立场体积分采用每方向四点的规则。FSI 流体使用单独的紧凑积分规则，选项 `-fsi_mapped_high_order` 切换至 64 点。仅请求固体残量时跳过切线计算。

固定网格流体保持已校准的 Tet4 长度定义。映射单元按逆映射度量计算输运和黏性尺度，三棱柱用三个对称的重心坐标梯度。原有 `stabilization_tau` 显式设置优先。非仿射单元的黏性强残量包含几何映射二阶导数。方法与局限见[推导草稿](../../website/drafts/volume-fe-dispatch.md)。

## 数值验收

锁定 PETSc 3.23.7、Open MPI 5.0.8、GCC 15.3.0、OpenBLAS 0.3.34。Linux Release 独立干净构建的 46 项 CTest 全部通过，另有 9 个 Python 文件共 105 项通过。新增混合算例用 1、2 个 MPI 进程。选测包含原有 Tet4 单体 FSI，部分既有测试使用 4 个进程。[数值记录](../research/data/volume-fe/verification.json)保存源码、二进制和锁文件哈希、选测名称、误差和计时。

- 混合剪切流节点速度与压力合并误差小于 7.17×10⁻¹⁵，双材料固体最大位移误差小于 3×10⁻¹⁷。给定剪切 ALE 最大场误差小于 2.13×10⁻¹⁴。Gmsh 4.1 混合网格的 Robin 扩散算例最大节点误差小于 1.69×10⁻¹²。
- 验证包含全部流体和固体局部切线列、三棱柱节点循环重排、固体材料标签、两种外表面、变长 COO、同分区重启和非法输入。倒置四棱锥、折叠的 ALE 试算几何和不支持的高阶网格都应被拒绝。
- 对二次 Poisson 解 `1+x+2y+3z+x²+2y²+3z²`，三级混合网格的 L² 收敛阶为 1.995、2.000，H¹ 半范数收敛阶为 0.986、0.996。

| 各方向划分数 | L² 误差 | H¹ 半范数误差 |
| ---: | ---: | ---: |
| 4 | 0.0646542 | 0.533095 |
| 8 | 0.0162240 | 0.269097 |
| 16 | 0.00405578 | 0.134897 |

### 混合网格稳态通道流

另用内置通道边界检查非线性流动。速度解析解为 `u_x=y(1-y)/2`，流量为 1/12，目标压降为 1。首尾截面都施加插值后的速度剖面，压力在原点定标。相等的进出口流量仅说明流量平衡。端面均压差、速度误差和流量偏差需分别检查。

| 各方向划分数 | 体单元数 | 进、出口流量 | 端面均压差 | 速度 L² 诊断值 | 散度 L² |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 133 | 0.07812500 | 0.720680 | 0.0106674 | 0.0190224 |
| 8 | 1813 | 0.08203125 | 0.867248 | 0.00364384 | 0.00860229 |
| 12 | 7333 | 0.08275463 | 0.916036 | 0.00184217 | 0.00507972 |

最细一级的流量相对误差为 0.69%，压降仍偏低 8.40%。速度 L² 取求解器原生求积诊断。实际压力敏感场景仍须做网格、时间步和稳定化敏感性分析。这些小算例没有验证复杂血管和多节点大规模性能。

```bash
mkdir -p results/mechanics
cat > results/mechanics/channel.yaml <<'EOF'
mesh: mesh.msh
output: channel.vtu
fluid: {mode: steady, density: 1, viscosity: 1, pressure_drop: 1}
solver: {relative_tolerance: 1.e-10, absolute_tolerance: 1.e-12, maximum_iterations: 30}
EOF
for n in 4 8 12; do
  path="results/mechanics/channel-$n"
  python3 cases/mechanics/generate.py --kind hybrid --n "$n" --output "$path.msh"
  "$exe" -case results/mechanics/channel.yaml -mesh "$path.msh" -output "$path.vtu" -solver_report
done
```

## 重构前后耗时

基准是 `4c6ad91` 已验证的纯 Tet4、纯 Hex8 求解器。两版使用相同锁定环境，在 i9-12900K 的 WSL Ubuntu 24.04 中固定到同一个逻辑核，单进程、单线程。每组预热一对后交替执行。512 节点每组 10 对，1331 节点每组 6 对。比较稳态通道流和固体卸载的初始静力加三个时间步。相对容差为 10⁻¹⁰，绝对容差为 10⁻¹²。两版所有记录的非线性迭代、线性迭代和 Jacobian 装配次数相同。按原节点 ID 对齐后，场量最大绝对差小于 5.56×10⁻¹⁴。

表中求解时间为每次运行各步 `solve_seconds` 之和的中位数，单位为毫秒。各列分别计算中位数变化，负值表示耗时下降。进程时间包含启动、读网格和写结果。

| 节点 | 算例 | 旧求解 ms | 新求解 ms | 求解变化 | 装配变化 | 线性求解变化 | 进程变化 |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | Tet4 流体 | 86.03 | 82.38 | -4.25% | -19.58% | -0.09% | -0.39% |
| 512 | Tet4 固体 | 59.66 | 61.62 | +3.29% | +2.29% | +2.94% | +0.13% |
| 512 | Hex8 流体 | 271.17 | 202.83 | -25.20% | -40.64% | +8.60% | -23.58% |
| 512 | Hex8 固体 | 248.54 | 119.90 | -51.76% | -70.27% | +2.40% | -42.72% |
| 1331 | Tet4 流体 | 323.91 | 337.58 | +4.22% | -18.78% | +8.70% | +6.03% |
| 1331 | Tet4 固体 | 233.35 | 219.29 | -6.02% | -2.43% | -5.97% | -7.50% |
| 1331 | Hex8 流体 | 906.92 | 664.14 | -26.77% | -44.69% | -2.16% | -24.33% |
| 1331 | Hex8 固体 | 781.24 | 402.20 | -48.52% | -70.08% | -2.42% | -51.17% |

Tet4 流体单元计算时间在两种规模下均降低约一半。1331 节点时线性求解用时增长，整体求解时间增加 4.22%。512 节点的 Tet4 固体也有 3.29% 的增长。保留这些观测差异，尚不能由小样本推断所有规模的加速比。旧版无法求解同一混合网格，因此这里没有混合网格的新旧加速比。

## 复现选测和计时

从仓库根目录执行，验证清单随文档提交。对源码提交单独复现时先从文档提交导出清单。性能脚本要求新建计时目录和两个已编译程序，运行前在同一个锁定环境中设置好 MPI 和动态库路径。

```bash
state="$PWD/.cloud"
bash scripts/cloud/restore.sh 3.23.7 "$state"
bash scripts/cloud/run.sh 3.23.7 release explicit "$state" "$PWD/docs/research/data/volume-fe/verification.json"
exe="$PWD/build/cloud-3.23.7-release/eonsim"
# 将 OLD 指向用相同锁编译的 4c6ad91 可执行文件。
python3 benchmarks/kernels/compare_volume_refactor.py --baseline "$OLD" --candidate "$exe" --n 7 --repeats 10 --work results/paired-7
python3 benchmarks/kernels/compare_volume_refactor.py --baseline "$OLD" --candidate "$exe" --n 10 --repeats 6 --work results/paired-10
```

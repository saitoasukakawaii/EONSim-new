# P0 和 P1 有限元特化与求解性能

基线 `34c2907`，优化源码 `0d7f51e`。测试比较独立流体、二维标量、一阶三维标量和高阶六面体标量。给定运动的 ALE 参加回归，单体 FSI 不在本次性能比较范围。

## 代码变化

- [三维标量](../../src/physics/scalar3d.cpp)按输入顺序合并连续同型单元，按 Tet4、Pyramid5、Prism6、Hex8 选择固定节点数。每种形状的[参考基表](../../include/eonsim/scalar3d_element.hpp)首次访问时建立一次，逐点映射，不存每个单元的 64 点数组。固定体几何在装配前认证，均值和误差计算复用认证结果。Tet4 保留 64 点 Duffy 积分，仅复用常梯度和行列式。边界积分仍用原路径。
- [流体](../../src/physics/fluid.cpp)和[给定 ALE](../../src/physics/ale.cpp)在遍历单元前根据 Jacobian 请求选择 [VolumeKernel](../../include/eonsim/fluid_element.hpp)。Hex8 纯残量的局部返回值由 8448 B 降至 256 B。公开运行期接口保留纯残量时返回零切线的约定，COO 原顺序不变。
- [二维标量](../../src/physics/scalar_assembly.hpp)把每积分点的自由度分派外提至每个体单元和边，分别特化 3/4/6 与 2/3 个自由度。工作区内从零开始的对称体矩阵只累加上三角，单元完成时再镜像一次。仅更新载荷时不改缓存矩阵。单点 API 仍能在任意既有矩阵上逐点加和。
- [高阶 Hex](../../src/physics/scalar_hex_element.cpp)按每方向 2/3/4 个节点特化体、面正反向张量收缩，以固定步长读取转置。保留每个输出的加法顺序。Q2/Q3 的 [MatShell](../../src/physics/scalar_hex.cpp) 在进入单元循环前选择长度，Q1 几何参考基表共享，Jacobi 对角直接累加。保留显式装配路径作为对照。

## 比较方法

单机 i9-12900K，WSL Ubuntu 24.04.2，GCC 15.3.0，C++17 Release，锁定的 PETSc 3.23.7 实数双精度、Open MPI 5.0.8、OpenBLAS 0.3.34。两个版本均使用相同配置和输入，单进程、单线程，固定到 Linux 逻辑核 2。每例先预热一对，随后交替先后顺序测量 16 对。分别取两版各列中位数，变化率为 `100 × (优化后中位数 / 基线中位数 − 1)`。负值为耗时下降。更快的对数按同一对中优化后更快计算，小差异不宜外推。

- **单元耗时**取局部累计值。三维一阶计体单元几何认证、积分和局部矩阵/载荷。二维计局部装配回调，含边界和本地检查。高阶 Hex 部分装配计体几何积分数据、源项、载荷和对角。流体计原生 `kernel_seconds`，含纯残量和带切线两种回调。四种口径各自前后对照，不能跨行解释为相同工作量。
- **求解总耗时**从网格校验完毕到求解器返回，含空间与几何准备、局部装配、全局插入、预条件和迭代。高阶 Hex 计至 KSPSolve 返回并取得迭代数。不计求解后另做的场诊断和写文件。
- **进程耗时**从启动到退出，另含 MPI/PETSc 初始化、读网格、物理诊断、VTU 输出和清理。单元计时与整体计时有包含关系，不能相加。
- **精度**逐对核对网格坐标、连通性和整数标识，比较全部标量自由度，或速度、压力和动量残量。检查解析误差、真残量或流量等诊断及每次迭代数。对照脚本遇到非有限输出、未收敛、计数变化或场和诊断最大绝对差超过 `1e-10` 即停止。未放宽程序原有的验收条件。

标量解 `−div(k grad u)=f`。二维用变形单位方形、左边与下边 Dirichlet、右边 Robin、上边 Neumann，P1/Q1 使用二次制造解，P2 使用正弦解。三维单位立方体全 Dirichlet，`k=1.3`，混合一阶用二次解，Q2/Q3 用仿射函数加三方向正弦之积。流体为单位立方体稳态通道流，密度、黏度和目标压降均为 1，解析轴向速度为 `y(1−y)/2`。相对和绝对容差分别为 `1e-10`、`1e-12`，最大迭代设置为标量 1500、流体 30。具体输入、网格 SHA-256、逐轮计时与残量见[记录](../research/data/fe-specialization/paired.json)。

## 结果

**三维混合一阶标量**的局部体积分和完整求解在 16 对中均更快。二维 P2 局部装配也有改善，但整体求解只有 9 对更快。纯 Tet4 和纯 Hex8 流体的总耗时中位数增加，局部纯残量收益不足以保证通道流整体加速。

### 计时

单位为毫秒。箭头左侧为基线，右侧为优化版。点数为 VTU 输出点数，包含高阶场节点。高阶 Hex 的单元列为准备成本，反复调用的算子耗时另列。

| 算例 | 单元 / 点 | 单元耗时 | 单元变化 | 求解总耗时 | 求解变化 | 求解更快 | 进程耗时及变化 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 三维混合一阶 | 3949 / 1332 | 31.597 → 17.888 | -43.39% | 39.439 → 25.050 | -36.48% | 16/16 | 208.190 → 142.290 (-31.65%) |
| 二维 Tri3/Quad4 | 6144 / 4225 | 4.284 → 4.033 | -5.86% | 27.986 → 27.876 | -0.40% | 8/16 | 130.036 → 136.042 (+4.62%) |
| 二维 Tri3/P2 | 2592 / 5329 | 3.305 → 2.736 | -17.22% | 42.580 → 41.877 | -1.65% | 9/16 | 134.135 → 134.722 (+0.44%) |
| Hex Q2 | 512 / 4913 | 20.940 → 20.803 | -0.66% | 73.925 → 71.011 | -3.94% | 10/16 | 187.897 → 183.467 (-2.36%) |
| Hex Q3 | 216 / 6859 | 10.048 → 9.639 | -4.07% | 62.230 → 60.849 | -2.22% | 12/16 | 159.780 → 162.424 (+1.65%) |
| Tet4 流体 | 3072 / 729 | 5.433 → 5.315 | -2.17% | 154.691 → 157.997 | +2.14% | 5/16 | 238.628 → 242.138 (+1.47%) |
| Hex8 流体 | 512 / 729 | 185.249 → 186.742 | +0.81% | 361.477 → 368.328 | +1.90% | 7/16 | 460.948 → 468.309 (+1.60%) |
| 混合流体 | 1813 / 730 | 130.718 → 130.073 | -0.49% | 293.799 → 288.646 | -1.75% | 10/16 | 386.573 → 381.277 (-1.37%) |

### 数值精度

全部 128 个计时对照和 8 个预热对照中，已比较的场和诊断最大绝对差均为 0，迭代次数完全一致。下表每项数值为两版共有值。标量列为 L² 误差、H¹ 半范数误差、真残量及 KSP 次数。流体列为速度 L² 误差、端面均压差、非线性残量及 SNES 次数。流体每次求解各有 3 次线性迭代。端面均压差目标为 1，仍有网格离散误差。

| 算例 | L² 误差 | 标量 H¹ 半范误差或流体压差 | 残量 | 迭代 |
|---|---:|---:|---:|---:|
| 三维混合一阶 | 5.164609e-3 | 9.974981e-2 | 7.61818e-9 | 42 |
| 二维 Tri3/Quad4 | 1.082997e-4 | 2.016300e-2 | 3.80987e-9 | 253 |
| 二维 Tri3/P2 | 6.062855e-6 | 1.674793e-3 | 3.82598e-11 | 413 |
| Hex Q2 | 2.121042e-4 | 1.107226e-2 | 1.63788e-9 | 23 |
| Hex Q3 | 1.210404e-5 | 8.689520e-4 | 1.87091e-9 | 46 |
| Tet4 流体 | 4.598437e-3 | 0.76406007 | 9.19010e-17 | 3 |
| Hex8 流体 | 2.570975e-3 | 0.87233617 | 1.53020e-16 | 3 |
| 混合流体 | 3.643840e-3 | 0.86724846 | 1.30589e-16 | 3 |

另用两版未插入探针的正式可执行文件各跑一次这 8 个算例。每例的两份 VTU 以及优化计时版第 0 对的 VTU 都逐字节一致。给定剪切 ALE 在 133 单元混合网格上走 3 步到 t=0.12，两版 VTU 同样逐字节一致，末步速度最大误差为 0，网格位移最大误差约 2.56e-15。见[环境与核对记录](../research/data/fe-specialization/confirm.log)。

### 高阶 Hex 部分装配

| 算例 | 局部应用次数 | 累计单元算子 ms | 算子更快 | 求解与真残量检查 ms |
|---|---:|---:|---:|---:|
| Hex Q2 | 24 | 15.342 → 13.923 (-9.25%) | 12/16 | 27.884 → 26.252 (-5.85%) |
| Hex Q3 | 47 | 13.810 → 10.706 (-22.48%) | 16/16 | 30.003 → 28.116 (-6.29%) |

单元算子包括一次非齐次边界提升和迭代期间的局部 gather、张量收缩、scatter，不含 ghost 同步和求解结束后的真残量乘法。末列为原生 `solve_seconds_max`，包含真残量检查和计时输出。与第一张表中的求解总耗时起止不同。Q3 的算子降幅较大，求解仍含几何准备、图和预条件等成本。

### 流体回调

| 网格 | 纯残量核 ms | 残量与切线核 ms | SNES 装配 ms | 线性求解 ms |
|---|---:|---:|---:|---:|
| Tet4 流体 | 1.618 → 1.489 (-7.93%) | 3.780 → 3.871 (+2.42%) | 23.720 → 24.465 (+3.14%) | 128.018 → 128.810 (+0.62%) |
| Hex8 流体 | 36.556 → 36.009 (-1.50%) | 148.325 → 150.647 (+1.57%) | 191.608 → 194.373 (+1.44%) | 141.816 → 144.208 (+1.69%) |
| 混合流体 | 31.010 → 29.727 (-4.14%) | 100.340 → 100.327 (-0.01%) | 142.931 → 142.245 (-0.48%) | 134.310 → 127.306 (-5.22%) |

每次有 5 次纯残量、3 次带切线的全网格评价。流体原生单元报告累计到回调全部结束。SNES 的装配计时在末次物理验收回调前冻结，含 PETSc 处理，因此不能从两列相减反推插入成本。各列分别取中位数。Tet4 线性求解约占总时间的八成。Hex8 带切线核远慢于纯残量核。两者的整体时间分别有 5/16 和 7/16 对缩短。混合流体整体 10/16 对缩短，线性求解也有波动。三个流体算例都不能由本次记录推断稳定的整体加速。

### 成本与试验过程

正式二进制由 5,762,728 B 增至 5,954,528 B，增幅 3.33%。首轮在核 0 上测 10 对，二维 P2 局部装配中位耗时增加 7.00%，高阶 Hex 准备时间也稍有增加。随后减少二维对称矩阵写入、复用 Hex 几何表并直接累加对角，同时拆开流体的两种回调计时。上面的最终比较全部使用核 2 的同一批 16 对数据，未拼接两轮最优值。[首轮记录](../research/data/fe-specialization/initial.json)仅用于定位问题，跨轮差异不可视为单项改动的因果测量。

正式版 SHA-256 从 `fd3fbc9b52563e40c7eb617820cac1e1bae7a163dfa4352cf60e53811a38f992` 到 `8e9eb36a5f6446d14f9e9320bc642f0ec7f9799b46c945871cfdc53e7770b13a`。计时版哈希单列于 JSON。

## 复现与证据

在已激活仓库锁定 PETSc 3.23.7 的 Linux 环境中，从有下列两个提交的仓库执行。脚本的 `--instrument` 只用于可丢弃的源码导出副本。测量版本与普通版本使用相同 Release 选项。本次实际构建在同一临时源码目录切换基线与补丁，每次保留二进制。下列命令用两个新目录便于独立复现。

```bash
set -euo pipefail
root=$PWD
work=$(mktemp -d)
tool="$root/docs/research/data/fe-specialization/compare.py"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export CC="$CONDA_PREFIX/bin/gcc" CXX="$CONDA_PREFIX/bin/g++"
export PETSC_DIR="$CONDA_PREFIX" LD_LIBRARY_PATH="$CONDA_PREFIX/lib"
export PKG_CONFIG_PATH="$CONDA_PREFIX/lib/pkgconfig" LIBRARY_PATH="$CONDA_PREFIX/lib"
export OMPI_MCA_btl=self,sm,tcp OMPI_MCA_pml=ob1
unset CFLAGS CXXFLAGS CPPFLAGS LDFLAGS
for rev in 34c2907 0d7f51e; do
    dir="$work/$rev"
    mkdir "$dir"
    git archive "$rev" | tar xf - -C "$dir"
    (
      cd "$dir"
      cmake --preset release -B build/release -DBUILD_TESTING=ON \
        -DEONSIM_VERIFY_LOCKED_RUNTIME=ON -DCMAKE_PREFIX_PATH="$CONDA_PREFIX" \
        -DMPIEXEC_EXECUTABLE="$CONDA_PREFIX/bin/mpiexec" -DEONSIM_BLAS_LAPACK_PROVIDER=OPENBLAS
      cmake --build build/release --parallel 8 --target eonsim
      cp build/release/eonsim "$dir/clean"
      if [ "$rev" = 0d7f51e ]; then
        cmake --build build/release --parallel 8 --target verify_scalar_operators verify_scalar3d_element \
          verify_scalar3d_mesh verify_scalar_hex_element verify_fluid_element verify_hex_fluid_element
        ctest --test-dir build/release -j 4 --output-on-failure -R '^(scalar3d_element|scalar3d_mesh|scalar3d_verification|generic_poisson_verification|scalar_hex_element|scalar_hex_verification|scalar_operator_oracles|scalar_assembly|scalar2d_space|scalar2d_time|scalar2d_failure|scalar_p2_verification|scalar_p2_time|scalar_p2_restart|scalar_affine_diffusion|scalar_affine_robin|scalar_time_reaction|scalar_time_robin|fluid_element_jacobian|hex_fluid_element_jacobian|generic_fluid_verification|generic_ale_verification|fluid_element_report|fluid_coo_verification|fluid_time_verification|ale_time_verification|ale_alpha_verification|fluid_verification|tagged_fluid_verification|hex_mechanics_verification|hex_boundary_verification)$'
      fi
      python3 "$tool" --instrument "$dir"
      cmake --build build/release --parallel 8 --target eonsim
    )
done
python3 "$tool" --base "$work/34c2907/build/release/eonsim" \
  --new "$work/0d7f51e/build/release/eonsim" --work "$work/final" --pairs 16 --cpu 2
```

[比较脚本](../research/data/fe-specialization/compare.py)保存各轮日志和 VTU，并写出 `summary.json`。如第 2 号逻辑核不可用，指定另一个允许的固定逻辑核并注明。脚本只适用于这里的稳态单进程算例。

实际选测分两轮。初版 [31 项](../research/data/fe-specialization/ctest.log)通过。随后更改二维对称矩阵处理、Hex 几何参考表和对角项，重新编译正式程序与相关测试并用以下过滤式跑了 [14 项](../research/data/fe-specialization/ctest2.log)。其中 13 项直接通过，`scalar_time_reaction` 要求空目录，检测到第一轮输出后在求解前退出。将旧目录保留到独立位置后，[单项复跑](../research/data/fe-specialization/ctest2-retry.log)通过。其余 17 项沿用第一轮证据。

```bash
ctest --test-dir build/release -j 4 --output-on-failure -R '^(scalar_hex_element|scalar_hex_verification|scalar_operator_oracles|scalar_assembly|scalar2d_space|scalar2d_time|scalar2d_failure|scalar_p2_verification|scalar_p2_time|scalar_p2_restart|scalar_affine_diffusion|scalar_affine_robin|scalar_time_reaction|scalar_time_robin)$'
# 仅本次复跑，已将上轮产生的 build/release/scalar_time_reaction 目录移至独立存档位置
ctest --test-dir build/release --output-on-failure -R '^scalar_time_reaction$'
```

以下命令以正式程序复核计时结果与剪切 ALE 输出。

```bash
for name in scalar3d-hybrid scalar2d-mixed scalar2d-p2 hex-q2 hex-q3 fluid-tet fluid-hex fluid-hybrid; do
    for rev in 34c2907 0d7f51e; do
        "$work/$rev/clean" -case "$work/final/$name/case.json" -output "$work/$name-$rev.vtu"
    done
    cmp "$work/$name-34c2907.vtu" "$work/$name-0d7f51e.vtu"
    cmp "$work/$name-0d7f51e.vtu" "$work/final/$name/new-0.vtu"
done
python3 cases/mechanics/generate.py --kind hybrid --n 4 --output "$work/mixed.msh"
for rev in 34c2907 0d7f51e; do
    "$work/$rev/clean" -case cases/mechanics/ale.yaml -mesh "$work/mixed.msh" -output "$work/ale-$rev.vtu"
done
cmp "$work/ale-34c2907.vtu" "$work/ale-0d7f51e.vtu"
```

兼容锁、Debug、全套 CTest 以及多节点性能均未运行。测试包含 1/2/4 rank 的相关数值场景，计时仅用 1 rank。

# 二维一阶虚拟元验证记录

源码基线 `9e0fa40d627bc93b255d7c9e2b54ed1ed0dcbcae`，实现 `a7f3f4579bf8da0c5e318129b3b43a9399180adf`，边界值修正 `c2781c2d235c482c26d32c7bfebc247e4d0f3d53`。保留[实测数值](results.txt)、[三份输入与算例命令](../../../../cases/vem/README.md)和[来源快照](../../VEMHUB_CODE.md)。原始 MAT、外部程序和论文不随仓库分发。

## 构建与测试

使用仓库 Linux 64 位主锁，GCC 15.3.0、CMake 4.4.5、Open MPI 5.0.8、PETSc 3.23.7 实数双精度、32 位 PetscInt、OpenBLAS。Release 构建，数值验收单进程、单线程。准备锁定前缀后，在仓库根目录运行。下列 BUILD 可改到独立构建目录。

```sh
export BUILD="$PWD/build/release"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cmake --preset release -B "$BUILD" -DBUILD_TESTING=ON -DEONSIM_VERIFY_LOCKED_RUNTIME=ON \
  -DCMAKE_PREFIX_PATH="$CONDA_PREFIX" -DMPIEXEC_EXECUTABLE="$CONDA_PREFIX/bin/mpiexec" \
  -DEONSIM_BLAS_LAPACK_PROVIDER=OPENBLAS
cmake --build "$BUILD" -j4 --target eonsim-vem verify_vem_element
ctest --test-dir "$BUILD" -V -R '^vem_' --output-on-failure
python3 -B tests/test_ci_selection.py
```

- `a7f3f45` 的 `vem_element`、`vem_polygon` 通过，CI 选测规则 51 项测试通过。局部刚度与直接矩阵乘法对比，同时检查投影幂等性、仿射再现、刚体模态、P1 等价、棋盘模态、顺逆序、凹形、几何尺度和非法输入。最大归一化误差 2.84217e−14。
- 外部泊松网格第一次检查时，规定值的最大偏差为 1.547e−12，未达到专项阈值 1e−12。KSP 的真实残量为 1.62527e−10，满足整体收敛门槛，单位对角约束行仍有迭代误差。经对称行列消元，约束行与自由行已经解耦。`c2781c2` 在原始真实残量验收后按输入恢复这些行，再传递温度或后处理，保留原求解残量。没有调低精度要求。
- 修正后重建 `eonsim-vem`，重新执行 `ctest --test-dir "$BUILD" -V -R '^vem_polygon$' --output-on-failure` 通过。八个正例包含两种热边界和三组加密网格，另有 13 个拒绝用例。约束值新增精确相等检查。未改变的局部核、选测规则及两组齐次位移约束的实测复用前一提交证据。另执行 `mpiexec -n 2 "$BUILD/eonsim-vem" cases/vem/poisson.yaml forbidden.vtu` 和 `"$BUILD/eonsim-vem" cases/vem/poisson.yaml failed.vtu -ksp_max_it 1`，按预期拒绝多进程和迭代失败，未写出新结果。
- 默认 CG/Jacobi，以 ‖Ax−b‖₂ ≤ max(1e−12, 1e−10 ‖b‖₂) 再核实，最多 1000 次迭代。没有运行全量回归、其他 PETSc 版本或多进程 VEM 求解。环境的双秩 runtime 检查只说明依赖可用。

### 制造解

采用单位正方形、k = 2、f = −8、u = x² + y²，边界取精确值。网格由交替镜像的畸变四边形和五边形构成。第一列误差只统计内部顶点，第二列是常投影梯度与解析梯度的面积积分二范数。误差积分用三角子区的二次精确求积，刚度始终按原多边形装配。

| 单元数 | 内点 RMS | 收敛阶 | 梯度 L² | 收敛阶 |
|---:|---:|---:|---:|---:|
| 96 | 0.00221331 | — | 0.0985217 | — |
| 384 | 0.000587384 | 1.9138 | 0.0495455 | 0.9917 |
| 1536 | 0.000149007 | 1.9789 | 0.0248357 | 0.9963 |

这只给出该组网格的实测收敛阶。内点 RMS 不等于连续场的 L² 范数。

## VEMhub 的六个外部算例

额外复核可在用户持有的网格上离线重做。将[八组示例表](../../VEMHUB_CODE.md)所列固定版本的 `VEM_Poisson`、`VEM_mechanics2D`、`VEM-spcae-time-dynamic` 三个目录放入同一个目录，另准备原版 `VEM-thermoelastic.zip`。仅转换使用外部 Python 的 SciPy/NumPy，求解器只用 C++。转换只读 node 和 elem，编号从 1 改为 0。转换后的六份输入已核对与实测文件逐字节相同。

```sh
D="$PWD/docs/research/data/vem-01"
# 将 SOURCE 指向三个仓库的父目录，ZIP 指向热弹性原归档，PY 指向有 SciPy 的 Python。
OUT="$(mktemp -d)"
"$PY" "$D/prepare.py" "$SOURCE" "$ZIP" "$OUT"
(
  set -e
  cd "$OUT"
  for name in poisson cook nonconvex thermal1 thermal2 thermal3
  do
    "$BUILD/eonsim-vem" "hub-$name.yaml" "hub-$name.vtu"
  done
  python3 "$D/check_hub.py"
  python3 "$D/check_thermal.py"
)
```

- 泊松方形 66 点、32 单元，修正后规定值误差为零。相对理想 u = x 的最大绝对偏差 4.73328e−10。输入的部分边界点并非精确整数坐标。
- Cook 膜 121 点、60 单元。左固右剪，单位厚度，载荷密度 100，右缘合力约 1600。原编号 76 的纵向位移为 0.18046664127508，与同一 2μ 稳定尺度的独立稠密计算相差约 5.3e−15，仿射虚功相对偏差 3.13e−10。这是同一离散问题的交叉核验。原 MATLAB 示例的弹性稳定尺度不同，不要求其结果逐位相同。
- 凹多边形测试沿用时空示例的 120 个五边形，其中 60 个有凹角。独立施加静拉，解析位移 (0.0005x, −0.00015y)，最大位移误差 4.835e−15、最大应力误差 2.54238e−9。仅验证静力。

### 热圆环

内外半径 a = 20、b = 60，内侧 0、外侧 500，径向切边绝热且约束法向位移，弧面无牵引。k = 20、E = 460000、ν = 0.3、α = 7.4e−6。设 h = ln(r/a)、L = ln(b/a)、c = Lb²/(b²−a²)、d = 500αE/(2L)。理想轴对称平面应力解满足 T = 500h/L。由径向平衡、热应变和两个自由弧面得到

- σᵣ = d [c(1−a²/r²)−h]
- σθ = d [c(1+a²/r²)−1−h]
- uᵣ = r [(σθ−νσᵣ)/E + αT]

[独立检查](check_thermal.py)用节点位移的相对二范数和单元形心应力的面积加权相对 Frobenius 范数，剪应力误差计两次。下表包括分段直边近似圆弧产生的几何误差。以 πk·500/(2L) 为四分之一环热流基准。

| 单元数 | 温度节点 RMS | 位移相对误差 | 应力相对误差 | 热流相对误差 |
|---:|---:|---:|---:|---:|
| 218 | 0.632088 | 0.10143% | 1.30995% | 0.22821% |
| 358 | 0.392190 | 0.06284% | 0.87816% | 0.14856% |
| 822 | 0.156410 | 0.02464% | 0.46786% | 0.05768% |

三份热圆环均在修正后重算。独立重建离散热流、自由行力与仿射虚功，三份最差归一化偏差小于 9e−10。应力由温升和位移重新构造，最大绝对偏差小于 4e−10。

## 额外几何核验

[结果末九行](results.txt)来自同一批 Git 快照的另外九份 MAT 文件。仅将 node 和 elem 传给 `prepare_vem_mesh`，统计投影正面积和未配对边。总计 24,027 个顶点、12,161 个单元通过几何核验。使用 GCC 14.2.0，`g++ -std=c++17 -O3 -DNDEBUG -Iinclude src/fem/vem.cpp src/mesh/vem_mesh.cpp probe.cpp -o probe`，探针只做顺序读入和计数。这些数据没有求解对应的压电、动力学、优化或超弹性模型。

完成几何核验需要上述七个 Git 仓库的固定快照，目录名与来源表一致。

```sh
g++ -std=c++17 -O3 -DNDEBUG -Iinclude src/fem/vem.cpp src/mesh/vem_mesh.cpp "$D/probe.cpp" -o "$OUT/probe"
"$PY" "$D/mesh_input.py" "$SOURCE" | "$OUT/probe"
```

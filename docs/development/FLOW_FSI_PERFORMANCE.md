# 流体与单体 FSI 的 Jacobian、几何缓存和预条件器

基线 `cf243c07d588776320cb54da8ebf0b454e6138c5` 已含上一轮 P0/P1。优化源码 `cfa8fccc11badcd84c8de855d4c753ee7a9c9fdf`。本次比较区分三项工作量相近、结论不同的实验。第一组固定直接求解器，看源码变化。第二组在两版上都启用相同的 FGMRES 和自适应预条件器。第三组在新版上逐项切换缓存、向量化和预条件器复用。

## 实现范围

- [映射流体 Jacobian](../../src/physics/fluid_element.cpp) 用试验方程、未知量分量和试函数节点索引定位一组连续的测试节点。每个 SIMD 通道只累加自己的矩阵项。Pyramid5、Prism6、Hex8 均保持积分点次序，最后一次性写回按节点排列的切线。有限性检查对整数标志做按位与归约，保留 NaN 和 Inf 拒绝。Tet4 延用精确仿射矩，跳过映射缓存。
- [固定几何表](../../include/eonsim/fluid_element.hpp)随[独立流体求解](../../src/physics/fluid.cpp)创建和销毁。每个单元先单独验证，再按拓扑和未取整的相对坐标匹配。缓存物理权重、梯度和强式黏性算子，形函数值引用静态参考表。默认 `-fluid_geometry_cache_mb 32` 是每个进程的键值预算，单位 MiB，不含树节点、分配器和每个映射单元的指针。预算不足仍可命中旧条目，新几何逐点计算。设为 0 可关闭。材料、时间系数、稳定参数和迭代状态均在使用时取值。
- [单体 FSI](../../src/physics/fsi_element.cpp)限 Tet4。固定稳定参数且无压力面回流项时，12 个速度列取当前构形下的仿射解析导数。12 个 ALE 位移列保留前向自动微分及体积、梯度和网格速度链式项。压力列和随动压力面积另行求导。当前度量或回流稳定条件下，完整装配继续使用 24 列求导路径。当前节点与参考坐标逐项相等才复用参考几何。矩阵自由作用仅在整批都无需度量导数时省去这些项。[装配暂存区](../../src/physics/fsi/assembly.cpp)只在整段被覆盖时省去重复清零。
- [预条件器](../../src/algebra/preconditioner/adaptive_pc.cpp)沿用已有的可选 `-nonlinear_adaptive_pc`。CPU SeqAIJ/MPIAIJ 探测时一次读取本地 CSR 值，按矩阵对象和非零结构状态缓存对角槽位。MPI 对角块和非对角块先各自求绝对行和，再相加。只保存槽位和采样值，归还 PETSc 借出的数组。任一进程关闭 `-nonlinear_pc_aij_probe` 或不支持快速路径时全体走 PETSc 接口。复用判断、重建阈值、时间上下文和真实残差门槛不变。每次 Newton 仍更新 Jacobian。

## 实验设计

i9-12900K，WSL Ubuntu 24.04.2，GCC 15.3.0，C++17 Release，PETSc 3.23.7 实数双精度，Open MPI 5.0.8，MUMPS 5.8.1，OpenBLAS 0.3.34。CPU 逻辑核 2，单进程，OpenMP 和 BLAS 各一线程。两版无外层计时的可执行文件分别为 5,954,528 和 6,065,376 字节。12 个源码和测试文件与构建副本逐一核对。版本差异的 Git 补丁 SHA-256 为 `d486020d0ec4bf872988b96e59d7e92702b4e8ef819bf61e0dcaf96c77eddc0d`。

同一算例共用网格、输入、FSI 分区和日志选项。每种模式预热一次，各测八次，逐轮反转并轮换顺序。表中每列独立取中位数，单位均为 ms，变化为 `100 × (后 / 前 − 1)`，负值表示更快。配对胜次数指同轮后者更快的次数。短测可能受系统负载影响，尤其是几毫秒以内的差异。

- **单元**为全程局部残差和切线耗时。流体取 `fluid_element_report.kernel_seconds`，含验收回调。FSI 取 PETSc 事件 `FSIFluidRes + FSIFluidAleJac + FSISolidRes + FSISolidJac`，不含全局稀疏插入。两类计时边界不同。
- **装配**为所有步骤 `solver_report.assembly_seconds` 之和，覆盖求解中的装配回调和全局处理。与单元计时有重叠，验收阶段另计。
- **线性**为所有步骤 `linear_seconds` 之和，含 KSP 内的 PC 建立与应用。单独给出 PC 监测时间，避免将 LU 分解、PC 应用和 KSP 计时相加。
- **整体**在两版的临时源码副本中用 `MPI_Wtime` 包围整个 `solve_fluid` 或 `solve_fsi` 调用。含初始准备、缓存建立、所有时间步和诊断，不含启动、读网格、离线分区和写 VTU。原始数据另列 SNES 及进程墙钟时间。生产代码未加入外层计时。

稳态流体用每方向 8 等分的三种网格。瞬态 Hex8 每方向 5 等分，步长 0.03125，升压时间 0.0625。三组 FSI 步长 0.02，使用 COO，刚体网格每方向 4 等分，线弹性及 Neo-Hookean 分别为 5 和 4 等分的独立双域网格。双域单元数含固体和流体。瞬态和 FSI 均走完 5 步。输入、网格摘要、各模式选项、计数、末步诊断和程序校验值见[基准汇总](../research/data/flow-fsi-kernels/optimized.json)。

## 固定直接求解器的前后比较

两版均为 `-ksp_type preonly -pc_type lu -pc_factor_mat_solver_type mumps`。每步按原条件求解，无预条件器跨步复用。最后一列为单元和整体分别更快的配对数，分母均为 8。

| 算例 | 单元数 / 自由度 | 单元 | 装配 | 线性 | 整体 | 更快对数 |
|---|---:|---:|---:|---:|---:|---:|
| 稳态 Tet4 | 3072 / 2916 | 5.43 → 5.38 (-1.0%) | 24.55 → 24.19 (-1.4%) | 75.68 → 78.20 (+3.3%) | 106.81 → 109.34 (+2.4%) | 5 / 2 |
| 稳态 Hex8 | 512 / 2916 | 177.40 → 118.60 (-33.1%) | 186.31 → 130.86 (-29.8%) | 109.81 → 109.01 (-0.7%) | 327.59 → 267.56 (-18.3%) | 8 / 8 |
| 稳态混合 | 1813 / 2920 | 129.64 → 89.07 (-31.3%) | 142.97 → 105.71 (-26.1%) | 72.56 → 76.49 (+5.4%) | 236.60 → 198.38 (-16.2%) | 8 / 8 |
| 瞬态 Hex8 | 125 / 864 | 169.82 → 114.52 (-32.6%) | 176.73 → 124.76 (-29.4%) | 63.99 → 60.59 (-5.3%) | 262.21 → 201.71 (-23.1%) | 8 / 8 |
| 刚体 FSI | 384 / 511 | 13.29 → 9.23 (-30.6%) | 18.81 → 13.87 (-26.2%) | 25.97 → 25.87 (-0.4%) | 56.60 → 50.71 (-10.4%) | 8 / 6 |
| 线弹性 FSI | 1503 / 1347 | 31.88 → 23.05 (-27.7%) | 50.10 → 38.05 (-24.1%) | 88.89 → 77.67 (-12.6%) | 167.74 → 146.09 (-12.9%) | 8 / 8 |
| Neo-Hookean FSI | 771 / 703 | 23.98 → 19.64 (-18.1%) | 35.17 → 30.91 (-12.1%) | 55.31 → 56.80 (+2.7%) | 106.70 → 104.97 (-1.6%) | 7 / 5 |

三种映射流体网格在所有配对中都缩短了单元和整体耗时。刚体和线弹性 FSI 整体中位数下降 10.4% 和 12.9%。Neo-Hookean 整体只下降 1.6%，8 对中 5 对更快。直接 LU 过程未修改，线性耗时波动不能归因于自适应预条件器探测。

稳态 Tet4 单元只占基线整体的约 5%。初版 8 对的单元中位数为 5.305 → 5.833，追加 24 对为 5.314 → 5.657。加入向量化有限性归约后，表中 8 对和下列独立 24 对的变化方向相反。没有足够依据判定 Tet4 整体稳定加速。

| 新一轮复核 | 单元 | 装配 | 线性 | 整体 | 单元 / 整体更快对数 |
|---|---:|---:|---:|---:|---:|
| 稳态 Tet4 | 5.24 → 5.32 (+1.5%) | 23.94 → 24.33 (+1.6%) | 83.15 → 78.52 (-5.6%) | 114.48 → 108.42 (-5.3%) | 13 / 12 |

[主试验 320 次逐次数据](../research/data/flow-fsi-kernels/optimized-runs.csv)及 [Tet4 复核 48 次数据](../research/data/flow-fsi-kernels/tet24-runs.csv)的时间列以秒计。汇总表以毫秒计。不同实验的基线分别采样。

## 计算精度

比较每轮末步 VTU 的坐标和全部浮点节点场，包括双域固体场。连接、整数数组、字段名与长度逐一核对。逐步比较时间、残差、受力、平衡量等已有诊断，流量和速度误差取末步。表中差值为所有配对最大绝对差。直接列为新版与基线直接解，复用列为两版相同 FGMRES 复用配置，跨配置列为新版复用解与基线直接解。

| 算例 | Newton 总次数 | 直接场差 | 直接诊断差 | 复用场差 | 跨配置场差 | 新版直接 / 复用最大线性残差范数 |
|---|---:|---:|---:|---:|---:|---:|
| 稳态 Tet4 | 3 | 0 | 0 | 1.08e-19 | 4.44e-16 | 4.69e-16 / 4.94e-16 |
| 稳态 Hex8 | 3 | 0 | 0 | 0 | 7.99e-15 | 2.68e-16 / 5.25e-15 |
| 稳态混合 | 3 | 0 | 0 | 0 | 1.33e-14 | 4.11e-16 / 7.04e-15 |
| 瞬态 Hex8 | 11 | 0 | 0 | 0 | 2.89e-15 | 1.28e-16 / 6.35e-13 |
| 刚体 FSI | 10 | 1.11e-16 | 3.33e-16 | 1.11e-16 | 2.36e-14 | 3.43e-16 / 2.00e-12 |
| 线弹性 FSI | 10 | 2.22e-16 | 1.31e-15 | 2.22e-16 | 4.44e-16 | 3.88e-16 / 1.64e-14 |
| Neo-Hookean FSI | 15 | 1.78e-15 | 2.30e-15 | 1.78e-15 | 3.55e-15 | 5.75e-16 / 1.06e-12 |

- 四组独立流体的直接解速度、压力、动量残差与诊断实数值完全一致。按表中顺序，末步 `velocity_l2_error` 分别为 0.00459844、0.00257098、0.00364384 和 0.00627556。这里用其检查两版本的一致性，瞬态升压尚不能据此判定稳态解析误差。
- 三组 FSI 的直接解最大场差均在流体压力。最大全局速度分量差为 3.64e-16，固体位移差为 7.81e-18。刚体、线弹性和 Neo-Hookean 末步 `position` 分别为 0.00198413、0.00244832、0.00485187。每个时间步检查流固端点最小 Jacobian 为正、力与功率平衡绝对值小于 2e-9。未做 FSI 连续解误差估计。
- 各模式计数在 8 轮内稳定，Newton 次数相同，无缩步重试。保持 SNES 相对、绝对容差 1e-10、1e-12。所有线性修正均满足 `||b − Ax||₂ ≤ max(1e-14, 1e-11 ||b||₂)`。跨配置逐场和诊断比较均要求小于 2e-9。
- 两版均另跑未加外层计时的程序。直接解对各自计时版场差均为零。复用解在排查时曾出现 2.22e-16 差值，同一程序重复四次结果相同。最终新版复用解对其计时版的最大差为 2.07e-25，迭代和分解计数一致。复用解插桩核对按绝对差小于 1e-13 记录，直接解要求零差。没有改动求解器验收标准。

[各场、各诊断最大差和更快次数](../research/data/flow-fsi-kernels/optimized-comparisons.json)分别给出同配置、缓存、探测和复用对照。单模式记录的差值均相对基线直接解。

## 线性求解与预条件器

两版都使用下列已有配置，MUMPS 作为 FGMRES 的预条件器。每次求解用当前 Jacobian，允许旧 LU 因子最多连续复用 4 次。表中探测是 `pc_monitor_seconds_rank0`。

```text
-ksp_type fgmres -ksp_norm_type unpreconditioned -ksp_rtol 1e-11 -ksp_atol 1e-14
-pc_type lu -pc_factor_mat_solver_type mumps -nonlinear_true_residual
-nonlinear_adaptive_pc -nonlinear_pc_max_reuse 4
```

| 同配置前后 | 单元 | PC 探测 | 线性 | 整体 |
|---|---:|---:|---:|---:|
| 稳态 Tet4 | 5.45 → 5.12 (-5.9%) | 0.567 → 0.344 (-39.3%) | 65.64 → 67.32 (+2.6%) | 95.34 → 98.57 (+3.4%) |
| 稳态 Hex8 | 175.43 → 118.21 (-32.6%) | 1.579 → 0.837 (-47.0%) | 91.90 → 95.92 (+4.4%) | 309.96 → 255.45 (-17.6%) |
| 稳态混合 | 133.61 → 89.89 (-32.7%) | 1.021 → 0.535 (-47.6%) | 66.44 → 61.26 (-7.8%) | 240.26 → 184.53 (-23.2%) |
| 瞬态 Hex8 | 170.52 → 115.33 (-32.4%) | 1.078 → 0.690 (-35.9%) | 45.25 → 39.23 (-13.3%) | 243.59 → 181.87 (-25.3%) |
| 刚体 FSI | 13.07 → 8.98 (-31.3%) | 0.278 → 0.127 (-54.3%) | 12.34 → 12.44 (+0.8%) | 39.91 → 36.33 (-9.0%) |
| 线弹性 FSI | 30.85 → 22.30 (-27.7%) | 1.000 → 0.571 (-42.8%) | 58.76 → 58.60 (-0.3%) | 132.17 → 123.64 (-6.5%) |
| Neo-Hookean FSI | 27.30 → 19.21 (-29.6%) | 0.836 → 0.397 (-52.6%) | 38.78 → 31.73 (-18.2%) | 104.21 → 81.86 (-21.4%) |

两版复用配置的探测、重建、复用、分解与迭代计数相同。专门在新版用 `-nonlinear_pc_aij_probe false` 切回 PETSc 接口验证。切到本次 AIJ 探测后，瞬态 Hex8 监测时间 1.241 → 0.690 ms，线弹性 FSI 0.968 → 0.571 ms，分别下降 44.4% 和 41.0%。两者均逐场零差，决策计数一致。这里节省的时间不到 1 ms，大幅减少线性工作量主要依靠少做数值分解。

下表两列耗时只比较**新版** FGMRES 每次重建与自适应复用。每次重建模式去掉最后一行两个选项。最右列是基线直接求解切换到新版复用配置的整体效果，包含算法选择变化。

| 算例 | LU 数值分解次数 | 线性迭代次数 | 线性 | 整体 | 基线直接 → 新版复用整体 |
|---|---:|---:|---:|---:|---:|
| 稳态 Tet4 | 3 → 2 | 3 → 7 | 79.55 → 67.32 (-15.4%) | 113.01 → 98.57 (-12.8%) | 106.81 → 98.57 (-7.7%) |
| 稳态 Hex8 | 3 → 2 | 3 → 6 | 117.13 → 95.92 (-18.1%) | 283.82 → 255.45 (-10.0%) | 327.59 → 255.45 (-22.0%) |
| 稳态混合 | 3 → 2 | 3 → 6 | 76.76 → 61.26 (-20.2%) | 198.59 → 184.53 (-7.1%) | 236.60 → 184.53 (-22.0%) |
| 瞬态 Hex8 | 11 → 4 | 11 → 25 | 65.45 → 39.23 (-40.1%) | 206.31 → 181.87 (-11.8%) | 262.21 → 181.87 (-30.6%) |
| 刚体 FSI | 10 → 3 | 10 → 24 | 27.43 → 12.44 (-54.7%) | 52.73 → 36.33 (-31.1%) | 56.60 → 36.33 (-35.8%) |
| 线弹性 FSI | 10 → 6 | 10 → 22 | 86.65 → 58.60 (-32.4%) | 153.85 → 123.64 (-19.6%) | 167.74 → 123.64 (-26.3%) |
| Neo-Hookean FSI | 15 → 6 | 15 → 28 | 63.46 → 31.73 (-50.0%) | 114.44 → 81.86 (-28.5%) | 106.70 → 81.86 (-23.3%) |

复用增加了 Krylov 迭代次数，但在这些小问题上节省的分解时间更多。默认求解器选择保持不变。高雷诺数、网格强畸变、大规模分布式系统和其他 PC 后端需要另测。

## 分开测量缓存、SIMD 和 FSI 内核

在相同新版直接解下，左侧是 `-fluid_geometry_cache_mb 0`，右侧为默认 32 MiB。缓存与逐点路径的输出逐场零差。瞬态网格尺寸为 1/5，浮点表示导致部分相邻相对坐标不完全相同，精确匹配保留了不同规则。

| 算例 | 命中单元 / 规则数 | 键值字节 | 单元 | 整体 |
|---|---:|---:|---:|---:|
| 稳态 Hex8 | 512 / 1 | 50344 | 149.46 → 118.60 (-20.6%) | 302.05 → 267.56 (-11.4%) |
| 稳态混合 | 517 / 13 | 469432 | 111.30 → 89.07 (-20.0%) | 216.46 → 198.38 (-8.3%) |
| 瞬态 Hex8 | 125 / 27 | 1359288 | 142.52 → 114.52 (-19.6%) | 227.08 → 201.71 (-11.2%) |

[编译器报告](../research/data/flow-fsi-kernels/vectorization.log)取自按 Release 编译数据库重放并加 `-fopt-info-vec-optimized` 的 GCC 命令。流体 Jacobian 与有限性归约使用 16 字节向量。另做 [64 次独立计时](../research/data/flow-fsi-kernels/simd-runs.csv)，只在新版 `fluid_element.cpp` 关闭 OpenMP SIMD 提示和 GCC 的循环及 SLP 向量化，其他源文件不变。左侧为关闭，右侧为正常 Release。这个对照包含自动向量化，无法单独分离 pragma 的贡献。

| 算例 | 单元 | 单元更快次数 | 整体 | 输出最大差 |
|---|---:|---:|---:|---:|
| 稳态 Tet4 | 5.96 → 5.32 (-10.6%) | 6/8 | 108.47 → 115.73 (+6.7%) | 0 |
| 稳态 Hex8 | 127.09 → 120.90 (-4.9%) | 7/8 | 325.94 → 302.23 (-7.3%) | 0 |
| 稳态混合 | 90.64 → 88.50 (-2.4%) | 6/8 | 204.37 → 207.71 (+1.6%) | 0 |
| 瞬态 Hex8 | 122.92 → 118.40 (-3.7%) | 7/8 | 209.52 → 219.89 (+4.9%) | 0 |

四组单元均有收益。线性求解耗时在这组独立测量中也有起伏，整体中位数只在稳态 Hex8 上下降。不同对照的百分比不能直接相加。

同一直接求解实验中的 FSI 子事件如下。局部流体与 ALE 的 Jacobian 下降 31.0%–37.0%，纯残差事件中位数上升。各事件独立取中位数。

| 算例 | 流体与 ALE 切线 | 含固体的切线 | 流体残差 |
|---|---:|---:|---:|
| 刚体 FSI | 11.97 → 7.72 (-35.5%) | 11.97 → 7.72 (-35.5%) | 1.41 → 1.51 (+6.7%) |
| 线弹性 FSI | 24.07 → 15.17 (-37.0%) | 26.39 → 17.70 (-32.9%) | 3.31 → 3.52 (+6.3%) |
| Neo-Hookean FSI | 17.05 → 11.76 (-31.0%) | 20.08 → 14.96 (-25.5%) | 1.86 → 2.39 (+28.2%) |

另用 [verify_fsi_element](../../tests/verify_fsi_element.cpp) 单核交替测量。每轮 16,000 个样本，排除第 0 轮预热，取 6 轮墙钟中位数。Jv 准备只测生成线性化系数，未计 Jv 应用或 Krylov 迭代。带压力面短测变慢，因此追加 320,000 样本、16 轮的长测。校验和只供核对样本，精度另由导数测试和完整场比较验证。

| 项目 | 压力面数 | 每轮总时间 | 更快次数 | 校验和 |
|---|---:|---:|---:|---:|
| 固定 τ 切线 | 0 | 46.116 → 30.041 (-34.9%) | 6/6 | 一致 |
| 固定 τ 切线 | 1 | 49.332 → 30.767 (-37.6%) | 6/6 | 一致 |
| 当前度量切线 | 0 | 56.036 → 50.963 (-9.1%) | 6/6 | 一致 |
| 当前度量切线 | 1 | 55.825 → 51.636 (-7.5%) | 4/6 | 一致 |
| Jv 准备 | 0 | 2.614 → 2.095 (-19.9%) | 4/6 | 一致 |
| Jv 准备 | 1 | 2.773 → 3.092 (+11.5%) | 0/6 | 一致 |
| Jv 准备加长 | 0 | 48.317 → 43.867 (-9.2%) | 13/16 | 一致 |
| Jv 准备加长 | 1 | 58.194 → 62.228 (+6.9%) | 5/16 | 一致 |

带压力面的 Jv 准备在加长后仍慢 6.9%。无压力面时该准备阶段快 9.2%。这部分结果与使用已装配矩阵的主试验分列。[短测记录](../research/data/flow-fsi-kernels/kernels.log)和[加长记录](../research/data/flow-fsi-kernels/prepare-long.log)含预热。两份日志中的 `base`、`opt` 对应基线与优化版本。

## 验证与复现

[Release 记录](../research/data/flow-fsi-kernels/release.log)中 33 项选测全部通过。包括 [Tet4 独立积分和切线溢出拒绝](../../tests/verify_fluid_element.cpp)、[映射导数与缓存](../../tests/verify_hex_fluid_element.cpp)、[FSI 单元与方向导数](../../tests/verify_fsi_element.cpp)、[AIJ 与 PETSc 探测对照](../../tests/verify_adaptive_pc.cpp)，以及 ALE、多时间方案、非匹配界面、压力状态、COO 和矩阵自由回归。预条件器和矩阵自由检查覆盖 1、2、4 进程。未运行全量、Debug、兼容锁或多节点性能实验。

在开启仓库锁定的 PETSc 3.23.7 环境后，从含本文的工作区运行。以下用完整 Git 导出代替测试期间的基线子集导出和增量补丁，避免漏掉测试依赖。两次导出均在临时目录内。原始构建使用同一目录先后增量编译，两版均保留未插桩可执行文件。若逻辑核 2 不可用，需一致调整绑核。

```bash
set -euo pipefail
bench="$PWD/docs/research/data/flow-fsi-kernels"
run=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
for rev in cf243c0 cfa8fcc; do
  mkdir "$run/$rev"
  git archive "$rev" | tar -x -C "$run/$rev"
  (
    cd "$run/$rev"
    cmake --preset release -B build/release -DBUILD_TESTING=ON \
      -DEONSIM_VERIFY_LOCKED_RUNTIME=ON -DCMAKE_PREFIX_PATH="$CONDA_PREFIX" \
      -DMPIEXEC_EXECUTABLE="$CONDA_PREFIX/bin/mpiexec" -DEONSIM_BLAS_LAPACK_PROVIDER=OPENBLAS
    cmake --build build/release --parallel 8 --target eonsim verify_fsi_element \
      verify_fluid_element verify_hex_fluid_element verify_adaptive_pc verify_matrix_free
    cp build/release/eonsim "$run/$rev-clean"
    cp build/release/verify_fsi_element "$run/$rev-element"
    if [ "$rev" = cfa8fcc ]; then
      ctest --test-dir build/release -j 4 --output-on-failure -R '^(fluid_element_jacobian|hex_fluid_element_jacobian|fsi_element_jacobian|fsi_metric_stabilization|fluid_lu_reuse|fluid_element_report|generic_fluid_verification|generic_ale_verification|fluid_coo_verification|fluid_verification|hex_mechanics_verification|hex_boundary_verification|hex_pipe_verification|fluid_time_verification|fluid_alpha_verification|fluid_stabilization_time|ale_time_verification|ale_alpha_verification|rigid_fsi_verification|elastic_fsi_verification|hyperelastic_verification|domains_verification|fsi_coo_verification|adaptive_pc_mpi1|adaptive_pc_mpi2|adaptive_pc_mpi4|matrix_free_mpi1|matrix_free_mpi2|matrix_free_mpi4|meshopt_fsi_tensor|meshopt_fsi_nonlinear|nonmatching_fsi|fsi_pressure_state)$'
    fi
    python3 "$bench/instrument.py" "$PWD"
    cmake --build build/release --parallel 8 --target eonsim
    cp build/release/eonsim "$run/$rev-timed"
  )
done
compare_args=(--base "$run/cf243c0-timed" --new "$run/cfa8fcc-timed"
              --clean-base "$run/cf243c0-clean" --clean-new "$run/cfa8fcc-clean")
python3 "$bench/compare.py" "${compare_args[@]}" --work "$run/optimized" --pairs 8
python3 "$bench/compare.py" "${compare_args[@]}" --work "$run/tet24" --pairs 24 --cases tet --quick new
for option in kernel-samples metric-kernel-samples prepare-action-samples; do
  for i in {0..6}; do
    if ((i%2)); then order="cfa8fcc cf243c0"; else order="cf243c0 cfa8fcc"; fi
    for rev in $order; do
      taskset -c 2 "$run/$rev-element" "--$option" 16000 | grep '^pressure_face=' | sed "s/^/$option $i $rev /"
    done
  done
done
# Extra pressure-face check
for i in {0..16}; do
  if ((i%2)); then order="cfa8fcc cf243c0"; else order="cf243c0 cfa8fcc"; fi
  for rev in $order; do
    taskset -c 2 "$run/$rev-element" --prepare-action-samples 320000 | grep '^pressure_face=' | sed "s/^/prepare-action-samples $i $rev /"
  done
done
(
  cd "$run/cfa8fcc"
  printf '\nset_property(SOURCE src/physics/fluid_element.cpp APPEND PROPERTY COMPILE_OPTIONS -UEONSIM_ELEMENT_SIMD -DEONSIM_ELEMENT_SIMD=0 -fno-tree-loop-vectorize -fno-tree-slp-vectorize)\n' >> CMakeLists.txt
  cmake --build build/release --parallel 8 --target eonsim
  cp build/release/eonsim "$run/scalar-timed"
)
python3 "$bench/compare.py" --base "$run/scalar-timed" --new "$run/cfa8fcc-timed" \
  --work "$run/simd" --cases tet hex hybrid transient --quick new --pairs 8
for suite in optimized tet24 simd; do python3 "$bench/collect.py" "$run/$suite"; done
```

[计时补丁生成器](../research/data/flow-fsi-kernels/instrument.py)只接受无 Git 元数据的导出目录。[对照脚本](../research/data/flow-fsi-kernels/compare.py)生成完整输入、每轮日志、CSV、VTU 和 runs.json，运行失败或出现重试会报错。[汇总脚本](../research/data/flow-fsi-kernels/collect.py)再从 VTU 直接计算相同复用配置下的逐场差值、逐步最大诊断差和配对胜次数。仓库保留精简证据，完整大文件可依上述命令重建。

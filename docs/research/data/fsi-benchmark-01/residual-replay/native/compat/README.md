# 单因子 svFSI grad-div 候选

生产补丁 `patches/eonsim-svfsi-grad-div.patch` 以 `d4edddea5fce49a62dbc9fe1b81ff3360a88f6f6` 为基线。将 `compat/pipe3d-827-grad-div.diff` 应用于 827 原运行目录里的 `official_pipe3d_comparison.yaml`，唯一增加的 YAML 行是 `fsi.svfsi_grad_div: true`（嵌套于 `fsi`）。827 的原配置可从基线仓库 `docs/research/data/fsi-benchmark-01/next-run-receipts/startup-full80-final/official_pipe3d_comparison.yaml` 恢复。该文件已包含 `svfsi_time_integration: true`。通用示例的启动配置有区别。

## 构建与本地单元测试

在单独的干净源码副本和原 827 的 MPI、PETSc 3.23.7、yaml-cpp、BLAS 环境中执行。以下 `SRC` 指向独立副本，`PKG` 指向本交付，`BUILD` 和 `RUN` 指向新目录。

```sh
git -C "$SRC" apply --check "$PKG/patches/eonsim-svfsi-grad-div.patch"
git -C "$SRC" apply "$PKG/patches/eonsim-svfsi-grad-div.patch"
cmake -S "$SRC" -B "$BUILD" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
  -DCMAKE_CXX_COMPILER="$(command -v mpicxx)" -Dyaml-cpp_DIR="$YAML_CPP_DIR"
cmake --build "$BUILD" --parallel --target eonsim verify_svfsi_grad_div
ctest --test-dir "$BUILD" --output-on-failure -R '^fsi_svfsi_grad_div$'
mkdir -p "$RUN"
cp "$SRC/docs/research/data/fsi-benchmark-01/next-run-receipts/startup-full80-final/official_pipe3d_comparison.yaml" "$RUN/"
(cd "$RUN" && patch -p1 < "$PKG/compat/pipe3d-827-grad-div.diff")
```

准备与 827 相同的网格、分区、初态、启动参数和求解器选项。Sol Low 在新运行目录中从冷启动执行八步，使用 `-stop_after 8`。候选和基线分别持有自己的 checkpoint。构建、单元测试和配置准备均可独立执行。

## 算子

在当前仿射 Tet4 的物理坐标上令 `G = Σ grad(N_a) ⊗ grad(N_a)`，其中局部下标取 0、1、2。svFSI 的参考原点在第四个顶点。Tet4 的 CHECKIEN 换序交换第一个与第二个顶点，三项之和相同。生产网格需保留原始的第四个局部顶点；改变第四顶点会改变这个兼容系数。

对四个标准对称 Tet4 Gauss 点插值 `v_q = Σ N_a(q) (u_a − w_a)`。候选逐点计算

```text
tauC(q) = rho * sqrt(4/h² + v_qᵀ G v_q + 36 (mu/rho)² (G:G)) / tr(G)
sigma_gd = Σ_q (1/4) tauC(q)
R_gd[a,i] = volume * grad(N_a)[i] * div(u) * sigma_gd
```

`h` 为当前尝试的物理步长，拒步重试按新步长计算。原 EON `regular_tet` 仍为 SUPG 和 PSPG 提供 `tau`，并沿用原有 `stabilization_time_scale` 规则。压力解析列沿用该 `tau`。开关默认关闭，启用条件为 `stabilization_model: regular_tet`。该模型原有的显式 `stabilization_tau` 和 `grad_div_viscosity` 互斥校验继续生效。

残量和 24 方向装配 AD 共用标量模板；几何、体积、相对输运和四个平方根都参与求导。普通单方向 AD 也走同一模板。官方含网格弹性、回流和 NHK-M94 的算例使用装配算子。原 135 项 partial-assembly 缓存只实现 EON metric 的系数导数，候选在运行选项检查及 `fsi_prepare_action` 入口拒绝该缓存，覆盖以它为前提的 SIMD 批路径。开启时的 checkpoint 签名增加标记 `20521`。

| 位置 | 内容 |
|---|---|
| `src/core/config.cpp:351,376`、`include/eonsim/config.hpp:146` | 允许键、布尔解析、默认值、模型互斥 |
| `src/physics/fsi.cpp:485,709,1104` | 缓存路径检查、重启签名、每次尝试传入物理步长 |
| `src/physics/fsi_element.cpp:47,107,274,540` | 四点系数、唯一替换位置、输入与缓存检查 |
| `Code/Source/svFSI/FSI.f:163`、`FLUID.f:212,302,374,387,405,417` | 原装配调用、相对速度、时间/对流/黏性尺度、压力修正 |
| `Code/Source/svFSI/READMSH.f:1133`、`NN.f:641,1469` | Tet4 CHECKIEN、形函数与物理 metric |
| `tests/verify_svfsi_grad_div.cpp`、`tests/data/svfsi_grad_div_lumen.tet` | 官方 lumen 单元、真实阶段、配置、逐行差和方向导数 |

## 已执行的检查

- `git apply --check --whitespace=error-all` 在 `d4eddde` 对应文件上通过。
- 本地 MSVC C++17 编译、链接并运行 `verify_svfsi_grad_div`。夹具来自 `real/step1/sv_stage/103000.tet`，补丁仅将行尾统一为 LF。原始节点 ID 为 674、1185、697、11097。参考向量来自同状态 `receipts/1-common/103000.svfsi.txt` 与 `103000.eon-volume.txt` 的 `grad_div` 行，测试把它们的差与完整生产残量开关差逐分量比对，最大绝对误差 `1.065814104e-14`。完整 residual/AD primal、连续性和网格行、四个解析压力列均通过。分别扰动速度、压力和 ALE 后，开关差的切线作用与中心差分最大绝对误差 `7.105427358e-11`。
- 同一测试实际解析缺省、显式开、显式关和三种无效 YAML，并检查启用时缓存入口拒绝。
- 本机从生产翻译单元链接 `eonsim.exe`，在仓库 `generate_domains.py` 生成的双域小网格上运行 1 rank、generalized-alpha、NHK-M94、regular_tet、网格弹性与回流。开/关首步均以 3 次 SNES 迭代通过；开启时从本侧 checkpoint 续至第二步，两种跨开关重启均出现 `Checkpoint mesh/partition/physics mismatch`。关闭时可从原签名 checkpoint 恢复至第二步。开启时的流体、壁及两份边界 VTU，连续两步与重启续步的文件逐字节一致。关闭时的四份首步 VTU 也与基线诊断构建逐字节一致。原签名文件由诊断构建的同一基线产生。
- 本机构建使用 MSVC、PETSc 3.25.5、Intel MPI 2021.5、yaml-cpp 0.9，单 rank LU 指定 `-pc_factor_mat_solver_type petsc`。Windows 编译在临时构建目录为 HDF5 的宽路径增加窄 UTF-8 转换，链接器报告静态与动态 CRT 默认库冲突警告。本机 Intel MPI 的 SHM 配置在 Alltoall 崩溃；实际通过的运行使用本地 OFI/TCP 并关闭 external collectives。Linux 3.23.7 构建和官方八步轨迹由 Sol Low 环境验收。

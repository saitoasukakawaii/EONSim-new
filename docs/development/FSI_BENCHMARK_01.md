# FSI-BENCHMARK-01 · 官方 ALE pipe_3D

本阶段从 [EONSim-new main / PR #91](https://github.com/saitoasukakawaii/EONSim-new/commit/22c732039e16cc8ba6000b8262e6345537a32cd3) 开始。在官方原始几何、物性和物理时间区间上独立验证准确性，再在同硬件、同精度下成对测时。

| 对象 | 固定身份 |
|---|---|
| EONSim 开发分支 | `codex/fsi-benchmark-01` |
| svFSI-Tests `master` | [c38514ff7d7128583ec530971080dd0fac8026bf](https://github.com/SimVascular/svFSI-Tests/tree/c38514ff7d7128583ec530971080dd0fac8026bf/07-fsi/ale/03-pipe_3D) |
| Fortran 源码审计与作业 772 的 svFSI | [7bdb74cdd517310d6bf32c0bb7d42072aeac8658](https://github.com/SimVascular/svFSI/tree/7bdb74cdd517310d6bf32c0bb7d42072aeac8658) |
| EONSim 本构实现 | `44303022f25acec11efef46183c69d3e1b4d761c` |
| EONSim 端面交线适配 | `eb01e63d352ac507ed50a957899ccf9e67a656db` |
| EONSim 网格弹性与压力面适配 | `7bf56ded8379d9bf906eca1fe0fe797a9d034fcb`、`d3fc827af05eaf4a67ce73332bbf8bbeafac006e` |

原始执行须记录实际 svFSI 源码和 ELF。源码审计 SHA 单独列出。二者的关系由构建收据核对。

## 官方输入逐项核对

数值沿用原始文件的量纲系统，单位标注待官方来源或独立量纲审计。没有引入单位换算。[固定版本 svFSI.inp](https://github.com/SimVascular/svFSI-Tests/blob/c38514ff7d7128583ec530971080dd0fac8026bf/07-fsi/ale/03-pipe_3D/svFSI.inp)

| 项目 | 原始输入 |
|---|---|
| 时间和维数 | 3D，冷起算，80 步，步长 1e−4，终点 0.008，`ρ∞=0.50` |
| 输出 | VTU 每步，起始阈值 1，前缀 `result`。每步写 restart，关闭 BIN 到 VTK 转换 |
| 流体域 0 | 密度 1，常黏度 0.04，回流稳定系数 0.2 |
| 壁域 1 | `struct`，密度 1，E=1e7，ν=0.3，nHK / M94 |
| FSI 非线性块 | Coupled，最少 1 次，最多 10 次，容差 1e−6 |
| FSI 线性块 | GMRES + Trilinos-ILUT，容差 1e−6，最多 100 次，Krylov 维数 50 |
| ALE 网格块 | Coupled，最少 1 次，最多 5 次，容差 1e−4，ν=0.3 |
| ALE 线性块 | CG + FSILS，容差 1e−4 |
| 面投影 | `lumen_wall → wall_inner` |
| 流体入口 | `lumen_inlet` 定常 Neumann 值 5e4，正值对应压缩法向牵引 |
| 流体出口和壁外表面 | 无指定外载的自然边界 |
| 固体端面 | `wall_inlet` 和 `wall_outlet` 的 z 位移零，积分型 Dirichlet，perimeter profile 开关关闭 |
| 网格端面 | `lumen_inlet` 和 `lumen_outlet` 的零值 Dirichlet |
| FSI 空间输出 | `Velocity`、`Pressure`、`FS_Displacement` |
| 网格空间输出 | `Displacement` |

## 证据与推进条件

启用可选时间积分的 `926c8ba` 在作业 827 完成官方 80 步。相对 772 的六场误差在 80 个共同端点均低于 796。828、829 的步长加密短窗显示跨程序误差仍随时间层与物理场变化。[全窗与时间加密](../research/data/fsi-benchmark-01/next-validation/926c8ba-full80-time-refinement.md)

| 交付物 | 状态 | 证据 |
|---|---|---|
| 官方输入和源码追溯 | PASS | [原件指纹与网格审计](../research/data/fsi-benchmark-01/) |
| EONSim 源码审计与 nHK/M94 | PASS | [兼容矩阵和差异](FSI_BENCHMARK_01_CODE_AUDIT.md)，本地和 PETSc Release 定向验证 |
| 官方原始 80 步 | PASS | 作业 772 完整结束且留下 80 步输出。[运行与独立复核](FSI_BENCHMARK_01_VALIDATION.md#官方作业-772) |
| EONSim 原始网格候选准备 | PASS | 作业 787 通过 Release 定向测试和 32 rank 原始网格分区 |
| EONSim 原始网格候选 `d3fc827` | FAIL | 788、789、792 接受 0/80，首步到达 Newton 上限 |
| EONSim 近零应变本构 Release 复核 | PASS | 794 定位首步结构残量，795 在 `ad02a92` 上通过定向 CTest |
| EONSim 原输入候选轨迹 | PASS | 796 的 80 个接受步、四块残量及两域分片通过复核。804 完成对官方 772 的六场比较 |
| EONSim 数值资格 | BLOCKED | 六场相对 L2 差的峰值均在首步。需验证冷启动时间层、独立原式、阶段守恒和空间误差预算 |
| 性能与 MPI 强扩展 | NOT RUN | [P1 准入与协议](FSI_BENCHMARK_01_PERFORMANCE.md) |
| CMM pipe_RCR 和 vein-graft | NOT RUN | ALE pipe_3D 验收后开始 |

原始基准和任何更严容差、减半步长或加密网格配置各用独立目录。源网格、原始输入及历史结果均由 SHA-256 跟踪。准备工作和局部材料测试的 PASS 仅适用于表中的对应证据。

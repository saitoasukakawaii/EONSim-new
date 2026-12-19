# Windows 双域默认驱动对照

本轮两版均通过界面 MPI 交换，在默认 LU 请求处以 1 退出。该退出在基线已存在。Astra 记录的 `MPI_Alltoall` SIGSEGV 本轮未复现，同一 Astra EXE 在本轮环境中也走到相同的 LU 错误，现有证据无法确定历史 SIGSEGV 的根因。

| 驱动 | Intel MPI 单 rank，使用原分区 | Intel MPI 单 rank，直接读原网格 | 固定地址 GDB 诊断 |
| --- | --- | --- | --- |
| `aadcccc8a2ca415e7c3b23b6bab54e58d2612455`，新编译 | 退出 1，PETSc LU 错误 | 同左 | 两种输入路径均命中 `fsi_interface_faces` 入口和返回地址。分区路径首次 `MatGetFactor` 请求 `superlu_dist` |
| `a82ca9d839f7e8a780e71fabab9af6aae99dec7e`，新编译 | 退出 1，同一错误 | 同左 | 同上 |
| Astra 原 EXE，SHA-256 与原审计收据一致 | 退出 1，同一错误 | 同左 | 原件对照仅跑 Intel MPI 单 rank |

两份固定源码快照经既有归档 SHA-256 核验后解包，零 `.git` 条目。Astra 的 MSVC x64 `/O2` 响应文件、HDF5 路径兼容头和依赖链接参数原样复制。两版均从源码编译和链接完整驱动。额外生成固定地址 `trace.exe` 及 map 文件用于 GDB，默认测试使用常规链接的 `eonsim.exe`。PETSc 3.25.5、Intel MPI 2021.5 build 20211102。没有改求解器源码或设置。

输入复制自 `fsi-val01-production-audit/win/dual-domain/default`，包括原 YAML、流体网格、固体网格和 rank 0 HDF5 分区。`case.yaml` SHA-256 为 `D07CCF140792D2B4BE3EF49AC35C5CBB393BC95D76F91C872DAEB7B9D3B11AC6`，其余输入见各自的 `input-sha256.txt`。分区命令为 `mpiexec.exe -n 1 .\eonsim.exe -case input/case.yaml -partition input/part`，直接读网格命令省略 `-partition input/part`。两版 `fsi_diagnostics.cpp` SHA-256 相同。GDB 用各自 map 文件定位函数入口并在真实调用方返回地址设临时断点，因此确认函数内 `MPI_Alltoall` 和后续两个 `MPI_Alltoallv` 均已返回。两版 `-info` 还记录了 SNES 首次构建预条件器。

两版后续的 `MatGetFactor` 断点均捕获 `superlu_dist` 和 LU 类型 1。该 PETSc 构建的 `petscconf.h` 未启用 SuperLU_DIST，默认路径在这里失败。范围限于同一 Windows 环境、同一小型双域默认输入、单 rank 和默认求解配置。未完成两步求解，也未据此评价多 rank、正式管道输入或该 LU 阶段之后的回归。

原始脚本、响应文件、日志和退出码分别在 `aadcccc8/win`、`a82ca9d/win` 和 `astra-control`。重点日志为 `mpi1.log`、`mpi1-unpartitioned.log`、`interface-partitioned.log`、`interface-unpartitioned.log`、`factor.log` 和 `petsc-info.log`。GDB 进程退出码与被调试驱动退出码分别记录，驱动退出码在 GDB 日志末尾。

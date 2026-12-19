# FSI-VAL-01 Windows MSVC /O2 基线

基线提交为 `aadcccc8a2ca415e7c3b23b6bab54e58d2612455`。开始时正式 worktree 的 HEAD 与目标 SHA 一致，`git status --porcelain=v1` 输出为空。通过该 worktree 的 `git archive` 指定完整 SHA 导出源码、头文件和测试，随后从证据目录的快照编译。结束核验时正式 worktree 已推进至 `8ea8541576c32b82a7e8255aa303f6e09ce82bb4`，工作状态保存于 `worktree-status-after.txt`。本轮所有写入位于证据目录。

MSVC x64 19.35.32215，C++17，`/O2 /DNDEBUG /fp:strict`。FSI 和时间积分使用 `/Zc:preprocessor` 处理本地 PETSc 3.25.5 和 Intel MPI 2021.5.0 头文件。所有测试直接运行 Windows EXE，单进程，无 MPI launch。每个 EXE 都为本轮新编译。

| 原仓库测试名 | 构建 / 运行退出码 | 结果 |
| --- | --- | --- |
| hyperelastic_element_jacobian | 0 / 0 | Neo-Hookean 与 nHK/M94 能量、应力、一致切线及 traction mapping 通过 |
| solid_element_jacobian | 0 / 0 | 4 组日志中的最大相对 Jv 误差 4.129e-9 |
| fluid_element_jacobian | 0 / 0 | 16 组日志中的最大相对 Jv 误差 6.0543e-11 |
| fsi_element_jacobian | 0 / 0 | 50 组日志中的最大相对 Jv 误差 2.42417e-10。压力列 oracle 最大误差 1.3328e-17 |
| time_integration | 0 / −1073740791 | 原始程序在首段 RCR 小步断言处终止（Windows 0xC0000409）。额外的 `/fp:precise` 构建同样失败 |

FSI 保留原始测试主程序和单元内核源文件。整文件链接尝试报 LNK1120，涉及 PETSc、MPI 与 EONSim 求解器符号。独立构建将生产源码中的 `fsi_pressure` 和 `PlanarOutletFace::geometry` 函数体原文放入 `fsi-local-functions.cpp`，并直接编译仓库的 `boundary_waveforms.cpp`。提取文件及来源文件的校验值见 `fsi-extract-sha256.txt`。

诊断程序捕获时间积分测试的未处理异常，确认是 `RCR pressure/flow/rate on a small step is inconsistent`。诊断副本记录超限后继续执行其余断言，整体仍以 1 退出。在 dt=1e-6、q=1，流量误差 4.64118e-12（限值 4e-12），电容压力变化率误差 4.64112e-10（限值 4e-10），压力误差 1.05384e-11（限值 2e-11）。在该副本中，时间步计数、变步长 BDF2 二次导数与增长比拒绝检查通过，BE、BDF2 和一阶及二阶 generalized-alpha 均通过原有收敛阶门槛。BE 最细两级观测阶 0.99185，BDF2 为 2.00432，generalized-alpha 的观测阶范围 1.93830–2.00007。原始程序中的这些断言因提前退出而未到达。

展开后的编译命令见 `logs/*commands.log`，各目标的编译、运行日志和退出码均在 `logs/`。EXE SHA-256 见 `exe-sha256.txt`，源码快照 SHA-256 见 `source-archive-sha256.json`。

未运行范围包括完整 CMake/CTest 与 PETSc 求解器集成、MPI 多 rank、OpenMP/SIMD 并行路径、官方 FSI 算例与全系统时间积分脚本、远端以及后续生产补丁。补丁对比可沿用本目录的独立构建命令和编译器选项，在新证据目录重建。时间积分的正式对比以未修改的原始测试 EXE 为准。

补充核验确认 aseline-source.tar 的 SHA-256 与原收据一致。归档和解包源码树中的 .git 文件及目录均为 0。该基线直接从固定提交的归档编译。编译直接使用归档解包目录。此前的 worktree 状态采集使用普通 git status，未关闭 Git 的可选索引刷新。后续直接使用固定 SHA 的归档，若需读取正式 worktree 状态则使用 git --no-optional-locks。

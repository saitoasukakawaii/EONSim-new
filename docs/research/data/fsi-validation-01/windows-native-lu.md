# Windows 单 rank 原生 LU 附加控制

使用 `a82ca9d839f7e8a780e71fabab9af6aae99dec7e` 的既有 MSVC /O2 完整驱动和同一 SHA 的原版 `tests/verify_fsi_svfsi_time.py`。Python 记录器仅记录子进程 argv、环境选项、当次输入、输出和退出码。现有测试断言及容差原样执行。Windows PETSc 3.25.5、Intel MPI 2021.5、单进程单 rank。测试总退出码 **0**。

运行命令由 `run-control.cmd` 保存。实际设置为 `PETSC_OPTIONS=-pc_factor_mat_solver_type petsc -ksp_view -options_view -options_left`。七次求解进程都报告 `preonly`、`lu`、`package used to perform factorization: petsc`，PETSc 选项表确认 factor 选项来源为环境。两次分区准备及故意切换模式的重启负例未调用 LU，相关选项在这三条进程中列为未使用。

| 调用 | 退出码 | 结果 |
| --- | --- | --- |
| 01、03 | 0、0 | 默认、候选分区准备 |
| 02 | 0 | 默认两步均接受 0.02，时间阶 [1, 2]，评价时刻 [0.02, 0.03333333333333333] |
| 04 | 0 | 候选两步均接受 0.02，时间阶 [2, 2]，评价时刻 [0.01333333333333333, 0.03333333333333333] |
| 05、06 | 0、0 | 候选第 1 步 checkpoint，第 2 步重启，与连续运行终点在原容差内一致 |
| 07 | 1，预期 | 切回默认启动后读取候选 checkpoint，报告 `Checkpoint mesh/partition/physics mismatch` |
| 08 | 0 | 名义 0.04，在 t=0 连续拒步 4 次，最终接受 0.0025 |
| 09 | 0 | 从 t=0.0025 重启，拒步 8 次，接受 9.765625e-6 |
| 10 | 0 | 按 [0.0025, 9.765625e-6] 重放，无拒步，两步的流体、网格和壁终点均满足原测试匹配容差 |

默认和候选的壁与网格独立递推、界面状态一致性和正 Jacobian 检查通过。原始文件在 `calls/` 和 `run/`，校验值见 `sha256.txt`。本次为本机小型两步控制，正式基准仍使用远端锁定的 SuperLU_DIST。此次未安装求解器或更改生产代码。

# FSI-VAL-01 Windows 补丁回归

开发分支锁定为 `a82ca9d839f7e8a780e71fabab9af6aae99dec7e`（测试提交），直接父提交为 `21b749d8b5b1b4e9544c09f7297befbda81d7801`（生产变更）。对照基线为 `aadcccc8a2ca415e7c3b23b6bab54e58d2612455`。通过只读 Git 命令生成固定 SHA 归档，核验归档及解包树的 `.git` 条目均为 0。所有编译、运行及输出均在独立证据目录。

MSVC x64 19.35.32215，C++17，`/O2 /fp:strict /DNDEBUG`，FSI 和时间积分加 `/Zc:preprocessor`。FSI 沿用前次的独立链接方式，从本次归档原文提取 `fsi_pressure` 和 `PlanarOutletFace::geometry`，测试主程序及内核直接从固定源码编译。时间积分另存 `/fp:precise` 诊断，两种浮点模式的原版均因同一基线现象结束。

| 检查 | 构建 / 运行退出码 | 对比 |
| --- | --- | --- |
| Hyperelastic element Jacobian | 0 / 0 | 日志与基线逐字节一致 |
| Solid element Jacobian | 0 / 0 | 最大 Jv 相对误差 4.1289323e-9，日志与基线一致 |
| Fluid element Jacobian | 0 / 0 | 最大 Jv 相对误差 6.0543e-11，日志与基线一致 |
| FSI element Jacobian | 0 / 0 | 最大 Jv 相对误差 2.42417e-10，新增 mixed mesh transport 及部分装配检查通过 |
| Time integration 原版 | 0 / −1073740791 | 成功执行新增 wall map 检查后，在原 RCR 限值处终止 |
| Time integration 异常记录版 | 0 / 1 | 仅额外链接终止处理器，未修改测试源码。捕获的异常为 `RCR pressure/flow/rate on a small step is inconsistent` |
| Time integration 继续诊断版 | 0 / 1 | 保留全部容差，将 RCR 超限改为记录并在末尾保留退出码 1，日志与基线继续诊断逐字节一致 |

原版 `verify_time_integration.exe`、编译命令、退出码及同源码异常记录均已保存。原源码在 `main` 首句完成 `verify_svfsi_wall_step()`，之后才进入 RCR。异常记录实测到达 RCR，因此此前无输出的新增断言全部执行通过。新增覆盖为 rho=0、0.5、1，每组用 0.025 和 0.017 两个步长传递位移、速度、加速度历史，并在 rho=0.5 首步验证有理系数 49/96。

| RCR 指标（dt=1e-6, q=1） | 原容差 | 基线与补丁实测值 |
| --- | --- | --- |
| 流量绝对误差 | 4e-12 | 4.6411763321430044e-12 |
| 电容压力变化率绝对误差 | 4e-10 | 4.6411230414378224e-10 |
| 电容压力绝对误差 | 2e-11 | 1.0538431130351078e-11 |

继续诊断显示 RCR 仅一组超限，后续时间步计数、BDF2 二次导数、增长比拒绝和 BE/BDF2/generalized-alpha 收敛阶均通过。扣除已知 RCR 基线失败，目标范围内无新增失败。

未运行完整 CMake/CTest、PETSc/MPI 求解器、OpenMP/SIMD 并行、`verify_fsi_svfsi_time.py` 的全系统 cutback/restart、官方算例和远端。独立 FSI 单元结果未覆盖 `fsi.cpp`、`state.cpp` 与 `fsi_pressure_operators.cpp` 的生产求解器路径。

编译及运行原件在 `logs/`，对应的 EXE SHA-256 在 `exe-sha256.txt`，归档 SHA-256 在 `source-archive-sha256.json`。

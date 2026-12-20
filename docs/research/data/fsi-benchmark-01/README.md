# FSI-BENCHMARK-01 原始证据与工具

从此目录运行 `python -B audit_eonsim_history.py <run-superlu-dist>`，读取 796 型固定步长冷启动的 `run.exit`、`solver.stdout` 和 `eonsim_pipe3d.csv`。遇到步号、时间、字段接受或端点 Jacobian 异常时退出失败。该检查与 `adapt_eonsim_fields.py` 的原始分片、网格及字段核验配合使用。[796 复算结果](accepted-history-796.json) · [完整场比较](772-vs-796-fields.json) · [第三档时间步](B-vs-C-full-fields.json) · [两域端点平衡](interface-balances-772-vs-796.json)

| 文件 | 用途 |
|---|---|
| [official-inputs.json](official-inputs.json) | 独立执行方记录的固定测试提交、官方文件字节数与 SHA-256 |
| [official_mesh_audit.json](official_mesh_audit.json) | 原文件校验、双域边界和连通性、界面、端面交集与 Gmsh 读回 |
| [audit_official_mesh.py](audit_official_mesh.py) | 从固定仓库解码并审计全部运行输入 |
| [gmsh_conversion.py](gmsh_conversion.py) | 导出两域 Gmsh 2.2 和保留原始 ID 的 NPZ 映射 |
| [readback_eonsim_gmsh.cpp](readback_eonsim_gmsh.cpp) | 调用生产网格读取与几何检查路径，独立重建并核对导出的网格 |
| [baseline-772-receipt-audit.json](baseline-772-receipt-audit.json) | 作业 772 的独立收据复核与原始归档指纹 |
| [baseline-772-raw-outputs.sha256](baseline-772-raw-outputs.sha256) | 原始 VTU、重启及历史文件指纹 |
| [baseline-772-fields.json](baseline-772-fields.json) | 原始第 1、40、80 步的独立网格注册、变量核对和界面诊断 |
| [baseline-772-native-fields-all.json](baseline-772-native-fields-all.json) | 对全部原始 80 个 VTU 的独立完整性、Jacobian 和界面检查 |
| [baseline-772-history.svg](baseline-772-history.svg) | 官方 80 步物理轨迹 |
| [eonsim-4430302-release-receipt.json](eonsim-4430302-release-receipt.json) | nHK/M94 的三个定向 Release CTest 和 ELF 指纹 |
| [eonsim-eb01e63-domains-audit.json](eonsim-eb01e63-domains-audit.json) | 端面交线优先级的 Release CTest 和独立原始场复核 |
| [eonsim-d3fc827-release-audit.json](eonsim-d3fc827-release-audit.json) | 网格弹性和定压面回流的 Release 单元测试、实际 32 rank 分区与候选身份 |
| [eonsim-d3fc827-candidate-failures.json](eonsim-d3fc827-candidate-failures.json) | 788、789、792 的原始失败日志复核 |
| [eonsim-ad02a92-release-and-first-step-diagnostic.json](eonsim-ad02a92-release-and-first-step-diagnostic.json) | 794 字段拒收定位与 795 Release 收据 |
| [audit_svfsi_fields.py](audit_svfsi_fields.py) | 复算上述原生 VTU 样本，也可核对完整 80 步 |
| [audit_interface_balances.py](audit_interface_balances.py) | 在同拓扑上复算流固界面两侧合力、Jacobian 及输出区间 ALE 相对通量 |
| [field-comparison.md](field-comparison.md) | 同拓扑字段注册、NPZ 交换定义、探针和比较命令 |
| [pipe3d-probes.json](pipe3d-probes.json) | 入口、中点、出口中心线压力探针及中点速度、界面运动探针 |
| [reference-A-779-audit.json](reference-A-779-audit.json) | 固定步长收紧容差的作业复核 |
| [reference-Aprime-785-audit.json](reference-Aprime-785-audit.json) | 八步 mesh CG 绝对容差诊断 |
| [svfsi-reference-sensitivity-audit.json](svfsi-reference-sensitivity-audit.json) | 包含同网格六场敏感性的对照摘要和完整结果指纹 |
| [772-vs-A-fields.json](772-vs-A-fields.json) | 固定时间步的容差敏感性 |
| [A-vs-B-fields.json](A-vs-B-fields.json) | 减半时间步的同端点全场及探针对照 |
| [A-vs-B-pressure-history.svg](A-vs-B-pressure-history.svg) | 两个时间分辨率的压力历程和误差 |
| [startup-pressure-A-B-C.json](startup-pressure-A-B-C.json) | 三个时间分辨率的八个启动期压力峰值 |

| 原始域 | 节点 | Tet4 | 边界 Tri3 |
|---|---:|---:|---:|
| lumen | 38,214 | 204,705 | 15,980 |
| wall | 22,377 | 85,220 | 32,328 |

各自独立的 Gmsh 文件保留体单元次序和全部面。域标签从 0、1 映射到 Gmsh 物理区域 10、20。映射附档记录原 VTP 节点行、边界三角面、父单元及接口两侧 ID。导出不移动或增加节点。7,294 对界面节点坐标逐位相同，14,460 对接口三角面一一对应且绕序相反。每个入口和出口交线有 64 对共用节点。

已归档的 EONSim Gmsh 读回使用 `EONSim-new-current` 的工具源。在本阶段分支上，`src/mesh/mesh_import.cpp`、`src/fem/tet4.cpp` 与 `src/fem/boundary_geometry.cpp` 的 Git blob 分别与被审查的三个读回文件相同。本地校验和受检出行尾影响，报告保留实际字节指纹。

在 EONSim 根目录运行。将路径替换为已固定的 svFSI-Tests 检出和新的实验目录。Python 需要 NumPy。附加 VTK 复核需要 Python VTK。Windows 使用已加载 MSVC 的开发者 shell 和 `--compiler cl`。

```text
python -B docs/research/data/fsi-benchmark-01/audit_official_mesh.py --repo <svFSI-Tests> --output <new-run-directory>/mesh-audit.json --reference-manifest docs/research/data/fsi-benchmark-01/official-inputs.json --vtk-crosscheck --eonsim . --compiler g++
python -B -W error -m unittest discover -s docs/research/data/fsi-benchmark-01 -v
```

生成的网格及映射写入实验目录的 `gmsh/`。原始输入继续由官方测试提交保存。

```text
python -B docs/research/data/fsi-benchmark-01/audit_svfsi_fields.py --repo <svFSI-Tests> --snapshots <32-procs> --hash-manifest docs/research/data/fsi-benchmark-01/baseline-772-raw-outputs.sha256 --steps 1 40 80
```

指定 `--normalized <new.npz> --run-id <run> --audit-id <audit>` 将已通过拓扑、原件指纹、字段检查的原生 svFSI 快照转为比较器输入。对物理配置相同的官方数值精度派生臂，用 `--run-input <实际 svFSI.inp>` 检查时间表。减半时间步后可用 `--stride 2` 和原始时刻对齐。

```text
python -B docs/research/data/fsi-benchmark-01/audit_interface_balances.py --repo <svFSI-Tests> --reference <svfsi.npz> --candidate <eonsim.npz>
```

工具取各域原始外法向，按当前流体面积积分 Cauchy 应力，按固体参考面积积分一阶 Piola 应力。区间通量与扫掠体积来自线性端点重建。离散反力和积分器阶段平衡需由求解器原式另行复算。工具通过表示读取与重建完成，物理误差准入由验证报告给出。

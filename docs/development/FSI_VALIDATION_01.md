# FSI-VAL-01 · 官方 ALE pipe_3D

本阶段在官方三维管腔和管壁的 Tet4 网格上分别检验 Newton 接受、首步运动学和两套程序的共同时间端点。基准使用 80 个固定物理步，每步 $10^{-4}$，终点 $0.008$，谱半径 $\rho_\infty=0.5$。流体密度为 1，黏度为 0.04。管壁采用 nHK/M94，密度为 1，杨氏模量为 $10^7$，泊松比为 0.3。入口压力为 $5\times10^4$，出口为自然边界。数值沿用原始输入单位。

## 基线与试验配置

开发从 `main@aadcccc8` 与同一提交上的 `codex/fsi-validation-01` 开始。#91、#92、#93、#94 已在其祖先链上。#93 和 #94 将 FSI 状态、装配及求解器诊断拆分到新文件。随后至 FEM-GEN-13 的源文件变化主要集中在标量算子及共享输入类型。此次时间积分修改在重构后的目录上接入，生产代码单独提交为 `21b749d8`，定向测试为 `a82ca9d8`。[合并来源](../research/data/fsi-validation-01/merged-baselines.json) · [双源码审计](FSI_VALIDATION_01_CODE_AUDIT.md)

默认对照使用 `cases/fsi/official_pipe3d_comparison.yaml`。候选使用单独的 `cases/fsi/official_pipe3d_validation_01.yaml`。解析 YAML 后唯一的配置差异是候选开启 `fsi.svfsi_time_integration`。两者均保持原始网格、边界、场容差、输出频率和固定步长。原始输入卡和直接引用的九个网格文件逐字节核对了固定 Git 提交和运行指纹。[输入重核](../research/data/fsi-validation-01/official-input-recheck.json) · [配置差异](../research/data/fsi-validation-01/candidate-configuration.json)

## 从失败到可重现的控制组

1. 历史作业 788、789、792 的实际接受步数为零。794 用于提取旧源码的步末字段，结构块残量超过原始门槛；795 验证了近零应变本构修复。796 的原始 CSV、日志、PVD 和体网格分片共同确认 80 个接受端点，最后时刻为 0.008。
2. 作业 845 使用当前开发基线的 Release 可执行文件、原 YAML 和 32-rank SuperLU_DIST，接受首步并捕获三次实际校正。该组用默认后向 Euler 启动。
3. 开启候选时间映射后，独立核验使用同一官方输入、网格和分区，分别检查真实校正 $Ax-b$、SNES 状态更新、四个字段的停止条件、Jacobian、界面和检查点。首步的壁位移与端点速度之比有可由原生场直接复算的解析预期。各阶段结果、实际步数和误差见[运行结果](FSI_VALIDATION_01_RESULTS.md)。

## 复现条件

官方基础数据来自 svFSI-Tests 的 `c38514ff7d7128583ec530971080dd0fac8026bf`，参考程序来自 svFSI 的 `7bdb74cdd517310d6bf32c0bb7d42072aeac8658`。参考采用该提交中的 `07-fsi/ale/03-pipe_3D/svFSI.inp`。EONSim 使用审计后的 `lumen.msh`、`wall.msh` 和原 32-rank 分区。正式程序及探针均记录 SHA，原始 VTK、检查点和运行日志按作业分目录存储。

接受步数由日志和实际落盘端点共同决定。保留 YAML 中的 80 步物理计划，EONSim 的 `-stop_after N` 指定绝对接受步上限。续算必须使用兼容的时间映射签名及同一分区。精确复现使用实际作业的 `launch-command.txt` 和提交脚本。[职责与执行记录](FSI_VALIDATION_01_SESSION.md)

## 跨程序观测

同一物理时刻和参考网格上，管腔速度与压力、管壁速度与位移、ALE 位移使用 Tet4 一致质量矩阵，界面位移使用 Tri3 一致质量矩阵。截面压力在材料坐标 $Z=1,5,9$ 的参考面积上积分。各指标均保留分母与原生单位。压力峰传播、场差和相对误差的适用范围取决于本次时间步与空间离散。[参考截面算法](../research/data/fsi-validation-01/section_pressure.py) · [研究草稿](../../website/drafts/pipe3d-startup-wall-kinematics.md)

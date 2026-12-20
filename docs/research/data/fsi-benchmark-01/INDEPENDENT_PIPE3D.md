# 官方 ALE pipe_3D 独立核验

## 结论与证据边界

772/827 的全窗重算通过官方节点注册、一致质量积分闭合和历史全域数值核对。首步的平方误差有 74.06% 位于入口邻近单元、99.97% 位于管长的首个十分段。以全窗峰值绝对 RMS 的 10% 作描述性门槛，第 4 步达到门槛。第 80 步流体内部和界面邻近分别贡献 68.14% 和 29.86%，误差轴向重心从首步的 0.76% 移到 30.49%。这些是固定参考坐标中的误差分布。

同一阶段量下，首步入口两单元 patch `102956, 114365` 的主导差异是动量 `grad_div`。差向量的三个 L2 分量为 `2.38612, 3.27962, 3.18917`，合并为 `5.15948`，相对较大一侧该项范数为 30.58%。依据原分区的流体试验行映射去除受约束分量后，合并差为 `5.15136`。该 patch 的 PSPG 连续性差为 `2.21e-7`。四个常规 Galerkin 动量项与散度项在同状态下闭合至浮点舍入。第 34 步流体内部 patch `17330, 17326` 的 `grad_div` 差为 `8.23457`。

两端点历史重建的最大阶段流体加速度差为 `3.06e-10`，最大网格速度差为 `1.67e-13`。772 的 `GNNB` 使用已接受起点坐标 `X+Do`，EONSim 入口面用 `X+Dg`。真实首步入口 patch 因此出现 `0.57591` 的牵引 L2 差。另一个首步界面 patch 带真实入口交线面，牵引差为 `0.67574`。在公共面积、法向、阶段速度下，两个程序显式入口牵引和回流残量一致。出口和流固界面没有独立施加的流体表面积分项。界面流体贡献进入共享速度试验行，并需结合固体残量解释整行。

四个真实时刻共覆盖 58 个体单元时刻。构造的常量、仿射和运动网格场及两个真实阶段对照均通过。核验读已经保存的编译路径原始节点行，独立重建器只运行 NumPy。同状态、原生阶段两种模式下，局部原始行按节点回组的最大绝对差为动量 `1.71e-13`，两边连续性分量分别为 svFSI `1.91e-17`、EONSim `3.38e-17`。13 组 svFSI 直接 `COMMOD::R` 向量通过，服务器原装配复查也通过。EONSim 首步入口和壁面直接读取的 PETSc COO、owner Vec 和 ghost 回读通过，两个 patch 的最大 owner 绝对差均为 `4.26e-14`。入口含 20 个物理分量和 19 个投影分量，实际有 8 项跨 rank 插入和 4 条 ghost 回读。壁面含 20 个物理分量和 18 个投影分量。本证据是历史分区 8/9 映射到 2 个 MPI 进程的选中流体 patch 新重放。历史 32-rank 作业全系统归约后向量及共享行的固体贡献属于待取证范围。

三进程双域小网格提供了完整 SNES 装配的独立补证。直接读取 `accepted3`、`trial3`、`shared3` 三组 `postcoo` 与 `rows`，分别核验全部 99 条 owner 行、原始 `SLOT` 和实际 `PACK`、`full−complement` 与 selected COO，以及单独的 ADD 装配。差值上限分别为 `1.39e-17`、`3.47e-18`、`7.72e-19`。共享组有 10 条由多个源 rank 汇入的行。独立原式另重算 11 个流体单元时刻的体面贡献。网格与固体项在此组仅校验捕获 `SLOT` 的路由和闭合。该实验运行 Windows PETSc 3.25.5 和 3 个 MPI rank，是单独小网格上的完整调用路径证据。

证据来自 772 的原生重启抽取、Astra 的局部编译捕获和 Sol Low 的离线空间重算。当前目录还用本地原始 VTU 逐点校验了第 1、80 步选中节点的速度、压力、位移及 svFSI Tet4 排列。第 8、34 步来自服务器抽取和源文件指纹。现有六场轨迹比较是 772 与各 EONSim 端点输出的比较。残量样本用 772 的共同端点或阶段量固定输入，能隔离空间离散和端点重建。

## 单因素选项

`fsi.svfsi_grad_div` 只针对动量 `tau_C div(u) grad(N)`。在仿射 Tet4 中，散度与梯度在单元内恒定。对 svFSI 父单元第四顶点约定的度量计算四个 Gauss 点的 `tau_C`，再取等权均值。独立同状态预测给出入口首步目标差 `5.15948 → 1.53e-14`，第 34 步流体内部目标差 `8.23457 → 1.97e-14`。与实际兼容臂编译输出对照，候选与基线逐节点 raw 差的绝对偏离为 `2.33e-14`，检查覆盖 62 个体单元时刻，面项及连续性逐位相符。入口首步 patch 的总动量差 `5.09467 → 0.142738`。

## 八端点试验与签发

试验提交 `8277b857a79e16ab515054b9a342feb4035670a2`。实际 ELF SHA-256 为 `05ac3ea0a46580f60d11e0209f87673f71d729bb995aa8cfcac936d46ba57f1f`。Slurm 作业 839 在 `node01` 使用 32 rank 和 SuperLU_DIST，八步完成，退出 `0:0`。基线的 28 个参考输入文件与候选逐个 SHA 相同，含 8 个 VTU 和 8 个原生重启。原网格、分区和启动命令均有收据。配置删除唯一新增的 `svfsi_grad_div: true` 后与 816/827 基线字节相同。5 项定向 CTest 全通过，实际入口两 Tet4 的隔离方向导数最大绝对差为 `5.90e-11`。

下表以 772 为共同参考。相对 L2 百分数和绝对 RMS 使用同一参考质量矩阵。改善计数覆盖全部八步。

| 场 | 改善步数 | 第 8 步 RMS 816 → 839 | 第 8 步相对 L2 816 → 839 |
| --- | ---: | ---: | ---: |
| 流速 | 3/8 | 0.0982455 → 0.138405 | 0.754755% → 1.063277% |
| 压力 | 0/8 | 17.0180 → 29.7054 | 0.162970% → 0.284468% |
| 壁速度 | 0/8 | 0.0257758 → 0.0491354 | 0.285588% → 0.544405% |
| 壁位移 | 0/8 | 7.76958e-6 → 2.00148e-5 | 0.180287% → 0.464428% |
| ALE 位移 | 0/8 | 4.69614e-6 → 1.33028e-5 | 0.150229% → 0.425557% |
| 界面位移 | 0/8 | 8.31396e-6 → 2.14018e-5 | 0.182101% → 0.468765% |

流速第 1 步 RMS 减少 49.02%，第 2 步减少 22.84%，第 3 步减少 0.98%，第 4–8 步均退化。839 的两个域端点最小 Jacobian 为 `0.97190447` 与 `0.99770750`，两个域阶段最小 Jacobian 为 `0.97328542` 与 `0.99784694`。32 条字段接受记录通过原门槛，最接近门槛的 RMS 为首步结构块的 0.8742%。到第 8 步，两侧界面位移与流固速度跳量、ALE 与结构的速度跳量均为零，界面最大位移从 `0.02184325` 到 `0.02190042`。

**签发结果**。同状态 `grad_div` 差与隔离修改均已核验。839 证实该修改可降低最初三步的流速差，但随后流速和其余五场的退化使候选不能通过物理验收。补丁仅归档供复现，生产兼容项不合入，80 步扩展取消。

**最终代码审查**。兼容实现仅替换 assembled `grad_div` 系数，读取当前物理步长，速度与几何导数通过已有 AD 入口计算。开关有 checkpoint 签名，未实现该系数导数的缓存路径有显式拒绝，解析压力列仍用原来的 `tau_M`。实验补丁在当前本地诊断分支通过 `git apply --check --whitespace=error-all`。公式以原始第四局部顶点为度量原点，使用归档补丁复现时应保持此局部顶点约定。

**下一个最小实验**。回到 816 的 (h) 和原 `regular_tet`，只交换入口规定压力牵引使用的面积向量求值层 `X+Dg → X+Do`。先用首步面 52、入口交线面及其父 patch 做零新增 Slurm 的定向重放，比较原本 `0.57591` 与 `0.67574` 的牵引差，并对当前与滞后几何的方向导数分别闭合。回流面积、相对法向速度、体稳定化和时间推进保持原定义。随后在原首步冻结切线下检查该载荷差是否给出与实际入口流速误差一致的修正方向，满足时再使用一次短窗预算。剩余 VMS 动量项，尤其第 8 步壁面 patch 的 `tau_B` 项，保留为独立备选。时间加密已有数据在第 8 步把跨程序速度 RMS 从 `0.09825` 增至 `0.11573`、`0.16088`，这轮没有证据支持优先用更细时间步代替边界隔离。

## 输入与复现

独立工具使用 Python 3.11 以上与 NumPy。下面相对路径从同时包含独立目录、原仓库和 Astra 捕获目录的工作区根目录解释。官方网格来自 svFSI-Tests `c38514ff7d7128583ec530971080dd0fac8026bf`。参考求解器 `7bdb74cdd517310d6bf32c0bb7d42072aeac8658`，EONSim 候选 `926c8bae0cb66c1130a8bd296fc998d366a83d05`，本地归一化读取代码位于交付基线 `d4eddde`。服务器使用历史原件和原生 ELF 哈希。独立核验由本聊天实际模型 GPT‑6.2 Sol 完成，运行环境未提供可核验的当前推理档位。Astra 源码与捕获档位、Sol Low 现场执行档位以各自调度收据为准。

`spatial_velocity.py` 接收仓库既有 schema v1 的正式归一化 NPZ。两份 NPZ 必须按同一时间序列和稳定节点身份注册。分区以任何 Tet4 顶点连到官方 VTP 边界作为接触条件，有重叠时入口优先，其次出口，再界面。保留全部接触掩码和互斥分区。区域相对 L2 用区域自己的参考范数，平方贡献用全流体平方误差作分母。绝对 RMS 以对应参考体积为分母开方。单元的参考质量矩阵为 `V (I + 11ᵀ)/20`。十个轴向箱沿官方入口、出口面积重心轴投影。第四个时刻以区域与轴向联合误差分布到固定时刻的最小总变差乘全域 RMS 权重，第 34 步得分 `0.34718`。样本保留官方原始编号和拓扑。

`replay_residual.py` 接收 schema 1 的 772 历史 JSON。每个步以原始 lumen 点 ID 为键，记录七分量 `Y/A/D`、rank/local 副本、时间和原件 SHA-256。保留源坐标以及原始体单元次序。svFSI 文件读入交换原始 Tet4 的前两顶点，使用第四顶点为父坐标原点。EONSim 用原始 VTK 方向，在四个时刻经 32-rank 分区记录核对了样本单元排列。两程序有同一个参考压力基准，即出口零施加牵引。带符号分量按动量 x、y、z 和连续性保存，差为 EONSim 减 svFSI。

```bash
b=pipe3d-residual-independent
s="$b/server-Po78DDCf"
t="$b/docs/research/data/fsi-benchmark-01"
a=pipe3d-residual-astra
d=EONSim-pipe3d-next/docs/research/data/fsi-benchmark-01
out=reproduced-pipe3d
mkdir "$out"
python3 -B -m unittest discover -s "$t" -v
for step in 1 8 34 80; do
  python3 -B "$t/replay_residual.py" --reader-dir "$d" \
    --official-repo fsi-benchmark-01-svFSI-Tests \
    --history "$s/history-spatial-step$step.json" --samples "$s/772-vs-827/samples.json" \
    --native-vtu-dir fsi-benchmark-01-sol-evidence/raw-checked-772 \
    --output "$out/replay-step$step.json"
  for mode in common native; do
    python3 -B "$t/check_residual_capture.py" --capture-dir "$a/receipts/spatial-$step-$mode" \
      --fixtures "$a/real/spatial-$step" --independent-replay "$out/replay-step$step.json" \
      --owners "$s/owners-spatial-step$step.json" --output "$out/spatial-$step-$mode.json"
  done
done
for name in constant affine moving; do
  python3 -B "$t/check_residual_capture.py" --capture-dir "$a/receipts/$name" \
    --fixtures "$a/fixtures" --output "$out/$name.json"
done
python3 -B "$t/summarize_residual.py" --server-dir "$s" --replay-dir "$out" \
  --audit-dir "$out" --astra-regions "$a/receipts/regions.json" --output "$out/summary.json"
python3 -B "$t/check_grad_div_capture.py" --astra-root "$a" --server-dir "$s" \
  --output "$out/grad-div-single-factor.json"
python3 -B "$t/check_owner_capture.py" \
  --capture "$a/eonsim/tests/pipe3d_replay/eon_patch_step1.json" \
  --replay "$out/replay-step1.json" --owners "$s/owners-spatial-step1.json" \
  --output "$out/eonsim-owner-step1.json"
python3 -B "$t/check_full_postcoo.py" --receipts "$a/postcoo/receipts" \
  --output "$out/eonsim-full-postcoo-3rank.json"
python3 -B "$t/check_inlet_patch.py" --native-patch-dir "$s/native-patch" \
  --replay "$out/replay-step1.json" --output "$out/svfsi-server-inlet-step1.json"
python3 -B "$t/compare_short_window.py" \
  --baseline "$d/next-validation/772-vs-926c8ba-endpoints.json" \
  --candidate "$b/residual-acceptance/job839/772-vs-grad-div-endpoints.json" \
  --output "$out/816-vs-839.json"
```

本独立包保留签发所依赖的重放输出、闭合收据和源码。空间五组数据、重启抽取及分区映射由已有共享输入归档提供。以上复现过程只读既有轨迹与 Astra 保存的输出。

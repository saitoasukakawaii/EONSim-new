# 全状态 1D 外推与 POD 相位修正

该模块使用第一周期的场快照估计低阶空间残差。按相位输出预测增量，在原历史上计算覆盖率与盲预测误差。该过程不启动 3D 求解，不导出可重启的检查点。

## 输入与运行

沿用[全状态外推](FSI_FULL_CYCLE.md)的网格、匹配界面、固定端环、固定步长、入口、WK3、首周期末干预和软件环境。重新编译当前 cycle_map.cpp。新命令 4 输出每个指定相位的末端状态和前一个 3D 时间间隔起点。默认每周期 8 个均匀末端快照，要求步数为 8 的整数倍。各间隔处应有唯一的 v3 检查点世代，周期末按原 cycle-N.current 选择。需要每周期单独保存的完整流量历史和 after1.json、after2.json。

以下命令以 EONSim 为当前目录。FIRST 指向仅有第一周期输入的算例副本，含同源的检查点、分区、初始文件、首周期历史、网络与配置。CASE 指向核验用完整算例，MESH 含配套 fluid.npz 和 solid.npz。FULL 指向此前用相同首周期资料生成的 full_cycle 输出目录。依赖与编译参数同前述说明。每个算例使用独立新目录 W。

~~~sh
set -e
export PYTHONPATH="$PWD/scripts"
python tests/test_pod_cycle.py -v
mkdir -p "$W"
python -m fsi_1d.phase_snapshots "$FIRST" "$MESH" "$W/c1" 1
python -m fsi_1d.phase_response "$FIRST" "$W/c1" "$FULL" ./cycle-map "$W/map"
python -m fsi_1d.pod_cycle "$FIRST" "$MESH" "$W/c1" "$W/map" "$W/pred" \
  --fluid-rank 3 --wall-rank 2 --penalty 1
sha256sum "$W/pred"/* > "$W/sealed.sha256"
sha256sum -c "$W/sealed.sha256"
python -m fsi_1d.phase_snapshots "$CASE" "$MESH" "$W/c2" 2
python -m fsi_1d.phase_snapshots "$CASE" "$MESH" "$W/c3" 3
python -m fsi_1d.score_pod_cycle "$MESH" "$W/c1" "$W/pred" "$W/c2" "$W/c3" "$W/score"
~~~

## 计算路径

1. [读取相位场](../../scripts/fsi_1d/phase_snapshots.py)核对时钟、端口 Pc、分区、节点、变形界面和 RCR 重放。以参考截面材料点跟踪每次变形。第一个训练样本取 T/8，最后一个取 T，不重复计入周期起点。
2. [生成响应](../../scripts/fsi_1d/phase_response.py)校验前次 full_cycle 结果的输入散列和初末截面。对基准态、计入原更新的 C2、由预测末态起步的 C3、固定点分别调用 1D 单周期映射。速度和面积导数用相位末最后一个 3D 时间间隔计算。终点与已封存的全状态预测须一致。
3. [训练](../../scripts/fsi_1d/pod_cycle.py)先扣除各相位实际截面状态的代数映射。参考面积来自初始几何，流量和面积变化率基准置零。残差去均值后以参考体积集总权重做[快照 POD](../../scripts/fsi_1d/pod_basis.py)。壁面位移、速度各除以自身训练均方根后使用同一组模态系数。流速模态在固定端面和界面取零，界面增量由固体给出，固体夹持端不动。
4. 各模态按参考节点最近中心线站点归组，在能量最大的血管段选择一对 1D 特征。流体为段平均 Q/A 及其导数，壁面为平均 A 及其导数。用 C1 基准 1D 特征与三维残差系数配对，特征标准化后作岭回归。模型应用时仅取相位匹配的预测特征与基准特征的差，因此截距抵消。惩罚系数针对误差平方和，未按样本数平均。低秩退化会报错。
5. [留出核验](../../scripts/fsi_1d/score_pod_cycle.py)在预测文件封存后才读取 C2 和 C3。对每个相位比较保留 C1 的 A、单用 1D 的 B、叠加 POD 的 C。forecast 模式预测历史轨迹。candidate 模式对固定点施加原 full_cycle 的共同松弛与限幅，两个对照均使用同一个候选。两种模式不能拼成一次实验。体积权重、相位、入口、站点以及训练文件散列均要匹配。

## 文件与判读

- training.json 记录模态能量、主导血管段、标准化尺度、训练系数、回归斜率和预测增量。basis.npz 中 u、d、v 为原网格顺序的空间模态，full2U、full2W 等为对应相位系数增量。lift0.npz 至 lift7.npz 为 1D 对照增量。按相位在 C1 场上先加 lift，再加 correction(basis, key, i) 即得 C。key 为 full2、full3 或 fixed，i 从 0 开始。压力沿用 1D。
- errors.csv 中 A、B、C 为每组同相位空间均方根误差，gain_vs_B_pct 为 100 × (1 − C/B)。向量使用三分量，wall_joint 用训练尺度归一化。对小分母宜同时报告绝对误差和组间平均误差的比值。
- coverage.csv 分开报告实际跨周期变化量和扣除 1D 响应后余量的投影能量。位移与速度分量各自可独立投影，联合指标强制共享系数。最佳投影依赖事后观测，不能当作预测效果。训练能量、留出覆盖率和实际误差降幅不能混用。
- 离线增量保留固定端口与无滑移约束，尚未验证离散散度、ALE、结构动力平衡或积分历史，不能直接写入重启。8 个均匀时刻无法分辨更高频率的状态。测试记录见[会话日志](CODEX_SESSION_LOG.md)。

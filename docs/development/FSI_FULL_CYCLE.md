# 全血管 A、Q、Pc 周期外推与离线核验

本模块读取 3D FSI 已有的匹配网格检查点和原 1D 网络。它对内腔每个 1D 单元的面积与流量、所有出口电容压做缺陷迭代，输出预测、候选增量和与原有轨迹的差值。没有 3D 时间推进操作。自动更新检查点、离散守恒投影、动力平衡和积分历史重建均未启用。

## 构建与启动

使用 [Pc 单周期求解器的构建说明](FSI_BIASED_CYCLE.md) 重新编译当前的 [cycle_map.cpp](../../scripts/fsi_1d/cycle_map.cpp)。新命令 2 输出预热状态，3 设置 Pc 和交错的 A、Q 并推进单周期。旧命令 0 和 1 仍可用。Python 至少 3.10，需 NumPy、SciPy、PyYAML 和 h5py。服务器没有 h5py 时，可将 EONSIM_HDF5_LIB 指向含 libhdf5.so 和 libhdf5_hl.so 的求解器依赖目录。后一方式针对 Linux 上使用 64 位 hid_t 的 HDF5 1.10+ 构建及本项目的一维 8 字节原生数据集。

在 EONSim 根目录执行。CASE 为原历史目录，MESH 为对应 fluid.npz、solid.npz 的目录，WORK 为新工作目录。阶段之间文件落盘，封存后再核验。算例匹配时 MESH 可以与 CASE 相同。

~~~sh
set -e
export PYTHONPATH="$PWD/scripts"
python tests/test_full_cycle.py -v
python tests/test_biased_cycle.py -v
mkdir -p "$WORK/input/results"
python -m fsi_1d.restrict_cycle "$CASE" "$MESH" "$WORK/cut"
cp "$CASE"/{case.json,seed.json,network.yaml,after1.json} "$WORK/input/"
cp "$CASE/results/field.csv" "$WORK/input/results/"
cp "$WORK/cut/sections.npz" "$WORK/input/"
python -m fsi_1d.full_cycle "$WORK/input" ./cycle-map "$WORK/pred"
sha256sum "$WORK/pred/forecast.npz" "$WORK/pred/full.json" > "$WORK/sealed.sha256"
sha256sum -c "$WORK/sealed.sha256"
python -m fsi_1d.score_full_cycle "$CASE" "$MESH" "$WORK/pred" "$WORK/score"
~~~

本版限定于 [运动初场](FSI_INITIAL_MOTION.md) 所用的受载参考构型、零初始位移、三维弹性匹配 Tet4 双域、固定入口和出口端环、均匀 1D 单元。CASE 还需 input/initial.dat、network_geometry.json、partsN、cycle-1.current 和对应 checkpoint/generation_* 的原生 v3 HDF5 文件。只支持物理布局为三分量流速、压力、ALE 位移、三分量固体速度的十列记录。C1 后有一次实际干预，其记录为 after1.json。C2 后无干预。评分才需 cycle-2.current、cycle-3.current、相应检查点和两份 field_restart 步号 CSV。

## 算法与文件

1. [检查点读取](../../scripts/fsi_1d/fsi_snapshot.py)依据分区、全局节点计数、时间、步号与 Pc 校验，取每分区自有节点，在参考坐标中匹配流固网格。每次核对界面速度和位移。程序不是完整的求解器检查点签名验证器，须保留同一来源的其余算例文件。
2. [限制到中心线](../../scripts/fsi_1d/restrict_cycle.py)对每个非端部单元用局部切线截取参考四面体。取近中心、环路单一且边缘位于壁面的连通分量。保留参考交点重心坐标并随 ALE 变形。对移动三角片积算物理流量和投影面积，按投影面积计算均压。以壁面环的速度求投影面积导数。剔除切到开口、异常半径、面积或多环的位置。仅在同段内插值和端点常值延伸，一个有效点时以常数代表该段。无有效点的段报错。核验只用实际截面。
3. [全状态迭代](../../scripts/fsi_1d/full_cycle.py)以 1D 周期初态 z 为基准，采用 L(d)=F(z+d)−F(z)。首周期变化 r 包括电容压差、按 1D 基态面积换算的相对面积变化和流量差。令 d₀=r，逐次取 dₖ₊₁=r+L(dₖ)。最大 Pc 残差不超过 0.001 mmHg、相对 A 残差不超过 1e−7、Q 残差不超过 1e−9 m³/s 时接受。80 次未收敛则报错。各次试算重置同一 1D 分叉历史。压力由管律求得，面积变化率用末一个 3D 时间间隔的后向差分估计。最后重复参考输入检查漂移。
4. 全状态预报把实际施加的 C1 末 Pc 更新加入 r，然后递推两次。仅 Pc 对照每次清零 A、Q 输入偏差。二者均加回 C1 末 3D 观测基准。候选增量只取 L(d*)，按 0.5 松弛和 1 mmHg 电容压上限对整个向量共同缩放，起点为未施加旧更新的 C1 末状态。
5. [离线映射](../../scripts/fsi_1d/lift_cycle.py)按等效半径及其时间导数修正径向位移和速度。以四个相邻中心线点插值，用距壁面距离构造截面平均速度差的轴向剖面。固定端环，显式同步界面速度，保留原三维场的其他结构。这种代数延拓不强制每个截面精确通量。直接的截面预测与三维向量误差分开评分。
6. [核验](../../scripts/fsi_1d/score_full_cycle.py)首先构造候选场，随后读 C2、C3。比较同参考节点的压力、三分量流速、固体位移与速度。按参考四面体体积集总加权。截面量按有效站点等权。导出 errors.csv、observations.npz 和 offline_increments.npz。后者按流体和固体原网格顺序输出 du、dp、dd、dv，按端口顺序输出 dpc，均为 SI 单位，仅用于分析。

forecast.npz 中 ids 为有效网格行，values 为初始和 C1 的 A、Q、P、面积变化率。full2、full3、pc2、pc3、corrected、fixed 各有 _station、_cell、_shift 三组数据。_station 是绝对预测，_cell 是面积相对增量、流量增量、压力增量和面积变化率增量除以基准面积，_shift 是 Pc 增量后接逐单元交错的 A、Q 增量。norms 依次为最大 Pc 残差（mmHg）、最大相对 A 残差和最大 Q 残差（mL/s）。

历史预报误差、修正状态与后两周期之间的距离、实际 3D 收敛速度是三个不同问题。本模块只验证前两项。数值证据和边界见[会话日志](CODEX_SESSION_LOG.md)。

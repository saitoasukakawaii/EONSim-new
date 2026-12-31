# 从截面结果准备单体 FSI 初场

已有完整 1D 端面波形时，可接着使用[周期电容初压、外推和多出口修正](FSI_PERIODIC_RCR.md)。

[scripts/fsi_1d](../../scripts/fsi_1d/) 是 EONSim 的单进程离线预处理模块。适用范围为一个入口、一个或多个 RCR 出口、静止起始的流固界面及匹配的双域 Tet4 网格。可以处理分支、盲端和带独立环路通量的网络。入口、压力和流量采用同一相位与同一参考压。

在仓库根目录执行下列命令。Python 3.11 环境中需要 NumPy、SciPy、VTK 和 PyAMG。验证组合为 2.4.6、1.16.1、9.2.6、5.4.1。

~~~sh
PYTHONPATH=scripts python -m fsi_1d /path/to/case.json
PYTHONPATH=scripts python -m fsi_1d.audit /path/to/case.json
python tests/test_fsi_1d.py
~~~

PowerShell 可先执行 `$env:PYTHONPATH=(Resolve-Path scripts).Path`。输出目录由每个 JSON 单独指定。默认重建对应输出。已有同一网格时可传 `--reuse-mesh`。仅在同一输入已完成第一轮且尚未平滑时，允许与 `--reuse-projection` 同用以复用该轮结果。每次使用独立的输出目录，仅采用命令退出码为零且通过当前复核的文件。

## 输入

路径相对 JSON 所在目录，网格文件相对 mesh_root。两份 VTU 各有物理表面 VTP。全部外表面三角形必须恰好出现一次。流固两套边界标签互不重复。例中流体标签 1 是入口，2 是出口，3 是内壁。固体标签 11 是内壁，12、13 覆盖外壁和端环。

~~~json
{
  "mesh_root":"mesh", "mesh_to_m":0.001, "output":"seed",
  "fluid":{"volume":"f.vtu","surfaces":{"1":"in.vtp","2":"out.vtp","3":"wall.vtp"}},
  "solid":{"volume":"s.vtu","surfaces":{"11":"inner.vtp","12":"outer.vtp","13":"ends.vtp"}},
  "wall":3,"inner":11,"inlet":1,"ports":{"P1":2},
  "curves":"centerlines.csv","vessels":"vessels.csv","samples":"section_samples.csv",
  "boundary":"boundary_cycle.csv","rcr":"outlets.csv",
  "divergence_smoothing":48,
  "sections":[{"name":"trunk","vessel":"A","weak_check":true}]
}
~~~

| 数据 | 必需的 CSV 列 |
|---|---|
| curves | curve,s_mm,x_mm,y_mm,z_mm,tx,ty,tz，曲线上按弧长递增 |
| vessels | vessel,curve,start_mm,end_mm，允许反向 |
| samples | vessel,local_s_m,P_Pa,Q_m3_s,A_m2,x_m,y_m,z_m,tx,ty,tz，按每段局部弧长递增，正切向与流量正向一致 |
| boundary | time_s,Qin_m3_s，首点为零时刻，末点为周期，流量首尾相同 |
| rcr | port,Q_out_m3_s,P_face_Pa,R1_Pa_s_m3,R2_Pa_s_m3,C_m3_Pa,Pout_Pa，端面量按出口向外为正 |

入口流入取正，出口流出取正。输入和网格必须已配准。端口标签需按位置核对，模块不能推断解剖名称。静止壁面不能容纳任意瞬时储血率，默认允许的失配上限为出口流量绝对值之和的 1%，可用 max_relative_imbalance 配置。差值按各出口绝对流量加权分摊。校正后的 Pc = Pface − R1 Q 保持端面压力。平面入口法向误差超过 1e-10 时，仅在指定 flatten_tolerance_m 允许的范围内调整副本，并同步共享点。

可选 links 中每条记录含 curve、from、to、flow、area_m2。前者是独立连接路径，from、to 是两端压力来源段，flow 指定借用有符号流量的短段。带实体破口时无需额外施加一维破口阻力。

sections 使用 vessel 和从零计数的 sample 选截面，默认取中间采样点。也可给 origin_mm 和 normal。选取切平面上距锚点最近的连通分量。检查截面面积，避免切穿多个相连分叉。无 balance 的截面仅测量。示例 `"balance":{"P1":1,"side":-1}` 表示 P1 出口通量减去 side 中间采样点流量。inlet 在此表达式中取外向负值。对于独立环路可在一个横截面给出 balance 和 `"loop":true`，约束几何流量和跨越该环路的离散通量。其他截面用 weak_check 复核。存在冗余或互相矛盾的约束时应重新选面。

## 数值与输出契约

- 从管段插值得到中心线站点。多源最短路仅沿流体网格边传播，结合壁距、Q/A 和切向构造速度起点。压力与速度沿流体邻接关系进行五轮局部平均。端口以三角形 P1 通量积分归一。所有四节点均受约束且无自由邻点的边缘支撑区采用零速过渡。
- 在内部速度自由度上，令 B 为各节点的积分连续性行及指定截面行，M 为集中体积加内部体积中位数的对角阵。求解 B M⁻¹ Bᵀ λ = B u − b 后修正 u ← u − M⁻¹ Bᵀ λ。去掉常数乘子模态，保留所有节点的独立复核。标量乘子不覆盖一维压力。
- 可选 divergence_smoothing 次单元散度下降保持端口和壁面速度。再次投影，仅在整体单元散度均方根下降时选取新场。稀疏系统仅用于插值和运动学约束。无动量方程、结构方程、MPI 初始化或时间推进。
- fluid.msh、solid.msh 为 SI 制 Gmsh 2.2，体标签 1 和 2。initial.dat 按流体节点逐行写 x y z u v w p weight，坐标和速度单位为 m 和 m/s，压力为 Pa。initial.vtu 供 ParaView 检查。segment 编号对应 mapping.json 中从零开始的标签序列。
- initialization.yaml 是需要合并进弹性 FSI 输入的配置片段。保留主算例的材料、网格与固体约束、时间积分与求解选项，确保相对路径正确。入口流量剖面取初场第八列。出口只配 RCR。不得与中性状态导入或已有重启历史混用。
- audit.json 来自文件回读。检查 Gmsh 坐标、拓扑、法向、壁速、入口重建、端口流量、RCR、电容初压和几何截面。独立通过每个四面体的速度梯度验证散度定理及 P1 节点连续性。外边界误差限 1e−8 mL/s，节点最大弱残差限 1e−7 mL/s，约束截面限 1e−6 mL/s。weak_flow_ml_s 是以节点阶跃的梯度对速度积分，flow_ml_s 是实际几何切面 P1 通量。两者可能不同。
- 节点弱守恒不能保证逐单元零散度。报告中另列体积加权均方根、99 分位和最大绝对散度。检查未约束截面的实际偏差。静止界面、稀疏轴向数据及基于单一相位的假设无法确定三维固体预应力、瓣膜运动或周期历史。

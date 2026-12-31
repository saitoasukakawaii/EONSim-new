# 从 1D 波形初始化 WK3 并在周期末修正

适用于 EONSim 中采用固定时间步、固定 RCR 出口、恒定远端压、有周期入口且无启动斜坡的 svFSI generalized-alpha 模型。要求启用 `endpoint_linear` 与端面历史。每个周期必须包含整数个时间步。需要 NumPy，生成 1D 响应另需 PyYAML 和支持 PcInit 的 EONCardio1D 可执行程序。所有初压、响应和更新文件用 Pa、s、m³/s。按算例中 rcr_outlets 的顺序指定流量列和对应末端血管。

## 1D 周期初压

先按[初场说明](FSI_INITIALIZATION_1D.md)生成相同相位的 3D 初场、入口波形和实际 RCR。下面从一个完整周期的 1D 端面流量计算初始 Pc。相位单位 s，取原始 1D 波形上对应于 3D 启动的时刻。示例的流量单位为 mL/s。文件必须包括周期末端点，时间列从 0 或第一采样时刻开始。若两端都提供，流量须闭合。保留反流和折线节点。

~~~sh
export PYTHONPATH=/path/to/EONSim/scripts
python -m fsi_1d.periodic --report seed.json seed template.json final.csv case.json \
  --time-column t_end_s --phase 0.44955482033117744 --scale 1e-6 \
  --columns BA_Q_mL_s LCCA_Q_mL_s LSA_Q_mL_s DAo_Q_mL_s
python -m fsi_1d.response case.json network.yaml /path/to/HREATS-TFBLAB probes \
  --labels B1 B2 B3 AortaOut
~~~

仅写入新的 case.json 内的 initial_capacitor_pressure。文件放在同一算例目录，保留其他相对路径。核对报告的 Q0_m3_s、P0_Pa 与端口的实际初场。当前接口不会重建 3D 速度、壁面位移或预应力。若入口或端口不匹配，应重新生成同相位的初场。为避免污染前次试验，使用新的输出路径和 probes 目录。

分段线性流量的电容压衰减因子为 \(a=\exp[-T/(R_d C)]\)。以 \(P_d\) 启动重放一次，周期初压为 \(P_d+[P_c(T)-P_d]/(1-a)\)。通过再次积分检查闭合。该固定点以给定流量为条件。

## 联合修正

1D 求解使用同一网络与 RCR，入口采用新算例的相位。固定各支的初始管律压力，逐支扰动 Pc，估计 \(J_{ij}=\partial P_{c,i}(T)/\partial P_{c,j}(0)\)。每个出口用两组中心差分，共 4N 次单周期运算。初始管律压力用各出口初压加均分流量的近端压降后取均值。这个近似没有包含所有壁面和 3D 流量自由度。检查步长减半的矩阵相对变化、谱半径和条件数。每次变更网络、入口、支撑或 RCR 后重建响应。

以 1 s、0.25 ms、每周期 4000 步为例，令 case.json 的 steps 能覆盖试验全程。先按通常启动命令加 -checkpoint checkpoint -stop_after 4000，保留每步历史。下面检查第一周期并生成受限修正。

~~~sh
python -m fsi_1d.periodic --report after1.json cycle case.json results/field.csv seed.json \
  --response probes/response.json --update first.update --relax 0.8 --limit-pa 133.322
~~~

一周期历史包括首个接受步至周期末，不重复起点。输入起点取实际 Pc 和 Q。逐步重放与原生 Pc 的最大误差须小于 0.001 Pa。固定流量外推用最后一个流量替代周期起点并闭合折线，比较整周期均压。该诊断独立于联合修正。

若 \(r=P_c(T)-P_c(0)\)，则起点修正是 \((I-J)^{-1}r\)，应用到**末端**的修正是 \(J(I-J)^{-1}r\)。独立出口时 \(J=\mathrm{diag}(a)\)，得到 \(a r/(1-a)\)。联合求解后整体缩放并限制最大分量，保持方向。更新只用于寻找周期解的预计算，跨修正点的轨迹不代表连续物理瞬态。

在相同的求解命令上加 -restart checkpoint -checkpoint checkpoint -stop_after 8000 -fsi_periodic_update first.update。必须使用带此选项的求解器，核对每个端口的 periodic_rcr 日志。程序只在成功恢复检查点后读取一次。校验步号、时间、标签、原 Pc 和端口压力。同步平移电容压力与近端总压，按原端面流量重算电容压变化率。历史和网格保持原样。流固域从下一步重新求平衡。恢复普通计算时移除该选项。

~~~sh
python -m fsi_1d.periodic --report after2.json cycle case.json results/field_restart4000.csv after1.json
python -m fsi_1d.convergence case.json seed.json results/field.csv results/field_restart4000.csv \
  --applied after1.json --report two.json
python tests/test_periodic_rcr.py
~~~

仅需离线重放时省略 --response 和 --update。比较多个周期时按顺序列出每个周期的历史，若共用一个 CSV 则重复其路径。--applied 只列实际应用过修正的报告。每个历史需有同名前缀的 _pressure_faces.csv。用端面平均压力和净外流量的同相位 L² 差除以后周期 L² 范数。检查各支压力 <1%、流量 <2%、净流量占比变化绝对值 <0.2 个百分点、后一周期固定流量外推的均压偏差绝对值 <0.5 mmHg。门槛为算例研究设置。另核验守恒、最小变形雅可比和局部量，建议至少保留一个未施加修正的验证周期。

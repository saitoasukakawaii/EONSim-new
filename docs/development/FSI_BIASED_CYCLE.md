# 用首周期 3D 数据校正 1D 单周期映射

该模块用于离线预测多出口 WK3 电容压和流量。入口、外壁支撑、RCR 和相位保持不变。它只读原算例和已接受的端点历史，生成新的报告目录，不写 3D 更新文件，不启动 FSI。既有重启更新流程见 [WK3 周期修正](FSI_PERIODIC_RCR.md)。

## 输入和适用范围

- 从已有的 1D 初始化和 3D 作业取得 `network.yaml`、`seed.json`、`case.json` 和只含第一个完整周期的 `results/field.csv`。seed 的 columns 按 RCR 标签顺序给出 1D 末端血管的 label。本版要求两者同名。入口表须按 3D 每步采样，包含周期起点和终点。使用 SI 单位。
- 若 C1 末确实执行过原来的周期修正，提供生成该次更新的 `after1.json`。它只决定历史轨迹从何处继续。无更新时省略该文件。暂不支持 C2 末再次干预的历史。
- 适用于 CPU、固定步长、单流量入口、无记忆的弹性动脉网络，允许原模型中的外壁支撑和 Riemann 分叉。1D 每周期步数须为 3D 的整数倍。1D 血管的黏弹性和 Womersley 摩擦历史、加速器及参数调优不在本次实现范围。这里的限制不涉及已有 3D 速度剖面的初始化方式。
- 3D 侧沿用 [Ports](../../scripts/fsi_1d/periodic.py) 的约束，包括固定出口、固定远端压、无启动斜坡、endpoint_linear 积分和完整的端点流量与压力记录。核验时还需要后续完整周期及配对压力面文件。

## 构建与运行

在 EONSim 根目录运行。用与生成该网络结果时一致的 EONCardio1D CPU 库。下例中 ONE 指向具有 src/include、build 的源码树，YAML 指向 yaml-cpp 安装目录。编译器、宏和 ABI 要与静态库匹配。可从原 CMake 的 HREATS-TFBLAB.dir/flags.make 读取实际选项。

~~~sh
g++ -O3 -std=gnu++20 -DNDEBUG -fopenmp -DHREATS_HLL_SIMD -DHREATS_NODE_PLAN \
  -I"$ONE/src/include" -isystem "$YAML/include" scripts/fsi_1d/cycle_map.cpp \
  "$ONE/build/libeoncardio1d.a" -L"$YAML/lib" -Wl,-rpath,"$YAML/lib" \
  -lyaml-cpp -lpthread -o cycle-map
export PYTHONPATH="$PWD/scripts"
python tests/test_biased_cycle.py -v
python -m fsi_1d.biased_cycle "$C1" ./cycle-map "$OUT"
sha256sum "$OUT"/prediction.json "$OUT"/forecast.npz > "$OUT"/sealed.sha256
~~~

C1 指向只有首周期资料的输入目录。OUT 必须是新路径。需要 NumPy 和 PyYAML。第二次试验使用不同 OUT，可加 `--tol-mmhg 0.00001`。单周期求解器的标准错误和进度写入 worker.log。个别输入不兼容时先检查实际网络和首周期记录，避免用其他模型的默认参数代替。

核验和预测是两个入口。FULL 中所用的首周期输入必须逐字节匹配 C1。设每周期 N 步，FULL/results 还须包含 field_restartN.csv 和 field_restart2N.csv 及各自的 _pressure_faces.csv，名称中的 N、2N 换成实际步号。各文件只放对应周期。保持原始相位，不重新拟合。

~~~sh
sha256sum -c "$OUT"/sealed.sha256
python -m fsi_1d.score_biased_cycle "$FULL" "$OUT" "$OUT/scores.csv"
~~~

## 计算与输出

1. [单周期求解器](../../scripts/fsi_1d/cycle_map.cpp) 预热至少 32 周期，最多 100 周期。要求周期边界最大电容压差小于 0.133322 Pa、相对面积差小于 1e−5、流量差小于 1e−9 m³/s。保存管段数组、端点星状态及分叉历史。每次试算从同一时钟和状态出发，按端口顺序只替换电容压向量 x，得到周期末电容压 F(x) 和可选的流量序列。首尾重复参考输入检查状态是否泄漏。
2. [预测程序](../../scripts/fsi_1d/biased_cycle.py) 以 x0、x1 表示 C1 起始和修正前末端的电容压。固定 D = x1 − F(x0)，从 x1 开始按 G(x) = F(x) + D 迭代。当最大绝对残差小于 0.01 mmHg 时记录当前 x*，达到 100 次仍未满足则报错。建议修正向量为 0.8 (x* − x1)，如有分量超过 133.322 Pa，统一缩放到该上限。松弛只用于建议修正。
3. 历史预测使用 G(x1 + Δold) 得到 C2 终点，再以此为起点求 C3。Δold 来自实际执行的 C1 修正。未更新时取零。两次预测均不读取后续 3D 结果，且不依赖固定点的停止容差。流量为原 C1 波形加上本周期 1D 试算相对参考试算的流量差。它保留首周期 3D 扰动，不能独立预测局部涡流或壁面模态的变化。
4. prediction.json 记录输入和可执行文件散列、预热、偏差、迭代、历史修正、建议修正和两次预测。forecast.npz 的 q_m3_s 维度依次为预测周期、3D 步末、出口。数据以 Pa、m³/s 为单位。运行异常时不要将残留目录视作完整预测。
5. [独立核验](../../scripts/fsi_1d/score_biased_cycle.py) 校验端面外向流量、时钟、网格雅可比、RCR 重放和入口。scores.csv 中 Pc 为电容压，Pb 为 Pc + Rp Q，均按 mmHg 报告。Pb 对照来自 WK3 端口。流量均值按 mL/s 报告，相对 L² 误差按参考波形范数归一化。固定点与观测终点之差只作诊断，不能作为固定点的真值误差。

## 如何解释对比

若 F 在所用扰动范围内接近仿射，则 G(x) 近似 x1 + J (x − x0)。此时未限幅的末端增量与旧响应矩阵法相同。四例首周期回测中，32 个预测终点与原响应矩阵预测的最大差为 0.000366 mmHg，详见[会话记录](CODEX_SESSION_LOG.md)。只有在另行比较实际接受不同更新的 3D 轨迹后，才能评价节省的 3D 周期数。

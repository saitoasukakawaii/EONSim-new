# svFSI B 的第四次网格校正

32-rank B 对照尚未完成 20 步。旧作业 438 在 780 s 内接受两步。作业 467 保留 FS 子空间 850，单独给网格 CG 启用原生 RCS。前三次 MS 用 922、881、815 次迭代达到其原生判据，随后第四次 FS 耗尽 17,020 次迭代，第四次 MS 耗尽 2,000 次。作业 494 测试原生 FS BIPN，也没有产生合格轨迹。EONSim/svFSI 外部配对缺失。原生作业使用 svFSI 的缩放残量设置，EONSim 的 STRICT-v1 与 CALIBRATED-v2 资格另行记录。

## 相同方程与返回向量

作业 527 复用 467 的二进制对象、完整输入和分区。先重新链接原始对象并对二进制做 SHA-256 相等检查，再仅替换 `LS.f.o`，围绕原始 `FSILS_SOLVE` 保存 MS1、MS4 各 rank 的输入、约束权重、映射、原始块矩阵、缩放后块矩阵与实际返回解。采集程序在 MS4 返回后退出，接受步数为零。首次外部解析误将分布式 Dirichlet 正权重限制为 1，保留失败日志。原生 `PRECONDRCS` 先对共享结点求和再以 0.5 区分固定和自由分量。按该实现重读相同 128 个分片得到作业 545 和 555 的结果。[原生预条件器](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSILS/PRECOND.f)

两次自由矩阵及其 RCS 矩阵逐项相同，32,256 个自由分量、26,439 个约束分量完全一致，所有被约束返回分量均为零。原矩阵与缩放矩阵的相对对称缺陷分别为 4.22e-17 与 6.32e-17。Jacobi 对称归一化后的最小 Ritz 估计为 2.47e-4，特征残量为 2.36e-9，此项只提供当前试探子空间上的证据。

| 量 | 第一次 MS | 第四次 MS |
|---|---:|---:|
| 原生 CG 迭代 | 922 | 2,000 |
| 原生缩放残量，首 → 末 | 3.95256e-2 → 3.89443e-12 | 5.13113e-9 → 7.30115e-4 |
| 原始自由行 RHS 二范数 | 1.50774 | 1.84757e-7 |
| 用 owner 向量重算的原方程残量二范数 | 4.05345e-10 | 35.0627 |
| 同一残量除以原始 RHS | 2.68842e-10 | 1.89777e8 |
| 用实际 rank-local 返回副本装配的残量二范数 | 4.05350e-10 | 7.42663e-2 |
| 分量后向误差最大值 | 3.04565e-10 | 9.88742e-1 |
| 求解前共享自由 RHS 最大副本差 | 1.38778e-17 | 3.46945e-18 |
| 共享自由返回向量最大副本差 | 3.47704e-16 | 2.37875e-3 |

第四次返回中，全局结点 7591 的 z 分量在 owner rank 24 为 −1.54688641998e-3，在 rank 21 为 +8.31865930542e-4。单副本复算从两个矩阵的对角比得到正缩放 D，验证自由矩阵的 `D A D` 与原生缩放矩阵相对差为 9.63e-17，`||D b||` 与原生初始范数之比为 0.9999999999999993。在同一缩放方程、原 2,000 次上限下，单副本 CG 用 797 次达到缩放真相对残量 9.90839e-11，原变量真相对残量为 3.14348e-10。第一次同法用 922 次，缩放真相对残量为 9.71518e-11。

原生稀疏乘使用本地副本，再通信求和。CG 的全局内积只累计 owner 分量，各 rank 则保留和更新本地的搜索方向、残量与解。作业 555 直接证实了第四次终端解的共享副本分歧，单副本 CG 时间没有计入任何配对样本。要让原生 B 获得配对资格，第四次 FS 和 MS 两个失败都要通过，并完成独立物理验收。[原生通信](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSILS/INCOMMU.f) [原生 CG](https://github.com/SimVascular/svFSI/blob/7bdb74cdd517310d6bf32c0bb7d42072aeac8658/Code/Source/svFSILS/CGRAD.f)

## 原生单方程回放与一次容差对照

作业 560 在导入阶段缺少隔离目录外的 `paired_tube`，未进入 Krylov 求解。作业 564 加入冻结 benchmark 的导入路径和 32 核绑定，在 2 s 内直接从 MS4 原始分片调用原生 FSILS。局部 LHS 排列、owner 和 RCS 后矩阵均逐项相同，2000 次迭代后，起始范数、最终范数和每个 rank 的每个返回分量与 527 的绝对差均为零。每次迭代只在 rank 24 和 21 记录结点 7591 的 z 分量。

该点两个校正副本的原变量差首次非零出现在迭代 1，为 2.176e-21；首次超过 1e-15、1e-12、1e-9、1e-6、1e-3 的迭代依次为 1074、1158、1174、1222、1357。缩放递推残量的最低范数为 8.75537e-19，出现在迭代 803，相对原生初始范数为 1.706e-10。若将同一轨迹与 1e-9 判据对照，迭代 711、712 的缩放残量比分别为 1.03048e-9 和 8.93782e-10；712 对应的节点副本差只有 1.91700e-17。这些时刻只描述此次求解和记录的节点。[原生回放收据及两份原始轨迹 SHA-256](native-ms-564.json)

据此预声明一次 32-rank 原生冷起 B4 对照。由 467 的原版二进制与输入出发，只将网格 RCS/CG 的相对容差从 1e-10 改为 1e-9，并将窗口延至 4 步。FS GMRES 子空间 850、其容差、网格 CG 的 2000 次上限与 1e-23 绝对容差、网格、RCR、输出频率均按 467 冻结。单次预算为 780 s 和进程树 8 GiB。必须通过两条方程的逐次收敛、4 步 RCR 历史、原 B4 直接参考及外部物理预算，才可推进 20 步。

作业 566 使用原版可执行程序，启动时核对了独立 B4 LU 的资格收据、完整保存场哈希和 564 的原始迭代轨迹。新轨迹中首步的前四次 MS 分别用 856、814、738、738 次，第四次缩放残量比达到 9.6e-10。此前的第四次 FS 仍耗尽 17,020 次，缩放比 5.88e-3 高于其 1e-3 限值；第五次 MS 也耗尽 2,000 次，缩放比 7.39e-5。17 次已记录的 FS 及 17 次 MS 中，每条方程各有四次线性失败。

程序在 780.193 s 触及时间预算，进程树峰值 1.302 GiB。原生 RCR 文件有 3 个推进步，末时刻为 0.09375 s。缺少第 4 步和唯一预期的第 4 步流固场，满足外部物理配对资格的窗口为 **0**。此次 B4 时间仅记录失败成本；B20 和外部正式加速比仍缺合格数据。[原生 B4 收据、每次 FS/MS 结果及原始输入/输出哈希](native-ms-566.json)

## 复核

在开发节点用带 NumPy/SciPy 的 Python 复核，保留独占分配。第一条命令从同一服务器上归档的 467 输入重新采集。第二条命令可直接核验原始 527 分片的 SHA-256 并重算所有表中指标。

```bash
tools="$PWD/docs/research/data/fsi-scalable-05"
root="$HOME/workspace/fsi-scalable-05-native-ms"
sbatch --exclusive -N1 -n32 -c1 -t 00:08:00 \
  --wrap="bash '$tools/run_native_ms.sh' native_ms_snapshot.py '$root/new-capture'"
sbatch --exclusive -N1 -n1 -c1 -t 00:03:00 \
  --wrap="bash '$tools/run_native_ms.sh' native_ms_system.py '$root/observe-527' '$root/recomputed.json'"
sbatch --exclusive -N1 -n32 -c1 -t 00:04:00 \
  --wrap="bash '$tools/run_native_ms.sh' native_ms_replay.py '$root/observe-527' '$root/new-ms4-replay'"
sbatch --exclusive -N1 -n32 -c1 -t 00:16:00 \
  --wrap="bash '$tools/run_native_ms.sh' native_ms_b4.py '$root/new-ms-b4'"
```

采集提交 `13b7ea59d`，约束重读 `63563b92f`，单副本复算 `517abf84f`。内含 128 个分片 SHA-256、输入、运行命令、工具链来源和二进制 SHA-256 的原始收据以 gzip 存储，原文件 SHA-256 为 `0f4caae6a841c0df607cbef076111042029bfc3eed137da640c9f0fb4a0d8796`。[采集收据](native-ms-527.json.gz) [约束与原方程复核](native-ms-545.json) [单副本与分布式返回向量复核](native-ms-555.json)

| 服务器文件，以 `$HOME/workspace/fsi-scalable-05-native-ms` 为根 | SHA-256 |
|---|---|
| `observe-527/solve.log` | `8936ce4d36aff96f1328d19550d2754924fc0bdf9ccf202cfc8501a3d1a10b57` |
| `observe-527/32-procs/histor.dat` | `aa3c2d39e7cd7d14a73498bd44c8da68116295496bc93454c6b610688ec7abd1` |
| `native-ms-527.log` | `6b19fe250d456f37c2788f20c15a92a5b6dc3cc27df3f4efbc5af0d2a2a50d42` |
| `ms-system-545.json` | `10787d3882b4d078cf858d8ba61c3359b6c37f8fc81a2a710648c19bd4acfd3e` |
| `ms-system-555.json` | `9839563d6a8a24d90e4b893f64494c211fd03624f45c641b5049f9b2b1c3309d` |
| `replay-560.log` | `13f90bd2387c1e4c0a1ada747a5efeb58c2fa30def03b6b00dfbb32b84a251a7` |
| `replay-564/replay.json` | `65f5edac74676e174c3d43279657e0ea7ba77548e16327ae0fdd61e06e13b4f4` |
| `replay-564/trace-021.dat` | `99f61a169e00607b2b68748867b4d30c2c99207b4eb1d0fa21403eafceedf202` |
| `replay-564/trace-024.dat` | `56930799d420e47204ada81fec09f617719f46ee7a893b148e144d24dd664926` |
| `B4-566/native-b4.json` | `967fe260357f8fd81e9e7852e64b483088abfabd936bd96459f0d471ac8d37da` |
| `B4-566/solve.log` | `773045498e11a698b3d122e64d5b23e65effad5ca0b945fd9cf9832206f1f5e1` |
| `B4-566/32-procs/histor.dat` | `b0cf6e23107e16131989b987d15d6b9160eff3ff943404600a4ba00d343d0b61` |
| `B4-566/32-procs/RCR.dat` | `c508f20d9eebb11c9aea4262d63bde4c0ed2fc33080037d47fb75ddcc16cbbe8` |

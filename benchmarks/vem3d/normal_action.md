# 三维 SFVEM 内面法向富集的 MPI 强扩展测试

[`normal_action.cpp`](normal_action.cpp) 对相同的分布式网格和方向向量计算 $T^t J T v$。另见[随动法向强扩展](#随动法向强扩展)，包含 $D(T^t)[v]r$。使用生产代码的 `project`、`apply_incompressible_tangent` 和 `apply_affine_incompressible_tangent`。这里的结构化编号与通信由基准独立实现，计时范围不包含网格读入、PETSc、GAMG、接触及 Newton 求解。

## 复现

在仓库根目录使用 C++17 和 MPI 编译。可执行文件的参数依次为每轴单元数、预热后的计时次数和切线计算方式。每个进程至少负责一层单元。

```bash
mpicxx -std=c++17 -O3 -DNDEBUG -Iinclude benchmarks/vem3d/normal_action.cpp \
  src/physics/vem3d_element.cpp src/physics/hyperelastic.cpp -o normal_action
set -euo pipefail
for spec in '120 3 linear' '8 3 nhk' '8 3 nhk_affine' '52 3 nhk_affine' '120 3 nhk_affine'; do
  for ranks in 1 2 4 8; do
    mpiexec -n "$ranks" ./normal_action $spec
  done
done | tee normal_action.log
```

每组第一个进程数取 1，下面的检查比较所有进程数下的虚功、输出范数和自由度总数。

```bash
python3 - <<'PY'
import json, math
groups = {}
for line in open("normal_action.log"):
    if not line.startswith("SFVEM_JV "):
        continue
    row = json.loads(line.split(maxsplit=1)[1])
    n = row["n"]
    assert row["dofs"] == 3*(n+1)**3 + 3*(n-1)*n**2 + n**3
    assert row["work_relative_error"] < 1e-10
    if row["law"] == "nhk_affine":
        assert row["checked_masks"] == 27 and row["quadrature_error"] < 1e-10
    runs = groups.setdefault((n, row["law"]), {})
    assert row["ranks"] not in runs
    runs[row["ranks"]] = row
assert set(groups) == {(120, "linear"), (8, "nhk"), (8, "nhk_affine"), (52, "nhk_affine"), (120, "nhk_affine")}
for case, runs in groups.items():
    assert set(runs) == {1, 2, 4, 8}
    for ranks, r in sorted(runs.items()):
        for field in ("work", "norm"):
            assert math.isclose(r[field], runs[1][field], rel_tol=1e-10)
            if case == (8, "nhk_affine"):
                assert math.isclose(r[field], groups[8, "nhk"][ranks][field], rel_tol=1e-10)
        print(case, ranks, r["median_s"], runs[1]["median_s"]/r["median_s"])
PY
```

## 离散与计时

每个单元为单位立方体，位移在原节点有三个分量，每个内面有一个标量，每个单元有一个独立压力。不施加外部位移约束或压力基准。无须求逆即可评价这个含刚体模态的算子。每个进程只构建自己的 Z 分层，按各单元六个面是否为内面复用平移等价的自适应投影。基于全局编号的正弦函数生成输入方向，覆盖角点、面和压力。每个内面由双方共用同一正坐标轴法向 $n_F$。

- 正向同步传递相邻层的角点向量和 Z 法向标量。面心增量为四角点均值加 $n_F q_F$。
- 每个单元求值一次。转置作用将面心贡献投影到法向，并将面心完整向量的四分之一分配给每个角点。反向通信把共享贡献送回所有者。
- `linear` 使用小应变切线。`nhk` 使用不可压缩 Neo-Hookean 体积拆分和双剪切 $u=(0.6Y,0.35Z,0)$，$J=1$。三种计算方式均取 $E=3$、$p=0.3$。通用 NHK 积分计算各点的材料导数和余子式变化量，余子式的常量部分解析积分。
- `nhk_affine` 仅适用于解析给定的仿射基态。双剪切与 `nhk` 相同。基态位移梯度和压力在单元内恒定，材料切线与余子式也恒定，因此可在正交投影模态上直接作用。增量仍为包含非仿射模态的任意离散方向。没有用单元平均梯度代替非均匀变形。
- `nhk_affine` 在计时前对每个进程实际使用的每种内面组合抽取第一个单元，与完整 `nhk` 积分逐分量对照，包含体积方程。对照发生在转置回散前，取 $|r_i-r_i^{full}|/\max(1,|r_i^{full}|)$ 的最大值。每轴有低端、内部、高端三种位置，总计 27 种组合。覆盖不全或误差达到 $10^{-10}$ 时终止。

预热时检查逐单元虚功之和与分布式归并后虚功的一致性。计时包含输出清零、双向通信、提升、单元核和转置散射。每次先同步，再取各进程时间的最大值，最后报告中位数和极值。`halo_median_s` 包含邻居等待和共享平面累加时间，单独取最大值和中位数，不可从总时间中直接扣除。`rank_peak_MiB` 为 Linux 单进程峰值 RSS 的最大值，其他平台输出 0。多节点测试应另行记录进程分布、绑核方式和互联环境。

## 2026-12-31 单机测量

共享 Linux 环境显示 9 个逻辑处理器，Xeon Platinum 8573C。编译采用 g++ 14.2.0、上面的 C++17 优化选项和 Open MPI 5.0.7 的头文件、动态库。测试时 hwloc 未能通过 sysfs 获取拓扑，使用 `mpiexec --bind-to none --oversubscribe`，设置 `OMPI_MCA_mpi_yield_when_idle=1` 和 `UCX_VFS_ENABLE=n`。每个算例先预热一次，再计时三次。线性结果沿用本轮首次测量，其余各组使用提交 `542e3a8` 的单元核重新编译后测量。单机共享资源存在波动，数据用于比较本轮运行。首次复测 52³ 网格的 1、2 进程任务与另一组计时重叠，舍弃这一整组计时。表中使用随后单独重跑的四种进程数。

| 材料 | 单元 | 进程 | 中位数 (s) | 最小–最大 (s) | 同步与归并 (s) | 最大单进程 RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| linear | 1,728,000 | 1 | 5.1547 | 4.4387–5.1586 | 0.00011 | 197.2 |
| linear | 1,728,000 | 2 | 2.5744 | 2.2556–2.5913 | 0.53434 | 105.0 |
| linear | 1,728,000 | 4 | 2.0007 | 1.9970–2.1835 | 0.25595 | 58.5 |
| linear | 1,728,000 | 8 | 3.6849 | 3.5528–3.8249 | 2.51994 | 35.6 |
| nhk | 512 | 1 | 2.2024 | 2.0706–2.2095 | 0.00007 | 10.7 |
| nhk | 512 | 2 | 1.0106 | 1.0028–1.0472 | 0.39609 | 10.6 |
| nhk | 512 | 4 | 0.7505 | 0.7488–0.8987 | 0.45466 | 10.7 |
| nhk | 512 | 8 | 0.8578 | 0.8196–0.8668 | 0.55170 | 10.6 |
| nhk_affine | 512 | 1 | 0.0011 | 0.0010–0.0012 | 0.00000 | 10.6 |
| nhk_affine | 512 | 2 | 0.0006 | 0.0005–0.0007 | 0.00014 | 10.7 |
| nhk_affine | 512 | 4 | 0.0015 | 0.0010–0.0051 | 0.00117 | 10.7 |
| nhk_affine | 512 | 8 | 0.0042 | 0.0008–0.0069 | 0.00398 | 10.6 |
| nhk_affine | 140,608 | 1 | 0.5002 | 0.4951–0.6029 | 0.00000 | 26.0 |
| nhk_affine | 140,608 | 2 | 0.3417 | 0.3382–0.3510 | 0.10086 | 18.8 |
| nhk_affine | 140,608 | 4 | 0.2485 | 0.2326–0.2607 | 0.15108 | 15.0 |
| nhk_affine | 140,608 | 8 | 0.3804 | 0.3740–0.3923 | 0.28935 | 13.1 |
| nhk_affine | 1,728,000 | 1 | 6.2634 | 6.1947–6.3656 | 0.00000 | 197.2 |
| nhk_affine | 1,728,000 | 2 | 5.1860 | 3.7483–10.2211 | 0.88678 | 104.9 |
| nhk_affine | 1,728,000 | 4 | 3.2028 | 2.6755–3.8684 | 1.31120 | 58.9 |
| nhk_affine | 1,728,000 | 8 | 3.7316 | 3.6648–3.8163 | 2.48064 | 35.7 |

线性网格包含 5,140,800 个内面，共 12,183,483 个未知量。四组输出范数均约为 10388.01239455，虚功约为 22005678.62028，归并虚功最大相对误差为 9.40×10⁻¹⁴。4 进程相对于 1 进程加速约 2.58 倍。增加至 8 进程后，邻接层通信和等待时间显著增加，总耗时回升。

通用 NHK 完整积分在 512 个单元、4,043 个未知量上验证，输出范数约为 299.325501586，虚功约为 9572.15728376。同一算例的仿射基态内核在 1、2、4、8 进程下分别与通用积分对照，虚功和输出范数的相对差异均小于 10⁻¹³。

`nhk_affine` 在 140,608 个单元上有 413,712 个内面和 1,000,951 个未知量。4 进程中位时间为 0.2485 s，较 1 进程加速约 2.01 倍。四组输出范数均约为 5641.42815251，虚功约为 3122228.02585。与完整积分抽样对照的最大归一化分量误差约为 5.73e-14。

`nhk_affine` 在 1,728,000 个单元上有 5,140,800 个内面和 12,183,483 个未知量。4 进程中位时间为 3.2028 s，较 1 进程加速约 1.96 倍。四组输出范数均约为 10687.58223786，虚功约为 22510688.34577。与完整积分抽样对照的最大归一化分量误差约为 4.95e-14。

上述大网格的 NHK 测试采用解析给定的双剪切基态，方向向量含独立法向增量。常变形梯度简化在非均匀基态下不成立。所有算例均未进行多机或完整隐式求解测试。

## 随动法向强扩展

2026-12-31，`6b7eb1b` 在 `6de581c` 的随动法向内核上增加了两种算子基准。采用上面的双剪切和压力，按单元索引和的奇偶性取 $E=3$ 或 $E=6$。这是用来检验线性化的给定状态，不要求全局力平衡。若在均匀仿射状态中只改变压力，内面压力差仍沿当前法向，几何切线的切向贡献会被抵消。交替刚度能在剪切下保留切向力。

- `follower` 在各积分点求材料和体积切线，`follower_affine` 用已知恒定梯度做模态收缩。后者仅在给定仿射基态时使用。首次遇到每种局部内面组合时，在回散之前和完整积分逐分量比较。所有进程合起来检查 27 种组合。
- `NormalKinematics::push` 提升任意增量，`pull` 与 `geometric` 回传内力增量和几何项。基态各面 $q=0$，增量 $v_q$ 独立。几何二次型为 $2v_q r_c^T Dn[v_u]$，检查时将它加到全量空间的切线虚功，再与实际分布式向量点积比较。非零 $q$ 的求解回归见[随动面法向](../../docs/development/VEM3D.md#随动面法向)。
- 共享 Linux 单机显示 9 个逻辑处理器，Xeon Platinum 8573C、g++ 14.2、Open MPI 5.0.7。hwloc 无法从 sysfs 获取拓扑，未绑核。投影、面映射和中心力按平移等价几何及两种刚度预计算。计时包含共享层同步、逐单元作用和反向归并。未包含这些预计算、PETSc、GAMG、接触和 Newton。RSS 只代表这个规则网格基准。

### 复现随动算子

在仓库根目录编译，计时前预热一次。8³ 用两次计时检查一致性，52³ 和 120³ 各计时三次。实际构建用 g++ 显式指定同版 MPI 的头文件与动态库，以下给出对应包装器命令。

```bash
set -euo pipefail
mpicxx -std=c++17 -O3 -DNDEBUG -Wall -Wextra -Wpedantic -Iinclude \
  benchmarks/vem3d/normal_action.cpp src/physics/vem3d_element.cpp \
  src/physics/hyperelastic.cpp -o normal_action
export UCX_VFS_ENABLE=n
for spec in '8 2 follower' '8 2 follower_affine' '52 3 follower_affine' '120 3 follower_affine'; do
  for ranks in 1 2 4 8; do
    mpiexec --bind-to none --oversubscribe -n "$ranks" ./normal_action $spec
  done
done | tee follower.log
```

```bash
python3 - <<'PY'
import json, math
cases = {}
for line in open("follower.log"):
    if not line.startswith("SFVEM_JV "):
        continue
    row = json.loads(line.split(" ", 1)[1])
    n, law, ranks = row["n"], row["law"], row["ranks"]
    assert row["cells"] == n**3 and row["dofs"] == 3*(n+1)**3+3*n*n*(n-1)+n**3
    assert 0 <= row["work_relative_error"] < 1e-10
    if law == "follower_affine":
        assert row["checked_masks"] == 27 and 0 <= row["quadrature_error"] < 1e-10
    runs = cases.setdefault((n, law), {})
    assert ranks not in runs
    runs[ranks] = row
assert set(cases) == {(8, "follower"), (8, "follower_affine"), (52, "follower_affine"), (120, "follower_affine")}
for (n, law), runs in cases.items():
    assert set(runs) == {1, 2, 4, 8}
    for ranks, row in runs.items():
        for field in ("norm", "work"):
            assert math.isclose(row[field], runs[1][field], rel_tol=1e-10)
            if n == 8:
                assert math.isclose(row[field], cases[8, "follower"][ranks][field], rel_tol=1e-10)
        print(n, law, ranks, row["median_s"], runs[1]["median_s"]/row["median_s"])
PY
```

### 测量结果

| 内核 | 单元数 | 未知量 | 进程 | 中位数 (s) | 加速比 | 同步与归并 (s) | 最大单进程 RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| follower | 512 | 4,043 | 1 | 1.83527 | 1.00 | 0.00001 | 10.4 |
| follower | 512 | 4,043 | 2 | 1.08289 | 1.69 | 0.23941 | 10.7 |
| follower | 512 | 4,043 | 4 | 2.04020 | 0.90 | 1.27153 | 10.8 |
| follower | 512 | 4,043 | 8 | 1.52466 | 1.20 | 1.19034 | 10.8 |
| follower_affine | 512 | 4,043 | 1 | 0.00142 | 1.00 | 0.00000 | 10.7 |
| follower_affine | 512 | 4,043 | 2 | 0.00108 | 1.32 | 0.00009 | 10.7 |
| follower_affine | 512 | 4,043 | 4 | 0.00044 | 3.23 | 0.00011 | 10.9 |
| follower_affine | 512 | 4,043 | 8 | 0.01050 | 0.14 | 0.00983 | 10.8 |
| follower_affine | 140,608 | 1,000,951 | 1 | 0.72862 | 1.00 | 0.00000 | 26.0 |
| follower_affine | 140,608 | 1,000,951 | 2 | 0.67946 | 1.07 | 0.34594 | 18.7 |
| follower_affine | 140,608 | 1,000,951 | 4 | 0.40986 | 1.78 | 0.11694 | 15.1 |
| follower_affine | 140,608 | 1,000,951 | 8 | 0.86516 | 0.84 | 0.75141 | 13.2 |
| follower_affine | 1,728,000 | 12,183,483 | 1 | 7.89208 | 1.00 | 0.00000 | 197.4 |
| follower_affine | 1,728,000 | 12,183,483 | 2 | 5.62611 | 1.40 | 0.29265 | 104.8 |
| follower_affine | 1,728,000 | 12,183,483 | 4 | 3.69306 | 2.14 | 1.19513 | 58.8 |
| follower_affine | 1,728,000 | 12,183,483 | 8 | 6.81189 | 1.16 | 5.21985 | 35.7 |

512 单元下两种内核的虚功和输出范数最大相对差为 3.37e−15。全部 16 次运行的归并虚功最大相对差在 5.93e−14 以内，完整积分抽样与模态作用的最大缩放分量差在 8.54e−14 以内。120³ 的 1 进程虚功为 33706726.56285，输出二范数为 16900.23332564。

本次 52³ 与 120³ 网格均在 4 进程时最快。120³ 从 4 增至 8 进程时，同步与归并的中位时间由 1.20 s 增至 5.22 s，单次作用也变慢。该时间包含相邻分区等待，无法单独归因于通信带宽。共享主机的测量不可外推到多节点、任意非均匀变形或完整隐式求解。

## 同步与重叠通信

`2e39888` 在基准命令末尾加入可选的 `blocking` 或 `overlap`，默认采用 `blocking`。基准按 Z 分层。先发送底层输入并接收上层输入，若有足够层数则同时计算一层。收到上层输入后，优先计算顶层并发送上层的输出贡献，剩余内部层与反向归并通信并行。单层、双层与末端进程使用同一顺序规则。重叠模式计时前运行同步参照，逐个比较所有 owned 分量。额外保存的本地向量计入峰值内存。`wait_median_s` 在同步模式统计两次 Sendrecv，在重叠模式统计 Wait 和 Waitall。`halo_median_s` 还包括发起通信及本地归并。

以下是单机测量命令。按前节方式编译，g++ 14.2、C++17、`-O3 -DNDEBUG`、Open MPI 5.0.7。共享 Xeon Platinum 8573C 主机可见 9 个逻辑处理器，hwloc 无法读取 sysfs 拓扑，未绑核。采用给定双剪切、交替刚度和原投影体积的 `follower_affine`，每种配置计时 3 次。这里只测独立 MPI 算子。求解器 `matrix_free_overlap` 复用 PETSc 的前向更新与向量组装，不使用这里的双向分层代码。

```bash
set -euo pipefail
export UCX_VFS_ENABLE=n
for n in 52 120; do
  for p in 1 2 4 8; do
    if [[ $n == 120 && $p -lt 4 ]]; then continue; fi
    for mode in blocking overlap; do
      mpiexec --bind-to none --oversubscribe -n "$p" ./normal_action "$n" 3 follower_affine "$mode"
    done
  done
done | tee exchange.log
```

| 未知量 | 进程 | 同步 (s) | 重叠 (s) | 同步耗时 / 重叠耗时 | 同步等待 (s) | 重叠等待 (s) | 最大缩放分量差 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1,000,951 | 1 | 0.5932 | 0.8018 | 0.740 | 0.0000 | 0.0000 | 0.00e+00 |
| 1,000,951 | 2 | 0.5569 | 1.9578 | 0.284 | 0.1566 | 1.3167 | 1.33e-15 |
| 1,000,951 | 4 | 0.3556 | 0.4433 | 0.802 | 0.1595 | 0.2356 | 1.67e-15 |
| 1,000,951 | 8 | 1.0136 | 0.9443 | 1.073 | 0.7659 | 0.7864 | 2.00e-15 |
| 12,183,483 | 4 | 9.1500 | 9.5655 | 0.957 | 7.3786 | 7.2105 | 9.99e-16 |
| 12,183,483 | 8 | 6.6311 | 7.7296 | 0.858 | 5.1787 | 5.8925 | 1.11e-15 |

所有算例均核对 27 种局部面组合、虚功、范数和整向量。每个分量的缩放分母为 $\max(1,|y_{blocking}|)$。120³ 上的两组重叠时间都高于同步，52³ 上只有 8 进程的中位时间略低。主机共享调度、分区等待和 MPI 进度均可影响结果，不能据此断言某种模式普遍更快。对照应使用同批次、同进程数和相同基态。

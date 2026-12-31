# 三维 SFVEM 内面法向富集的 MPI 强扩展测试

[`normal_action.cpp`](normal_action.cpp) 对相同的分布式网格和方向向量计算 $T^t J T v$。使用生产代码的 `project` 和 `apply_incompressible_tangent`。这里的结构化编号与通信由基准独立实现，计时范围不包含网格读入、PETSc、GAMG、接触及 Newton 求解。

## 复现

在仓库根目录使用 C++17 和 MPI 编译。可执行文件的参数依次为每轴单元数、预热后的计时次数和材料。每个进程至少负责一层单元。

```bash
mpicxx -std=c++17 -O3 -DNDEBUG -Iinclude benchmarks/vem3d/normal_action.cpp \
  src/physics/vem3d_element.cpp src/physics/hyperelastic.cpp -o normal_action
set -euo pipefail
for spec in '120 3 linear' '8 3 nhk'; do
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
    runs = groups.setdefault((n, row["law"]), {})
    assert row["ranks"] not in runs
    runs[row["ranks"]] = row
assert set(groups) == {(120, "linear"), (8, "nhk")}
for case, runs in groups.items():
    assert set(runs) == {1, 2, 4, 8}
    for ranks, r in sorted(runs.items()):
        for field in ("work", "norm"):
            assert math.isclose(r[field], runs[1][field], rel_tol=1e-10)
        print(case, ranks, r["median_s"], runs[1]["median_s"]/r["median_s"])
PY
```

## 离散与计时

每个单元为单位立方体，位移在原节点有三个分量，每个内面有一个标量，每个单元有一个独立压力。不施加外部位移约束或压力基准。无须求逆即可评价这个含刚体模态的算子。每个进程只构建自己的 Z 分层，按各单元六个面是否为内面复用平移等价的自适应投影。基于全局编号的正弦函数生成输入方向，覆盖角点、面和压力。每个内面由双方共用同一正坐标轴法向 $n_F$。

- 正向同步传递相邻层的角点向量和 Z 法向标量。面心增量为四角点均值加 $n_F q_F$。
- 每个单元求值一次。转置作用将面心贡献投影到法向，并将面心完整向量的四分之一分配给每个角点。反向通信把共享贡献送回所有者。
- `linear` 使用小应变切线。`nhk` 使用不可压缩 Neo-Hookean 体积拆分和双剪切 $u=(0.6Y,0.35Z,0)$，$J=1$。两组均取 $E=3$、$p=0.3$。NHK 的材料导数和余子式项都在积分点计算，成本与线性算例差异较大。

预热时检查逐单元虚功之和与分布式归并后虚功的一致性。计时包含输出清零、双向通信、提升、单元核和转置散射。每次先同步，再取各进程时间的最大值，最后报告中位数和极值。`halo_median_s` 包含邻居等待和共享平面累加时间，单独取最大值和中位数，不可从总时间中直接扣除。`rank_peak_MiB` 为 Linux 单进程峰值 RSS 的最大值，其他平台输出 0。多节点测试应另行记录进程分布、绑核方式和互联环境。

## 2026-12-31 单机测量

共享 Linux 环境显示 9 个逻辑处理器，Xeon Platinum 8573C。编译采用 g++ 14.2.0、上面的 C++17 优化选项和 Open MPI 5.0.7 的头文件、动态库。测试时 hwloc 未能通过 sysfs 获取拓扑，使用 `mpiexec --bind-to none --oversubscribe`，设置 `OMPI_MCA_mpi_yield_when_idle=1` 和 `UCX_VFS_ENABLE=n`。每个算例先预热一次，再计时三次。单机共享资源存在波动，数据用于比较本轮运行。

| 材料 | 单元 | 进程 | 中位数 (s) | 最小–最大 (s) | 同步与归并 (s) | 最大单进程 RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| linear | 1,728,000 | 1 | 5.1547 | 4.4387–5.1586 | 0.00011 | 197.2 |
| linear | 1,728,000 | 2 | 2.5744 | 2.2556–2.5913 | 0.53434 | 105.0 |
| linear | 1,728,000 | 4 | 2.0007 | 1.9970–2.1835 | 0.25595 | 58.5 |
| linear | 1,728,000 | 8 | 3.6849 | 3.5528–3.8249 | 2.51994 | 35.6 |
| nhk | 512 | 1 | 2.5675 | 2.1665–3.4059 | 0.00003 | 10.6 |
| nhk | 512 | 2 | 1.3966 | 1.3823–1.4795 | 0.74918 | 10.7 |
| nhk | 512 | 4 | 1.0091 | 0.7700–1.0457 | 0.61538 | 10.8 |
| nhk | 512 | 8 | 1.0667 | 1.0565–1.4415 | 0.84726 | 10.6 |

线性网格包含 5,140,800 个内面，共 12,183,483 个未知量。四组输出范数均约为 10388.01239455，虚功约为 22005678.62028，归并虚功最大相对误差为 9.40×10⁻¹⁴。4 进程相对于 1 进程加速约 2.58 倍。增加至 8 进程后，邻接层通信和等待时间显著增加，总耗时回升。

NHK 网格包含 4,043 个未知量。各组输出范数约为 299.325501586，虚功约为 9572.15728376，归并虚功最大相对误差小于 1.15×10⁻¹⁵。大变形实测仅覆盖这组小网格。两组算例都未进行多机或完整隐式求解测试。

---
title: "多腔体流体检查的内存开销"
description: "实测独立启动曲线如何增加封闭域通量检查的内存，用实际出现的域和曲线组合替代稠密表。"
contentStatus: draft
benchmark: "独立三维流体多域算前检查的进程峰值 RSS"
sourceReference: "src/physics/fluid_boundary.cpp"
eonsimCommit: "3826505c6af229e3cc4c989380aeacca3d4cafc7"
date: "2026-12-22"
---

# 多腔体流体检查的内存开销

把 1024 个互不相通的腔体放在一个网格中。每个腔体只有一条速度启动曲线。如果各腔体采用不同的启动时间，按所有腔体和所有曲线建表会产生 1,048,576 个位置，其中只有 1024 个有用。

## 数学条件与实现

对无源不可压流体，封闭域 $D$ 的每条独立启动曲线 $r$ 都必须满足

$$
Q_{D,r}=\sum_{a,c\in r} u_{ac}\int_{\partial D}N_a n_c\,dA=0.
$$

这里对属于该曲线的节点和分量对 $(a,c)$ 求和。取值来自合并相交边界约束后的节点速度。相邻面贡献的符号和常压力模态的关系见[分域定压说明](fluid-chamber-pressure.md)。

`2a75a7f` 为每个组合保存有符号通量、绝对贡献和、仿射求值舍入界，并为 MPI 规约结果另留同等空间。设域数为 $D$，不同启动时间数为 $R$，两个数组共需 $6DR$ 个 `long double`。在每项 16 字节、两维均为 1024 时，数组合计 96 MiB。进程峰值还取决于其他数据的生存期。

`3826505` 在 [prepare_vector_boundaries](../../src/physics/fluid_boundary.cpp) 中保留单域或单一启动时间的直接索引。多域多启动时间时先按本地实际组合累积，再通过 `global_keys` 合并各进程封闭域键，排序去重后原位规约。判据仍为净通量绝对值不超过绝对贡献和的 $10^{-11}$ 加舍入界。可选分域报告也通过实际出现的域和标签组合编号，索引在接受步之间复用。

配置之间的共享程度影响内存收益。若所有域都使用所有曲线，实际组合数仍可达到 $DR$。分布式构造还需要临时保存各进程局部去重后的键，同一键可跨进程重复出现。本次没有测量该通信的扩展性。

## 进程峰值内存

Linux x86-64，AMD EPYC 9V74，GCC 15.3.0，PETSc 3.23.7，Open MPI 5.0.8，Release，单进程，OpenMP 和 BLAS 线程数为 1。每项分别启动三个新进程，用 Linux [wait4](https://man7.org/linux/man-pages/man2/wait4.2.html) 返回的 [ru_maxrss](https://man7.org/linux/man-pages/man2/getrusage.2.html) 取中位数。下表单位为 KiB。运行 `-inspect`，不推进时间，不触发非线性迭代。

| 封闭域数 | 共享曲线，原实现 | 共享曲线，改后 | 各域独立曲线，原实现 | 各域独立曲线，改后 |
| ---: | ---: | ---: | ---: | ---: |
| 128 | 37564 | 37376 | 38156 | 37600 |
| 512 | 43536 | 43512 | 58564 | 43584 |
| 1024 | 53388 | 53336 | 135280 | 53424 |

1024 域独立曲线的三次原始读数从 135188、135484、135280 KiB 变为 53384、53632、53424 KiB，中位数下降 60.5%。共享曲线时两版结果接近。仅凭本组数据无法判断完整求解的内存降幅或运行速度。

## 复现实验

每域有一个 Tet4 和四个外表面，四个面使用该域独有的物理标签。规定均匀速度 $(0.125,0.25,-0.125)$ m/s，使用逐域零均压。共享曲线取 0.5 s，独立曲线取标签值除以 2048 秒。两版都核对域数、每域 13 个约束、4 个边界面和 256 个矩阵图项，`stages_evaluated` 为零。完整选测命令和原始记录位置见[会话日志](../../docs/development/CODEX_SESSION_LOG.md#2026-12-22--流体分域报告与终点检查)。

在两版相同配置的构建目录外，将下面脚本保存为 `measure.py`，在空工作目录运行 `python3 measure.py /path/to/eonsim`。脚本逐个产生网格及 JSON 算例，输出三次峰值读数。

```python
import json, os, sys
from pathlib import Path

exe = str(Path(sys.argv[1]).resolve())
for n in (128, 512, 1024):
    mesh = Path(f"tet-{n}.msh")
    nodes, cells = [], []
    for i in range(n):
        for x, y, z in ((0,0,0), (1,0,0), (0,1,0), (0,0,1)):
            nodes.append(f"{len(nodes)+1} {2*i+x} {y} {z}")
        a, b, c, d = range(4*i+1, 4*i+5)
        for x, y, z in ((b,c,d), (a,d,c), (a,b,d), (a,c,b)):
            cells.append(f"{len(cells)+1} 2 2 {i+1} {i+1} {x} {y} {z}")
        cells.append(f"{len(cells)+1} 4 2 {n+1} {i+1} {a} {b} {c} {d}")
    mesh.write_text("\n".join(["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$Nodes",
        str(len(nodes)), *nodes, "$EndNodes", "$Elements", str(len(cells)), *cells, "$EndElements", ""]))
    for mode in ("shared", "unique"):
        profile = [dict(tag=t, type="velocity", value=[.125,.25,-.125],
                        ramp_time=t/2048 if mode=="unique" else .5) for t in range(1,n+1)]
        case = Path(f"{mode}-{n}.json")
        case.write_text(json.dumps(dict(mesh=mesh.name, output=f"{mode}-{n}.vtu",
            fluid=dict(mode="transient", pressure_normalization="mean", boundaries=profile)))+"\n")
        samples = []
        for rep in range(3):
            log = Path(f"{mode}-{n}-{rep}.log")
            with log.open("w") as out:
                actions = [(os.POSIX_SPAWN_DUP2, out.fileno(), fd) for fd in (1,2)]
                pid = os.posix_spawn(exe, [exe,"-case",str(case),"-inspect"], os.environ, file_actions=actions)
                _, status, usage = os.wait4(pid, 0)
            assert status == 0 and "status=validated" in log.read_text()
            samples.append(usage.ru_maxrss)
        print(n, mode, samples)
```

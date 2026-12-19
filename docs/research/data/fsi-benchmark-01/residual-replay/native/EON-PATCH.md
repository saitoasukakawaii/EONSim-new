# EON 管腔残差的 MPI/PETSc 共享装配

**step 1 的入口跨 owner patch 与墙缘消元 patch 均通过。** 每个单元由其 MPI owner 现场调用原 `fsi_element_residual(d,state)`。PETSc 将返回的 xyz 动量和压力测试分量装入物理 Vec 和投影 Vec，两个 Vec 均从本地拥有段直接读回。物理 Vec 与现场单元向量 scatter 最大绝对差为 0。对 independent 的逐节点 patch scatter 和行投影，两个 Vec 的最大绝对差均为 `4.263256414560601e-14`。[签发用原件清单](eonsim/tests/pipe3d_replay/eon_patch_evidence/501dd20763115d1553fa68feffad3fc8b26ba60a75506e1cf025d3a089a99e65/SHA256SUMS) · [逐行结果及 independent 接口](eonsim/tests/pipe3d_replay/eon_patch_step1.json)

## 原始读数

原分区有 32 个 rank。两次重放都使用 Intel MPI 2021.5 的两个本地进程，MPI 0 对应原 rank 8，MPI 1 对应原 rank 9。两片均有两个 TET4、五个唯一节点、20 个物理测试行。压缩后的 PETSc 行号在各自 Vec 内有效。结果保留原节点 ID、原 owner、代数节点编号和测试行标签。

| patch | 单元与单元 owner | 跨 owner COO 条目 | 负索引条目 | 投影行数 | 对 independent 物理／投影的最大绝对差 |
|---|---|---:|---:|---:|---:|
| inlet | 102956、114365，原 rank 9 | 8 | 1 | 19 | `4.2633e-14 / 4.2633e-14` |
| wall | 103002、103050，原 rank 8 | 0 | 3 | 18 | `4.2633e-14 / 4.2633e-14` |

**跨 owner 的具体行是原节点 1193 的 z 动量。** 它在原 rank 8 的本地节点槽为 104，在原 rank 9 的 ghost 槽为 1768。两个单元在进程 1 分别提交到 PETSc 物理行 2。原 rank 8 对入口片提交了零个本地单元条目，其结果由远程 COO 贡献形成。

| 对应原始记录 | z 分量 |
|---|---:|
| 原 rank 9，单元 102956 → 1193 | `-86.116322162924206` |
| 原 rank 9，单元 114365 → 1193 | `+16.005996125608664` |
| 原 rank 8，物理 Vec 行 2 的 owner 读数 | `-70.110326037315545` |
| 原 rank 9，forward update 后的 ghost 读数 | `-70.110326037315545` |

投影 Vec 中同一项对应 `(owner=8, algebra=13926, velocity.z)`，读数相同。两个单元的四分量、对应 COO 行、owner 和 ghost 结果分别出自进程写出的原文件。[单元原核输出](eonsim/tests/pipe3d_replay/eon_patch_evidence/501dd20763115d1553fa68feffad3fc8b26ba60a75506e1cf025d3a089a99e65/1-inlet.1.kernel) · [远程 COO 输入](eonsim/tests/pipe3d_replay/eon_patch_evidence/501dd20763115d1553fa68feffad3fc8b26ba60a75506e1cf025d3a089a99e65/1-inlet.1.coo-physical) · [物理 owner](eonsim/tests/pipe3d_replay/eon_patch_evidence/501dd20763115d1553fa68feffad3fc8b26ba60a75506e1cf025d3a089a99e65/1-inlet.0.physical) · [物理 ghost](eonsim/tests/pipe3d_replay/eon_patch_evidence/501dd20763115d1553fa68feffad3fc8b26ba60a75506e1cf025d3a089a99e65/1-inlet.1.physical) · [投影 ghost](eonsim/tests/pipe3d_replay/eon_patch_evidence/501dd20763115d1553fa68feffad3fc8b26ba60a75506e1cf025d3a089a99e65/1-inlet.1.projected)

**墙缘消元保留了物理 Vec 的非零读数。** 原 rank 8 持有节点 696 和 697。三个 z 项以原值和索引 `-1` 传给投影 Vec，696 对应两个单元贡献 `-35.140239808546639` 与 `+16.611127050119972`，697 对应一个贡献 `-41.858933327035906`。物理 Vec 中 696/z 为 `-18.529112758426667`，697/z 为 `-41.858933327035906`。投影 Vec 读回其余 18 行，两个界面节点的 x/y 落到 `structure.x/y`，压力落到 `pressure`。此片的进程 1 以空 COO 参与同一集体调用。[三个负索引实参](eonsim/tests/pipe3d_replay/eon_patch_evidence/501dd20763115d1553fa68feffad3fc8b26ba60a75506e1cf025d3a089a99e65/1-wall.0.coo-projected) · [墙缘物理 owner](eonsim/tests/pipe3d_replay/eon_patch_evidence/501dd20763115d1553fa68feffad3fc8b26ba60a75506e1cf025d3a089a99e65/1-wall.0.physical) · [墙缘投影 owner](eonsim/tests/pipe3d_replay/eon_patch_evidence/501dd20763115d1553fa68feffad3fc8b26ba60a75506e1cf025d3a089a99e65/1-wall.0.projected)

## 证据绑定与读取

原件目录以 `SHA256SUMS` 的 SHA-256 命名。本次清单指纹为 `501dd20763115d1553fa68feffad3fc8b26ba60a75506e1cf025d3a089a99e65`，清单中的 39 个文件已从磁盘逐一复算。汇总 JSON 的 `raw_artifacts.root` 相对其所在目录，`raw_artifacts.files` 逐文件给出 SHA-256。布置新运行时，脚本按内容指纹保存单独的原件目录。

| 文件 | 内容 |
|---|---|
| `1-{patch}.in` | MPI 可执行文件实际读取的字节，含 rank 映射、节点 owner/ghost 槽、目标标签、阶段、旧端点、单元和有载面。 |
| `1-{patch}.stdout/.stderr` | `mpiexec` 的原始标准输出和错误输出，各自按字节保存。 |
| `1-{patch}.{mpi_rank}.kernel` | 现场 `fsi_element_residual` 返回的 `cell_id node_id rx ry rz rc`。 |
| `*.coo-physical`、`*.coo-projected` | 进入 PETSc 的 `cell_id node_id local_node_slot physical_component original_node_owner COO_index value`，含重复索引和负索引。 |
| `*.physical`、`*.projected` | `OWN/GHOST original_owner identity label PETSc_row value`。物理 identity 为原节点 ID，投影 identity 为原代数节点编号。末行 `COUNTS original_rank contributions off_rank negative ghost_rows`。 |
| `inputs/` | 已哈希绑定的 772 端点、EON 阶段 TET、阶段 manifest、owner/ghost JSON、原 32-rank 分区清单、先前原核读数和 independent replay。 |

在原件目录执行 `sha256sum -c SHA256SUMS` 即可逐件校验。PowerShell 可从 `eonsim/tests/pipe3d_replay` 执行下段代码，通过 JSON 中的指纹定位并核对原件，再读取具体行。

```powershell
$r = Get-Content ./eon_patch_step1.json -Raw | ConvertFrom-Json
$dir = $r.raw_artifacts.root
$manifest = Join-Path $dir SHA256SUMS
if ((Get-FileHash $manifest).Hash -ne $r.raw_artifacts.manifest_sha256) { throw 'manifest hash mismatch' }
foreach ($line in (Get-Content $manifest)) {
    $sha, $file = $line -split '  ', 2
    if ((Get-FileHash -LiteralPath (Join-Path $dir $file)).Hash -ne $sha) { throw "hash mismatch $file" }
}
Select-String -Path "$dir/1-inlet.1.coo-physical" -Pattern ' 1193 1768 z '
Select-String -Path "$dir/1-inlet.0.physical","$dir/1-inlet.1.physical" -Pattern ' 1193 z '
Select-String -Path "$dir/1-wall.0.coo-projected" -Pattern ' -1 '
```

## 生产路径、输入阶段与范围

构建从共享的 `EONSim-pipe3d-next` 读取原版单元源文件。对编入的六个 C++ 翻译单元和 `include/`，构建脚本逐一检查工作树与 `926c8bae0cb66c1130a8bd296fc998d366a83d05`、`d4edddea5fce49a62dbc9fe1b81ff3360a88f6f6` 均无差异。owner 以注册的 `assembly_node_order` 调用单元核。几何、速度、压力来自 `eon_stage/*.tet`，`previous_fluid`、`previous_mesh` 和每节点 `node_mesh_dt` 取自旧端点及原 `AlphaStep` 映射。每个节点还用这些引用量回算并核对输入的加速度和 ALE 网格速度。先前 `eon-face.txt` 仅参与对照和哈希登记。现场原核与该读数最大差为入口 `7.11e-15`、墙缘 `8.89e-16`。[驱动源码](eonsim/tests/pipe3d_replay/eon_patch_coo.cpp) · [阶段与 owner 数据](eonsim/tests/pipe3d_replay/eon_patch_evidence/501dd20763115d1553fa68feffad3fc8b26ba60a75506e1cf025d3a089a99e65/1-inlet.in)

| 路径 | 源码位置和取值 |
|---|---|
| 原 EON 局部评价 | `src/physics/fsi.cpp:1094–1112,1147,1262,1314` 绑定历史、计算 residual、写入 COO 数值槽。`src/physics/fsi_element.cpp:245` 为实际链接的 `fsi_element_residual`，driver 第 150 行现场调用。 |
| 原 EON 行映射 | `src/physics/fsi.cpp:228` 使用 `map.test_row`。本片从原分区导出的 `fluid_test_rows` 取相同方向的映射，投影键为 `(owner, algebra, label)`。 |
| 原 EON PETSc | `926c8ba:src/algebra/nonlinear_system.cpp:805–806,1064,1614`；`d4eddde` 对应位置为 809–810、1068、1627。先创建 ghost Vec，再复制残差 Vec，设置负索引选项，对实际目标预分配 COO 并发布 `INSERT_VALUES`。重复 COO 槽由 PETSc 求和。 |
| 本次读回 | driver 第 245–246 行执行同一对 COO API，第 255 行从实际 Vec 读取拥有段；第 261 行起同步并读取 ghost 本地段。 |

两个本地进程均可读取片上的阶段输入；执行单元核与提交 COO 的进程严格按 cell owner 选择。保留分区声明的共享节点、跨 rank 归属和 ghost 槽，PETSc 全局行号按所选行压缩。每片各做一次物理和一次投影装配，覆盖所选流体体项与对应入口压力／回流项。两侧对照使用同一接受端点重构的 EON 阶段。历史 816/827 的全域 SNES Vec、其余单元、结构与网格方程及求解后的结果属于另一证据范围。

## 构建与复跑

在 `pipe3d-residual-astra` 下执行。Windows 工作站已用 VS 2022、Intel MPI 2021.5、PETSc 3.25.5、MKL 实跑。PETSc 静态库为 `C:/deps/petsc-3.25.5/arch-mswin-vs2022-impi-mkl-opt/lib/libpetsc.lib`，SHA-256 为 `1e39864687c8bd7422f3121da5f8a9745e0fb513bd2cc0a46b5c0e79dc6b1253`。

```powershell
.\eonsim\tests\pipe3d_replay\eon_patch_build.cmd
python .\eonsim\tests\pipe3d_replay\eon_patch_run.py
```

运行器需要 Python 3.10+、NumPy 和同级的 `pipe3d-residual-independent` 输入树。它调用 independent 的 `check_residual_capture.py::project` 及 `replay_residual.py::native_comparison`，以原 ID 比较全部物理行，以 owner、algebra、label 比较全部投影行，容差为 `1e-11 + 1e-10*max(|reference|,|observed|)`。JSON 同时记录两片的物理与投影 PASS、原件路径、MPI 可执行文件和阶段 SHA-256。[运行与验收脚本](eonsim/tests/pipe3d_replay/eon_patch_run.py) · [构建脚本](eonsim/tests/pipe3d_replay/eon_patch_build.py)

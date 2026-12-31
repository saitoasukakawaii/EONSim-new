# CMAME 与 Woodbury 流固反馈原型

本目录只归档研究代码。补丁按顺序累积，默认构建不会应用它们。三个版本共享 M0N4 与 H4 设置，`base` 是同一版本下的 Compact 对照。

| 应用到 | 参数模块 | 研究内容 | 方案数 |
| --- | --- | --- | ---: |
| 00 | 无 | 恢复实验所需的 MatNest、历史预测、刷新与装配基线 | — |
| 01 | joint.py | 比较预测压力载荷、配对修正与全局界面响应 | 5 |
| 02 | woodbury.py | 增加可逆反馈对照与秩 2、4 的 Woodbury 往返反馈 | 10 |
| 03 | pressure.py | 将往返反馈一致地凝聚到压力 Schur 补和右端项 | 16 |

## 还原源码

在仓库根目录的 Bash 中执行。需要本地存在下列基线提交。示例恢复第三版，要恢复前两版可分别将 `last` 设为 1 或 2。每次使用新目录，避免覆盖现有源码。

```bash
set -eu
base=0afe92d90c2a18eb724af716f6dd81ef800fe28a
archive="$PWD/research/experiments/cmame_feedback"
last=3
dest=$(mktemp -d)
git archive "$base" CMakeLists.txt cmake include src apps docs/schema/eonsim-case-v1.schema.json | tar -x -C "$dest"
for patch in "$archive"/0[0-"$last"]-*.patch
do
    git -C "$dest" apply --no-index --check "$patch"
    git -C "$dest" apply --no-index "$patch"
done
echo "$dest"
```

使用项目的 MPI、PETSc 和 CMake 依赖环境，在还原目录之外构建，设置 `-DBUILD_TESTING=OFF`。该最小源码树不含测试案例。需要独立提供合适的 FSI 输入、网格与求解环境。

## 查看参数

在归档分支的仓库根目录执行。参数生成复用仓库内 `benchmarks/kernels/fsi_server` 的两组 `pressure-retained` 与 `trace-pod` 选项。请保留归档提交中的对应文件。

```bash
python -B tests/test_cmame_archive.py
cd research/experiments/cmame_feedback
python -B -c 'import pressure as p; print(p.ARMS); print(p.profile("34", "jointp4", 20, "diagnostic"))'
```

`profile(grid, arm, steps, stage)` 接受网格标识 `34` 或 `257`、当前模块的方案名、1 到 200 步以及运行模式。可用 `smoke`、`diagnostic`、`formal` 检查参数差异。返回的字典用于配置求解器，调用本身不启动计算。

归档时，逐层还原后的 C++ 源码、头文件和构建文件与对应实验版本逐文件一致，比较时统一使用 LF。自动化测试检查补丁摘要和文件类型，并将两种网格、三种模式下的 186 组参数与原生成器的配置摘要比较。这些检查不能证明数值精度或性能。未收录网格、求解结果、日志、提交脚本、账户或机器配置。

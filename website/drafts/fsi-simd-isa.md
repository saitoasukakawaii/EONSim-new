---
title: "同一弹性 FSI 算例上比较 AVX2 与 AVX-512"
description: "用单元作用、四场稀疏乘法和 Arnoldi 计数验证指令集，再区分数值一致性与性能收益。"
contentStatus: draft
benchmark: "cases/fsi/elastic.yaml"
sourceReference: "7951cd7 + local M5/N4 and SIMD changes"
eonsimCommit: "7951cd7 (base only)"
---

# 同一弹性 FSI 算例上比较 AVX2 与 AVX-512

## 验证目标

在同一计算环境下，检查指令集选择、内核执行、误差和计时。AVX-512 的双精度向量宽度为 8，AVX2 为 4。批次数可以减半，端到端耗时还受通信、预条件器和访存影响。这里检验的是离散求解一致性，未对照物理实验。

## 实现与边界

基于 `7951cd7` 的工作区，含未提交的 M5、N4 和本次修改。复测快照为 `source.tgz` 和覆盖其测试配置的 `tests.tgz`。两者的 SHA-256 见结果包 `evidence/system.txt`。

- [CMake 探测](../../cmake/EONSimSIMD.cmake)在配置时选择目标。原生 x86 的 AUTO 检查 CPU、系统寄存器支持和编译器，交叉编译保留工具链设置。AVX2 显式禁用 AVX-512F。选择只作用于应用的 C++ 翻译单元，PETSc、MKL 等独立依赖仍可使用各自的指令集。
- [跨单元作用](../../include/eonsim/action_lanes.hpp)将不同单元的同一分量放入一组。八路版本使用显式双精度操作，四路版本保留原有循环。尾批只写有效单元，非线性网格等未覆盖材料或模型保留逐单元计算。装配式 VMS 的 28 列 Pack4 保持原样。
- [四场乘法](../../src/algebra/linear/nest_product.hpp)在实双精度和 32 位索引下，将本地、远端行各按 64 行窗口分组。窗口内按长度排序，每组最多八行，等长前缀直接计算，不等长后缀用掩码聚集，最后按原行号散写。各行内部保留原乘加次序。H4 把相邻等长行的四个右端配成八路。64 位 PETSc 索引保留原单向量路径。
- [Arnoldi 分块](../../src/algebra/linear/arnoldi_panel.hpp)保留 896 行分块。八路内积折叠上下半向量时保持原四路归约次序，更新用掩码处理尾部。未改变 MPI 全局归约和收敛准则。

## 实验条件

Xeon Gold 6458Q 共享登录节点，GCC 14.3、OpenMPI 4.1.5a1、PETSc 3.23.7（双精度、32 位索引、64 字节对齐）、MKL GNU 线程库。两版均为 Release，`-O3 -mtune=sapphirerapids -ffp-contract=off`，仅改变 `EONSIM_SIMD`。两进程绑定到核，每进程一个线程。

[弹性 FSI](../../cases/fsi/elastic.yaml)采用 27 节点、48 个四面体的输入网格，步长 0.02，共 10 步。相对和绝对非线性容差分别为 1e-10 和 1e-12。分区共用，基准为 AVX2 默认 LU。跨单元和 M5 是两条独立求解路径，只在各自内部比较指令集。跨单元使用 FGMRES、nodal、精确 Matrix-free 和部分装配，KSP 容差 1e-10/1e-14。M5 使用 FGMRES、nodal_trace、H4 预测、受保护的非精确 Newton、分块 Arnoldi 和融合 SpMV，初始 KSP 参数 1e-9/1e-15。所有选项保存在结果包的 `bench.py` 与各运行目录的 `command.txt`。

每条路径、每种 ISA 单独做一次诊断、一次预热，然后按 AB、BA 顺序交替 10 对。正式测量均开启 `-log_phases`，关闭专项计数输出。取 `phase_total` 的最慢 rank 累计时间，再按运行求中位数。wall 包含程序内输入输出，不含外部 MPI 启动。各阶段可重叠。

## 执行证据与误差

两版均通过 `fsi_element_jacobian`、`solid_element_jacobian`、`arnoldi_simd` 和 `nest_simd`。本机 WSL 在不支持 AVX-512 的 CPU 上 AUTO 选择 AVX2，PORTABLE 的 Arnoldi 测试使用标量路径。Windows MinGW 原生配置异常退出，未验证该环境完整构建。

独立诊断中，两版均完成 26,592 次缓存单元作用，四路满批合计 6,648，八路为 3,324。M5 的 rank 0 记录到 433 次单向量乘法和 12 次批量乘法，八路版本执行 672 次 H4 行配对。Arnoldi 完整向量内积计数分别为 62,528 和 31,264。诊断对 PETSc MatMult 的单列和多列最大归一化差分别为 3.13e-16、4.36e-16。

40 次正式运行均完成 10 步，无拒绝。跨单元和 M5 的 SNES 累计迭代数分别为 20 和 30。逐对核对时间、位移、速度、流体力、平衡量和末步两进程流体及固体 VTU 数据数组，两版最大绝对差均为 0。对 LU 的最大绝对差分别为 4.53e-14 和 5.64e-12，均低于 2e-9。此处的精度是对输出数值的比较。

## 性能结果

单位为毫秒。变化按 AVX-512 中位数除以 AVX2 中位数再减一计算。最后一列为 AVX-512 用时更短的配对数。

|路径与口径|AVX2|AVX-512|耗时变化|更快次数|
|---|---:|---:|---:|---:|
|跨单元 10 步|60.776|60.795|+0.03%|4/10|
|跨单元 wall|69.297|69.303|+0.01%|5/10|
|M5 + Arnoldi 10 步|39.046|38.909|−0.35%|4/10|
|M5 + Arnoldi wall|47.067|46.836|−0.49%|5/10|

跨单元 10 步区间分别为 59.769–64.601 和 60.186–63.513 ms。M5 区间分别为 38.541–41.311 和 38.477–40.409 ms。两条路径都没有显示稳定的整体加速。M5 的结果包含 Krylov 和稀疏乘法的合并效果。不能推断单个内核的独立收益，也不能外推至大网格、多节点或其他材料模型。

## 复测

实验根目录下的 `EONSim-new` 为源码目录。加载同一 PETSc 环境后，用实验包中的脚本执行以下命令。构建脚本中的依赖路径需匹配部署环境。应用程序与其头文件使用者应保持 ISA 设置一致。

```bash
bash build.sh AVX2
bash build.sh AUTO
python3 bench.py
# 将命令行中的目录替换为脚本打印的 WORK 目录
python3 verify.py /path/to/work
```

优先复核共享节点波动、长短行分布以及每个 rank 的单元数。若需要决定生产部署策略，应对代表性网格另行测量。本文未经发布审查。

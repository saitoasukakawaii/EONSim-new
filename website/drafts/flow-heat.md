---
title: "固定网格流动传热的离散热收支"
description: "从温度方程、定温反力到时间步回退，用加热通道核对离散功率。"
contentStatus: draft
algorithm: "Galerkin, SUPG, BE, BDF2, generalized-alpha"
sourceReferences: ["include/eonsim/flow_heat_element.hpp", "src/physics/flow_heat.hpp", "tests/verify_flow_heat.py"]
eonsimCommit: "79b8827594d0f0c22d1466117db55b06490c6e6f"
---

# 从加热通道计算流体吸收的热量

这份说明面向使用固定网格不可压流求解器的开发者。读完后可以用一个温度解析解核对热通量符号，检查定温边界反力，并判断为何一个很小的线性残量仍可伴随局部非物理温度。

## 方程与离散

令 $C=\rho c_p$ 表示单位体积热容，$k$ 为导热系数，$Q$ 为单位体积发热功率。各单元密度由流体材料给定，比热和导热系数在全域取常数。温度不改变流体动量方程。因此先求流场，再以收敛速度求温度，可以直接解出这个单向依赖的离散系统。以指向域外的法向量 $n$ 定义正向内热流。

$$
C(\partial_t T+u\cdot\nabla T) - \nabla\cdot(k\nabla T)=Q,
\qquad k\nabla T\cdot n=q_{in}.
$$

以 $N_i$ 测试温度方程。分部积分后，指定通量在右端贡献 $\int N_i q_{in}$。环境换热令 $q_{in}=h(T_\infty-T)$，左端增加 $\int hN_i N_j$，右端增加 $\int h N_i T_\infty$。未指定的面仍允许流体输运热量。

令 $D_t T=(T_* - T_{ref})/\Delta t_{eff}$ 表示离散导数，稳态时该项为零。SUPG 增加的单元残量为

$$
\int_{\Omega_e}\tau (u_*\cdot\nabla N_i)
\left[C(D_tT+u_*\cdot\nabla T_*)-k\Delta T_*-Q\right]\,dV.
$$

实现用时间、输运和扩散的逆时间尺度平方和的平方根倒数计算 $\tau$。仿射 Tet4 上每个线性基函数的拉普拉斯为零。映射单元上需保留曲率。现有流体黏性算子对基函数给出 $I\Delta N_j+\nabla^2 N_j$，三维下取迹除以 4 即为 $\Delta N_j$。扭曲 Hex8 单元测试用独立积分值检查这一项。

## 时间层、并行与回退

在源码 `79b8827` 中，`src/physics/fluid.cpp` 的 `solve_fluid` 在速度转换为端点值前调用 `src/physics/flow_heat.hpp` 的 `FlowHeat::solve`。速度与温度共享 `include/eonsim/time_integration.hpp` 的时间映射。BDF2 保存前一层温度，广义 α 保存端点温度导数。两者在启动和事件后首先走 BE。检查点包含热参数签名、温度及相应历史。

单元只由所在进程积分一次。PETSc 累加远程行，节点所有者施加定温约束。温度矩阵非对称，使用独立的 `-heat_` 选项前缀，默认 GMRES/Jacobi。线性系统显式检查 $\|AT-b\|_2$。若温度解未通过，流体与温度试算一起丢弃，瞬态按 `time_control` 的有限重试规则缩步。输入、几何或 API 错误直接报告失败。

## 为什么定温入口也能传热

对所有行求和时，形函数之和为 1，梯度之和为零，故体扩散弱项及 SUPG 项相消。消元前把定温行残量相加，得到维持给定温度所需的输入功率 $P_D$。自然边界输入 $P_N$ 包括指定通量和环境换热。程序在各进程上保留本地贡献，经温度场 ghost 同步后只归约五个标量。单位为 W。

$$
E=\int_\Omega C D_tT\,dV + \int_\Omega C u_*\cdot\nabla T_*\,dV
-\int_\Omega Q\,dV-P_N-P_D.
$$

`heat_balance_error` 报告 $E$。它检查当前离散方程的功率收支。速度散度或跨区密度跳变可使体对流积分和净边界焓流不同，仅凭 $E$ 很小不能判断网格收敛或局部温度是否单调。

## 小算例与复现

在仓库根目录执行下列选测。原始各步日志、场文件和检查点保留在 `build/release/flow_heat_verification/run-*/`。本次环境为 GCC 14.2、Release、PETSc 3.22.5、Open MPI 5.0.7，1 和 2 个进程。没有进行性能或规模评估。

```bash
cmake --build build/release --target eonsim verify_flow_heat_element
ctest --test-dir build/release -R '^flow_heat_(element|verification)$' -V
./build/release/eonsim -case cases/fluid/heated_channel.yaml -log_format kv
```

| 算例 | 检查 | 本地结果 |
| --- | --- | --- |
| `flow_heat.yaml` | $T=300+4x$，$u_x=0.5$，体热源 12 W/m³ | 最大节点温差 $4.28\times10^{-9}$ K 以内，换热面约 +1 W，定温面约 −1 W |
| 四种体单元混合网格 | $T=20+4(1-y)$，1、2 进程 | 最大误差均小于 $4.59\times10^{-10}$ K |
| `heated_channel.yaml` | 下壁输入 1 W，上壁向环境散热，入口 300 K | 自然边界净输入 0.978498 W，入口反力 −0.302609 W，体对流项 0.675890 W，收支差约 −1.06×10⁻⁹ W |
| 两层 Hex8 板 | 离散温度模态满足 $y'=-y$，独立递推核对三种格式和二阶格式续算 | 温度误差低于 $10^{-14}$ K |

对 `heated_startup.yaml`，把 `lump_capacity` 设为 false 后再与原算例对照。三个 0.005 s 步后，一致热容给出 299.88372–300.33990 K。对 Galerkin 热容做行和集中，同时处理历史项，保留 SUPG 强残量后，温度范围为 300.00000–300.22234 K。两次计算的功率差绝对值均小于 2×10⁻⁹ W。集中热容改变离散响应，改善仅在该算例得到验证。代码未做温度截断。

进一步可逐次减半时间步与网格尺寸，分别记录最小温度、出口温度和定温面反力。此版未包含温度对流动的反馈、黏性耗散、移动网格或固体域共轭传热。

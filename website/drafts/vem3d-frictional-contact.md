---
title: "双体接触为何要同时检查合力与力矩"
description: "用三维虚拟元双体斜撞，检验库仑粘滑、罚穿透、主面反力和跨进程装配。"
contentStatus: draft
benchmark: "VEM3D frictional impact"
sourceReference: "cases/vem3d/sliding_impact.yaml and tests/verify_vem3d_interfaces.py"
eonsimCommit: "b4830751ec2717ef04cf76f5846c0be6ae943e5b"
---

# 双体接触为何要同时检查合力与力矩

一对自由运动的弹性块发生斜碰撞。接触力是两块之间唯一的作用力，应同时满足总力为零、关于任一点的合力矩为零。用罚法时，从节点和它在主面上的投影有一小段距离。如果把反力简单地按投影权重分配，法向力可以通过这两项检查，切向力却会留下一个力偶。

## 有限间隙下的反力

令从节点坐标为 \(x_s\)，在三角形主面上的投影为 \(q=\sum_i b_i x_i\)，外法向为 \(n\)，有符号间隙 \(g=(x_s-q)\cdot n\)。当 \(g<0\) 时，从节点受力 \(f=Nn+t\)，其中 \(N=-k_n A g\)，\(A\) 是从面分配给节点的参考面积。仅采用 \(-b_i f\) 作为主节点力时，两侧总矩为 \((x_s-q)\times f=g\,n\times t\)。

可在各主节点的法向力中加入一项

\[
 f_i=-b_i f + g(\nabla_{\!s} b_i\cdot t)n.
\]

三角形重心坐标梯度和为零，所以附加项不改变合力。由于 \(\sum_i x_i\otimes\nabla_{\!s}b_i=I-n\otimes n\)，附加力矩为 \(g\,t\times n\)，恰好消去上面的力偶。多边形面由顶点平均点连向边界分成扇区，平均点没有独立自由度。设扇区坐标映射为 \(T\)，节点力和切线分别用 \(T^T f\) 与 \(T^T K T\) 分配。

## 粘着、滑移与脱开

把上一收敛步的弹性切向位移随主面转到当前切平面。比较当前投影所对应的同一主面材料点在前后两步的位置，得到相对增量。当间隙从正变负时，只计线性插值的闭合时间比例。试算弹簧的力超过 \(\mu N\) 时沿原方向截回库仑圆盘，滑移耗散记为 \(\mu N\) 乘以塑性滑移长度。脱开清空历史。每个 Newton 试算都读取同一已接受状态，只有整步收敛后才更新。

例如在 `cases/vem3d/friction.yaml` 中，1 m² 接触面压强为 50 Pa，摩擦系数为 0.3，切向刚度为 1,000 N/m³。每步移动 10 mm，切向力依次为 10、15、15、15 N。总移动 40 mm，弹性伸长 15 mm，因此滑移耗散为 15 × 0.025 = 0.375 J。它与当前储存在弹簧里的能量不同。

## 从节点归属与离散验收

每个从节点由一个 MPI 进程处理。它可以引用远端主面节点，甚至在初始开口时没有任何非零接触刚度。第一次组装保留所有候选块的结构，闭合后按全局行列号累加。输出力先反向累加到拥有者，再正向同步到共享节点。对 VTU 分片求和前按 `GlobalId` 去重，否则界面力会重复。

双体斜撞的下块尺寸为 2 × 1.5 × 1 m，上块为单位立方体，间隙 12 mm。上块初速为 (0.35, 0, −1) m/s，下块静止。两个一阶多面体用同一材料，E = 1,000 Pa，ν = 0，密度 2 kg/m³。法、切向罚刚度为 4,000 和 1,000 N/m³，μ = 0.3。采用集总质量、隐式平均加速度 Newmark 和带回溯的 Newton 法，步长 5 ms，共 30 步。

| 测试 | 法向峰值 (N) | 切向峰值 (N) | 累计滑移耗散 (J) |
|---|---:|---:|---:|
| 小应变线弹性 | 54.88839 | 8.99582 | 0.0349063 |
| Neo-Hookean | 54.88989 | 9.00673 | 0.0351677 |

串行和 2 进程均逐帧读取两体位移、速度和加速度。用矩形体的解析平均梯度、非仿射稳定力和独立材料公式复核应力及节点平衡。分别检查两体动量增量与梯形接触冲量一致，同时计算两侧节点力之和与关于原点的总矩。局部切线的缩放差分最大误差为 \(1.93\times10^{-8}\) 以内，检查在固定粘滑及投影分支内进行。

## 复现和适用范围

使用源码 `b483075`，Release，PETSc 3.23.7，Open MPI 5.0.8。构建后执行

```bash
ctest --test-dir "$VEM_BUILD_DIR" -R '^vem3d_(contact|interfaces)$' -V
mpiexec -n 2 "$VEM_BUILD_DIR/eonsim-vem3d" cases/vem3d/sliding_impact.yaml results/slide.pvtu
```

独立检查见 `tests/verify_vem3d_contact.cpp`、`tests/verify_vem3d_interfaces.py`，源代码见 `src/physics/vem3d_contact.cpp` 和 `src/physics/vem3d_interface.cpp`。矩阵累加和共享向量交换可对照 PETSc 的 [MatSetValues](https://petsc.org/release/manualpages/Mat/MatSetValues/) 与 [VecGhostUpdateBegin](https://petsc.org/release/manualpages/Vec/VecGhostUpdateBegin/) 接口说明。并行实测数据及计时边界见 `docs/development/VEM3D_SCALING.md`。

该试验检查离散实现，未用实物试验标定参数，也未证明时间或空间收敛阶。单组预选面片、单侧点面法和有限步长都限制了适用范围。尖边相遇、跨面大滑移、穿越后又分离等情况可能漏检。完整能量误差还涉及积分误差和脱开时弹簧释放，不能仅用累计滑移耗散判断。

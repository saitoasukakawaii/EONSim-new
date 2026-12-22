---
title: "固体随动压力的切线与静力分级加载"
description: "用均匀压缩的立方体验证当前面压力、方向导数和撤载初态。"
contentStatus: draft
algorithm: "total Lagrangian follower loads and load continuation"
sourceReferences:
  - "https://petsc.org/release/manualpages/SNES/SNESSetJacobian/"
  - "https://petsc.org/release/manualpages/Mat/MatCreateShell/"
eonsimCommit: "3b15166"
---

# 固体随动压力的切线与静力分级加载

## 从压力求节点力

固体表面的正压 p（Pa）沿当前外法向的反方向作用。设参考位置 X、位移 d、当前位置 x = X + d，面参数 r、s 按参考面的外向顺序排列。记 u = ∂x/∂r，v = ∂x/∂s，A = u × v。面积与法向的乘积直接由 A 给出。采用内力减外力的残量，载荷因子 λ 取 0 到 1。对试函数 Nₐ 和试探位移增量 h 有

```text
Rₐ = λ p ∫ Nₐ A dr ds
δRₐ[h] = λ p ∫ Nₐ [(∂h/∂r) × v + u × (∂h/∂s)] dr ds
```

每项的单位为 N。求导时 λ 固定。只更新压力的方向或只更新面积都会漏项。开口受压面的切线通常不对称。原有 `pressure` 使用参考面积向量，关于位移的导数为零。

Tri3 使用单位直角三角形，A 恒定，各节点的积分为 A/6。Quad4 使用单位方形，双线性映射可写成 x₀ + br + cs + ers。因为 e × e = 0，A = b × c + r(b × e) + s(e × c)。所以 ∫Nₐ A 等于 A 在 Nₐ 加权形心处的值乘以 1/4，形心坐标依节点取 1/3 或 2/3。导数使用相同的积分规则。面在变形过程中可以转动，外向顺序只在参考构形确定一次。

## 求解、失败与状态

`src/physics/fluid_boundary.cpp` 的 `prepare_vector_boundaries` 缓存面连接、相对坐标和全局自由度。`pressure_integral` 按当前试探位移计算残量、矩阵或方向导数。相邻体单元所属的进程积分该面，PETSc 将贡献累加至行所属进程。约束前残量用于支座反力。平移一张面可以把整个体单元压扁而不改变面面积，故线弹性结合随动压力时还要验证变形后的体网格。

`src/physics/solid.cpp` 的 `StaticLoadPath` 记录已接受因子和下一增量。每次试算都从最近的平衡位移开始，使用同一 λ 乘以给定位移、参考牵引、压力与随动压力。非线性验收和末态能量检查均通过后才增加 λ。遇到可重试的 `StepRejected` 则保留原平衡位移，缩小增量。达到下限、重试预算或接受步数上限时停止。求解器配置、线性求解、通信和文件错误直接传播。仅 λ = 1 的平衡可成为撤载的零时刻状态，此时速度为零。后续撤去面力，保留支座位移。重启从已接受的物理状态继续。

## 算子与输出

`solid_element_action` 在 `src/physics/solid_element.cpp` 和 `src/physics/hex_solid_element.cpp` 中对四种拓扑计算精确切线向量积。静力未知量为位移。动力求解以阶段速度为未知，惯性作用为 M h / Δtᵣ，材料项先把 h 乘以位移链系数 Δtᵤ，再计算应力增量。广义 α 下两个系数可不同。端点加速度另解一致质量矩阵系统。

每次作用访问本地体单元、当前受压面及所需的邻接自由度。固定阶次下计算工作量与本地积分点数及面数成正比。预条件矩阵仍需稀疏存储及更新。存储量和速度受网格、预条件器与 Krylov 迭代数影响，本轮未测性能。PETSc 接口见 [SNESSetJacobian 的 Amat、Pmat 参数](https://petsc.org/release/manualpages/SNES/SNESSetJacobian/)和 [MatCreateShell 的 Notes](https://petsc.org/release/manualpages/Mat/MatCreateShell/)。

末态单元场由物理位移重算。有限应变下 σ = P Fᵀ/J，F = I + ∇d，J = det F。先算各积分点的 von Mises 应力，再用参考体积求平均。取平均应力后再算 von Mises 可能消去相反方向的剪应力。积分点最小 J 也不能排除角部翻转。

## 解析校核和复现

单位立方体在三个坐标零面约束对应法向位移，在另外三个面施加 p = 10 Pa 的随动压力。材料 `nhk_m94` 取 E = 100 Pa、ν = 0.3。均匀压缩时等容部分的应力为零。体积能 U = K(J − 1 − ln J)，K = E/[3(1 − 2ν)]，解 U′(J) = −p 得到 J = K/(K+p) = 25/28。边长比 a = J^(1/3)，各受压面面积为 a² m²。每个方向的支座反力为 p a²，约 9.27231089616 N。验证同时要求 σ = −pI、von Mises 为零和应变能密度等于 U。

在提交 `e6b9bc5` 与 `3b15166` 的实现上，使用 PETSc 3.23.7 Release 运行以下选测，可复核[会话记录](../../docs/development/CODEX_SESSION_LOG.md#2026-12-22--独立固体分级加载与随动压力)。

```bash
./build/release/eonsim -case cases/solid/follower_pressure.yaml -solver_report
ctest --preset release -R '^(solid_verification|generic_solid_verification|solid_time_verification|solid_alpha_verification|fsi_diagnostics|fsi_diagnostics_mpi|hyperelastic_element_jacobian)$' -V
```

- `tests/verify_solid.py` 中静水压算例的组装 Jacobian 与 PETSc 有限差分最大相对 Frobenius 差为 3.99765e−8，限值 2e−6。串行 Jacobi 预条件、组装求解与双进程二进制输出均通过解析校核。输出见 `build/release/solid_verification/pressure.vtu` 和 `parallel.pvtu`。
- 单轴拉伸算例把每步 Newton 上限设为 3，满载直接求解失败。分级求解用 6 个接受增量到达满载，与不限制到 3 次的组装基准逐节点相比，差小于 2e−10。
- 两进程撤载在第 2 步重启，推进到第 4 步。BDF2 与广义 α 的位移、速度、加速度分别同连续组装解对照。各场均方根差低于各自 SI 单位下的 2e−9 阈值，见 `build/release/solid_time_verification/results.json` 和 `solid_alpha_verification/results.json`。

比例加载要求平衡分支能够随 λ 推进。出现屈曲极限点时，继续减小增量仍可能失败。此处没有实现弧长控制，也未验证失稳后的解分支。审阅时可重点核查开放压力面的法向约定和非均匀应力的平均方式。

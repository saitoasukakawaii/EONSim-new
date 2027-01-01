# FSI 分块近零空间

启用时在已有 PETSc 选项中加入以下三行。保留本例的入口、材料、边界、时间积分、Schur 近似和收敛阈值。

```text
-pc_recipe physics
-pc_plan_fsi_near_nullspace true
-pc_plan_report true
```

默认关闭。报告中 `fsi_near_nullspace` 各行的 `requested` 是候选数，`retained` 是约束和正交化后实际挂载的维数。每个字段分别建空间。

| 叶子 | 候选空间 | 最大维数 |
|---|---|---:|
| velocity | 三个全局坐标方向的常值向量 | 3 |
| pressure | 流体节点为 1，RCR 辅助压力自由度为 0 | 1 |
| solid | 参考构型的 3 个平移与 3 个无穷小转动 | 6 |
| mesh，分量 Laplace | 三个全局坐标方向的常值向量 | 3 |
| mesh，线弹性 | 3 个平移与 3 个无穷小转动 | 6 |

## 物理和索引约定

- 当前单体弹性 FSI 以固体速度为独立结构未知量，时间积分恢复位移。对速度块使用对应位移的刚体场，保留原有运动学关系。界面共享自由度只在其独立代表行出现一次。
- `make_*_fsi_layout` 将网格算子的分量耦合标志传入 `AlgebraLayout::ale_elasticity`。未启用弹性时使用 3 个方向。设置 `mesh_elasticity_poisson` 后采用 6 个候选。现有 `mesh_hyperelastic` 路径也使用耦合标志。
- 各进程仅处理所属行，以物理分量和参考坐标构造候选。旋转写成 `eᵢ × (X − Xc)`，Xc 是全体有效行的参考坐标均值。固定分量、消元行、重复界面及 ghost 不增加独立分量。退化几何允许降秩，缺失或非有限的必需坐标会报错。
- 只调用 [MatSetNearNullSpace](https://petsc.org/release/manualpages/Mat/MatSetNearNullSpace/)。压力近零空间不改变压力零点、出口压力、RCR 状态、矩阵条目或右端项。压力有物理参考时也不会额外强加零均值。
- 子 KSP 的算子 A 和预条件矩阵 P 不同时，两者都挂载同一份模态。PETSc 3.23.7 的 `selfp` 路径会在切线更新时重建显式 P。每次按 PETSc 原算法生成 P 后，在子块 AMG 建层前恢复压力模态。已有自定义 Schur P 构造回调时会报告冲突。
- 适用于独立的 P1 节点向量场及压力块。建议先用 `physics`。分开的 `quantity`、`hybrid`、`added_mass` 由同一字段逻辑处理。单一刚体标量、合并流固速度的叶子、`monolithic_mg`、非节点未知量和 KSP 对角缩放不属于此路径。已有结构专用求解器、显式 ALE 分量求解和自定义几何多重网格保留各自的策略。

## 预条件器如何使用

挂载近零空间会向子求解器提供插值信息，不自动替换现有 PC。对照试验可在各自的子块使用 PETSc GAMG，并通过 `-ksp_view` 或相应子 KSP 的视图核对实际层级。示例适用于 `physics` 的常规分块。

```text
-fieldsplit_fluid_fieldsplit_velocity_pc_type gamg
-fieldsplit_solid_pc_type gamg
-fieldsplit_mesh_pc_type gamg
```

压力块沿用已选定的 Schur 近似。原始压力子块可能奇异，不能仅凭候选数选择粗层直接求解。块 Jacobi、ASM 或 ILU 本身不会利用这些模态构建 AMG 插值。对 [HYPRE BoomerAMG](https://petsc.org/release/manualpages/PC/PCHYPRE/) 需要核对相应前缀的 `pc_hypre_boomeramg_nodal_coarsen` 和 `pc_hypre_boomeramg_vec_interp_variant`。部分约束后，不能假定矩阵每三行都是一个完整节点。

## 复核

```bash
cmake --build out --target verify_pc_plan eonsim_fem
ctest --test-dir out -R '^pc_plan_mpi(1|2|4)$' --output-on-failure
mpiexec -n 2 out/verify_pc_plan -pc_test_fsi_near_only -pc_plan_report
```

最后一条只运行字段专项检查，测试内部会分别检查默认关闭与显式开启。回归用已知真解的合成分块矩阵验证近零空间对象、正交性、受限模态张成空间、压力端口屏蔽、更新后真残差与错误输入处理。测试证据见[会话记录](CODEX_SESSION_LOG.md)。真实血管网格上的迭代次数、内存、建层时间及总耗时需要另做同条件对照。

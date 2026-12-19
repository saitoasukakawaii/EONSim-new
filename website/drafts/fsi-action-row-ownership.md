---
title: "方向已在本地，贡献行也在本地吗？"
description: "用试探映射与测试映射区分矩阵无关作用中的两种跨分区依赖。"
contentStatus: draft
algorithm: "FSI matrix-free Jacobian action"
sourceReferences: ["src/physics/fsi/assembly.cpp", "src/algebra/nonlinear/matrix_free_operator.cpp"]
eonsimCommit: "c6e1ac0e24bd4ab6126c12c65f1248b7f9efad2a"
---

# 方向已在本地，贡献行也在本地吗？

写并行有限元算子时，怎样判断能否把一部分远端贡献提前发送？先画出输入和输出的依赖关系，再检查可以提前计算的单元究竟产生了多少远端行。

## 理论与一个反例

冻结几何、历史和约束拓扑。设单元试探映射为 $T_e$，测试投影为 $W_e$，局部切线为 $K_e$。固定入口提升量的方向导数为零。单元对约化输出的贡献为

$$
y_e=W_e K_e T_e v.
$$

输入依赖由 $T_e$ 的非零列决定，输出目的地由 $W_e$ 的非零行决定。例取无量纲标量问题，进程 0 拥有第一行，进程 1 拥有第二行。令 $T_e=(1,0)$，$K_e=2$，$W_e=(0,1)^T$。进程 0 仅用本地的 $v_1$ 就能计算单元，但必须给进程 1 贡献 $2v_1$。这是说明逻辑关系的构造例，不能据此预判实际算例中的远端数量。

## 实现与核验

在 c6e1ac0 的 src/algebra/nonlinear/matrix_free_operator.cpp 中，Context::apply_direction 发起前向 Ghost 更新，先做 Owned 回调，再完成更新、回填方向并执行 Halo 回调。src/physics/fsi/assembly.cpp 的 action_phase 将测试映射展开到全局行，保留 ADD_VALUES 的累加顺序。末尾的向量装配负责远端累加。若再次手动反向累加相同贡献，结果会重复。

单独启用 EONSIM_TRACE_JV_ROWS，在每次提交前按行所有权区间分类。阶段内有效贡献数减去不同行数得到重复项数。统计哈希表的空间需求随不同行数增长，不能用该构建评估生产耗时。

作业 984 使用 Release、PETSc 3.23.7 和四步非匹配算例。命令骨架如下，实际参数保存在各进程配置的 cmd.json 中。

~~~sh
mpiexec -n "$n" --map-by core --bind-to core --report-bindings --output-filename "$streams" \
  "$exe" -case "$case_file" -partition "$part" -output "$field" \
  -fsi_matrix_free -fsi_coo -fsi_partial_assembly -fsi_matrix_free_simd -fsi_matrix_free_overlap \
  -ksp_type fgmres -pc_type lu -pc_factor_mat_solver_type mumps -ksp_rtol 1e-12 -ksp_atol 1e-15 \
  -solver_report -fsi_assembly_report -log_view
~~~

1、2、4 进程各执行 22 次作用。每次均有 8486 项贡献，远端分别为 0、1099、2665 项，全部来自 Halo。这个算例中，提前发送 Owned 远端行的机会为零。该观察不支持推断多节点扩展性。

## 复核问题与参考

如果改用 $W_e=T_e^T$，本例还会产生远端行吗？检查实际代码时，还需单独检查端口等非单元贡献，以及测试和试探映射是否使用相同行编号与所有权。

参见 [PETSc 前向更新接口](https://petsc.org/release/manualpages/Vec/VecGhostUpdateBegin/) 的通信方向说明和[分阶段计数记录](../../docs/development/FSI_DEV_10_11.md)。

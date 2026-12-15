---
title: "冻结方程的分场残量与共享界面"
description: "对同一个 Newton 校正核算两份矩阵的作用差。"
contentStatus: draft
algorithm: "Residual attribution"
sourceReferences: ["scripts/workflow/fsi_row_audit.py", "tests/test_async_fsi_weak_bundle.py"]
eonsimCommit: "ec4df8cdc643adb0446bcc8420622b5b31be978d"
---

# 冻结方程的分场残量与共享界面

## 问题定义与方法

给定当前校正 d、右端 b、当前作用 y 和前一次矩阵作用 z。
分别计算 y−b、z−b 与 z−y。最后一项直接衡量更换矩阵造成的作用变化。
两个残量的范数之差会丢失方向，无法替代差向量的范数。

先核对同一步内的相邻校正、自由行顺序及状态，再调用
`attribute(bundle, rhs, current_action, previous_action)`。两个矩阵必须作用于同一个 d。
广义 α 法的线性化状态位于阶段时刻，不能直接以端点输出检验该映射。

## 行映射与计算

相容 Tet4 的界面节点取两域连通性中节点的交集。对每个分量，检查流体速度、
网格与结构速度槽引用同一自由行，再仅记一次。界面压力仍计入压力组。
排除 −1 约束行。其他重复代表行会触发错误，未出现的行保留在 unknown 组。
全局向量需按方程顺序提供，不能直接拼接含幽灵节点的局部数组。

每组输出行数、二范数、右端范数、相对本组右端的比值及全局平方和占比。
零分母返回空值。互斥分组的平方和必须还原全局量。工具只处理向量，
无需额外装载两份矩阵；行唯一性检查需要排序。

## 证据和局限

运行 `python tests/test_async_fsi_weak_bundle.py`。覆盖共享行、未知行、
零分母、冲突别名及错误维度。四个阶段步的归档复核中，第二次校正非界面
流体速度行占作用差平方和约 74% 至 78%。这只描述给定校正下的矩阵作用。
旧预条件器的迭代行为仍需独立验证。非相容界面或其他槽布局需要重新定义映射。

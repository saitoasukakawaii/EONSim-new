# FSI-SCALABLE-09 结构近零空间源码审计

2026-12-01 在 Linux 服务器 node01 复用已有干净检出。GitHub PR #89 已合并，原分支在远端已删除。Git 归档的 PR head 为 `56c215030c16097ce01b048f3277ffcc1f935ab3`，以此恢复开发分支。主机盘上的旧 Release cache 绑定历史源码绝对路径和 686/687 收据。使用同一 PETSc 3.23.7、Open MPI 4.1.8、GCC 11.5.0 和 OpenBLAS 0.3.29 另建 Release 目录，留存历史构建。

## 刚体候选、约束和右缩放

`fine_data()` 对全域 owned 顶点自由度求坐标中心和最大偏移，中心按顶点自由度加权。以该尺度构造三个平移和三个旋转，旋转向量为 `e_axis × (x - center) / scale`。结构候选列为 3、4、5、16、17、18。局部语义控制分量，精确单位约束行标为 inactive。平移列与旋转列共同使用时，改变旋转中心只改变旋转向量中的平移分量。PETSc 行缩放后的系统为 `Ahat = L A R`，右候选为 `Zhat = R^{-1} Z`。`equilibrate()` 完成这一次转换，结构子块按 IS 提取已转换值。两趟分布式改进 Gram–Schmidt 丢弃零列和相关列，并复核保留向量的全局正交性。

## MPIAIJ 子矩阵顺序

父矩阵是同一行列所有权的方形 AIJ。每 rank 的结构 IS 由本 rank 的父全局行升序构造，同一 IS 传给行和列。PETSc 3.23.7 的 `MatCreateSubMatrix_MPIAIJ_SameRowColDist` 路径使用 IS 局部长度的前缀分布分配子全局编号。PETSc `mpiaij.c` 3198–3209 按该编号打包本地列，3221–3228 以 IS 顺序映射行，3232–3253 通过远程列映射保留 ghost 耦合。顺序 AIJ 路径在 `aij.c` 2589–2602 使用 `irow[i]`。子矩阵兼容向量的本地槽因此对应 IS 的同序元素，父本地槽由 `selected[i] - parent_begin` 得到。这一检查基于 PETSc 的具体提取路径和构造条件。空 owner 参与全部 collective，局部 IS 和候选槽均为空。真实 B416 的 32 份行表与原始布局逐 rank 对齐，结构主块有 22,995 行。PETSc 报告 888,525 个存储条目，原始 CSR 复核其中有 21 个显式零。

## GAMG 构建和数值刷新

结构块保持标量 AIJ。分量 Dirichlet 约束使 IS 呈不齐整的结点分块。代码在 `KSPSetUp` 前调用 `MatSetNearNullSpace` 并读回实际维数。PETSc `agg.c` 437、473–490 读取矩阵携带的近零空间向量，精确零空间保持原定义。`MAT_REUSE_MATRIX` 数值刷新的子块再次挂载候选，PETSc `gamg.c` 1967 默认开启 `reuse_prol`，559–619 可沿用插值。固定几何与 L/R 的数值刷新因此允许沿用已经用该候选构造的插值，重新挂载与重新构造的日志语义应分别解释。

## 修改与核验

`solid_return()` 将 MPI 归约放在内层 `KSPSolve` 返回后、任何按状态分支的 collective 前。PETSc 的 `PCGetFailedReason` 可返回 rank 局部值。代码统一 API 错误、KSP 停止原因和 PC 失败原因，所有 rank 先归还借用的 RHS 子向量，再统一退出或加回增量。故障诊断归档实际的结构 IS、RHS、增量和 L/R，方便恢复一次被拒绝的子方程。回归覆盖 PETSc 已返回的边界。

作业 689 的源码为 `96dad2fb20bb718a540cfb8d459663c8d42db939`。原 1/2/4-rank MG、物理 CTest 和 Python 回放测试全部通过。Linux 单 rank 故障 CTest 在 2/4 ranks 分别用 0.21/0.20 秒通过。故障注入在真正的结构 GMRES/GAMG 返回后进行，最后一个 rank 没有结构行。测试在健康对照观察到一次增量加回，在两种注入下观察到所有 rank 拒绝加回。证据保存在 [689 原始记录](../research/data/fsi-scalable-09/build-689/)。

二维夹具仅有 x/y 平移和 z 轴旋转三个独立模态。将测试改为要求恰好 3，并用原有数值刷新断言维数持有。增量作业 691 以 `fea7e3e6792594c347278fd9fd031e59e22b4e41` 再次通过所选 6 项 CTest 和 Python 检查。实测生产静态库及 eonsim ELF 的 SHA-256 与 689 逐字节相同。冻结作业 690 的源码收据仍为其实际运行的 `96dad2f`。[691 原始记录](../research/data/fsi-scalable-09/build-691/)

## PETSc 路径复核与 Release 增量回归

独立源码审查核对了 PETSc 同分布 MPIAIJ 提取、远程列编号与空 rank 的参与顺序。四 rank 夹具在两个所有权边界带有结构远程列，最后一 rank 的结构子向量长度为零。2/4-rank 故障回归先调用真实 GMRES/GAMG，再验证两种 rank 局部失败状态均禁止应用结构增量。数值刷新先核对矩阵图、所有权和约束集合。它复用既有 L/R 和原插值时，近零空间仍处在同一坐标中。诊断以 reason 和 pc_failure 判读。被采样的失败可出现在 `mg_solid_defect` 行。

作业 702 在服务器复用原 Release 目录。增量构建前后的 `eonsim` 和静态库 SHA-256 与 691 收据一致。六项 CTest 覆盖 1/2/4-rank MG、物理用例与 2/4-rank 故障回归，Python 冻结回放检查也通过。[完整 Release 日志](../research/data/fsi-scalable-09/release-check-702/)

## GitHub 增量选测

首轮 Core numerical validation 在选测时退出。MPI 故障注入文件缺少路径映射。[首次运行](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/46643384256)

选测表登记了两项 2/4-rank CTest，并为独立 FP64 残量辅助脚本选用已存在的 Python 回放检查。服务器复现了 Actions 的增量选测，与启用锁版运行时检查的 133 项 CTest 清单逐项核对。最终选中 79 项 Release 检查，其中包括选测配置触发的 Poisson 冒烟用例和两项秩局部故障回归。GitHub Release 运行通过全部 79 项，网站检查也通过。[数值验证](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/46645364408) · [网站检查](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/46645364259)

---
title: "在粗 KSP 父通信域核对画像开关"
description: "用两个 MPI 秩定位 PETSc 粗求解器中条件集合调用的分歧。"
contentStatus: draft
algorithm: "Collective configuration of measured coarse KSP profiling"
sourceReferences: ["FSI_SCALABLE_08"]
eonsimCommit: "92999f88548ce85577f3b737b60c7f4304c27e34"
---

# 在粗 KSP 父通信域核对画像开关

开发分布式求解器时，画像选项也可能改变通信。EONSim 的 GAMG 粗层实测策略在算子换代时结束上一代计时，并将各秩写盘状态汇总给整个父通信域。同一 KSP 的每个参与秩必须按相同次序进入这些集合操作。[画像实现](../../src/algebra/pc_plan.cpp)

## 两个进程的观测

在 #87 的实现上，678 只在末秩设置 `-pc_plan_coarse_cost_profile true`。rank 0 和 rank 1 都越过了调用前的日志点。rank 1 返回 PETSc 错误码 98。rank 0 在 30 秒预算内没有越过返回日志点，两个子进程最终均被有界夹具回收。只观察 mpiexec 的退出码无法区分这两种状态。保存各秩调用前后的记录，才可以把至少一个秩的停留区间限定在被测函数内。[复现源码与逐秩证据](../../docs/research/data/fsi-scalable-08/678-profile-original.json)

原实现先统一归约矩阵状态变化，然后每个进程按本地布尔值决定是否进入画像换代。启用画像的进程下一次归约写盘失败位，关闭画像的进程下一次归约粗求解控制参数。这两次归约的参数和所需的结果不同。历史统一配置的正式样本由各自收据限定。[原案例及修复时序](../../docs/development/FSI_SCALABLE_08.md)

## 一次配置的成本

`92999f8` 先将本地状态编码为三种互斥的位，分别表示关闭、开启或解析错误。在实际 KSP 通信域上对它们做按位或。只有结果为单独的开启位或关闭位时，才能继续配置。其他结果由所有父秩返回相同错误。对同一个粗 KSP 成功初始化一次后缓存该结果；后续应用只保留原有的代变化归约。根 FGMRES 的正交画像回调在安装前单独核对其通信域。[求解器实现](../../src/algebra/pc_plan.cpp)

换代和析构不同。所有参与者正处于同一换代过程时，可以归约写盘状态。对象析构在各秩发生的时点可能不同，该路径只产生本地错误标记，采集结束再核对各秩收据。作业 675 的写盘故障证明限于该历史构建。681 的修复构建在 2/4 秩分别覆盖打开、关闭、末秩单独打开或关闭，以及两类写盘故障。12 个启动器和 36 个被测进程均退出 0。混合配置的每个秩都取得 PETSc 错误码 75。[第七阶段](../../docs/development/FSI_SCALABLE_07.md) · [第八阶段](../../docs/development/FSI_SCALABLE_08.md)

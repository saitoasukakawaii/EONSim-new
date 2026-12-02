# FSI-SCALABLE-10 实现与验收

同一新 Release 的 128 物理核正式对照已通过。作业 727 量化整体耦合 MG 终层缩域，中位总时间下降 38.5312%。作业 761 的 legacy 同构建累计对照按 AB、BA、AB 取得 30.5401% 中位降幅，超过 15% 目标。766 在同一个 128×1 分配直接比较两条已验收配置，整体耦合 MG 和 legacy 的中位总耗时分别为 817.33 s 和 307.22 s。三项正式比较均有完整 20 步物理验收。新配置从 721 冷启动，经 723、728、733、744 到第 224 步并完成七周期独立验收。A 网格三档时间步也完成七周期，默认稳定化的流体速度时间差出现非单调。

本阶段从 [main@3d4bceb](https://github.com/saitoasukakawaii/EONSim-new/commit/3d4bceb377fce43540ed81ae0874b6f2fec990ef) 开始。服务器在与 #90 合并提交完全相同的归档 tree 上补入了经哈希核对的合并提交对象。新检出保留了原 Release cache 及其源码路径。

作业 710 在最新 main 的独立 Release 目录通过六项 CTest 及冻结回放的 Python 检查。生产候选 [1304419](https://github.com/saitoasukakawaii/EONSim-new/commit/1304419f35ae7e60286daea567f578ffd2c1879e) 将多重网格转移构建的七项整数 SUM 合并为一次归约。Braess–Sarazin 直接复用已在全域一致的字段总数。回归夹具核对空 owner、字段缺失和转移计数。

在 924,953 DOF 的原始 C409 方程上，作业 707 验收了 64 MPI ranks 下终层的 32、16、8、4、2 和 1 rank 配置。六模态结构 GMRES/GAMG 保持原方程门槛。单 rank MUMPS 是该次筛选的最短样本，两 rank GMRES 是继续对照的迭代配置。作业 711 用独立诊断版 svFSI 回放 MS4，并与原版捕获的全部终值逐项相等。

主 C409 的 20 步基线和单 rank MUMPS 均通过物理资格。新 MPI 归约代码在 722 对 B416/C409 的两套冻结方程独立通过。实测选择器支持在试验启动时按内存、进程下限、迟滞和收据选型。两 rank GMRES 粗层的 restart 180 四步试验降低外层迭代 10.12%，完整同设置单配对降低 9.97%，T_job 下降 8.05%。自适应 PC 的原有策略在该窗对八次校正全部执行刷新。 PIPEFGMRES 在同一 C409 冻结方程上通过原式，实测归约减少但冻结求解增加 9.20%，继续保持试验状态。长周期使用本阶段新配置生成的检查点。

模型分工由调度工具记录。生产修改和判据审计选用高推理强度的 `gpt-6.2-astra`。服务器回放、Release 构建、回归及收据采集选用 `gpt-6.2-sol`。主协调负责独立核对 Git 对象、关键收据及判据。

[源码审计](FSI_SCALABLE_10_CODE_AUDIT.md) · [性能](FSI_SCALABLE_10_PERFORMANCE.md) · [验证](FSI_SCALABLE_10_VALIDATION.md) · [证据目录](../research/data/fsi-scalable-10/README.md)


固定网格的单节点强扩展覆盖 B416 与 C409 的 16、32、64、128 ranks。B416 的 32 与 64 rank 四步启动分别为 17.37 s 与 17.30 s，C409 的 128 rank 对应 3.43 倍四步加速。固定布局的空间检查使用启动探点，稳定周期的时间步比较另在同一 A 网格完成。[强扩展](FSI_SCALABLE_10_PERFORMANCE.md) · [网格与时间验证](FSI_SCALABLE_10_VALIDATION.md)

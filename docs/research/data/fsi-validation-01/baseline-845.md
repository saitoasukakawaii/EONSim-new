# 默认首步控制组现场记录

下文保留作业 845 完成时的运行记录与当时的待办。随后签发的独立结果见[845 原方程复核](845-direct-1.json)，本轮候选与默认控制的比较见[阶段结果](../../../development/FSI_VALIDATION_01_RESULTS.md)。

## 作业 827 原件复核

作业 827 于 2026-12-06 在 node01 使用 32 ranks，Slurm COMPLETED 0:0，耗时 54:12。原件目录 `/home/shuoxing/workspace/EONSim-pipe3d-next-run.nqgwoIvH/runs/startup-full80`。求解日志、退出文件和 CSV 记录 80 个接受步，终点 t=0.008。实际源码收据在同一根目录的 `artifacts/startup-full80-final/source.commit`，内容为 `926c8bae0cb66c1130a8bd296fc998d366a83d05`。实际 ELF 记录 SHA-256 `ee24bf0c8929ea0d10e43b9838d76a8e2b40b4f53c71ce8f263a226df7bb869b`。同目录的 `startup-full80-raw.sha256` 对 10695 项原件执行了 sha256sum -c，返回 0，清单本身 SHA-256 为 `abe402c603bfe0cc3e2be8e8319f8e9111e6b445f1f2c8b909112d786131d998`。796 本轮新生成的 `historical-796-raw.sha256` 覆盖 10708 项，存于下述新运行根目录，清单 SHA-256 为 `ac05854da6cd30a425ec5e01977ecfcaf2dd1c6a57866742709f97ef9504f94a`。772 的原件确认 svFSI-Tests 为 `c38514ff7d7128583ec530971080dd0fac8026bf`，svFSI 为 `7bdb74cdd517310d6bf32c0bb7d42072aeac8658`。

## aadcccc8 当前源码首步

远端浅 fetch 后以 detached HEAD 检出 `aadcccc8a2ca415e7c3b23b6bab54e58d2612455`，独立目录为 `/home/shuoxing/workspace/EONSim-fsi-val-01-aadcccc8.F3PhGvvX`。Release ELF SHA-256 `2730d52288214a4fbacec387cea0a342f6030276141faf59035d38ed3b4e546d`。841 配置阶段缺 METIS 路径，842 显式提供 PETSc/METIS/HDF5 路径后编译成功，测试 4/5，MPI 验证因资源分配只有 1 个 slot 未能启动多 rank 子测。其依赖作业 843 已取消。844 用 4 个单 CPU task 重跑，5/5 通过，其中 FSI generalized-alpha 验证覆盖 1/2/4 ranks 及 checkpoint/restart。

845 使用官方原 YAML、原网格和分区、32 ranks、SuperLU_DIST、`-stop_after 1 -checkpoint checkpoint`，COMPLETED 0:0，40 秒。接受一步到 t=1e-4，3 次 Newton，CONVERGED_FNORM_RELATIVE，四字段均通过，报告残量 3.0433573669557366e-11，endpoint 最小 J 为流体 0.99834893262319735、固体 0.99843495799681559。流体和固体体积场每域 32 个分片，浮点数组全部有限，单元数为 204705、85220。checkpoint current 指向 v3 完整一代，32 个 rank HDF5 头均可读，rank 0 clock 两项为 0.0001、0.0001。

`-stop_after N` 是绝对接受步编号上限，0 表示仅由原始终点控制。保留原 YAML 的 80 步物理时间计划。FSI 在接受并提交状态后，根据 checkpoint_interval 或停止条件写盘，原子替换 current。重启恢复绝对步号、时间、下一 dt、generalized-alpha 历史。若保存步已达到请求上限，重启拒绝继续。作业 845 的 32-rank checkpoint 已检查可读，原网格续跑等待首步独立原方程验收。

### 845 原生捕获

相对目录 `runs/direct-1-845`。三个 PETSc 连续二进制流均为大端 int32 索引及 real64，矩阵类标识 1211216、向量类标识 1211214。使用 `binary:<文件名>`，未传 `::append` 或 `-linear_protocol_hash`。三个持久 viewer 各写 3 条记录，可按记录和 stdout 的 solve 编号配对。每个矩阵 288326 × 288326、20144546 非零项。独立 NumPy 用原生数据重算的三次相对二范数为 2.6301903e-15、2.8859731e-15、2.2384001e-15。结果文件 `corrections-845.json` 在运行根目录。SNES 序列另存 `snes-residual.dat`、`snes-state.dat`、`snes-update.dat`。这已复核线性代数残量，原方程残量仍由独立核验器处理。当前门控停在首步，4/20/80 均未提交。

```text
62b45fbe941389b57a4e7b5742d61cd85a8b066f014f42bee164524125dd2bbe  correction-matrix.dat
f8d39519fb970bfab03fe483c52869c9be3e23484a31c4496449a1facd631689  correction-rhs.dat
953ed002e0a6d6d9f9e8e027646ed4545c742bb64052ba3e823270fb7bccaf37  correction-solution.dat
07cffb8bec89829de3ba2fabb2753f613f8bb85e82f54d1430349ddda3184430  launch-command.txt
6ca734165535419cdac0282b07be1750f38650ec1b4193e72704f2591bc2e9a0  solver.stderr
e9c5ad455ef2a873f5f4520981e97ea07b74c844797033a354be52831530eb87  solver.stdout
9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa  run.exit
b0a7b0157c8bb5325d295da5f895ef8c18dd487d7e3f145d9a73bd547bd7438a  raw-outputs.sha256
```

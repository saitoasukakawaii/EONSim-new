# FSI DEV 01–03 · 2026-12-12 · 验证中

基线 fdc787a1。生产候选 dfb518684ddbdc6dd9f288032a1ec1ad8b2fe314。禁止据此宣称提速或放行默认算法。

## 技术草稿 · 方向展开与约束拓扑

SNES 回调冻结 operator_state，prepare_direction 调用 prepare_jacobian_action。KSP 通过 MatShell MatMult 进入 Context::apply_direction。VecCopy 后取 owned 值并清空方向缓冲的 ghost 尾段，前向更新期间执行 owned 回调，End 后只复制 ghost 尾段。FSI action_phase 按单元读取方向，支持缓存与直接作用，输出按原顺序以最多 512 项 ADD_VALUES 提交。非阻塞错误投票与向量装配重叠，Wait 后再诊断。

固定步内 x=Tq+g，检验投影记为 W。对固定 W 和 T，约化作用为 W DR(x)[Tv]。网格迹方向使用 mesh_dt 乘速度方向，入口速度方向为零。网格试探列可有非零方向而对应测试行消元，不能直接假定 W=T 转置。若映射随状态变动还需 DW、DT 和 Dg。几何核复核应使用 d(det F)=det F tr(F^-1 dF)，d(F^-1)=-F^-1 dF F^-1。尚未逐项核验弱式、材料、稳定化与 RCR。

| 数据 | 所有者和有效范围 | 更新 |
|---|---|---|
| halo_slots | fsi.cpp 分区计划 | 按约化依赖升序建立，重分区或约束拓扑变更须重建 |
| action_direction | FSI workspace | 每次作用按 owned 与 halo 两阶段覆盖，动态 slot 每次取值 |
| operator_state 与单元切线 | Context 与 FSI workspace | 冻结点准备，action_ready 守卫。回退和复用待测 |
| direction_ghost 与 direction | Context | 每次 MatMult 复制并更新，数组视图在通信前恢复 |

P1 5d3fe0d 将 owned 阶段 N 次 needs_ghost 改为 H 个有序分隔点与 N-H 次展开，无新增索引表。空、连续及交错 halo 保持顺序。实际收益待测。保留 VecCopy，避免引入通信期别名。

P0 风险 dfb5186 将 SNES 和 shell 的失败投票、来源选择、消息广播接入 collective::check。MPI 返回错误时原路径可能继续使用无效结果。未注入 MPI 故障，无已复现死锁结论。

## Release 验证入口

服务器 workspace/dev-dfb5186，增量 bundle SHA256 938512ff7800b82dba9a31fef1d32bdce0028e68f475c9ad348cea04803b6ecb。GCC 11.5.0，Open MPI 4.1.8，PETSc 3.23.7。先验收 matrix_free_mpi1/2/4 和 fsi_element_jacobian。独立弱式、非匹配及性能对照尚未运行。946 保持 UNKNOWN。

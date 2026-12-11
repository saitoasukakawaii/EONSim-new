# REFINE-01～15 开发与验证

2026-12-11 从 [main 基线](https://github.com/saitoasukakawaii/EONSim-new/commit/e422e6d29c40f531c182479fd840ba96db7cda3f) 开始。代码先分批推送，再对相应提交做审查和定向验证。[源码检查点](https://github.com/saitoasukakawaii/EONSim-new/commit/df97d7db5a9e741604f6b6a9af00cd20035dc9c0) 包含首轮检查器修复。原清单列到 14，本批将第 15 项用于跨模块回归和证据核对。

## 变更与适用边界

| 项目 | 实现 | 源码提交 |
|---|---|---|
| 01 | CLI 在分支前比较 PETSc 选项，rank 0 读取并广播同一 YAML。库入口另检验求解器、报告及 FSI 执行开关。只含本地操作的失败阶段共享首个失败 rank 和最多 4096 字节的原因。 | 1b5fa28、dd0670e、b9556e2、ae776f9、03153c7、d878628 |
| 02 | `pc_plan.cpp` 负责拓扑，`preconditioner/pc_options.cpp`、`pc_factory.cpp`、`pc_workspace.cpp`、`pc_coarse.cpp` 分别处理选项、实例化、数值更新和粗空间。 | 7aee10c |
| 03 | FSI 试算准备、端点恢复、几何判定与提交分离。几何质量和错误等级一次归约。BDF2 轮换历史缓冲。拒步范围在提交前结束，已接受步的输出错误不能触发缩步。 | 0e15690 |
| 04 | 瞬态标量显式启用持久装配。在消元前保存边界列，重用时按当步边值重新构造右端。选项变化重建 KSP，求解失败及矩阵状态变化使缓存失效。原有单次 solve 接口仍释放会话。 | 2d3bf0a、03153c7、3d6096a |
| 05 | Tri3/P1、Quad4/Q1、Tri3/P2 共用 `scalar_driver.hpp`。保留各空间的离散、签名及输出。有效时间步变化及时变反应、Robin 系数会重装矩阵。 | 4a289d0 |
| 06 | 九种入口采用 `PhysicsModel` 注册。YAML v1 保持兼容。直接构造 C++ 配置的调用方要将原 `config.stokes2d_problem=true` 等布尔赋值迁移为 `config.model=PhysicsModel::stokes2d`，读取用 `config.is(...)`。 | ae776f9、df97d7d |
| 07 | 回收 FGMRES 的初始列范数和第一遍多点积共用 PETSc 分段归约。保留两遍正交化、最终显式范数和秩损失判据。 | 7b32931 |
| 08 | 节点 Schur 与 added-mass 压力近似直接读取根矩阵的本地节点块。保留原有紧凑编号、非对称耦合修正与符号乘积复用。 | 7aee10c |
| 09 | 复用 MatShell 方向和线性化存储。每次求解清空冻结状态，保留 P 时仍更新精确作用。Reduced P 的投影验证使用完整 Jacobian 对照。 | 2e887b5、7f132cb |
| 10 | 精确作用按原顺序聚合最多 512 项插入，线程切线槽位按当前分区实际最大单元宽度分配。 | 2e887b5 |
| 11 | 离线 `-partition_trials N` 默认 1。多个 METIS 种子按最大加权成本、割边数、种子依次择优。非零种子的实际单元归属纳入指纹。连续关联表生成排序邻接。OpenMP 线程首次写入自己的批次槽位。 | 67554ed、a054891 |
| 12 | 检查点 v3 将有限时钟的最大值与相反数最大值合并归约，代名一次广播。HDF5 并发计算偏移与总数。保留分片关闭、清单和 current 原子发布顺序。 | 1b5fa28 |
| 13 | 合并分区元数据检查。Jv 只回填 halo，并将失败投票与向量装配重叠。请求在错误传播前结束。已做单节点 MPI 对照，多节点吞吐量与扩展效率待测。 | ae776f9、7f132cb |
| 14 | 统一检查点、HDF5、标量与 FSI 的本地错误传播，移除重复的物理选择标志、时间条件、PC 和装配代码。 | 1b5fa28、ae776f9、03153c7 |
| 15 | 增补分歧、拒步、矩阵失效与恢复测试，保留非匹配界面原默认覆盖。新增头文件的增量选测映射，校验注册表与 schema 的一一对应。 | da8e22e、d878628、df97d7d |

## 实测记录

Linux x86-64 单节点，AMD EPYC 9V74 虚拟环境，约 9.7 GiB 内存。按仓库 `environments/petsc-3.23.7-linux-64.lock` 恢复 101 个显式包。GCC 15.3.0、PETSc 3.23.7 real double / 32 位索引、Open MPI 5.0.8、OpenBLAS、parallel HDF5。Release 开启 OpenMP 和 SIMD，默认单线程，FSI 线程专项用两线程。通过动态链接表核对运行库前缀。首轮审查末的本地可执行文件 SHA-256 为 `725dea98dd8b3d7717c34fdb6951289aea6d7d562387d980f34e64f7007d9abe`。

逐批执行并按测试名去重，36 项 CTest 通过。早期数值结果对应当时的提交，相关路径后续修改时重测。这里列出各项的并集供复现，未在最终版本重复跑整组。BDF2 和 generalized-alpha 的刚体、弹性体恢复与回放在 67554ed 阶段验证，测试使用 1、2、4 个本地进程。非匹配 FSI、标量边界重启与 COO 故障恢复在分区和求解器修改后再次定向核对。

```bash
# 在上述锁定环境中，按 scripts/cloud/run.sh 设置编译器、运行库与单节点 MPI 环境
export BUILD="$PWD/build/refine-release"
cmake --preset release -B "$BUILD" -DBUILD_TESTING=ON -DEONSIM_VERIFY_LOCKED_RUNTIME=ON \
  -DCMAKE_PREFIX_PATH="$CONDA_PREFIX" -DMPIEXEC_EXECUTABLE="$CONDA_PREFIX/bin/mpiexec" \
  -DEONSIM_BLAS_LAPACK_PROVIDER=OPENBLAS
cmake --build "$BUILD" -j6 --target eonsim verify_linear_lifetime verify_checkpoint verify_fsi_diagnostics \
  verify_matrix_free verify_pc_plan verify_added_mass_pressure verify_pressure_schur verify_parallel_hdf5 \
  verify_ghost_overlap verify_scalar_operators verify_scalar3d_mesh verify_stokes2d_layout verify_nonlinear_acceptance
TESTS=(
  added_mass_pressure_mpi1 added_mass_pressure_mpi2 case_schema checkpoint_publication
  checkpoint_publication_mpi fsi_coo_verification fsi_diagnostics fsi_diagnostics_mpi
  ghost_overlap_mpi1 ghost_overlap_mpi2 linear_lifetime linear_lifetime_mpi
  matrix_free_mpi1 matrix_free_mpi2 nonlinear_acceptance nonlinear_acceptance_mpi
  parallel_hdf5 parallel_hdf5_mpi pc_plan_mpi1 pc_plan_mpi2
  pc_plan_mpi4 poisson_parallel pressure_schur_mpi1 pressure_schur_mpi2
  scalar2d_failure scalar3d_mesh scalar_assembly scalar_operator_oracles
  scalar_p2_failure scalar_p2_restart scalar_time_reaction_restart scalar_time_robin
  scalar_time_robin_restart scalar_time_series scalar_time_series_restart stokes2d_layout
)
pattern=$(IFS='|'; echo "${TESTS[*]}")
ctest --test-dir "$BUILD" --output-on-failure -R "^($pattern)$"
common=(--executable "$BUILD/eonsim" --mpiexec "$CONDA_PREFIX/bin/mpiexec" --checks state)
python tests/verify_fsi_time.py "${common[@]}" --work "$BUILD/refine-fsi-bdf2"
python tests/verify_fsi_time.py "${common[@]}" --alpha --work "$BUILD/refine-fsi-alpha"
python tests/verify_nonmatching_fsi.py "${common[@]}" --work-parent "$BUILD/refine-final-interfaces"
python scripts/cloud/selection.py --base e422e6d29c40f531c182479fd840ba96db7cda3f --offline --output "$BUILD/plan.json"
```

第一次增量选测在 `test_named_native_scopes_have_exact_keys` 报 `KeyError: '"case"'`。原检查器只识别字面量 `keys(root, ...)`，遗漏新的注册表。df97d7d 让检查器同时验证公共键、注册名称、枚举值、重复项及 schema 的严格相等。修复后 7 个脚本的 84 项 Python 测试通过。选测计划列出 164 项 CTest，计划数量与本地已执行数量分开。GitHub 上的结果以最新 PR 工作流为准。

| 专项 | 结果与来源 |
|---|---|
| 非匹配 FSI | `refine-final-interfaces/run-*/result.json` 记录 17 个子命令。跨进程、重启及精确矩阵无关场对照的最大绝对差均为 2.22e-16。拒步后回放差为 0。Reduced P 下精确 Jv 相对完整组装最大差 4.35e-16，相对中心差分 3.14e-11。 |
| 标量持久化 | 2 进程、固定步长 1/128、时变源与 Dirichlet 数据。8 步各求解 8 次。P1 BE、Q1 generalized-alpha、P2 BDF2 的 KSP 和 PC 建立次数依次为 1、2、2。相对独立稠密参考的最大绝对偏差分别为 3.55e-15、1.01e-12、5.84e-11。 |
| 回收通信 | 300 行非对称循环双对角系统，2 和 4 进程均让 rank 0 持有零行。FGMRES 右预条件、PCNONE、restart 128、回收容量 32、rtol 1e-11、atol 1e-13。两代迭代均为 91、62。两代 prepare、solve、complete 合计的 rank 0 Allreduce 与 Iallreduce 调用从 2346 降至 2064。计数不含另行计算的真实残差，未换算为耗时。 |
| 分区 | 对 `poisson_parallel` 生成的 384 个四面体、125 个节点的双标签输入，用 `-partition_cell_weights 31:7 -partition_trials 8 -partition_report`。2、3、4 分区的种子从 0 改为 3、5、7 时，最大成本分别从 968、652、492 降至 960、645、488。4 进程求解真残差 1.60e-14，与串行解按节点 ID 比较的最大绝对差 7.99e-15。权重是输入成本模型。 |
| 集合失败 | 用 `mpiexec -n 1 "$BUILD/eonsim" -schema : -n 1 "$BUILD/eonsim" -dry_run` 构造冲突，程序报告 PETSc options differ across ranks 并以非零状态退出。另覆盖不一致的块预条件、报告、检查点时钟以及单进程写失败，验证先前可恢复状态保留。 |

[两个计数试验的复现代码](REFINE_PROBES.md)配合上述构建使用。未做多节点、跨 NUMA 域的带宽测试、官方整管新增长时计算、全量复算、Debug、历史 PETSc 兼容或空间、时间、周期收敛研究。单节点通信与设置次数不提供端到端加速比。修改了增量选测映射，按仓库约定保留人工审查。

## PR #117 交叉审查

[补丁 d9403c9](https://github.com/saitoasukakawaii/EONSim-new/commit/d9403c93f9e7af790de15e33bc6766269599488a) 在[原 PR](https://github.com/saitoasukakawaii/EONSim-new/pull/117)上修复了以下问题。更新后的 Release 可执行文件 SHA-256 为 `64c8fa24ed659da3af786bac27b4d1cb9e8b791e452e95cda4bd6454c805c3a8`。

- `-partition 'fake -schema'` 与 `-partition fake -schema` 展平后相同，双进程复现曾超时。现在保留参数边界并比较展开后尚未消费的选项，两个进程均报告不一致。对 `-partition_trials` 的空值、零、负数、尾随字符和溢出整数在分区前拒绝。
- 单个进程的粗网格开关、预算、子求解器或父级缩放选项解析失败时，通过已有归约同步错误。覆盖零行进程和纠正选项后重用原代。
- 旧常数零空间和未完成的远端插入可能污染下一次组装。任一进程有未完成插入或旧奇异系统时，所有进程统一换新存储。另对二阶正定系统复现了开启 `-ksp_diagonal_scale` 后的真残差误判。线性系统现在强制 PETSc 在缩放求解后恢复物理矩阵和右端，再按原容差检查。矩阵写入仍让缓存失效。

沿用上述构建环境，按改动路径分批运行下列测试，共 10 个不同名称，均通过，已包含在前述 36 项内。修复对角缩放后重测最后一组，重跑[标量计数试验](REFINE_PROBES.md)，三种空间的建立次数和参考解偏差与表中一致。

```bash
cmake --build "$BUILD" --target eonsim verify_pc_plan verify_linear_lifetime verify_nonlinear_acceptance -j6
ctest --test-dir "$BUILD" --output-on-failure -R '^(case_schema|poisson_parallel)$'
ctest --test-dir "$BUILD" --output-on-failure -R '^(linear_lifetime(_mpi)?|pc_plan_mpi[124]|nonlinear_acceptance(_mpi)?|scalar_time_series)$'
ctest --test-dir "$BUILD" --output-on-failure -R '^(linear_lifetime(_mpi)?|poisson_parallel|scalar_time_series)$'
```

# FSI-VAL-01 生产候选 Slurm 运行记录

锁定候选 `a82ca9d839f7e8a780e71fabab9af6aae99dec7e`，含生产提交 `21b749d8b5b1b4e9544c09f7297befbda81d7801` 和定向测试。正式配置使用 `official_pipe3d_validation_01.yaml`、官方网格及原始固定 dt=1e-4，直接组为 32 ranks Open MPI / PETSc SuperLU_DIST。每个计算 rank 单 CPU、绑 core，BLAS/OMP 一线程。Slurm 分区 debug，节点 node01。此节点的 Slurm 内存字段为 1，作业以现有策略的默认内存请求 0n 启动。运行证据根目录为 `/home/shuoxing/workspace/EONSim-fsi-val-01-production.DVN0v9sH`。

| 里程碑 | 作业 | 实际范围 | Slurm 时限 | 状态 |
| --- | ---: | --- | --- | --- |
| 1 | 848 | 步 1，到 t=0.0001 | 00:30:00 | COMPLETED 0:0，正式独立 PASS |
| 4 | 850 | 从 848 续算步 2–4，到 t=0.0004 | 01:00:00 | COMPLETED 0:0，正式独立 PASS |
| 20 | 852 | 从 850 续算步 5–20，到 t=0.002 | 02:00:00 | COMPLETED 0:0，正式独立 PASS |
| 80 | 854 | 从 852 续算步 21–80，到 t=0.008 | 08:00:00 | COMPLETED 0:0，正式独立 PASS |

1 步正式独立 JSON 在 `handoff/848/independent.json`，SHA-256 `50594bbd1660b6668d0ff5ad8fa33004c6de6408445344d4d6859949431372d8`。4 步完整独立 JSON 在 `runs/a82ca9d839f7e8a780e71fabab9af6aae99dec7e/phase-4/stage-job-850/independent.json`，SHA-256 `534e299eb3e372eca61c991260db5fe3ffabf5af4a5e06b9d6f69492ac6b30d6`。4 步同期发布清单 SHA-256 为 `f4f76ca373d63319d4db132faf13792b1912daf0c862093ed16d0024c1e72a0a`。

846 的 Release 构建及 6 项定向测试均成功。847 的 `-linear_protocol_hash` 未满足程序要求的原方程校验策略，未产生线性校正，原件保留。849 接受第四阶段的首个重启步（物理步 2），但审计器固定的 VTU 名称缺少生产程序写出的 `_restart1`。按 PVD 解析文件名后，849 原件重审通过，850 重新运行了该阶段，失败尝试保留原目录。

## 有限迭代对照

851 在 850 结束后运行，使用 848 第一次 Newton 的冻结 Jacobian 和 RHS，预条件器为 none，FGMRES 上限 100，rtol=1e-8、atol=1e-12。仅为无预条件负控制。PETSc 迭代原因 `DIVERGED_ITS`，实际保存 100 次线性返回向量。返回向量真残量 L2=11.751042441240273，直接解真残量 L2=6.7756681886503696e-12，RHS L2=7768.5956126300553。原件 `replay/first-correction-851`，return SHA-256 `20f55f61f8a18c1514ce796d72acdc32757248e291bd8d1d98e480298300292a`。

历史生产 physics/nodal Schur 对照作业 824 在 50 步以 reason=2 达到阈值，真残量 L2=6.47448691480693e-05。它与 848 的冻结 RHS SHA 完全相同 `c084010ab66de7676dabe05d9914059e363a2b72a0e8fc506f8afd3c68bd7fa1`，但历史矩阵 SHA 为 `e474d230af7fca9689ee3be7075168703666bcbd03ec860da59aea857d26369e`，848 冻结矩阵为 `ad246c89f62f8a61654ee03b3a619ca66289960e8b3d91d924a4344637e8580a`。824 只为历史矩阵提供证据。853 已设置为 852 结束后才使用原 824 的 nodal 驱动和原有限迭代参数重放 848 的真实 A、b，使用已归档直接解作参照。

853 已结束，32 ranks、debug/node01、时限 20 分钟、实际约 2 秒，Slurm COMPLETED 0:0。历史驱动源码 `7187d720b23829281be18eb313513eb5ebf3115e`，二进制 SHA-256 `6bdd434ebd9f741c07d887f8d24f2c7298038ce60adbe27048c0dc448a676af3`。布局实现的文件字节相同，布局相关 YAML 和分区相同。848 实际首个冻结系统的外层 FGMRES/nodal Schur 在 42 次后 reason=2，真残量 L2=7.630088738330701e-05，真残量相对 L2 约 9.82e-09，与 848 归档直接解的相对 L2 差 1.0672502522881633e-08。原件目录 `replay/first-correction-physics-853`，`arm/outer-x.petsc` 的 SHA-256 为 `ecbd02f68b4f1dc6c395e590c608d891eca935c0ed60b333e45f000db5f0c709`，证据清单 SHA-256 `18249edbc3af3a47acb31185fcbad4c1b51d86dc8f0cc0a6a1b6faac9758dc46`。结论覆盖这一个线性系统。

852 耗时 17:57，16 步共 48 条线性返回，程序内重算最大相对真残量 `1.8477982988752856e-15`。阶段发布路径 `runs/a82ca9d839f7e8a780e71fabab9af6aae99dec7e/phase-20/stage-job-852/publication.json`，SHA-256 为 `2532b34e7c6c94cfa6983a0043e41d9180274b6f6c5ab9a28d8d4ef24988f6db`。

第 20 步正式门槛对同一发布签发 PASS，累计 60 次实际校正。854 消费 `stage-job-852/independent.json`，原件 SHA-256 `300d3b129305cbbb779c96e9a346d2b37633f0bce7bc325d49fa2365f9cb6c34`；协调器确认件另外留存为 `stage-job-852/independent-coordinator.json`，SHA-256 `110f6fb535ed1fb0efa2d16d811c15c6cef5b05c54f89457b2a008adcf3a2dd2`。两者绑定同一源码、作业、阶段步号及发布 SHA，适用范围见独立资格收据。

854 运行于 2026-12-07 23:54:26 至 2026-12-08 01:02:52，耗时 01:08:26。60 个逐步发布均通过 SHA 对照，180 条实际线性返回的程序内重算最大相对真残量 `1.7676412683140347e-15`。最终时刻为 `0.0080000000000000002`，最后步 Newton 3 次、报告残量 `7.7068443328549414e-10`，终点流体与固体最小 J 分别为 `0.97925046365888124`、`1.0005590713488295`。最终 checkpoint 共 32 个分片。阶段发布路径 `runs/a82ca9d839f7e8a780e71fabab9af6aae99dec7e/phase-80/stage-job-854/publication.json`，SHA-256 `1670d1820537367303699faed83bd03ec079ad9ff1920305add3ca13724a733c`。收尾核对时 80 步都有匹配发布清单的 D: 接收回执。

独立正式门槛 `FSI-VAL-01-evidence/phase80-854-gate/independent.json` SHA-256 `86903dab1145039a5caf8ea7210f1eac59aaf40f0669ca33a245005263f8802a`，绑定 854、源码及阶段发布 SHA，确认 80 步、240 条实际校正，最大相对线性残量 `1.965437988991621e-15`。独立全程 endpoint 最小 J 为流体 `0.9549021364375009`、固体 `0.9977102179704513`。全域非线性弱式逐单元重装配为 NOT RUN，PR 最终 head 为 UNVERIFIED。第 61 步的首轮独立报告因打印的速度阈值精度检查报 FAIL，打印值相对差 `9.134063485739894e-16`。复核以实际自由行和原始向量确认速度块残量 `9.820197929844213e-14`，低于实际阈值 `1.0142717833150095e-07`，正式全程结果为 PASS。初始报告、逐步裁决、全阶段重审及正式门槛均保留在独立门槛包。

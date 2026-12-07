# FSI-VAL-01 紧凑原始运行收据索引

`fsi-val01-native-receipts-through-80.zip` 是 854 完成后的四阶段包，SHA-256 `e1a8071eaca75b0a397733ad206ffb628ba2fdda733d8fdf72ed7e68b5a6b8de`，3,628,475 B，2,800 个内容项。`scheduler-environment/80-step-locations.tsv` 对齐 80 个逐步发布的 SHA、服务器正式证据路径、D: 归档路径和实际接收回执 SHA。该包收录 1、4、20 的正式独立门槛。80 的程序内检查与发布已收录，正式独立门槛在快照时仍待签发。

`fsi-val01-independent-gates-through-80.zip` 补齐随后签发的第 80 步正式 PASS、步骤 61 裁决和全阶段初次 FAIL 及重审原件。SHA-256 `f7bf368235e690b318cd838cae4bb44d5c9fbd109f35573cbc66241f35887dee`，62,987 B，10 个内容项，全部逐项验证。第 80 步 gate 自身 SHA-256 `86903dab1145039a5caf8ea7210f1eac59aaf40f0669ca33a245005263f8802a`，绑定 854 和阶段发布 `1670d1820537367303699faed83bd03ec079ad9ff1920305add3ca13724a733c`。

`fsi-val01-native-receipts-snapshot-02.zip` 包含 852 的完整计算阶段和 853 的生产 Schur 对照。收包 SHA-256 `61560e995d0a9c2db57e2de955fb393001c34e845436d9c0f9a1fef1baa6c3bf`，1,377,020 B，包含 866 个内容项，已逐项校验。该快照早于第 20 步独立门控文件上传与第 80 步提交。

`fsi-val01-native-receipts-snapshot-01.zip` 由远端实际目录打包。快照时 852 正在运行，已发布至物理步 12。ZIP 为 1,046,142 B，SHA-256 为 `daec08faae41db61f2031b4135cfa285a57a4f552a7dcf0f70207f80cd1a8f66`。包内 CONTENT.sha256 列出全部 586 个条目的内容 SHA-256。原生场、PETSc 大向量和 HDF5 checkpoint 数据保留原归档位置，包内保留发布、索引、哈希和路径凭据。

| ZIP 路径 | 内容 |
| --- | --- |
| scheduler-environment/ | 841–853 的原始 sacct 查询快照、scontrol 查询和实际依赖版本；历史 scontrol 已过期时保留原始错误，使用各作业运行时另存的 slurm-job.txt |
| default-control/ | aadcccc8 Release 构建、失败记录 841/842/843、844 CTest 和 845 对照首步；包括命令、二进制 SHA、输入检查、绑核与输出清单 |
| production/ | 正式候选 Release 构建、846 CTest、原 YAML、实际 sbatch 和 runtime；包括各已完成步的 stdout/stderr、绑核、SHA、归档回执、阶段 publications 与首两级独立门槛 |
| production/replay/ | 851 的冻结负控制真实启动配置、返向量 SHA、停止原因和对照指标 |
| historical-796/ | 原始源码与 ELF 身份、输入及分区 SHA、Slurm 和环境收据 |
| historical-822-824/ | 原始 Schur 捕获身份、旧配置、两种历史回放的实际收据 |
| script-identities/ | 848 的 stage 实际提交脚本、850 的 phase 原始上传字节、852 提交时的 phase 版本，另有每步 worker submission.sbatch |

850 phase 脚本从远端提交前保留的上传包提取，逐字节 SHA-256 对照为 `23f4f56629daf2d8eb363b07537bbb06a526f51127c618f1ded590a0b9be3c84`。852 使用引入归档回执消费的 phase 脚本，SHA-256 为 `721d02f5932a703c672a007cf99c6e3e900dcb3e9d82350ff51ddec409de9550`。848 使用早期 stage 脚本，包内副本直接取自该作业目录的 submission.sbatch，SHA-256 为 `337f87b5505e52f3e97a344ec07722fedaf18a754e8fae352a95311d247d96bd`。

独立验收器和原生数据 reader 存于[逐步核验工具](../trajectory/tools/)。[轨迹索引](../trajectory/index.json)及 `fsi-val01-independent-gates-through-80.zip` 记录实际校正的原线性系统和四块非线性停止核验。全域非线性弱式离线逐单元重装配记录为 NOT RUN。

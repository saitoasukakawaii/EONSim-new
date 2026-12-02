# FSI-SCALABLE-10 阶段证据

原始矩阵、分区、解向量、VTU/HDF5、作业日志和 PETSc CSV 保存在 node01 的阶段运行目录 `workspace/fsi-scalable-10-runs`。以下子目录和 SHA-256 可用于定位原件。

| 作业 | 节点内相对路径 | 首要收据 SHA-256 |
|---:|---|---|
| 707 | `c409-frozen-20261201T130338Z-fWmVDX/retry-3` | `postflight.json` · e8faf70373926607e990f122e85b96c81fde0e024576e33990978c9434467541 |
| 710 | `baseline-release-20261201T132145Z-SSF3jz` | `build-receipt.json` · e58db56102dc15d895c04d114375d01cd0b94135d4c96e989531cdf5f0a6adff |
| 711 | `svfsi-ms4-7591-k0X2qu/run-711-uxj8eunz` | `validated.json` · eb8f8425617c6d9d1aa1fc409c1105d3072fe10614b95db3fc5c52c7394fcfc9 |

707 的 `terminal.sha256` SHA-256 为 `70b5b6200bb1ac1f72cc5daf20808747978488b66ebd8a08dff5df4db649e2b3`。该作业的冻结 replay ELF SHA-256 为 `39de9ae4c4a089e4b196a724a56f1db8e788367c3d2fdc70ea7f0a2744ffd2dc`。各臂原式、结构返回、布局和 PETSc 事件的资格记录见 [707 终态](c409-frozen-707/postflight.json)。

715–717 原件位于 `c409-native-20261201T132253Z-uvz8jX` 的各臂目录。原始资格收据副本和 SHA-256 如下。

| 作业 | 资格收据 SHA-256 |
|---:|---|
| 715 | 43cc072a3864a4b3baf4b61facb751bc9fb57b4b880a06ef301aead4fcf4fa27 |
| 716 | 928877f1ddc61579942d17ad6cd5ab60435e4e01790eb9c3ff036f9c64e5049c |
| 717 | 283f23455bf948aaa911a17ca113c83814c22828cbe8da3d3cf8b996e3c630e8 |

718 的原件位于 `c409-frozen-p0-restart-20261201T132740Z-2v8aYM`，`postflight.json` SHA-256 为 `cdf7685e23f1dc71323f5f1029cf601de3f1f8a442ef503d9d0582bbd41fa7ac`。719 的原件位于 `candidate-release-20261201T133334Z-lckg6A`，`build-receipt.json` SHA-256 为 `e6c91092cd62180fd3097eed5fd58886682c6db08439ce558fbdef527a1aae54`。

## 实测粗层选择原型

This offline extension consumes job 707's completed ladder and independent postflight.
It emits one `runner_arm` label accepted by the archived `capture_override.py`
(`C409_FROZEN_ARM`) and the effective coarse options for each admissible arm.
A null label means no adaptive launch. It does not start a process or change PETSc options.

On node01, from this directory, reproduce the pilot choice and run the receipt tests:

```sh
run=/home/shuoxing/workspace/fsi-scalable-10-runs/c409-frozen-20261201T130338Z-fWmVDX/retry-3
python3 -B coupled_coarse_choice.py "$run" "$run/baseline/capture.json" \
  --min-processes 1 --rss-cap-bytes 150323855360 --mumps-cap-mb 1024 \
  --applications 372 --switch-margin 0.01
python3 -B test_coupled_coarse_choice.py "$run" -v
```

The independent context argument must identify the exact profiled baseline capture for
this experiment. Its digest binds the original operator, RHS, partition, binary, affinity,
thread settings and command. The archive pins also bind the allocation and profiles.
Passing the 707 capture for a different target would misdeclare the target.
Additional explicit PETSc settings, including same-value overrides, belong to the caller:
pass `--explicit-coarse` to abstain. Exit 0 denotes a decision or explicit opt-out;
exit 2 denotes abstention for invalid controls, context, qualification or admission.

The cost is the observed inclusive replay wall time for one setup and the specified
application count. It includes the solve's communication and redistribution. The terminal
parent event is logged separately and never added to that wall time. There are no
independent coefficients for extrapolation to a different count. All six layout pilots
used the six structural modes, the same MGS outer path and the original unscaled FP64
gate. The CGS pilot is outside this comparison. One-rank direct admission uses the
postflight's positive MUMPS capability evidence and the full configured ICNTL(23) cap.
The allocation of 515 MB alone cannot establish a safe smaller cap. The maximum of
the two sampled whole-tree RSS measurements is an admission filter; the runner's live
node/cgroup headroom and RSS guards are still necessary for another experiment.

Pass a previously qualified label with `--incumbent`. Switch only when the relative
improvement strictly exceeds the specified margin. An inadmissible incumbent falls back
to the verified baseline if it meets all limits. A missing or inadmissible baseline
suppresses adaptation. A candidate with a missing or changed receipt is excluded.
The pilot margin is a policy input, not a confidence interval.

A single launcher consumes one decision. For a preflight consensus exercise, the
initial JSON gives a `proposal_sha256` keyed to the pinned evidence and all decision
controls. Supply `--rank-votes FILE` with one record per parent rank:
`{"rank": 0, "proposal_sha256": "...", "approve": true}`. A rank with local options,
capability or resource conflicts should veto. Missing, duplicated, dissenting or
mismatched votes suppress adaptation. These records test agreement at the launcher
boundary. A runtime implementation still needs collective status after the child
solve, live memory/resource checks, and verified option ownership across KSP rebuilds.
Requalify the unchanged control and all contenders on the actual new binary before
using the policy there. Job 707 was a single pilot per layout in one allocation.

20 步原件仍在同一 `c409-native-20261201T132253Z-uvz8jX` 下。720、721 完整资格的 SHA-256 分别为 `9e32ff883a3c252e37d690423619dab08acd5b9b8d8e617071350e3e0e2bdec5`、`e9077dfec5a09a0ecd199d231a506697ebc93cbe1102accaafcef272278bc880`。对照终态 SHA-256 为 `a45de52e188ed55091d345589e8d515392b31cc5925cbec020a19164bd29141a`。

722 的运行目录为 `candidate-frozen-20261201T134239Z-SuXj85`，摘要 SHA-256 为 `972d36f3a64b223504b78e6ea388ba75c426f1a5cfb03c57ec494e5bb69ecf98`。[两个原方程的摘要](candidate-frozen-722/frozen-summary.json)

128 核 727 原件位于 `c20-128-newpath-20261201T140247Z-KwKexf/formal-727`。正式汇总的 SHA-256 为 `e8e591e25adf36c11081eda6b504c7e50a69bcb2cc40a574129c9f3029a1869b`。原始窗口的输入、输出、日志和绑定校验值见各臂资格收据。32 步终态 723 的 SHA-256 为 `3eaa76abe81a6dfd7e8828505c4538e4bd22c68bf437c4bd493dd960fa953931`。726 的四臂原式与原生比较文件 SHA-256 为 `088849bd54e8a99867efcaceadb326be372a1994db20806ba7aa106f4ce05617`。


## 第二周期、MPI 与同构建 legacy 收据

| 作业 | node01 阶段运行目录下的原件位置 | 收据 SHA-256 |
|---:|---|---|
| 728 | `c224-pipeline-20261201T150003Z-KH7OmT/stage-32-64-728` | [qualification.json](c224-from-new-checkpoint/32-to-64-qualification-728.json) · `51dbb580eede2d51d967efe434043c8e58888b62ccda4b4b3307a5cbbaaf2c7f` |
| 729 | `mpi-call-profile-run-20261201T141711Z-cO6FvA` | [mpi-profile-summary.json](mpi-profile-729/mpi-profile-summary.json) · `f264a826b0535182c5c7171b8dfb4fada2c9d7e9e194c6b28aa457a28a7bffeb` |
| 731 | `c20-p1-partitions-20261201T142807Z-LqmqS8/partition-job-731` | [partition-receipt.json](strong-scaling-preflight/partition-receipt-731.json) · `a175178886f6c5cae781683aa9fd18efc6316e1db47ebc6e070c6c65f10d4abc` |
| 732 | `c20-128-newpath-20261201T140247Z-KwKexf/legacy-control/job-732` | [legacy-control-summary.json](c20-legacy-732/legacy-control-summary.json) · `cc8b8046e0924aff38d6c014b02a226cee8cfbde3373d59b04dcd6ff40f4fd20` |

729 的 [独立复算](mpi-profile-729/mpi-profile-independent.json) SHA-256 为 `15249ce15f41b0fed094f2e2e9b03dd6958e8a0663705ecc0c7a475acac1eb21`。731 的新 16-rank 分区 manifest SHA-256 为 `3740f066b9726a4bc975da6ec4ff201a2a8d64326c8dccee427486921fb78353`。732 共用 727 的求解器 ELF，摘要为 `3d8afa27561bbb051e720d1866ce118938b01e655ac0c579e24ce18d57e7d5ce`。


## 四周期、固定时间步和空间比较预检

- 733 原件位于 `c224-pipeline-20261201T150003Z-KH7OmT/stage-64-128-733`。[qualification.json](c224-from-new-checkpoint/64-to-128-qualification-733.json) · `e72f5fac09c4a01c1056fe8adcdbe84d11bdcb2969e81e6d233cda44be4bd93f`。[四周期复核](c224-from-new-checkpoint/through-128.json) · `3bf777a956be7913dfdd49e5dbe33b49d4eb8b50170dd3a0911cd6f0eb803524`。
- 734 原件位于 `temporal-A.5MewJgeT/temporal-734`。[三档时间步收据](temporal-A-734/temporal-summary.json) · `4efdf0d5521e64883c288da117e889c0fa5dbce6a21108963a936336bbe70d9e`。
- 空间插值程序在 0.125 s 的三套归档直接解通过复核。流体和固体各有 245 个共同内部参考位置，程序从各自 Tet4 作形函数插值。归档 A/B/C 的 MPI 布局不同，此预检核对方法。固定布局的新求解器数据形成后使用同一程序。[归档探点比较](spatial-probe-preflight/archived-reference-probe-comparison.json) · `355003bbae8a7ccd841cc3f8160076e4d7f47f3a149a626b1a8a5dd2750ed152`。
- 四套 C409 的 HDF5 分区复核了 170,665 个全局唯一网格 owner 节点。16、32、64、128 rank 的最大 owner 节点数与平均数之比分别为 1.0965、1.1449、1.1989 和 1.2630。[分区原件复算](strong-scaling-preflight/partition-nodal-load.json) · `96c04b228d19181709796c9c0fe76462fad6dbd2a9e2ee6238eeb06a726b6a5d`。


## Krylov 四步、粗解筛选和 svFSI 原始装配

| 作业 | node01 阶段运行目录 | 收据 SHA-256 |
|---:|---|---|
| 735 | `c409-four-krylov-pc.GwnLpVe8/job-735` | [四臂独立验收](c409-krylov-pc-735/c409-krylov-pc-independent-735.json) · `2893aa297800ca9fbc7a62ad2924ffbde179b61a832ddf08281b844faba7a27f` |
| 739 | `svfsi-ms4-rhs-tight-739-3avzmbc3` | [原式重算](svfsi-ms4-739-740/ms4-independent-739.json) · `af384052d978a4c6d5ba2736f03a0cca87a8e429257e6c4f4c0dd319bfa3f3f5` |
| 740 | `svfsi-ms4-authority-740-uqr4dnz_` | [COMMU 加法重算](svfsi-ms4-739-740/commu-740-addition-recheck.json) · `bd9dfd70bbc8fb717a3c6082d5594b2d4053a8aaa785aa0611207eb5036cfca9` |
| 741 | `c409-coarse-families-retry-730-20261201T185847Z-Y8Okh7` | [粗层家族验证](coarse-families-741/coarse-summary.json) · `70cc095a528c727ba7ede1a48023ef0829c63b7683028dc0bd885d9941599a56` |


## 七周期、启动空间、稳定化和实际自适应回放

| 作业 | node01 阶段目录 | 主收据 |
|---:|---|---|
| 744 | `c224-pipeline-20261201T150003Z-KH7OmT` | [终态链路](c224-from-new-checkpoint/c224-chain-terminal.json) · `75c45e823cea0be49d1859c839ee3ba1ed77c16f1b7ac722650523d40cedd325` |
| 745 | `temporal-A-fixed-stabilization.5PH1XNQE/diag-745` | [物理诊断](temporal-stabilization-745/diagnostic-summary.json) · `7e41706b89818b487a3f78b471124be4f1e75e9166b28775c642c9d12ec5ad78` |
| 747 | `startup-space.i7YyjzVy` | [独立探点场差](spatial-747/stage-747-probe-comparison.json) · `3f450db0213ddb8e5e37ec1c654a24992590785b49a4bd09a5632606aae197f7` |
| 750 | `c409-calibrated-launch-Kvdwz2/run-750-5lk40eop` | [决策与原式复算](calibrated-launch-750/c409-calibrated-independent-750.json) · `f7a89c4f97a44276928168b416d9edbc069de574193e63b402700297123765a4` |

744 的 [完整原式和末两周期独立复核](c224-from-new-checkpoint/through-224.json) SHA-256 为 `5177ebab69a7ed67de67429c56ef78974a82d85ab167b4880d7f977c74ab9b86`。新的 A/B/C 空间收据采用实际元数据，继承已由归档直接法校验的插值程序。748 的带诊断四步数据及与 654 的本阶段验收在 [legacy-restart-748](legacy-restart-748/)。


## 四档强扩展、原生 B4 与实际 SuperLU

- 由 736、737、755、725 覆盖 16、32、64、128 rank。各原始阶段目录在[独立强扩展收据](strong-scaling/c20-strong-independent.json)，SHA-256 `7b52e7ef6d76dd33dee651fed23c777c4a3d4bd3d96275397b72f26682bbf47f`。
- 752 的独立失败复核位于 `svfsi-native-b4-qualification-20261201T210235Z-JNmmUS/postflight-752-MUb6GU`。原始大文件由该目录服务器归档保存。[失败复核](svfsi-native-b4-752/failure-review.json) · `bb4d8f825eaba6c57ce7c921d19f94a8ff444d508fa90e731bc139a2f9b6b5d1`。
- 758 位于 `c409-superlu-cli-retry-746-20261201T225925Z-AYh9dN`，候选为已实际执行的 GMRES+SuperLU_DIST。[冻结资格](coarse-superlu-758/superlu-only-summary.json) · `29df0a9601a870c58d23c7f401946ed07fd1ff3d335168291ccf356479df21d8`。


## 完整 FGMRES 单配对与等核 legacy 正式对照

| 作业 | node01 阶段运行目录 | 收据与 SHA-256 |
|---:|---|---|
| 760 | `c409-20step-753-retry-RELOEx/job-760-PofDmF` | [配对](c409-restart-760/pair-summary.json) · `ce3b9c1af2308aa9662c9a2857127051d477cf3fa432e91f505c6e410000be0b` |
| 761 | `legacy-c20-clean.CXTeUufN/job-761` | [正式汇总](c20-legacy-formal-761/run-status.json) · `2ee315164a48024ae4691f9f8535eb63e826ecfc04439b2eb3a32fa3e5b405b0` |
| 763 | `legacy-c20-clean.CXTeUufN/postflight-761-g1kq7x03` | [独立全场复审](c20-legacy-formal-761/independent-result.json) · `98d8cf659ee24a2ff199b4de6d19f832cde2619e02697cea13628e24c9b33db7` |

760 的 [独立核查](c409-restart-760/c409-760-independent.json) SHA-256 为 `93ff6729a91b8019880df9cdee01f0a7a89552f90432117569f9c4d85bef9d8c`。761 的 [日志、绑核和计时核查](c20-legacy-formal-761/legacy-761-independent-lightweight.json) 为 `df4e5405f88fafd261c533e215e9c1c479114920f27362b8c91c49c05041ce20`，同目录保存八个窗口的资格和四批成对比较。两次完整复审输出一致。751、753、757 与 762 的启动和资格故障结合后续重试记录追踪。[终态](c20-legacy-formal-761/slurm-terminal.psv)


## 外层流水线冻结对照

765 原始目录位于 `c409-pipe-gate-import-retry-764-20261202T020125Z-H3BQHZ/run-765-WliyxA`。同一归档构建和物理核上的 [对照汇总](pipefgmres-765/ladder-summary.json) SHA-256 为 `1ddf94a5b652fe7a951c5af129d6611ccf0ab357adbd905acc86fde9be24acf7`，[原式独立复算](pipefgmres-765/independent-fp64.json) 为 `8a31de07d609ee1800948a6e5af24180ae512cbf0be77f97517008b59843cff8`，[实测配置与事件](pipefgmres-765/postflight.json) 为 `482375a432d7d1fc3745d8620163a2df5a21695d9820268f29b0301cd103c820`。较早的运行目录、终态与原因均从 [验收记录](../../../development/FSI_SCALABLE_10_VALIDATION.md#pipefgmres-数值资格与启动故障) 追踪。


## 同一个 128 核分配的两种路径

766 原件在 `cross-route-c20.hG1B0LYJ/job-766`，[正式汇总](c20-cross-766/run-status.json) SHA-256 为 `880493aa17230eceab104bd3da2fcdd88c923bd102ca2519a069a0c274495ceb`。767 独立复算目录为 `cross-route-c20.hG1B0LYJ/postflight-766-dp77_98s`，[复算收据](c20-cross-766/independent-result.json) SHA-256 为 `bddb67d72bf2e99c1b7783135c1a22635de79e4d621a854f69cf94c30932b0ae`。同目录保存共同分区及求解器计划、四个全场配对、独占分配与输入文件校验值。[Slurm 终态](c20-cross-766/slurm-terminal.psv)


## B416 同网格四档强扩展

769 原始目录为 `b416-startup-scaling-ldd-retry-768-20261202T043842Z-0x52NF/job-769-GCn8K4`。[各臂汇总](b416-strong-scaling-769/summary.json) SHA-256 为 `970f8813032798abd186480e4f1f82e38a9b138eb5c07056ed4a65b7828516f5`，[原始 manifest](b416-strong-scaling-769/raw.sha256) 为 `5b234af524bfb12e6c6c8efd3381c55ef18e1d130c753dee87d856a81c1e4b3b`，[精简时钟](b416-strong-scaling-769/profile-overview.json) 为 `41ab8a0ffbb45e36cccdfb873a811a2e8512c83b421d851aa5ae3b2cf5a92a9b`。逐档保存首 RHS、实际子解、PETSc 事件、绑核、物理参考与输入版本。768 的启动退出记录与恢复后的同一库映射检查保留在同一目录。[Slurm 终态](b416-strong-scaling-769/slurm-terminal.psv)

769 独立复审位于同阶段的 `independent-769-nWR8fOxP`。[复审工件](b416-strong-scaling-769/independent-checked.json) SHA-256 为 `3254ee5ea013eaeab3b63d06c8c766a2bdfc0af3bff41bdfb63d4a8e74353136`。复审报告含 2,836 个验证文件、66 个引用及原始计时的复算范围。

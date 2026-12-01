# FSI-SCALABLE-09 provenance and raw records

- `build-689/` preserves the Release and targeted CTest records for `96dad2fb20bb718a540cfb8d459663c8d42db939`.
- `build-691/` records the exact-three-mode assertion at `fea7e3e6792594c347278fd9fd031e59e22b4e41`. The production binary and static archive match build 689.
- `B416-690/` preserves the raw solver and wrapper logs, PETSc event CSV, original input manifest, allocation, build receipt, per-arm captures and gates, and all 32 fine-level row files per arm. The baseline folder also includes the actual failed app9 structural equation archive.
- `B416-690/pair.json` is the original job output. `B416-690/pair-verified.json` records the audit after validating and normalizing the three arm-owned output paths.
- The full stage binaries, final iterate artifacts and executable copies remain in the untouched server run directories. Their hashes are in each arm's `capture.json`. Paths are under `$HOME/fsi09-pr89-20261201-WSIDOkfv/B416-690/` on node01. The original read-only matrix, RHS, layout and partition remain in the stage 03 run area listed in `original-inputs.json`.

The full B416 frozen receipt distinguishes the first structural direction, subsequent rejected structural solves and acceptance of the returned complete frozen equation. See the [numerical report](../../../development/FSI_SCALABLE_09_B416_AB_REPORT.md) and [performance qualification](../../../development/FSI_SCALABLE_09_PERFORMANCE.md).

`B416-native-692/` records the 20-step native qualification, the three structural arms and the untimed same-build reference. It includes the original logs, the historical-reference receipt and the per-arm physical and linear evidence. The complete original VTU outputs, first RHS binaries and output manifests remain under `$HOME/fsi09-pr89-20261201-WSIDOkfv/B416-native-692/` on node01.

`C409-693/` contains both 64-rank frozen captures and gates, the original input pins, paired identity evidence, the original setup failure archive, and all 64 row tables for the captured candidate direction.

`C409-native-696/` contains the original full-case solver log, physical and linear gate, checkpoint manifest evidence and historical 588/593 receipts. The full raw trajectories and checkpoints remain in the server run folder under `$HOME/fsi09-pr89-20261201-WSIDOkfv/C409-native-696/`.

`B416-profile-694/`, `B416-profile-695/`, and `B416-profile-coarse128-697/` preserve the failed metadata attempt, qualified baseline profile and qualified coarse-rank pilot respectively.

`B416-paired-698/` contains the four-coarse-rank pilot and all six production-tolerance arms of the AB, BA, AB comparison. The original PETSc CSV and solver logs are accompanied by receipts, the independently recalculated pair reductions, and the selected coarse communicator sizes.

## 后续复验与粗层优化

- [699](B416-coarse-ladder-699/) 保存脚本预检失败的原日志。[700](B416-coarse-ladder-700/) 保存 3 次试跑、3 组正式配对和实际粗层进程数。
- [独立 FP64 复算](frozen-fp64-audit-703/) 读取历史冻结对象。[701](frozen-fp64-audit-701/) 保留对 replay 位置比较过严的预检失败。
- [Release 复验](release-check-702/) 保存增量构建、六项 CTest、Python 检查与生产 ELF/静态库的前后哈希。
- 700 的逐臂求解日志和逐 rank PETSc CSV 按原始字节压缩。[解压后 SHA-256](followup-uncompressed-sha256.json) · [Slurm 记账](followup-slurm-accounting.psv)

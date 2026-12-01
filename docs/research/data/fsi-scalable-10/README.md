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

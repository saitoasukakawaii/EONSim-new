# native 归档及复现

代码包和数据包均从本目录起保留相对路径，在同一 `residual-replay/native/` 目录解包即可。二进制需要按锁定源码与本地工具链重新构建。`ARCHIVES.sha256` 给出两个包的校验和，每包的 `SHA256SUMS-*` 给出解包后逐文件校验和。`../README.md` 和 `../provenance.json` 为上一级现有的空间统计与基线材料。

| 内容 | 文件或目录 |
|---|---|
| 结论与轨迹 | `ALE-RESIDUAL-AUDIT.md`、`839-endpoints.md`、`receipts/839/` |
| 双边驱动、精确补丁 | `eonsim/tests/pipe3d_replay/`、`svfsi/build.py`、`svfsi/Code/Source/svFSI/`、`patches/` |
| 原始端点重放与独立检查 | `fixtures/`、`real/`、`receipts/`。每个 `patch.json` 绑定原拓扑、面、节点与 `.tet` 哈希；每次 `comparison.json` 绑定所用 binary 与原始 `.txt`。已签发的多进程 owner 原始文件位于 `eonsim/tests/pipe3d_replay/eon_patch_evidence/`，索引 `eon_patch_step1.json`。 |
| 完整 EON 求解器 | `patches/eonsim-volume.patch` 后应用 `patches/eonsim-postcoo.patch`，见 `EON-VOLUME.md` 与 `postcoo/receipts/`。 |
| 839 负结果 | `patches/eonsim-svfsi-grad-div.patch` 单独应用于干净 926c8ba；`compat/pipe3d-827-grad-div.diff` 仅改 YAML 一行；`patches/eonsim-grad-div-ci.patch` 只用于复现实验分支上的增量 CI。这三者均为归档材料。 |

## 构建与输入

定义 `PKG` 为本目录的绝对路径，`SRC` 为原版 EON 926c8ba 或 d4eddde 检出，`VOL` 为已应用 volume 诊断补丁的独立检出，`SV` 为锁定 svFSI 的检出，`EXE` 为本次新建的可执行输出目录。编译器须支持 C++17。`EON-VOLUME.md`、`SVFSI.md` 给出各自的编译依赖。独立核的根目录 `IND` 中须保留 `server-Po78DDCf/`、`residual-acceptance/` 和 `docs/research/data/fsi-benchmark-01/`。

```sh
mkdir -p "$EXE"
cd "$PKG"
D="$PKG/eonsim/tests/pipe3d_replay"
c++ -std=c++17 -O2 -I"$SRC/include" "$D/eon_stage.cpp" -o "$EXE/eon_stage"
c++ -std=c++17 -O2 -I"$SRC/include" -I"$SRC" "$D/eon_face.cpp" \
  "$SRC/src/fem/tet4.cpp" "$SRC/src/fem/boundary_geometry.cpp" -o "$EXE/eon_face"
c++ -std=c++17 -O2 -I"$VOL/include" "$VOL/tools/pipe3d_volume_replay.cpp" \
  "$VOL/src/physics/fsi_element.cpp" "$VOL/src/physics/solid_element.cpp" \
  "$VOL/src/physics/hyperelastic.cpp" "$VOL/src/fem/tet4.cpp" \
  "$VOL/src/fem/boundary_geometry.cpp" -o "$EXE/pipe3d_volume_replay"
python3 svfsi/build.py --source "$SV"
```

原字段、原网格与 VTP 由 `extract_pipe3d_history.py` 及 `make_patch.py` 对接。`CASE` 为 `07-fsi/ale/03-pipe_3D`，`READER` 为仓库 `docs/research/data/fsi-benchmark-01/next-validation`。已有输入可直接重放。若要重建，请写到新的输出目录，并用该构建生成的新 manifest 作为后续命令的输入。

```sh
python3 "$D/make_patch.py" --case "$CASE" --reader "$READER" --stage-exe "$EXE/eon_stage" \
  --history "$IND/server-Po78DDCf/history-spatial-step1.json" --out "$NEW_INPUT"
```

## 单元、真实面与共享 patch

以下命令读归档的 step 1 热点，在新的 `OUT` 目录产生共同阶段与原时间层的带符号生产输出。换 `spatial-1` 为 `spatial-8`、`spatial-34`、`spatial-80` 可重放其余三步。制造场输入为 `fixtures/{constant,affine,moving}`，manifest 为 `fixtures/patch.json`。

```sh
S="$PKG/real/spatial-1"
python3 "$D/replay_patch.py" --patch "$S/patch.json" --inputs "$S/sv_stage" \
  --eon-volume "$EXE/pipe3d_volume_replay" --eon-face "$EXE/eon_face" \
  --svfsi "$PKG/svfsi/svfsi_cell" --out "$OUT/common"
python3 "$D/replay_patch.py" --patch "$S/patch.json" --inputs "$S/eon_stage" \
  --sv-inputs "$S/sv_stage" --sv-face-do --eon-volume "$EXE/pipe3d_volume_replay" \
  --eon-face "$EXE/eon_face" --svfsi "$PKG/svfsi/svfsi_cell" --out "$OUT/native"
python3 "$D/check_svfsi_patch.py" --root "$PKG" --exe "$PKG/svfsi/svfsi_cell" --out "$OUT/sv-patch"
python3 "$D/check_regions.py" --root "$PKG" --independent "$IND/server-Po78DDCf" --output "$OUT/regions.json"
```

`check_regions.py` 与 `check_svfsi_patch.py` 核对归档的 `receipts/`。对全套新生成的 baseline 输出重复这些签核时，应在新的数据目录保留相同子目录名。`EON-PATCH.md` 给出 MPI 构建及运行命令；`eon_patch_run.py --independent "$IND"` 会写署名 raw 文件，可在独立的归档副本中执行。无需任何生产源码即可检查已签发样本中逐行的 `OWN`、`GHOST`、`SLOT`、`PATCH`。

## 单因素及复核

在独立检出 `TRIAL` 应用 839 实验补丁，按 `compat/README.md` 编译 CTest。以下命令在同一阶段从候选核读取完整原残量，核对开关前后差及不相关的面、连续性、AD primal。正式配对轨迹、配置、运行收据由 Sol Low 保存，源哈希见 `receipts/839/`。

```sh
c++ -std=c++17 -O2 -DPIPE3D_TEST_SVFSI_GRAD_DIV -I"$TRIAL/include" -I"$TRIAL" \
  "$D/eon_face.cpp" "$TRIAL/src/fem/tet4.cpp" "$TRIAL/src/fem/boundary_geometry.cpp" \
  -o "$EXE/eon_face_compat"
python3 "$D/check_grad_div_hotspots.py" --root "$PKG" --binary "$EXE/eon_face_compat" --out "$OUT/grad-div"
```

`receipts/grad-div-ci-selection.json` 保留独立 CI metadata 补丁 SHA、选择器结果与测试目标。`receipts/839/independent-816-vs-839.json` 保留独立八步判断。完整原始 839 服务器收据压缩包 SHA-256 为 `ca5b1299fa39d1220a693c2f70e218dacf6587c94e92828bf8ad8c75d10991db`。

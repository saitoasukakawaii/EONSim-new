# 官方 pipe_3D 冻结压力 Schur 独立核验

核验模型为 GPT-6.2 Sol Ultra。Sol Low 负责在服务器提交冻结、回放和独立核验作业。核验器使用 NumPy/SciPy 从原始 PETSc 二进制数据切分约束后的 Jacobian，独立计算速度直接解、压力算子作用和完整系统真残量。回放程序提供实际压力 KSP 算子、预条件矩阵、内层迭代解和外层迭代解。

## 正式验收

构建与 MPI2 fixture 作业 821 使用提交 `7187d720b23829281be18eb313513eb5ebf3115e`。正式捕获 822 保留首个接受步的三次 Newton 校正。回放 823（diagonal）和 824（nodal）共用 step 1、attempt 1、Newton correction 1、全局 ordinal 1 的同一方程组。核验作业 825 在 `node01` 上以单进程执行，耗时 50 秒，退出码 0。九项核验器本地自检均通过。[正式核验 JSON](schur-strict-audit.json) · [捕获启动](capture-start.json) · [捕获封存](capture-finish.json) · [冻结快照](schema2-capture.json)

825 从原始三流重扫了全部三个记录，核对了所选矩阵、右端和直接解的字节边界，同时核对 33 个原始分区文件。每臂的实际命令、使用的 ELF 和 98 个输出文件都通过回执绑定与 SHA-256 核验。正式 JSON 的 SHA-256 为 `60c773409b3059cb4dbb66d678fdf4488ce72907741220217b6f8fd88cac89b2`。本地核验脚本 SHA-256 与作业实际运行脚本一致。[diagonal 回执](schema2-diagonal-arm-receipt.json) · [nodal 回执](schema2-nodal-arm-receipt.json)

## 复现

在保留原始绝对路径的服务器上运行。需要 Python 3.9 以上、NumPy、SciPy 和 PyYAML。现有可用环境为 `/home/shuoxing/miniforge/envs/moose/bin/python`。原始二进制输入为 PETSc real64、big-endian、int32 的 AIJ 和 Vec。选定校正的 `rhs.petsc` 是 KSP 实际收到的右端项。

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=/home/shuoxing/miniforge/envs/moose/bin/python
audit_dir=/absolute/path/next-schur-validation
"$py" -B "$audit_dir/test_frozen_schur.py" -v
"$py" -B "$audit_dir/verify_frozen_schur.py" \
  --raw "$actual_capture_run" --frozen "$selected_snapshot" \
  --partition "$original_part32" \
  --diagonal "$published_diagonal_arm" --nodal "$published_nodal_arm" \
  --output "$audit_dir/independent-schur-audit.json"
```

正式核验要求启动和结束凭据、原始捕获三流、接受日志、实际 ELF 和 YAML、完整分区目录、选定快照，以及两臂已发布的 `arm-receipt.json` 和全部已盖章产物。核验从 `capture-start.json` 的原始字节重新计算协议哈希，并检查启动参数和 SNES 日志的 `identity_mode=capture`、步号、attempt 和 Newton 序号。随后逐条扫描三流，将已接受 ordinal 的字节和快照逐一匹配。两臂均需声明同一个快照、实际 case/分区和使用的 ELF，所有已发布文件须逐一通过 SHA-256 校验，MPI 退出码须为零。

825 的原始证据保留在 `/home/shuoxing/workspace/EONSim-pipe3d-next-run.nqgwoIvH`。捕获工作目录为 `runs/freeze-schema2`，选定快照为 `artifacts/schema2-snapshot`，回放输出为 `runs/replay-schema2-diagonal` 和 `runs/replay-schema2-nodal`。[825 的 Slurm 脚本](verify-schema2.sbatch)

退出码 0 表示核验通过。显式 `--diagnostic` 的成功状态为 `diagnostic`，旧回放须使用该选项。证据缺失记为 `incomplete`（退出码 2），身份冲突或数值一致性失败记为 `failed`（退出码 1）。外层 FGMRES 是否达到声明的真残量门槛另记在 `passes_reported_outer_target`。

## 核验量

- 逐臂用 leaf 的全局 `subrow` 排序，验证四个 IS 互斥且覆盖全部根行。用实际 `slots-*.csv`、域标记、节点外边界标签及捕获 YAML 重建保留代表、非活动槽、边界消元和界面别名。根据冻结矩阵数值图单独统计单位替换行。
- 从完整的约束后矩阵 $J$ 独立提取 $A=J_{uu}$、$B=J_{up}$、$C=J_{pu}$、$D=J_{pp}$。用 SciPy SuperLU 分解 $A$，每个探针重新计算 $g=Bx$、$z_*=A^{-1}g$、$S_*x=Dx-Cz_*$，检查 $Az_*-g$ 的相对 L2 和逐行归一化后向误差。
- 用压力 KSP 实际导出的 $z_{cfg}$ 逐个复算 $Dx-Cz_{cfg}$。检查 $Sx-S_*x$ 是否与 $C(z_*-z_{cfg})$ 一致。对 diagonal 使用 $H=\mathrm{diag}(A)^{-1}$，对 nodal 按域、实体、变量、实体类型、模态和空间重建节点块逆。检查完整稀疏 $P=D-CHB$ 和三个 $Px$。interface 探针的非零分量须全部属于界面压力行。
- 直接将两臂输出代入完整系统计算 $Jx-b$，逐块报告真残量，并核对 PETSc 所报范数、迭代数、收敛原因、各阶段的速度子求解数及外层 PCApply 计时。误差使用运算尺度与 $4096\epsilon_{64}$ 判断实现一致性。速度直接解另检查相对真残量低于 $10^{-9}$。近似误差按实测值报告。

`physics` 根层以乘法 FieldSplit 校正流体、结构和网格。流体内部的 FULL Schur 因子先用速度 KSP 作用于 $r_u$，以 $r_p-Cu_0$ 作为压力校正右端。压力 `PREONLY/GAMG` 对已存储的 AIJ 矩阵 $P$ 应用一次 GAMG。回代再用速度 KSP 作用于 $Bp_c$ 并从 $u_0$ 扣除。这些压力探针另行调用隐式 Schur `MatMult`，每个探针执行 $Bx$、一次速度 KSP 和 $Dx-Cz_{cfg}$。

## 正式数值比较

独立提取的原系统有 288,326 行。流体速度、压力、壁和 ALE 分别为 92,760、38,214、66,686 和 90,666 行。7,294 个界面压力自由度均进入界面探针，界面速度通过结构代表共享。共核对 532,970 个原始槽，其中 43,508 个是自由界面别名，256 个界面别名随结构约束消元。冻结矩阵中的数值单位替换行数为零。

原始 SuperLU_DIST 校正代回完整 $Jx=b$ 的相对真残量为 $2.92\times10^{-15}$。三次独立速度直接解的相对真残量为 $1.23\times10^{-15}$ 至 $1.39\times10^{-15}$。$Sx$ 与 $Dx-Cz_{cfg}$ 的相对差至多 $5.26\times10^{-16}$。两臂实际 $P$ 均有 2,354,050 个数值非零元，完整重建的相对 Frobenius 差至多 $3.08\times10^{-17}$。Nodal 的 30,920 个 $3\times3$ 节点块独立求逆，最大逆乘积缺陷为 $5.55\times10^{-16}$。

| 探针 | 实际 $Sx$ 相对精确参考的差 | diagonal $Px$ 的差 | nodal $Px$ 的差 |
|---|---:|---:|---:|
| dense1 | 3.913% | 8.966% | 10.198% |
| dense2 | 0.944% | 2.334% | 2.264% |
| interface | 2.436% | 5.643% | 5.617% |

隐式 Schur 作用在两臂上近乎相同。探针中配置的速度子解相对真残量约为 20.3% 至 20.9%，其误差经 $C$ 传播后解释表中隐式 $Sx$ 的差。Nodal 的近似误差随方向变化，三种探针给出了改善和退化。

| 外层指标 | diagonal | nodal |
|---|---:|---:|
| FGMRES 迭代 | 50 | 50 |
| 相对真残量 | $8.394\times10^{-9}$ | $8.334\times10^{-9}$ |
| 最大逐行归一化后向误差 | 0.243 | 0.159 |
| PC setup 秒 | 0.575 | 0.586 |
| PCApply 秒 | 0.449 | 0.437 |
| 外层求解墙钟秒 | 0.618 | 0.598 |
| 外层 PCApply 次数 | 50 | 50 |
| 外层速度 KSP 调用 | 100 | 100 |

两个外层相对真残量都满足 $10^{-8}$ 的全局门槛。逐行指标表明，完整方程某些行的误差占该行局部算术尺度的比例明显更高。FULL 因子的前消元和回代合计每次根 PCApply 两次速度 KSP 调用。运行树同时显示了压力 KSP 保有 `schurcomplement` 和显式 `mpiaij`。[diagonal 运行树](schema2-diagonal-tree.txt) · [nodal 运行树](schema2-nodal-tree.txt) · [diagonal PETSc profile](schema2-diagonal-petsc-profile.txt) · [nodal PETSc profile](schema2-nodal-petsc-profile.txt)

本次结论覆盖同一真实矩阵及三个固定压力方向。配对计时各取一次，跨校正、时间步、网格和重复运行的精度或性能排名仍待验证。

## 初版数值诊断

初版捕获 807、回放 813/814（`5a02a7f`）及独立复算 818 留作诊断。旧 JSON 的 `status: passed` 表示数值检查通过，证据链缺少新版 attempt 和回放进程输入绑定。运行方另比较了新旧捕获，首个 Newton 右端逐字节一致，直接校正相对 L2 差为 $9.66\times10^{-17}$。[初版核验 JSON](schur-diagnostic-audit.json) · [新旧捕获对照](capture-vs-807.json)

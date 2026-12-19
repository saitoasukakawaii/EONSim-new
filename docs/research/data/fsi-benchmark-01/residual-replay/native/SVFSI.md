# svFSI 管腔残差捕获与重放

入口为 `svfsi/svfsi_cell.exe`（Windows）或 `svfsi/svfsi_cell`（Linux 小型构建）。单元模式调用生产 `CONSTRUCT_FSI` 和 `SETBCNEUL`。共享节点模式调用生产 `LHSA`、`CONSTRUCT_FSI` 和 `SETBCNEU`，直接读出同一张网格上的 `COMMOD::R`。两种模式均保留原体核、面核和 `DOASSEM` 的算式。适用范围为管腔 TET4、等阶 VMS、常黏度、零体力、稳态均匀压力和 TRI3 边界。

## 构建与执行

以下命令从 `pipe3d-residual-astra` 执行。源版本为 `fsi-benchmark-01-svFSI-source` 的 `7bdb74cdd517310d6bf32c0bb7d42072aeac8658`。补丁为 `patches/svfsi-pipe3d-residual.patch`。对应文件逐个保存在 `svfsi/Code/Source/svFSI/`。

Windows 在当前工作站已用 Intel Classic Fortran、Intel MPI 开发库、顺序 MKL 和 VS 2019 编译并运行。直接运行只需已有可执行文件及其运行环境。

```powershell
.\svfsi\build.cmd
Get-Content ./fixtures/moving/103000.tet | .\svfsi\svfsi_cell.exe
Get-Content ./real/step1/sv_stage/103000.tet | .\svfsi\svfsi_cell.exe --face-do ./real/step1/sv_stage/103000.face-do
```

Linux 小型构建需要 Python 3.8+、Git、GNU Fortran（建议 10+）、相应的 MPI Fortran wrapper、LP64 LAPACK 和 BLAS。`MPIFC` 默认为 `mpifort`。构建器从锁定的源树读取完整的 Fortran 过程，写入 `svfsi/` 下的临时目录，保留真实 `COMMOD` 类型、几何、求解核及装配。未链接的其他物理、其他边界类型等分支使用遇调用即退出的入口。Linux 命令尚未在本次 Windows 会话中执行。

```sh
python3 svfsi/build.py --source ../fsi-benchmark-01-svFSI-source
./svfsi/svfsi_cell < fixtures/moving/103000.tet
./svfsi/svfsi_cell --face-do real/step1/sv_stage/103000.face-do < real/step1/sv_stage/103000.tet
./svfsi/svfsi_cell --pici < endpoint-history.txt
```

也可在单独副本中使用上游的完整 CMake 构建。此方式链接上游全套分派过程。打开 `SV_PIPE3D_CELL` 后该副本的 svFSI 目标使用诊断主程序。顶层工程通过 `SV_ADDITIONAL_CMAKE_ARGS` 向内层转发选项。采用原项目支持的 CMake、C/C++、GNU Fortran、MPI、BLAS、LAPACK 环境。

```sh
git clone --no-hardlinks ../fsi-benchmark-01-svFSI-source svfsi/cmake-src
git -C svfsi/cmake-src checkout --detach 7bdb74cdd517310d6bf32c0bb7d42072aeac8658
git -C svfsi/cmake-src apply ../../patches/svfsi-pipe3d-residual.patch
FC=mpifort CC=mpicc CXX=mpicxx cmake -S svfsi/cmake-src -B svfsi/cmake-build \
  -DSV_ADDITIONAL_CMAKE_ARGS:STRING=-DSV_PIPE3D_CELL:BOOL=ON
cmake --build svfsi/cmake-build --target svFSI -j4
svfsi/cmake-build/svFSI-build/bin/svFSI < fixtures/affine/103000.tet
```

## ASCII v1 与阶段

一个文件为一个单元。所有实数建议使用可往返 binary64 的十进制精度。四个节点行按输入 VTK 单元顺序，ID 为原始 1-based lumen 节点 ID。

```text
1 cell_id nface dt rho mu beta pressure_load
node_id X[3] D_geom[3] U_stage[3] P_stage A_stage[3] W_stage[3]     # 四行
face_tag node_id1 node_id2 node_id3                                # nface 行
```

上例注释仅用于标记行数。文件中的 `beta` 是流体回流稳定系数。driver 把 `U,P,W` 放入 `Yg(1:7)`，将 `A` 放入 `Ag(1:3)`，将 `D_geom` 放入 `Dg(5:7)`。原 `CHECKIEN` 在参考坐标 `X` 上决定是否交换局部节点 1、2。第 4 个节点始终为自然坐标原点，输出通过 ID 映回。

- 默认 `common_geometry` 把同一 `D_geom` 送入 `Dg` 和 `Do` 的网格位移槽，使体和面都使用 `X+D_geom`。
- `--face-do FILE` 使用 `native_face_Do`。文件对每个节点给出一行 `node_id Do_x Do_y Do_z`，可任意排序。体使用 `X+D_geom`，面及其父体定向使用 `X+Do`。两个模式均在面上插值相同的 `Yg`。
- tag 1 进入稳态 Neumann 压力和回流支路，面上 `hg=-pressure_load`。tag 2/3 的单元记录保留 `GNNB` 定向，显式面力为零。坐标和法向按输入网格单位，动量与连续性分量使用原程序符号和权重。
- `--pici` 单独读端点，输入与 `eon_stage.cpp` 共用。首行为 `nnode dt rho_infinity`，随后每行为 `id interface_flag end_flag Yo[7] Ao[7] Do[7] Yn[7] An[7] Dn[7]`。两个 flag 保留共同输入格式。原 `PICI` 用 FSI 块 1–4、mesh 块 5–7 分别插值，输出每行为 `id D_geom[3] U[3] P A[3] W[3]`。此模式得到接受端点的阶段重构。单元模式直接使用调用者提供的阶段场。两者的来源应随数据记录。

## 共享节点 patch

`--patch` 的首行为单元数，之后串接完整的单元 ASCII v1。共用节点按原 ID 合并，重复记录的 16 个节点浮点数必须一致。patch 内 `dt,rho,mu,beta` 共用，每个单元的压力可单独给定。使用旧面几何时，`--patch --face-do FILE` 读取整片唯一节点的旧位移，每个 ID 一行。该入口用于小片局部网格。

```sh
( echo 4; cat fixtures/moving/*.tet ) | ./svfsi/svfsi_cell --patch
```

```powershell
$parts = Get-ChildItem ./real/step1/sv_stage/*.tet | Sort-Object Name
& { $parts.Count; foreach ($part in $parts) { Get-Content -LiteralPath $part.FullName } } | .\svfsi\svfsi_cell.exe --patch
```

`LHSA` 从整片 IEN 生成共享块图。一次 `CONSTRUCT_FSI` 遍历所有体并向同一个 `R` 累加，随后复制 `raw_volume`。一次 `SETBCNEU` 遍历压力面后直接复制 `raw`。这个入口从网格和阶段场重做装配，单元模式的项缓冲区在这里关闭。输出为 `PATCH_SIZE ncell nnode nnz_block npressure_tri mode`，以及每节点两行 `PATCH node_id raw_volume|raw rx ry rz rc`。这些数是所选管腔单元和显式面的贡献，片边缘节点在完整网格中还会接收片外单元的贡献。

## 单元输出协议

输出以空白分隔。数组按 Fortran 列主序写出。每节点每个 term 恰一行 `ROW cell_id node_id term rx ry rz rc`。所有行都在原始节点 ID 下报告。

| 记录 | 字段与采样点 |
|---|---|
| `CELL` | `cell_id mode id[4]`。ID 次序为 `CHECKIEN` 后的局部序。 |
| `NODE` | `cell_id id X[3] D_geom[3] Do_mesh[3] Yg[7] Ag_fluid[3]`。 |
| `M_STAGE` | `cell_id w N[4] u_rel[3] ud[3] p grad_p[3] ux[3,3] divU mu tauM tauC tauB up[3] Kxi[3,3] rV[3] rM[3,3]`。按动量高斯点次序，`ux(j,i)=∂j U_i`，`w` 已含 Jac，`rV,rM` 取自更新原残差之前。 |
| `C_STAGE` | `cell_id w Nq[4] divU up[3] tauM`，来自连续性核自己的高斯循环。 |
| `FACE` | `cell_id face_ordinal tag id[3]`，输入面序，序号从 1 开始。 |
| `ORIENT` | `cell_id face_ordinal tag g cross_raw[3] v[3] area_normal[3]`。`v` 从父体对顶点指向面上一点，末三列为原 `GNNB` 定向后尚未单位化的法向。 |
| `B_STAGE` | `cell_id face_ordinal tag g w N[3] y[7] h unit_normal[3] u_rel[3] b hc[3]`。来自 `BFLUID`，`b=beta*rho*min(dot(u_rel,n),0)`，`hc=h*n+b*u_rel`。 |
| `ASSEMBLY` | `cell_id face_ordinal local_slot original_id lR[4]`。0 表示体，正数表示面；在原 `DOASSEM` 执行 scatter 前读取本次调用的向量实参。 |
| `REPLAY` | `cell_id maxabs_full maxabs_volume maxscaled_term_sum`。前两列误差来自清零 `R,Val`、关闭采样、重调同一生产路径。末项为各分量 `abs(sum(terms)-raw)/max(1,sum(abs(terms)))` 的最大值。 |

令 `G=grad N_a`、`u=U-W`（高斯点相对速度）、`u'=up`、`H(j,i)=∂j U_i`。下表是每个测试函数、高斯点对诊断分项的贡献，均再乘实际积分权重 `w`。动量来自 `FLUID3D_M` 的同一组工作变量，`FLUID3D_C` 和 `BFLUID` 分别提供连续性和面项。

| term | 贡献 |
|---|---|
| `inertia`、`convection` | `rho*N*ud`，`rho*N*(Hᵀ u)` |
| `viscosity`、`pressure` | `mu*(H+Hᵀ)*G`，`-p*G` |
| `divergence`、`pspg` | 连续性槽的 `Nq*divU`，`-grad(Nq)·up` |
| `supg`、`grad_div` | `-rho*(G·u)*up`，`tauC*divU*G` |
| `vms_cross_advection`、`vms_reynolds` | `rho*N*(Hᵀ up)`，`-rho*(G·up)*up` |
| `vms_tauB` | `(G·up)*tauB*(Hᵀ up)`。取核内为构造 `rM` 计算的临时 `rV`。 |
| `traction`、`backflow` | `-N*h*n`，`-N*b*u` |
| `raw_volume`、`raw` | 原 `DOASSEM` 更新后的体 `R`，以及体加所有显式面后的 `R` |

## 源码定位与预约束边界

下列行号指锁定提交的 `Code/Source/svFSI/` 原文件。

| 阶段 | 文件、行、符号 |
|---|---|
| 端点时间层 | `INITIALIZE.f:78–80,118–123,136–141` 设置时间系数；`PIC.f:133–166 PICI` 构造 Ag/Yg/Dg；`MAIN.f:113–141` 将强 Dirichlet 处理后的状态送入装配。 |
| 元序和几何 | `READMSH.f:1010,1133–1149,1167 CHECKIEN`；`NN.f:66–70,268–275,654–671` 的 TET4 四点和形函数；`FSI.f:88–122` gather 并加 Dg，`FSI.f:142–163,210–229` 使用 `GNN/GNNxx`、乘 Jac，调用 M/C。 |
| 真实体核 | `EQASSEM.f:70–72 GLOBALEQASSEM` 的 FSI 分派；`FLUID.f:192–456 FLUID3D_M` 形成 ALE 速度、亚尺度、动量通量和 `lR(1:3,a)`；`FLUID.f:813–1049 FLUID3D_C` 形成 `lR(4,a)`。 |
| 真实面核 | `SETBC.f:231–249,252–313` 选 BC 并设置负号；`EQASSEM.f:90–145,177–185 BASSEMNEUBC` 取父体、法向、Jac、面高斯点状态并调 `BFLUID`；`NN.f:1856–1926,1972–1994 GNNB` 用 `x+Do` 及父体定向；`FLUID.f:1280–1336 BFLUID` 形成压力与 ALE 回流。 |
| 全片图与 scatter | `LHSA.f:38–68,174–200 LHSA` 建图；`FSI.f:253–268` 和 `EQASSEM.f:177–185` 分派装配；`LHSA.f:266–298 DOASSEM` 第 278 行累加 `R(:,rowN)`。 |
| 并行、约束、求解 | `MAIN.f:147–198` 定义 Neu 面之后的其他 BC、`COMMU(R)`、THOOD、clamped、IB 和线性求解的先后次序。driver 的全量读数停在显式 Neu 面后。 |

job 772 的 `run/svFSI.inp` 在 step1 manifest 中的 SHA-256 为 `7020b3da010b238ee16dd8de0fa43fb513fd988b40727f47a83bd42f4ee96798`，与本地官方 03-pipe_3D 输入文件字节一致。第 91 行配置 `Trilinos-ILUT`。源码 `READFILES.f:383–384,1249–1252,1282–1285` 将求解器开关 `useTLS` 与装配开关 `assmTLS` 分别读取。此 deck 沿用默认 `assmTLS=.FALSE.`，与 driver 选择同一 Fortran `DOASSEM`。若另一 deck 显式打开 Trilinos 装配，体核和面核仍产生相同形式的 `lR`，后续走 `trilinos_linear_solver.cpp:305–338` 的 Epetra 全局 ID 和 `SumIntoGlobalValues`。本次重放覆盖串行共享节点装配。MPI 归并、完整管壁／网格方程、约束行替换、线性求解及 Newton 更新位于此读回范围之外。

## 已执行的测试

- 本机从锁定源码编译 Intel Fortran 版本。12 个共同 fixture（constant、affine、moving 各四个单元）每例产生 60 条 `ROW`；原装配关闭采样重放的体与全向量最大绝对差均为 0，分项闭合最大缩放误差为 `1.74e-16`。
- moving/103000 的有载三角形交换两个顶点后，按原节点 ID 比较的 `raw` 最大绝对差为 0。将同一三角形标作 tag 2 或 3，各保留三条定向记录，显式面力为零。
- step1 的共享 patch 为 4 个体、7 个节点、37 个稀疏块和 2 个有载三角形。分别在共同面几何与原 Do 下，对照逐单元 `raw` scatter，直接 `R` 的最大绝对差均为 `2.84e-14`。
- 23 次共享 patch 对照覆盖三个制造场，以及 step1、spatial-1/8/34/80 的两套阶段输入和两种面几何。把单元的各个 `ROW` 分项按原 ID 相加，与共享 `raw_volume/raw` 对比，最大绝对差为 `5.69e-14`，以该分量各加项的绝对值和与 1 的较大者缩放，最大误差为 `4.12e-16`。
- 根据五份 manifest 中的 SHA-256 选取 job 772 的端点 history，原 `PICI` 的 166 个节点记录与共享 `sv_stage/*.tet` 的 13 个阶段分量逐值相同。
- 已对原树执行 `git apply --check --whitespace=error-all`，并在临时副本实际应用补丁，逐文件核对与 overlay 一致。

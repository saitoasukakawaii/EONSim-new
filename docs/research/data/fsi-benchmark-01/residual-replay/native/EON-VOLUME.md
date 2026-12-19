# EON 体单元原装配捕获与共同阶段求值

`patches/eonsim-volume.patch` 和 `eonsim/` 下对应的源码面向 `d4eddde`、`926c8ba`。两个基线的目标物理源码相同。生产捕获进入 `eonsim` 的正常 SNES 体装配。共同状态程序 `tools/pipe3d_volume_replay.cpp` 调用同一物理积分表达式，接受显式阶段加速度和网格速度。单因子生产候选另见 `compat/README.md`。

## 构建和运行

在所选修订的独立源码副本中应用补丁，使用原 PETSc 3.23.7 运行环境构建生产目标。下例从该副本的根目录执行，`PKG` 为本交付目录。输出目录需事先建立。

```sh
git apply --check "$PKG/patches/eonsim-volume.patch"
git apply "$PKG/patches/eonsim-volume.patch"
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER="$(command -v mpicxx)" \
  -Dyaml-cpp_DIR="$YAML_CPP_DIR"
cmake --build build --parallel --target eonsim
c++ -std=c++17 -O2 -Iinclude tools/pipe3d_volume_replay.cpp src/physics/fsi_element.cpp \
  src/physics/solid_element.cpp src/physics/hyperelastic.cpp src/fem/tet4.cpp \
  src/fem/boundary_geometry.cpp -o build/pipe3d_volume_replay
build/pipe3d_volume_replay < "$PKG/fixtures/moving/103000.tet"
```

保留原 case 的命令行、分区与求解器参数，追加下列选项。首步候选使用 827 的运行 YAML（`fsi.svfsi_time_integration: true`）。基线允许 BE 启动。

```sh
-fsi_volume_prefix probe/vol -fsi_volume_cells 102973,103000,103001,103013 \
-fsi_volume_step 1 -fsi_volume_call -1
```

`prefix` 为总开关。每次可选 1–64 个正的合并网格 cell ID。`step` 从 1 开始。正的 `call` 指定每次尝试中第几次仅组装残量的回调，默认 1；`0` 发布该步的全部此类回调，包含可能被拒绝的试探。`-1` 在内存按选中单元保留最近的回调，在几何和场验收后发布。求解器在 `SNESSolve` 后会真实重装配一次；该模式取这一回调。计数跳过携带 Jacobian 的评估，两阶段 owned/halo 计为同一次。它和 SNES iteration 含义不同。

输出名为 `<prefix>.s<step>.a<retry>.c<actual_call>.r<rank>.e<cell>.{tet,rows}`。重试号从零开始。每个单元由持有它的 rank 写出。使用新的文件名前缀，检查 `.rows` 末尾 `END` 和求解器退出状态。流体输出 v1 和节点表，壁单元输出节点表。

## 共同阶段与残量

ASCII v1 每文件一个 Tet。首行 `1 cell_id nface dt rho mu beta pressure_load`，随后四行 `node_id X[3] D_geom[3] U_stage[3] P_stage A_stage[3] W_stage[3]`，最后每面一行 `face_tag node1 node2 node3`。驱动验证面标签 1、2、3 与节点集，体核在 `X+D_geom` 上计算。负参考定向会同时置换顶点及附着状态，输出键使用输入 ID。正式转换网格中，lumen 的合并节点和单元 ID 等于原 1-based VTU 行号；壁域经合并重编号。通用输入的 ID 保持原值。

每节点每项输出一行 `ROW cell_id node_id term rx ry rz rc`。八个加数为 `inertia convection viscosity pressure divergence supg pspg grad_div`，总量为 `raw_volume`，符号为 EON 残量进入代数装配前的正负号。`METRIC cell_id tau grad_div_coefficient` 是该单元真实系数。面项由主线程的面驱动提供。在当前 EON 模型中额外的 svFSI VMS 交叉、Reynolds 和 tauB 项缺席。

在原装配中，体核在加入回流与压力面前保存体向量。节点状态先经约束 lifting、界面试探别名和入口覆盖展开，随后计算物理局部残量。`SLOT` 保存的是打包好的原单元向量，包括实际面贡献和 mesh 分量；它位于 test-row 丢弃、COO 或 Vec 插入之前。固定槽与被丢弃的界面 mesh 行仍有记录。

| `.rows` 记录 | 有序列含义 |
|---|---|
| `CAPTURE` | 版本、step、retry、实际 call、rank、cell、区域 tag、mesh fingerprint |
| `TIME` | 接受历史时刻、实际 h、阶段时刻、alpha_step、svfsi_time_integration、流体惯性 dt、壁惯性 dt、壁位移 dt、内网格位移 dt、稳定化 dt |
| `MAP` | fluid / wall / interior_mesh、alpha_m、alpha_f、gamma、beta；TIME 中 alpha_step=0 时按实际 BE 启动 |
| `X` | 节点 ID、参考坐标 |
| `SLOT` | 节点 ID、物理分量、全局 test row、trial column、trial 权、lifting、入口覆盖标志、展开后的阶段未知量、原装配槽残量；编号 −1 表示消元 |
| `FLOW` | 节点 ID、轴、接受 u、接受加速度、有效 u_ref、u_stage、A_stage、该 trial 对应的端点 u |
| `GRID` | 节点 ID、轴、界面标志、接受 d/w/加速度、d_ref、节点位移 dt、d_stage、体核 w_stage、端点更新使用的 w_stage、对应端点 d |
| `PRESSURE` | 节点 ID、接受 p、阶段 p、对应端点 p |
| `MESH_R` | 节点 ID、轴、预消元人工网格方程残量 |
| `WALL` | 节点 ID、轴、接受 d/v/a、d_ref、v_ref、v_stage、a_stage、d_stage、对应端点 d |
| 壁 `ROW` | `solid_inertia`、`solid_stress`、`solid_raw_volume`，xyz 为物理节点向量，rc=0；支持面的增量仅反映于实际 SLOT |

`A_stage=(u_stage−u_ref)/integration_dt`，`W_stage=(d_stage−d_ref)/node_mesh_dt`。界面位移 lifting 使用壁的位移参考，而计算体核网格速度时使用网格自身参考。壁位移为 `d_ref + mesh_dt*v_stage`。在 `rho_infinity=.5` 的 827 候选中，流体和壁的 alpha_m 为 5/6，内网格为 1；三者的 alpha_f 为 2/3。正 call 中的端点是当次 trial 的映射值。

## 源码定位

| 基线位置 | 作用 |
|---|---|
| `src/physics/fsi.cpp:617,629` | Tet 顶点顺序、区域、面对应 |
| `include/eonsim/time_integration.hpp:72–99`、`src/physics/fsi.cpp:1010–1064` | 实际尝试的流体/壁/内网格时间映射、历史和约束展开 |
| `src/physics/fsi.cpp:1076–1164,1260,1313` | 接受几何的 mesh 弹性、逐节点有效 dt、单元评估和插入前槽 |
| `include/eonsim/fluid_residual.hpp:14–79`、`src/physics/fsi_element.cpp:46–76,119–142,243–253` | 当前几何、regular metric、解析 P1 质量矩、SUPG/PSPG、原体/面求值次序 |
| `src/physics/solid_element.cpp:194–252` | 壁体惯性、应力、材料及切线 |
| `src/algebra/nonlinear_system.cpp:2027` (d4eddde)，`:2014` (926c8ba) | 收敛后最后一次完整物理残量评价 |
| 补丁后 `src/physics/fsi.cpp:1124,1195,1214,1263,1355,1408,1863` | 捕获、槽与历史记录、阶段计数、接受时发布 |
| 补丁后 `include/eonsim/fluid_residual.hpp:10,70,105,110`、`src/physics/fsi_element.cpp:261,265` | 从生产积分表达式观察分项，显式共同阶段入口 |

## 验证与适用范围

- 两个基线均通过 `git apply --check --whitespace=error-all`。本机 G++ 12.2 编译 v1 驱动，运行 constant、affine、moving 三类共 12 个真实 lumen 几何夹具。分项与体总量最大绝对闭合差 `1.39e-17`；交换两个顶点后按 ID 对齐差为零。和主线程原版面驱动给出的 `raw_volume` 相比，最大绝对差 `4.17e-17`。
- 本机 PETSc 3.25.5、Intel MPI、1 rank 双域小网格在真实生产装配中捕获了两个流体单元和一个壁单元。第二个接受步选 `call=-1`，落盘为第 4 次残量评估。两个流体单元各有 36 个分项/总量向量，回放与捕获最大绝对差 `8.68e-19`；三份记录分别保留了 15、13、5 个负 test row。正 call 的首步捕获也已执行。本机构建的 HDF5 路径适配与 MPI 环境见 `compat/README.md`。
- 捕获面向双域、弹性、generalized-alpha、regular_tet、压力 tag 1、界面 tag 2 的装配路径。共同协议只携带流体阶段输入；壁和网格反力从现场记录读取。官方配置中稳定化时间与实际 h 一致。若显式覆盖 `stabilization_time_scale`，捕获的 v1 头中 dt 表示 regular metric 的时间，物理 h 在 TIME 中；这种 v1 不宜直接作为其他求解器的物理步长。当前实测为单 rank，尚无本补丁的多 rank 或多线程执行证据。

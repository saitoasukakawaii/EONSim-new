# FEM-GEN-13：规定时程的非负反应算子

本阶段让已有二维标量方程中的反应系数随已知时间表变化：

\[
c(x,y)\dot u-\nabla\cdot(K(x,y)\nabla u)+r_0(x,y)S(t)u=f(x,y,t).
\]

适用于随时间启动、减弱、关闭或再次开启的线性吸收、衰减和体积散热。
空间范围保持 Tri3/P1、Quad4/Q1、相容混合一阶网格和直边 Tri3/P2；
K、c 与 Robin coefficient 继续静态。生产先上传
[a19a2a5](https://github.com/saitoasukakawaii/EONSim-new/commit/a19a2a576829cf93c729ac572ad7587c52280922)，
原测试为 [90365ad](https://github.com/saitoasukakawaii/EONSim-new/commit/90365ad85baab0ebf9d0dd77221bd5356406906b)，
独立均匀衰减补充为 [8be3405](https://github.com/saitoasukakawaii/EONSim-new/commit/8be34057b8945bf4cdd4f828b8d2a09d2d7c992a)。
[PR #108](https://github.com/saitoasukakawaii/EONSim-new/pull/108) 记录最终文档检查及合并状态。

## 输入契约

```yaml
scalar2d:
  reaction:
    constant: 0.5
    gradient: [0.25, 0]
    time_series: [[0, 0], [0.08, 1], [0.20, 0.25]]
  reaction_regions:
    right_material:
      constant: 1
      gradient: [-0.25, 0.25]
      time_series: [[0, 1], [0.12, 0], [0.24, 0.5]]
```

`r0=constant+gradient[0]*x+gradient[1]*y` 使用物理 XY 坐标。
原标量反应和静态 `{constant, gradient}` 对象继续接受；含 `time_series`
的对象必须给出 `constant`，可以省略 `gradient`，此时为零梯度。
不含表的静态对象继续要求两个键，未知键和重复键会被拒绝。
反应对象不接受指数 `rate`。区域覆盖替换完整空间与时间定律，未覆盖单元使用默认反应。

每张表至少含两个 `[time, factor]`，首时刻必须为 0，时刻严格递增，
全部数字有限，全部 factor 非负。零因子合法，包括全零表和未来节点的零值。
区间内连续线性插值，精确节点直接取值，最后节点之后保持末值；不表示跳跃或周期。
所有输入样本都会校验，包括终时以外的样本和未使用默认值，signed zero 规范化。

空间基底在实际单元所有几何顶点及积分点独立检查为非负有限值。
初始或当前 S 为零不会掩盖非法空间支撑。每次试算还检查有效乘积在
闭单元顶点和积分点上是否有限；有限基底和有限因子相乘仍可能溢出。
YAML parser 是表的合法性与不可变创建边界；原生 C++ 调用者向
`ScalarReaction2D` 传表时必须满足相同的已验证表前置条件。

## 共同时间层、事件和储量

BE 和 BDF2 在当前端点评价反应；已启动的 generalized-alpha 在
`t_n + alpha_f*h` 评价反应，并作用于同一 stage 场。矩阵、MMS 源项和
P1/Q1 `stage_reaction_integral` 使用同一批有效积分点值。
非零 Dirichlet 仍先取端点值，再通过原 alpha lifting 进入 stage 系统。

反应仅增加 `R_ij(t_f)=integral(r0*S(t_f)*N_i*N_j)`。
容量质量和历史载荷仍只含 c，没有 `r_dot*u`、反应加权历史或新的材料状态。
绝热区域的离散检验是 `integral(c*u_dot_stage)+integral(r*u_stage)=integral(f_stage)`；
它与有限步长下的连续解析解误差分开记录。

所有配置的默认与区域反应表中满足 `0<t<dt*steps` 的采样时刻加入既有事件并集，
包括进入末值保持的最后节点，
包括未使用默认和零空间基底；源和边界表继续参与，initial 未来节点继续排除。
到达事件后 BDF2/alpha 清除就绪标志，下一步使用 BE 启动。
事件采用已有 `32*epsilon*final_time` 容差，不保证任意接近的两个节点分别命中。

稳态只取 t=0，并不因反应表生成未来事件。纯 Neumann 的常数零空间由
实际分布单元上的有效 `r0*S(0)` 决定：正基底乘零初始因子仍可保留零空间；
只有某一个 rank 上存在正有效反应也会全局锚定。瞬态的正容量质量已经约束常数模态。

## 固定计划、试算工作区与重启

`ScalarAssemblyCell::reactions` 缓存空间基底；
`ScalarAssemblyWorkspace::reactions` 只在有反应表时分配，用于本次试算有效值。
每单元每次试算只求一个时间因子，样本由不可变 shared pointer 共享。
失败不会更新计划、accepted 场或时间历史。局部非法乘积先经 `local_stage`
共同传播，再退出；它不是可缩步重试的线性收敛失败，也不会发布失败检查点。

显式配置任一反应表即启用最高优先级域 `scalar2d-time-reaction-v1-` 或
`scalar-p2-time-reaction-v1-`，全零和全一表也属于新配置。完整身份包括
默认及规范区域的空间反应与全部采样、所有 K/c/Robin、源/区域源/初值/边界函数、
有效事件和步长序列；未使用默认和未来样本不能按当前采样结果折叠。
没有反应表时保留 GEN12 及更早域的参数次序和静态算术，没有新增 checkpoint dataset。
仍只承诺相同分区和 rank 数恢复。延长终时使新节点进入事件并集可能改变身份，
不承诺任意延时恢复。

## 运行仓库示例

[time_reaction.yaml](../../cases/scalar2d/time_reaction.yaml) 使用两区域混合网格、
不同静态 K/c、独立反应时程和绝热边界。初始储量为 5，体源积分为 1。
在已经配置好的锁定 Release 环境中执行：

```bash
mkdir -p build/time-reaction-example
cp cases/scalar2d/time_reaction.yaml cases/scalar2d/layered_capacity.msh build/time-reaction-example/
build/gen13-release/eonsim -case build/time-reaction-example/time_reaction.yaml -prepare build/time-reaction-example/part -parts 2
mpiexec -n 2 build/gen13-release/eonsim -case build/time-reaction-example/time_reaction.yaml -partition build/time-reaction-example/part
```

终止物理时间是 `dt*steps`；自动事件和 `step_sizes` 可使接受步数不同于 steps。
这份示例是异质反应扩散，不能用一个均匀指数直接替代其离散场参考。

## 已执行验证与复用来源

| 来源 | 实际结果 |
|---|---|
| [原源码 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47832196145) | 111/111 Release CTest、74/74 Python；0 数值失败、跳过、超时或复用 |
| 原数值门槛 | 9 场景 / 18 命令：P1/Q1/mixed/P2、三种格式、MPI1/2、显式载荷与真实 MMS、t=0 零空间 |
| 原重启门槛 | 完整 CI 通过 79 条记录 / 96 命令；事件恢复、身份变异、输入拒绝、单 rank 与顶点独有溢出 |
| 本地补充 | Q1/MPI2 三格式均匀衰减 3 场景 / 6 命令 / 27 接受步，首次通过；9 项参考检查通过 |
| [补充 CI](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47835241332) | 新版 `scalar_time_reaction` 完整 12 场景 / 24 命令通过；9 项 Python 通过；其余 110 CTest 保留原 run 来源 |

本地补充的场/率对独立标量递推最大差 `2.3714363805993344e-13`，
容量率加反应汇最大平衡残差 `7.105427357601002e-14`。
原 P1/Q1 `2e-9` 和 P2 `2e-8` 门槛保持。原 9 个生产场景没有在这次补测中重复执行；
完整 12 场景资格来自补充 CI，不能把它改写为一次完整本地绿跑。
单个时间网格的连续解偏差没有用来宣称收敛阶或性能收益。

可复现的补测命令：

```bash
python -m unittest discover -s tests -p test_scalar_time_reaction_reference.py
python tests/verify_scalar_time_reaction.py --executable build/gen13-release/eonsim --mpiexec mpiexec --work build/gen13-validation/time-reaction-uniform-run1 --checks uniform
```

数值门槛拒绝非空工作目录，以保留先前证据；重跑应使用新的目录。
身份、结果、原始 Actions 来源和精简公开记录见[验证档案](../research/data/fem-gen-13/README.md)。
本阶段没有增加时变 K/c/Robin coefficient、非线性反应、一般表达式、新空间、
新积分规则或多节点/性能资格。算法推导与独立性边界见
[未发布草稿](../../website/drafts/time-dependent-reaction-stage-and-decay.md)。

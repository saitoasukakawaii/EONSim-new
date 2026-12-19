---
title: "算法说明：区域体源、连续场与界面通量"
description: "从两层发热问题推导分段体源的弱式、界面通量和离散储量，说明按单元选择源函数与检查点配置身份。"
contentStatus: draft
algorithm: "Cell-selected regional scalar sources on conforming H1 meshes"
sourceReferences:
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/19b679f44976520397b4040b26775b02dfabd93f/include/eonsim/config.hpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/19b679f44976520397b4040b26775b02dfabd93f/src/physics/scalar_material_plan.cpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/19b679f44976520397b4040b26775b02dfabd93f/src/physics/scalar2d.cpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/19b679f44976520397b4040b26775b02dfabd93f/src/physics/scalar_p2.cpp"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/4dabe326d902c11a42710c30e3f51e9f3773c862/tests/verify_scalar_source_regions.py"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/4dabe326d902c11a42710c30e3f51e9f3773c862/tests/verify_scalar_source_regions_restart.py"
  - "https://github.com/saitoasukakawaii/EONSim-new/blob/4dabe326d902c11a42710c30e3f51e9f3773c862/tests/test_scalar_source_regions_reference.py"
eonsimCommit: "19b679f44976520397b4040b26775b02dfabd93f"
---

# 算法说明：区域体源、连续场与界面通量

学习目标：理解为什么连续有限元场可以受到分段体源驱动，怎样从界面条件构造独立解析参考，以及为什么指数源的连续热量公式不能替代有限步长时间离散的验收。适合已经了解 H1 形函数、弱式和基本隐式时间格式的读者。

本稿使用 algorithm-note 模板。理论由下文方程直接推导；实现对应固定生产提交；本地区域数值、MPI 对照与真实示例已通过，本地恢复/拒绝由原运行及定向补测覆盖，最终源码 CI 已实际完整通过。实际运行数量、误差与命令列在 §8；没有性能结果。草稿保留在 drafts，不作为公开文章发布。

## 1. 问题定义

在固定连通二维域上考虑

\[
c(x,y)\dot u-\nabla\cdot(K(x,y)\nabla u)+r(x,y)u=f(x,y,t).
\]

已有求解路径允许 K、c、r 按物理区域变化，而单个全域 source 不能直接表达只在一个材料块内发热的情况。FEM-GEN-11 增加 `source_regions`：单元根据自己的二维物理标签选择一份已知函数，没有覆盖则回退默认 source。[输入配置][config]与[区域准备][regions]保持四个映射独立。

本问题不需要把源项定义为新的未知场。一个单元可以受到常量、六项或十项物理坐标多项式乘指数时间因子的驱动，其邻居使用另一套函数。区域几何由现有单元标签给出，本轮不处理穿过单元内部的任意切割界面。

## 2. 数学定义与符号

将区域记为互不重叠的单元并集 \(\Omega_m\)。在区域 m 上，

\[
f_m(x,y,t)=p_m(x,y)e^{\lambda_m t},\qquad
p_m=\sum_{i+j\leq 3}a_{ij}^{(m)}x^iy^j.
\]

六项输入相当于三次四项为零。rate 的量纲为时间的倒数；若 f 的单位为 U，则 \(a_{ij}\) 的单位为 \(U/L^{i+j}\)。源项数值可以为正、零或负，材料的正性检查不能套用到载荷。

采用项目既有 conormal 约定 \(g=\boldsymbol n\cdot K\nabla u\)。如果 u 表示温度，外向导热通量为 \(-g\)。这个符号区别在比较总发热和边界输出时必须保留。

本文的两层解析例使用归一化长度、系数和场值，不据此指定某种工程材料单位。推广到物理热传导时，c、K、f 必须使用相容单位；二维域积分还需明确是否代表单位厚度。

## 3. 算法步骤

1. [配置解析器][parser]接受可选 source_regions map，逐项复用 ScalarFunction 的长度、键和有限性检查。manufactured 模式拒绝该键的存在，包括空 map。
2. [区域准备][regions]把数值 tag 或唯一 dimension-2 名称解析到规范 tag，同一 map 内的重复别名拒绝。不同 map 可以覆盖同一 tag，也可以分别只覆盖不同区域。
3. 非空源 map 按本地单元顺序保存所选函数的副本；覆盖为空时保留直接使用默认 source 的原路径。
4. 本地准备通过共同错误同步后，对排序 K/c/r/source tag 并集检查全局存在性。某 rank 没有某个区域是合法状态。
5. 每次试算在原时间 stage 评价所选源。P1/Q1 的源积分诊断使用相同单元选择和时刻；自然边界、Dirichlet lifting 与时间历史沿原路径处理。
6. [共享装配][assembly]先完成并验证所有局部贡献，再向 PETSc 插入。区域源评价溢出沿既有共同错误阶段失败，不发布该试算的 accepted 状态。
7. 需要恢复时使用完整配置身份，非空区域源优先于已有三次输入或材料域。旧路径在源 map 为空时保持。

这个流程没有增加源项自由度或函数解释器；局部物理算子仍只消费当前积分点的一个数值。

## 4. 关键推导

### 4.1 体源跳变为何不要求增加界面载荷

对连续检验函数 v，体载荷为

\[
\ell_f(v)=\sum_m\int_{\Omega_m}f_m v\,d\Omega.
\]

f 只需要在每个单元上可积，不要求在区域界面连续。相容 H1 空间的连续性约束施加在未知场 u 和检验函数 v 上，不施加在给定载荷 f 上。

若界面上没有集中面源，分区域积分分部后的两侧界面项互相抵消，要求

\[
u_L=u_R,\qquad
\boldsymbol n\cdot K_L\nabla u_L
=\boldsymbol n\cdot K_R\nabla u_R,
\]

其中第二式两侧使用同一个方向 \(\boldsymbol n\)。若分别使用各子域的外法向，等价表达是两侧 outward conormal 之和为零。

分段体源不会自行产生界面 delta 载荷。若给定解析场导致 conormal 跳变，其分布意义下的散度会包含界面项；此时不能只填写区域体源就声称对应原问题。有限元离散中的弱平衡也不意味着任意低阶解的重构梯度在每个界面点都严格连续。

### 4.2 两层发热的解析参考

取单位方形，界面为 \(x=1/2\)，各量不随 y 变化：

\[
k_L=1,\quad k_R=2,\qquad f_L=2,\quad f_R=6,
\]

左右边界 u=0，上下绝热，r=0。每层满足 \(-k_m u_m''=f_m\)。积分后，用两个外边界值、界面场连续与通量连续确定积分常数，得到

\[
u_L(x)=\frac76x-x^2,\qquad
u_R(x)=\frac{19}{12}x-\frac32x^2-\frac1{12}.
\]

分别代入两层强式得到 2 和 6。界面条件为

\[
u_L(1/2)=u_R(1/2)=\frac13,\qquad
k_Lu_L'(1/2)=k_Ru_R'(1/2)=\frac16.
\]

总场与总源的积分为

\[
\int_\Omega u=\frac5{48}+\frac{11}{96}=\frac7{32},\qquad
\int_\Omega f=\frac12\,2+\frac12\,6=4.
\]

左、右外边界的 conormal 分别为 \(-7/6\)、\(-17/6\)，其总和为 -4；因此总外向导热通量为 4，与总发热相等。

输入可以采用默认 K=2、只覆盖左区 K=1，同时默认 source=2、只覆盖右区 source=6。这样解析场也约束了源 map 与材料 map 的独立性。[用户配置片段](../../docs/development/SCALAR_2D.md#独立区域源项fem-gen-11)给出具体写法。

在对齐界面的直边 P2 三角网格上，此分段二次函数属于连续离散空间，且相关多项式积分由现有规则覆盖，因此适合作为精确空间重现基准。P1/Q1/mixed 应与独立离散解对照，再分别报告相对于连续解析场的空间误差。

### 4.3 区域源不改变零空间

稳态全 Neumann、r=0 时，源项只改变 RHS，不改变扩散算子的常数零空间。对 v=1，有

\[
\int_\Omega f+\int_{\partial\Omega}g_N=0.
\]

相容性不满足时，应继续拒绝该问题；不能因为某区的 source 非零就认定系统已经定解。本轮没有修改原[线性求解及装配路径][assembly]中的零空间选择。

### 4.4 绝热瞬态应核对离散储量

若 K/c 可以分区，但 c 不随时间变化，r=0 且全部边界绝热，定义

\[
H(t)=\int_\Omega c u\,d\Omega,\qquad
S(t)=\sum_m\int_{\Omega_m}f_m(t)\,d\Omega.
\]

连续问题满足 \(\dot H=S\)。离散验收必须使用对应时间格式。例如 BE 满足

\[
\frac{H_{n+1}-H_n}{h_n}=S(t_{n+1}).
\]

变步 BDF2 令 \(\rho=h_n/h_{n-1}\)，在历史有效时有

\[
\frac{1}{h_n}\left[
\frac{1+2\rho}{1+\rho}H_{n+1}-(1+\rho)H_n
+\frac{\rho^2}{1+\rho}H_{n-1}\right]=S(t_{n+1}).
\]

一阶 generalized-alpha 则由算法率与 endpoint 关系共同约束：

\[
(1-\alpha_m)\dot H_n+\alpha_m\dot H_{n+1}
=S(t_n+\alpha_f h_n),
\]

\[
H_{n+1}=H_n+h_n[(1-\gamma)\dot H_n+\gamma\dot H_{n+1}].
\]

开始步、事件后启动和恢复历史仍遵循现有[时间实现][time]，不能跳过其 BE 启动条件。不同区域可以有不同 rate，所有区域仍在同一 stage 时刻评价。

若 S 含指数项，连续积分与上述有限步长递推通常不同。把连续公式直接用作机器精度验收会混淆时间误差与实现错误。独立 oracle 应先建立离散时间方程，再对实际输出积分 H；这不要求新增生产诊断字段。

## 5. 数据结构、并行与配置身份

区域函数保存在[私有准备计划][plan]中。映射使用规范 int tag 排序；每个本地单元选中的函数按值保存，因此不会借用可变配置容器或其他区域的函数对象。没有源覆盖时 cell_sources 为空，不为原全域源路径增加逐单元函数存储。

存在性是全局属性，区域选择是本地属性。只在一个 rank 上出现的区域仍须被其他 rank 的配置身份记录；所有 rank 按同一排序 tag 序列进行集合存在性检查。源评价留在原局部数据阶段，其内部不加入 MPI 调用。

非空 source_regions 使用 `scalar2d-source-regions-v1-` 或 `scalar-p2-source-regions-v1-`。身份包含默认源、各覆盖的完整十项/rate、覆盖数与 tag，同时保留 initial、所有边界/Robin、完整默认/区域 K/c/r 和原时间/网格/空间身份。[两条驱动][linear]分别构造与其既有数据格式对应的签名。

未使用的默认 source 和当前稳态 t=0 看不到的 rate 仍是配置的一部分。测试身份应修改一个明确槽位，并确认其他输入没有因 Python 容器别名一起变化；数值上拒绝成功不足以证明所有目标槽位都单独参与签名。

映射缺省或为空时保留 GEN10 及更早签名。名称和数字只要解析到同一 tag、函数相同，就不应因 map 文本顺序不同而改变身份。非空覆盖即使与默认源数值相同，也属于新增配置域。

## 6. EONSim 实现

生产提交为 [19b679f44976520397b4040b26775b02dfabd93f](https://github.com/saitoasukakawaii/EONSim-new/commit/19b679f44976520397b4040b26775b02dfabd93f)，基线为 GEN10 合并 `9430d775ef4d498e978cc92cd995fdf26064b7fe`。最终源码/测试提交为 [4dabe326d902c11a42710c30e3f51e9f3773c862](https://github.com/saitoasukakawaii/EONSim-new/commit/4dabe326d902c11a42710c30e3f51e9f3773c862)，tree 为 `77562c0d44d6ae5109869e72a135c3c464631e9c`；先生产、后测试上传的顺序保留。对应生产文件如下：

| 文件 | 本轮职责 |
|---|---|
| [config.hpp][config] | source_regions 与配置函数身份查询 |
| [config.cpp][parser] | map、ScalarFunction 与 MMS presence 互斥 |
| [scalar_material_plan.hpp][plan] / [scalar_material_plan.cpp][regions] | 规范 tag、独立回退、单元副本与全局存在性 |
| [scalar2d.cpp][linear] | P1/Q1 源装配、stage_source_integral 与恢复身份 |
| [scalar_p2.cpp][quadratic] | P2 源装配与恢复身份 |

共享局部算子、空间、几何积分、时间公式和 checkpoint dataset 不在本轮生产修改中。源码审查确认这些调用关系；下节以独立参考记录实际本地数值覆盖、源码 CI 完整执行及仍待的文档交付检查。

## 7. 复杂度和性能影响

选源在准备阶段完成。非空区域 map 的有序查找随配置区域数呈对数增长，每个本地单元保存一份函数；存储量随本地单元数线性增长。每次积分点评价仍是固定次数的多项式和一个指数函数，没有新增自由度或稀疏图边。

这是数据结构和运算量分析，没有实测速度、峰值内存或多节点数据。不能据减少热路径 map 查找就宣称整体加速。

## 8. 验证策略与当前证据

锁定 PETSc 3.23.7 Release 候选构建、101 项环境包核验与 runtime_mpi 一项 CTest 通过。38 项选测 unittest 与 4 项区域源独立参考共 42 项唯一 Python 检查。新增数值和示例通过直接脚本执行，不能另外算作本地 CTest。

[结构化数值记录](../../docs/research/data/fem-gen-11/numeric.json)首次 10 场景/20 命令通过，构成为四空间分层稳态、P1 平衡纯 Neumann，以及 P1/BE 的 MPI1/2、Q1/alpha、mixed/BDF2、P2/BDF2 五条四步瞬态轨迹。数值、参考和示例均只执行一次且通过。

| 独立比较 | 实际范围或最大绝对差 |
|---|---|
| 瞬态场/算法率 | 280 对，`4.3866688059779335e-11` |
| 输出诊断 | 72 值，`1.1439738045737613e-12` |
| 闭式区域源积分 | 另核对 20 值 |
| 输出重构的离散储量平衡 | 12 值，`2.32092123297889e-13` |
| MPI1/2 场对照 | 36 对，`1.3322676295501878e-15` |
| P2 分层节点 | `1.6653345369377348e-16` |
| P2 分层 L2 / H1 | `1.7003695267670228e-16` / `4.90152722742921e-16` |
| P2 界面 conormal | `1.1657341758564144e-15` |

原 P1/Q1 `2e-9` 与 P2 `2e-8` 门槛保持。P1/Q1/mixed 的离散解通过独立 GL5 稠密 FE 对照，表中 P2 的空间精确重现不能推广为其他空间的精确性或新的收敛阶结论。[参考检查摘要](../../docs/research/data/fem-gen-11/validation.json)记录四项检查：两层方程/界面/积分、每区 rate 下的三次 Q1 载荷矩、源回退与材料映射独立、物理矩形矩及空映射回退。

[真实示例](../../cases/scalar2d/regional_source.yaml)的[结构化结果](../../docs/research/data/fem-gen-11/example.json)首次 1 场景/2 命令通过。MPI2 的 16 Tri3+8 Quad4、25 点对独立 FE 最大差为 `4.440892098500626e-16`，源积分为 `3.9999999999999982`，场积分为 `0.20595163051550014`。后者相对连续 `7/32=0.21875` 的差为 `0.01279836948449986`，属于该 P1/Q1 混合空间的离散误差。

三个实际入口的 cwd 均为 `<REPO>`，各次先 `source <WORKSPACE>/gen11-env.sh`，分别执行：

```sh
python3 -m unittest discover -s tests -p test_scalar_source_regions_reference.py -v > build/fem-gen-11/reference.log 2>&1
python3 tests/verify_scalar_source_regions.py --executable build/release/eonsim --mpiexec "$EONSIM_ARCH_DEPS/bin/mpiexec" --work build/fem-gen-11/source-regions > build/fem-gen-11/source-regions.log 2>&1
python3 <WORKSPACE>/run_gen11_example.py > build/fem-gen-11/regional-source-example.log 2>&1
```

[示例检查脚本](../../docs/research/data/fem-gen-11/verify-example.py)保留实际执行脚本并替换本地绝对路径；原件及公开副本 SHA256 见[脱敏审计](../../docs/research/data/fem-gen-11/public-copy-audit.json)，归档路径本身没有额外执行。生产源码固定在 §6 的提交；[数值脚本][numeric-test]、[恢复脚本][restart-test]和[参考 unittest][reference-test]固定到最终源码/测试 `4dabe326`；源码 CI 的完整执行另列于下方。

### 恢复覆盖与失败来源

公开副本只收录结构化数值、恢复结果与验收摘要，并保留[原 Actions 运行](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47813343767)链接。本地完整 stdout、命令日志、环境清单和完整 CI 文档仅保留原件；公开副本中的内部路径、主机资料及冗余命令参数已移除或脱敏，原件摘要与公开副本摘要见[脱敏审计](../../docs/research/data/fem-gen-11/public-copy-audit.json)。

[验证档案](../../docs/research/data/fem-gen-11/validation.json)将原始执行与有效目标分开：

| 运行 | 原始状态 | 结果 / 命令 | 符合预期的命令检查 |
|---|---|---|---|
| [run1](../../docs/research/data/fem-gen-11/restart-run1.json) | failed | 65 / 76 | 75 |
| [run2](../../docs/research/data/fem-gen-11/restart-run2.json) | failed | 81 / 92 | 91 |
| [run3](../../docs/research/data/fem-gen-11/restart-run3.json) | failed | 81 / 92 | 91 |
| [remaining](../../docs/research/data/fem-gen-11/restart-remaining.json) | passed | 20 / 36 | 36 |

三次失败依次来自 `{}` 函数缺 polynomial 的预期错误文案不匹配、稳态纯 Neumann 夹具残留 alpha 时间配置、随后稳态命令仍携带 checkpoint 选项而被 CLI 提前拒绝。修正仅涉及测试，不涉及生产方程或容差；原始 failed 状态保留。

有效覆盖由 run2 前 81 条已完成结果与 remaining 20 条不重叠结果组成，共 101 个目标、91+36=127 条有效命令。主运行及补测原始执行 296 条命令；重复前缀不重复计算目标，不能称为一次完整本地通过。所有合格恢复的字段、历史和 checkpoint 数值比较最大差均为零。

单 rank 源溢出分别在 P1 与 P2 检查，源区域单元分布均为 `[0,1]`，两 rank 均有单元。有限 rate=30000 在 t=0 使源值为 1，在 t=0.03 发生溢出；共同错误准确指向 rank 1，原 accepted 输出、checkpoint 和分区哈希保持。修正后的不相容纯 Neumann 例到达原载荷相容性判定，不会因非零区域源而被当作定解。

[实际 GEN10 跨版记录](../../docs/research/data/fem-gen-11/restart-cross-version.json)另有两族、22 条命令与 4 次双向恢复，全部数值比较零差。两族限定为 Q1/alpha cubic-data 与 P2/BDF2 uniform；候选显式空 map 与旧版不含新键的输入相容。同版缺省/空 map 覆盖 uniform/cubic-data 两域的两个驱动，不是九旧域的全跨版验证。跨版 22 条外部命令为 14 次 EONSim 加 8 次 h5dump；恢复原始外部命令含跨版共 318 条，即 310 次 EONSim 和 8 次 h5dump。数值及示例另有 22 次 EONSim，因此总计 340 条外部命令（332 次 EONSim、8 次 h5dump）。

### 选测、源码 CI 与文档交付检查

[选测审计](../../docs/research/data/fem-gen-11/selection-audit.json)保留初次 38 项通过、收窄 imports 后 1 项断言失败和最终 38 项通过。错误是新示例断言遗漏仍保留的历史 cases glob；原 154 个 catalog、174 条规则全部保留，现 catalog/inventory 为 156，增加 4 条规则。重复执行不增加唯一 unittest 数。两份无别名夹具的 48 个单 leaf 构造检查单列，不计入 4 项数值参考测试。

源码 [run 47813343767](https://github.com/saitoasukakawaii/EONSim-new/actions/runs/47813343767) 的选测、PETSc 3.23.7 Release、记录增量证据全部成功。101 项锁定依赖核验通过；实际 checkout `d798046e258704cc33787550d7105f298bcc0d8d` 与源码/测试同树。[计划](../../docs/research/data/fem-gen-11/ci-source/review.json)、[摘要](../../docs/research/data/fem-gen-11/ci-source/review.json)、[JUnit](../../docs/research/data/fem-gen-11/ci-source/review.json)与[收据](../../docs/research/data/fem-gen-11/ci-source/review.json)记录 **106/106 项 CTest 实际通过**，失败、禁用、跳过及历史复用均为 0。[选测日志](../../docs/research/data/fem-gen-11/ci-source/review.json)确认六组共 **70 项 Python 实际通过**，不与本地重复计数。

[源码 CI 审计摘要](../../docs/research/data/fem-gen-11/ci-source/review.json)中，新增数值 gate 完整通过 10 场景/20 命令，恢复 gate 完整通过 101 场景/127 命令。这是最终脚本的一次完整 CI 运行；前述本地三次失败与定向补测仍保持原始事实，跨版代表范围不扩大。

源码网站 run 47813343997 在代码阶段跳过实际构建，最终文档 head 仍需真实网站构建、草稿隔离与必需检查。交付跟踪 [PR #106](https://github.com/saitoasukakawaii/EONSim-new/pull/106)，最后锁定 SHA 合并；当前没有报告文档 head 检查或合并完成。

## 9. 适用范围与失效模式

范围限于固定、共形、区域边界对齐的 Tri3/P1、Quad4/Q1、相容混合 P1/Q1 和直边 Tri3/P2。函数仍是已有有限常量或六/十项多项式乘指数时间因子；K/c/r/Robin 保持现有静态定律。

不包含切割积分、面源/点源、区域初值、任意时间表、时变容量、曲边、新空间、跨分区恢复或性能资格。局部源的负值合法，不表示允许失去材料正定性。全局存在的区域也不能绕过其单元上函数评价的有限性检查。

## 10. 参考与进一步阅读

本稿方程与积分常数由 §4 直接推导，不引用未读取的外部文献。固定源码链接给出实现事实；[二维输入说明](../../docs/development/SCALAR_2D.md#独立区域源项fem-gen-11)与[离散算子契约](../../docs/architecture/L2_DISCRETIZATION_AND_OPERATORS.md#fem-gen-11独立区域体源与单元选择)给出仓库语义。

练习：将两层源改为左侧 0、右侧 4，保持 k 和边界条件，重新求解两侧积分常数，并检查总外向导热通量。再让右侧源乘以 exp(-t)，分别写出连续 H(t) 与 BE 的 H 递推，解释两者在有限步长下的差别。

[config]: https://github.com/saitoasukakawaii/EONSim-new/blob/19b679f44976520397b4040b26775b02dfabd93f/include/eonsim/config.hpp
[parser]: https://github.com/saitoasukakawaii/EONSim-new/blob/19b679f44976520397b4040b26775b02dfabd93f/src/core/config.cpp
[plan]: https://github.com/saitoasukakawaii/EONSim-new/blob/19b679f44976520397b4040b26775b02dfabd93f/src/physics/scalar_material_plan.hpp
[regions]: https://github.com/saitoasukakawaii/EONSim-new/blob/19b679f44976520397b4040b26775b02dfabd93f/src/physics/scalar_material_plan.cpp
[linear]: https://github.com/saitoasukakawaii/EONSim-new/blob/19b679f44976520397b4040b26775b02dfabd93f/src/physics/scalar2d.cpp
[quadratic]: https://github.com/saitoasukakawaii/EONSim-new/blob/19b679f44976520397b4040b26775b02dfabd93f/src/physics/scalar_p2.cpp
[assembly]: https://github.com/saitoasukakawaii/EONSim-new/blob/19b679f44976520397b4040b26775b02dfabd93f/src/physics/scalar_assembly.hpp
[time]: https://github.com/saitoasukakawaii/EONSim-new/blob/19b679f44976520397b4040b26775b02dfabd93f/include/eonsim/time_integration.hpp

[numeric-test]: https://github.com/saitoasukakawaii/EONSim-new/blob/4dabe326d902c11a42710c30e3f51e9f3773c862/tests/verify_scalar_source_regions.py
[restart-test]: https://github.com/saitoasukakawaii/EONSim-new/blob/4dabe326d902c11a42710c30e3f51e9f3773c862/tests/verify_scalar_source_regions_restart.py
[reference-test]: https://github.com/saitoasukakawaii/EONSim-new/blob/4dabe326d902c11a42710c30e3f51e9f3773c862/tests/test_scalar_source_regions_reference.py

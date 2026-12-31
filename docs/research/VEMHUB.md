# 从 VEMhub 到 EONSim 的多边形离散

[算例与命令](../../cases/vem/README.md) · [八组源代码阅读笔记](VEMHUB_CODE.md) · [数值证据](data/vem-01/README.md)

2026-12-22 核对 [VEMhub](https://www.vemhub.com/) 主导航、研究目录[第 1 页](https://www.vemhub.com/research)和[第 2 页](https://www.vemhub.com/research/page/2)、16 篇文章的站内摘要和下载入口、8 个代码详情页、2 个工具详情页、图库、人员和联系页面。下表按站内次序保留 DOI 及原文入口。论文部分依据站内摘要整理，没有逐篇复核全文、图表和作者的性能结论。代码部分另查了 7 个固定 Git 提交、1 份热弹性归档和相关理论说明。未执行上游程序。

## 对现有工程的直接影响

- 现有 `Cell2D` 只容纳三角形或四边形。单独的 `VemMesh` 保留每个多边形的环序。每个顶点只有一组全局自由度，沿共享直边的迹相同。单元可混用不同绕向。
- 一阶空间选用顶点自由度和边界积分，单元内部无需显式构造形函数。常梯度最多控制两个标量方向。四边形以上仍有额外零能模态，须在投影余量上加稳定项。以下无稳定项论文改变了空间或投影，不能通过把当前系数设为零实现。
- 首次开发覆盖常系数泊松、两种小应变平面本构及稳态导热向平面应力的单向耦合。选取它们可以沿用同一个几何投影、PETSc 线性系统和约束处理，并用仿射场、制造解、Cook 膜和热圆环分别检验。
- 对于有限应变，需要在参考构形计算变形梯度，推导内力和一致切线。三维还要增加定向面、体矩与面矩。接触、损伤与历史场需要独立的状态提交和回退。这些都不属于本次静态求解器的能力。

## 研究目录与迁移判断

每行前一个链接进入含摘要、作者和 PDF 的站内页，后一个为 DOI。第三列是面向 EONSim 的判断，未经本次验证的方案均待开发。

| 主题 | DOI | 摘要要点与接入前的检查 |
|---|---|---|
| [三维超弹性与 PINN](https://www.vemhub.com/1411.html) | [10.1016/j.cma.2026.119350](https://doi.org/10.1016/j.cma.2026.119350) | GNN 编码多面体拓扑，VEM 形成物理约束，PINN 配合迁移学习。先保留能计算真实残量的基线，再比较未训练载荷和材料参数。 |
| [二维热力接触](https://www.vemhub.com/1403.html) | [10.1002/nme.70424](https://doi.org/10.1002/nme.70424) | 高阶梯度投影、节点到线段的非匹配接触和交错求解。温度方程还须有接触热阻或传热定律，验收需看两侧热平衡和法向间隙。 |
| [一阶第三介质接触](https://www.vemhub.com/1324.html) | [10.1016/j.cma.2026.119211](https://doi.org/10.1016/j.cma.2026.119211) | 以辅助介质的本构响应处理有限变形自接触。要分别验证正则化、介质畸变及本体反力，尤其是软体驱动器。 |
| [无散投影接触](https://www.vemhub.com/1309.html) | [10.1016/j.finel.2026.104586](https://doi.org/10.1016/j.finel.2026.104586) | 在无散空间投影，处理无摩擦接触和接触致裂。先检查离散秩及接触互补条件，再接相场和局部加密。 |
| [三维第三介质与气动加载](https://www.vemhub.com/1291.html) | [10.1016/j.jmps.2026.106617](https://doi.org/10.1016/j.jmps.2026.106617) | 摘要在有限元框架中推导高阶正则化的线性化。可作为压力及吸力载荷切线参考，不能据此认定一阶 VEM 支持该模型。 |
| [自适应 VEM 与 MFSE](https://www.vemhub.com/1276.html) | [10.1002/nme.70246](https://doi.org/10.1002/nme.70246) | 以密度梯度驱动细化，设计变量与分析网格分离，周期单胞用能量均匀化。需复核体积权重及有效刚度灵敏度。 |
| [二维第三介质与无稳定项 VEM](https://www.vemhub.com/1243.html) | [10.1016/j.cma.2025.118611](https://doi.org/10.1016/j.cma.2025.118611) | 高阶投影参与第三介质正则化和切线。与一阶方案分开做内力差分和大压缩算例。 |
| [压电耦合](https://www.vemhub.com/1188.html) | [10.1002/nme.70191](https://doi.org/10.1002/nme.70191) | 由总能量导出机械与电势耦合，二维接触使用罚法。先检查电势基准、交叉导数和介电块的符号。 |
| [三维二阶 serendipity 超弹性](https://www.vemhub.com/1158.html) | [10.1016/j.cma.2025.118432](https://doi.org/10.1016/j.cma.2025.118432) | 消减额外体矩和面矩自由度，并讨论混合 FEM/VEM。验证二次场再现、公共面迹与动力学质量矩阵。 |
| [自适应相场断裂](https://www.vemhub.com/1085.html) | [10.1007/s00466-025-02665-7](https://doi.org/10.1007/s00466-025-02665-7) | 多边形可把加密形成的悬点纳入粗边环序。此处要求相邻单元显式共享分段。后续需检查细化前后的裂纹能与不可逆历史。 |
| [时空弹性动力学](https://www.vemhub.com/882.html) | [10.1016/j.cma.2024.117683](https://doi.org/10.1016/j.cma.2024.117683) | 从 Hamilton 原理得到空间 VEM 与时间迎风有限元的张量积，用 Kronecker 积构造矩阵。需核对时间端点与动量，另做时间步收敛。 |
| [三维高阶线性和非线性弹性](https://www.vemhub.com/759.html) | [10.1016/j.cma.2024.117258](https://doi.org/10.1016/j.cma.2024.117258) | 研究高阶投影及稳定化尺度。三维多面体先测面方向、体积、刚体模态、线性及二次场。 |
| [有限应变无稳定项离散](https://www.vemhub.com/200.html) | [10.1016/j.cma.2023.116555](https://doi.org/10.1016/j.cma.2023.116555) | 修改虚拟空间以计算更高阶的梯度 L² 投影。有限转动客观性与刚度秩应分别验证。 |
| [二维弹塑性](https://www.vemhub.com/128.html) | [10.1002/nme.7490](https://doi.org/10.1002/nme.7490) | 一、二阶无稳定项格式和带硬化的 J₂ 径向返回。需要试算与已提交状态隔离、循环卸载及一致切线检查。 |
| [三维线弹性无稳定项离散](https://www.vemhub.com/90.html) | [10.1016/j.cma.2024.116826](https://doi.org/10.1016/j.cma.2024.116826) | 用特征值分析研究多项式阶次与顶点数的关系。对畸变网格须逐类复核六个刚体模态以外的最小特征值。 |
| [三维超弹性无稳定项离散](https://www.vemhub.com/167.html) | [10.1007/s00466-024-02501-4](https://doi.org/10.1007/s00466-024-02501-4) | 一阶未知量配高阶梯度投影。待三维几何、非线性残量与正变形雅可比检查具备后再比较。 |

## 工具、展示和团队

[工具页](https://www.vemhub.com/tools)列出 [VEM_Studio](https://www.vemhub.com/1353.html)，支持二维笛卡尔网格、自定边界及泊松和力学求解。[CreateGrid](https://www.vemhub.com/1351.html) 提供[在线网格绘制与导出](https://draw.vemhub.com/)。未安装二进制工具，未验证其导出格式与本项目的兼容性。

[展示页](https://www.vemhub.com/gallery)提供 3 个时间序列和 7 个静态 VTK 项目。没有边界条件、单位及数值误差时，展示不能作为回归基准。

| 时间序列 | 静态结果 |
|---|---|
| [twist](https://vtk.vemhub.com/timeseries?interval=80&project=twist&project_count=9) · [ikun](https://vtk.vemhub.com/timeseries?interval=80&project=ikun&project_count=9) · [ikun2](https://vtk.vemhub.com/timeseries?interval=80&project=ikun2&project_count=9) | [crack](https://vtk.vemhub.com/vtkview?url=datasets/AStatic/crack.vtksz) · [pipe](https://vtk.vemhub.com/vtkview?url=datasets/AStatic/pipe.vtksz) · [steev](https://vtk.vemhub.com/vtkview?url=datasets/AStatic/steev.vtksz) · [plate](https://vtk.vemhub.com/vtkview?url=datasets/NewStatic/plate.vtksz) · [punch](https://vtk.vemhub.com/vtkview?url=datasets/NewStatic/punch.vtksz) · [rabbit](https://vtk.vemhub.com/vtkview?url=datasets/NewStatic/rabbit.vtksz) · [rabbit_slice](https://vtk.vemhub.com/vtkview?url=datasets/NewStatic/rabbit1.vtksz) |

[人员页](https://www.vemhub.com/people)列出作者 Bing-Bing Xu 和 Peter Wriggers，以及合作者 Jian Meng 和 Zhen-Kun Cao。[联系页](https://www.vemhub.com/contact)说明论文、源代码与合作的联系渠道。未对外联络。

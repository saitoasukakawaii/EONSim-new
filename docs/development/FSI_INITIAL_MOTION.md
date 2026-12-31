# Womersley 速度与运动壁面初态

适用于参考构型已受载、入口流量周期已知的匹配 Tet4 双域。沿用 [1D 初场](FSI_INITIALIZATION_1D.md)及 [WK3 周期初压](FSI_PERIODIC_RCR.md)。新增的初场文件通过 -fsi_initial_motion input/motion.dat 启用。省略该参数仍按静止界面校验。需要 svfsi_time_integration 和 generalized-alpha，禁止与非匹配映射或灵敏度观察器混用。

## 准备

在 scripts 位于 PYTHONPATH 的环境中运行。Python 端需要 NumPy、SciPy 及现有 fsi_1d 依赖。使用与求解器同一套 SI 坐标和三角面方向。离线模块 fsi_1d.centerline.extract 生成有根树路径，适用单连通树形流腔，需要检查真实分叉、短段和截面质量。不得用树模型自动省略真实破口环路。

~~~sh
python -m fsi_1d.motion CASE CASE/tuning/final/out
python tests/test_fsi_motion.py
~~~

CASE 目录内使用 case.json、seed.json、network_geometry.json、fluid.npz、solid.npz 和已存在的 input 目录。两套 npz 中 x 为节点坐标，t 为零基 Tet4，f 加数字标签为外向三角面。network_geometry.json 每段包括 label、xyz、length、radius、可选 effective_radius 和末端 tag。末端以外 tag 为 null。当前映射按沿弧长等间隔的中心线站点处理，所有 solid_constraints 对应整环三方向固定。波形目录包含最后一个周期按均匀端点采样的 P、Q、A 和 Pface、Qface、Aface 三列文件，三列为时刻、轴向位置和 SI 数值。起始相位必须落在保存的端点上。脚本读取 seed.json 的 phase_s、tags、Q0_m3_s 和 P0_Pa。

若固定所有出口节点引起局部约束不相容，用 --outlet-flux-only 保留每支通量并允许内部投影调整出口局部剖面。两个选项均固定入口和运动壁面。使用前核对输出 motion.json 的收支和投影残差。静止壁面的旧审计不能替代此项检查。

## 模型与文件

使用 24 阶复数谐波、缩放 Bessel 函数和等效圆截面求轴向速度。未解析的流量尾项由稳态抛物线分量补齐。入口在整个计算中保持给定抛物线流量边界，出口波形仅用于构建初值。运动壁面由截面半径 sqrt(A/π) 的前 20 阶谐波求一次与二次时间导数。固定端部附近衰减，按实际壁面面积向量作总通量校正。对壁厚方向和 ALE 内部平滑延拓。需单独提供与受载参考态相符的应力及惯性平衡，运动文件本身不计算预应力。

motion.dat 每个合并后的唯一坐标一行，依次为 x y z、三分量速度、三分量加速度。界面上两域使用同一条记录并校验流体无滑移。固体与 ALE 位移从零开始，保留物理速度、加速度和界面流体速度变化率。流体内部加速度沿用原初值。重新启动时保持初场路径与内容相同，检查点签名包含运动数据，恢复后的状态优先。

## 验证范围

2026-12-28 的测试使用服务器原预应力版本、周期修正及本模块，输出窗口按最后一个周期设置。投影使用已验证的 MKL PARDISO 适配。工作区默认投影器仍使用 PyAMG。五项解析测试和四套 128 核、两步动力学试跑通过。试跑没有覆盖整个周期或所有求解器后端。

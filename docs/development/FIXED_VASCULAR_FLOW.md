# 固定壁血流与弹性壁 FSI 对照

三维独立流体使用 `fluid.mode=transient` 和 `fluid.coupling=monolithic`。下面的参数用于单位立方体数值验证。入口位于 x=0，出口位于 x=1，四个侧面为静止壁。可用 `python cases/poisson/generate_mesh.py --help` 查看网格生成选项。

```yaml
mesh: cube.msh
output: vascular.vtu
time: {scheme: bdf2}
fluid:
  mode: transient
  coupling: monolithic
  density: 1
  viscosity: 0.1
  dt: 0.025
  steps: 4
  stabilization_model: svfsi_vms
  backflow_stabilization: 0.3
  backflow_on_rcr: true
  boundaries:
    - tag: 1
      type: flow_rate
      flow_rate:
        axis: 0
        lower: [0, 0, 0]
        upper: [0, 1, 1]
        mean: 0.01
        amplitude: 0.002
        period: 0.4
    - {tag: 2, type: rcr, proximal_resistance: 2, distal_resistance: 4, compliance: 0.5, distal_pressure: 0.01, initial_capacitor_pressure: 0.02}
    - {tag: 3, type: velocity, value: [0, 0, 0]}
    - {tag: 4, type: velocity, value: [0, 0, 0]}
    - {tag: 5, type: velocity, value: [0, 0, 0]}
    - {tag: 6, type: velocity, value: [0, 0, 0]}
```

## 参数对应

- 将 FSI 的 `inlet.flow_rate` 原样放入入口边界的 `flow_rate`。正值向内，诊断通量向外为正。圆形入口使用 `profile: circle`、`center`、`radius` 和 `direction`。周期采样表 `samples` 替代 mean 和 amplitude。可在入口边界添加 `ramp_time` 使用五次启动函数。
- `fluid.initial_field_file` 采用与 FSI 相同的八列 x、y、z、u、v、w、p、入口形状权重，按坐标精确匹配。每个流体节点一行。指定文件后使用末列代替解析入口剖面，再按面通量归一化。
- 每个固定 RCR 口各写一项 `type: rcr`，支持 `distal_pressure_time`。默认 `rcr_integration: stage`。广义 α 下启用 `svfsi_time_integration: true` 可从首步使用 α 积分。此时常远端压力还可选择 `endpoint_linear`，要求每一步都有有效 α 历史，不能跨重置历史的事件。
- `regular_tet`、`svfsi_vms` 和回流稳定化使用 Tet4 的零网格运动 ALE 残量与速度压力切线。仅 `regular_tet` 可选 `svfsi_grad_div: true`。默认 volume 保留原有流体核。回流项作用于全分量压力面，RCR 面需显式开启 `backflow_on_rcr`。
- 每个端口用同一个 RCR 时间离散关系消去压力。若 b 是法向面积权重，端口残量为 b(P₀+Z bᵀu)，速度切线为 Zbbᵀ。每次装配共同规约各口流量。标准 AIJ 显式存储端口子块，单口存储量随非零迹自由度数平方增长。RCR 暂不接受显式 COO 或 AIJ 槽位写入。大截面应先评估内存。
- `-fluid_boundary_history` 输出逐步流量、端点电容压力和出口压力。面积平均流体压力与模型压力含义不同。重启需保持分区及物理参数一致。

## 检查方法

```bash
ctest --test-dir build/release -R '^(fixed_ale_flow|vascular_fluid|fluid_pressure_time|fluid_element_jacobian)$' --output-on-failure
```

单元测试比较标准核和固定 ALE 的残量与切线，再检查四种稳定化组合的全部切线列。整算例测试比较 1、2 进程和重启末场，检查入口流量、BE 电容平衡及修改顺应性后的拒绝重启。两项测试的适用范围不包含真实主动脉的网格收敛或 LES 精度验证。

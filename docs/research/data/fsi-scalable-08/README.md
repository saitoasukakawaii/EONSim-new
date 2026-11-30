# FSI-SCALABLE-08 证据索引

工作区保留逐秩原件、构建命令、依赖文件和节点记账。脚本提交、源树和入口内容以 [Git 原始 blob 的 SHA256 清单](script-identities.json)核对。这里列出各算例实际绑定的输入、构建和输出。[阶段报告](../../../development/FSI_SCALABLE_08.md)

| 作业或入口 | 身份与范围 |
|---|---|
| [678 原实现逐秩记录](678-profile-original.json) | 夹具 `72960d1`，生产源同 #87。2 秩末秩开启；rank 1 返回 98，rank 0 没有返回标记，两个被测进程最终均为 −9。 |
| [画像回归脚本](profile_switch.py) | 原实现有界复现与修复后 2/4 秩混合、统一开关以及两种写盘故障。 |
| [双臂 C20 实验清单](c20-repeat.json) | SHA256 `c241e556dfc6dc408788a1f7b03726f1236ee70707b35403b627ab6fb1ef0eeb`。651 原构建、654 独立 LU、658/659 先导和 677 正式入口。 |
| [冻结原式门槛](frozen_gate.py) | `72b6d39` 的分析入口可读取 `92999f8` 编译和采集的重放。分别指定实际 solver 及 build receipt。 |
| [结构事件](solid_events.py) | 逐 rank 核对提取/更新/setup/apply，保留零次同图更新的真实含义。 |
| [FS4 固定重启长度的预算诊断](fs4_budget.py) | 640 的原库二进制，32 份同方程捕获，唯一改动为最大重启周期 20→24。 |

| 终态索引 | 可核记录 |
|---|---|
| [679 双臂全部八窗](679-c20-summary.json) | 独立核对五个相位、11 场、逐窗时间和峰值。原始 tar SHA256 `7c334937285d01819fb4b8946757f4bd186bb223628ba0d05da5989fff267dd7`。 |
| [680 延长预算端点](680-fs4-endpoint.json) | 32 份返回按 639 原始 owner 重新加和。680 原包 `c49e03d59af3785b07d92ef83aa7b61e2a9a6e9b66d23bfc6a56758243352401`，639 raw 包 `727288cd07ebccafba8dee1a07d15cd21d4e86ac064dba9d0908375cb10b1ade`。 |
| [681 MPI 全秩与小代数分项](681-mpi-results.json) | 12 个 MPI 夹具通过，小代数 1/2/4 秩各退出 1。原始 tar `9458234e26a500b6c5ca39d58d34d63c11ad413cbcb2408becd2f49e8ec1eba3`。 |
| 682 最细层 A、P、六个阶段向量及行语义 | 原包 `7db9553cccda2263ea7880fe32828e5e2ce790e4c5d3c692a65dc125e34f97d6`。仅用于定位 681 的 MUMPS 阳性对照失败。 |
| [683 小代数与 684 B416](683-684-structural-results.json) | 683 两层 1/2/4 秩通过，原包 `45d4d3ab56de6d339a5545f29c5802b6677dc9552dcac24733cce10e522030ca`。684 在 RCR setup 中止，原包 `23dcdb04fcb0d14b56fe3a222266b135abd1812152971a07ed639552e8efb94a`。 |
| [685 MUMPS 首校正与单独 setup 观测](685-B416-mumps-and-setup.json) | 同一 681 库与重放 ELF 的两种角色。MUMPS 完整原式合格，684 旧 ELF 的 setup 子问题在 200 步达到 3.46105e−4，返回 −3。 |
| [686 增量、687 同构建双臂](686-687-frozen-comparison.json) | 原布局 MUMPS 通过。结构 1e−3 的首外层方向子解通过，稍后用尽 200 步，完整外层失败。 |
| [687 离线完整原式与分场](687-rejected-original.json) | 已写 iterate 中 101,085 项均为正无穷。原式 FP64/宽精度各有 101,085 项 NaN。离线原包 `1f659e3f723a3517da2619707ebc148c364e1fe3b2b23bb397995c34715e6a53`。 |
| [688 非法输入校验](688-invalid-rtol.json) | `67f308a` 在配置阶段共同拒绝末秩非法输入，2/4 秩回归通过。原包 `8482add40765165387145d0edba6fe93e6d62519c04bc546d1fb84443086281c`。 |

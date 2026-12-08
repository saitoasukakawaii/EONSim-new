# 通用 FEM 的版本 1 配方

`generate.py` 在一个空目录中生成网格与 `case.json`。JSON 是原生 YAML 解析器可直接读取的子集，避免外部 YAML 工具对科学计数法类型的差异。每份输入显式写入 `schema_version: 1`；旧输入无需补写该键。

| Recipe | 实际内容 |
|---|---|
| `scalar2d_tables` | Tri3/Quad4 相容混合、BDF2、连续源项／反应时间表及自动事件 |
| `stokes_patch` | Tri3 Taylor–Hood P2/P1、hierarchical 速度表示、非零二次速度迹及显式体力 |
| `scalar3d_mixed` | 真实 Hex8+Prism6，相容四边形公共面；线性 manufactured D/N/Robin |
| `hex_q2` | 全 Hex8、等距 Q2、assembled、二次 manufactured 数据和 Robin 迹 |
| `hex_q3_partial` | 全 Hex8、等距 Q3、partial assembly、三次 manufactured 数据和 Robin 迹 |
| `fixed_scalar` | 两个独立 Tet4 域、扩散率 2 和 4、左端标量 1 与右端外通量 3 |
| `fixed_elastic` | 不同弹性模量、零泊松比，左端夹持和右端单位面积牵引力 (3,0,0) |
| `fsi_nonmatching` | 独立 Tet4 域、兼容细分的非匹配 Tri3 界面、固定参考投影和 BE monolithic 运动 |

例如在仓库根目录执行：

```bash
python3 cases/recipes/generate.py scalar3d_mixed --output build/recipe-mixed
build/eonsim -case build/recipe-mixed/case.json -inspect
build/eonsim -case build/recipe-mixed/case.json -prepare build/recipe-mixed/parts -parts 2
mpiexec -n 2 build/eonsim -case build/recipe-mixed/case.json -partition build/recipe-mixed/parts -inspect
mpiexec -n 2 build/eonsim -case build/recipe-mixed/case.json -partition build/recipe-mixed/parts
```

替换 recipe 名称即可生成其他输入。生成器要求新目录，避免覆盖已运行的输入、网格和证据。`-inspect`／`-dry_run` 只完成原生准备并报告计划；最后一个命令才实际求解并写场。

这些是可修改的最小输入示例，默认大小用于局部验证，没有大规模性能承诺。高阶 3D 只支持 Hex8 几何，FSI 参考投影要求几何兼容的细分；把 mesh 路径换成不满足契约的输入会被原生检查拒绝。完整键、报告含义和范围见 [case schema](../../docs/schema/README.md)。

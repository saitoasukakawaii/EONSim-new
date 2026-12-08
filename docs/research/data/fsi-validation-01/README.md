# FSI-VAL-01 数据复核入口

[轨迹交付索引](trajectory/index.json) 是 848 首步、850 至第 4 步、852 至第 20 步以及后续至第 80 步的归档入口。先看 `state`、`missing_steps` 和 `missing_milestones`。只有连续 1–80 步以及 1、4、20、80 四个里程碑全部核对通过时，状态才为 `complete`。

- [逐步证据](trajectory/steps/) 保留 D 盘归档收据、生产 publication、独立逐步签发、原始清单和启动证据。索引列出三条 PETSc 流在 D 盘的 URI、服务器来源、压缩和解压字节数及两种 SHA-256。大文件从索引地址读取。
- [里程碑](trajectory/milestones/) 保留阶段签发和 publication。[阶段交接](trajectory/handoffs/) 记录接收阶段实际消费的前一签发与 publication 指纹。850 主入口用远端实际消费的 `534e299eb3e372eca61c991260db5fe3ffabf5af4a5e06b9d6f69492ac6b30d6`。资格范围材料引用的完整重跑 `b2f1028b75c9694f1915e2514d4502e51643541f1d1b911ed0122af53eadc88f` 单列，逐步签发与同一生产 publication 一一对应。
- [核验工具](trajectory/tools/) 是 Carver 交付的独立阶段核验器、校正和原生场核验器、只读镜像辅助程序、reader 及平台依赖。Windows 可使用 `requirements-windows.txt`，Linux 使用 `requirements-linux.txt`。从任意工作目录用 `python -B verify_stage.py --help` 查看参数。直接复核已有阶段时，从签发原件的 `verifier_cli` 复制参数，替换脚本为本目录副本，并使用新的独立输出目录。离线计算仍需原始流、镜像、分区、官方输入和行映射，路径见该 CLI。

854 实际消费的 [852 正式门槛](trajectory/milestones/020-job-852/phase20-852-gate/independent.json) SHA-256 为 `300d3b129305cbbb779c96e9a346d2b37633f0bce7bc325d49fa2365f9cb6c34`。[协调件](trajectory/milestones/020-job-852/phase20-852-independent/independent.json) 的 SHA-256 为 `110f6fb535ed1fb0efa2d16d811c15c6cef5b05c54f89457b2a008adcf3a2dd2`。两份原件分别保存，门槛保留原始 `../phase20-852-independent/step-*.independent.json` 引用，16 份逐步签发均可沿相对路径读取并验哈希。

工作区内由 `python -B FSI-VAL-01-evidence/assemble_trajectory.py` 更新交付索引。返回 `0` 表示完整，`2` 表示部分交付。新增步会核对原始求解日志、接受步号和时钟、校正记录连续性、每次校正残量限值、生产与独立签发绑定、以及三条流的实际压缩和解压哈希。加 `--rehash` 可强制重读已核过的原件。组装输出期间索引状态为 `checking`。

同级材料可按用途读取。 [默认首步对照](baseline-845.md) · [首步 Newton 取证](newton-first-step/) · [失败运行归档](failed-run-archives/) · [历史 Slurm 收据](historical-slurm.md) · [候选配置](candidate-configuration.json) · [Windows 本地控制](windows-native-lu.md)

轨迹独立签发覆盖实际返回的每次 Newton 线性校正及从原始 SNES 向量复算的停止门槛。官方全域非线性弱式的离线逐单元重装配仍为 `NOT RUN`。


## 从交付源码重建

交付版 [组装脚本](trajectory/tools/assemble_trajectory.py) 的运行命令为

```text
python -B trajectory/tools/assemble_trajectory.py --evidence <现场证据目录> --archive <原件归档根目录>
```

命令从本数据目录执行。脚本依赖 `trajectory/tools/requirements-windows.txt` 或 `requirements-linux.txt` 中的环境。现场证据目录需提供 `848/`、各阶段的 `phase*-*-independent/` 与正式门槛目录、`phase-4-mirror/runs/`、`FSI-VAL-01-independent.zip` 和 `run-receipts/fsi-val01-native-receipts-snapshot-01.zip`。该目录的同级需有 `fsi-val01-independent/docs/research/data/fsi-validation-01/` 的 Carver 工具源码，供与 ZIP 逐字节对照。现场 SSH 镜像助手如有更新，交付保留 ZIP 中的版本并在索引记录现场版本的指纹。

原件归档根目录包含 `<source_sha>/step-*-job-*/` 的收据与三条压缩流，以及 `independent-mirrors/<source_sha>/<job>/` 下按服务器工作目录保留的原始日志和阶段证据。现场文件的原始 URI 与哈希见索引。默认写入 `<现场证据目录>/delivery`，也可通过 `--delivery` 指定含本 README 及同级材料的独立输出树。

[六场比较](field-comparison/README.md) · [冻结 851–853 独立核验](frozen-851-853-independent.json)

[Carver 最终门槛](trajectory/milestones/080-job-854/final-qualification/independent.json) 指定全 80 步主索引的签发。第 2–4 步使用最终门槛引用的完整重跑逐步收据，850 的实际放行记录及 852 接收的签发另有原件。第 61 步的[格式初签 FAIL](trajectory/initial-failures/phase80-854-independent/step-061.independent.json)、[独立裁决](trajectory/adjudications/phase80-854-step61-adjudication/independent.json) 和正式重核均保留。原校验器在 `tools/pre-854/`，正式重核使用交付根工具目录中的 854 版。重核针对独立打印值之间的舍入比较，保留生产残量阈值。

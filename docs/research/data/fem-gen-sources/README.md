# FEM-GEN-14 至 GEN22 的来源与复核

[机器可读来源映射](sources.json) 将每份数值收据关联到实际使用的源码、测试和已记录的二进制 SHA-256。早期开发使用独立 worktree，本地 commit ID、工作区树与 PR 上的集成 commit ID 可能不同。保留每次测量实际的源码身份，可从 PR 中的公开对象恢复相应的生产与测试文件。

| 字段 | 含义 |
|---|---|
| `published_integrations` | 本地集成提交到远端提交的映射；每对提交的完整 tree ID 均已直接核对为相等 |
| `public_trees` | 可从 GitHub 取回的提交及其完整 Git tree，包括 PR #109 的多个不可变集成点和基线提交 |
| `receipts` | 相对于 `docs/research/data` 的收据路径、所用源码／测试快照及留存的二进制散列。首轮非匹配数值测试的可执行文件未保留散列，值为 `null` |
| `snapshots` | 原提交、完整 tree、构建或测试职责、最近的公开基线、所列目录的文件数及清单 SHA-256 |
| `changes` | 与该基线的逐文件差异。`null` 表示删除；其余值采用 `mode:Git-blob-ID`。未列出的文件沿用基线 |
| `reviewed_file_blobs` | 与该阶段有关的模型、核、案例和验证器的 Git blob，便于逐文件比对。完整的构建输入和测试清单由基线与 `changes` 共同确定 |
| `public_blobs`、`patch_blobs` | 差异文件的可获取来源。优先引用公开提交上的同一 blob；其他版本从指定公开文件应用零上下文补丁，或由补丁直接创建新文件 |
| `test_overlay` | GEN14 原始恢复测试脚本比提交版本多一个末尾换行，按原始收据的 SHA-256 追回精确字节。此覆盖只用于对应测试 |

源码范围由 `scope` 给出，包含编译源、头文件、CMake、运行依赖锁、案例、测试、schema 与选测脚本。原始 tree 对应完整历史工作区；恢复出的范围以 `scope_sha256` 核对。命令、MPI 规模、观察量及每项误差保存在各自收据中。编译器、链接器和绝对构建路径可能改变二进制 SHA-256，来源映射可复核实际输入字节。

## 复核所有来源

在含此目录的仓库根目录运行。首先取回 PR 的提交历史，使表中的公开 Git 对象可用。

```sh
git fetch origin refs/pull/109/head
```

以下脚本从公开基线取文件，在临时目录重放补丁，对照每个目标 blob 与全部快照的范围清单。它只读取当前 checkout，保留现有工作文件和索引。

```sh
python3 - <<'PY'
import hashlib
import json
import subprocess
import tempfile
from pathlib import Path

root = Path('docs/research/data/fem-gen-sources').resolve()
m = json.loads((root / 'sources.json').read_text())

def git(*args):
    return subprocess.check_output(['git', *args])

def oid(content):
    header = ('blob %d\0' % len(content)).encode()
    return hashlib.sha1(header + content).hexdigest()

def files(commit):
    result = {}
    for line in git('ls-tree', '-r', commit, '--', *m['scope']).decode().splitlines():
        meta, path = line.split('\t')
        mode, kind, blob = meta.split()
        assert kind == 'blob'
        result[path] = mode + ':' + blob
    return result

for ref, tree in m['public_trees'].items():
    assert git('rev-parse', ref + '^{tree}').decode().strip() == tree

available = set()
for blob, src in m['public_blobs'].items():
    assert oid(git('show', src['commit'] + ':' + src['path'])) == blob
    available.add(blob)

for blob, src in m['patch_blobs'].items():
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / src['path']
        path.parent.mkdir(parents=True, exist_ok=True)
        base = src['base'] + ':' + src['path']
        if subprocess.run(['git', 'cat-file', '-e', base], stderr=subprocess.DEVNULL).returncode == 0:
            path.write_bytes(git('show', base))
        subprocess.run(['git', 'apply', '--no-index', '--unidiff-zero', '--whitespace=nowarn',
                        str(root / src['patch'])], cwd=tmp, check=True)
        assert oid(path.read_bytes()) == blob
        available.add(blob)

for commit, snap in m['snapshots'].items():
    manifest = files(snap['base'])
    for path, entry in snap['changes'].items():
        if entry is None:
            del manifest[path]
        else:
            assert entry.split(':')[1] in available
            manifest[path] = entry
    listing = ''.join(path + '\t' + value + '\n' for path, value in sorted(manifest.items()))
    assert len(manifest) == snap['scoped_files']
    assert hashlib.sha256(listing.encode()).hexdigest() == snap['scope_sha256'], commit
    for path, blob in snap['reviewed_file_blobs'].items():
        assert manifest[path].split(':')[1] == blob, (commit, path)

for receipt, item in m['receipts'].items():
    assert (root.parent / receipt).is_file(), receipt
    assert all(ref in m['snapshots'] for ref in item['snapshots'])
    assert all(blob in available for blob in item.get('test_overlay', {}).values())
print(len(m['snapshots']), 'snapshots and', len(m['receipts']), 'receipt mappings verified')
PY
```

需要重建单一历史算例时，选取相应收据的生产快照，从其 `base` 创建独立 worktree，在所列路径上落实 `changes`。测试驱动与生产构建采用不同快照时，先构建生产可执行文件，再使用该次测试快照的验证器、依赖的辅助脚本和配方。不要用测试快照覆盖刚构建的二进制。

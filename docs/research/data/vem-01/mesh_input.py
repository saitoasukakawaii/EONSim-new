import sys
from scipy.io import loadmat
from pathlib import Path
for path in sorted(Path(sys.argv[1]).glob('*/*.mat')):
    if path.name in ('meshdata32.mat','cook.mat','nonconvex.mat'):continue
    data=loadmat(path)
    print(path.relative_to(path.parents[1]),len(data['node']),len(data['elem']))
    for row in data['node']:
        print(*row)
    for row in data['elem'].ravel():
        print(row.size,*[int(v)-1 for v in row.ravel()])

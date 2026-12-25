"""Black-box constitutive regression using the repository two-domain Tet4 fixture."""
from __future__ import annotations

import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile


def cells(path):
    rows = path.read_text().split('$Elements\n')[1].split('$EndElements')[0].splitlines()[1:]
    return sum(row.split()[1] == '4' for row in rows)


def check(executable, output):
    source = Path(__file__).resolve().parents[1] / 'cases/fsi/domains'
    baseline = json.loads((source / 'case.yaml').read_text())
    baseline['mesh'] = str(source / 'fluid.msh')
    baseline['fsi']['domains']['solid_mesh'] = str(source / 'solid.msh')
    baseline['output'] = 'check.vtu'
    n = cells(source / 'fluid.msh')
    joined = list(range(1 + n, 1 + n + cells(source / 'solid.msh')))

    def run(grouped, invalid=False, **props):
        cfg = json.loads(json.dumps(baseline))
        if grouped:
            cfg['fsi']['young_groups'] = [dict(value=100, cells=joined, **props)]
        else:
            if 'density' in props:
                props['solid_density'] = props.pop('density')
            cfg['fsi'].update(props)
        (output / 'model.yaml').write_text(json.dumps(cfg))
        proc = subprocess.run([executable, '-case', 'model.yaml'], cwd=output, text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=90)
        if invalid:
            assert proc.returncode and 'status=success' not in proc.stdout, props
            return
        assert not proc.returncode and 'status=success' in proc.stdout, proc.stdout[-1600:]
        values = [float(v) for v in re.findall(r'\bposition=([^\s]+)', proc.stdout)]
        assert len(values) == 5 and all(map(math.isfinite, values))
        return values

    base = run(False)
    assert base == run(True)
    for law in ['linear', 'neo_hookean', 'stvk']:
        props = dict(density=1.3, poisson=.36, material=law)
        a = run(True, **props)
        b = run(False, **props)
        assert all(math.isclose(i, j, rel_tol=1e-9, abs_tol=1.e-12) for i, j in zip(a, b))
        print(law, a[-1])
        if law == 'linear':
            reference = a
        else:
            assert abs(a[-1] - reference[-1]) > 1.e-10
    for props in [dict(poisson=-1), dict(poisson=.5), dict(density=0), dict(material='unknown')]:
        run(True, invalid=True, **props)


if __name__ == '__main__':
    binary = Path(sys.argv[1]).resolve(strict=True)
    with tempfile.TemporaryDirectory(dir=binary.parent) as directory:
        check(binary, Path(directory))

"""Exercise the scaling driver without allocating a cluster or a large mesh."""
import contextlib
import csv
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import scale_series as scale


def parts(directory, ranks, cells=336428, packed=False):
    directory.mkdir(parents=True)
    (directory/'manifest.yaml').write_text('version: 1\nranks: %d\nglobal_nodes: 99\nglobal_cells: %d\n'
                                           % (ranks, cells))
    if packed:
        (directory/'partition.h5').write_bytes(b'packed')
    else:
        for i in range(ranks):
            (directory/('rank_%d.h5' % i)).write_bytes(b'part')


def reference(path, ranks, steps):
    path.mkdir(parents=True)
    (path/'sol.csv').write_text('step,time\n'+''.join('%d,%d\n' % (i, i) for i in range(1, steps+1)))
    (path/'sol_pressure_faces.csv').write_text('step,time,tag\n')
    for i in range(ranks):
        for stem in ('sol', 'sol_solid'):
            (path/('%s_rank%d.vtu' % (stem, i))).write_bytes(b'field')


class Scaling(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix='simulation with spaces ')
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.results = self.root/'results'
        self.cache = self.root/'partitions'
        self.inputs = self.root/'inputs'
        (self.inputs/'34').mkdir(parents=True)
        (self.inputs/'34/metric.json').write_text('{}')
        self.profile = self.root/'34-base.opts'
        self.profile.write_text('-nonlinear_true_residual true\n')
        self.calls = []
        self.fail = None
        self.real_run = subprocess.run

    def args(self, *extra, size='34'):
        return scale.arguments([size, sys.executable, '--inputs', str(self.inputs),
                                '--partitions', str(self.cache), '--profile', str(self.profile),
                                '--results', str(self.results), '--launcher', sys.executable, *extra])

    def simulate(self, cmd, **kw):
        self.calls.append(cmd)
        self.assertTrue(kw['check'])
        self.assertEqual(kw['env']['OMP_NUM_THREADS'], '1')
        if '-prepare' in cmd:
            self.assertEqual(Path(cmd[0]), Path(sys.executable).resolve())
            self.assertEqual(cmd[1:3], ['-case', str((self.inputs/'34/metric.json').resolve())])
            self.assertEqual(cmd[3], '-prepare')
            self.assertEqual(cmd[5], '-parts')
            self.assertNotIn('-np', cmd)
            parts(Path(cmd[4]), int(cmd[6]))
            return
        self.assertEqual(Path(cmd[2]), scale.HERE/'series.py')
        ranks = int(cmd[cmd.index('--ranks')+1])
        self.assertEqual(Path(cmd[7]).name, 'parts%d' % ranks)
        if ranks == self.fail:
            raise subprocess.CalledProcessError(1, cmd)
        steps = int(cmd[cmd.index('--steps')+1])
        key = cmd[3]+'-'+cmd[4]
        data = dict(size=cmd[3], ranks=ranks, steps=steps, unused=0, wall_s=128/ranks,
                    placement=cmd[cmd.index('--placement')+1], linear_s=1., assembly_s=.2,
                    ksp=100, peak_rss_gib=2.)
        if '--diagnostic' in cmd:
            suffix, data = '-data.json', {'meta': data}
        else:
            suffix = '-prod.json'
        (self.results/(key+suffix)).write_text(json.dumps(data))
        if '--save-reference' in cmd:
            reference(Path(cmd[cmd.index('--save-reference')+1]), ranks, steps)
        else:
            comparison = dict(candidate_ranks=ranks, steps=steps,
                              ranks=int(cmd[cmd.index('--reference-ranks')+1]))
            (self.results/(key+'.json')).write_text(json.dumps(comparison))

    def test_defaults(self):
        a = self.args()
        self.assertEqual((a.ranks, a.steps, a.reuse), ([64, 16, 32, 128], 20, 12))
        a = self.args(size='257')
        self.assertEqual((a.ranks, a.steps, a.reuse), ([128, 32, 64], 6, 480))
        with contextlib.redirect_stderr(io.StringIO()):
            for opts in [('--steps', '0'), ('--ranks', '32', '32'), ('--name', '../oops'),
                         ('--ranks', '16', '--reference-ranks', '64')]:
                with self.assertRaises(SystemExit):
                    self.args(*opts)

    def test_prepare_reuse_and_compare(self):
        parts(self.inputs/'34/parts64', 64)
        parts(self.cache/'34/parts32', 32, packed=True)
        a = self.args('--ranks', '32', '64', '16', '--placement', 'spread')
        with patch('scale_series.subprocess.run', self.simulate):
            self.assertEqual(scale.run(a), 0)
        first, second, prep, third = self.calls
        self.assertEqual(first[4], 'scale64')
        self.assertEqual(Path(first[7]), self.inputs/'34/parts64')
        self.assertIn('--save-reference', first)
        self.assertIn('--diagnostic', first)
        self.assertEqual(Path(second[7]), self.cache/'34/parts32')
        self.assertEqual(second[-2:], ['--reference-ranks', '64'])
        self.assertEqual(prep[6], '16')
        self.assertEqual(Path(third[7]), self.cache/'34/parts16')
        self.assertIn('spread', third)
        with (self.results/'34-scale-scaling.csv').open(newline='') as f:
            rows = list(csv.DictReader(f))
        self.assertEqual([int(r['ranks']) for r in rows], [16, 32, 64])
        self.assertEqual([float(r['speedup']) for r in rows], [1., 2., 4.])
        self.assertTrue(all(float(r['efficiency']) == 1. for r in rows))
        with self.assertRaises(FileExistsError):
            scale.run(a)

    def test_external_reference_and_launcher(self):
        ref = self.root/'existing'
        reference(ref, 64, 3)
        a = self.args('--production', '--ranks', '16', '--reference', str(ref),
                      '--reference-ranks', '64', '--steps', '3', '--reuse', '48')
        old = os.environ.get('PATH')
        def verify(cmd, **kw):
            if '-prepare' not in cmd:
                self.assertNotIn('--save-reference', cmd)
                self.assertNotIn('--diagnostic', cmd)
                self.assertIn(str(ref), cmd)
                self.assertEqual(cmd[cmd.index('--reuse')+1], '48')
                if os.name == 'posix':
                    self.real_run(['mpirun', '-c', 'import sys;assert sys.argv[1:]==["two words"]',
                                   'two words'], check=True, env=kw['env'])
            self.simulate(cmd, **kw)
        with patch('scale_series.subprocess.run', verify):
            self.assertEqual(scale.run(a), 0)
        self.assertEqual(os.environ.get('PATH'), old)
        for ranks, steps in [(32, 3), (64, 2), (128, 3)]:
            with self.assertRaises(ValueError):
                scale.check_reference(ref, ranks, steps)

    def test_bad_partitions_are_not_overwritten(self):
        directory = self.inputs/'34/parts16'
        parts(directory, 16)
        scale.validate_parts(directory, 16, 336428)
        for ranks, cells in [(32, 336428), (16, 2575978)]:
            with self.assertRaises(ValueError):
                scale.validate_parts(directory, ranks, cells)
        (directory/'rank_2.h5').write_bytes(b'')
        with self.assertRaises(ValueError):
            scale.validate_parts(directory, 16, 336428)
        (directory/'partition.h5').write_bytes(b'packed')
        with patch('scale_series.subprocess.run') as launch, contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(scale.run(self.args('--ranks', '16')), 1)
            launch.assert_not_called()
        self.assertEqual((directory/'partition.h5').read_bytes(), b'packed')

    def test_failure_is_reported_and_never_becomes_reference(self):
        self.fail = 64
        with patch('scale_series.subprocess.run', self.simulate), contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(scale.run(self.args('--ranks', '64', '32')), 1)
        self.assertEqual(len(self.calls), 2)
        self.assertFalse((self.results/'34-scale-scaling.csv').exists())

    def test_one_failed_candidate_does_not_hide_other_trials(self):
        self.fail = 16
        with patch('scale_series.subprocess.run', self.simulate), contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(scale.run(self.args('--ranks', '64', '16', '32')), 1)
        with (self.results/'34-scale-scaling.csv').open(newline='') as f:
            self.assertEqual([r['ranks'] for r in csv.DictReader(f)], ['32', '64'])


if __name__ == '__main__':
    unittest.main()

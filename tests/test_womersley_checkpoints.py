"""Snapshot restart metadata and independent Womersley operator oracles."""
import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))
from study_womersley_checkpoints import checkpoint
from study_rigid_tube import generate, read_mesh, refine, write_mesh


class Restart(unittest.TestCase):
    def test_generation(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            directory = work/'checkpoint'/'generation_123'
            directory.mkdir(parents=True)
            pointer = directory.parent/'current'
            self.assertEqual(checkpoint(work), (None, 0))
            for version, suffix in [(3, ''), (4, ' -1e-18')]:
                header = f'EONSim_checkpoint_v{version} '
                pointer.write_text(header+directory.name)
                manifest = directory/'manifest'
                manifest.write_text(header+'2 3 .125 .0625'+suffix)
                self.assertEqual(checkpoint(work), (directory, 3))
                manifest.write_text(header+'2 3')
                with self.assertRaises(ValueError):
                    checkpoint(work)
                pointer.write_text(header+'..')
                with self.assertRaises(ValueError):
                    checkpoint(work)


@unittest.skipUnless(all(importlib.util.find_spec(n) for n in ('numpy','scipy','h5py')),
                     'Scientific postprocessing environment required')
class Scientific(unittest.TestCase):
    def test_affine_patch_and_mass(self):
        import numpy as np
        from analyze_womersley import Mesh, tetra_rule
        from compare_womersley import interpolation
        nodes, weights = tetra_rule(4)
        np.testing.assert_allclose(nodes.T@(weights[:,None]*nodes),
                                   (np.ones((4,4))+np.eye(4))/20, atol=2e-15, rtol=0)
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            generate(d/'mesh', sectors=6, radial=1, axial=2, radius=1, length=2)
            src = d/'mesh/fluid.msh'
            write_mesh(d/'fine.msh', *refine(*read_mesh(src)))
            a,b = Mesh(src),Mesh(d/'fine.msh')
            ix,w = interpolation(a,b)
            affine = lambda x: x@np.array([.2,-.5,.9])+1.5
            x = affine(a.xyz)
            y = affine(b.xyz)
            np.testing.assert_allclose((x[ix]*w).sum(axis=1),y,atol=1e-12,rtol=0)
            self.assertAlmostEqual(a.squared(x), b.squared(y), places=11)
            self.assertAlmostEqual(a.squared(np.ones_like(x)), 3*3**.5, places=11)
            b.xyz[0,0] = -10.
            with self.assertRaises(ValueError):
                interpolation(a,b)

    def test_rank_clock_and_fields(self):
        import numpy as np
        import h5py
        from analyze_womersley import Study
        with tempfile.TemporaryDirectory() as tmp:
            study = Study.__new__(Study)
            study.definition = {'ranks':1}
            study.mesh = type('Mesh', (), {'ids':[10,11]})
            study.generations = {3:(Path(tmp),3,(.125,.0625))}
            study.signatures = {}
            study.mapping = [(np.array([1,0]),np.ones(2,dtype=bool))]
            path = Path(tmp)/'state_rank0.h5'
            with h5py.File(path,'w') as out:
                out['metadata'] = [3,0,1,2,0,2,1,43,3]
                out['clock'] = [.125,.0625]
                out.attrs['time_correction'] = 1e-18
                out['fluid'] = np.arange(8.)
            np.testing.assert_array_equal(study.state(3)[:,0],[4.,0.])
            with h5py.File(path,'r+') as out:
                out.attrs['time_correction'] = 1.
            with self.assertRaisesRegex(ValueError,'compensation'):
                study.state(3)
            with h5py.File(path,'r+') as out:
                del out.attrs['time_correction']
                out['clock'][0] = .15
            with self.assertRaisesRegex(ValueError,'clock'):
                study.state(3)

    def test_uniform_pressure(self):
        import numpy as np
        from analyze_svfsi_uniform_pressure import analyze
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            data = dict(mode='uniform-pressure import check',files={},svfsi_commit='fixture',
                        meshes=dict(fluid=dict(nodes=4,tetrahedra=1)))
            cfg = dict(time=dict(rho_infinity=.5),fsi=dict(dt=.25,pressure=0.,
                       pressure_time=dict(amplitude=1.,period=1.)))
            (d/'export.json').write_text(json.dumps(data))
            (d/'source-case.json').write_text(json.dumps(cfg))
            (d/'svFSI.inp').write_text('Number of time steps: 2\n')
            (d/'results').mkdir()
            for step in (1,2):
                (d/f'results/result_{step}.vtu').touch()
            def record(p):
                return 4,1,np.eye(4,3),dict(Velocity=np.zeros((4,3)),Pressure=np.full(4,p)),'fixture'
            for value,passed in [(-.75,True),(0.,False)]:
                with patch('analyze_svfsi_uniform_pressure.read',side_effect=[record(1.5),record(value)]):
                    self.assertEqual(analyze(d)['passed'],passed)


if __name__=='__main__':
    unittest.main()

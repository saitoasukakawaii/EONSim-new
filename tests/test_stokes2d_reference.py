"""Closed algebra and polynomial checks of the independent Stokes reference."""
import math
import unittest

from verify_stokes2d import (assemble,cholesky,direct_reference,exact,fixture,inf_sup,
                             jacobi_eigenvalues,lower_solve)


class StokesReferenceTest(unittest.TestCase):
    def test_dense_cholesky_and_symmetric_jacobi_known_spectrum(self):
        matrix=[[4.,2.],[2.,3.]];lower=cholesky(matrix)
        self.assertEqual(lower[0],[2.,0.]);self.assertAlmostEqual(lower[1][0],1.)
        self.assertAlmostEqual(lower[1][1],math.sqrt(2.))
        self.assertEqual(lower_solve([[2.,0.],[1.,2.]],[6.,7.]),[3.,2.])
        values=jacobi_eigenvalues([[2.,-1.,0.],[-1.,2.,-1.],[0.,-1.,2.]])
        for actual,target in zip(values,(2-math.sqrt(2),2.,2+math.sqrt(2))):
            self.assertAlmostEqual(actual,target,delta=2e-13)

    def test_exact_patch_incompressibility_and_strong_force(self):
        for x,y in ((0.,0.),(.2,.7),(1.,1.)):
            u,gradient,p,force=exact('patch',x,y)
            self.assertEqual(gradient[0][0]+gradient[1][1],0.)
            self.assertEqual(force,(-1.,4.))
            self.assertAlmostEqual(p,x+2*y-1.5)
            self.assertEqual(u,(1+x*x+2*x*y,2-2*x*y-y*y))

    def test_trigonometric_mms_derivatives_and_nonzero_trace(self):
        x,y=.31,.27;h=2e-5;target=exact('trigonometric',x,y)
        self.assertAlmostEqual(target[1][0][0]+target[1][1][1],0.,delta=2e-15)
        for axis in range(2):
            plus=exact('trigonometric',x+(h if axis==0 else 0),y+(h if axis==1 else 0))
            minus=exact('trigonometric',x-(h if axis==0 else 0),y-(h if axis==1 else 0))
            for component in range(2):
                derivative=(plus[0][component]-minus[0][component])/(2*h)
                self.assertAlmostEqual(derivative,target[1][component][axis],delta=5e-8)
        for x,y in ((0.,.3),(1.,.3),(.2,0.),(.2,1.)):
            for actual,expected in zip(exact('trigonometric',x,y)[0],(1.,2.)):
                self.assertAlmostEqual(actual,expected,delta=2e-15)
        # The force is checked by differentiating the analytical gradient,
        # independently of the Laplacian simplification in exact().
        for component in range(2):
            laplacian=0.
            for axis in range(2):
                plus=exact('trigonometric',.31+(h if axis==0 else 0),.27+(h if axis==1 else 0))
                minus=exact('trigonometric',.31-(h if axis==0 else 0),.27-(h if axis==1 else 0))
                laplacian+=(plus[1][component][axis]-minus[1][component][axis])/(2*h)
            plus=exact('trigonometric',.31+(h if component==0 else 0),.27+(h if component==1 else 0))
            minus=exact('trigonometric',.31-(h if component==0 else 0),.27-(h if component==1 else 0))
            pressure_gradient=(plus[2]-minus[2])/(2*h)
            self.assertAlmostEqual(-laplacian+pressure_gradient,target[3][component],delta=7e-7)

    def test_constrained_dense_nodal_patch_exact_field(self):
        data=fixture(2);field,raw=direct_reference(data)
        for key,actual in field.items():
            target=exact('patch',*data['points'][key][:2])
            for value,wanted in zip(actual,(*target[0],target[2])):
                self.assertAlmostEqual(value,wanted,delta=8e-13)
            self.assertEqual(raw[key],actual[:2])

    def test_hierarchical_patch_has_distinct_coefficients_and_identical_field(self):
        data=fixture(2);nodal,_=direct_reference(data);hierarchical,raw=direct_reference(data,'hierarchical')
        for key,actual in hierarchical.items():
            for value,wanted in zip(actual,nodal[key]):self.assertAlmostEqual(value,wanted,delta=8e-13)
            if key[0]!=key[1]:
                expected=[actual[c]-.5*sum(hierarchical[(v,v)][c] for v in key) for c in range(2)]
                for value,wanted in zip(raw[key],expected):self.assertAlmostEqual(value,wanted,delta=2e-15)
        self.assertGreater(max(abs(raw[key][0]-hierarchical[key][0]) for key in raw),1.)

    def test_pressure_mass_exact_area_and_weak_constant_nullspace(self):
        system=assemble(fixture(2))
        self.assertAlmostEqual(sum(system['mean']),1.,delta=2e-14)
        self.assertAlmostEqual(sum(sum(row) for row in system['mass']),1.,delta=2e-14)
        for column in system['free']:
            self.assertAlmostEqual(sum(row[column] for row in system['b']),0.,delta=3e-15)

    def test_inf_sup_detects_extra_p1_pressure_modes(self):
        good=inf_sup(fixture(2));equivalent=inf_sup(fixture(2),'hierarchical')
        bad=inf_sup(fixture(2,1),require_stable=False)
        self.assertEqual(good['zero_modes'],1)
        self.assertGreater(good['beta'],.05)
        self.assertAlmostEqual(good['beta'],equivalent['beta'],delta=2e-12)
        self.assertGreater(bad['zero_modes'],1)


if __name__=='__main__': unittest.main()

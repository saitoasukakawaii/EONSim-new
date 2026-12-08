import copy
import math
from pathlib import Path
import tempfile
import unittest

import verify_scalar_hex as oracle


class ScalarHexReference(unittest.TestCase):
    def test_nodal_partition_and_derivatives(self):
        for p in (2,3):
            for i in range(p+1):
                values,_=oracle.basis_1d(p,i/p)
                self.assertLess(max(abs(value-float(j==i)) for j,value in enumerate(values)),1e-14)
            for x in (.031,.27,.53,.91):
                values,derivatives=oracle.basis_1d(p,x)
                self.assertAlmostEqual(sum(values),1.,places=13);self.assertAlmostEqual(sum(derivatives),0.,places=13)
                for k in range(p+1):
                    self.assertAlmostEqual(sum(value*(i/p)**k for i,value in enumerate(values)),x**k,places=13)
                    self.assertAlmostEqual(sum(value*(i/p)**k for i,value in enumerate(derivatives)),k*x**(k-1) if k else 0.,places=12)

    def test_gl5_moments(self):
        for k in range(10):
            self.assertAlmostEqual(sum(weight*x**k for x,weight in oracle.G5),1/(k+1),places=14)
        for p in (2,3):
            self.assertAlmostEqual(sum(row[3] for row in oracle.reference_quadrature(p)),1.,places=14)

    def test_distinct_high_order_dimension(self):
        self.assertEqual(len(oracle.logical_nodes(2,(2,1,1))),45)
        self.assertEqual(len(oracle.logical_nodes(3,(2,1,1))),112)
        self.assertEqual(len(oracle.reference_quadrature(3)[0][1]),64)

    def test_dense_mixed_reference_and_robin_sensitivity(self):
        config=oracle.input_data(2,'assembled','mixed')
        baseline,diagnostics=oracle.dense_reference(2,(2,1,1),config)
        changed=copy.deepcopy(config);changed['boundaries'][2]['coefficient']*=3
        alternative,_=oracle.dense_reference(2,(2,1,1),changed)
        self.assertLess(diagnostics['residual'],1e-11);self.assertAlmostEqual(diagnostics['volume'],1.,places=12)
        self.assertGreater(oracle.gap(baseline,alternative),.01)
        self.assertGreater(max(baseline.values())-min(baseline.values()),.1)

    def test_neumann_reference_and_physical_mean(self):
        for p,kind,mean in ((2,'quadratic',5.),(3,'cubic',4.75)):
            config=oracle.input_data(p,'assembled','neumann',kind)
            values,diagnostics=oracle.dense_reference(p,(1,1,1),config)
            error=max(abs(value-oracle.exact(kind,oracle.physical_node(key,p,(1,1,1)))[0]+mean) for key,value in values.items())
            self.assertLess(error,2e-11);self.assertLess(abs(diagnostics['integral']),1e-12)

    def test_warped_polynomial_value_gradient(self):
        for p,kind in ((2,'quadratic'),(3,'cubic')):
            shape=(2,1,1);values={key:oracle.exact(kind,oracle.physical_node(key,p,shape,True))[0] for key in oracle.logical_nodes(p,shape)}
            errors=oracle.independent_errors(values,p,shape,kind,True)
            self.assertLess(max(errors[name] for name in ('l2','h1','nodal_max_abs')),1e-12)
            self.assertGreater(errors['volume'],1.)

    def test_lower_degree_negative_control(self):
        shape=(1,1,1);values={key:oracle.exact('cubic',oracle.physical_node(key,2,shape))[0] for key in oracle.logical_nodes(2,shape)}
        errors=oracle.independent_errors(values,2,shape,'cubic')
        self.assertGreater(errors['l2'],.04);self.assertGreater(errors['h1'],.3)

    def test_rotated_mesh_preserves_imported_integer_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'mesh.msh';receipt=oracle.write_mesh(path,(2,1,1),True)
            self.assertEqual(receipt['cells'],2);self.assertEqual(receipt['faces'],10);self.assertEqual(receipt['vertices'],12)
            self.assertIn(str(oracle.CELL_BASE+11)+' 5 2 11 11',path.read_text())
            self.assertGreater(oracle.CELL_BASE,2**53)


if __name__=='__main__':unittest.main()

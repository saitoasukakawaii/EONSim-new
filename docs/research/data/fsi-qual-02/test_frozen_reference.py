"""Manufactured B416-layout streams. All values and expected actions are synthetic."""
from pathlib import Path
import json
import struct
import subprocess
import sys
import tempfile
import unittest

import numpy as np

from frozen_reference import replay


def write(f, dtype, *arrays):
    for a in arrays:
        f.write(np.asarray(a, dtype=dtype).tobytes())


class Fixture:
    def __init__(self, folder, equation):
        self.folder = folder
        self.mesh = equation == "MS"
        self.d = d = 3 if self.mesh else 4
        g = 19565
        diagonals = np.array([4., 16., 64., 1.])[:d]
        self.block = np.zeros((g,d,d))
        self.w = 1/(np.sqrt(diagonals)[None,:]*(1+np.arange(g)[:,None]%2))
        for c in range(d):
            self.block[:,c,c] = 1/self.w[:,c]**2
        self.block[:,0,1], self.block[:,1,0] = .5, -.25
        self.w[1,0] = self.w[0,-1] = 0.
        self.x = np.ones((g,d))
        self.x[self.w == 0] = 0.
        # One non-diagonal node pair and one signed shared port.
        self.edge = np.zeros((d,d))
        self.edge[0,1], self.edge[1,0] = .25, -.5
        self.port = np.zeros_like(self.x)
        self.port[[0,2],1] = [1.5, -.5]
        self.rho = 0. if self.mesh else 2.
        self.b = np.einsum("eij,ej->ei", self.block, self.x)
        self.b[0] += self.edge @ self.x[2]
        self.b[2] += self.edge.T @ self.x[0]
        self.b += self.rho * self.port * np.sum(self.port*self.x)
        self.initial = float(np.linalg.norm(self.b*self.w))
        self.rank_ids = [np.r_[0, ids] for ids in np.array_split(np.arange(1,g),32)]

    def stem(self, rank):
        return self.folder / (("ms-1-" if self.mesh else "fs4-")+f"{rank:03}")

    def mapping(self, rank):
        n = len(self.rank_ids[rank])
        return np.arange(n) if rank == 31 else np.roll(np.arange(n),1)

    def capture(self, legacy=False):
        for rank, ids in enumerate(self.rank_ids):
            stem, n, d = self.stem(rank), len(ids), self.d
            perm = self.mapping(rank)
            inverse = np.argsort(perm)
            app_row = np.arange(n)
            col = np.arange(n)
            blocks = self.block[ids].copy()
            blocks[0] /= 32
            if rank == 0:
                app_row = np.r_[app_row,0,2]
                col = np.r_[col,2,0]
                blocks = np.concatenate((blocks, [self.edge,self.edge.T]))
            order = np.argsort(app_row,kind="stable")
            app_row, col, blocks = app_row[order], col[order], blocks[order]
            ptr = np.r_[0,np.cumsum(np.bincount(app_row,minlength=n))]
            with stem.with_suffix(".raw").open("wb") as f:
                write(f,"<i4",[n,len(self.x),len(col),n-(rank!=31),d])
                if not self.mesh:
                    write(f,"<i4",1)
                write(f,"<i4",ids+1,perm+1,ptr+1,col+1)
                if self.mesh:
                    write(f,"<f8",self.w[ids]!=0)
                else:
                    write(f,"<i4",1)
                    write(f,"<f8",self.rho)
                write(f,"<f8",self.b[ids],blocks)
            if self.mesh and not legacy:
                stem.with_suffix(".controls").write_bytes(struct.pack("<3i2d",798,709,2000,1e-10,1e-23))
            with stem.with_suffix(".returned").open("wb") as f:
                if self.mesh:
                    fmt = "<i2d" if legacy else "<2i2d"
                    fields = (2,self.initial,0.) if legacy else (2,1,self.initial,0.)
                    f.write(struct.pack(fmt,*fields))
                else:
                    f.write(struct.pack("<2i3d",2,1,self.initial,0.,float("-inf")))
                write(f,"<f8",self.x[ids])
                if self.mesh:
                    write(f,"<f8",blocks)
            if self.mesh:
                continue
            w = self.w[ids]
            diag = np.flatnonzero(app_row == col)[inverse]
            rows = np.flatnonzero(np.any(self.port[ids] != 0,axis=1))
            with stem.with_suffix(".scaled").open("wb") as f:
                f.write(struct.pack("<5i2d",int(rank==31),0,701,20,850,.001,1e-23))
                ranges = np.column_stack((ptr[:-1]+1,ptr[1:]))[inverse]
                write(f,"<i4",perm+1,ranges,perm[col]+1,diag+1)
                write(f,"<f8",(w[app_row,:,None]*blocks)*w[col,None,:],(self.b[ids]*w)[inverse],w[inverse])
                f.write(struct.pack("<7idi",1,1,1,1,len(rows),3,1,self.rho,1))
                write(f,"<i4",perm[rows]+1)
                write(f,"<f8",self.port[ids[rows],:3],(self.port[ids]*w)[rows,:3])
        return self

    def iterate(self, rank, suffix=".iterate"):
        ids, perm = self.rank_ids[rank], self.mapping(rank)
        w = self.w[ids]
        z = np.divide(self.x[ids],w,out=np.zeros_like(w),where=w!=0)
        with self.stem(rank).with_suffix(suffix).open("wb") as f:
            write(f,"<f8",z[np.argsort(perm)])
            if suffix == ".action":
                write(f,"<f8",np.zeros_like(z))

    def report(self):
        return replay(self.folder, "MS" if self.mesh else "FS", 1 if self.mesh else 4)

    def cli_result(self):
        command = [sys.executable, str(Path(__file__).with_name("frozen_reference.py")),
                   str(self.folder), "MS" if self.mesh else "FS", "1" if self.mesh else "4"]
        process = subprocess.run(command, capture_output=True, text=True)
        return process.returncode, json.loads(process.stdout)["status"]


def overwrite(path, offset, fmt, *values):
    with path.open("r+b") as f:
        f.seek(offset)
        f.write(struct.pack(fmt,*values))


class FrozenReturns(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.folder = Path(self.temp.name)

    def test_mesh_success_and_constraint_location(self):
        case = Fixture(self.folder,"MS").capture()
        r = case.report()
        self.assertEqual(r["status"],"PASS")
        self.assertEqual(case.cli_result(),(0,"PASS"))
        self.assertEqual(r["native_return"]["success"],True)
        self.assertLess(r["reference_residual"],1e-12)
        # Only a ghost of the fixed component is corrupted.
        overwrite(case.stem(0).with_suffix(".returned"),24+8*(case.d-1),"<d",7.)
        r = case.report()
        self.assertEqual(r["explicit_gate"]["residual"],0.)
        self.assertEqual(r["status"],"FAIL")
        self.assertEqual(r["fixed_return"],dict(max_abs=7., passed=False,
                         location=dict(rank=0,global_node=1,component=3,is_owner=False,value=7.)))
        self.assertEqual(case.cli_result(),(1,"FAIL"))

    def test_legacy_mesh_returns_incomplete(self):
        case = Fixture(self.folder,"MS").capture(legacy=True)
        r = case.report()
        self.assertEqual(r["native_gate"]["success_evidence"],"absent")
        self.assertIsNone(r["native_return"]["success"])
        self.assertEqual(r["status"],"INCOMPLETE")
        self.assertEqual(case.cli_result(),(2,"INCOMPLETE"))
        overwrite(case.stem(31).with_suffix(".returned"),20+8,"<d",1.125)
        r = case.report()
        self.assertEqual(r["status"],"FAIL")
        self.assertGreater(r["native_owner_residual"],r["explicit_gate"]["limit"])

    def test_fs_both_gates_and_two_iterate_formats(self):
        case = Fixture(self.folder,"FS").capture()
        r = case.report()
        self.assertEqual(r["status"],"PASS")
        self.assertLess(r["reference_residual"],1e-12)
        self.assertEqual(r["explicit_gate"]["residual"],0.)
        self.assertEqual(r["explicit_gate"]["rhs_norm"],case.initial)
        for suffix in (".action",".iterate"):
            for rank in range(32):
                case.iterate(rank,suffix)
            self.assertEqual(case.report()["scaled_iterate_source"],suffix)
        # A failed native return with an exact explicit solution.
        for rank in range(32):
            overwrite(case.stem(rank).with_suffix(".returned"),4,"<i",0)
        r = case.report()
        self.assertEqual(r["native_gate"]["status"],"FAIL")
        self.assertTrue(r["explicit_gate"]["passed"])
        self.assertEqual(r["status"],"FAIL")
        # Equality at the native stopping threshold is not strict convergence.
        for rank in range(32):
            overwrite(case.stem(rank).with_suffix(".returned"),4,"<i2d",1,case.initial,.001*case.initial)
        self.assertFalse(case.report()["native_gate"]["reported_pass"])

    def test_fs_ghost_iterate_and_port_action(self):
        case = Fixture(self.folder,"FS").capture()
        for rank in range(32):
            case.iterate(rank)
        # Change one free ghost and its matching z while leaving the owner untouched.
        offset = 1
        jump = 512.
        overwrite(case.stem(0).with_suffix(".returned"),32+8*offset,"<d",1.+jump)
        zindex = case.mapping(0)[0]*4+offset
        overwrite(case.stem(0).with_suffix(".iterate"),8*zindex,"<d",(1.+jump)/case.w[0,offset])
        r = case.report()
        self.assertEqual(r["native_gate"]["status"],"PASS")
        self.assertEqual(r["single_owner_scaled_residual"],0.)
        self.assertEqual(r["native_owner_residual"],0.)
        self.assertEqual(r["status"],"FAIL")
        # Only rank zero's 1/32 diagonal and its full cross-node block read this ghost.
        defect = np.zeros_like(case.x)
        defect[0] = case.block[0,:,offset]*jump/32
        defect[2] = case.edge.T[:,offset]*jump
        self.assertAlmostEqual(r["explicit_gate"]["residual"],np.linalg.norm(case.w*defect))

    def test_fs_perturbed_owner(self):
        case = Fixture(self.folder,"FS").capture()
        delta = .125
        for rank in range(32):
            overwrite(case.stem(rank).with_suffix(".returned"),32+8,"<d",1.+delta)
        r = case.report()
        defect = np.zeros_like(case.x)
        defect[0] = case.block[0,:,1]*delta
        defect[2] = case.edge.T[:,1]*delta
        defect += case.rho*case.port*case.port[0,1]*delta
        defect[case.w==0] = 0
        self.assertAlmostEqual(r["native_owner_residual"],np.linalg.norm(defect))
        self.assertAlmostEqual(r["solution_difference"],delta)
        self.assertAlmostEqual(r["explicit_gate"]["residual"],np.linalg.norm(case.w*defect))

    def test_zero_rhs_retains_native_early_return(self):
        case = Fixture(self.folder,"FS")
        case.b.fill(0.)
        case.x.fill(0.)
        case.initial = 0.
        case.capture()
        for rank in range(32):
            overwrite(case.stem(rank).with_suffix(".returned"),0,"<2i3d",0,0,0.,0.,0.)
        r = case.report()
        self.assertTrue(r["gmres_initial_at_or_below_atol"])
        self.assertTrue(r["native_gate"]["reported_pass"])
        self.assertEqual(r["native_gate"]["status"],"FAIL")
        self.assertTrue(r["explicit_gate"]["passed"])
        self.assertEqual(r["explicit_gate"]["limit"],1e-23)
        self.assertEqual(r["status"],"FAIL")

    def test_fs_owned_fixed_return(self):
        case = Fixture(self.folder,"FS").capture()
        # Node 1 (one-based) is owned by the final rank; its last slot is fixed.
        overwrite(case.stem(31).with_suffix(".returned"),32+3*8,"<d",-7.)
        r = case.report()
        self.assertEqual(r["native_gate"]["status"],"PASS")
        self.assertTrue(r["explicit_gate"]["passed"])
        self.assertEqual(r["status"],"FAIL")
        self.assertEqual(r["fixed_return"],dict(max_abs=7.,passed=False,
                         location=dict(rank=31,global_node=1,component=4,is_owner=True,value=-7.)))

    def test_tampered_shards(self):
        case = Fixture(self.folder,"FS").capture()
        rank = 0
        n = len(case.rank_ids[rank])
        nz = n+2
        offsets = dict(mapping=36, blocks=36+4*(4*n+nz),
                       first_face=36+4*(4*n+nz)+8*(16*nz+8*n)+40)
        path = case.stem(rank).with_suffix(".scaled")
        original = path.read_bytes()
        for field, offset, fmt, value, error in (
                ("mapping",offsets["mapping"],"<i",0,"one-based"),
                ("block",offsets["blocks"],"<d",99.,"scaled blocks"),
                ("scaled RHS",offsets["blocks"]+8*16*nz,"<d",123.,"scaled RHS"),
                ("port",offsets["first_face"],"<i",0,"one-based"),
                ("scaled port",offsets["first_face"]+8+8*6,"<d",12.,"scaled port"),
                ("duplicate port",offsets["first_face"]+4,"<i",case.mapping(rank)[0]+1,"duplicate")):
            with self.subTest(field=field):
                overwrite(path,offset,fmt,value)
                with self.assertRaisesRegex(ValueError,error):
                    case.report()
                path.write_bytes(original)
        case.iterate(rank)
        overwrite(case.stem(rank).with_suffix(".iterate"),8*(4*case.mapping(rank)[0]+1),"<d",123.)
        with self.assertRaisesRegex(ValueError,"scaled iterate differs"):
            case.report()
        case.stem(rank).with_suffix(".iterate").unlink()
        overwrite(case.stem(rank).with_suffix(".returned"),0,"<i",5)
        with self.assertRaisesRegex(ValueError,"inconsistent returned headers"):
            case.report()


if __name__ == "__main__":
    unittest.main()

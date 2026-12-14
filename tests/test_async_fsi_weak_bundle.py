"""Two owner shards with remote tet vertices and a shared wall velocity root."""

import csv
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np


REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "scripts/workflow"))
import fsi_weak_bundle as converter
from fsi_row_audit import attribute
from fsi_pressure_stage import pressure_stage


class PressureStageTests(unittest.TestCase):
    def setUp(self):
        self.x = np.vstack((np.zeros(3), np.eye(3)))
        self.cells = np.array([[0, 1, 2, 3]])
        self.zero = np.zeros_like(self.x)
        self.state = dict(position=self.x, velocity=self.zero, pressure=self.x[:, 0],
                          mesh_velocity=self.zero, fluid_rate=self.zero)

    def apply(self, previous, current, cells=None):
        return pressure_stage(self.cells if cells is None else cells, self.x,
                              previous, current, dt=.5, density=2., viscosity=.25,
                              alpha_f=2/3, alpha_m=5/6, gamma=2/3)

    def test_linear_pressure(self):
        tau = (16 / (4/15)**2 + 1)**(-.5)
        for cells in (self.cells, self.cells[:, ::-1]):
            result = self.apply(self.state, self.state, cells)
            np.testing.assert_allclose(result["pspg"], np.array([-1, 1, 0, 0]) * tau / 6)
            np.testing.assert_array_equal(result["continuity"], np.zeros(4))

    def test_moving_grid(self):
        # Stage velocity equals grid velocity. Acceleration cancels grad p.
        rate = np.tile([-.3, 0., 0.], (4, 1))
        end = dict(self.state, velocity=1.5*self.x, mesh_velocity=1.5*self.x,
                   fluid_rate=rate, position=2.5*self.x)
        result = self.apply(self.state, end)
        np.testing.assert_allclose(result["pspg"], np.zeros(4), atol=1.e-15)
        np.testing.assert_allclose(result["continuity"], np.full(4, .5))
        self.assertAlmostEqual(result["volume_rate"], 2.)
        self.assertAlmostEqual(result["divergence"], 2.)

    def test_invalid_geometry_or_history(self):
        for bad in (dict(self.state, position=-self.x),
                    dict(self.state, pressure=np.full(4, np.nan)),
                    dict(self.state, velocity=self.x[:3])):
            with self.assertRaises(ValueError):
                self.apply(self.state, bad)
        for cells in (self.cells - 1, self.cells + 1, np.repeat(self.cells, 2, axis=0)):
            with self.assertRaises(ValueError):
                self.apply(self.state, self.state, cells)



WEAK = REPO / "docs/research/data/fsi-qual-01/weak-form"


class RowAttribution(unittest.TestCase):
    def setUp(self):
        self.roots = np.full((7, 10), -1, dtype=int)
        self.roots[0, [0, 4, 7]] = 0
        self.roots[0, 3] = 1
        self.roots[1, 0] = 2
        self.roots[2, 4] = 3
        self.roots[4, 7] = 4
        self.bundle = dict(free_row=self.roots, fluid_tets=[[0, 1, 2, 3]],
                           solid_tets=[[0, 4, 5, 6]])

    def test_count_once_and_difference(self):
        b = [0, 1, 2, 3, 4, 5]
        report = attribute(self.bundle, b, [3, 1, 2, 3, 4, 9], [3, 1, 8, 3, 4, 9])
        rows = report["current"]["groups"]
        self.assertEqual(sum(v["rows"] for v in rows.values()), 6)
        self.assertAlmostEqual(rows["interface"]["fraction"], 9/25)
        self.assertIsNone(rows["interface"]["relative"])
        self.assertEqual(rows["unknown"]["norm"], 4)
        self.assertEqual(report["difference"]["groups"]["velocity"]["fraction"], 1)
        self.assertEqual(report["difference"]["norm"], 6)
        self.assertEqual(report["lag"]["norm"], np.sqrt(61))
        zero = attribute(self.bundle, b, b)
        self.assertIsNone(zero["current"]["groups"]["pressure"]["fraction"])
        self.assertNotIn("lag", zero)

    def test_reject_bad_provenance_and_broadcasting(self):
        b = np.ones(6)
        for i, j, value in [(0, 4, -1), (1, 0, 0), (2, 0, 2), (1, 7, 5),
                            (4, 7, 6), (3, 1, -2)]:
            roots = self.roots.copy()
            roots[i, j] = value
            with self.assertRaises(ValueError):
                attribute(dict(self.bundle, free_row=roots), b, b)
        for bad in ([1], [[1]*6], [np.nan]*6, [np.inf]*6):
            with self.assertRaises(ValueError):
                attribute(self.bundle, b, b, bad)



def independent_reader():
    spec = importlib.util.spec_from_file_location("pipe_weak_verify", WEAK / "verify.py")
    module = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(WEAK))
    sys.modules[spec.name] = module
    try:
        spec.loader.exec_module(module)
    finally:
        sys.path.pop(0)
        del sys.modules[spec.name]
    return module


class WeakBundleTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name).resolve()
        self.target = self.root / "case.npz"
        self.fixture(2)

    def path(self, rank, kind):
        return self.root / f"correction.step-{self.step}.attempt-1.rank-{rank}.{kind}.csv"

    def write(self, rank, kind, rows):
        with self.path(rank, kind).open("w", newline="", encoding="ascii") as stream:
            csv.writer(stream).writerows(rows)

    def fixture(self, step):
        self.step = step
        xyz = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, -1)]
        roots = np.full((5, 10), -1, dtype=np.int64)
        roots[3, 3] = 0
        roots[0, [0, 4, 7]] = 1
        roots[4, 7] = 2
        roots[1, 3] = 3
        self.roots = roots
        previous = np.zeros((5, 10))
        rates = np.zeros((5, 5, 3))
        if step > 1:
            previous[0, [0, 4, 7]] = [.2, .01, .2]
            previous[3, 3] = 7
            rates[0, :, 0] = [.3, .01, .3, .2, .3]
            rates[4, 1:3, 0] = [.05, -.1]
        self.previous, self.rates = previous, rates
        for rank, owned in enumerate(((4, 1, 5), (2, 3))):
            cells = [[2, 20, 1, 3, 2, 5]] if rank == 0 else [[1, 10, 1, 2, 3, 4]]
            faces = [] if rank == 0 else [[1, 1, 1, 2, 4]]
            meta = dict(step=step, previous_step=step-1, attempt=1, rank=rank, ranks=2,
                        previous_time=(step-1)*.1, evaluation_time=(step-.5)*.1,
                        mesh_fingerprint=2**64-5, state_signature=2**63+rank, owned_nodes=len(owned),
                        owned_cells=1, owned_pressure_faces=len(faces), row_begin=3*rank,
                        owned_rows=3 if not rank else 1, free_rows=4, fluid_region=10, solid_region=20,
                        dt=.1, alpha_f=.5, alpha_m=.5, gamma=.5, wall_beta_over_gamma=.5,
                        internal_ale_beta_over_gamma=.5, density=1, viscosity=.04, solid_density=1,
                        solid_young=1e7, solid_poisson=.3, mesh_young=1, mesh_poisson=.3,
                        pressure=5e4, backflow=.2)
            self.write(rank, "meta", [converter.META, [meta[k] for k in converter.META]])
            nodes = [[n, 3*rank+i, *xyz[n-1], int(n <= 3), *roots[n-1], *previous[n-1],
                      *rates[n-1].ravel()] for i, n in enumerate(owned)]
            self.write(rank, "nodes", [converter.NODES, *nodes])
            self.write(rank, "cells", [converter.CELLS, *cells])
            self.write(rank, "faces", [converter.FACES, *faces])

    def build(self):
        return converter.build_bundle(self.root, "correction", self.step, 2, .1, self.target)

    def test_damped_correction_must_explain_next_state_and_monitor(self):
        from fsi_pipe_audit import correction_factor
        from fsi_evidence import Rejected
        x, d = np.array([1., 2.]), np.array([2., -1.])
        after = x - .5*d
        self.assertEqual(correction_factor(x, after, d, .5*d), .5)
        for y, monitor in ((after, -d), (x+d, d), (after + [0., .01], d)):
            with self.assertRaises(Rejected):
                correction_factor(x, y, d, monitor)

    def test_interval_and_stage_are_independent(self):
        from fsi_pipe_audit import boundary_cover, balance, mass_limits
        from fsi_evidence import Unavailable

        xyz = np.array([[0., 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
        cells = np.array([[0, 1, 2, 3]])
        faces = {name: {"triangles": np.array(t)} for name, t in (
            ("lumen_inlet", [[0, 2, 1]]), ("lumen_outlet", [[1, 2, 3]]),
            ("lumen_wall", [[0, 1, 3], [0, 3, 2]]))}
        boundary_cover(cells, faces)
        with self.assertRaises(Unavailable):
            boundary_cover(cells, dict(faces, lumen_outlet=faces["lumen_inlet"]))
        lock = dict(protocol="FSI-QUAL-01", yaml_sha256="a"*64, dt=.0001)
        with self.assertRaises(Unavailable):
            mass_limits(lock, {"mass_interval_abs": 1e6})
        # On a unit tetrahedron, u=2*q*x has total outward flux q.
        for initial, final, expected, q in ((1, -1, 0, -1/3), (2, -1, 5e-5, 0)):
            records = {k: dict(interval_relative_fluid_volume=0., interval_mesh_sweep=0.,
                               outward_velocity_flux=0.) for k in faces}
            records["lumen_outlet"]["interval_relative_fluid_volume"] = (initial+final)*.5e-4
            stage = initial+(2/3)*(final-initial)
            interval, flux, divergence, sweep = balance(xyz, 2*stage*xyz, cells, faces, records, 0., {})
            self.assertAlmostEqual(interval, expected)
            self.assertAlmostEqual(flux, q)
            self.assertAlmostEqual(divergence, q)
            self.assertEqual(sweep, 0)

    def test_index_uses_accepted_generation_and_authenticates_shards(self):
        import json
        import struct
        from fsi_external import Artifacts, sha256
        from fsi_pipe_audit import check_index
        from fsi_evidence import Unavailable
        from scripts.workflow.fsi_capture_index import publish, generations, split_history

        root = self.root
        scope = dict(first=2, last=2)
        (root / "solver.stdout").write_text(
            "solver_report ranks=2 dofs=4 linear_started=1 linear_completed=1\n"
            "fsi_step=2 time=0.2 accepted_dt=0.1 snes_iterations=1\n")
        vector = struct.pack(">ii4d", 1211214, 4, 1., 2., 3., 4.)
        for key in ("state", "residual", "update"):
            (root / f"snes-{key}.petsc").write_bytes(vector*2)
        checkpoint = root / "checkpoint/generation_52"
        checkpoint.mkdir(parents=True)
        (checkpoint / "manifest").write_text("EONSim_checkpoint_v3 2 2 0.2 0.1")
        pointer = checkpoint.parent / "current"
        pointer.write_text("EONSim_checkpoint_v3 generation_50")
        with self.assertRaises(ValueError):
            generations(root, 2, 2, 2, .1)
        pointer.write_text("EONSim_checkpoint_v3 generation_52")
        for rank in range(2):
            (checkpoint / f"state_rank{rank}.h5").write_bytes(b"fixture")
            for kind in ("terms", "sums"):
                (root / f"pipe_restart1_power_step2_rank{rank}_{kind}.csv").write_text("fixture")
        for suffix in ("", "_solid"):
            (root / f"pipe_restart1_step2{suffix}.pvtu").write_text("fixture")
        (root / "correction.step-2.attempt-1.solve-1.petsc").write_bytes(vector*4)
        publish(root, scope, 2, 4, .1)
        entry = json.loads((root / "audit-index.json").read_text())["2"]
        self.assertEqual(entry["checkpoint"], "checkpoint/generation_52")
        self.assertEqual((root / entry["snes_state"]).read_bytes(), vector*2)
        meta = self.build()
        settings = {"physics": {k: meta[k] for k in converter.PHYSICS}}
        raw = Artifacts(root, {k: sha256(root / k) for k in entry["files"]})
        check_index(raw, entry, 2, 2, "correction", settings)
        settings["physics"]["density"] = 4.
        with self.assertRaises(Unavailable):
            check_index(raw, entry, 2, 2, "correction", settings)
        self.path(1, "nodes").write_bytes(b"altered")
        with self.assertRaises(Unavailable):
            raw.recheck()
        (root / "extra.petsc").write_bytes(vector*3)
        with self.assertRaises(ValueError):
            split_history(root, "extra", {2: 1}, 4)

    def test_independent_bundle_and_common_parameters(self):
        verify = independent_reader()
        meta = self.build()
        self.assertEqual(meta["mesh_fingerprint"], 2**64-5)
        self.assertNotIn("state_signature", meta)
        physics = verify.weak.Physics(**{k: meta[k] for k in converter.PHYSICS})
        self.assertEqual(physics.pressure, 5e4)
        expected = dict(points=5, fluid_tets=1, solid_tets=1, pressure_faces=1, free_rows=4)
        data, _ = verify.bundle(self.target, 4, expected)
        for k, values in (("free_row", self.roots), ("previous", self.previous),
                          ("fluid_tets", [[0, 1, 2, 3]]), ("solid_tets", [[0, 2, 1, 4]]),
                          ("pressure_faces", [[0, 1, 3]]), ("pressure_parent", [0])):
            np.testing.assert_array_equal(data[k], values)
        for i, key in enumerate(verify.RATES):
            np.testing.assert_array_equal(data[key], self.rates[:, i])

    def test_missing_or_extra_shard_and_retry(self):
        path = self.path(0, "nodes")
        for suffix in (".partial", ".extra"):
            extra = path.with_name(path.name + suffix)
            extra.write_bytes(path.read_bytes())
            with self.assertRaises(ValueError):
                self.build()
            extra.unlink()
        path.rename(path.with_name(path.name.replace("attempt-1", "attempt-2")))
        with self.assertRaises(ValueError):
            self.build()
        self.assertFalse(self.target.exists())

    def test_bad_inputs_do_not_replace_previous_output(self):
        self.target.write_bytes(b"unchanged")
        for rank, kind, row, field, value in (
            (1, "meta", 1, "rank", 0), (0, "meta", 1, "previous_step", 0),
            (1, "meta", 1, "evaluation_time", .1), (0, "meta", 1, "dt", .2),
            (1, "meta", 1, "mesh_fingerprint", 2**64-4), (1, "meta", 1, "density", 2),
            (0, "meta", 1, "owned_cells", 2), (1, "meta", 1, "row_begin", 2),
            (0, "nodes", 2, "free_row_4", -1), (0, "nodes", 3, "free_row_7", 1),
            (0, "nodes", 1, "free_row_3", "0.5"), (1, "nodes", 1, "algebra_id", 4),
            (0, "nodes", 2, "mesh_acceleration_0", .4), (0, "nodes", 3, "solid_displacement_0", "nan"),
            (0, "nodes", 1, "node", 3), (0, "nodes", 2, "interface", 0),
            (1, "cells", 1, "n1", 99), (0, "cells", 1, "cell", 1),
            (1, "faces", 1, "parent", 2), (1, "faces", 1, "n2", 5),
            (1, "faces", 1, "n2", 3), (1, "faces", 1, "n2", 1),
        ):
            with self.subTest(rank=rank, kind=kind, field=field):
                self.fixture(2)
                path = self.path(rank, kind)
                rows = list(csv.reader(path.read_text().splitlines()))
                rows[row][rows[0].index(field)] = value
                self.write(rank, kind, rows)
                with self.assertRaises(ValueError):
                    self.build()
                self.assertEqual(self.target.read_bytes(), b"unchanged")

    def test_cold_start_and_inactive_root(self):
        self.fixture(1)
        self.build()
        rows = list(csv.reader(self.path(0, "nodes").read_text().splitlines()))
        rows[1][rows[0].index("previous_3")] = 1
        self.write(0, "nodes", rows)
        with self.assertRaises(ValueError):
            self.build()
        rows[1][rows[0].index("previous_3")] = 0
        rows[1][rows[0].index("free_row_3")] = -1
        rows[1][rows[0].index("free_row_7")] = 0
        self.write(0, "nodes", rows)
        with self.assertRaises(ValueError):
            self.build()


if __name__ == "__main__":
    unittest.main()

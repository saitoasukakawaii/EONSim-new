"""Two owner shards with remote tet vertices and a shared wall velocity root."""

import csv
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np


REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts/workflow"))
import fsi_weak_bundle as converter

WEAK = REPO / "docs/research/data/fsi-qual-01/weak-form"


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

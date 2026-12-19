from hashlib import sha256
from pathlib import Path
from struct import pack
from tempfile import TemporaryDirectory
import unittest
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts.workflow.fsi_replay import replay


class Replay(unittest.TestCase):
    def test_records(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            def run(cols=(0, 1), sign=1, count=1, suffix=b"", digest=None, truncate=False, duplicate=False):
                matrix = pack(">8i2d", 1211216, 2, 2, 2, 1, 1, *cols, 2., 3.)
                if duplicate:
                    matrix = pack(">9i3d", 1211216, 2, 2, 3, 2, 1, 0, 0, 1, 1., 1., 3.)
                rhs = pack(">2i2d", 1211214, 2, 2., 6.)
                dx = pack(">2i2d", 1211214, 2, sign, 2.)
                blobs = [matrix, rhs, dx[:-1] if truncate else dx + suffix]
                for k, data in zip("Jbd", blobs):
                    (root / (k + ".bin")).write_bytes(data)
                return replay(root, 2, count, digest or [sha256(b).hexdigest() for b in blobs],
                              {"u": [0], "p": [1]})
            self.assertTrue(run()[0]["passed"])
            self.assertEqual(run(sign=-1)[0]["fields"]["u"], 4.)
            self.assertFalse(run(cols=(1, 0))[0]["passed"])
            for args in (dict(count=2), dict(suffix=b"x"), dict(digest=["bad"]*3),
                         dict(cols=(0, 2)), dict(truncate=True), dict(duplicate=True)):
                with self.assertRaises(ValueError):
                    run(**args)


if __name__ == '__main__':
    unittest.main()

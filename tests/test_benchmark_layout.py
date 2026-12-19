"""Check legacy and modular benchmark CLI entry points without running MPI."""
import importlib
from pathlib import Path
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
NAMES = ('benchmark_nonlinear_setup', 'benchmark_pc_recipes', 'benchmark_foundations')


class BenchmarkLayout(unittest.TestCase):
    def test_legacy_imports(self):
        for name in NAMES:
            with self.subTest(name=name):
                legacy = importlib.import_module(name)
                modular = importlib.import_module('benchmarks.' + name)
                self.assertIs(legacy.main, modular.main)
                self.assertEqual(modular.ROOT, ROOT)

    def test_help(self):
        for name in NAMES:
            for path in (ROOT / 'scripts' / (name + '.py'),
                         ROOT / 'scripts' / 'benchmarks' / (name + '.py')):
                with self.subTest(path=path):
                    run = subprocess.run([sys.executable, str(path), '--help'],
                                         capture_output=True, text=True, timeout=30, check=True)
                    self.assertIn('usage:', run.stdout.lower())


if __name__ == '__main__':
    unittest.main()

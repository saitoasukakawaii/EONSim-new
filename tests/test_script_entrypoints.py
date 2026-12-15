"""Check relocated drivers without launching a simulator or an MPI process."""
import hashlib
import importlib.util
import inspect
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = json.loads((ROOT / 'research/entrypoints.json').read_text())


def load_legacy(entry):
    """Exercise loading by file path as external users and old tests do."""
    name = '_entrypoint_test_' + Path(entry['legacy']).stem
    spec = importlib.util.spec_from_file_location(name, ROOT / entry['legacy'])
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def entry_for(name):
    return next(entry for entry in MANIFEST['relocations']
                if Path(entry['legacy']).stem == name)


class StopBeforeSimulation(Exception):
    pass


class ScriptEntrypoints(unittest.TestCase):
    def test_manifest_covers_all_driver_roles_and_evidence(self):
        entries = MANIFEST['relocations']
        legacy = {entry['legacy'] for entry in entries}
        canonical = {entry['canonical'] for entry in entries}
        self.assertEqual(len(entries), len(legacy))
        self.assertEqual(len(entries), len(canonical))
        discovered = {path.relative_to(ROOT).as_posix() for pattern in
                      ('benchmark_*.py', 'profile_*.py', 'study_*.py')
                      for path in (ROOT / 'scripts').glob(pattern)}
        self.assertEqual(legacy, discovered)
        retained = {entry['path'] for entry in MANIFEST['retained_scripts']}
        self.assertEqual(legacy | retained,
                         {path.relative_to(ROOT).as_posix() for path in (ROOT / 'scripts').glob('*.py')})
        for entry in entries + MANIFEST['additional_aliases']:
            with self.subTest(entry=entry):
                self.assertTrue((ROOT / entry['legacy']).is_file())
                self.assertTrue((ROOT / entry['canonical']).is_file())
        for boundary in MANIFEST['algorithm_boundaries'].values():
            for evidence in boundary['evidence']:
                self.assertTrue((ROOT / evidence).is_file(), evidence)

    def test_imports_keep_canonical_file_and_same_module_globals(self):
        # In particular, benchmark_fsi must no longer parse arguments on import.
        with patch.object(sys, 'argv', ['external-import', '--not-a-driver-option']):
            for entry in MANIFEST['relocations']:
                with self.subTest(legacy=entry['legacy']):
                    module = load_legacy(entry)
                    self.assertEqual(Path(module.__file__), ROOT / entry['canonical'])
                    self.assertEqual(module.__name__, '_entrypoint_test_' + Path(entry['legacy']).stem)
                    self.assertIs(module.main.__globals__, vars(module))
                    if hasattr(module, 'ROOT'):
                        self.assertEqual(module.ROOT, ROOT)
                    for value in vars(module).values():
                        if inspect.isfunction(value) and value.__module__ == module.__name__:
                            self.assertIs(value.__globals__, vars(module))
        wall = load_legacy(entry_for('study_lame_wall'))
        original = wall.lame(wall.INNER, wall.PRESSURE)
        with patch.object(wall, 'YOUNG', 2 * wall.YOUNG):
            changed = wall.lame(wall.INNER, wall.PRESSURE)
        self.assertEqual(changed[0], original[0] / 2)
        self.assertEqual(changed[1:], original[1:])

    def test_help_matches_from_an_unrelated_working_directory(self):
        with tempfile.TemporaryDirectory() as directory:
            for entry in MANIFEST['relocations']:
                with self.subTest(legacy=entry['legacy']):
                    results = [subprocess.run([sys.executable, str(ROOT / entry[key]), '--help'],
                                              cwd=directory, capture_output=True, text=True, timeout=30)
                               for key in ('legacy', 'canonical')]
                    for result in results:
                        self.assertEqual(result.returncode, 0, result.stderr)
                        self.assertIn('usage:', result.stdout.lower())
                    self.assertEqual(results[0].stdout, results[1].stdout)
                    self.assertEqual(results[0].stderr, results[1].stderr)
            self.assertEqual(list(Path(directory).iterdir()), [])

    def test_argument_errors_and_uncaught_failures_propagate(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory) / 'must-not-be-created'
            common = ['--executable', sys.executable, '--work', str(work)]
            cases = [('benchmark_nonlinear_setup', common + ['--repeats', '1'],
                      2, 'At least three repetitions required'),
                     ('study_fsi_periodic', common + ['--mpiexec', 'unused', '--dt', '0'],
                      1, 'ValueError: Invalid study parameters')]
            for name, arguments, exit_code, error in cases:
                for key in ('legacy', 'canonical'):
                    with self.subTest(name=name, entrypoint=key):
                        result = subprocess.run([sys.executable, str(ROOT / entry_for(name)[key]), *arguments],
                                                cwd=directory, capture_output=True, text=True, timeout=30)
                        self.assertEqual(result.returncode, exit_code, result.stderr)
                        self.assertIn(error, result.stderr)
            self.assertFalse(work.exists())

    def test_scaling_receipt_hashes_executed_implementation_and_helper(self):
        scaling = load_legacy(entry_for('benchmark_fsi_block_scaling'))
        with tempfile.TemporaryDirectory() as directory, patch.dict(os.environ):
            arguments = ['benchmark_fsi_block_scaling', '--executable', sys.executable,
                         '--mpiexec', sys.executable, '--build-source', '0' * 40,
                         '--work', directory]
            with patch.object(sys, 'argv', arguments), \
                    patch.object(scaling, 'save', side_effect=StopBeforeSimulation) as save:
                with self.assertRaises(StopBeforeSimulation):
                    scaling.main()
            receipt = save.call_args.args[0]
        self.assertEqual(receipt['script_sha256'], hashlib.sha256(Path(scaling.__file__).read_bytes()).hexdigest())
        helper = Path(scaling.assembly.__file__)
        self.assertEqual(helper, ROOT / entry_for('benchmark_fsi_assembly')['canonical'])
        self.assertEqual(receipt['helper_sha256'][str(helper.relative_to(ROOT))],
                         hashlib.sha256(helper.read_bytes()).hexdigest())
        self.assertNotIn('scripts/benchmark_fsi_assembly.py', receipt['helper_sha256'])
        self.assertNotEqual(receipt['script_sha256'],
                            hashlib.sha256((ROOT / entry_for('benchmark_fsi_block_scaling')['legacy']).read_bytes()).hexdigest())

    def test_study_definitions_hash_canonical_sources_before_any_solve(self):
        class Runner:
            def __init__(self, executable, mpiexec, work, **kwargs):
                self.work = Path(work).resolve()
                self.work.mkdir(parents=True, exist_ok=True)

            def solve(self, *args, **kwargs):
                raise StopBeforeSimulation

        def generate(work, **kwargs):
            # Only fixtures needed to form the pre-solve provenance receipt.
            for name in ('fluid.msh', 'solid.msh'):
                (work / name).write_text('mesh provenance fixture\n')
            path = work / 'case.json'
            path.write_text(json.dumps(dict(fsi={}, solver={})))
            return path

        for name in ('study_fsi_periodic', 'study_fsi_time_accuracy'):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as directory:
                study = load_legacy(entry_for(name))
                work = Path(directory) / 'study'
                arguments = [name, '--executable', sys.executable, '--mpiexec', 'unused', '--work', str(work)]
                with patch.object(sys, 'argv', arguments), patch.object(study, 'Runner', Runner), \
                        patch.object(study, 'generate', generate):
                    with self.assertRaises(StopBeforeSimulation):
                        study.main()
                receipt = json.loads((work / 'study-definition.json').read_text())
                canonical = entry_for(name)['canonical']
                self.assertEqual(receipt['source_sha256'][canonical],
                                 hashlib.sha256((ROOT / canonical).read_bytes()).hexdigest())
                self.assertNotIn(entry_for(name)['legacy'], receipt['source_sha256'])


if __name__ == '__main__':
    unittest.main()

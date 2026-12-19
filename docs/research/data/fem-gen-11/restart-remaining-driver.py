"""Finish only the branches not reached by the preserved run2 failure."""
import json
import os
from pathlib import Path
import sys
import traceback
from types import SimpleNamespace

root = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(root/'tests'))
from verify_scalar_source_regions_restart import (
    FAMILIES, run_unanchored_rejection, run_local_failure,
    run_empty_and_noop_compatibility)
from verify_scalar_materials import Runner, digest
from verify_scalar_capacity_restart import preserved

args = SimpleNamespace(executable=str(root/'build/release/eonsim'),
                       mpiexec=str(Path(os.environ['EONSIM_ARCH_DEPS'])/'bin/mpiexec'),
                       work=Path(__file__).resolve().parent,
                       checks='source-regions-restart-remaining')
runner = Runner(args)
runner.evidence['test_script_sha256'] = digest(root/'tests/verify_scalar_source_regions_restart.py')
runner.evidence['scope'] = ['pure-neumann-rejection', 'single-rank-stage-overflow',
                            'empty-and-noop-compatibility']
previous = root/'build/release/gen11-source-regions-restart-run2'
problems = []; inputs = []
for space, scheme in FAMILIES:
    label = space[0]+'-source-regions-'+scheme; old = previous/label
    cfg = json.loads((old/'full/case.json').read_text())
    problem = dict(label=label, cfg=cfg, ranks=2, partition=old/'part',
                   folder=runner.work/label)
    state = dict(checkpoint=old/'checkpoint', source=dict(folder=old/'partial'),
                 full=dict(folder=old/'full'))
    state['original'] = preserved(problem, state['checkpoint'],
                                  state['source']['folder'], state['full']['folder'])
    problems.append((problem, state))
    inputs.append(dict(label=label, source_case=str(old/'full/case.json'),
                       source_case_sha256=digest(old/'full/case.json'),
                       checkpoint_output_partition_hashes=state['original']))
runner.evidence['reused_input_provenance'] = inputs
runner.store()
try:
    run_unanchored_rejection(runner, problems)
    run_local_failure(runner)
    run_empty_and_noop_compatibility(runner)
    runner.evidence['status'] = 'passed'
except Exception as error:
    runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc())
    raise
finally:
    runner.store()
print(json.dumps(dict(status='passed', cases=len(runner.evidence['results']),
                      commands=len(runner.evidence['commands']),
                      evidence=str(runner.work/'evidence.json'))))

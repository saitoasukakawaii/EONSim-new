# Recorded from the already executed inline Python body; this pathname was not
# itself executed. It reuses the original accepted checkpoint/output fixtures.
import argparse,copy,json,traceback
from pathlib import Path
from verify_scalar_materials import Runner
from verify_scalar_cubic_data_restart import data_entries
from verify_scalar_reaction_restart import rejected_restart
from verify_scalar_capacity_restart import preserved
args=argparse.Namespace(executable=str(Path('build/release/eonsim').resolve()),mpiexec='/workspace/scratch/0d5888815205/eonsim-deps/petsc-3.23.7/bin/mpiexec',work=Path('build/fem-gen-10/cubic-identity-isolated'),checks='cubic-data-isolated-identity-supplement')
r=Runner(args)
try:
 for label in ('q1-cubic-alpha','p2-cubic-bdf2'):
  folder=Path('build/fem-gen-10/cubic-data-restart')/label;folder=folder.resolve()
  cfg=json.loads((folder/'full/case.json').read_text())
  problem=dict(label=label,folder=folder,partition=folder/'part',cfg=cfg,ranks=2)
  state=dict(checkpoint=folder/'checkpoint',source=dict(folder=folder/'partial'),full=dict(folder=folder/'full'))
  state['original']=preserved(problem,state['checkpoint'],state['source']['folder'],state['full']['folder'])
  for name in ('initial','left'):
   for term in range(6,10):
    candidate=copy.deepcopy(cfg);entries=dict(data_entries(candidate['scalar2d']))
    coefficients=list(entries[name]['polynomial']);coefficients[term]+=.125;entries[name]['polynomial']=coefficients
    changes=[key for key,value in data_entries(candidate['scalar2d']) if value!=dict(data_entries(cfg['scalar2d']))[key]]
    assert changes==[name],changes
    rejected_restart(r,problem,f'isolated-changed-{name}-term-{term}',candidate,state)
 r.evidence['status']='passed'
except Exception as e:
 r.evidence.update(status='failed',error=str(e),traceback=traceback.format_exc());raise
finally:r.store()
print(json.dumps(dict(status=r.evidence['status'],results=len(r.evidence['results']),commands=len(r.evidence['commands']))))

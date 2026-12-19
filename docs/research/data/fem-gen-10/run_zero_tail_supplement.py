# Recorded from the already executed inline Python body; this pathname was not
# itself executed. Reproduction requires the same activated PETSc/MPI env.
import argparse, json, traceback
from pathlib import Path
from verify_scalar_materials import Runner
from verify_scalar_cubic_data_restart import run_zero_compatibility
args=argparse.Namespace(executable=str(Path('build/release/eonsim').resolve()),mpiexec='/workspace/scratch/0d5888815205/eonsim-deps/petsc-3.23.7/bin/mpiexec',work=Path('build/fem-gen-10/cubic-zero-tail'),checks='cubic-data-zero-tail-supplement')
r=Runner(args)
try:
 run_zero_compatibility(r)
 r.evidence['status']='passed'
except Exception as e:
 r.evidence.update(status='failed',error=str(e),traceback=traceback.format_exc())
 raise
finally:r.store()
print(json.dumps(dict(status=r.evidence['status'],results=len(r.evidence['results']),commands=len(r.evidence['commands']))))

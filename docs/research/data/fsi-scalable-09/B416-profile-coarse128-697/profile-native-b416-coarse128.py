"""Collect PETSc event data on the qualified B416 physical trajectory."""
import importlib.util
import json
from pathlib import Path
import sys

out = Path(sys.argv[1])
original_run = out.parent / 'B416-native-692'
spec = importlib.util.spec_from_file_location('native_b416', original_run/'native-b416.py')
native = importlib.util.module_from_spec(spec)
spec.loader.exec_module(native)

case = 'gmres_gamg_near_nullspace'
qualified = json.loads((original_run/'native-summary.json').read_text())
record, = (arm for arm in qualified['arms'] if arm['arm'] == case)
native.require(record['eligible'], 'Original native B416 lacks numerical qualification')
pieces, recipe = native.prepare_inputs()
coarse_flag = '-rcr_bulk_monolithic_mg_coarse_rows_per_rank'
assert recipe.count(coarse_flag) == 1
position = recipe.index(coarse_flag) + 1
assert recipe[position] == '64'
recipe[position] = '128'
source = native.source_identity()
build = native.build_identity(out)
meshes = [native.read_mesh(native.ORIGINAL / name) for name in ('fluid.msh','solid.msh')]
options = recipe + ['-rcr_bulk_monolithic_mg_profile_levels','true',
                    '-fsi_assembly_report','true',
                    '-solver_rank_report','true','-log_view',':petsc-profile.csv:ascii_csv']
result = native.run_arm(out,pieces,options,build,meshes,case,True)
if result['complete_individual_gates']:
    native.capture(result, 'comparison', lambda: native.compare_trajectories(
        out/case, original_run/'superlu_reference', native.STEPS, meshes,
        (native.RANKS,native.RANKS), native.FIXED, dt=native.DT, interval=native.INTERVAL))
native.require(native.source_identity() == source, 'Changed source during B416 profiling')
csv = out/case/'petsc-profile.csv'
receipt = dict(job=result['job'], source=source, accepted_steps=result['accepted_steps'],
               coarse_rows_per_rank=128,
               complete_individual_gates=result['complete_individual_gates'],
               physical_reference_passed='comparison' in result,
               errors=result.get('errors',{}), csv_sha256=native.digest(csv) if csv.is_file() else None)
native.save(out/'profile-result.json',result)
native.save(out/'profile-receipt.json',receipt)
print(json.dumps(receipt, indent=2))
sys.exit(0 if receipt['physical_reference_passed'] and csv.is_file() else 1)

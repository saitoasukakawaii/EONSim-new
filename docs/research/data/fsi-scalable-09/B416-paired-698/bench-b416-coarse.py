"""Qualify the smaller coarse communicator and measure alternating B416 pairs."""
import importlib.util
import json
import os
from pathlib import Path
import statistics
import sys

root = Path(sys.argv[1])
native_dir = root.parent/'B416-native-692'
native_spec = importlib.util.spec_from_file_location('native_b416',native_dir/'native-b416.py')
native = importlib.util.module_from_spec(native_spec)
native_spec.loader.exec_module(native)
events_spec = importlib.util.spec_from_file_location('profile_events',root/'profile_events.py')
profile = importlib.util.module_from_spec(events_spec)
events_spec.loader.exec_module(profile)

case = 'gmres_gamg_near_nullspace'
original = json.loads((native_dir/'native-summary.json').read_text())
qualified, = (arm for arm in original['arms'] if arm['arm'] == case)
native.require(qualified['eligible'], 'Original B416 physical gate is incomplete')
pieces, original_recipe = native.prepare_inputs()
source = native.source_identity()
build = native.build_identity(root)
meshes = [native.read_mesh(native.ORIGINAL/name) for name in ('fluid.msh','solid.msh')]
coarse_flag = '-rcr_bulk_monolithic_mg_coarse_rows_per_rank'
assert original_recipe.count(coarse_flag) == 1
position = original_recipe.index(coarse_flag) + 1
assert original_recipe[position] == '64'
instrumentation = ['-rcr_bulk_monolithic_mg_profile_levels','true',
                   '-fsi_assembly_report','true','-solver_rank_report','true',
                   '-log_view',':petsc-profile.csv:ascii_csv']


def run(label, budget):
    out = root/label
    out.mkdir()
    recipe = list(original_recipe)
    recipe[position] = str(budget)
    result = native.run_arm(out,pieces,recipe+instrumentation,build,meshes,case,True)
    folder = out/case
    if result['complete_individual_gates']:
        native.capture(result,'comparison',lambda: native.compare_trajectories(
            folder,native_dir/'superlu_reference',native.STEPS,meshes,
            (native.RANKS,native.RANKS),native.FIXED,dt=native.DT,interval=native.INTERVAL))
    csv = folder/'petsc-profile.csv'
    data = dict(events=profile.read_events(csv),native=profile.native_timings(folder/'solve.log')) if csv.is_file() else {}
    eligible = 'comparison' in result and not result.get('errors') and bool(data)
    result['eligible'] = eligible
    native.save(out/'qualification-with-reference.json',result)
    native.save(out/'event-summary.json',data)
    linear = result.get('linear',{})
    row = dict(directory=label,budget=budget,eligible=eligible,
               observed_coarse_processes=data.get('native',{}).get('observed_coarse_processes'),
               elapsed_seconds=result.get('elapsed_seconds'),rss_peak=result.get('process_tree_rss_peak'),
               max_original_residual_fraction=linear.get('max_ratio'),corrections=linear.get('corrections'),
               accepted_steps=len(result.get('accepted_steps',[])),errors=result.get('errors',{}))
    print(json.dumps(row),flush=True)
    return row


previous = json.loads((root.parent/'B416-profile-coarse128-697/profile-result.json').read_text())
assert 'comparison' in previous and not previous.get('errors')
pilot = run('pilot-coarse256',256)
selected = 256 if pilot['eligible'] and pilot['elapsed_seconds'] < previous['elapsed_seconds'] else 128
pairs = []
for i, order in enumerate(('AB','BA','AB'),1):
    steps = {arm:run(f'pair{i}-{arm}',64 if arm=='A' else selected) for arm in order}
    qualified = all(step['eligible'] for step in steps.values())
    rates = None
    if qualified:
        rates = 100*(1-steps['B']['elapsed_seconds']/steps['A']['elapsed_seconds'])
    pairs.append(dict(pair=i,order=order,arms=steps,reduction_percent=rates))
    native.save(root/f'paired-{i}.json',pairs[-1])
native.require(native.source_identity()==source,'Changed source during paired profiling')
rates = [pair['reduction_percent'] for pair in pairs if pair['reduction_percent'] is not None]
result = dict(source=source,job=os.environ['SLURM_JOB_ID'],reference_job=original['job'],
              selected_coarse_rows_per_rank=selected,pilot=pilot,qualified_pairs=len(rates),pairs=pairs,
              median_reduction_percent=statistics.median(rates) if len(rates)==3 else None)
native.save(root/'coarse-performance-summary.json',result)
print(json.dumps(result,indent=2),flush=True)
sys.exit(0 if len(rates)==3 else 1)

"""Summarize completed runs with max-rank phase totals and sampled node RSS."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys


def rows(lines, kind):
    for line in lines:
        if line.startswith(kind + ' '):
            yield dict(item.split('=', 1) for item in line.split()[1:] if '=' in item)


def read(folder):
    run = json.loads((folder/'run.json').read_text())
    log = (folder/'run.log').read_text(errors='replace').splitlines()
    cmd = run['command']

    def option(name, fallback=None):
        return cmd[len(cmd)-cmd[::-1].index(name)] if name in cmd else fallback

    total, = rows(log, 'phase_total')
    plan, = rows(log, 'fsi_assembly_plan')
    steps = list(rows(log, 'phase_step'))
    solves = list(rows(log, 'linear_residual'))
    np = int(option('-np'))
    n = run['steps']
    if (run['exit'] or run['resource_guard'] or run['max_ranks'] != np or not run['sampled_peak_kib']
            or int(total['ranks']) != np or total['aggregation'] != 'max_rank' or int(total['rejected'])
            or int(total['steps']) != n or [int(step['step']) for step in steps] != list(range(1, n+1))
            or 'status=success' not in log or not solves or len(solves) != sum(int(s['snes']) for s in steps)
            or int(plan['cells']) != {'34': 336428, '257': 2575978}[run['size']]
            or option('-nonlinear_true_residual') != 'true'):
        raise ValueError('Incomplete solve in ' + str(folder))
    rtol, atol = float(option('-ksp_rtol')), float(option('-ksp_atol'))
    if (rtol, atol) != (1e-9, 1e-12):
        raise ValueError('Tolerance mismatch in ' + str(folder))
    ratios = []
    for solve in solves:
        norm, rhs = float(solve['norm']), float(solve['rhs_norm'])
        if not (math.isfinite(norm) and math.isfinite(rhs) and min(norm, rhs) >= 0):
            raise ValueError('Invalid residual in ' + str(folder))
        ratios.append(norm / max(atol, rtol * rhs))
    if max(ratios) > 1.:
        raise ValueError('Original residual check failed in ' + str(folder))
    out = dict(size=run['size'], name=folder.name, job=run['job'], ranks=np, steps=n,
               history=option('-nonlinear_krylov_history', 0),
               retain=option('-nonlinear_krylov_retain_on_refresh', 'false'),
               overlap=option('-fieldsplit_solid_pc_asm_overlap'), reuse=option('-nonlinear_pc_max_reuse'),
               growth=option('-nonlinear_pc_iteration_growth'), snes=len(solves),
               ksp=sum(int(s['ksp']) for s in steps), max_residual_ratio=max(ratios))
    for key in ('kernel', 'insert', 'assembly', 'linear', 'pc_setup', 'ksp_solve', 'wall'):
        value = float(total[key+'_seconds'])
        if not math.isfinite(value) or value < 0:
            raise ValueError('Invalid timer in ' + str(folder))
        out[key+'_s'] = value
    out.update(process_s=run['process_seconds'], peak_rss_gib=run['sampled_peak_kib']/1024**2,
               sha256=run['exe_sha256'])
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('runs', type=Path, nargs='+')
    measurements = [read(folder) for folder in parser.parse_args().runs]
    writer = csv.DictWriter(sys.stdout, fieldnames=list(measurements[0]))
    writer.writeheader()
    writer.writerows(measurements)

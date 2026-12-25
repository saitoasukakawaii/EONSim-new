"""Validate interface-response diagnostics and export per-generation scalar records."""
import argparse
import csv
from collections import defaultdict
import math
from pathlib import Path

TABLES = {'trace_sample': 'samples', 'trace_gain': 'gains',
          'trace_adapt': 'adapt', 'trace_drift': 'drift',
          'trace_basis': 'basis', 'trace_spectrum': 'spectrum'}


def parse(lines):
    rows = defaultdict(list)
    seen = set()
    spectra = defaultdict(list)
    for line in lines:
        parts = line.split()
        if not parts or parts[0] not in TABLES:
            continue
        kind = TABLES[parts[0]]
        row = dict(part.split('=', 1) for part in parts[1:])
        generation = int(row['generation'])
        if generation <= 0 or any(not math.isfinite(float(v)) for k, v in row.items()
                                  if k not in ('probe', 'label')):
            raise ValueError('invalid trace response generation or nonfinite metric')
        ordinal = int(row['correction']) if kind == 'drift' else generation
        key = (kind, ordinal, row.get('label'), row.get('probe'), row.get('index'), row.get('component'))
        if key in seen:
            raise ValueError('duplicate metric in trace response generation')
        seen.add(key)
        if kind == 'adapt':
            if (not 0 <= int(row['rank']) <= int(row['cap']) <= 12 or not 0 <= int(row['loads']) <= 11 or
                    any(int(row[k]) not in (0, 1) for k in ('checked', 'rebuilt', 'weighted')) or
                    any(not 0 <= float(row[k]) <= 1 for k in ('target', 'captured', 'drift'))):
                raise ValueError('invalid adaptive trace decision')
        if kind in ('samples', 'drift'):
            if int(row['reason']) <= 0 or not 0 <= float(row['solve_rel']) <= 1.e-8:
                raise ValueError('unverified structural reference')
        if kind == 'drift':
            if (not 0 <= int(row['age']) < ordinal or not 0 <= int(row['rank']) <= 12 or
                    float(row['reference']) <= 0 or float(row['interface_schur_rel']) < 0 or
                    float(row['schur_rel']) < 0 or row['probe'] not in ('constant', 'holdout', 'independent', 'residual')):
                raise ValueError('invalid retained pressure measurement')
        if kind == 'samples':
            if float(row['reference']) <= 0 or float(row['error']) < 0 or not math.isclose(
                    float(row['schur_rel']), float(row['error'])/float(row['reference']),
                    rel_tol=3.e-10, abs_tol=1.e-18):
                raise ValueError('inconsistent pressure error')
        if kind == 'gains' and (float(row['eta']) <= 0 or not math.isclose(
                float(row['eta'])*float(row['gain']), 1., rel_tol=3.e-10)):
            raise ValueError('invalid impedance multiplier')
        if kind == 'spectrum':
            spectra[generation, row['label']].append(row)
        rows[kind].append(row)
    for spectrum in spectra.values():
        n = len(spectrum)
        sigma = [float(x['sigma']) for x in spectrum]
        if n > 12 or any(int(x['columns']) != n or int(x['index']) != i+1 or sigma[i] < 0
                         or (i and sigma[i] > sigma[i-1]) for i, x in enumerate(spectrum)):
            raise ValueError('incomplete or unsorted spectrum')
        energies = [(v/sigma[0])**2 if sigma[0] else 0. for v in sigma]
        total = math.fsum(energies) or 1.
        for i, x in enumerate(spectrum):
            expected = (energies[i]/total, math.fsum(energies[:i+1])/total,
                        math.sqrt(math.fsum(energies[i+1:])/total))
            if any(not math.isclose(float(x[k]), e, abs_tol=3.e-10) for k, e in zip(
                    ('energy', 'cumulative', 'tail'), expected)):
                raise ValueError('inconsistent spectrum energy or truncation error')
    return rows


def write(folder, data):
    folder.mkdir(parents=True, exist_ok=True)
    for key, values in data.items():
        if values:
            with (folder/(key+'.csv')).open('w', encoding='utf-8-sig', newline='') as file:
                writer = csv.DictWriter(file, fieldnames=list(values[0]))
                writer.writeheader()
                writer.writerows(values)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('log', type=Path, help='rank-zero run.log')
    parser.add_argument('out', type=Path)
    args = parser.parse_args()
    with args.log.open(errors='replace') as stream:
        data = parse(stream)
    if not (data['drift'] or data['adapt'] or (data['samples'] and data['basis'])):
        parser.error('missing trace reports')
    write(args.out, data)

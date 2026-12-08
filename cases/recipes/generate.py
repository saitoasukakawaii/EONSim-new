#!/usr/bin/env python3
"""Write a self-contained, versioned FEM recipe using the production case generators."""
import argparse
import importlib.util
import json
from pathlib import Path

CASES = Path(__file__).resolve().parents[1]
RECIPES = ('scalar2d_tables', 'stokes_patch', 'scalar3d_mixed', 'hex_q2', 'hex_q3_partial', 'fsi_nonmatching')


def module(relative, name):
    spec = importlib.util.spec_from_file_location(name, CASES / relative)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def generate(recipe, directory):
    directory = Path(directory).resolve()
    if recipe not in RECIPES:
        raise ValueError('Unknown recipe: ' + recipe)
    if directory.exists() and any(directory.iterdir()):
        raise RuntimeError('Recipe directory must be fresh; existing input and output are retained')
    directory.mkdir(parents=True, exist_ok=True)
    if recipe == 'fsi_nonmatching':
        path = module('fsi/generate_nonmatching.py', 'recipe_fsi_generator').generate(directory, master=2)
        case = json.loads(path.read_text())
        path.unlink()  # Replace only the just-created unversioned generator input.
    elif recipe in ('scalar2d_tables', 'stokes_patch'):
        generator = module('scalar2d/generate.py', 'recipe_2d_generator')
        path = generator.generate(directory, n=2, topology='tri' if recipe == 'stokes_patch' else 'mixed', version='4.1')
        path.unlink()
        case = dict(mesh='mesh.msh', output='solution.vtu')
        if recipe == 'stokes_patch':
            velocity = [dict(polynomial=[1, 0, 0, 1, 2, 0]), dict(polynomial=[2, 0, 0, 0, -2, -1])]
            case['stokes2d'] = dict(viscosity=1, velocity_basis='hierarchical', source=[-1, 4],
                boundaries=[dict(region=name, type='velocity', value=velocity) for name in ('left', 'right', 'bottom', 'top')])
        else:
            case['time'] = dict(scheme='bdf2')
            case['scalar2d'] = dict(mode='diffusion', degree=1, diffusivity=1, capacity=1,
                reaction=dict(constant=1, time_series=[[0, 1], [.03, 2], [.12, .5], [.4, 1]]),
                source=dict(polynomial=[1, 0, 0, 0, 0, 0], time_series=[[0, 0], [.05, 1], [.12, 1]]),
                initial=0, dt=.06, steps=4,
                boundaries=[dict(region=name, type='neumann', value=0) for name in ('left', 'right', 'bottom', 'top')])
    else:
        generator = module('scalar3d/generate.py', 'recipe_3d_generator')
        generator.write_mesh(directory / 'mesh.msh', kind='mixed' if recipe == 'scalar3d_mixed' else 'hex', subdivisions=2, version='4.1')
        boundaries = [dict(region=name, type='dirichlet') for name in generator.NAMES]
        scalar = dict(diffusivity=2, boundaries=boundaries)
        if recipe == 'scalar3d_mixed':
            scalar['manufactured'] = 'linear'
            boundaries[1] = dict(region='x_max', type='robin', coefficient=3)
            boundaries[3] = dict(region='y_max', type='neumann')
        else:
            scalar.update(degree=2 if recipe == 'hex_q2' else 3,
                          assembly='assembled' if recipe == 'hex_q2' else 'partial_assembly',
                          manufactured='quadratic' if recipe == 'hex_q2' else 'cubic')
            boundaries[1] = dict(region='x_max', type='robin', coefficient=3)
        case = dict(mesh='mesh.msh', output='solution.vtu', scalar3d=scalar)
    case['schema_version'] = 1
    case.setdefault('solver', dict(relative_tolerance=2e-11, absolute_tolerance=1e-12, maximum_iterations=1000))
    path = directory / 'case.json'
    path.write_text(json.dumps(case, indent=2) + '\n')
    return path


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('recipe', choices=RECIPES)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    print(generate(args.recipe, args.output))

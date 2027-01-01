"""Fixed-wall vascular flow, MPI equivalence, port balance and continuation."""
import argparse
import json
import math
import subprocess
import tempfile
from pathlib import Path

from verify_fluid_pressure_time import difference, fields, write_mesh


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable', type=Path, required=True)
    parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(dir=args.work)).resolve()
    mesh = root / 'cube.msh'
    write_mesh(mesh, 3)
    inlet = dict(tag=1, type='flow_rate', flow_rate=dict(
        axis=0, lower=[0, 0, 0], upper=[0, 1, 1], period=.4,
        mean=.01, amplitude=.002))
    port = dict(tag=2, type='rcr', proximal_resistance=2., distal_resistance=4.,
                compliance=.5, distal_pressure=.01, initial_capacitor_pressure=.02)
    walls = [dict(tag=t, type='velocity', value=[0, 0, 0]) for t in range(3, 7)]
    fluid = dict(mode='transient', dt=.025, steps=4, density=1., viscosity=.1,
                 stabilization_model='svfsi_vms', backflow_on_rcr=True,
                 backflow_stabilization=.3, boundaries=[inlet, port]+walls)

    def run(name, scheme, ranks, extra=(), fail=False):
        directory = root / name
        directory.mkdir()
        output = directory / 'field.vtu'
        case = directory / 'case.json'
        params = dict(scheme=scheme)
        if scheme == 'generalized_alpha':
            params.update(rho_infinity=.5)
        case.write_text(json.dumps(dict(mesh=str(mesh), output=str(output), time=params, fluid=fluid,
                                        solver=dict(maximum_iterations=40, relative_tolerance=1e-10,
                                                    absolute_tolerance=1e-12))))
        cmd = [args.executable.resolve(), '-case', case]
        if ranks > 1:
            parts = root / 'parts'
            if not parts.exists():
                subprocess.run(cmd+['-prepare', parts, '-parts', str(ranks)], check=True, timeout=60)
            cmd = [args.mpiexec, '-n', str(ranks)]+cmd+['-partition', parts]
        result = subprocess.run(cmd+['-fluid_boundary_history']+list(extra), text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=90)
        (directory / 'log').write_text(result.stdout)
        if fail:
            assert result.returncode and 'Checkpoint mesh/partition/physics mismatch' in result.stdout, result.stdout
            return
        assert not result.returncode and 'status=success' in result.stdout, result.stdout
        pc, count, inputs = .02, 0, 0
        for line in result.stdout.splitlines():
            if not line.startswith(('fluid_boundary_step=', 'fluid_rcr_step=')):
                continue
            d = dict(field.split('=', 1) for field in line.split())
            q = float(d['outward_flow'])
            if d['tag'] == '1':
                inputs += 1
                target = .01+.002*math.sin(2*math.pi*float(d['time'])/.4)
                assert abs(q+target) < 2e-11, line
            if 'fluid_rcr_step' in d:
                count += 1
                new = float(d['capacitor_pressure'])
                assert abs(float(d['outlet_pressure'])-new-2*q) < 1e-11
                if scheme == 'be' and '-restart' not in extra:
                    assert abs(.5*(new-pc)/.025-q+(new-.01)/4) < 1e-10, line
                pc = new
        assert count == inputs == (2 if extra else 4)
        return fields(output, ranks)

    for scheme in ('be', 'bdf2', 'generalized_alpha'):
        alpha = scheme == 'generalized_alpha'
        fluid.update(svfsi_time_integration=alpha, rcr_integration='endpoint_linear' if alpha else 'stage')
        reference = run(scheme+'-serial', scheme, 1)
        parallel = run(scheme+'-mpi', scheme, 2)
        assert difference(reference, parallel) < 2e-8
        checkpoint = root / (scheme+'-checkpoint')
        run(scheme+'-partial', scheme, 2, ['-checkpoint', checkpoint, '-stop_after', '2'])
        resumed = run(scheme+'-resume', scheme, 2, ['-restart', checkpoint])
        assert difference(parallel, resumed) < 2e-8
        port['compliance'] = .7
        run(scheme+'-reject', scheme, 2, ['-restart', checkpoint], fail=True)
        port['compliance'] = .5


if __name__ == '__main__':
    main()

"""Build a separate CPU diagnostic using the original EONSim link line (CMake Makefiles)."""
import argparse
import hashlib
from pathlib import Path
import shlex
import subprocess

from native_cycle import instrument


def build(arch, source, out, dest):
    arch, out, dest = (p.resolve() for p in (arch, out, dest))
    mg = Path(__file__).resolve().parent
    cmd = shlex.split((out/'CMakeFiles/eonsim.dir/link.txt').read_text())
    if cmd.count('-o') != 1 or cmd[cmd.index('-o')+1] != 'eonsim':
        raise ValueError('expected a single EONSim executable target')
    if not (arch/'lib/libHYPRE.so').is_file() or not (out/'eonsim').is_file():
        raise ValueError('expected an existing executable and shared hypre')
    code = instrument(source.read_bytes())
    dest.mkdir()
    src, obj, exe = (dest/s for s in ('cycle.c', 'cycle.o', 'eonsim-amg-trace'))
    src.write_text(code)
    flags = [a for a in cmd if a.startswith(('-march=', '-mtune=', '-mprefer-vector-width=', '-ffp-contract='))]
    subprocess.check_call(['mpicc', '-std=gnu11', '-O3', *flags, '-I'+str(arch/'include'),
                           '-I'+str(mg), '-c', str(src), '-o', str(obj)])
    cmd[cmd.index('-o')+1] = str(exe)
    cmd[1:1] = ['-Wl,--export-dynamic', str(obj)]
    cmd.extend(['-L'+str(arch/'lib'), '-lHYPRE'])
    subprocess.check_call(cmd, cwd=str(out))
    for f in [out/'eonsim', exe]:
        print(hashlib.sha256(f.read_bytes()).hexdigest(), f)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('arch', type=Path, help='PETSc installation with lib/libHYPRE.so')
    parser.add_argument('out', type=Path, help='pre-existing CMake Makefiles build')
    parser.add_argument('dest', type=Path, help='new scratch directory for the instrumented binary')
    parser.add_argument('--source', type=Path, help='path to unmodified hypre 2.32.0 par_cycle.c')
    args = parser.parse_args()
    src = args.source or args.arch/'externalpackages/hypre-2.32.0/src/parcsr_ls/par_cycle.c'
    build(args.arch, src, args.out, args.dest)

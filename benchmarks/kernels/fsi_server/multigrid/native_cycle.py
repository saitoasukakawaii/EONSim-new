"""Create one diagnostic .c file outside hypre. The installed code stays untouched."""
import argparse
import hashlib
from pathlib import Path

CHECKSUM = 'ece50c319448ecb1c593091e14806aad7fc96a1d9b1b8a258ee839603e084053'


def instrument(src):
    if hashlib.sha256(src).hexdigest() != CHECKSUM:
        raise ValueError("unexpected par_cycle.c, use unmodified hypre 2.32.0")
    code = src.decode('utf-8')
    # Installed umbrella header already provides the AMG definitions.
    code = code.replace('#include "par_amg.h"', '#include "level_events.h"')
    code = code.replace('../parcsr_block_mv/par_csr_block_matrix.h', 'par_csr_block_matrix.h')
    code = code.replace('HYPRE_ANNOTATE_FUNC_BEGIN;', '''
    struct hierarchy *trace = find_hierarchy(amg_data);
    double trace_start = MPI_Wtime();
    HYPRE_ANNOTATE_FUNC_BEGIN;''')
    code = code.replace('while (Not_Finished)\n   {',
                        'while (Not_Finished)\n   {\n      begin_level(trace, level);')
    code = code.replace('--lev_counter[level];',
                        'end_level(level == num_levels-1 ? COARSE : cycle_param == 1 ? PRE : POST);\n'
                        '      --lev_counter[level];')
    for region, key in [('Residual', 'RESIDUAL'), ('Restriction', 'RESTRICT'),
                        ('Interpolation', 'INTERPOLATE')]:
        token = 'HYPRE_ANNOTATE_REGION_BEGIN("%s", "' + region + '");'
        code = code.replace(token, 'begin_level(trace, fine_grid);\n         ' + token)
        token = 'HYPRE_ANNOTATE_REGION_END("%s", "' + region + '");'
        code = code.replace(token, token + '\n         end_level(' + key + ');')
    # Clear the pointer on both the error and the success path.
    code = code.replace('HYPRE_ANNOTATE_FUNC_END;', 'active = NULL; HYPRE_ANNOTATE_FUNC_END;')
    code = code.replace('\n   return (Solve_err_flag);',
                        '\n   if (trace) { trace->wall += MPI_Wtime()-trace_start; ++trace->cycles; }\n'
                        '   return (Solve_err_flag);')
    if (code.count('begin_level(trace,') != 4 or code.count('end_level(') != 4
            or code.count('++trace->cycles') != 1):
        raise ValueError("unsupported hypre cycle")
    return code


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source', type=Path)
    p.add_argument('output', type=Path)
    args = p.parse_args()
    result = instrument(args.source.read_bytes())
    with args.output.open('x', encoding='utf-8') as f:
        f.write(result)

"""Work-directory arguments for verification gates that retain their evidence."""

from pathlib import Path
import tempfile


def parse_work_args(parser):
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--work', type=Path, help='Use this exact evidence directory')
    group.add_argument('--work-parent', type=Path,
                       help='Create a fresh run directory here and retain earlier attempts')
    args = parser.parse_args()
    if args.work_parent is not None:
        args.work_parent.mkdir(parents=True, exist_ok=True)
        args.work = Path(tempfile.mkdtemp(prefix='run-', dir=args.work_parent))
        print(f'Verification evidence: {args.work.resolve()}', flush=True)
    return args

"""Compatibility entry point for benchmark_nonlinear_setup; implementation in scripts/benchmarks/."""
if __package__:
    from .benchmarks.benchmark_nonlinear_setup import *  # noqa: F401,F403
else:
    from benchmarks.benchmark_nonlinear_setup import *  # noqa: F401,F403


if __name__ == '__main__':
    main()

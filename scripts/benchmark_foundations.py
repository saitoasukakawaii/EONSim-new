"""Compatibility entry point for benchmark_foundations; implementation in scripts/benchmarks/."""
if __package__:
    from .benchmarks.benchmark_foundations import *  # noqa: F401,F403
else:
    from benchmarks.benchmark_foundations import *  # noqa: F401,F403


if __name__ == '__main__':
    main()

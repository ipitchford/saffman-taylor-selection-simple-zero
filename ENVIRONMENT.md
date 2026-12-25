# Environment

The reference outputs in `expected/` were produced, and the packaged replays were run, with:

| Component | Version |
|---|---|
| Python | 3.13.5 |
| python-flint (Arb/FLINT ball arithmetic) | 0.9.0, with FLINT 3.6.0 |
| mpmath | 1.3.0 |
| SymPy | 1.14.0 |
| matplotlib (figure only) | 3.10.8 |
| NumPy (pulled in by matplotlib) | 2.4.4 |
| Operating system | macOS 27.3, arm64 (Apple M2, 16 GB) |
| TeX (paper only) | pdfTeX 3.141592653-2.6-1.40.29, TeX Live 2026 |

Install, for example:

    python3 -m venv venv
    venv/bin/pip install python-flint==0.9.0 mpmath==1.3.0 sympy==1.14.0 matplotlib==3.10.8

Every script runs single-threaded. `run.sh` sets `OMP_NUM_THREADS=1` (and the OpenBLAS, MKL and vecLib
equivalents) and `PYTHONDONTWRITEBYTECODE=1`, and runs Python with `-B -O`. No script uses `assert` or
`__debug__`, so `-O` changes nothing: every failure is an explicit non-zero exit. The outputs of
`lemma_constants.py` and of its negative control were also produced without `-O` and are identical.

Peak resident memory, measured per step (getrusage) in the `quick` and `full` replays: at most 32 MB (the main
cover 30 MB); the `extra` and `figure` steps were not measured. CPU times on the machine above: `quick` about 1
minute (58 s user in the final replay), `full` 6 to 8 minutes (363 s user in the final replay; the main cover
about 5), `extra` about 27 minutes, `figure` about 4 minutes.

Arb's ball arithmetic is deterministic for given python-flint and FLINT versions, so the same enclosures are
expected on other 64-bit platforms with those versions; the replays were run only on the machine above. The
comparator masks only CPU-time fields. The floating-point steps (`extra` and `figure` modes) use mpmath
or python-flint at high precision, whose results do not depend on the platform's floating-point unit; with other library versions their last
printed digits might differ, and those steps are evidence, not proof.

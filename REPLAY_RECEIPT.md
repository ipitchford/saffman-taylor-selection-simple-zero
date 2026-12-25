# Release replay

The frozen candidate package (59 files plus its `SHA256SUMS`) was replayed once, from a fresh extraction of a ZIP of
those files, before the release was assembled. `run.sh` wrote only to a new output folder outside the extraction, and
the replay never ran in the repository tree.

The released files differ from the replayed bytes only as follows. Added: this receipt, `RESEARCH_GATES.json`,
`requirements.txt` and `.github/workflows/verify.yml`; the layout table of `README.md` and the file list of
`AI_INDEX.md` name them. At publication a short "Data and code availability" paragraph giving the version, the DOI and
the address of the GitHub repository was added before the references of `paper/main.tex`, and the PDF was rebuilt
from that source with three passes of `pdflatex` (pdfTeX 1.40.29, 15 pages, only the last page changed) and is shipped
as `paper/saffman-taylor-selection-simple-zero.pdf` in place of `paper/main.pdf`. `README.md` gained a citation
section with the DOI; `AI_INDEX.md`, `CLAIM_BINDING.md`, `CITATION.cff` and `.zenodo.json` gained the DOI and the
repository address; the references to the PDF in `README.md`, `AI_INDEX.md`, `PROVENANCE.md` and `licences/FONTS.txt`
name the new file. `SHA256SUMS` was regenerated and lists every file except itself. No program, comparator or
reference output changed: `code/`, `expected/`, `run.sh` and `verify_compare.py` are byte-identical to the replayed
files.

- Replayed ZIP (60 files): SHA-256 `0ba2a26cd9a1eadde05dd819df606ec6d5098c14dc426946c7aa424ded0ff228`.
- Started 2026-12-25T10:52:57Z; ended 2026-12-25T10:58:52Z (UTC).
- Machine: Apple M2, 8 cores, 16 GB, macOS 27.3; 1-minute load average 4.67 at the start and 4.81 at the end (other
  jobs were running).
- Interpreter: `python --version` printed `Python 3.13.5` (CPython); python-flint 0.9.0 (FLINT 3.6.0), mpmath 1.3.0,
  SymPy 1.14.0.
- Threads: `run.sh` sets the OpenMP, OpenBLAS, MKL, vecLib and NumExpr thread counts to 1 and runs one step at a time,
  each as `python -B -O`.
- Command: `PY=<that interpreter> OUT=<new folder outside the extraction> ./run.sh full`, timed with `/usr/bin/time -l`.

## Results

1. `SHA256SUMS` matched all 59 listed files before the run, and its own SHA-256 was that of the frozen candidate
   (`553e45f036867c014c1bc45243c6e8b9e4b5c43706513ef48fbe1a690f39995d`).
2. `./run.sh full` exited 0. All 14 steps ended with the expected exit status (the two negative controls with exit 1,
   as required), and the comparator printed `compared 14 file(s); mismatches: 0` and `COMPARISON: PASS`; the last line
   was `run.sh full: ALL STEPS AS EXPECTED`. The command took 354.7 s of wall time (352.0 s of user CPU); the main
   cover of [0, 1] took 318 s. The largest resident set reported by `/usr/bin/time -l` was 32.5 MB.
3. A separate comparison found more: 12 of the 14 outputs were byte-identical to their references, and the other two
   (`cover_partial_13over16_27over32.out` and `cover_main.out`) differ only in CPU-time fields, which the comparator
   masks; after those masks no line differs.
4. None of the 17 Python files of the package contains an `assert` statement, so no check is disabled by `python -O`.
5. The run changed no file of the extraction and wrote none there: the hashes of all extracted files were identical
   before and after it.

## Other runs

- Research CI on GitHub (`.github/workflows/verify.yml`: ubuntu-24.04, Python 3.13, the versions of
  `requirements.txt` installed from PyPI binary wheels) checks `SHA256SUMS` and runs `./run.sh quick` on an export of
  the committed tree at every push to main. CPU times are masked by the comparator.
- Before the push to GitHub the three steps of that workflow were run in `python:3.13-slim` containers (Python
  3.13.18, Debian 13, python-flint 0.9.0 with FLINT 3.6.0 from its manylinux wheels; linux/arm64 native and
  linux/amd64 emulated) on the tree as it was before the DOI and this receipt were added, with the released programs,
  comparator and reference outputs: in each container `SHA256SUMS` matched every file and `./run.sh quick` printed
  `compared 10 file(s); mismatches: 0` and `run.sh quick: ALL STEPS AS EXPECTED`; 7 of the 10 outputs were
  byte-identical to the references and the other 3 differ only in CPU-time fields.
- `ENVIRONMENT.md` gives the reference versions and `README.md` the timings of every mode. `run.sh extra` (consistency
  evidence) and `run.sh figure` produced their reference outputs when the package was made and were not rerun here.

This is a replay by the producer, not an independent reproduction.

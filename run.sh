#!/bin/bash
# run.sh MODE [--no-compare]
#   MODE quick : the lemma's constants certificate and its negative control, the arithmetic-semantics check, the
#                series fingerprint and the series identity test, the integration on [13/16, 27/32] (the part of
#                [0, 1] that contains the zero), the negative control of the integration (rho = 1e-3, must abort),
#                the refusal tests, and the comparator's own controls.                       (about 3 CPU-minutes)
#   MODE full  : everything in quick, plus the integration over all of [0, 1] that proves the main theorem, and
#                the bracket restated in a = 2^(1/3) C, and a compatibility check of that run against the two stored
#                consistency covers.                                                         (about 8 CPU-minutes)
#   MODE extra : consistency evidence, NOT part of the proof: a variant cover (other start radius, jet order,
#                precision, Taylor order and step factor), a cover along a second path, their compatibility with
#                the main cover, the soundness tests against an independent floating-point integrator, the
#                floating-point sanity checks of the lemma and an independent check of its constants.
#                                                                                          (about 30 CPU-minutes)
#   MODE figure: the floating-point data behind the paper's figure, and the figure.        (about 4 CPU-minutes)
# Each step's output is compared with expected/<name>.out by verify_compare.py (exact comparison of every line
# after masking CPU-time fields only).  --no-compare skips the comparison (used once, to produce expected/).
# Interpreter: PY must name a Python 3 with python-flint 0.9.0, mpmath and sympy (and matplotlib for the figure),
# for example   PY=/path/to/venv/bin/python ./run.sh quick
# Outputs go to $OUT (default: ./replay/MODE).  One process at a time, one thread.
# Exit status 0 only if every step ended with its expected exit status and the comparison found no mismatch.
set -u
MODE="${1:-quick}"
NOCMP="${2:-}"
case "$MODE" in quick|full|extra|figure) ;; *) echo "usage: run.sh quick|full|extra|figure [--no-compare]"; exit 2;; esac
HERE="$(cd "$(dirname "$0")" && pwd)"
PY="${PY:-python3}"
OUT="${OUT:-$HERE/replay/$MODE}"
LEM="$HERE/code/lemma"
INT="$HERE/code/integration"
FIG="$HERE/code/figure"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p "$OUT"
: > "$OUT/STATUS.txt"
: > "$OUT/TIMING.txt"
: > "$OUT/MANIFEST.txt"
FAIL=0

step() {  # step NAME EXPECTED_EXIT OUTFILE command...
  name="$1"; want="$2"; out="$3"; shift 3
  t0=$(date +%s)
  "$@" > "$OUT/$out" 2>&1
  got=$?
  t1=$(date +%s)
  if [ "$got" = "$want" ]; then verdict="as expected"; else verdict="UNEXPECTED"; FAIL=1; fi
  echo "$name | exit status $got | expected $want | $verdict" >> "$OUT/STATUS.txt"
  echo "$name | $((t1 - t0)) s" >> "$OUT/TIMING.txt"
  echo "$out" >> "$OUT/MANIFEST.txt"
  echo "[$MODE] $name: exit $got (expected $want), $((t1 - t0)) s"
}

COVER=("$INT/st_cover2.py" --R1 4 --R0 14 --N 75 --rho 1e-13 --rC 1/40 --m 4 --n 40 --k0 5)   # an array: paths may contain spaces

if [ "$MODE" = "quick" ] || [ "$MODE" = "full" ]; then
  # --- the sector lemma: constants in ball arithmetic (Theorems 1, 4, 5) and the negative control R1 = 37/10
  step "lemma constants" 0 lemma_constants.out "$PY" -B -O "$LEM/lemma_constants.py"
  step "lemma negative control R1 = 37/10 (must fail)" 1 lemma_negctl_R1_37over10.out "$PY" -B -O "$LEM/lemma_constants.py" --R1 37/10
  # --- the arithmetic the integrator relies on; the formal series
  step "ball-arithmetic semantics" 0 flint_semantics_check.out "$PY" -B -O "$INT/flint_semantics_check.py"
  step "series fingerprint N = 75" 0 series_fingerprint_N75.out "$PY" -B -O "$INT/series_fingerprint.py" 75
  step "series identity test (true series accepted, two perturbed series rejected)" 0 series_check_test.out "$PY" -B -O "$INT/series_check_test.py" "$INT"
  step "series cross-check (integrator series = lemma series in Q[C], k <= 90)" 0 series_crosscheck.out "$PY" -B -O "$INT/series_crosscheck.py"
  # --- the integration on the part of [0, 1] that contains the zero, and its negative control
  step "cover of [13/16, 27/32]" 0 cover_partial_13over16_27over32.out "$PY" -B -O "${COVER[@]}" --from 13/16 --to 27/32
  step "cover negative control rho = 1e-3 (must abort)" 1 cover_negctl_rho1e-3.out "$PY" -B -O "$INT/st_cover2.py" --R1 4 --R0 14 --N 75 --rho 1e-3 --rC 1/40 --m 4 --n 40 --k0 5 --from 0 --to 1/32 --maxk 6
  step "refusal tests" 0 refusal_tests.out "$PY" -B -O "$INT/refusal_tests.py"
fi

if [ "$MODE" = "full" ]; then
  # --- the certificate of the main theorem: all of [0, 1]
  step "cover of [0, 1] (main theorem)" 0 cover_main.out "$PY" -B -O "${COVER[@]}"
  step "the bracket in the variable a = 2^(1/3) C (outward rounding)" 0 bracket_in_a.out "$PY" -B -O "$INT/bracket_in_a.py" "$OUT/cover_main.out"
  step "main cover compatible with the stored variant cover" 0 compare_main_vs_variant.out "$PY" -B -O "$INT/compare_covers.py" "$OUT/cover_main.out" "$HERE/expected/cover_variant.out"
  step "main cover compatible with the stored second-path cover" 0 compare_main_vs_route2.out "$PY" -B -O "$INT/compare_covers.py" "$OUT/cover_main.out" "$HERE/expected/cover_route2.out"
fi

if [ "$MODE" = "extra" ]; then
  step "variant cover (rho 1e-11, m 5, 256 bits, order 48, step factor 0.3)" 0 cover_variant.out "$PY" -B -O "$INT/st_cover2.py" --R1 4 --R0 14 --N 75 --rho 1e-11 --rC 1/40 --m 5 --n 48 --prec 256 --vth 0.3 --k0 5
  step "second-path cover (ray to 6, arc at 6, real axis 6 -> 4; rho 1e-17)" 0 cover_route2.out "$PY" -B -O "$INT/st_cover2.py" --R1 6 --R0 14 --N 75 --rho 1e-17 --rC 1/40 --m 4 --n 40 --k0 5
  step "variant compatible with the stored main cover" 0 compare_variant_vs_main.out "$PY" -B -O "$INT/compare_covers.py" "$HERE/expected/cover_main.out" "$OUT/cover_variant.out"
  step "second path compatible with the stored main cover" 0 compare_route2_vs_main.out "$PY" -B -O "$INT/compare_covers.py" "$HERE/expected/cover_main.out" "$OUT/cover_route2.out"
  for t in A B D E; do
    step "soundness test $t (independent floating-point integrator)" 0 "soundness_$t.out" "$PY" -B -O "$INT/soundness_test.py" "$t"
  done
  step "lemma sanity checks (floating point)" 0 sanity_check.out "$PY" -B -O "$LEM/sanity_check.py"
  step "independent check of the lemma constants (floating point)" 0 independent_lemma_check.out "$PY" -B -O "$LEM/independent_lemma_check.py"
fi

if [ "$MODE" = "figure" ]; then
  step "figure data (floating point)" 0 figure_data.out "$PY" -B -O "$FIG/make_figure.py" --data-only
  step "figure" 0 figure_render.out "$PY" -B -O "$FIG/make_figure.py" --data "$OUT/figure_data.out" --cover "$HERE/expected/cover_main.out" --pdf "$OUT/figure_ImG4.pdf"
fi

if [ "$NOCMP" != "--no-compare" ]; then
  if [ "$MODE" = "quick" ] || [ "$MODE" = "full" ]; then
    step "comparator controls (doctored expected outputs must be rejected)" 0 comparator_controls.out "$PY" -B -O "$HERE/verify_compare.py" --controls "$HERE/expected" "$OUT/comparator_controls"
  fi
  "$PY" -B -O "$HERE/verify_compare.py" --compare "$HERE/expected" "$OUT" > "$OUT/COMPARISON.txt" 2>&1
  c=$?
  cat "$OUT/COMPARISON.txt" | tail -3
  if [ "$c" != "0" ]; then FAIL=1; fi
fi
if grep -q UNEXPECTED "$OUT/STATUS.txt"; then FAIL=1; fi
if [ "$FAIL" = "0" ]; then echo "run.sh $MODE: ALL STEPS AS EXPECTED"; else echo "run.sh $MODE: FAILED (see $OUT/STATUS.txt and COMPARISON.txt)"; fi
exit $FAIL

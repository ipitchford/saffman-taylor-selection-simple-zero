"""series_crosscheck.py -- the formal series used by the integrator is the series used by the lemma.

The lemma's constants (code/lemma/stlib.py) and the integrator's start boxes (code/integration/st_cert2.py) each
compute the coefficients g_k(C) of the formal solution G ~ sum g_k y^-k by their own recurrence, in exact rational
arithmetic.  This script compares the two lists polynomial by polynomial for k = 1..75 (and 76..90 as a margin).
Exit status 0 only if all are identical in Q[C]."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(1, os.path.join(os.path.dirname(HERE), 'lemma'))
import st_cert2 as S      # noqa: E402
import stlib as L         # noqa: E402

N = 90
w = S.series_polys(N)          # w[k-1] = g_k
g = L.series_polys(N)          # g[k], g[0] = 0
bad = [k for k in range(1, N + 1) if w[k - 1] != g[k]]
print('g_k from the integrator (st_cert2.series_polys) and from the lemma (stlib.series_polys), k = 1..%d' % N)
print('degree of g_75 in C: %d ; g_7 = %s' % (g[75].degree(), g[7]))
print('identical in Q[C] for k = 1..75: %s' % ('YES' if not [k for k in bad if k <= 75] else 'NO'))
print('identical in Q[C] for k = 1..%d: %s' % (N, 'YES' if not bad else 'NO, first difference at k = %d' % bad[0]))
sys.exit(0 if not bad else 1)

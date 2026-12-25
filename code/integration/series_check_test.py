import sys, time
sys.path.insert(0, sys.argv[1])
from flint import fmpq_poly, fmpq
import st_cert2 as S
t = time.time(); w = S.series_polys(75)
ok = S.series_selfcheck(w, 75); print('series self-check on the computed series, N = 75:', ok, '| %.1f s' % (time.time() - t))
bad = list(w); bad[40] = bad[40] + fmpq_poly([0, 0, 0, 0, 0, 0, fmpq(1, 7)])   # perturb g_41 by C^6/7
okb = S.series_selfcheck(bad, 75); print('series self-check on a series with g_41 perturbed by C^6/7:', okb)
# a perturbation invisible at C = 1/3 and C = 4/5 (vanishes there): (C - 1/3)(C - 4/5) * C^5
p = fmpq_poly([fmpq(-1, 3), 1]) * fmpq_poly([fmpq(-4, 5), 1]) * fmpq_poly([0, 0, 0, 0, 0, 1])
bad2 = list(w); bad2[60] = bad2[60] + p
okc = S.series_selfcheck(bad2, 75); print('series self-check on g_61 perturbed by (C-1/3)(C-4/5)C^5 (zero at C = 0, 1/3, 4/5):', okc)
sys.exit(0 if (ok and not okb and not okc) else 1)

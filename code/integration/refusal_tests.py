#!/usr/bin/env python
"""Refusal tests: the certificate must not certify when it should not.
 T1  start radius far too large (rho = 1e-6, 1e-3, 1e-1) on the path R0 = 14, R1 = 6: no sign may be certified
     unless it is true; a refusal (Fail) or sign '?' is expected.
 T2  start data with |G| tiny (1e-6): a movable singularity (G -> 0) lies within any admissible disc; a refusal is
     required.
 T3  start data on the leading-order local solution G = (9/2)^(1/3) (s - s*)^(2/3) (branch point where G = 0) with
     s* on the ray at distance 0.004 below the start point: the path runs into the singularity; refusal required.
 T4  a C-interval far too wide for the order used (R = 1/4 with m = 1): refusal or '?' expected.
Exit status 0 if every case behaved as required.

Bundle edition: a fifth group of cases (T5) exercised an earlier exploratory integrator that is not part
of this bundle; it is removed here.  Everything else is unchanged."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, acb, ctx
import st_cert2 as S
ctx.prec = 192
w = S.series_polys(90)
bad = 0
TRUE = {'0': ('-', '+'), '1': ('+', '+'), '0.815793753': ('?', '+')}    # true signs of Im G(4), Im dG/dC(4) (reference values)

def show(tag, f, must_refuse):
    global bad
    try:
        res = f()
        Sm = S.summarize(res)
        s1 = S.sgn(Sm['imG_lo'], Sm['imG_hi']); s2 = S.sgn(Sm['imH_lo'], Sm['imH_hi'])
        msg = 'returned: ImG(4) in [%s, %s] sign %s ; Im dG/dC(4) in [%s, %s] sign %s' % (Sm['imG_lo'].str(5, radius=False), Sm['imG_hi'].str(5, radius=False), s1,
                Sm['imH_lo'].str(5, radius=False), Sm['imH_hi'].str(5, radius=False), s2)
        outcome = (s1, s2)
    except S.Fail as e:
        msg = 'REFUSED (%s)' % e; outcome = None
    verdict = 'as required'
    if must_refuse and outcome is not None:
        verdict = 'NOT AS REQUIRED (a refusal was required)'; bad += 1
    print('%s -> %s  [%s]' % (tag, msg, verdict), flush=True)
    return outcome

for C in ('0', '1', '0.815793753'):
    for rho in ('1e-6', '1e-3', '1e-1'):
        out = show('T1 C=%s rho=%s (R0=14, R1=6)' % (C, rho), lambda: S.run(C, 0, rho, m=1, R0=14, R1=6, N=75, w=w, n=40), False)
        if out is not None:
            for got, true in zip(out, TRUE[C]):
                if got != '?' and got != true:
                    print('   WRONG SIGN CERTIFIED'); bad += 1
s0 = acb(arb(14).log(), arb.pi() / 3)
tiny = acb('1e-6')
show('T2 start data G = 1e-6, P = 1 at y0 (R0=14, R1=6)', lambda: S.run('0.5', 0, '1e-30', m=1, R0=14, R1=6, N=75, w=w, n=40,
     start_override=([tiny, acb(0)], [acb(1), acb(0)])), True)
a = (arb(9) / 2).root(3)
dist = arb('0.004')                       # s0 - s* = +0.004: the singularity is 0.004 further down the ray
G0 = acb(a * (dist.log() * 2 / 3).exp()); P0 = acb(a * 2 / 3 * (-dist.log() / 3).exp())
show('T3 start data on the local branch-point solution, singularity 0.004 ahead on the ray: G = %s, P = %s' % (G0.real.str(6), P0.real.str(6)),
     lambda: S.run('0.5', 0, '1e-30', m=1, R0=14, R1=6, N=75, w=w, n=40, start_override=([G0, acb(0)], [P0, acb(0)])), True)
out = show('T4 C-interval [1/4, 3/4] with m = 1 (R0=14, R1=6, rho=1e-20)', lambda: S.run('1/2', '1/4', '1e-20', m=1, R0=14, R1=6, N=75, w=w, n=40), False)
if out is not None and (out[0] != '?' or out[1] not in ('?', '+')):
    print('   UNEXPECTED CERTIFIED SIGN on [1/4, 3/4]'); bad += 1
print('refusal tests: %d case(s) not as required' % bad)
sys.exit(1 if bad else 0)

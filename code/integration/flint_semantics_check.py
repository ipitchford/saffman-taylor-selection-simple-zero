#!/usr/bin/env python
"""Checks of the python-flint behaviours the certificate relies on (exit 1 on any surprise).
All soundness properties are tested in EXACT rational arithmetic (Fractions built from man_exp), not with ball
comparisons.  Note: arb radii are 30-bit 'mag' numbers rounded up, so arb(0,1) is [-1-2^-29, 1+2^-29] (a superset of
[-1,1]), and a ball comparison against abs(z) is undecided at the working precision.  What the certificate needs
is the superset/upper-bound property, which is what is tested here."""
import sys, random
from fractions import Fraction
from flint import arb, acb, fmpz, ctx
ctx.prec = 192
bad = []
def chk(name, cond):
    print('%-88s %s' % (name, 'ok' if cond else 'UNEXPECTED'))
    if not cond: bad.append(name)
def Q(x):
    """exact Fraction of an arb with zero radius"""
    if not (x.rad() == 0): raise SystemExit('Q: not exact')
    man, ex = x.man_exp(); man = int(man); ex = int(ex)
    return Fraction(man) * (Fraction(2) ** ex)
def ends(x):
    return Q(x.lower()), Q(x.upper())

x = arb(1) / 3
lo, hi = ends(x)
chk('arb.lower()/upper() are exact numbers bracketing 1/3', lo <= Fraction(1, 3) <= hi and hi - lo < Fraction(1, 2 ** 185))
chk('mid - rad >= lower and mid + rad <= upper (exact)', Q(x.mid()) - Q(x.rad()) >= lo and Q(x.mid()) + Q(x.rad()) <= hi)
random.seed(7)
ok_abs = True; ok_mul = True; ok_add = True; ok_inv = True; worst = Fraction(0)
for t in range(400):
    a = Fraction(random.randint(-10 ** 9, 10 ** 9), random.randint(1, 10 ** 6)); b = Fraction(random.randint(-10 ** 9, 10 ** 9), random.randint(1, 10 ** 6))
    ra = Fraction(random.randint(0, 10 ** 6), 10 ** random.randint(3, 30)); rb = Fraction(random.randint(0, 10 ** 6), 10 ** random.randint(3, 30))
    A = arb(fmpz(a.numerator)) / arb(fmpz(a.denominator)) + arb(0, 1) * (arb(fmpz(ra.numerator)) / arb(fmpz(ra.denominator)))
    B = arb(fmpz(b.numerator)) / arb(fmpz(b.denominator)) + arb(0, 1) * (arb(fmpz(rb.numerator)) / arb(fmpz(rb.denominator)))
    (al, ah), (bl, bh) = ends(A), ends(B)
    if not (al <= a - ra and a + ra <= ah): ok_add = False
    z = acb(A, B)
    au = Q(z.abs_upper())
    m2 = max(al * al, ah * ah) + max(bl * bl, bh * bh)          # exact sup of |w|^2 over the box
    if not (au >= 0 and au * au >= m2): ok_abs = False
    if m2 > 0: worst = max(worst, (au * au - m2) / m2)
    P = A * B; pl, ph = ends(P)
    cands = [al * bl, al * bh, ah * bl, ah * bh]
    if not (pl <= min(cands) and max(cands) <= ph): ok_mul = False
    if al > 0 or ah < 0:
        I = 1 / A; il, ih = ends(I)
        if not (il <= min(1 / al, 1 / ah) and max(1 / al, 1 / ah) <= ih): ok_inv = False
chk('acb.abs_upper()^2 >= sup |w|^2 over the box, 400 random boxes (exact)', ok_abs)
print('     (largest relative excess of abs_upper^2 over the exact sup: %.3e)' % float(worst))
chk('ball product contains the exact product range, 400 random pairs (exact)', ok_mul)
chk('centre + arb(0,1)*radius contains [c - r, c + r], 400 cases (exact)', ok_add)
chk('ball reciprocal contains the exact range, when 0 is excluded (exact)', ok_inv)
u = arb(0, 1); ul, uh = ends(u)
chk('arb(0,1) contains [-1,1] (it is [-1-2^-29, 1+2^-29])', ul <= -1 and uh >= 1)
v = u * arb(0.25); vl, vh = ends(v)
chk('arb(0,1)*r contains [-r, r]', vl <= Fraction(-1, 4) and vh >= Fraction(1, 4))
chk('comparison of overlapping balls is False both ways', (not bool(arb(0, 1) <= arb(0.5))) and (not bool(arb(0, 1) >= arb(0.5))))
chk('comparison True only if certain: [0.3 +/- 0.1] < 0.5 True, < 0.35 False', bool(arb(0.3) + arb(0, 1) * arb(0.1) < arb(0.5)) and not bool(arb(0.3) + arb(0, 1) * arb(0.1) < arb(0.35)))
chk('comparison with nan is False', (not bool(arb('nan') > 0)) and (not bool(arb('nan') < 0)) and (not bool(arb('nan') <= arb(1))))
chk('is_finite false for nan/inf and for 1/box containing 0', (not arb('nan').is_finite()) and (not arb('inf').is_finite()) and (not (1 / acb(arb(0, 1), arb(0, 1))).is_finite()))
chk('acb.contains(0) for a box around 0, not for a box away from 0', acb(arb(0, 1), arb(0, 1)).contains(acb(0)) and not acb(arb(2, 1), arb(0, 1)).contains(acb(0)))
big = fmpz(3) ** 400
chk('arb(fmpz) exact for a 634-bit integer at 192 bits', arb(big).rad() == 0 and arb(big).man_exp()[0] == big)
chk('arb(float) is the exact double', arb(0.1).rad() == 0 and Q(arb(0.1)) == Fraction(0.1))
chk('exact 0 times ball is exact 0', (arb(0) * arb(0, 1)).rad() == 0 and bool(arb(0) * arb(0, 1) == 0))
chk('acb(0,-1)*arb has exact zero real part', (acb(0, -1) * x).real.rad() == 0 and bool((acb(0, -1) * x).real == 0))
chk('mid() has zero radius', acb(x, -x).mid().real.rad() == 0 and acb(x, -x).mid().imag.rad() == 0)
e = (acb(arb(1) / 7, arb(0, 1) * arb(0.001)) * 2).exp()
el, eh = ends(e.real)
ctx.prec = 600
E1 = (arb(2) / 7).exp(); E2 = E1 * (arb(0.002)).cos()        # exp(2/7) and exp(2/7) cos(0.002) to 600 bits
e1l, e1h = ends(E1); e2l, e2h = ends(E2)
ctx.prec = 192
chk('exp of a box: real part contains exp(2/7)cos(t) at t = 0 and t = 0.002 (600-bit reference, exact comparison)',
    el <= e2l and e1h <= eh)
# (exp(2/7) = 1.33071...)
print('surprises:', len(bad)); sys.exit(1 if bad else 0)

#!/usr/bin/env python
"""Soundness tests (NOT a proof): independently integrated solutions (indep.py: variable y,
fixed-step order-36 Taylor polyline, 256-bit floats, own series recurrence) started from perturbed data inside the
hypothesis ball must land inside the certified sets.
 A. st_cert2, single C (m = 1, R = 0): ratios in the Lohner coordinates of the final sets, |e_i| / r_i  (<= 1 needed),
    for (G, P) and for (dG/dC, dP/dC); perturbations: 4 linear probes, 4 adversarial phase choices built from the
    probes (they maximise each coordinate to first order), 4 random boundary points.
 B. st_cert2 on C-intervals (m >= 2): independent runs at 5 parameters across the interval with a C-dependent
    perturbation E(C) = rho u exp(i (C - Cj)) (satisfies the hypothesis with rC = 1); componentwise ratio against the
    boxes returned by values_at().
Exit status 1 if any ratio exceeds 1.

Bundle edition: a test C that exercised an earlier exploratory integrator (not part of this bundle) is
removed here.  Everything else is unchanged; the tests are evidence about the integrator, not part of the proof."""
import sys, os, random, time
sys.argv = [sys.argv[0]] + [a for a in sys.argv[1:]]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from flint import arb, acb, ctx
import st_cert2 as S
import indep
PREC_CERT = 256; PREC_REF = 256
rng = random.Random(20261225)
worst = {}; count = {}; violations = []

def note(cat, ratio, desc):
    count[cat] = count.get(cat, 0) + 1
    if cat not in worst or ratio > worst[cat][0]:
        worst[cat] = (ratio, desc)
    if not (ratio <= 1.0):
        violations.append((cat, ratio, desc))

def phase(z):
    a = float(abs(z).mid())
    return acb(1) if a == 0.0 else (z / abs(z)).conjugate()

def lohner_coords(setk, z):
    c, A, r = setk
    Ai = S.inv2(A)
    e = S.mv(Ai, [z[0] - c[0], z[1] - c[1]])
    return e, [float((abs(e[i]) / r[i]).mid()) for i in range(2)]

def y0_of(R0):
    return (acb(arb(R0).log(), arb.pi() / 3)).exp()

def test_A(Cs, R1, R0, rho, N, w, n):
    C = Fraction(Cs) if '/' in Cs else Fraction(S.Decimal(Cs))
    ctx.prec = PREC_CERT
    t0 = time.process_time()
    res = S.run(Cs, 0, rho, m=1, R0=R0, R1=R1, N=N, w=w, n=n)
    tc = time.process_time() - t0
    ctx.prec = PREC_REF
    rh = acb(arb(Fraction(S.Decimal(rho)).numerator) / arb(Fraction(S.Decimal(rho)).denominator))
    base = indep.start_values(C, N, y0_of(R0))
    def go(e):
        G, P, H, Q = indep.integrate(C, R0, R1, base[0] + rh * e[0], base[1] + rh * e[1], base[2] + rh * e[2], base[3] + rh * e[3])
        e0, r0 = lohner_coords(res['sets'][0], (G, P)); e1, r1 = lohner_coords(res['sets'][1], (H, Q))
        return (e0, e1), r0 + r1
    Z = acb(0); O = acb(1)
    probes = [(Z, Z, Z, Z), (O, Z, Z, Z), (Z, O, Z, Z), (Z, Z, O, Z), (Z, Z, Z, O)]
    out = [go(e) for e in probes]
    cen = out[0][0]
    # first-order response of each Lohner coordinate to each perturbation component
    L0 = [[out[1 + j][0][0][i] - cen[0][i] for j in range(2)] for i in range(2)]           # (G,P) coords wrt (e0,e1)
    L1 = [[out[1 + j][0][1][i] - cen[1][i] for j in range(4)] for i in range(2)]           # (H,Q) coords wrt e0..e3
    samples = []
    for i in range(2):
        samples.append(('adv(G,P) coord %d' % i, (phase(L0[i][0]), phase(L0[i][1]), Z, Z)))
        samples.append(('adv(H,Q) coord %d' % i, tuple(phase(L1[i][j]) for j in range(4))))
    for q in range(4):
        samples.append(('random boundary', tuple((acb(0, 1) * (2 * arb.pi() * rng.random())).exp() for _ in range(4))))
    allr = [('probe %d' % k, out[k][1]) for k in range(5)]
    for (tag, e) in samples:
        allr.append((tag, go(e)[1]))
    wr = 0.0
    for (tag, rr) in allr:
        desc = 'A st_cert2 C=%s R1=%s R0=%s rho=%s %s' % (Cs, R1, R0, rho, tag)
        note('A (G,P)', max(rr[0], rr[1]), desc); note('A (dG/dC,dP/dC)', max(rr[2], rr[3]), desc)
        wr = max(wr, max(rr))
    print('A C=%s R1=%s R0=%s rho=%s n=%d: %d samples, worst ratio (G,P) %.4f, (H,Q) %.4f  [cert %.1f s, total %.1f s]' % (
        Cs, R1, R0, rho, n, len(allr), max(max(rr[0], rr[1]) for _, rr in allr), max(max(rr[2], rr[3]) for _, rr in allr),
        tc, time.process_time() - t0), flush=True)

def box_ratio(box, z):
    d = z - box.mid()
    rr = []
    for (dv, rad) in ((d.real, box.real.rad()), (d.imag, box.imag.rad())):
        rr.append(float((abs(dv) / rad).mid()))
    return max(rr)

def test_B(Cjs, Rs, m, R1, R0, rho, N, w, n, rC='1', rate=1, tag='B'):
    """C-interval test.  Perturbation family E(C) = rho*u*exp(i*rate*(C - Cj)), |u| = 1, for G and for P separately;
    then |d^j E/dC^j|/j! = rho*rate^j/j! <= rho/rC^j when rate <= 1/rC, so the family lies in the hypothesis set."""
    Cj = Fraction(Cjs); R = Fraction(Rs)
    ctx.prec = PREC_CERT
    t0 = time.process_time()
    res = S.run(Cjs, Rs, rho, rC=rC, m=m, R0=R0, R1=R1, N=N, w=w, n=n)
    tc = time.process_time() - t0
    ctx.prec = PREC_REF
    rq = Fraction(S.Decimal(rho)); rh = acb(arb(rq.numerator) / arb(rq.denominator))
    if Fraction(rate) * Fraction(rC) > 1: raise SystemExit('test_B: rate*rC > 1, family outside the hypothesis set')
    wr = 0.0; ns = 0
    for fam in range(3):
        u = [(acb(0, 1) * (2 * arb.pi() * rng.random())).exp() for _ in range(2)]
        for fr in (Fraction(-1), Fraction(-1, 2), Fraction(0), Fraction(1, 2), Fraction(1)):
            C = Cj + fr * R; d = fr * R
            base = indep.start_values(C, N, y0_of(R0))
            ph = (acb(0, 1) * rate * (arb(d.numerator) / arb(d.denominator))).exp()       # exp(i rate (C - Cj))
            EG = rh * u[0] * ph; EP = rh * u[1] * ph
            G, P, H, Q = indep.integrate(C, R0, R1, base[0] + EG, base[1] + EP, base[2] + acb(0, 1) * rate * EG, base[3] + acb(0, 1) * rate * EP)
            ctx.prec = PREC_CERT
            Gb, Hb = S.values_at(res, arb(d.numerator) / arb(d.denominator))
            ctx.prec = PREC_REF
            r1 = box_ratio(Gb, G); r2 = box_ratio(Hb, H)
            desc = '%s st_cert2 Cj=%s R=%s m=%d R1=%s R0=%s rho=%s rC=%s rate=%s C=%s fam %d' % (tag, Cjs, Rs, m, R1, R0, rho, rC, rate, C, fam)
            note(tag + ' G over interval', r1, desc); note(tag + ' dG/dC over interval', r2, desc)
            wr = max(wr, r1, r2); ns += 1
    print('%s Cj=%s R=%s m=%d R1=%s R0=%s rho=%s rC=%s rate=%s: %d samples, worst box ratio %.3e  [cert %.1f s, total %.1f s]' % (
        tag, Cjs, Rs, m, R1, R0, rho, rC, rate, ns, wr, tc, time.process_time() - t0), flush=True)

def test_D(Cjs, Rs, m, R1, R0, rho, N, w, n, hstep=Fraction(1, 512)):
    """jet levels against Taylor coefficients in C of the reference solution (degree-8 interpolation of 9 runs
    at Cj + k*hstep, k = -4..4, started exactly on G_N, which lies in the hypothesis ball)"""
    Cj = Fraction(Cjs)
    ctx.prec = PREC_CERT
    res = S.run(Cjs, Rs, rho, rC=1, m=m, R0=R0, R1=R1, N=N, w=w, n=n)
    ctx.prec = PREC_REF
    vals = {}
    for k in range(-4, 5):
        C = Cj + k * hstep
        base = indep.start_values(C, N, y0_of(R0))
        vals[k] = indep.integrate(C, R0, R1, *base)[0]
    # Newton/Lagrange: coefficients of the interpolating polynomial in t = (C - Cj)/hstep via exact rational Vandermonde solve
    ks = list(range(-4, 5)); nn = len(ks)
    M = [[Fraction(k) ** j for j in range(nn)] for k in ks]
    # invert M exactly (Gauss-Jordan over Q)
    A = [row[:] + [Fraction(int(i == j)) for j in range(nn)] for i, row in enumerate(M)]
    for i in range(nn):
        piv = next(r for r in range(i, nn) if A[r][i] != 0)
        A[i], A[piv] = A[piv], A[i]
        pv = A[i][i]; A[i] = [x / pv for x in A[i]]
        for r in range(nn):
            if r != i and A[r][i] != 0:
                f = A[r][i]; A[r] = [x - f * y for x, y in zip(A[r], A[i])]
    Minv = [row[nn:] for row in A]
    for j in range(m + 1):
        coef = acb(0)
        for idx, k in enumerate(ks):
            q = Minv[j][idx] / hstep ** j
            coef += vals[k] * (arb(q.numerator) / arb(q.denominator))
        box = res['Gpt'][j] if j < m else res['Gm']
        r = box_ratio(box, coef)
        note('D jet level centre vs reference Taylor coefficient', r, 'D Cj=%s R=%s m=%d level %d' % (Cjs, Rs, m, j))
        print('D Cj=%s R=%s m=%d R1=%s R0=%s rho=%s: level %d  reference (1/j!) d^jG/dC^j(4) = %s ; box radius (re, im) = (%s, %s) ; ratio %.3e' % (
            Cjs, Rs, m, R1, R0, rho, j, coef.str(12), box.real.rad().str(3), box.imag.rad().str(3), r), flush=True)

def main():
    which = sys.argv[1] if len(sys.argv) > 1 else 'all'
    t0 = time.process_time()
    w = S.series_polys(100)
    # reference integrator self-consistency (step and order changed) and agreement with a tight certified run
    ctx.prec = PREC_REF
    C = Fraction(1, 2); b = indep.start_values(C, 75, y0_of(14))
    r1 = indep.integrate(C, 14, 6, *b, step=0.1, K=36); r2 = indep.integrate(C, 14, 6, *b, step=0.05, K=44)
    print('reference self-consistency (C=1/2, R0=14, R1=6): |G diff| = %s, |H diff| = %s' % (abs(r1[0] - r2[0]).str(3), abs(r1[2] - r2[2]).str(3)), flush=True)
    print('   reference: G(4) = %s' % r1[0].str(30)); print('              dG/dC(4) = %s' % r1[2].str(30), flush=True)
    if which in ('all', 'A'):
        for (R1, R0, rho, N, n) in (('6', '14', '1e-13', 75, 60), ('4', '14', '1e-9', 75, 40), ('5', '16', '1e-12', 93, 60), ('8', '14', '1e-17', 75, 60)):
            for Cs in ('0', '0.5', '0.815793753', '1'):
                test_A(Cs, R1, R0, rho, N, w, n)
    if which in ('all', 'B'):
        test_B('1/4', '1/128', 3, '6', '14', '1e-20', 75, w, 60)
        test_B('13/16', '1/128', 3, '6', '14', '1e-20', 75, w, 60)
        test_B('13/16', '1/256', 2, '6', '14', '1e-16', 75, w, 60)
        test_B('1/2', '1/64', 4, '5', '16', '1e-22', 93, w, 60)
    if which in ('all', 'E'):
        # the configuration of the main cover (original path: ray to 4, arc at 4; lemma row R0 = 14, N = 75; rC = 1/40)
        for Cjs in ('1/64', '33/64', '53/64', '63/64'):
            test_B(Cjs, '1/64', 4, '4', '14', '1e-13', 75, w, 40, rC='1/40', rate=40, tag='E')
        # and of the second route (ray to 6, arc at 6, real axis 6 -> 4)
        for Cjs in ('1/64', '53/64'):
            test_B(Cjs, '1/64', 4, '6', '14', '1e-17', 75, w, 40, rC='1/40', rate=40, tag='E2')
    if which in ('all', 'D'):
        test_D('1/2', '1/64', 4, '6', '14', '1e-30', 75, w, 60)
        test_D('13/16', '0', 3, '6', '14', '1e-30', 75, w, 60)
    print('\nSUMMARY (cpu %.0f s)' % (time.process_time() - t0))
    tot = 0
    for cat in sorted(count):
        print('  %-28s %4d comparisons, worst ratio %.6g  (%s)' % (cat, count[cat], worst[cat][0], worst[cat][1]))
    print('  violations (ratio > 1): %d' % len(violations))
    for v in violations[:20]:
        print('    ', v)
    sys.exit(1 if violations else 0)
main()

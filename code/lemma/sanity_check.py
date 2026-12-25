#!/usr/bin/env python
"""Numerical sanity checks for the sector lemma (the paper's Section 4).  NOT certificates: mpmath floating point (50 digits) and sympy.

A. sympy: the change of variables, the exact pair eta^(1/6) e^(+-eta), the splitting  F(psi_N+e)-F(psi_N) = L e - V e + Q(e).
B. the operator T reproduces a decaying test function:  T[L e_t] = e_t  for e_t = eta^-3 at points of Omega.
C. consistency of the line bounds at y0 = 14 e^(i pi/3) between truncation orders.
D. 50-digit Taylor integration of the equation from y0 = 14 e^(i pi/3) (start G_75) to points of D;
   comparison of |G0 - G_N| and |y d/dy (G0 - G_N)| with the certified bounds of the main set and of subdomain sets.
F. the Wiener norms against sampled maxima of |g_k|.
G. the start error of G_75 at 14 e^(i pi/3) and its C-derivative, measured by 60-digit integration from 20 e^(i pi/3),
   against the certified delta0, delta1, rho_real.
Run:  OMP_NUM_THREADS=1 $PY sanity_check.py > sanity_check.out   (see run.sh)
Exit status 1 if any comparison goes the wrong way.
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from flint import arb, fmpq, ctx
import lemma_constants as LC
from stlib import q2arb, up

mp.mp.dps = 50
BAD = []


def note(ok, text):
    print(('   [ok]  ' if ok else '   [BAD] ') + text)
    if not ok:
        BAD.append(text)


def partA():
    import sympy as sp
    print('== A. symbolic identities (sympy) ==')
    y, C = sp.symbols('y C', positive=True)
    G = sp.Function('G')(y)
    eta = 2 * sp.sqrt(2) / 3 * y ** sp.Rational(3, 2)
    deta = sp.diff(eta, y)
    psi = y * G - 1
    p1 = sp.diff(psi, y) / deta
    p2 = sp.diff(p1, y) / deta
    F = p2 - p1 / (3 * eta) + sp.Rational(4, 9) * (1 + psi) / eta ** 2 + ((1 + psi) ** -2 - 1) / 2 \
        - 2 * C / (3 ** sp.Rational(4, 3) * eta ** sp.Rational(4, 3))
    Res = y * sp.diff(y * sp.diff(G, y), y) + G ** -2 - y ** 2 - C
    note(sp.simplify(F - Res / (2 * y ** 2)) == 0, 'F(psi) = Res / (2 y^2)  with psi = y G - 1, eta = (2 sqrt2/3) y^(3/2)')
    e = sp.symbols('eta', positive=True)
    for sgn in (1, -1):
        w = e ** sp.Rational(1, 6) * sp.exp(sgn * e)
        Lw = sp.diff(w, e, 2) - sp.diff(w, e) / (3 * e) - (1 - sp.Rational(7, 36) / e ** 2) * w
        note(sp.simplify(Lw) == 0, 'L[eta^(1/6) exp(%+d eta)] = 0' % sgn)
    w1 = e ** sp.Rational(1, 6) * sp.exp(-e); w2 = e ** sp.Rational(1, 6) * sp.exp(e)
    note(sp.simplify(w1 * sp.diff(w2, e) - sp.diff(w1, e) * w2 - 2 * e ** sp.Rational(1, 3)) == 0, 'Wronskian psi1 psi2\' - psi1\' psi2 = 2 eta^(1/3)')
    pn, ee, e1, e2 = sp.symbols('psiN e e1 e2')
    lhs = e2 - e1 / (3 * e) + sp.Rational(4, 9) * ee / e ** 2 + ((1 + pn + ee) ** -2 - (1 + pn) ** -2) / 2
    Le = e2 - e1 / (3 * e) - (1 - sp.Rational(7, 36) / e ** 2) * ee
    V = (1 + pn) ** -3 - 1 - 1 / (4 * e ** 2)
    Q = ((1 + pn + ee) ** -2 - (1 + pn) ** -2) / 2 + (1 + pn) ** -3 * ee
    note(sp.simplify(lhs - (Le - V * ee + Q)) == 0, 'F(psi_N + e) - F(psi_N) = L e - V e + Q(e)')
    note(sp.simplify(sp.diff(Q, ee, 2) - 3 * (1 + pn + ee) ** -4) == 0 and Q.subs(ee, 0) == 0 and sp.simplify(sp.diff(Q, ee).subs(ee, 0)) == 0,
         'Q(0) = Q\'(0) = 0, Q\'\'(e) = 3 (1 + psi_N + e)^-4')


def partA2():
    print('== A2. the series recurrence of stlib against a separately written recurrence (the form used by the integrator) ==')
    from flint import fmpq_poly
    from stlib import series_polys
    N = 80
    g = series_polys(N)
    Cp = fmpq_poly([0, 1]); w = [fmpq_poly([1])]; u = [fmpq_poly([1]), fmpq_poly([0]), Cp]
    for n in range(1, N):
        while len(u) <= n:
            j = len(u) - 3
            u.append(-(j + 1) ** 2 * w[j])
        acc = fmpq_poly([0])
        for i in range(1, n + 1):
            acc += (fmpq(n - i) + fmpq(i, 2)) * u[i] * w[n - i]
        w.append(-acc / n)
    note(all(w[k - 1] == g[k] for k in range(1, N + 1)), 'g_k identical in Q[C] for k = 1..%d' % N)
    note(str(g[5]) == '3/8*x^2' and str(g[6]) == '(-3)*x', 'g5 = 3 C^2/8, g6 = -3 C')


def partB():
    print('== B. T[L e_t] = e_t for e_t = eta^-3  (T f(eta) = -int_0^inf (eta/(eta+is))^(1/6) sin(s) f(eta+is) ds) ==')
    def ft(t):
        return (12 + 1 + mp.mpf(7) / 36) * t ** -5 - t ** -3
    for eta0 in (mp.mpc(7.3, 0), mp.mpc(0, 7.3), mp.mpc(5, 5.5), mp.mpc(-2, 7.2), mp.mpc(8, -0.9)):
        integrand = lambda s: (eta0 / (eta0 + 1j * s)) ** (mp.mpf(1) / 6) * ft(eta0 + 1j * s)
        # split sin into exponentials and rotate nothing: use quadosc on the oscillatory integral
        val = -mp.quadosc(lambda s: integrand(s) * mp.sin(s), [0, mp.inf], omega=1)
        err = abs(val - eta0 ** -3) / abs(eta0 ** -3)
        note(err < mp.mpf(10) ** -8, 'eta = %s: relative difference %s' % (mp.nstr(eta0, 5), mp.nstr(err, 3)))


# ---------------------------------------------------------------- series evaluation in mpmath
def mp_coeffs(g):
    out = []
    for poly in g:
        out.append([mp.mpf(int(cq.p)) / mp.mpf(int(cq.q)) for cq in poly.coeffs()])
    return out


def gk(co, k, C):
    acc = mp.mpc(0)
    for cj in reversed(co[k]):
        acc = acc * C + cj
    return acc


def series_G(co, N, y, C):
    """G_N and y dG_N/dy."""
    G = mp.mpc(0); P = mp.mpc(0)
    u = 1 / y; uk = mp.mpc(1)
    for k in range(1, N + 1):
        uk *= u
        t = gk(co, k, C) * uk
        G += t; P += -k * t
    return G, P


def taylor_step(G0, P0, s0, h, C, K=40):
    a = [G0, P0]
    I = [1 / G0]
    E0 = mp.exp(2 * s0)
    Ek = E0
    W = []
    for k in range(K - 1):
        if k > 0:
            acc = mp.mpc(0)
            for j in range(1, k + 1):
                acc += a[j] * I[k - j]
            I.append(-acc / a[0])
            Ek = Ek * 2 / k
        Wk = mp.mpc(0)
        for j in range(k + 1):
            Wk += I[j] * I[k - j]
        rhs = Ek - Wk + (C if k == 0 else 0)
        a.append(rhs / ((k + 1) * (k + 2)))
    Gn = mp.mpc(0); Pn = mp.mpc(0)
    for k in range(len(a) - 1, -1, -1):
        Gn = Gn * h + a[k]
    for k in range(len(a) - 1, 0, -1):
        Pn = Pn * h + k * a[k]
    return Gn, Pn


def integrate(G, P, s_from, s_to, C, hmax):
    n = int(mp.ceil(abs(s_to - s_from) / hmax))
    h = (s_to - s_from) / n
    s = s_from
    for i in range(n):
        G, P = taylor_step(G, P, s, h, C)
        s += h
    return G, P


def partCD():
    S = LC.Setup(80, fmpq(1, 20))
    tau = fmpq(1, 8); gam = fmpq(3, 10)
    co = mp_coeffs(S.g)
    cfac = mp.mpf(2) * mp.sqrt(2) / 3
    print('== C. line bounds at y0 = 14 exp(i pi/3) against differences of truncations (|G_75 - G_N| <= bound_N + bound_75) ==')
    y0 = 14 * mp.exp(1j * mp.pi / 3)
    d75 = LC.constants(S, 75, fmpq(14), tau, gam, line=True)
    b75 = float(up(d75['emax'] / 14))
    for C in (mp.mpf(0), mp.mpf('0.5'), mp.mpf(1), mp.mpc('0.5', '0.55'), mp.mpf('-0.05')):
        G75, P75 = series_G(co, 75, y0, C)
        for N in (20, 40, 60, 70):
            dd = LC.constants(S, N, fmpq(14), tau, gam, line=True)
            if dd is None or not dd.get('closes', False):
                note(False, 'line set N = %d closes' % N); continue
            b0 = float(up(dd['emax'] / 14))
            b1 = b0 * (1.5 * float(dd['rho'].mid()) + 1.25)
            GN, PN = series_G(co, N, y0, C)
            d0 = abs(G75 - GN); d1 = abs(P75 - PN)
            note(d0 <= b0 + b75 and d1 <= b1 + 80 * b75, 'C = %s, N = %d: |G_75 - G_N| = %s (bound %s, ratio %s);  |y d/dy| = %s (bound %s)'
                 % (mp.nstr(C, 4), N, mp.nstr(d0, 3), mp.nstr(mp.mpf(b0), 3), mp.nstr(b0 / d0, 3), mp.nstr(d1, 3), mp.nstr(mp.mpf(b1), 3)))

    print('== D. 50-digit integration from y0 = 14 exp(i pi/3) (start G_75) against the certified region bounds ==')
    dm = LC.constants(S, 11, fmpq(39, 10), tau, gam, line=False)
    Me = float(dm['Me'].mid()); q = float(dm['q'].mid()); rho1 = float(dm['rho'].mid())
    subs = {}
    for Rr, N in ((fmpq(5), 16), (fmpq(6), 20), (fmpq(8), 32)):
        dd = LC.constants(S, N, Rr, tau, gam, line=False)
        subs[float(Rr.p) / float(Rr.q)] = (N, float(dd['Me'].mid()), float(dd['q'].mid()), float(dd['rho'].mid()))

    def compare(tag, y, G, P, C):
        eta = cfac * y ** mp.mpf('1.5')
        m = abs(eta) if eta.imag >= 0 else eta.real
        sets = [(11, Me, q, rho1)] + [v for (R, v) in subs.items() if m >= v[3] * (1 + 1e-12)]
        for (N, MeN, qN, rhoN) in sets:
            GN, PN = series_G(co, N, y, C)
            b0 = MeN * float(m) ** (-qN) / float(abs(y))
            b1 = b0 * (1.5 * float(abs(eta)) + 1.25)
            d0 = abs(G - GN); d1 = abs(P - PN)
            note(d0 <= b0 and d1 <= b1, '%s  N = %d: |G0 - G_N| = %s <= %s (ratio %s);  |y d/dy(G0 - G_N)| = %s <= %s (ratio %s)'
                 % (tag, N, mp.nstr(d0, 3), mp.nstr(mp.mpf(b0), 3), mp.nstr(b0 / d0, 3), mp.nstr(d1, 3), mp.nstr(mp.mpf(b1), 3), mp.nstr(b1 / d1, 3)))

    Cs = (mp.mpf(0), mp.mpf('0.5'), mp.mpf('0.8158'), mp.mpf(1), mp.mpf('1.05'), mp.mpf('-0.05'), mp.mpc('0.5', '0.55'), mp.mpc('0.5', '-0.55'))
    th = mp.pi / 3
    for C in Cs:
        t0 = time.time()
        print('  C = %s' % mp.nstr(C, 6))
        G, P = series_G(co, 75, y0, C)
        s = mp.log(14) + 1j * th
        res = {}
        for hmax in (mp.mpf('0.02'), mp.mpf('0.0125')):
            Gc, Pc, sc = G, P, s
            pts = {}
            for R in (8, 6, 5, mp.mpf('3.9')):
                s2 = mp.log(R) + 1j * th
                Gc, Pc = integrate(Gc, Pc, sc, s2, C, hmax); sc = s2
                pts['ray |y|=%s' % mp.nstr(R, 3)] = (mp.exp(sc), Gc, Pc)
            # arcs at |y| = 3.9
            Gu, Pu = integrate(Gc, Pc, sc, mp.log(mp.mpf('3.9')) + 1j * (th + mp.mpf('0.2')), C, hmax)
            pts['|y|=3.9, arg = pi/3+0.2'] = (mp.mpf('3.9') * mp.exp(1j * (th + mp.mpf('0.2'))), Gu, Pu)
            Ga, Pa = integrate(Gc, Pc, sc, mp.log(mp.mpf('3.9')) + 1j * th / 2, C, hmax)
            pts['|y|=3.9, arg = pi/6'] = (mp.mpf('3.9') * mp.exp(1j * th / 2), Ga, Pa)
            Gr, Pr = integrate(Ga, Pa, mp.log(mp.mpf('3.9')) + 1j * th / 2, mp.log(mp.mpf('3.9')), C, hmax)
            pts['real y = 3.9'] = (mp.mpf('3.9'), Gr, Pr)
            # below the real axis, in the lower sector: y = 3.93 exp(-0.08 i)
            sl = mp.log(mp.mpf('3.93')) - mp.mpf('0.08') * 1j
            Gl, Pl = integrate(Gr, Pr, mp.log(mp.mpf('3.9')), sl, C, hmax)
            pts['y = 3.93 exp(-0.08i)'] = (mp.exp(sl), Gl, Pl)
            Gx, Px, sx = Gr, Pr, mp.log(mp.mpf('3.9'))
            for R in (4, 5, 6, 8):
                s2 = mp.log(R)
                Gx, Px = integrate(Gx, Px, sx, s2, C, hmax); sx = s2
                pts['real y = %d' % R] = (mp.mpf(R), Gx, Px)
            res[hmax] = pts
        keys = list(res[mp.mpf('0.02')].keys())
        worst = max(abs(res[mp.mpf('0.02')][k][1] - res[mp.mpf('0.0125')][k][1]) for k in keys)
        print('   largest difference of G between the two step sizes: %s' % mp.nstr(worst, 3))
        for k in keys:
            yk, Gk, Pk = res[mp.mpf('0.0125')][k]
            compare('   ' + k, yk, Gk, Pk, C)
        if C.imag == 0:
            yk, Gk, Pk = res[mp.mpf('0.0125')]['real y = 4']
            print('   G0(4) = %s %s i   (Re G0(4) * 4 = %s)' % (mp.nstr(Gk.real, 12), mp.nstr(Gk.imag, 8), mp.nstr(4 * Gk.real, 8)))
        print('   (%.1f s)' % (time.time() - t0))


def partE():
    print('== E. coefficient bounds of the main set and of the line set (R0 = 14, N = 75) at sample points ==')
    print('   (200 digits here: Res_75 at |y| = 42 is of size 1e-53, below 50-digit working precision; a first run at 50 digits')
    print('    can report a spurious excess there)')
    mp.mp.dps = 200
    S = LC.Setup(80, fmpq(1, 20))
    tau = fmpq(1, 8); gam = fmpq(3, 10)
    co = mp_coeffs(S.g)
    cfac = mp.mpf(2) * mp.sqrt(2) / 3
    for (N, R, line) in ((11, fmpq(39, 10), False), (75, fmpq(14), True)):
        dd = LC.constants(S, N, R, tau, gam, line=line)
        M = float(dd['M'].mid()); v = float(dd['v'].mid()); P2 = float(dd['P2'].mid())
        Rf = mp.mpf(int(R.p)) / int(R.q)
        worst = [0, 0, 0]
        for C in (mp.mpf(0), mp.mpf('0.5'), mp.mpf(1), mp.mpf('1.05'), mp.mpf('-0.05'), mp.mpc('0.5', '0.55'), mp.mpc('0.5', '-0.55'),
                  mp.mpc('0.5') + mp.mpf('0.55') * mp.exp(1j * mp.mpf('0.7'))):
            for rr in (1, mp.mpf('1.1'), mp.mpf('1.5'), 3):
                for ang in (0, mp.pi / 6, mp.pi / 3, mp.pi / 3 + mp.mpf('0.2')):
                    if line and ang != mp.pi / 3:
                        continue
                    y = Rf * rr * mp.exp(1j * ang)
                    # psi_N, residual from the definition  Res = sum k^2 g_k y^-k + y^2 [(1+psi_N)^-2 - 1] - C
                    u = 1 / y; uk = mp.mpc(1); psiN = mp.mpc(0); lin = mp.mpc(0)
                    for k in range(1, N + 1):
                        uk *= u
                        gg = gk(co, k, C)
                        lin += k * k * gg * uk
                        if k >= 2:
                            psiN += gg * uk * y
                    Res = lin + y ** 2 * ((1 + psiN) ** -2 - 1) - C
                    eta = cfac * y ** mp.mpf('1.5')
                    V = (1 + psiN) ** -3 - 1 - 1 / (4 * eta ** 2)
                    r1 = abs(Res) * abs(y) ** (N - 2) / M
                    r2 = abs(V) * abs(eta) ** (mp.mpf(4) / 3) / v
                    r3 = abs(psiN) * abs(y) ** 2 / P2
                    worst = [max(worst[0], r1), max(worst[1], r2), max(worst[2], r3)]
        note(worst[0] <= 1 and worst[1] <= 1 and worst[2] <= 1,
             'N = %d, R = %s: max over samples of |Res_N||y|^(N-2)/M = %s, |V||eta|^(4/3)/v = %s, |psi_N||y|^2/P2 = %s'
             % (N, R, mp.nstr(worst[0], 4), mp.nstr(worst[1], 4), mp.nstr(worst[2], 4)))
    mp.mp.dps = 50


def partF():
    print('== F. Wiener norms gbar_k against sampled maxima of |g_k(C)| ==')
    S = LC.Setup(80, fmpq(1, 20))
    co = mp_coeffs(S.g)
    for k in (11, 30, 45, 60, 75):
        gb = mp.mpf(int(S.gbar[k].p)) / mp.mpf(int(S.gbar[k].q))
        mreal = max(abs(gk(co, k, mp.mpf(j) / 200)) for j in range(201))
        mdisc = max(abs(gk(co, k, mp.mpf('0.5') + mp.mpf('0.55') * mp.exp(2j * mp.pi * j / 720))) for j in range(720))
        note(mreal <= gb and mdisc <= gb, 'k = %d: gbar_k / max_[0,1]|g_k| = %s,  gbar_k / max over 720 points of |C - 1/2| = 11/20 = %s'
             % (k, mp.nstr(gb / mreal, 4), mp.nstr(gb / mdisc, 4)))


def partG():
    print('== G. the start error at y0 = 14 exp(i pi/3):  G0 from 60-digit integration down the ray from 20 exp(i pi/3)')
    print('      (start G_126 there, certified error <= 3.2e-38), against the certified delta0, delta1, rho_real of (R0, N) = (14, 75) ==')
    mp.mp.dps = 60
    S = LC.Setup(130, fmpq(1, 20))
    tau = fmpq(1, 8); gam = fmpq(3, 10)
    co = mp_coeffs(S.g)
    d75 = LC.constants(S, 75, fmpq(14), tau, gam, line=True)
    del0 = up(d75['emax'] / 14)
    del1 = up(d75['emax'] / 14 * (arb(3) / 2 * d75['rho'] + arb(5) / 4))
    del0 = mp.mpf(float(del0)); del1 = mp.mpf(float(del1))
    rho_real = 20 * del1
    th = mp.pi / 3
    y20 = 20 * mp.exp(1j * th); y14 = 14 * mp.exp(1j * th)
    s20 = mp.log(20) + 1j * th; s14 = mp.log(14) + 1j * th

    def err(C, hmax):
        G, P = series_G(co, 126, y20, C)
        G, P = integrate(G, P, s20, s14, C, hmax)
        G75, P75 = series_G(co, 75, y14, C)
        return G - G75, P - P75

    nC = 12; r = mp.mpf(1) / 40
    for C0 in (mp.mpf(0), mp.mpf('0.5'), mp.mpf('0.8158'), mp.mpf(1), mp.mpc('0.5', '0.525')):
        e0, e1 = err(C0, mp.mpf('0.0125'))
        f0, f1 = err(C0, mp.mpf('0.02'))
        step = max(abs(e0 - f0), abs(e1 - f1))
        note(abs(e0) <= del0 and abs(e1) <= del1 and step <= abs(e0) / 1000,
             'C = %s: |G0 - G_75| = %s <= delta0 = %s (ratio %s);  |y d/dy(G0 - G_75)| = %s <= delta1 = %s (ratio %s);  step-size difference %s'
             % (mp.nstr(C0, 5), mp.nstr(abs(e0), 3), mp.nstr(del0, 3), mp.nstr(del0 / abs(e0), 3),
                mp.nstr(abs(e1), 3), mp.nstr(del1, 3), mp.nstr(del1 / abs(e1), 3), mp.nstr(step, 2)))
        if C0.imag != 0:
            continue
        # C-derivatives by the trapezoidal rule on the Cauchy integral over |C - C0| = 1/40 (nC and 2 nC points)
        ders = []
        for n in (nC, 2 * nC):
            a0 = mp.mpc(0); a1 = mp.mpc(0)
            for j in range(n):
                w = mp.exp(2j * mp.pi * j / n)
                x0, x1 = err(C0 + r * w, mp.mpf('0.0125'))
                a0 += x0 / w; a1 += x1 / w
            ders.append((a0 / (n * r), a1 / (n * r)))
        (c0, c1), (b0, b1) = ders
        agree = max(abs(c0 - b0), abs(c1 - b1))
        note(abs(b0) <= rho_real and abs(b1) <= rho_real and agree <= abs(b0) / 1000,
             'C = %s: |d/dC (G0 - G_75)| = %s, |y d/dy d/dC (G0 - G_75)| = %s, both <= rho_real = %s (ratios %s, %s);  %d- and %d-point rules differ by %s'
             % (mp.nstr(C0, 5), mp.nstr(abs(b0), 3), mp.nstr(abs(b1), 3), mp.nstr(rho_real, 3),
                mp.nstr(rho_real / abs(b0), 3), mp.nstr(rho_real / abs(b1), 3), nC, 2 * nC, mp.nstr(agree, 2)))
    mp.mp.dps = 50


if __name__ == '__main__':
    t0 = time.time()
    partA()
    partA2()
    partB()
    partE()
    partF()
    partG()
    partCD()
    print('total %.1f s' % (time.time() - t0))
    if BAD:
        print('SANITY CHECK: %d comparison(s) went the wrong way' % len(BAD))
        sys.exit(1)
    print('SANITY CHECK: all comparisons consistent with the bounds (uncertified floating-point evidence)')
    sys.exit(0)

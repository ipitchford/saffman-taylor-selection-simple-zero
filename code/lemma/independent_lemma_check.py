# Independent check of the sector lemma (written separately from lemma_constants.py; mpmath, 60 digits; NOT interval arithmetic: evidence, not proof).
# Part A: own series recurrence (exact, sympy) and own evaluation of the main-set constants of Theorem 1 and 5.
# Part B: own Taylor integration of G_ss = e^{2s} + C - G^-2 (s = ln y) from 20 e^{i pi/3}, compared with the
#         lemma's bounds at sample points of D, and the three signs at y = 4.
# No assert statements; problems are counted and give a non-zero exit.
import sys
import sympy as sp
from mpmath import mp, mpf, mpc, pi, sqrt, exp, log, gamma, cos, atan, fabs, re, im, factorial
mp.dps = 60
bad = 0
def check(name, ok, detail=''):
    global bad
    if not ok: bad += 1
    print(('[ok]   ' if ok else '[FAIL] ') + name + ('  ' + detail if detail else ''))

# ---------- Part A: exact series in Q[C] ----------
Cs = sp.Symbol('C')
def series_polys(N):
    g = {1: sp.Integer(1)}
    for m in range(1, N):                      # determine g_{m+1}
        p = [sp.Integer(0)] + [g.get(i + 1, sp.Integer(0)) for i in range(1, m + 1)]   # p_i = g_{i+1}, i = 1..m (g_{m+1} := 0)
        w = [sp.Integer(1)]                    # w = 1/(1+p)
        for k in range(1, m + 1):
            w.append(sp.expand(-sum(p[i]*w[k - i] for i in range(1, k + 1))))
        am0 = sp.expand(sum(w[i]*w[m - i] for i in range(0, m + 1)))                  # [u^m] (1+p)^-2 with g_{m+1} = 0
        rhs = am0 + (m - 2)**2*g.get(m - 2, sp.Integer(0)) - (Cs if m == 2 else 0)
        g[m + 1] = sp.expand(rhs/2)
    return g
N = 11
g = series_polys(13)
check('g3 = -C/2, g4 = 1/2, g5 = 3C^2/8, g6 = -3C, g7 = 35/8 - 5C^3/16',
      all(sp.expand(a - b) == 0 for a, b in [(g[3], -Cs/2), (g[4], sp.Rational(1, 2)), (g[5], 3*Cs**2/8), (g[6], -3*Cs),
                                             (g[7], sp.Rational(35, 8) - 5*Cs**3/16)]))
Dd = sp.Symbol('D')
def wnorm(poly):
    q = sp.Poly(sp.expand(poly.subs(Cs, sp.Rational(1, 2) + Dd)), Dd)
    return sum(abs(c)*sp.Rational(11, 20)**(mon[0]) for mon, c in zip(q.monoms(), q.coeffs()))
gb = {k: wnorm(g[k]) for k in range(1, 14)}
R1 = mpf(39)/10
c = mpf(3)**(mpf(2)/3)/2
rho = lambda R: 2*sqrt(mpf(2))/3*R**mpf('1.5')
def mpq(x): return mpf(int(sp.numer(x)))/mpf(int(sp.denom(x)))
gbm = {k: mpq(gb[k]) for k in gb}
P2 = sum(gbm[k]*R1**(3 - k) for k in range(3, N + 1))
Pmax = P2/R1**2
# residual majorant M_N(R): A_m = [x^m] (1 - Pbar(x))^-2, Pbar(x) = sum_{k=2}^N gbar_k x^{k-1}
x = 1/R1
Pbar = sum(gbm[k]*x**(k - 1) for k in range(2, N + 1))
pb = [mpf(0)] + [gbm[k + 1] for k in range(1, N)]          # coefficient of x^k is gbar_{k+1}, k = 1..N-1
w = [mpf(1)]
for k in range(1, N):
    w.append(sum(pb[i]*w[k - i] for i in range(1, min(k, N - 1) + 1)))    # 1/(1 - Pbar): w_k = sum p_i w_{k-i}
A = [sum(w[i]*w[m - i] for i in range(0, m + 1)) for m in range(0, N)]
M = sum(j**2*gbm[j]*R1**(N - 2 - j) for j in range(N - 2, N + 1)) + R1**N*((1 - Pbar)**-2 - sum(A[m]*R1**-m for m in range(0, N)))
a = M*c**-N/2
rho1 = rho(R1); q = mpf(2*N)/3 - 1
tau = mpf(1)/8; gam = mpf(3)/10
def Bp(p): return sqrt(pi)*gamma((p - 1)/2)/(2*gamma(p/2))
def Kf(p): return max((1/rho1 + (1 + tau**2)**(mpf(1)/12)*(Bp(p) + tau))/2, cos(gam)**(-p/2)/(p - 1))
v = 3*P2*c**-2/(1 - Pmax)**3 + rho1**(-mpf(2)/3)/4
lam1 = v*rho1**(-mpf(1)/3)*Kf(q + mpf(4)/3)
F0 = a*Kf(q + 1)
Me = mpf('4788.87')
mu = 1 - Pmax - Me*rho1**-q
n = 3*Kf(2*q)*rho1**(1 - q)/(2*mu**4)
lam = lam1 + 2*n*Me
kappa = P2 + Me*rho1**(mpf(4)/3 - q)*c**2
print('own values: P2 %s  Pmax %s  M %s  a %s  v %s' % (mp.nstr(P2, 8), mp.nstr(Pmax, 8), mp.nstr(M, 8), mp.nstr(a, 8), mp.nstr(v, 8)))
print('            Kf(q+1) %s  Kf(q+4/3) %s  Kf(2q) %s  lam1 %s  F0 %s  mu %s  n %s  lam %s  kappa %s'
      % tuple(mp.nstr(z, 8) for z in (Kf(q + 1), Kf(q + mpf(4)/3), Kf(2*q), lam1, F0, mu, n, lam, kappa)))
printed = {'P2': (P2, '0.801724'), 'Pmax': (Pmax, '0.0527103'), 'M': (M, '14638.5'), 'a': (a, '4752.34'), 'v': (v, '2.68242'),
           'Kf(q+1)': (Kf(q + 1), '0.390770'), 'Kf(q+4/3)': (Kf(q + mpf(4)/3), '0.383710'), 'Kf(2q)': (Kf(2*q), '0.319119'),
           'lam1': (lam1, '0.531519'), 'F0': (F0, '1857.05'), 'n': (n, '1.63386e-5'), 'lam': (lam, '0.688004'), 'kappa': (kappa, '1.0584')}
for k, (val, pr) in printed.items():
    check('own %s <= printed bound %s and within 1e-4 relative of it' % (k, pr), val <= mpf(pr)*(1 + mpf('1e-9')) and fabs(val/mpf(pr) - 1) < mpf('1e-4'), mp.nstr(val, 10))
check('(H1) Pmax < 1, (H2) mu > 0', Pmax < 1 and mu > 0, 'mu = ' + mp.nstr(mu, 8))
check('(H3) F0 + lam1 Me + n Me^2 <= Me', F0 + lam1*Me + n*Me**2 <= Me, mp.nstr(F0 + lam1*Me + n*Me**2, 10) + ' <= 4788.87')
check('(H4) lam < 1', lam < 1)
# The script chooses Me = F0/(1 - lam1) * 1.01^k, the first k for which (H3) holds; 4788.87 is its printed (padded) value.
Me2 = F0/(1 - lam1); kk = 0
while not (F0 + lam1*Me2 + 3*Kf(2*q)*rho1**(1 - q)/(2*(1 - Pmax - Me2*rho1**-q)**4)*Me2**2 <= Me2) and kk < 200:
    Me2 *= mpf('1.01'); kk += 1
check('own Me (same selection rule, k = %d) <= printed 4788.87' % kk, Me2 <= mpf('4788.87'), mp.nstr(Me2, 9))
check('own Me (3/(2 sqrt 2))^q <= 6953.70 and, with the factor (1+tau^2)^(q/2), <= 7310',
      Me2*(3/(2*sqrt(mpf(2))))**q <= mpf('6953.70') and Me2*(3/(2*sqrt(mpf(2))))**q*(1 + tau**2)**(q/2) <= 7310,
      mp.nstr(Me2*(3/(2*sqrt(mpf(2))))**q, 9) + ' ; with the printed 4788.87: ' + mp.nstr(Me*(3/(2*sqrt(mpf(2))))**q, 9))
check('sector inclusions: (2/3) atan(1/8) >= 0.0829 and (2/3)(pi/2 + 3/10) = pi/3 + 1/5',
      2*atan(tau)/3 >= mpf('0.0829') and fabs(2*(pi/2 + gam)/3 - (pi/3 + mpf(1)/5)) < mpf('1e-50'))

# ---------- Part B: own numerical solution ----------
def series_num(Cv, Nn):
    gg = [mpc(0)]*(Nn + 2); gg[1] = mpc(1)
    for m in range(1, Nn):
        p = [mpc(0)] + [gg[i + 1] for i in range(1, m)] + [mpc(0)]
        w = [mpc(1)]
        for k in range(1, m + 1):
            w.append(-sum(p[i]*w[k - i] for i in range(1, k + 1)))
        am0 = sum(w[i]*w[m - i] for i in range(0, m + 1))
        gg[m + 1] = (am0 + (m - 2)**2*(gg[m - 2] if m >= 3 else 0) - (Cv if m == 2 else 0))/2
    return gg
def Gser(gg, y, Nn):
    """G_N and y dG_N/dy"""
    u = 1/y
    return sum(gg[k]*u**k for k in range(1, Nn + 1)), sum(-k*gg[k]*u**k for k in range(1, Nn + 1))
def step(G, Gh, s0, d, h, Cv, order=34):
    """one Taylor step of G'' = d^2 (e^{2 s} + C - G^-2), s = s0 + d*t, t from 0 to h; returns (G, dG/dt) at t = h"""
    acoef = [G, Gh]; inv = [1/G]; e0 = exp(2*s0)
    for k in range(0, order - 1):
        if k >= 1:
            inv.append(-inv[0]*sum(acoef[i]*inv[k - i] for i in range(1, k + 1)))
        wk = sum(inv[i]*inv[k - i] for i in range(0, k + 1))
        ek = e0*(2*d)**k/factorial(k)
        acoef.append(d*d*(ek + (Cv if k == 0 else 0) - wk)/((k + 2)*(k + 1)))
    Gn = sum(acoef[k]*h**k for k in range(len(acoef)))
    Gd = sum(k*acoef[k]*h**(k - 1) for k in range(1, len(acoef)))
    return Gn, Gd
def travel(G, Gs, s_from, s_to, Cv, hmax=mpf('0.01')):
    """integrate along the straight segment of the s-plane from s_from to s_to; Gs = dG/ds"""
    L = fabs(s_to - s_from)
    if L == 0: return G, Gs
    d = (s_to - s_from)/L; nst = int(L/hmax) + 1; h = L/nst; s = s_from
    Gh = Gs*d
    for _ in range(nst):
        G, Gh = step(G, Gh, s, d, h, Cv); s = s + d*h
    return G, Gh/d
def solve_points(Cv):
    NS = 100; gg = series_num(Cv, NS); g11 = gg
    y0 = 20*exp(1j*pi/3); G, Gs = Gser(gg, y0, NS)
    out = {}
    s = log(y0); th = pi/3
    def rec(label, y, G, Gs):
        G11, G11s = Gser(g11, y, 11)
        out[label] = (y, G, Gs, fabs(G - G11), fabs(Gs - G11s))
    for r in (8, 5, 4, mpf('3.9')):
        s2 = log(mpf(r)) + 1j*th; G, Gs = travel(G, Gs, s, s2, Cv); s = s2
        rec('ray r=%s' % mp.nstr(mpf(r), 3), exp(s), G, Gs)
        if r == 4: G4, Gs4, s4 = G, Gs, s
    Gr, Grs, sr = G, Gs, s                                  # at 3.9 e^{i pi/3}
    s2 = log(mpf('3.9')) + 1j*(pi/3 + mpf(1)/5); Ga, Gas = travel(Gr, Grs, sr, s2, Cv); rec('arc 3.9, arg pi/3+0.2', exp(s2), Ga, Gas)
    s2 = log(mpf('3.9')) + 1j*pi/6; Ga, Gas = travel(Gr, Grs, sr, s2, Cv); rec('arc 3.9, arg pi/6', exp(s2), Ga, Gas)
    s3 = log(mpf('3.9')) + 0j; Ga, Gas = travel(Ga, Gas, s2, s3, Cv); rec('real 3.9', exp(s3), Ga, Gas)
    s2 = log(mpf(4)) + 0j; Gb, Gbs = travel(G4, Gs4, s4, s2, Cv); rec('real 4 (arc |y|=4)', exp(s2), Gb, Gbs)
    s5 = log(mpf('3.93')) - mpf('0.08')*1j; Gc, Gcs = travel(Gb, Gbs, s2, s5, Cv); rec('3.93 e^{-0.08 i}', exp(s5), Gc, Gcs)
    return out
worst = mpf(0); worstd = mpf(0)
ImG4 = {}
for Cv in (mpf(0), mpf('0.5'), mpf('0.8158'), mpf(1), mpf('1.05'), mpf('-0.05'), mpc('0.5', '0.55'), mpc('0.5', '-0.55')):
    pts = solve_points(Cv)
    for lab, (y, G, Gs, e0, e1) in pts.items():
        ay = fabs(y); bound = (mpf('7310') if im(y) < 0 else mpf('6953.70'))*ay**mpf('-10.5')
        boundd = (sqrt(mpf(2))*ay**mpf('1.5') + mpf(5)/4)*bound
        r0 = e0/bound; r1 = e1/boundd
        worst = max(worst, r0); worstd = max(worstd, r1)
        if not (r0 <= 1 and r1 <= 1):
            check('bound at %s, C = %s' % (lab, mp.nstr(Cv, 5)), False, 'ratios %s %s' % (mp.nstr(r0, 4), mp.nstr(r1, 4)))
    y, G, Gs, e0, e1 = pts['real 4 (arc |y|=4)']
    ImG4[Cv] = G
    if im(Cv) == 0 and 0 <= Cv <= 1:
        check('C = %s: Re G0(4) >= 0.925/4 and |4 G0(4) - 1| <= 1.0584/16' % mp.nstr(Cv, 5), re(G) >= mpf('0.925')/4 and fabs(4*G - 1) <= mpf('1.0584')/16,
              'G0(4) = %s' % mp.nstr(G, 12))
print('largest ratio actual/bound over all sample points: value %s, derivative %s' % (mp.nstr(worst, 4), mp.nstr(worstd, 4)))
check('all sampled |G0 - G_11| and |y d/dy (G0 - G_11)| are below the bounds of Theorem 1', worst <= 1 and worstd <= 1)
print('Im G0(4; C): C=0 %s ; C=1 %s ; C=0.8158 %s' % (mp.nstr(im(ImG4[mpf(0)]), 8), mp.nstr(im(ImG4[mpf(1)]), 8), mp.nstr(im(ImG4[mpf("0.8158")]), 8)))
check('Im G0(4; 0) < 0 < Im G0(4; 1)', im(ImG4[mpf(0)]) < 0 and im(ImG4[mpf(1)]) > 0)
# slope near the zero by a centred difference, and the zero by a secant step
hC = mpf('1e-4'); Ca = mpf('0.8158') - hC; Cb = mpf('0.8158') + hC
Ia = im(solve_points(Ca)['real 4 (arc |y|=4)'][1]); Ib = im(solve_points(Cb)['real 4 (arc |y|=4)'][1])
slope = (Ib - Ia)/(2*hC); zero = mpf('0.8158') - im(ImG4[mpf('0.8158')])/slope
print('d/dC Im G0(4; C) near 0.8158 (centred difference): %s ; zero by one secant step: %s' % (mp.nstr(slope, 8), mp.nstr(zero, 10)))
check('slope positive and zero inside (0.815393752, 0.816198751)', slope > 0 and mpf('0.815393752') < zero < mpf('0.816198751'))
print('problems:', bad)
sys.exit(1 if bad else 0)

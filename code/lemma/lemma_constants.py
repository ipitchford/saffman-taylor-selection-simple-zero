#!/usr/bin/env python
"""Ball-arithmetic evaluation of every constant and inequality used in the sector lemma (the paper's Theorems 1, 4 and 5;
labelled A1, A3 and A4 in the output).

Run:  OMP_NUM_THREADS=1 $PY lemma_constants.py [--R1 37/10] > lemma_constants.out   (see run.sh)
Exit status 0 only if every inequality is certain in ball arithmetic (python-flint arb); otherwise 1.
No assert statements.  Notation follows the paper (Section 4):
  c = 3^(2/3)/2, eta = (2 sqrt2/3) y^(3/2), rho(R) = (2 sqrt2/3) R^(3/2), q = 2N/3 - 1,
  gbar_k = Wiener norm of g_k on the disc |C - 1/2| <= 1/2 + r_C,
  M      : |Res_N(y)| <= M |y|^-(N-2) for |y| >= R,
  a      = M c^-N / 2                      (|r_N| <= a |eta|^-(q+1)),
  P2     = sum_{k=3..N} gbar_k R^(3-k)     (|psi_N| <= P2 |y|^-2),   Pmax = P2 / R^2,
  v      = 3 P2 c^-2 / (1 - Pmax)^3 + rho^(-2/3) / 4          (|V| <= v |eta|^(-4/3)),
  Kf(p)  = max( (1/rho + k6 (B_p + tau)) / 2 , cos(gamma)^(-p/2) / (p - 1) )   [region]   or   1/(p-1)  [line],
  lam1   = v rho^(-1/3) Kf(q + 4/3),   F0 = a Kf(q + 1),
  mu     = 1 - Pmax - Me rho^-q,       nl = 3 Kf(2q) rho^(1-q) / (2 mu^4),
  (H3)   F0 + lam1 Me + nl Me^2 <= Me,      (H4)   lam = lam1 + 2 nl Me < 1.
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, fmpq, ctx
from stlib import series_polys, wiener_norms, majorant_A, residual_M, B_const, q2arb, up

ctx.prec = 256
FAIL = []


def check(name, cond):
    ok = bool(cond)
    print(('   [ok]   ' if ok else '   [FAIL] ') + name)
    if not ok:
        FAIL.append(name)
    return ok


def fm(x, n=6):
    """plain decimal (rounded to nearest) -- used only for quantities that are not bounds."""
    return arb(x).str(n, radius=False)


def f(x, n=6):
    """decimal string that is >= x: the value is inflated by 10^-(n-1) before rounding to n digits."""
    return (arb(arb(x).upper()) * (1 + arb(10) ** (-(n - 1)))).str(n, radius=False)


def fdn(x, n=6):
    """decimal string that is <= x (x > 0)."""
    return (arb(arb(x).lower()) * (1 - arb(10) ** (-(n - 1)))).str(n, radius=False)


def fx(x, n=30):
    """the value the script computes with, to n significant digits (rounded to nearest, no padding)."""
    return arb(x).str(n, radius=False)


def print_unrounded(d, tau, extra):
    """Revision 2: the unpadded values of the main set, so that every printed last digit can be reproduced."""
    print('   -- the same quantities as the script holds them (30 significant digits, rounded to nearest, NOT padded).')
    print('      Each is the upper end point of a 256-bit ball (mu: lower end point); the 6-digit figures above are these')
    print('      values times (1 + 1e-5) (lower bounds: times (1 - 1e-5)), rounded to 6 digits.')
    print('      rho1 = (2 sqrt2/3) R1^(3/2) = %s   (midpoint of the ball; radius < 1e-70)' % fx(d['rho'].mid()))
    print('      q    = 2N/3 - 1 = %s' % fx(d['q'].mid()))
    for key, name in (('M', 'M   '), ('tail', 'tail'), ('a', 'a   '), ('P2', 'P2  '), ('Pmax', 'Pmax'), ('v', 'v   '),
                      ('K1', 'Kf(q+1)  '), ('K43', 'Kf(q+4/3)'), ('K2q', 'Kf(2q)   '), ('lam1', 'lam1'), ('F0', 'F0  ')):
        print('      %s <= %s' % (name, fx(arb(d[key]).upper())))
    print('      Me   =  %s   (the number M_e of Theorem 1: F0/(1 - lam1) = %s rounded up, then %d times'
          % (fx(d['Me'], 40), fx(d['Me_base']), d['Me_steps']))
    print('              multiplied by 1.01 and rounded up; a 256-bit number, printed here to 40 digits)')
    print('      emax = Me rho1^-q <= %s' % fx(arb(d['emax']).upper()))
    print('      mu   = 1 - Pmax - emax >= %s' % fx(arb(d['mu']).lower()))
    print('      nl   = 3 Kf(2q) rho1^(1-q) / (2 mu^4) <= %s' % fx(arb(d['nl']).upper()))
    print('      lam  = lam1 + 2 nl Me <= %s' % fx(arb(d['lam']).upper()))
    for name, val in extra:
        print('      %s <= %s' % (name, fx(arb(val).upper())))


C_CONST = arb(3) ** (arb(2) / 3) / 2          # c
ETA_FAC = 2 * arb(2).sqrt() / 3               # 2 sqrt2 / 3


def rho_of(R):
    return ETA_FAC * q2arb(R) ** arb(1.5)


class Setup:
    """series and majorants for one value of r_C, cached per N."""
    def __init__(self, Nmax, rC):
        self.rC = rC
        self.rad = fmpq(1, 2) + rC
        self.g = series_polys(Nmax)
        self.gbar = wiener_norms(self.g, self.rad)
        self.Acache = {}

    def A(self, N):
        if N not in self.Acache:
            self.Acache[N] = majorant_A(self.gbar[:N + 1], N)
        return self.Acache[N]


def constants(S, N, R, tau, gam, line, Me_factor=None, quiet=False, label=''):
    """Evaluate all constants for |y| >= R (R fmpq).  Returns dict or None if a hypothesis is not certain."""
    out = {}
    res = residual_M(S.gbar[:N + 1], S.A(N), N, R)
    if res[0] is None:
        return None
    M, Pb, tl = res
    Rb = q2arb(R)
    rho = rho_of(R)
    a = up(M * C_CONST ** (-N) / 2)
    P2 = arb(0)
    for k in range(3, N + 1):
        P2 += q2arb(S.gbar[k]) * Rb ** (3 - k)
    P2 = up(P2)
    Pmax = up(P2 / Rb ** 2)
    if not (Pmax < 1):
        return None
    v = up(3 * P2 * C_CONST ** (-2) / (1 - Pmax) ** 3 + rho ** (-arb(2) / 3) / 4)
    q = arb(2 * N) / 3 - 1
    k6 = (1 + q2arb(tau) ** 2) ** (arb(1) / 12)
    cosg = q2arb(gam).cos()

    def Kf(p):
        if line:
            return up(1 / (p - 1))
        k1 = up((1 / rho + k6 * (B_const(p) + q2arb(tau))) / 2)
        k2 = up(cosg ** (-p / 2) / (p - 1))
        return k1 if (k1 > k2) else (k2 if (k2 >= k1) else up(k1 + k2))   # last branch: undecided, take a safe bound

    K1 = Kf(q + 1)
    K43 = Kf(q + arb(4) / 3)
    K2q = Kf(2 * q)
    lam1 = up(v * rho ** (-arb(1) / 3) * K43)
    F0 = up(a * K1)
    if not (lam1 < 1):
        out.update(dict(N=N, lam1=lam1, closes=False, why='lam1 >= 1 not excluded'))
        return out
    # choose Me: smallest on a geometric grid above F0/(1-lam1) for which (H3) is certain
    Me = up(F0 / (1 - lam1))
    Me_base = Me
    found = False
    for it in range(400):
        Me = up(Me * arb('1.01'))
        emax = up(Me * rho ** (-q))
        mu = 1 - Pmax - emax
        if not (mu > 0):
            break
        nl = up(3 * K2q * rho ** (1 - q) / (2 * mu ** 4))
        if F0 + lam1 * Me + nl * Me ** 2 <= Me:
            found = True
            break
    if not found:
        out.update(dict(N=N, lam1=lam1, closes=False, why='(H3) not certain for any Me on the grid'))
        return out
    lam = up(lam1 + 2 * nl * Me)
    out.update(dict(N=N, R=R, rho=rho, q=q, M=M, tail=tl, a=a, P2=P2, Pmax=Pmax, v=v, K1=K1, K43=K43, K2q=K2q,
                    lam1=lam1, F0=F0, Me=Me, emax=emax, mu=arb(mu.lower()), nl=nl, lam=lam,
                    Me_base=Me_base, Me_steps=it + 1,
                    closes=bool(lam < 1) and bool(q > 1)))
    return out


def print_set(d, title):
    print(title)
    print('   N = %d, R = %s, rho = %s, q = %s' % (d['N'], d['R'], fm(d['rho'], 12), fm(d['q'], 8)))
    print('   M <= %s  (nonlinear tail part <= %s),  a <= %s' % (f(d['M']), f(d['tail']), f(d['a'])))
    print('   P2 <= %s, Pmax <= %s, v <= %s' % (f(d['P2']), f(d['Pmax']), f(d['v'])))
    print('   Kf(q+1) <= %s, Kf(q+4/3) <= %s, Kf(2q) <= %s' % (f(d['K1']), f(d['K43']), f(d['K2q'])))
    print('   lam1 <= %s, F0 <= %s, Me = %s, emax = Me rho^-q <= %s, mu >= %s, nl <= %s, lam <= %s'
          % (f(d['lam1']), f(d['F0']), f(d['Me']), f(d['emax']), fdn(d['mu']), f(d['nl']), f(d['lam'])))


def main():
    t0 = time.time()
    print('lemma_constants.py   python-flint arb, prec %d bits' % ctx.prec)
    rC = fmpq(1, 20)
    tau = fmpq(1, 8)
    gam = fmpq(3, 10)
    S = Setup(180, rC)
    print('printed bounds are rounded outwards (upper bounds up, lower bounds down): a 6-digit upper bound is the value')
    print('held by the script times (1 + 1e-5), rounded to 6 digits; the unpadded main-set values follow the main set')
    print('series g_1..g_180 computed exactly in Q[C];  r_C = %s (disc |C - 1/2| <= %s), tau = tan(beta1) = %s, gamma = %s'
          % (rC, S.rad, tau, gam))
    print('first coefficients: g1..g7 =', ', '.join(str(S.g[k]) for k in range(1, 8)))

    # ------------------------------------------------------------------ Theorem A1, main parameter set
    print('\n== A1 main set (region Omega(rho1), all C in the disc) ==')
    R1 = fmpq(39, 10)
    Nmain = 11
    if '--R1' in sys.argv:                       # negative control only: e.g. --R1 37/10 must exit 1
        num, den = sys.argv[sys.argv.index('--R1') + 1].split('/')
        R1 = fmpq(int(num), int(den))
        print('NEGATIVE-CONTROL RUN with R1 = %s (not the lemma\'s parameter set)' % R1)
    d = constants(S, Nmain, R1, tau, gam, line=False)
    main_ok = d is not None and d.get('closes', False)
    if main_ok:
        print_set(d, 'main set:')
    check('A1 main set: Pmax < 1, mu > 0, (H3), (H4) lam < 1, q > 1   [R1 = %s, N = %d]' % (R1, Nmain), main_ok)
    if not main_ok:
        print('FAILED'); sys.exit(1)
    dm = d
    q = dm['q']; rho1 = dm['rho']; Rb = q2arb(R1)
    # bounds for G on D:  |G0 - G_N| <= Me m^-q / |y|,   |y d/dy (G0 - G_N)| <= Me m^-q (3|eta|/2 + 5/4) / |y|
    E_up = up(dm['Me'] * (1 / ETA_FAC) ** q)       # |G0 - G_N| <= E_up |y|^-(N - 1/2) on the upper part (m = |eta|)
    print('   upper part of D (Im eta >= 0):  |G0 - G_N| <= %s * |y|^-(N-1/2),  N - 1/2 = %s' % (f(E_up), fm(arb(Nmain) - arb(1) / 2)))
    low_fac = up((1 + q2arb(tau) ** 2) ** (q / 2))     # (cos beta1)^-q : m(eta)^-q <= low_fac |eta|^-q on the lower sector
    print('   lower sector (Im eta < 0): m^-q <= (1+tau^2)^(q/2) |eta|^-q, factor <= %s;  so on all of D  |G0 - G_N| <= %s * |y|^-(N-1/2)'
          % (f(low_fac), f(up(E_up * low_fac))))
    check('uniform constant: Me (3/(2 sqrt2))^q (1+tau^2)^(q/2) <= 7310', E_up * low_fac <= 7310)
    print_unrounded(dm, tau, (('Me (3/(2 sqrt2))^q                 ', E_up),
                              ('(1+tau^2)^(q/2)                    ', low_fac),
                              ('Me (3/(2 sqrt2))^q (1+tau^2)^(q/2) ', up(E_up * low_fac)),
                              ('bound at |y| = R1: emax / R1       ', up(dm['emax'] / Rb)),
                              ('emax (3 rho1/2 + 5/4) / R1         ', up(dm['emax'] * (arb(1.5) * rho1 + arb(1.25)) / Rb))))
    print('   at |y| = R1: |G0 - G_N| <= %s,  |y d/dy(G0 - G_N)| <= %s'
          % (f(up(dm['emax'] / Rb)), f(up(dm['emax'] * (arb(1.5) * rho1 + arb(1.25)) / Rb))))
    th1 = (arb(2) / 3) * q2arb(tau).atan()
    th2 = arb.pi() / 3 + (arb(2) / 3) * q2arb(gam)
    Rflat = Rb * (1 + q2arb(tau) ** 2) ** (arb(1) / 3)          # R1 / cos(beta1)^(2/3)
    print('   theta1 = (2/3) atan(tau) >= %s, theta2 = pi/3 + (2/3) gamma >= %s, R1 / cos(beta1)^(2/3) <= %s'
          % (fdn(th1, 8), fdn(th2, 8), f(up(Rflat), 8)))
    check('the sector { |y| >= 3.921, -theta1 <= arg y <= theta2 } lies in D  (3.921 >= R1 / cos(beta1)^(2/3))', arb('3.921') > Rflat)
    check('y = 4 (eta = 16 sqrt2/3) is an interior point of D:  rho(4) > rho1', rho_of(fmpq(4)) > rho1)

    # ------------------------------------------------------------------ A4 real-axis tail
    print('\n== A4 real-axis tail (real y >= R1) ==')
    kappa_U = up(dm['P2'] + dm['Me'] * rho1 ** (arb(4) / 3 - q) * C_CONST ** 2)
    print('   kappa_U = P2 + Me rho1^(4/3-q) c^2 <= %s   (all C in the disc: |y G0 - 1| <= kappa_U / y^2)' % f(kappa_U))
    check('q >= 4/3', q >= arb(4) / 3)
    check('kappa_U / R1^2 < 1  (so Re G0 > 0 on [R1, inf))', kappa_U / Rb ** 2 < 1)
    check('kappa_U <= 1.2', kappa_U <= arb('1.2'))
    check('kappa_U / 16 <= 0.075  (Re G0 >= 0.925 / y for y >= 4)', kappa_U / 16 <= arb('0.075'))
    dCbound = up((1 + kappa_U / Rb ** 2) / (Rb * q2arb(rC)))
    print('   |dG0/dC| <= (1 + kappa_U/R1^2) / (R1 r_C) <= %s  for real C in [0,1], real y >= R1 (Cauchy on |C - C0| <= r_C)' % f(dCbound))
    print('      unpadded (30 digits): kappa_U <= %s,  (1 + kappa_U/R1^2)/(R1 r_C) <= %s' % (fx(kappa_U), fx(dCbound)))

    # ------------------------------------------------------------------ smallest R1 on a grid (what limits R1)
    print('\n== which R1 close (same r_C, tau, gamma; best N in 6..16) ==')
    for Rtry in (fmpq(40, 10), fmpq(39, 10), fmpq(38, 10), fmpq(37, 10), fmpq(36, 10), fmpq(35, 10), fmpq(30, 10)):
        best = None
        why = {}
        for N in range(6, 17):
            dd = constants(S, N, Rtry, tau, gam, line=False)
            if dd is not None and dd.get('closes', False):
                if best is None or dd['lam'] < best['lam']:
                    best = dd
            elif dd is not None:
                why[N] = (f(dd['lam1'], 4), dd.get('why', ''))
        if best is not None:
            print('   R1 = %s : closes, best N = %d, lam1 <= %s, lam <= %s, emax <= %s'
                  % (Rtry, best['N'], f(best['lam1'], 4), f(best['lam'], 4), f(best['emax'], 4)))
            if Rtry == fmpq(38, 10):
                check('the hypotheses of Theorem A1 also hold with R1 = 19/5 (N = %d)' % best['N'], True)
        else:
            print('   R1 = %s : does not close for N = 6..16;  (N: lam1, reason) %s' % (Rtry, '; '.join('%d: %s, %s' % (k, w[0], w[1]) for k, w in sorted(why.items()))))

    # ------------------------------------------------------------------ region bounds with larger N on subdomains |y| >= R
    print('\n== eps_N on the subdomains D_R = D cap {m(eta) >= rho(R)}:  |G0 - G_N| <= Me m^-q / |y| ==')
    print('   (N chosen to minimise the bound at |y| = R among those that close)')
    for Rr in (fmpq(39, 10), fmpq(5), fmpq(6), fmpq(8), fmpq(10), fmpq(12), fmpq(14)):
        best = None
        Nhi = min(170, int(1.6 * float(Rr) ** 1.5) + 6)
        for N in range(6, Nhi + 1):
            dd = constants(S, N, Rr, tau, gam, line=False)
            if dd is not None and dd.get('closes', False):
                val = up(dd['emax'] / q2arb(Rr))
                if best is None or val < best[0]:
                    best = (val, dd)
        if best is None:
            check('subdomain R = %s closes for some N' % Rr, False)
            continue
        val, dd = best
        rr = dd['rho']
        print('   R = %s: N = %d, lam <= %s, |G0 - G_N| <= %s and |y d/dy(G0 - G_N)| <= %s at |y| = R; decay |y|^-(N-1/2) above'
              % (Rr, dd['N'], f(dd['lam'], 4), f(val, 4), f(up(dd['emax'] * (arb(1.5) * rr + arb(1.25)) / q2arb(Rr)), 4)))

    # ------------------------------------------------------------------ A3 start enclosures on the ray arg y = pi/3
    print('\n== A3 start enclosures at y0 = R0 exp(i pi/3)  (line version on eta = i s, s >= rho(R0); Kf(p) = 1/(p-1)) ==')
    print('   delta0 = Me rho0^-q / R0 >= |G0 - G_N|;   delta1 = delta0 (3 rho0/2 + 5/4) >= |y d/dy (G0 - G_N)|;')
    print('   rho_real = delta1 / r_C  bounds all four quantities for real C in [0,1];')
    print('   rho_cplx = 2 delta1 / r_C bounds them for complex C with dist(C,[0,1]) <= r_C/2 = 1/40.')
    targets = {}
    for R0 in (fmpq(10), fmpq(12), fmpq(14), fmpq(16), fmpq(18), fmpq(20), fmpq(24)):
        Rb0 = q2arb(R0)
        # index before the least term of the majorant series  gbar_k R0^-k
        kmin = None; vmin = None
        for k in range(4, 180):
            val = q2arb(S.gbar[k]) / Rb0 ** k
            if vmin is None or val < vmin:
                vmin = val; kmin = k
        Nopt = kmin - 1
        for N in (sorted(set([75, Nopt])) if R0 >= 14 else [Nopt]):
            dd = constants(S, N, R0, tau, gam, line=True)
            okk = dd is not None and dd.get('closes', False)
            if not okk:
                check('A3 line set R0 = %s, N = %d closes' % (R0, N), False)
                continue
            rr = dd['rho']
            delta0 = up(dd['emax'] / Rb0)
            delta1 = up(delta0 * (arb(1.5) * rr + arb(1.25)))
            rho_real = up(delta1 / q2arb(rC))
            rho_cplx = up(2 * delta1 / q2arb(rC))
            term = up(q2arb(S.gbar[N + 1]) / Rb0 ** (N + 1))
            print('   R0 = %s, N = %d%s: lam <= %s, Me <= %s, delta0 <= %s, delta1 <= %s, rho_real <= %s, rho_cplx <= %s   (first omitted majorant term gbar_{N+1} R0^-(N+1) = %s)'
                  % (R0, N, ' (index before least majorant term)' if N == Nopt else '', f(dd['lam'], 4), f(dd['Me'], 4),
                     f(delta0, 4), f(delta1, 4), f(rho_real, 4), f(rho_cplx, 4), f(term, 4)))
            targets[(int(R0.p), N)] = rho_cplx
    if (14, 75) in targets:
        check('rho_cplx(R0 = 14, N = 75) <= 1e-17', targets[(14, 75)] <= arb('1e-17'))
        check('rho_cplx(R0 = 14, N = 75) <= 1e-13  (what the integration path needs)', targets[(14, 75)] <= arb('1e-13'))
    else:
        check('A3 R0 = 14, N = 75 available', False)
    for key in ((16, 75), (18, 75), (20, 75), (24, 75)):
        check('A3 set %s present' % (key,), key in targets)

    print('\nCPU seconds: %.1f' % (time.time() - t0))
    if FAIL:
        print('FAILED: %d check(s) not certain' % len(FAIL))
        for x in FAIL:
            print('   ' + x)
        sys.exit(1)
    print('ALL CHECKS CERTAIN')
    sys.exit(0)


if __name__ == '__main__':
    main()

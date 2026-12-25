#!/usr/bin/env python
"""st_cert2.py -- hardened CONDITIONAL certificate for Combescot's inner equation
        y (y G')' + G^-2 = y^2 + C            (s = log y, P = G_s = y G':   G_ss = e^{2s} + C - G^-2)
on the path
   ray  arg y = pi/3 from |y| = R0 down to |y| = R1,   arc |y| = R1 from arg y = pi/3 to 0,
   real axis inward from R1 to ystar = 4            (R1 = 4 gives the main path: ray to 4, arc at 4).

HYPOTHESIS H (NOT proved here; everything printed is conditional on it).  y0 = R0 e^{i pi/3},
G_N(y;C) = sum_{k=1..N} g_k(C) y^-k with g_k in Q[C] from series_polys() (g_k = w_{k-1};  w_0 = 1;  u_0 = 1, u_1 = 0,
u_2 = C, u_{j+3} = -(j+1)^2 w_j;  w_n = -(1/n) sum_{i=1..n} ((n-i) + i/2) u_i w_{n-i}).  With E = G0 - G_N:
for every real C in the parameter interval I = [Cj - R, Cj + R] and every j = 0..m,
      |d^j/dC^j E(y0;C)| / j!  <=  rho / rC^j     and     |d^j/dC^j (y dE/dy)(y0;C)| / j!  <=  rho / rC^j ,
where C -> (G0, y dG0/dy)(y0;C) is m times continuously differentiable on I.   (m = 1, rC = 1 is the
simplest case.  All j follow from the j = 0 bounds on the complex rC-neighbourhood of I by Cauchy's estimate.)

METHOD.  Jets in C: z_k = (1/k!) d^k (G,P)/dC^k.  Levels k < m are carried at the single parameter Cj, level m
is carried for all C in I; for k < m and C in I,
      z_k(C) in sum_{j=k..m-1} binom(j,k) z_j(Cj) d^(j-k) + binom(m,k) hull{z_m(I)} d^(m-k),   d = C - Cj,
(Taylor's formula with integral remainder; the hull is a rectangle).  Every level is a Lohner set c + A e,
|e_i| <= r_i.  One step: (1) a priori enclosure of the jet system and of the two variational columns on a disc
of radius rs by the complex Picard theorem (r*sup|f| <= b componentwise on disc x box; the box must exclude
G = 0); (2) Taylor polynomials of degree n-1 in s by explicit recurrences (NO flint series objects, so no hidden
truncation), tails by Cauchy's estimate b*q^n/(1-q), q = |h|/rs < 1; (3) level k:  z_k' = V_k(z_<k, c_k) + J A e
with V_k evaluated in ball arithmetic over the boxes of the lower levels and J an enclosure of the flow
Jacobian over the box of level 0 over I (integral mean-value form for k = 0; exact affine dependence for k >= 1).
Floating point is used only to choose step sizes, the disc radius and the basis; never in an inclusion.
No assert statements; failures raise Fail and the command line exits non-zero."""
import sys, time
from fractions import Fraction
from decimal import Decimal
from flint import arb, acb, fmpq, fmpq_poly, fmpz, ctx

UNITB = acb(arb(0, 1), arb(0, 1))       # square containing the closed unit disc
UNITR = arb(0, 1)                       # [-1, 1]
ZERO = acb(0); ONE = acb(1)


class Fail(Exception):
    pass


def up(x):
    """exact arb upper bound of |x|; refuses non-finite values"""
    v = x.abs_upper() if isinstance(x, acb) else abs(x).upper()
    if not v.is_finite():
        raise Fail('non-finite bound')
    return v


def ball(r):
    return UNITB * r


def mid(x):
    return x.mid()


def frac(x):
    """exact Fraction from int, str (decimal or p/q) or Fraction; floats are refused"""
    if isinstance(x, Fraction):
        return x
    if isinstance(x, int):
        return Fraction(x)
    if isinstance(x, str):
        return Fraction(x) if '/' in x else Fraction(Decimal(x))
    raise TypeError('exact input required (int, Fraction or decimal string), got %r' % (x,))


def farb(q):
    """ball containing the Fraction q"""
    return arb(fmpz(q.numerator)) / arb(fmpz(q.denominator))


# ---------- formal series, exact in Q[C] ----------
def series_polys(N):
    Cp = fmpq_poly([0, 1])
    w = [fmpq_poly([1])]
    u = [fmpq_poly([1]), fmpq_poly([0]), Cp]
    for n in range(1, N):
        while len(u) <= n:
            j = len(u) - 3
            u.append(-(j + 1) ** 2 * w[j])
        acc = fmpq_poly([0])
        for i in range(1, n + 1):
            acc += fmpq(2 * (n - i) + i, 2) * u[i] * w[n - i]
        w.append(-acc / n)
    return w            # w[k-1] = g_k


def series_selfcheck(w, N):
    """exact check that W^2 * U = 1 mod x^N (x = 1/y) as an identity in Q[C][x], i.e. that G_N is the formal
    solution to the order computed.  Every coefficient of x^n (n < N) of W^2 U - 1 is a polynomial in C of degree at most
    D = 3 * maxdeg + 2 (maxdeg = largest degree of w_0..w_{N-1}; u_2 = C has degree 1); it vanishes identically
    iff it vanishes at the D + 1 distinct points C = 0, 1, ..., D.  Returns True/False."""
    maxdeg = max(1, max(p.degree() for p in w[:N]))
    D = 3 * maxdeg + 2
    for Cq in [fmpq(t) for t in range(D + 1)]:
        W = fmpq_poly([p(Cq) for p in w[:N]])
        U = fmpq_poly([1, 0, Cq] + [-(j + 1) ** 2 * w[j](Cq) for j in range(N - 3)])
        prod = (W * W * U).coeffs()[:N]
        if not (prod[0] == 1 and all(c == 0 for c in prod[1:])):
            return False
    return True


def least_term_index(w, R0f, kmax):
    """floating point; only used to propose N (the index before the least term at C = 4/5)"""
    best = None
    for k in range(6, kmax + 1):
        c = w[k - 1](fmpq(4, 5))
        v = abs(float(c.p) / float(c.q)) * R0f ** (-k) if abs(c.p) < 10 ** 300 and abs(c.q) < 10 ** 300 else \
            abs(float(arb(fmpz(c.p)) / arb(fmpz(c.q)) * arb(R0f) ** (-k)))
        if v == 0.0:
            continue
        if best is None or v < best[1]:
            best = (k, v)
    return best


def start_coeffs(w, N, y0, Cj):
    """Taylor coefficients about Cj (ball) of C -> G_N(y0;C) and C -> y dG_N/dy (y0;C); lists of acb"""
    deg = max(p.degree() for p in w[:N]) + 1
    TG = [ZERO] * deg; TP = [ZERO] * deg
    yinv = 1 / y0; yk = ONE
    for k in range(1, N + 1):
        yk = yk * yinv
        for i, cq in enumerate(w[k - 1].coeffs()):
            if cq == 0:
                continue
            t = acb(arb(fmpz(cq.p)) / arb(fmpz(cq.q))) * yk
            TG[i] = TG[i] + t; TP[i] = TP[i] - k * t
    out = []
    for T in (TG, TP):
        sh = []
        for q in range(deg):
            acc = ZERO; binom = 1; pw = ONE
            for i in range(q, deg):
                if i > q:
                    binom = binom * i // (i - q); pw = pw * Cj
                acc = acc + T[i] * binom * pw
            sh.append(acc)
        out.append(sh)
    return out


# ---------- jets (lists of acb, truncated products written out) ----------
def jmul(a, b, L):
    out = []
    for k in range(L):
        acc = a[0] * b[k]
        for j in range(1, k + 1):
            acc = acc + a[j] * b[k - j]
        out.append(acc)
    return out


def jinv(a, L):
    w0 = 1 / a[0]
    w = [w0]
    for k in range(1, L):
        acc = a[1] * w[k - 1]
        for j in range(2, k + 1):
            acc = acc + a[j] * w[k - j]
        w.append(-acc * w0)
    return w


def jet_taylor(G0, P0, Cjet, e2s, n, L):
    """s-Taylor coefficients g[0..n] (each a jet of length L) of the jet solution with data (G0, P0) at s,
    and W[i] = coefficients of G^-2, by  W' G = -2 G' W:  w_i = -(1/(i g_0)) sum_{j=1..i} (i+j) g_j w_{i-j}."""
    g = [G0, P0]
    ginv = jinv(G0, L)
    W = [jmul(ginv, ginv, L)]
    E = e2s
    for i in range(n - 1):
        if i > 0:
            acc = None
            for j in range(1, i + 1):
                t = jmul(g[j], W[i - j], L)
                f = i + j
                acc = [f * x for x in t] if acc is None else [acc[k] + f * t[k] for k in range(L)]
            t = jmul(acc, ginv, L)
            W.append([-x / i for x in t])
        rhs = [-x for x in W[i]]
        rhs[0] = rhs[0] + E
        if i == 0:
            for k in range(L):
                rhs[k] = rhs[k] + Cjet[k]
        den = (i + 1) * (i + 2)
        g.append([x / den for x in rhs])
        E = E * 2 / (i + 1)
    return g, W


def var_columns(g0, n):
    """Taylor coefficients of the two solutions of d'' = 2 G^-3 d with data (1,0), (0,1); g0 = scalar
    s-coefficients of G.  t = G^-3 by t' G = -3 G' t."""
    ginv = 1 / g0[0]
    t = [ginv * ginv * ginv]
    for i in range(1, n - 1):
        acc = (i + 2) * g0[1] * t[i - 1]
        for j in range(2, i + 1):
            acc = acc + (i + 2 * j) * g0[j] * t[i - j]
        t.append(-acc * ginv / i)
    cols = []
    for (d0, d1) in ((ONE, ZERO), (ZERO, ONE)):
        d = [d0, d1]
        for i in range(n - 1):
            acc = t[0] * d[i]
            for j in range(1, i + 1):
                acc = acc + t[j] * d[i - j]
            d.append(2 * acc / ((i + 1) * (i + 2)))
        cols.append(d)
    return cols


def horner(c, h, nterms):            # sum_{k<nterms} c[k] h^k
    acc = c[nterms - 1]
    for k in range(nterms - 2, -1, -1):
        acc = acc * h + c[k]
    return acc


def horner_d(c, h, nterms):          # sum_{k<nterms} (k+1) c[k+1] h^k
    acc = nterms * c[nterms]
    for k in range(nterms - 2, -1, -1):
        acc = acc * h + (k + 1) * c[k + 1]
    return acc


def inv2(A):
    det = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    return [[A[1][1] / det, -A[0][1] / det], [-A[1][0] / det, A[0][0] / det]]


def mm(A, B):
    return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in range(2)] for i in range(2)]


def mv(A, v):
    return [A[i][0] * v[0] + A[i][1] * v[1] for i in range(2)]


def qr_basis(M, r, omega):
    """heuristic point basis D*Q, D = diag(1, omega); floats only choose it (any invertible point matrix is valid)"""
    B = [[mid(M[0][0]), mid(M[0][1])], [mid(M[1][0]) / omega, mid(M[1][1]) / omega]]
    n0 = (abs(B[0][0]) * abs(B[0][0]) + abs(B[1][0]) * abs(B[1][0])) * r[0] * r[0]
    n1 = (abs(B[0][1]) * abs(B[0][1]) + abs(B[1][1]) * abs(B[1][1])) * r[1] * r[1]
    j = 0 if float(n0.mid()) >= float(n1.mid()) else 1
    c = [B[0][j], B[1][j]]
    nrm = (abs(c[0]) * abs(c[0]) + abs(c[1]) * abs(c[1])).sqrt()
    if (not nrm.is_finite()) or float(nrm.mid()) == 0.0:
        q1 = [ONE, ZERO]
    else:
        q1 = [mid(c[0] / nrm), mid(c[1] / nrm)]
    q2 = [mid(-q1[1].conjugate()), mid(q1[0].conjugate())]
    return [[q1[0], q2[0]], [mid(q1[1] * omega), mid(q2[1] * omega)]]


def box(c, A, r):
    return [c[0] + A[0][0] * ball(r[0]) + A[0][1] * ball(r[1]),
            c[1] + A[1][0] * ball(r[0]) + A[1][1] * ball(r[1])]


def binom(a, b):
    out = 1
    for i in range(b):
        out = out * (a - i) // (i + 1)
    return out


def run(Cj, R, rho, rC=1, m=1, R0=14, R1=6, N=75, w=None, n=40, theta=0.45, vth=0.35, ystar=4,
        start_override=None, verbose=False):
    """Returns the level sets at y = ystar.  All of Cj, R, rho, rC, R0, R1, ystar are exact (int/Fraction/str)."""
    Cj = frac(Cj); R = frac(R); rho = frac(rho); rC = frac(rC); R0 = frac(R0); R1 = frac(R1); ystar = frac(ystar)
    if m < 1 or R < 0 or rho < 0 or rC <= 0 or not (R0 >= R1 >= ystar > 0) or n < 4:
        raise Fail('bad parameters')
    Cja = farb(Cj); RR = up(farb(R)); Cc = acb(Cja); Cball = acb(Cja + UNITR * RR)
    dpow = [arb(1)]
    rp = arb(1)
    for p in range(1, m + 1):
        rp = up(rp * RR); dpow.append(UNITR * rp)
    pi3 = arb.pi() / 3
    s = acb(farb(R0).log(), pi3)
    y0 = s.exp()
    # ----- start sets from the hypothesis -----
    if start_override is None:
        shG, shP = start_coeffs(w, N, y0, Cc)
    else:
        shG, shP = start_override           # testing only: lists of acb jets about Cj
    c = []; A = []; r = []
    rhoa = farb(rho); rCa = farb(rC); rck = arb(1)
    for k in range(m + 1):
        vals = []
        for sh in (shG, shP):
            v = sh[k] if k < len(sh) else ZERO
            if k == m:
                rp = arb(1)
                for i in range(m + 1, len(sh)):
                    rp = up(rp * RR)
                    v = v + sh[i] * (binom(i, m) * (UNITR * rp))
            vals.append(v)
        rhok = up(rhoa / rck)
        c.append([mid(vals[0]), mid(vals[1])])
        A.append([[ONE, ZERO], [ZERO, ONE]])
        r.append([up(rhok + up(vals[0] - c[k][0])), up(rhok + up(vals[1] - c[k][1]))])
        rck = rck * rCa
    segs = []
    if R1 < R0:
        segs.append(('ray', acb(farb(R1).log(), pi3), acb(-1)))
    segs.append(('arc', acb(farb(R1).log(), 0), acb(0, -1)))
    if ystar < R1:
        segs.append(('real', acb(farb(ystar).log(), 0), acb(-1)))
    st = dict(nsteps=0, fac=theta, minRe=None, minReReal=None, ambig=0)
    V0 = [(ONE, ZERO), (ZERO, ONE)]

    def do_segment(name, s, target, direc):
        nonlocal c, A, r
        while True:
            dist = abs(target - s)
            y = s.exp(); ay = abs(y)
            omega = arb(float(((ay * ay * ay * 2).sqrt()).mid()))
            if not (omega.is_finite() and bool(omega > 0)):
                raise Fail('scale')
            Bpt = [box(c[k], A[k], r[k]) for k in range(m)]
            Bm = box(c[m], A[m], r[m])
            BI = []
            for k in range(m):
                f = binom(m, k) * dpow[m - k]
                Gb = Bm[0] * f; Pb = Bm[1] * f
                for j in range(k, m):
                    f = binom(j, k) * dpow[j - k]
                    Gb = Gb + Bpt[j][0] * f; Pb = Pb + Bpt[j][1] * f
                BI.append([Gb, Pb])
            BI.append(Bm)
            ok = False
            while st['fac'] >= 1e-5:
                rs = arb(float((arb(st['fac']) / omega).mid()))
                E = (2 * (s + ball(rs))).exp()
                bG = []; bP = []
                for k in range(m + 1):
                    g0 = BI[k][0].abs_upper() * 0.02 + arb(2) ** (-ctx.prec)
                    bG.append(g0); bP.append(BI[k][1].abs_upper() * 0.02 + omega * g0)
                bd = [arb(1e-3), omega * 1e-3, arb(1e-3) / omega, arb(1e-3)]
                good = False
                for it in range(40):
                    GB = [BI[k][0] + ball(bG[k]) for k in range(m + 1)]
                    PB = [BI[k][1] + ball(bP[k]) for k in range(m + 1)]
                    if (not GB[0].is_finite()) or GB[0].contains(ZERO):
                        break
                    gi = jinv(GB, m + 1)
                    Wj = jmul(gi, gi, m + 1)
                    fP = [-x for x in Wj]
                    fP[0] = fP[0] + E + Cball
                    fP[1] = fP[1] + 1
                    T = 2 * Wj[0] * gi[0]
                    need = []
                    for k in range(m + 1):
                        need.append((rs * PB[k].abs_upper()).upper())
                    for k in range(m + 1):
                        need.append((rs * fP[k].abs_upper()).upper())
                    for j in range(2):
                        dB = V0[j][0] + ball(bd[2 * j]); qB = V0[j][1] + ball(bd[2 * j + 1])
                        need.append((rs * qB.abs_upper()).upper())
                        need.append((rs * (T * dB).abs_upper()).upper())
                    if any(not x.is_finite() for x in need):
                        break
                    cur = bG + bP + bd
                    flags = [bool(need[i] <= cur[i]) for i in range(len(cur))]
                    if all(flags):
                        good = True; break
                    cur = [cur[i] if flags[i] else (need[i] * 1.25).upper() for i in range(len(cur))]
                    bG = cur[:m + 1]; bP = cur[m + 1:2 * m + 2]; bd = cur[2 * m + 2:]
                if good:
                    ok = True; break
                st['fac'] *= 0.8
            if not ok:
                raise Fail('no a priori enclosure at s=%s (segment %s, step %d)' % (s.str(8), name, st['nsteps']))
            lo = GB[0].real.lower()
            if not (lo.is_finite() and bool(lo > 0)):
                raise Fail('Re G > 0 not certified on the disc at s=%s (segment %s)' % (s.str(8), name))
            if st['minRe'] is None or bool(lo < st['minRe']):
                st['minRe'] = lo
            if name == 'real' and (st['minReReal'] is None or bool(lo < st['minReReal'])):
                st['minReReal'] = lo
            hlen = rs * vth
            # A step of length hlen is taken only when hlen < dist is CERTAIN, so no
            # step passes the end of the segment.  If neither dist <= hlen nor hlen < dist is certain, the step goes
            # exactly to the target; its length is then within the ball radii of hlen < rs, and the step-ratio test
            # below certifies |h| < rs.  The count of such cases is reported.
            if bool(dist <= hlen):
                last = True
            elif bool(hlen < dist):
                last = False
            else:
                last = True; st['ambig'] += 1
            if last:
                h = target - s; snew = target
            else:
                h = direc * hlen; snew = s + h
            ratio = up(abs(h) / rs)
            if not bool(ratio < 1):
                raise Fail('step ratio')
            rn_ = arb(1)
            for _ in range(n):
                rn_ = rn_ * ratio
            tail = up(rn_ / (1 - ratio))
            e2s = (2 * s).exp()
            # ----- interval pass (level m, and the base series over the box of level 0 over I) -----
            Cjet = ([Cball, ONE] + [ZERO] * m)[:m + 1]
            gI, _ = jet_taylor([BI[k][0] for k in range(m)] + [c[m][0]],
                               [BI[k][1] for k in range(m)] + [c[m][1]], Cjet, e2s, n, m + 1)
            Enew = [None] * (m + 1)
            Enew[m] = [horner([gI[i][m] for i in range(n)], h, n) + ball(bG[m] * tail),
                       horner_d([gI[i][m] for i in range(n + 1)], h, n) + ball(bP[m] * tail)]
            cols = var_columns([gI[i][0] for i in range(n + 1)], n)
            J = [[horner(cols[0], h, n) + ball(bd[0] * tail), horner(cols[1], h, n) + ball(bd[2] * tail)],
                 [horner_d(cols[0], h, n) + ball(bd[1] * tail), horner_d(cols[1], h, n) + ball(bd[3] * tail)]]
            # ----- point passes, levels 0..m-1 at C = Cj -----
            for k in range(m):
                Cjet = ([Cc, ONE] + [ZERO] * m)[:k + 1]
                gk, _ = jet_taylor([Bpt[j][0] for j in range(k)] + [c[k][0]],
                                   [Bpt[j][1] for j in range(k)] + [c[k][1]], Cjet, e2s, n, k + 1)
                Enew[k] = [horner([gk[i][k] for i in range(n)], h, n) + ball(bG[k] * tail),
                           horner_d([gk[i][k] for i in range(n + 1)], h, n) + ball(bP[k] * tail)]
            ynew = snew.exp(); ayn = abs(ynew)
            om2 = arb(float(((ayn * ayn * ayn * 2).sqrt()).mid()))
            cn = []; An_ = []; rn = []
            for k in range(m + 1):
                M = mm(J, A[k])
                Ak = qr_basis(M, r[k], om2); Ai = inv2(Ak)
                K = mm(Ai, M)
                ck = [mid(Enew[k][0]), mid(Enew[k][1])]
                dc = mv(Ai, [Enew[k][0] - ck[0], Enew[k][1] - ck[1]])
                rk = [up(up(K[i][0]) * r[k][0] + up(K[i][1]) * r[k][1] + up(dc[i])) for i in range(2)]
                if not (ck[0].is_finite() and ck[1].is_finite()):
                    raise Fail('non-finite centre')
                cn.append(ck); An_.append(Ak); rn.append(rk)
            c, A, r = cn, An_, rn
            s = snew; st['nsteps'] += 1
            if verbose and st['nsteps'] % 100 == 0:
                print('   step %d %s s=%s fac=%.3f r0=(%.2e,%.2e) rm=(%.2e,%.2e)' % (
                    st['nsteps'], name, s.str(8), st['fac'], float(r[0][0].mid()), float(r[0][1].mid()),
                    float(r[m][0].mid()), float(r[m][1].mid())), flush=True)
            if last:
                return s

    marks = {}
    for (name, target, direc) in segs:
        s = do_segment(name, s, target, direc)
        marks[name] = dict(r0=list(r[0]), rm=list(r[m]), steps=st['nsteps'])
    Bpt = [box(c[k], A[k], r[k]) for k in range(m)]
    Bm = box(c[m], A[m], r[m])
    for b_ in Bpt + [Bm]:
        if not (b_[0].is_finite() and b_[1].is_finite()):
            raise Fail('non-finite result')
    return dict(m=m, Cj=Cj, R=R, RR=RR, Gpt=[b_[0] for b_ in Bpt], Gm=Bm[0], Ppt=[b_[1] for b_ in Bpt], Pm=Bm[1],
                nsteps=st['nsteps'], minRe=st['minRe'], minReReal=st['minReReal'], marks=marks, fac=st['fac'], ambig=st['ambig'],
                sets=[(c[k], A[k], r[k]) for k in range(m + 1)])


# ---------- evaluation of the level sets at y = ystar ----------
def values_at(res, d):
    """enclosures of G(ystar;C) and dG/dC(ystar;C) for C = Cj + d, d a real ball inside [-R, R] (caller's duty)"""
    m = res['m']
    dp = [arb(1)]
    for p in range(1, m + 1):
        dp.append(dp[-1] * d)
    G = res['Gm'] * dp[m]
    for k in range(m):
        G = G + res['Gpt'][k] * dp[k]
    H = m * res['Gm'] * dp[m - 1]
    for k in range(1, m):
        H = H + k * res['Gpt'][k] * dp[k - 1]
    return G, H


def piece(res, i, nsub):
    """real ball covering the i-th of nsub equal pieces of [-R, R]"""
    RR = res['RR']
    if bool(RR == 0):
        return arb(0)
    return RR * (arb(fmpz(2 * i + 1 - nsub)) / arb(fmpz(nsub))) + UNITR * up(RR / nsub)


def summarize(res, nsub=64):
    """lower/upper bounds over the whole interval of Im G, Im dG/dC, Re G at ystar (exact arbs)"""
    out = dict(imG_lo=None, imG_hi=None, imH_lo=None, imH_hi=None, reG_lo=None)
    npieces = 1 if bool(res['RR'] == 0) else nsub
    for i in range(npieces):
        G, H = values_at(res, piece(res, i, npieces))
        vals = dict(imG_lo=G.imag.lower(), imG_hi=G.imag.upper(), imH_lo=H.imag.lower(), imH_hi=H.imag.upper(),
                    reG_lo=G.real.lower())
        for key, v in vals.items():
            if not v.is_finite():
                raise Fail('non-finite value in summary')
            cur = out[key]
            if cur is None:
                out[key] = v
            elif key.endswith('_lo'):
                if bool(v < cur): out[key] = v
            else:
                if bool(v > cur): out[key] = v
    return out


def sgn(lo, hi):
    return '+' if bool(lo > 0) else ('-' if bool(hi < 0) else '?')


if __name__ == '__main__':
    args = sys.argv[1:]

    def opt(name, default, cast=str):
        return cast(args[args.index(name) + 1]) if name in args else default
    ctx.prec = opt('--prec', 192, int)
    R0 = opt('--R0', '14'); R1 = opt('--R1', '6'); N = opt('--N', 0, int); n = opt('--n', 40, int)
    m = opt('--m', 1, int); rC = opt('--rC', '1'); vth = opt('--vth', 0.35, float); theta = opt('--theta', 0.45, float)
    jobs = opt('--jobs', '')
    t0 = time.process_time()
    w = series_polys(max(N, int(2.2 * float(Fraction(R0)) ** 1.5) + 12))
    if N == 0:
        best = least_term_index(w, float(Fraction(R0)), len(w))
        N = best[0] - 1
        print('N proposed = %d (least term about %.3e at C=4/5, |y|=%s; floating point, only fixes N)' % (N, best[1], R0))
    if not series_selfcheck(w, N):
        print('FATAL: series self-check failed'); sys.exit(2)
    print('st_cert2: prec=%d order n=%d vth=%g R0=%s R1=%s ystar=4 N=%d m=%d rC=%s' % (ctx.prec, n, vth, R0, R1, N, m, rC), flush=True)
    bad = 0
    for job in jobs.split(';'):
        if not job.strip():
            continue
        Cs, Rs, rhos = job.split(',')
        t1 = time.process_time()
        try:
            res = run(Cs, Rs, rhos, rC=rC, m=m, R0=R0, R1=R1, N=N, w=w, n=n, theta=theta, vth=vth, verbose=('--verbose' in args))
            S = summarize(res)
            print('RESULT C=%s R=%s rho=%s steps=%d | ImG(4) in [%s, %s] width %s sign %s | Im dG/dC(4) in [%s, %s] width %s sign %s | ReG(4) >= %s | min Re G on path discs >= %s, on real leg >= %s' % (
                Cs, Rs, rhos, res['nsteps'], S['imG_lo'].str(8, radius=False), S['imG_hi'].str(8, radius=False),
                (S['imG_hi'] - S['imG_lo']).str(3, radius=False), sgn(S['imG_lo'], S['imG_hi']),
                S['imH_lo'].str(8, radius=False), S['imH_hi'].str(8, radius=False),
                (S['imH_hi'] - S['imH_lo']).str(3, radius=False), sgn(S['imH_lo'], S['imH_hi']),
                S['reG_lo'].str(8, radius=False), res['minRe'].str(6, radius=False),
                res['minReReal'].str(6, radius=False) if res['minReReal'] is not None else 'n/a'), flush=True)
        except Fail as e:
            bad += 1
            print('FAIL C=%s R=%s rho=%s : %s' % (Cs, Rs, rhos, e), flush=True)
        print('   cpu %.1f s' % (time.process_time() - t1), flush=True)
    print('total cpu %.1f s; refusals: %d' % (time.process_time() - t0, bad))
    sys.exit(1 if bad else 0)

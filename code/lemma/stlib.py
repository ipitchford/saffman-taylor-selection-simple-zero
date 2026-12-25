#!/usr/bin/env python
"""Library for the sector lemma of Combescot's inner equation  y (y G')' + G^-2 = y^2 + C.

Variables (the paper, Section 4):  eta = (2 sqrt2/3) y^(3/2),  y = c eta^(2/3), c = 3^(2/3)/2,  psi = y G - 1.
Formal series G = sum_{k>=1} g_k(C) y^-k,  g_k in Q[C];  psi_N = sum_{k=2..N} g_k y^(1-k) = p_N(u), u = 1/y.

Everything returned as a bound is an upper bound: exact rationals (fmpq) or upper ends of arb balls.
No assert statements; the driver decides on failures.
"""
from flint import arb, fmpq, fmpq_poly, ctx


# ---------------------------------------------------------------- series (own recurrence, exact)
def series_polys(N):
    """g[k] for k = 0..N (g[0] = 0, g[1] = 1), each an fmpq_poly in C.
    Recurrence: coefficient of u^j of  sum k^2 g_k u^k + u^-2[(1+p)^-2 - 1] - C  vanishes for all j >= -1,
    p(u) = sum_{i>=1} p_i u^i, p_i = g_{i+1}.  With w = 1/(1+p), s = w^2 = (1+p)^-2:
        s_m = -2 p_m + s_m^0,   s_m^0 = s_m computed with p_m = 0,   and   s_m = C delta_{m,2} - (m-2)^2 g_{m-2}."""
    Cp = fmpq_poly([0, 1])
    zero = fmpq_poly([0])
    one = fmpq_poly([1])
    g = [zero, one]                 # g_0, g_1
    p = [zero]                      # p_0 unused (=0)
    w = [one]                       # w_0 = 1
    for m in range(1, N):           # determines p_m = g_{m+1}
        # w_m^0 = - sum_{i=1}^{m-1} p_i w_{m-i}
        wm0 = zero
        for i in range(1, m):
            wm0 -= p[i] * w[m - i]
        # s_m^0 = 2 w_m^0 + sum_{i=1}^{m-1} w_i w_{m-i}
        sm0 = 2 * wm0
        for i in range(1, m):
            sm0 += w[i] * w[m - i]
        j = m - 2
        rhs = zero
        if j == 0:
            rhs = Cp
        elif j >= 1:
            rhs = -(j * j) * g[j]
        pm = (sm0 - rhs) / 2        # from  -2 p_m + s_m^0 = rhs
        p.append(pm)
        w.append(wm0 - pm)
        g.append(pm)
    return g


def shift_half(poly):
    """coefficients (fmpq) of D -> poly(1/2 + D)."""
    return poly(fmpq_poly([fmpq(1, 2), 1])).coeffs()


def wiener_norms(g, rad):
    """gbar[k] = sum_j |[D^j] g_k(1/2 + D)| rad^j  (fmpq, exact).  Bounds sup |g_k(C)| over |C - 1/2| <= rad
    and is submultiplicative."""
    out = []
    for poly in g:
        acc = fmpq(0)
        rj = fmpq(1)
        for cj in shift_half(poly):
            acc += abs(cj) * rj
            rj *= rad
        out.append(acc)
    return out


def wiener_norms_dC(g, rad):
    """same norm for d g_k / dC."""
    return wiener_norms([poly.derivative() for poly in g], rad)


# ---------------------------------------------------------------- majorant of the residual
def majorant_A(gbar, N):
    """A_m, m = 0..N-1: coefficients of (1 - Pbar(x))^-2, Pbar(x) = sum_{k=2..N} gbar_k x^(k-1) (exact fmpq)."""
    P = [fmpq(0)] + [gbar[i + 1] for i in range(1, N)]          # P_i = gbar_{i+1}, i = 1..N-1
    W = [fmpq(1)]
    for m in range(1, N):
        acc = fmpq(0)
        for i in range(1, m + 1):
            acc += P[i] * W[m - i]
        W.append(acc)
    A = []
    for m in range(N):
        acc = fmpq(0)
        for i in range(m + 1):
            acc += W[i] * W[m - i]
        A.append(acc)
    return A


def q2arb(q):
    return arb(q.p) / arb(q.q)


def residual_M(gbar, A, N, R):
    """M with  |Res_N(y)| <= |y|^-(N-2) * M  for |y| >= R  (R an fmpq),
    Res_N = y(yG_N')' + G_N^-2 - y^2 - C,  for all C with |C - 1/2| <= rad (the radius used for gbar).
    M = sum_{j=N-2..N} j^2 gbar_j x^(j-N+2) + x^-N [ (1-Pbar(x))^-2 - sum_{m<N} A_m x^m ],  x = 1/R.
    Returns (M_upper as arb, Pbar(x) as arb).  Evaluated at a precision that absorbs the cancellation."""
    old = ctx.prec
    ctx.prec = max(old, 256 + 12 * N)
    try:
        x = 1 / q2arb(R)
        Pb = arb(0)
        for k in range(2, N + 1):
            Pb += q2arb(gbar[k]) * x ** (k - 1)
        if not (Pb < 1):
            return None, Pb
        part = arb(0)
        for m in range(N):
            part += q2arb(A[m]) * x ** m
        tail = (1 - Pb) ** (-2) - part            # = sum_{m>=N} A_m x^m >= 0
        lin = arb(0)
        for j in range(max(N - 2, 1), N + 1):
            lin += (j * j) * q2arb(gbar[j]) * x ** (j - N + 2)
        M = lin + tail / x ** N
        Mu = arb(M.upper())
        tl = tail / x ** N
    finally:
        ctx.prec = old
    return Mu, arb(Pb.upper()), arb(tl.upper())


# ---------------------------------------------------------------- elementary constants
def B_const(p):
    """B_p = int_0^inf (1+s^2)^(-p/2) ds = sqrt(pi) Gamma((p-1)/2) / (2 Gamma(p/2)),  p > 1 (arb)."""
    p = arb(p)
    return arb.pi().sqrt() * ((p - 1) / 2).gamma() / (2 * (p / 2).gamma())


def up(x):
    return arb(arb(x).upper())


def lo(x):
    return arb(arb(x).lower())

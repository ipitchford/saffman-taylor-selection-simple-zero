#!/usr/bin/env python
"""Independent NON-validated reference integrator for the soundness tests.  Deliberately different from
st_cert2.py: independent variable y (not s = log y), fixed-step Taylor method of fixed order along a
polyline of points (ray, points on the arc, real axis), no enclosures; acb numbers at high precision are used as
multiprecision complex floats (the ball radii only show rounding).  Start values from its own rational recurrence
for the formal series at a fixed rational C (dual numbers for d/dC).
    y^2 G'' + y G' + G^-2 = y^2 + C ;   H = dG/dC:  y^2 H'' + y H' - 2 G^-3 H = 1."""
from fractions import Fraction
from flint import arb, acb, ctx

def series_at(C, N):
    """g_k(C), g_k'(C) (k = 1..N) as Fractions; dual-number recurrence written independently:
    G = sum g_k x^k (x = 1/y);  with W = G/x,  W^-2 = U := 1 + C x^2 - sum_k k^2 g_k x^(k+2)."""
    C = Fraction(C)
    w = [(Fraction(1), Fraction(0))]                     # dual numbers (value, d/dC)
    def u(i):
        if i == 0: return (Fraction(1), Fraction(0))
        if i == 1: return (Fraction(0), Fraction(0))
        if i == 2: return (C, Fraction(1))
        k = i - 2                                        # -k^2 g_k,  g_k = w[k-1]
        return (-k * k * w[k - 1][0], -k * k * w[k - 1][1])
    for n in range(1, N):
        v = Fraction(0); d = Fraction(0)
        for i in range(1, n + 1):
            ui = u(i); wj = w[n - i]; cf = Fraction(2 * n - i, 2)     # from U W' = -(1/2) U' W
            v += cf * ui[0] * wj[0]; d += cf * (ui[0] * wj[1] + ui[1] * wj[0])
        w.append((-v / n, -d / n))
    return w

def q2acb(q):
    return acb(arb(q.numerator) / arb(q.denominator))

def start_values(C, N, y0):
    w = series_at(C, N)
    G = acb(0); P = acb(0); H = acb(0); Q = acb(0); yk = acb(1); yinv = 1 / y0
    for k in range(1, N + 1):
        yk = yk * yinv
        g = q2acb(w[k - 1][0]); dg = q2acb(w[k - 1][1])
        G += g * yk; P += -k * g * yk; H += dg * yk; Q += -k * dg * yk
    return G, P, H, Q            # P = y G_y, Q = y H_y

def taylor_step(yc, G, Gy, H, Hy, C, eta, K):
    a = [G, Gy]; b = [H, Hy]
    ainv = 1 / G
    w = [ainv * ainv]; t = [ainv * ainv * ainv]
    yc2 = yc * yc
    for k in range(K - 1):
        if k > 0:
            sw = acb(0); st_ = acb(0)
            for j in range(1, k + 1):
                sw += (k + j) * a[j] * w[k - j]
                st_ += (k + 2 * j) * a[j] * t[k - j]
            w.append(-sw * ainv / k); t.append(-st_ * ainv / k)
        rhs = -w[k]
        if k == 0: rhs = rhs + yc2 + C
        elif k == 1: rhs = rhs + 2 * yc
        elif k == 2: rhs = rhs + 1
        a.append((rhs - yc * (k + 1) * (2 * k + 1) * a[k + 1] - k * k * a[k]) / (yc2 * (k + 2) * (k + 1)))
        tb = acb(0)
        for j in range(k + 1):
            tb += t[j] * b[k - j]
        rh = 2 * tb + (1 if k == 0 else 0)
        b.append((rh - yc * (k + 1) * (2 * k + 1) * b[k + 1] - k * k * b[k]) / (yc2 * (k + 2) * (k + 1)))
    def ev(c):
        v = acb(0); dv = acb(0)
        for k in range(K, -1, -1):
            v = v * eta + c[k]
        for k in range(K, 0, -1):
            dv = dv * eta + k * c[k]
        return v, dv
    Gn, Gyn = ev(a); Hn, Hyn = ev(b)
    # midpoints only: this is a floating-point reference, the ball radii (naive wrapping) are discarded
    return Gn.mid(), Gyn.mid(), Hn.mid(), Hyn.mid()

def path_points(R0, R1, ystar, step):
    """points of the polyline: ray arg = pi/3 from R0 to R1, arc |y| = R1 to the real axis, real axis to ystar"""
    pts = []
    e = (acb(0, 1) * arb.pi() / 3).exp()
    nr = max(1, int((R0 - R1) / step + 0.999)) if R0 > R1 else 0
    for i in range(nr + 1):
        pts.append(e * (arb(R0) + (arb(R1) - arb(R0)) * i / max(nr, 1)))
    na = max(1, int(R1 * 1.0472 / step + 0.999))
    for i in range(1, na + 1):
        th = arb.pi() / 3 * (1 - arb(i) / na)
        pts.append(acb(arb(R1)) * (acb(0, 1) * th).exp() if i < na else acb(arb(R1)))
    if ystar < R1:
        nx = max(1, int((R1 - ystar) / step + 0.999))
        for i in range(1, nx + 1):
            pts.append(acb(arb(R1) + (arb(ystar) - arb(R1)) * i / nx))
    return pts

def integrate(C, R0, R1, G, P, H, Q, ystar=4, step=0.1, K=36):
    """from (G, P = y G_y, H, Q = y H_y) at y0 = R0 e^{i pi/3}; returns (G, P, H, Q) at ystar. C: Fraction"""
    R0 = int(R0); R1 = int(R1)
    pts = [p.mid() for p in path_points(R0, R1, ystar, step)]
    pts[-1] = acb(ystar)
    Ca = acb(arb(C.numerator) / arb(C.denominator)).mid()
    y = pts[0]; G = G.mid(); H = H.mid(); Gy = (P / y).mid(); Hy = (Q / y).mid()
    for yn in pts[1:]:
        G, Gy, H, Hy = taylor_step(y, G, Gy, H, Hy, Ca, yn - y, K)
        y = yn
    return G, (Gy * y).mid(), H, (Hy * y).mid()

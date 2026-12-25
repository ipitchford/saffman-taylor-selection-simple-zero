"""make_figure.py -- the data and the figure of Im G0(4; C) against C on [0, 1].

NOT A PROOF.  Floating point (mpmath, 110-bit mantissa) with a fixed-step Runge-Kutta method; written separately
from the certified integrator (its own series recurrence, its own integrator, no ball arithmetic).  110 bits rather
than double precision because e^{2s} and G^-2 nearly cancel in the right-hand side: in double precision the rounding
noise in Im G0(4; C) reached about 1e-9, enough to move the computed zero by about 1e-5.  The certified
signs drawn on the figure are read from the certified cover's output (expected/cover_main.out), not computed here.

  make_figure.py --data-only                      prints the table C, Re G0(4;C), Im G0(4;C) to standard output
  make_figure.py --data FILE --cover FILE --pdf OUT   draws the figure from a table and the certified cover output

Method.  Formal series G ~ sum_k g_k(C) y^-k (k = 1..75) from the recurrence for W = (1+q)^-2, (1+q) = W^(-1/2),
with G = u (1 + q(u)), u = 1/y; start at y0 = 14 e^{i pi/3}; integrate G_s = P, P_s = e^{2s} + C - G^-2 (s = ln y)
along the ray arg y = pi/3 from |y| = 14 to |y| = 4, then along the arc |y| = 4 to y = 4, with classical RK4 in
110-bit complex arithmetic, 6000 steps on each leg (step-halving changes Im G0(4; 0) by about 1e-11).  Exit status 0 unless something non-finite appears."""
import sys
import time
from mpmath import mp, mpf, mpc, exp, log, pi, isfinite, nstr

mp.prec = 110

NTERM = 75
NSTEP = 6000


def series_coeffs(C, N=NTERM):
    """g_1..g_N (floats) for the formal solution G = sum g_k y^-k of y(yG')' + G^-2 = y^2 + C."""
    g = [mpf(0)] * (N + 2)       # g[k], k >= 1 ; g[0] = 0
    w = [mpf(0)] * (N + 1)       # W = (1+q)^-2 = sum w_j u^j
    v = [mpf(0)] * (N + 1)       # V = 1 + q = W^(-1/2) ; g_{j+1} = v_j
    w[0] = mpf(1); v[0] = mpf(1); g[1] = mpf(1)
    alpha = mpf(-1) / 2
    for j in range(1, N):
        k = j - 2
        w[j] = (C if j == 2 else 0) - ((k * k * g[k]) if k >= 1 else 0)
        s = mpf(0)
        for i in range(1, j + 1):
            s += (alpha * i - (j - i)) * w[i] * v[j - i]
        v[j] = s / j
        g[j + 1] = v[j]
    return g[1:N + 1]


def start_values(C, y0):
    g = series_coeffs(C)
    G = mpc(0); P = mpc(0)
    for k, gk in enumerate(g, start=1):
        t = gk * y0 ** (-k)
        G += t; P += -k * t       # P = y dG/dy
    return G, P


def rhs(s, G, P, C):
    return P, exp(2 * s) + C - G ** -2


def rk4_leg(s0, s1, G, P, C, n=NSTEP):
    h = (s1 - s0) / n
    s = s0
    for _ in range(n):
        k1 = rhs(s, G, P, C)
        k2 = rhs(s + h / 2, G + h / 2 * k1[0], P + h / 2 * k1[1], C)
        k3 = rhs(s + h / 2, G + h / 2 * k2[0], P + h / 2 * k2[1], C)
        k4 = rhs(s + h, G + h * k3[0], P + h * k3[1], C)
        G = G + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        P = P + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        s = s + h
    return G, P


def G_at_4(C):
    C = mpf(C)
    th = pi / 3
    y0 = 14 * exp(mpc(0, 1) * th)
    G, P = start_values(C, y0)
    sA = mpc(log(14), th); sB = mpc(log(4), th); sC = mpc(log(4), 0)
    G, P = rk4_leg(sA, sB, G, P, C)
    G, P = rk4_leg(sB, sC, G, P, C)
    return G


def grid():
    pts = [k / 100 for k in range(101)]
    pts += [0.8150 + k * 0.0001 for k in range(17)]        # finer points near the zero, for the inset
    return sorted(set(round(x, 10) for x in pts))


def data_only():
    t0 = time.process_time()
    print('# Im G0(4; C) on [0, 1] -- floating point (RK4, 110-bit mpmath), NOT certified')
    print('# start y0 = 14 e^{i pi/3}, series terms %d, RK4 steps %d per leg (ray, then arc)' % (NTERM, NSTEP))
    print('# C  ReG0(4;C)  ImG0(4;C)')
    bad = 0
    rows = []
    for C in grid():
        G = G_at_4(C)
        if not (isfinite(G.real) and isfinite(G.imag)):
            bad += 1
        rows.append((C, G))
        print('%.5f %s %s' % (C, nstr(G.real, 12, min_fixed=1, max_fixed=0), nstr(G.imag, 12, min_fixed=1, max_fixed=0)))
    # floating-point zero by the secant method on the two grid points around the sign change
    for (c1, g1), (c2, g2) in zip(rows, rows[1:]):
        if g1.imag < 0 <= g2.imag:
            a, fa, b, fb = c1, g1.imag, c2, g2.imag
            for _ in range(6):
                c = b - fb * (b - a) / (fb - fa)
                fc = G_at_4(c).imag
                a, fa, b, fb = b, fb, c, fc
            print('# floating-point zero: C = %s (secant); sign changes found: %d'
                  % (nstr(b, 10), sum(1 for (x, p), (z, q) in zip(rows, rows[1:]) if (p.imag < 0) != (q.imag < 0))))
    print('# time %.1f s' % (time.process_time() - t0))
    return 0 if bad == 0 else 1


def read_cover(path):
    from fractions import Fraction
    cm = cp = None
    for line in open(path):
        line = line.strip()
        if line.startswith('Im G(4;C) < 0 for C in [0, c-],'):
            cm = Fraction(line.split('c- =')[1].split('=')[0].strip())
        if line.startswith('Im G(4;C) > 0 for C in [c+, 1],'):
            cp = Fraction(line.split('c+ =')[1].split('=')[0].strip())
    if cm is None or cp is None:
        raise SystemExit('certified bracket not found in %s' % path)
    return cm, cp


def render(data_path, cover_path, pdf_path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from mpl_toolkits.axes_grid1.inset_locator import inset_axes, mark_inset
    C = []; I = []
    for line in open(data_path):
        if line.startswith('#') or not line.strip():
            continue
        c, re_, im_ = line.split()
        C.append(float(c)); I.append(float(im_))
    cm, cp = read_cover(cover_path)
    cmf, cpf = float(cm), float(cp)
    sc = 1e5
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    ax.axhline(0, color='0.55', lw=0.7)
    ax.axvspan(0, cmf, color='#3b6fb6', alpha=0.10, lw=0)
    ax.axvspan(cpf, 1, color='#d9822b', alpha=0.13, lw=0)
    main = [(c, i) for c, i in zip(C, I) if abs(c * 100 - round(c * 100)) < 1e-9]
    ax.plot([c for c, _ in main], [i * sc for _, i in main], color='black', lw=1.4)
    ax.set_xlim(0, 1)
    ax.set_xlabel(r'$C$')
    ax.set_ylabel(r'$\mathrm{Im}\,G_0(4;C)\ \ [\times 10^{-5}]$')
    ax.text(0.36, 0.895 * min(I) * sc, 'certified: Im $G_0(4;C)<0$\non $[0,c_-]$', ha='center', va='center', fontsize=9,
            color='#244a80')
    ax.text(0.905, -4.2, 'certified:\nIm $G_0(4;C)>0$\non $[c_+,1]$', ha='center', va='center', fontsize=9, color='#8a4c10')
    ax.annotate(r'unique zero $C_0\in(c_-,c_+)$' + '\n' + r'$c_+-c_- = 4.17\times10^{-6}$', xy=((cmf + cpf) / 2, 0),
                xytext=(0.55, -11.0), fontsize=9, arrowprops=dict(arrowstyle='->', color='0.25', lw=0.8))
    axin = inset_axes(ax, width='29%', height='31%', loc='upper left', borderpad=1.6)
    near = [(c, i) for c, i in zip(C, I) if 0.8150 - 1e-12 <= c <= 0.8166 + 1e-12]
    axin.axvspan(0.8150, cmf, color='#3b6fb6', alpha=0.10, lw=0)
    axin.axvspan(cpf, 0.8166, color='#d9822b', alpha=0.13, lw=0)
    axin.axvspan(cmf, cpf, color='0.3', alpha=0.35, lw=0)
    axin.axhline(0, color='0.55', lw=0.6)
    axin.plot([c for c, _ in near], [i * sc for _, i in near], color='black', lw=1.1)
    axin.set_xlim(0.8150, 0.8166)
    axin.tick_params(labelsize=7)
    axin.yaxis.tick_right()
    axin.set_xticks([0.8150, 0.8158, 0.8166])
    axin.set_xticklabels(['0.8150', '0.8158', '0.8166'])
    fig.subplots_adjust(left=0.115, right=0.975, bottom=0.12, top=0.975)
    fig.savefig(pdf_path, metadata={'CreationDate': None, 'Creator': None, 'Producer': None})
    print('figure written; certified bracket from the cover output: c- = %s, c+ = %s' % (cm, cp))
    print('data points: %d (main curve %d, inset %d); curve is floating point, not certified' % (len(C), len(main), len(near)))
    return 0


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--data-only']:
        sys.exit(data_only())
    if len(a) == 6 and a[0] == '--data' and a[2] == '--cover' and a[4] == '--pdf':
        sys.exit(render(a[1], a[3], a[5]))
    print(__doc__)
    sys.exit(2)

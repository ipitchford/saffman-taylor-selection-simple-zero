#!/usr/bin/env python
"""st_cover2.py -- full cover of C in [0,1] with st_cert2 (path: ray R0 -> R1, arc at R1, real axis R1 -> 4).
CONDITIONAL on hypothesis H(R1, R0, N, rho, rC, m) stated in st_cert2.py and in the paper, for every C in [0,1].

[0,1] is tiled by closed intervals with exact dyadic endpoints (neighbours share an endpoint; the tiling is checked
in exact rational arithmetic).  On each interval one run of st_cert2.run (C-jets of order m) gives enclosures of
G(4;C) and dG/dC(4;C) for all C in the interval, and Re G > 0 on every disc of the path.  An interval is accepted
if   Im dG/dC(4;C) > 0 on it   (mode 'mono'),  or, in mode 'signs', also if Im G(4;C) has a certified sign on it.
A failed interval is bisected.  Final test (the argument of the paper's Section 5): a prefix of intervals with
Im G(4;.) < 0, a suffix with Im G(4;.) > 0, and Im dG/dC(4;.) > 0 on everything between; the bracket [c-, c+] is
then refined inside the middle intervals by evaluating the certified Taylor models on sub-pieces.
Exit status 0 only if the tiling is exact and the final test passes."""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from flint import arb, ctx
import st_cert2 as S

def lo_str(x, sig=9):
    """decimal string that is <= the exact arb x (directed rounding)"""
    man, ex = x.man_exp(); man = int(man); ex = int(ex)
    q = Fraction(man) * (Fraction(2) ** ex)
    return dir_str(q, sig, down=True)
def hi_str(x, sig=9):
    man, ex = x.man_exp(); man = int(man); ex = int(ex)
    q = Fraction(man) * (Fraction(2) ** ex)
    return dir_str(q, sig, down=False)
def dir_str(q, sig, down):
    if q == 0: return '0'
    neg = q < 0; a = -q if neg else q
    e = 0
    while a >= 10: a /= 10; e += 1
    while a < 1: a *= 10; e -= 1
    scaled = a * 10 ** (sig - 1)
    fl = scaled.numerator // scaled.denominator
    exact = (fl == scaled)
    towards_zero = (down != neg)          # rounding down a positive / up a negative = towards zero
    if not exact and not towards_zero: fl += 1
    s = str(fl)
    if len(s) > sig: s = s[:-1]; e += 1   # carry (only when fl became 10^sig, trailing digit is 0)
    return ('-' if neg else '') + s[0] + '.' + s[1:] + 'e%+d' % e

def main():
    args = sys.argv[1:]
    def opt(name, default, cast=str):
        return cast(args[args.index(name) + 1]) if name in args else default
    ctx.prec = opt('--prec', 192, int)
    R0 = opt('--R0', '18'); R1 = opt('--R1', '6'); N = opt('--N', 0, int); n = opt('--n', 40, int)
    m = opt('--m', 4, int); rho = opt('--rho', '1e-16'); rC = opt('--rC', '1'); vth = opt('--vth', 0.35, float)
    mode = opt('--mode', 'mono'); k0 = opt('--k0', 5, int); maxk = opt('--maxk', 16, int)
    a_from = Fraction(opt('--from', '0')); b_to = Fraction(opt('--to', '1'))
    special = opt('--special', '6682/8192,6684/8192')         # a short interval around the zero (guide only)
    nsub = opt('--nsub', 64, int)
    R0f = float(Fraction(R0))
    w = S.series_polys(int(1.45 * R0f ** 1.5) + 12)
    best = S.least_term_index(w, R0f, len(w))
    if N == 0: N = best[0] - 1
    if not S.series_selfcheck(w, N):
        print('FATAL: series self-check failed'); sys.exit(2)
    print('st_cover2: R1=%s R0=%s N=%d (least term about %.2e, float) rho=%s rC=%s m=%d | prec=%d n=%d vth=%g mode=%s | cover [%s, %s]'
          % (R1, R0, N, best[1], rho, rC, m, ctx.prec, n, vth, mode, a_from, b_to), flush=True)
    # initial tiling: grid of width 2^-k0, with the special interval carved out
    pts = set([a_from, b_to])
    step = Fraction(1, 2 ** k0)
    x = Fraction(0)
    while x <= 1:
        if a_from < x < b_to: pts.add(x)
        x += step
    if special:
        for sp in special.split(','):
            v = Fraction(sp)
            if a_from < v < b_to: pts.add(v)
    pts = sorted(pts)
    work = [(pts[i], pts[i + 1]) for i in range(len(pts) - 1)][::-1]
    done = []; t0 = time.process_time(); nrun = 0; nfail = 0
    while work:
        a, b = work.pop()
        Cj = (a + b) / 2; R = (b - a) / 2
        t1 = time.process_time(); nrun += 1
        err = None; res = None
        try:
            res = S.run(Cj, R, rho, rC=rC, m=m, R0=R0, R1=R1, N=N, w=w, n=n, vth=vth)
            Sm = S.summarize(res, nsub)
        except S.Fail as e:
            err = str(e)
        ok = False
        if err is None:
            mono = bool(Sm['imH_lo'] > 0)
            sg = S.sgn(Sm['imG_lo'], Sm['imG_hi'])
            ok = mono or (mode == 'signs' and sg != '?')
        if not ok:
            nfail += 1
            print('  retry [%s, %s]: %s' % (a, b, err if err else 'Im dG/dC lower bound %s, Im G in [%s, %s]' % (
                lo_str(Sm['imH_lo'], 4), lo_str(Sm['imG_lo'], 4), hi_str(Sm['imG_hi'], 4))), flush=True)
            if (b - a) <= Fraction(1, 2 ** maxk):
                print('ABORT: interval [%s, %s] not certified at the minimum width' % (a, b)); sys.exit(1)
            mid_ = (a + b) / 2
            work.append((mid_, b)); work.append((a, mid_))
            continue
        done.append(dict(a=a, b=b, res=res, Sm=Sm, mono=mono, sg=sg))
        print('OK [%s, %s] = [%.10f, %.10f] steps %d | Im G(4) in [%s, %s] sign %s | Im dG/dC(4) in [%s, %s] %s | Re G(4) >= %s | Re G >= %s on path discs, >= %s on real leg discs | cpu %.1f s' % (
            a, b, float(a), float(b), res['nsteps'], lo_str(Sm['imG_lo']), hi_str(Sm['imG_hi']), sg,
            lo_str(Sm['imH_lo']), hi_str(Sm['imH_hi']), 'MONO' if mono else 'mono?', lo_str(Sm['reG_lo']),
            lo_str(res['minRe'], 6), lo_str(res['minReReal'], 6) if res['minReReal'] is not None else 'n/a',
            time.process_time() - t1), flush=True)
    # ----- exact tiling check -----
    done.sort(key=lambda d: d['a'])
    tiling = (done[0]['a'] == a_from and done[-1]['b'] == b_to and all(done[i]['b'] == done[i + 1]['a'] for i in range(len(done) - 1)))
    print('\nTILING of [%s, %s] by %d closed intervals with shared endpoints: %s' % (a_from, b_to, len(done), 'EXACT' if tiling else 'BROKEN'))
    mono_all = all(d['mono'] for d in done)
    i = 0
    while i < len(done) and done[i]['sg'] == '-': i += 1
    j = len(done) - 1
    while j >= 0 and done[j]['sg'] == '+': j -= 1
    middle = done[i:j + 1]
    mid_mono = all(d['mono'] for d in middle)
    minH_all = None
    for d in done:
        if d['mono'] and (minH_all is None or bool(d['Sm']['imH_lo'] < minH_all)): minH_all = d['Sm']['imH_lo']
    minRe = None; minReReal = None; minReG4 = None
    for d in done:
        for key, cur in (('minRe', minRe), ('minReReal', minReReal)):
            pass
        v = d['res']['minRe']
        if minRe is None or bool(v < minRe): minRe = v
        v = d['res']['minReReal']
        if v is not None and (minReReal is None or bool(v < minReReal)): minReReal = v
        v = d['Sm']['reG_lo']
        if minReG4 is None or bool(v < minReG4): minReG4 = v
    print('runs %d (%d retried), cpu %.0f s' % (nrun, nfail, time.process_time() - t0))
    print('path steps where neither dist <= hlen nor hlen < dist was certain (stepped exactly to the segment end): %d'
          % sum(d['res']['ambig'] for d in done))
    print('Re G > 0 on every disc of the path for every C in the cover: lower bound %s; on the discs of the real leg [4, R1]: %s; Re G(4;C) >= %s' % (
        lo_str(minRe, 6), lo_str(minReReal, 6) if minReReal is not None else 'n/a', lo_str(minReG4, 9)))
    print('Im dG/dC(4;C) > 0 on ALL intervals (literal monotonicity on the cover): %s%s' % (
        'YES' if mono_all else 'NO', (', lower bound %s' % lo_str(minH_all)) if mono_all else ''))
    full = (a_from == 0 and b_to == 1)
    if not tiling:
        print('RESULT: FAILED (tiling)'); sys.exit(1)
    if not full and (i == 0 or j == len(done) - 1):
        okp = all(d['mono'] or d['sg'] != '?' for d in done)
        print('RESULT: %s (partial cover of [%s, %s] without sign change; no statement about [0,1])' % ('PASS' if okp else 'FAILED', a_from, b_to))
        sys.exit(0 if okp else 1)
    if i == 0 or j == len(done) - 1 or not middle or not mid_mono:
        print('RESULT: FAILED (prefix of negative sign %d intervals, suffix of positive sign %d, middle %d, middle monotone %s)' % (i, len(done) - 1 - j, len(middle), mid_mono))
        sys.exit(1)
    # ----- bracket refinement inside the middle intervals -----
    cm = middle[0]['a']; cp = middle[-1]['b']
    NS = 4096
    # piece() scales by the ball RR >= R; the rational endpoints computed below match the
    # pieces exactly only when R is exactly representable.  Refuse unless both radii are dyadic (power-of-two
    # denominators; 192-bit precision then represents them exactly) and NS is a power of two.
    for d_ in (middle[0], middle[-1]):
        den = ((d_['b'] - d_['a']) / 2).denominator
        if den & (den - 1) != 0 or NS & (NS - 1) != 0:
            print('RESULT: FAILED (bracket refinement needs dyadic radii)'); sys.exit(1)
    d = middle[0]; res = d['res']; k = 0
    while k < NS:
        G, H = S.values_at(res, S.piece(res, k, NS))
        if not bool(G.imag.upper() < 0): break
        k += 1
    cm = d['a'] + (d['b'] - d['a']) * Fraction(k, NS)
    d = middle[-1]; res = d['res']; k = 0
    while k < NS:
        G, H = S.values_at(res, S.piece(res, NS - 1 - k, NS))
        if not bool(G.imag.lower() > 0): break
        k += 1
    cp = d['b'] - (d['b'] - d['a']) * Fraction(k, NS)
    minH_mid = None
    for d in middle:
        if minH_mid is None or bool(d['Sm']['imH_lo'] < minH_mid): minH_mid = d['Sm']['imH_lo']
    print('\nCERTIFIED (conditional on H(R1=%s, R0=%s, N=%d, rho=%s, rC=%s, m=%d) for all C in [%s, %s]):' % (R1, R0, N, rho, rC, m, a_from, b_to))
    print('  Im G(4;C) < 0 for C in [%s, c-],  c- = %s = %.15f' % (a_from, cm, float(cm)))
    print('  Im G(4;C) > 0 for C in [c+, %s],  c+ = %s = %.15f' % (b_to, cp, float(cp)))
    print('  Im dG/dC(4;C) >= %s > 0 for C in [%s, %s] (which contains [c-, c+]); c+ - c- = %.3e' % (lo_str(minH_mid), middle[0]['a'], middle[-1]['b'], float(cp - cm)))
    print('  hence C -> Im G(4;C) has exactly one zero in [%s, %s], it lies in (c-, c+), and Im dG/dC(4;.) > 0 there.' % (a_from, b_to))
    if mono_all:
        print('  moreover Im dG/dC(4;C) >= %s > 0 for ALL C in [%s, %s].' % (lo_str(minH_all), a_from, b_to))
    print('  Re G(y;C) > 0 on the discs covering the whole path, in particular on the real segment [4, %s], for all C in [%s, %s].' % (R1, a_from, b_to))
    print('RESULT: PASS' if full else 'RESULT: PASS (partial cover of [%s, %s] only; no statement about [0,1])' % (a_from, b_to))
    sys.exit(0)
main()

"""bracket_in_a.py COVER_OUTPUT -- the certified bracket (c-, c+) of the zero C0, restated in the variable
a = 2^(1/3) C of Xie and Tanveer (2003), with outward rounding, and in decimals with outward rounding.

Reads c- and c+ (exact dyadic rationals) from the certified cover's output.  Ball arithmetic (Arb, 256 bits):
2^(1/3) c- is enclosed in a ball whose lower end is rounded down to 12 decimals, and 2^(1/3) c+ in a ball whose upper
end is rounded up.  Decimal forms of c- and c+ themselves are rounded outward to 15 decimals.
Exit status 0 if the bracket was found and both enclosures are proper (lower end < upper end)."""
import sys
from fractions import Fraction
from flint import arb, ctx

ctx.prec = 256


def read_bracket(path):
    cm = cp = None
    for line in open(path):
        line = line.strip()
        if line.startswith('Im G(4;C) < 0 for C in [0, c-],'):
            cm = Fraction(line.split('c- =')[1].split('=')[0].strip())
        if line.startswith('Im G(4;C) > 0 for C in [c+, 1],'):
            cp = Fraction(line.split('c+ =')[1].split('=')[0].strip())
    return cm, cp


def arb_bounds(x):
    """exact rational lower and upper ends of the ball x"""
    m, e = x.mid().man_exp()
    r_m, r_e = x.rad().man_exp()
    mid = Fraction(int(m)) * (Fraction(2) ** int(e))
    rad = Fraction(int(r_m)) * (Fraction(2) ** int(r_e))
    return mid - rad, mid + rad


def dec_down(q, d):
    s = 10 ** d
    n = (q.numerator * s) // q.denominator          # floor
    return n, s


def dec_up(q, d):
    s = 10 ** d
    n = -((-q.numerator * s) // q.denominator)      # ceiling
    return n, s


def fmt(n, s, d):
    neg = n < 0; n = abs(n)
    return ('-' if neg else '') + '%d.%0*d' % (n // s, d, n % s)


def main():
    cm, cp = read_bracket(sys.argv[1])
    if cm is None or cp is None:
        print('bracket not found'); return 1
    t = arb(2) ** (arb(1) / 3)
    am = t * (arb(cm.numerator) / arb(cm.denominator))
    ap = t * (arb(cp.numerator) / arb(cp.denominator))
    am_lo, am_hi = arb_bounds(am)
    ap_lo, ap_hi = arb_bounds(ap)
    ok = am_lo < am_hi and ap_lo < ap_hi and am_hi < ap_lo
    print('c- = %s, c+ = %s (from the certified cover)' % (cm, cp))
    print('c- >= %s, c+ <= %s (15 decimals, rounded outward)' % (fmt(*dec_down(cm, 15), 15), fmt(*dec_up(cp, 15), 15)))
    print('a = 2^(1/3) C: a0 lies in (2^(1/3) c-, 2^(1/3) c+), and')
    print('  2^(1/3) c- > %s   (rounded down)' % fmt(*dec_down(am_lo, 12), 12))
    print('  2^(1/3) c+ < %s   (rounded up)' % fmt(*dec_up(ap_hi, 12), 12))
    print('  width 2^(1/3) (c+ - c-) < %s' % fmt(*dec_up(ap_hi - am_lo, 12), 12))
    print('enclosures proper and ordered: %s' % ('YES' if ok else 'NO'))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())

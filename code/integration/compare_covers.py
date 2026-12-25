#!/usr/bin/env python
"""compare_covers.py LOG_A LOG_B : consistency of two cover logs written by st_cover2.py (different paths or
different numerical parameters, same function G0(4;C)).
For every pair of subintervals (one from each log) with a common point, the certified ranges of Im G(4;.) and of
Im dG/dC(4;.) and the lower bounds must be compatible: the two closed ranges must intersect (both contain the
value at the common point).  The decimal strings in the logs are directed roundings of exact bounds, so the test
is done in exact rational arithmetic on those strings.  Exit status 1 if some pair is incompatible."""
import os, sys, re
from fractions import Fraction
from decimal import Decimal
pat = re.compile(r'^OK \[(\S+), (\S+)\] .*?Im G\(4\) in \[(\S+), (\S+)\] sign (\S) \| Im dG/dC\(4\) in \[(\S+), (\S+)\]')
def load(fn):
    rows = []
    for line in open(fn):
        mt = pat.match(line)
        if mt:
            a, b = Fraction(mt.group(1)), Fraction(mt.group(2))
            v = [Fraction(Decimal(mt.group(i))) for i in (3, 4, 6, 7)]
            rows.append((a, b, v))
    return rows
A = load(sys.argv[1]); B = load(sys.argv[2])
if not A or not B:
    print('no intervals parsed'); sys.exit(1)
bad = 0; pairs = 0; worstG = None; worstH = None
for (a1, b1, v1) in A:
    for (a2, b2, v2) in B:
        if max(a1, a2) > min(b1, b2):
            continue
        pairs += 1
        for (lo1, hi1, lo2, hi2, name) in ((v1[0], v1[1], v2[0], v2[1], 'Im G'), (v1[2], v1[3], v2[2], v2[3], 'Im dG/dC')):
            ov = min(hi1, hi2) - max(lo1, lo2)                 # >= 0 iff the ranges intersect
            wid = max(hi1 - lo1, hi2 - lo2)
            rel = ov / wid if wid > 0 else Fraction(0)
            if ov < 0:
                bad += 1
                print('INCOMPATIBLE %s on [%s,%s] vs [%s,%s]: [%s, %s] and [%s, %s]' % (name, a1, b1, a2, b2, float(lo1), float(hi1), float(lo2), float(hi2)))
            if name == 'Im G':
                if worstG is None or rel < worstG[0]: worstG = (rel, a1, b1, a2, b2)
            else:
                if worstH is None or rel < worstH[0]: worstH = (rel, a1, b1, a2, b2)
print('%s: %d intervals; %s: %d intervals; %d pairs with a common point' % (os.path.basename(sys.argv[1]), len(A), os.path.basename(sys.argv[2]), len(B), pairs))   # file names only, so that replays from any directory print the same line
print('smallest overlap/width: Im G %.3f (intervals [%s,%s], [%s,%s]); Im dG/dC %.3f (intervals [%s,%s], [%s,%s])' % (
    float(worstG[0]), worstG[1], worstG[2], worstG[3], worstG[4], float(worstH[0]), worstH[1], worstH[2], worstH[3], worstH[4]))
print('incompatible pairs: %d' % bad)
sys.exit(1 if bad else 0)

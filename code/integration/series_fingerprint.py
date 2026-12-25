#!/usr/bin/env python
"""Prints the first coefficients g_1..g_8 of the formal series used by st_cert2.py and fingerprints of g_1..g_N
(N = 75) so that the series can be matched against another implementation: exact values at C = 1/2 of g_75,
and sha256 of the text 'k:p0/q0,p1/q1,...' lines (coefficients of g_k in increasing powers of C, lowest terms)."""
import sys, os, hashlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import fmpq
import st_cert2 as S
N = int(sys.argv[1]) if len(sys.argv) > 1 else 75
w = S.series_polys(N)
print('series self-check (W^2 U = 1 mod x^N as an identity in Q[C], exact):', S.series_selfcheck(w, N))
for k in range(1, 9):
    print('g_%d(C) = %s' % (k, w[k - 1]))
lines = []
for k in range(1, N + 1):
    lines.append('%d:%s' % (k, ','.join('%s/%s' % (c.p, c.q) for c in w[k - 1].coeffs())))
h = hashlib.sha256('\n'.join(lines).encode()).hexdigest()
v = w[N - 1](fmpq(1, 2))
print('degree of g_%d in C: %d' % (N, w[N - 1].degree()))
print('g_%d(1/2) = %s / %s' % (N, v.p, v.q))
print('g_%d(0) = %s ; g_%d(1) = %s' % (N, w[N - 1](fmpq(0)), N, w[N - 1](fmpq(1))))
print('sha256 of the coefficient lines g_1..g_%d: %s' % (N, h))

"""Verify exact local identities for lower.md. Standard library only.

The proof for arbitrarily many observations uses continuity and Taylor's
theorem, not a finite grid. No fitting or optical data are used here.
"""
from fractions import Fraction as Q
from itertools import permutations
from math import prod

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def det(a):
    return sum((-1)**sum(p[j] > p[k] for k in range(len(p)) for j in range(k))
               * prod(a[j][col] for j, col in enumerate(p))
               for p in permutations(range(len(a))))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def check():
    xs = range(5)
    p = [Q(2**x, 1+2**x) for x in xs]
    q = [v*(1-v) for v in p]
    g = [21-18*x for x in xs]
    rows = [[1, x, p[x], x*p[x]] for x in xs]
    coeff = (100, 0, 21, -18)
    values = [dot(row, coeff) for row in rows]
    assert values == [Q(221,2), 102, 88, Q(212,3), 52]
    assert min(100 + g[x] for x in xs) == 49
    w = [Q(k,65) for k in (8, -36, 65, -54, 17)]
    assert all(dot(w,col) == 0 for col in zip(*rows))
    anchor_det = det([rows[j] for j in (0,1,3,4)])
    assert anchor_det != 0
    first = [g[x]*x*q[x] for x in xs]
    assert first == [dot(row, (64,48,-128,-39)) for row in rows]
    assert dot(w,first) == 0
    fhh = dot(w,[q[x]*(g[x]*x*x*(1-2*p[x])+2*x*(128+39*x)) for x in xs])
    fs = dot(w,[q[x]*g[x] for x in xs])
    assert fhh == Q(24,65) and fs == -Q(2,13)
    x = 2
    base = (21-36*x)*q[x] - 48 + 39*p[x]
    logpart = q[x]*(g[x]*x*(1-2*p[x]) + 128 + 39*x)
    assert base == -Q(624,25) and logpart == Q(896,25)
    # log 2 = sum_{j>=0} 2/(2j+1) * 3^(-2j-1).
    # A geometric majorant bounds all terms from j=2 onward.
    hi = Q(2,3)+Q(2,81)+Q(2,5*3**5)/(1-Q(1,9))
    assert hi < Q(694,1000) and base + logpart*hi < 0
    assert Q(3,10) < fhh < Q(9,20)
    assert -Q(1,5) < fs < -Q(1,10)
    assert Q(9,20)/8+Q(1,5)/5 < Q(1,10) < Q(3,10)/2
    assert Q(2,10) > Q(1,10)
    print("Anchor determinant:", anchor_det)
    print("F_hh =", fhh, "F_s =", fs)
    print("F_hx =", base, "+", logpart, "* log(2) < 0")
    print("Exact local identities and margins passed.")


if __name__ == "__main__":
    check()

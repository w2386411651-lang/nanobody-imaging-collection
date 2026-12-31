"""Exact finite-table concordance bounds with unrestricted missing orders.
Run python missing.py from this directory. No individual orders are exported.
"""
import csv
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, groupby
from math import comb
from pathlib import Path


def dp(B, U):
    """Place complete known blocks and distinct missing items. Scores doubled."""
    full = (1 << len(U)) - 1

    def extend(h, left, added):
        old = [x for b in B[:h] for x in b]
        old.extend(x for i, x in enumerate(U) if left >> i & 1)
        gain = comb(len(added),2) + 2 * sum(y < x for x in added for y in old)
        a,b = solve(h,left)
        return a + gain, b + gain

    @lru_cache(None)
    def solve(k, mask):
        if not k and not mask:
            return 0,0
        # Which item or intact tied block could come last?
        opts = [extend(k-1,mask,B[k-1])] if k else []
        opts.extend(extend(k,mask^(1<<i),(x,)) for i,x in enumerate(U) if mask>>i&1)
        return min(a for a,b in opts), max(b for a,b in opts)

    lo,hi = solve(len(B), full)
    above = [extend(len(B),full^(1<<i),(x,)) for i,x in enumerate(U)]
    return lo,hi,min(a for a,b in above),max(b for a,b in above)


def aggregate(rows, net, all_missing):
    def signal(r):
        return Q(r['signal']) - (Q(r['background']) if net else 0)

    known = sorted((-Q(r['kd']),signal(r)) for r in rows if r['status']=='value')
    B = tuple(tuple(x for _,x in members) for _,members in groupby(known,key=lambda z:z[0]))
    U = tuple(signal(r) for r in rows if r['status']=='NBD' or
              (all_missing and r['status']=='other'))
    K = tuple(x for z in B for x in z)
    n = len(K) + len(U)
    assert len(set(K + U)) == n
    assert len(K)==11 and len(B)==10 and len(U)==(9 if all_missing else 7)
    fixed = sum(1 if a==b else 2*int(x<y) for (a,x),(b,y) in combinations(known,2))
    lo,hi,top_lo,top_hi = dp(B,U)
    # Second proof: individual best/worst gaps are jointly feasible (missing.md).
    scores = [[sum((y<x)==(j<gap) for j,block in enumerate(B) for y in block)
               for gap in range(len(B)+1)] for x in U]
    uu = comb(len(U),2)
    assert lo == fixed + 2*sum(map(min,scores))
    assert hi == fixed + 2*(sum(map(max,scores))+uu)
    below = fixed + 2*sum(z[0] for z in scores)
    above = fixed + 2*sum(z[-1] for z in scores)
    assert lo <= below <= below + 2*uu <= hi
    assert lo <= top_lo <= above <= above + 2*uu <= top_hi <= hi
    points = [fixed,lo,hi,top_lo,top_hi,below,below+2*uu,below+uu,above,above+2*uu]
    return ['I','signal-background' if net else 'signal','NBD+other' if all_missing else 'NBD',
            n,len(U),comb(n,2),*(f'{x//2}.{5*(x%2)}' for x in points)]


def main():
    with Path('source/observations.csv').open(encoding='utf-8-sig',newline='') as f:
        rows = [r for r in csv.DictReader(f) if r['series']=='I']
    assert len(rows)==20
    output = [aggregate(rows,net,all_missing)
              for all_missing in (False,True) for net in (False,True)]
    with Path('missing.csv').open('w',encoding='utf-8',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(('series metric missing n unknown pairs known_score min_score max_score '
                    'one_top_min one_top_max all_below_min all_below_max all_below_tied '
                    'all_above_min all_above_max').split())
        w.writerows(output)
    print('Checked four aggregate scenarios by two methods. See missing.csv.')


if __name__ == '__main__':
    main()

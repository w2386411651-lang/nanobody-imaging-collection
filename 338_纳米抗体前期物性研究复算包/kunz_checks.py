"""Additional checks on the 8 paired image-reading intervals.
Run python -B kunz_checks.py inputs/kunz17.pdf alongside kunz.py.
No row-level data or images are emitted.
"""
import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
import json
from math import factorial, prod
from pathlib import Path

import pypdf
import kunz

N = 8
PAIRS = list(combinations(range(N), 2))


def check_caption(path):
    caption = " ".join(pypdf.PdfReader(path).pages[18].extract_text().split())
    if ("same dromedary nanobodies as listed in panel B" not in caption
            or "All measurements were done in triplicate." not in caption):
        raise ValueError("Review pairing and caption.")


def offset(m, pad=2):
    # With ±2 px at each tick endpoint and with all marks remaining
    # inside the tick interval, extrema are the two simultaneous shifts.
    def convert(p, anchors):
        upper, lower = map(Q, anchors)
        def f(y):
            return 75 - 35*(y-upper)/(lower-upper)
        return [(f(b+pad+2), f(a-pad-2)) for a, b in p]
    X = convert(m[0], (73.5, 555))
    Y = convert(m[1], (802, 1283.5))
    intervals = [(a-d, b-c) for (a, b), (c, d) in zip(X, Y)]
    gap = max(a for a, b in intervals) - min(b for a, b in intervals)
    most = max(sum(a<=x<=b for a, b in intervals) for x, _ in intervals)
    # Allow independent choices in the per-row difference intervals.
    return dict(residual_after_common_offset_degC_lower=float(max(gap, 0)/2),
                min_exceptions_lower=N-most, all_pairs_same_sign_possible=bool(
                    min(b for a, b in intervals)>=0 or max(a for a, b in intervals)<=0),
                absolute_difference_mean_lower=float(sum(max(a,-b,0)
                                                          for a,b in intervals)/N))


def directed(m, d, strict):
    # At equal endpoints, only a strictly ranked realization needs an edge.
    return {(i,j) for i, (a,b) in enumerate(m)
            for j, (c,e) in enumerate(m) if b+2*d<c or (strict and b+2*d==c)}


def dynamic(panels, d):
    # Topological orders in the second interval order. For each order,
    # optimize the first with subset dynamic programming. For a proposed
    # first remaining item count discrepancies with all later items.
    A, B = (directed(p, d, True) for p in panels)
    def preds(D):
        return [sum(1<<j for j in range(N) if (j,i) in D) for i in range(N)]
    a, b = preds(A), preds(B)
    @lru_cache(None)
    def moves(mask):
        return [i for i in range(N) if mask & (1<<i) and not a[i]&mask]
    def orders(mask, before):
        if mask == 0:
            yield before
        for i in range(N):
            if mask & (1<<i) and not b[i]&mask:
                state = before.copy()
                state[i] = full^mask
                yield from orders(mask^(1<<i),state)
    full = (1<<N)-1
    low, high = len(PAIRS), 0
    for before in orders(full, [0]*N):
        @lru_cache(None)
        def solve(mask):
            if not mask:
                return 0,0
            best, worst = len(PAIRS), 0
            for i in moves(mask):
                cost = (before[i]&mask).bit_count()
                x,y = solve(mask^(1<<i))
                best,worst = min(best,x+cost),max(worst,y+cost)
            return best, worst
        a0, b0 = solve(full)
        low, high = min(low, a0),max(high,b0)
    U, V = (directed(p, d, False) for p in panels)
    conflict = {(i,j) for i,j in U if (j,i) in V}
    # In a triple with one forced reversal, a strict middle element of
    # the reversed chain can force at least one further discordance.
    extra = False
    for i,j in conflict:
        for k in range(N):
            if ((j,k) in V and (k,i) in V and (k,j) not in U and (i,k) not in U):
                extra = True
            if ((i,k) in U and (k,j) in U and (k,i) not in V and (j,k) not in V):
                extra = True
    proof = len(conflict)+int(extra)
    if proof != low:
        raise AssertionError("Simple proof not tight for these inputs.")
    return dict(padding_px=d, forced=len(conflict), extra_from_triple=int(extra),
                ties_allowed_lower=proof, strict_dp_min=low, strict_dp_max=high)


def resample(panels,d=2):
    A,B=(directed(p,d,False) for p in panels)
    edges=[(i,j) for i,j in A if (j,i) in B]
    # Exact multinomial weights over unordered multisets reproduce all
    # eight independent uniform draws with replacement. Repeated copies
    # of the same item cannot be strictly reversed.
    hist=Counter()
    hist_distinct=Counter()
    for mult in combinations_with_replacement(range(N),N):
        c=Counter(mult)
        mass=factorial(N)//prod(factorial(q) for q in c.values())
        numerator=sum(c[i]*c[j] for i,j in edges)
        denominator=sum(c[i]*c[j] for i,j in PAIRS)
        hist[numerator]+=mass
        if denominator:
            hist_distinct[Q(numerator,denominator)]+=mass
    if sum(hist.values())!=N**N or sum(hist_distinct.values())!=N**N-N:
        raise AssertionError("Bootstrap multiplicities failed.")
    def qtls(h):
        def quantile(q):
            running=0
            for k in sorted(h):
                running+=h[k]
                if running>=q*sum(h.values()):
                    return float(k)
        return [quantile(q) for q in (Q(1,40),Q(1,2),Q(39,40))]
    loo=[sum(k not in (i,j) for i,j in edges) for k in range(N)]
    return dict(padding_px=d, ordered_resamples=N**N, forced_reversals_out_of_28_q025_q50_q975=qtls(hist),
                forced_fraction_excluding_same_original_q025_q50_q975=qtls(hist_distinct),
                undefined_all_same=N, fraction_no_forced_reversals=hist[0]/N**N,
                leave_one_out_forced_reversals_out_of_21=[min(loo),max(loo)])


def analyze(path):
    z = kunz.envelope(kunz.load(path))[0]
    check_caption(path)
    return dict(common_offset=offset(z), resampling=resample(z),
                independent=[dynamic(z,d) for d in (2,9,16,23,30)])


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("pdf",type=Path)
    print(json.dumps(analyze(cli.parse_args().pdf),indent=2,allow_nan=False))

"""Read four series of anonymous pixel intervals and print summary bounds.

No order or individual series score is reported. Run python -B check_orders.py.
A constant additive axis origin at each position is irrelevant to feasibility.
"""
import csv
import json
from fractions import Fraction as F
from itertools import combinations, permutations
from math import lcm
from pathlib import Path


RATES = {'G': F(300,2087), 'H': F(150,1044), 'I': F(90,1044)}
KEYS = ('LS', 'LD', 'BS', 'BD')
ORDERS = list(permutations(range(4)))
DROP = {('G',2), ('G',7), ('H',1), ('I',1)}


def load_intervals():
    groups = {}
    visible = set()
    with (Path(__file__).parent/'readings.csv').open(encoding='utf-8-sig', newline='') as f:
        for row in csv.DictReader(f):
            k = row['series']
            if k not in KEYS:
                continue
            g = row['panel'], int(row['pos'])
            a, b = F(row['pixel_first']), F(row['pixel_last'])
            # These archived widths separate the two readings from wide
            # occlusion bands. Fail on an unrecognized intermediate width.
            if not (0 <= b-a <= 2 or b-a >= 17):
                raise ValueError('Unclassified interval width')
            if b-a <= 2:
                visible.add((g,k))
            per = groups.setdefault(g,{})
            if k in per:
                raise ValueError('Repeated position')
            factor = RATES[g[0]]
            per[k] = (-(b+2)*factor, -(a-2)*factor)
    if len(groups) != 20 or any(set(v) != set(KEYS) for v in groups.values()):
        raise ValueError('Incomplete grid')
    # Double the endpoint denominator so threshold search never skips
    # a change of order constraints when both ends move by one tolerance.
    scale = 2*lcm(*(x.denominator for g in groups.values() for p in g.values() for x in p))
    data = {g:tuple(tuple(int(t*scale) for t in v[k]) for k in KEYS)
            for g,v in groups.items()}
    readable = {g for g in groups if all((g,k) in visible for k in KEYS)}
    return data, readable, scale


def acyclic(groups, radius):
    # A disjoint pair of widened intervals forces one directed edge.
    # All positions share the same order, so remove sources in their union.
    incoming = [set() for _ in KEYS]
    for group in groups:
        for i,(_,hi) in enumerate(group):
            for j,(lo,_) in enumerate(group):
                if hi+radius < lo-radius:
                    incoming[j].add(i)
    alive = set(range(4))
    while alive:
        zero = {v for v in alive if incoming[v].isdisjoint(alive)}
        if not zero:
            return False
        alive -= zero
    return True


def fits(intervals, order, radius):
    # Independent check: take the smallest feasible value at each step.
    value = intervals[order[0]][0]-radius
    for idx in order[1:]:
        lo,hi = intervals[idx]
        value = max(value,lo-radius)
        if value > hi+radius:
            return False
    return True


def coverage(groups, radius):
    return {sum(1<<j for j,g in enumerate(groups) if fits(g,o,radius)) for o in ORDERS}


def analyze(groups, scale):
    n = len(groups)
    full = (1<<n)-1
    lo, hi = -1, 1
    while not acyclic(groups,hi):
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if acyclic(groups,mid):
            hi = mid
        else:
            lo = mid
    # Confirm both sides of the exact threshold over all 24 permutations.
    if full not in coverage(groups,hi) or (hi and full in coverage(groups,hi-1)):
        raise ArithmeticError('Graph and ordered scans disagree')
    masks = coverage(groups,0)
    deleted = n-max(m.bit_count() for m in masks)
    layer = {0}
    for k in range(1,n+1):
        layer = {a|b for a in layer for b in masks}
        if full in layer:
            break
    else:
        raise ArithmeticError('No complete cover')
    # For this archive, a matching lower bound is certified by k positions
    # that are pairwise incompatible, each requiring its own order.
    conflicts = {(i,j) for i,j in combinations(range(n),2)
                 if not acyclic((groups[i],groups[j]),0)}
    if not any(all(p in conflicts for p in combinations(subset,2))
               for subset in combinations(range(n),k)):
        raise ArithmeticError('No matching incompatibility certificate')
    bound = F(hi,scale)
    return {'n':n, 'minimax_pp':float(bound), 'exact_pp':str(bound),
            'min_positions_to_drop':deleted, 'min_orders_to_cover':k}


def main():
    data, readable, scale = load_intervals()
    cases = {'all':set(data), 'G_only':{g for g in data if g[0]=='G'},
             'without_shared':set(data)-DROP, 'four_readable':readable}
    out = {name:analyze([data[g] for g in sorted(ids)],scale)
           for name,ids in cases.items()}
    print(json.dumps(out,indent=2))


if __name__ == '__main__':
    main()


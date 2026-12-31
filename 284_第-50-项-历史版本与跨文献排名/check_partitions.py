"""Exact sensitivity to within-label regrouping; summary only.

Run python -B check_partitions.py. Each set partition is counted once.
Counts describe this finite collection, not a sampling distribution.
"""
import csv
import json
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import lcm
from pathlib import Path


SOURCE = Path(__file__).resolve().parent / 'source' / 'scores83.csv'
PAIRS = (('first','final'), ('final','jan'), ('final','printed'))
LABELS = ('U1','U2','U3')
ZERO = (0,)*len(PAIRS)


def read_groups():
    groups = defaultdict(list)
    ids = []
    with SOURCE.open(encoding='utf-8-sig', newline='') as stream:
        for r in csv.DictReader(stream):
            ids.append(int(r['row']))
            y = Fraction(r['actual'])
            loss = {k: abs(Fraction(r[k])-y) for pair in PAIRS for k in pair}
            groups[r['group'].strip()].append(tuple(loss[a]-loss[b] for a,b in PAIRS))
    known = [v for k,v in groups.items() if k.startswith('D')]
    unknown = [groups[k] for k in LABELS]
    if not (len(ids) == len(set(ids)) == 83 and len(known) == 14
            and sum(map(len,known)) == 70 and list(map(len,unknown)) == [3,7,3]):
        raise ValueError('Unexpected sizes or labels')
    # A common integer unit handles both the scores and all block sizes.
    den = lcm(*(d.denominator for g in groups.values() for r in g for d in r))
    scale = den * lcm(*range(1,max(map(len,groups.values()))+1))
    def convert(g):
        return [tuple(int(x*scale) for x in row) for row in g]
    return list(map(convert,known)), list(map(convert,unknown)), scale


def add(a,b):
    return tuple(x+y for x,y in zip(a,b,strict=True))


def block_mean(values):
    sums = tuple(map(sum,zip(*values)))
    if any(x % len(values) for x in sums):
        raise ArithmeticError('Inexact block mean')
    return tuple(x//len(values) for x in sums)


def possibilities(rows):
    # A unique block contains the least remaining element. Enumerate the
    # subset of companions to it, then partition the complement. We save
    # only the block count and sums of block means, with multiplicity.
    @cache
    def solve(mask):
        if not mask:
            return ((0,ZERO),)
        anchor = mask & -mask
        rest = mask ^ anchor
        subset = rest
        stats = []
        while True:
            block = anchor | subset
            mean = block_mean([r for i,r in enumerate(rows) if block & (1<<i)])
            for n, v in solve(rest ^ subset):
                stats.append((1+n,add(mean,v)))
            if not subset:
                break
            subset = (subset-1) & rest
        return tuple(stats)
    results = solve((1<<len(rows))-1)
    # Independent check via Stirling numbers of the second kind.
    counts = Counter({0:1})
    for n in range(1,len(rows)+1):
        counts = Counter({k:counts[k-1]+k*counts[k] for k in range(1,n+1)})
    if Counter(k for k,_ in results) != counts:
        raise ArithmeticError('Partition counts failed')
    return results


def summarize(records):
    out = {'n_partitions': len(records)}
    for (a,b), col in zip(PAIRS, zip(*records),strict=True):
        out[f'{a}-{b}'] = {'min': float(min(col)), 'max': float(max(col)),
                         'negative': sum(x < 0 for x in col),
                         'zero': sum(x == 0 for x in col),
                         'positive': sum(x > 0 for x in col)}
    return out


def run(known, choices, scale, expected):
    groups = defaultdict(list)
    fixed = tuple(map(sum,zip(*(block_mean(g) for g in known))))
    for selection in product(*choices):
        n = len(known)
        total = fixed
        for k, sums in selection:
            n += k
            total = add(total,sums)
        groups[n].append(tuple(Fraction(x,n*scale) for x in total))
    all_records = [item for bucket in groups.values() for item in bucket]
    if len(all_records) != expected:
        raise ArithmeticError('Wrong total number of partitions')
    return {'overall':summarize(all_records),
            'by_total_groups':{k:summarize(groups[k]) for k in sorted(groups)}}


def main():
    known, unknown, scale = read_groups()
    unrestricted = [possibilities(g) for g in unknown]
    restricted = [[(1, block_mean(g))] for g in unknown]
    restricted[1] = unrestricted[1]
    out = {'U2_only':run(known,restricted,scale,877),
           'within_U_labels':run(known,unrestricted,scale,21925)}
    print(json.dumps(out, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()


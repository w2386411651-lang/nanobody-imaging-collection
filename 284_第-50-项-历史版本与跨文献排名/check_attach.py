"""Exact independent audit using integer partitions and the rearrangement inequality.

The input has two decimal places at most. All objectives before final formatting
are exact integer multiples of 1 / (100 * lcm(1, ..., 29)) for the sum of means.
The program emits aggregate bounds only. Run with Python 3.10 or later.
"""
import csv
from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from functools import lru_cache
from math import lcm
from pathlib import Path


def cents(s):
    v = Decimal(s) * 100
    assert v == int(v)
    return int(v)


def partitions(n, cap):
    """All decreasing partitions of n of length at most cap."""
    def gen(left, slots, high, prefix):
        if left == 0:
            yield prefix
        elif slots:
            for a in range(min(high, left), (left - 1) // slots, -1):
                yield from gen(left - a, slots - 1, a, prefix + (a,))
    yield from gen(n, cap, n, ())


def solve():
    path = Path(__file__).resolve().parent / 'source' / 'scores83.csv'
    counts = Counter()
    totals = defaultdict(lambda: [0, 0])
    free = []
    with path.open(encoding='utf-8-sig', newline='') as src:
        for row in csv.DictReader(src):
            observed, first, final, jan = (cents(row[x]) for x in ('actual', 'first', 'final', 'jan'))
            d = (abs(first - observed) - abs(final - observed),
                 abs(final - observed) - abs(jan - observed))
            group = row['group']
            if group.startswith('D'):
                counts[group] += 1
                totals[group][0] += d[0]
                totals[group][1] += d[1]
            else:
                assert group.startswith('U')
                free.append(d)

    m, h = len(free), len(counts)
    assert (m, h, sum(counts.values())) == (13, 14, 70)
    maxsize = max(counts.values()) + m
    unit = lcm(*range(1, maxsize + 1))
    inv = [0] + [unit // n for n in range(1, maxsize + 1)]

    # Order of objectives: first-final min, max, final-jan min, max.
    def order(rows):
        return [sorted((v[j] for v in rows), reverse=rev)
                for j in (0, 1) for rev in (False, True)]

    def dot(coefficients, ordered_rows):
        return tuple(sum(x * y for x, y in zip(coefficients, values, strict=True))
                     for values in ordered_rows)

    free_order = order(free)

    @lru_cache(maxsize=65536)
    def free_contribution(sorted_sizes):
        # A group of final size n with t additions contributes t positions of
        # weight 1/n. Sorted positions allow independent exact extrema for the
        # free rows by rearrangement, without constructing a row allocation.
        return dot([inv[n] for n in sorted_sizes], free_order)

    sizes = Counter(counts.values())
    classes = []
    for n, mult in sorted(sizes.items(), key=lambda t: -t[1]):
        block = order([totals[g] for g in counts if counts[g] == n])
        choices = []
        for used in range(m + 1):
            for p in partitions(used, mult):
                # For equal initial sizes, permutations of the number added
                # do not change the free positions. The initial totals can be
                # sorted independently against descending weights 1/(n+t).
                gains = (0,) * (mult - len(p)) + tuple(reversed(p))
                fixed = dot([inv[n + t] for t in gains], block)
                slots = tuple(n + t for t in p for _ in range(t))
                choices.append((used, fixed, slots))
        classes.append(choices)

    fresh = [[(len(p), tuple(t for t in p for _ in range(t)))
              for p in partitions(rem, rem)] for rem in range(m + 1)]
    bounds = [[None] * 4 for _ in range(m + 1)]
    visited = [0] * (m + 1)

    def scan(j, rem, slots, a, b, c, d):
        if j < len(classes):
            for used, (e, f, g, i), ext in classes[j]:
                if used > rem:
                    break
                scan(j + 1, rem - used, slots + ext, a + e, b + f, c + g, d + i)
            return
        for k, ext in fresh[rem]:
            v, w, x, y = free_contribution(tuple(sorted(slots + ext)))
            z = bounds[k]
            if not visited[k] or a + v < z[0]:
                z[0] = a + v
            if not visited[k] or b + w > z[1]:
                z[1] = b + w
            if not visited[k] or c + x < z[2]:
                z[2] = c + x
            if not visited[k] or d + y > z[3]:
                z[3] = d + y
            visited[k] += 1

    scan(0, m, (), 0, 0, 0, 0)
    # Verify the counts of shapes by a generating function. Each class of q
    # fixed groups contributes product_{i=1..q}(1-z^i)^-1. Exactly k new
    # groups contribute z^k times the same product with q=k.
    coef = [1] + [0] * m
    for q in sizes.values():
        for i in range(1, q + 1):
            for j in range(i, m + 1):
                coef[j] += coef[j - i]
    for k in range(m + 1):
        if k:
            for j in range(k, m + 1):
                coef[j] += coef[j - k]
        assert visited[k] == coef[m - k]
    for j in (0, 1):
        direct = sum(totals[g][j] * inv[n] for g, n in counts.items()) + sum(v[j] for v in free) * unit
        assert bounds[m][2 * j] == bounds[m][2 * j + 1] == direct
    return [(k, visited[k], tuple(vals), (h + k) * 100 * unit) for k, vals in enumerate(bounds)]


if __name__ == '__main__':
    print('k,shapes,first_minus_final_min,first_minus_final_max,final_minus_jan_min,final_minus_jan_max')
    with localcontext() as context:
        context.prec = 40
        for k, count, vals, denom in solve():
            print(k, count, *(format(Decimal(z) / denom, '.12f') for z in vals), sep=',')

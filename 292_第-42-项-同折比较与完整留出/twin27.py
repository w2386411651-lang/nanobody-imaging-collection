"""Exact two-extra-round lower bound and witnesses for stratum 27 only.

Every missing edge must share a first or second new coordinate.
No outcomes, additional optimizers or symmetry assumptions are used.
Run python -B twin27.py, or use solutions() for all optimal assignments.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from common import idx, groups, orig, caps

if not __debug__:
    raise RuntimeError('Run with assertions enabled')

LABELS = range(3)
CODES = tuple(product(LABELS, repeat=2))
FULL = (1 << len(CODES)) - 1
QUOTA = caps[27]
VERTICES = sorted(idx[27])
assert VERTICES == sorted(groups[22]) == list(range(348, 380))
assert QUOTA == (11, 11, 10)
EDGES = [(x, y) for x, y in combinations(VERTICES, 2)
         if all(i != j for i, j in zip(orig[x], orig[y]))]
assert len(EDGES) == 159
NEIGHBORS = {x: [] for x in VERTICES}
for x, y in EDGES:
    NEIGHBORS[x].append(y)
    NEIGHBORS[y].append(x)
MASKS = tuple(tuple(sum(1 << k for k, code in enumerate(CODES) if code[r] == f)
                    for f in LABELS) for r in range(2))
MATCHES = [MASKS[0][i] | MASKS[1][j] for i, j in CODES]


@lru_cache(None)
def supported(domain):
    # The union of all labels compatible with at least one remaining code.
    mask = 0
    for k in range(9):
        if domain & (1 << k):
            mask |= MATCHES[k]
    return mask


def round_bound(domains, masks):
    # Every row whose domain lies in fold f must enter f. Every row
    # whose domain misses f is excluded. Excess and deficit have the
    # same sum in a fixed-size round, hence the larger lower bound applies.
    excess = deficit = 0
    for f, mask in enumerate(masks):
        lo = sum(d & mask == d for d in domains.values())
        hi = sum(bool(d & mask) for d in domains.values())
        excess += max(0, lo - QUOTA[f])
        deficit += max(0, QUOTA[f] - hi)
    return max(excess, deficit)


def profile(w):
    return tuple(tuple(sum(code[r] == f for code in w.values()) for f in LABELS)
                 for r in range(2))


def fee(p):
    return sum(abs(c - d) for m in p for c, d in zip(m, QUOTA)) // 2


def solutions(budget=4, stats=None):
    if stats is None:
        stats = Counter()

    def visit(dom):
        stats['nodes'] += 1
        if sum(round_bound(dom, m) for m in MASKS) > budget:
            stats['pruned'] += 1
            return
        x = min((i for i, d in dom.items() if d.bit_count() > 1),
                key=lambda i: (dom[i].bit_count(), -len(NEIGHBORS[i]), i),
                default=None)
        if x is None:
            w = {v: CODES[d.bit_length() - 1] for v, d in dom.items()}
            assert all(w[i][0] == w[j][0] or w[i][1] == w[j][1] for i, j in EDGES)
            assert fee(profile(w)) <= budget
            stats['leaves'] += 1
            yield w
            return
        for k in range(9):
            if not dom[x] & (1 << k):
                continue
            d = dom.copy()
            d[x] = 1 << k
            stack = [x]
            valid = True
            while stack and valid:
                i = stack.pop()
                allowed = supported(d[i])
                for j in NEIGHBORS[i]:
                    new = allowed & d[j]
                    if not new:
                        stats['contradiction'] += 1
                        valid = False
                        break
                    if new != d[j]:
                        d[j] = new
                        stack.append(j)
            if valid:
                yield from visit(d)

    yield from visit(dict.fromkeys(VERTICES, FULL))


def main():
    st = Counter()
    found = list(solutions(4, st))
    counts = Counter(profile(w) for w in found)
    assert len(found) == len({tuple(w.items()) for w in found})
    print('Stratum 27, edges:', len(EDGES), 'search:', st)
    print('Solutions by cost:', Counter(fee(profile(w)) for w in found))
    assert len(found) == 32 and all(fee(p) == 4 for p in counts)
    choices = [(13, 9, 10), (13, 10, 9), (9, 13, 10), (10, 13, 9)]
    assert counts == Counter({p: 2 for p in product(choices, repeat=2)})
    print('Example, rows 348..379 inclusive:', profile(found[0]))
    print(' '.join(str(a) + str(b) for a, b in found[0].values()))


if __name__ == '__main__':
    main()

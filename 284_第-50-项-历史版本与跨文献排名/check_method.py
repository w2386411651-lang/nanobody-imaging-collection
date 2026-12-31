"""Independent exact check by exhaustive enumeration of method-specific groupings."""
import csv
import json
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction
from math import lcm
from pathlib import Path


def cents(value):
    scaled = 100 * Decimal(value)
    assert scaled == int(scaled)
    return int(scaled)


def read_data():
    fixed, free, method = defaultdict(dict), defaultdict(list), {}
    path = Path(__file__).resolve().parent / 'source' / 'scores83.csv'
    with path.open(encoding='utf-8-sig', newline='') as src:
        for r in csv.DictReader(src):
            y, a, b, c = (cents(r[col]) for col in ('actual', 'first', 'final', 'jan'))
            x, z = abs(a-y) - abs(b-y), abs(b-y) - abs(c-y)
            m, g = r['method'], r['group']
            if g.startswith('D'):
                assert method.setdefault(g, m) == m
                n, s, t = fixed[m].get(g, (0, 0, 0))
                fixed[m][g] = (n+1, s+x, t+z)
            else:
                assert g.startswith('U')
                free[m].append((x, z))
    assert len(method) == 14 and sum(map(len, free.values())) == 13
    assert sum(n for block in fixed.values() for n, _, _ in block.values()) == 70
    return fixed, free


def enumerate_method(groups, rows, weight):
    # Label the original groups, but open each new group in order of first
    # appearance. This visits each admissible partition once without a bit mask.
    h, m = len(groups), len(rows)
    outcomes = {}
    initial_x = sum(s * weight[n] for n, s, _ in groups)
    initial_z = sum(t * weight[n] for n, _, t in groups)

    def walk(i, attached, x, z):
        if i == m:
            key = (len(groups), attached)
            r = outcomes.get(key)
            if r is None:
                outcomes[key] = [x, x, z, z, 1]
            else:
                if x < r[0]:
                    r[0] = x
                if x > r[1]:
                    r[1] = x
                if z < r[2]:
                    r[2] = z
                if z > r[3]:
                    r[3] = z
                r[4] += 1
            return
        a, b = rows[i]
        for j in range(len(groups)):
            old = groups[j]
            n, s, t = old
            groups[j] = (n+1, s+a, t+b)
            walk(i+1, attached + (j < h),
                 x - s*weight[n] + (s+a)*weight[n+1],
                 z - t*weight[n] + (t+b)*weight[n+1])
            groups[j] = old
        groups.append((1, a, b))
        walk(i+1, attached, x + a*weight[1], z + b*weight[1])
        groups.pop()

    walk(0, 0, initial_x, initial_z)
    # Independently count the choices of attached rows, target groups and
    # partitions of the remaining rows using Stirling numbers of the second kind.
    from math import comb
    stirling = [[1]]
    for n in range(1, m+1):
        prev = stirling[-1] + [0]
        stirling.append([0] + [prev[k-1] + k*prev[k] for k in range(1, n+1)])
    expected = {(h+k, a): comb(m, a)*h**a*s for a in range(m+1)
                for k, s in enumerate(stirling[m-a]) if s*h**a}
    assert expected == {key: v[4] for key, v in outcomes.items()}
    return outcomes


def main():
    fixed, free = read_data()
    unit = lcm(*range(1, 30))
    weight = [0] + [unit // n for n in range(1, 30)]
    totals = {(0, 0): (0, 0, 0, 0, 1)}
    for method in sorted(set(fixed) | set(free)):
        block = enumerate_method(list(fixed[method].values()), free[method], weight)
        merged = {}
        for (n, a), u in totals.items():
            for (k, b), v in block.items():
                key = (n+k, a+b)
                p, q, r, s = (u[i]+v[i] for i in range(4))
                count = u[4]*v[4]
                if key in merged:
                    w = merged[key]
                    p, q, r, s = min(p,w[0]), max(q,w[1]), min(r,w[2]), max(s,w[3])
                    count += w[4]
                merged[key] = p, q, r, s, count
        totals = merged

    def value(n, v):
        return Fraction(v, 100 * unit * n)

    def endpoints(i):
        return [round(float(op(value(n, v[i+j]) for (n, _), v in totals.items())), 12)
                for j, op in enumerate((min, max))]

    low = [min(value(n, v[0]) for (n, b), v in totals.items() if b == a)
           for a in range(14)]
    threshold = next((a for a, v in enumerate(low) if v < 0), None)
    print(json.dumps({
        'groupings': sum(v[4] for v in totals.values()),
        'first_minus_final': endpoints(0),
        'final_minus_jan': endpoints(2),
        'min_attached_for_negative_first_minus_final': threshold,
        'min_first_minus_final_by_attached_0_to_13': [round(float(z), 12) for z in low],
    }, indent=2))


if __name__ == '__main__':
    main()

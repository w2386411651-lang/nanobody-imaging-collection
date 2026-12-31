"""Independent exact audit of method regrouping on the anonymous 64-row panel.

Run with Python 3.12, e.g. python -B check_methods.py. No arguments or writes.
Standard output is a CSV summary. All differences are keyed minus bayes.
"""
import csv
from bisect import bisect_left
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ROOT = Path(__file__).resolve().parent / 'source'


def load(name):
    with (ROOT / (name + '.csv')).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


roster = {int(v['ordinal_in_comparison']) for v in load('ordinals')
          if v['name_literal'] == v['input_field_literal'] == v['kept_in_compatible_76'] == '1'}
data = {int(v['row']): v for v in load('ranks')}
mapping = {int(v['row83']): (v['compatible'], int(v['multiplicity'])) for v in load('original')}
reversals = load('reversals')
prior = [frozenset(map(int, v['dropped'].split())) for v in reversals]
assert len(prior) == len(set(prior)) == 144 and len(roster) == 64
assert all(len(r) == 7 and r <= roster for r in prior)
assert len(set(data[i]['source'] for i in mapping)) == 1
assert set(mapping) & roster == {i for i in roster if data[i]['source'] == data[min(mapping)]['source']}


def groups(mode):
    result = defaultdict(list)
    ignored = set()
    methods = {}
    for i in sorted(roster):
        r = data[i]
        t = r['method']
        if mode != 'published' and i in mapping:
            t, multiplicity = mapping[i]
            if (mode == 'omitStudy' or (multiplicity > 1 and mode.endswith('_unique'))
                    or (t == 'either' and mode.startswith('omitEither'))):
                ignored.add(i)
                continue
            if t == 'either':
                t = 'dye' if mode.startswith('eitherDye') else 'CD'
        methods[i] = t
    for i, j in combinations(methods, 2):
        a, b = data[i], data[j]
        if a['source'] != b['source'] or not a['source'].startswith('10.'):
            continue
        if a['y'] == b['y'] or methods[i] != methods[j]:
            continue
        if int(a['y']) > int(b['y']):
            a, b = b, a
        def two(k):
            return 1 if a[k] == b[k] else 2 * int(int(a[k]) < int(b[k]))
        result[a['source']].append((i, j, two('keyed') - two('bayes')))
    return [tuple(e) for _, e in sorted(result.items())], ignored


def score(graphs, omit=frozenset()):
    n = 0
    m = 0
    parts = []
    for edges in graphs:
        vals = [d for i, j, d in edges if i not in omit and j not in omit]
        if vals:
            parts.append(Fraction(sum(vals), 2 * len(vals)))
            n += len(vals)
            m += sum(vals)
    assert parts
    return n, len(parts), sum(parts) / len(parts), Fraction(m, n * 2)


def skyline(points):
    # Each tuple holds twice the net count, twice the sum of paper ratios and a witness.
    # Retain only points that can minimize a coordinate at this exact deletion cost.
    best = None
    for raw, ratio, drop in sorted(points):
        if best is None or ratio < best:
            best = ratio
            yield raw, ratio, drop


@lru_cache(None)
def subgraphs(edges):
    # Enumerate induced subgraphs by adding one retained row at a time.
    vertices = sorted({r for a,b,_ in edges for r in (a,b)})
    adjacent = [[] for _ in vertices]
    for i,j,d in edges:
        ai,aj = vertices.index(i), vertices.index(j)
        adjacent[ai].append((1 << aj, d))
        adjacent[aj].append((1 << ai, d))
    size = 1 << len(vertices)
    sums = [0] * size
    degree = [0] * size
    buckets = defaultdict(dict)
    for mask in range(size):
        if mask:
            k = mask.bit_length()-1
            rest = mask ^ (1 << k)
            sums[mask],degree[mask] = sums[rest],degree[rest]
            for bit,margin in adjacent[k]:
                if rest & bit:
                    sums[mask] += margin
                    degree[mask] += 1
        v = sums[mask]
        n = degree[mask]
        key = (len(vertices) - mask.bit_count(), bool(n))
        points = buckets[key]
        # A fixed (n,v) needs only one actual witness under the same cost.
        if (n,v) not in points:
            points[n,v] = tuple(r for j,r in enumerate(vertices) if not (mask >> j & 1))
    return {k: list(skyline((s, Fraction(s,n or 1), w) for (n,s),w in v.items()))
            for k,v in buckets.items()}


def combine(blocks, keep):
    # Build the left or right half independently, retaining a staircase for each cost.
    out = {0: [(0, Fraction(0), ())]}
    for block in blocks:
        q = defaultdict(list)
        for d0, past in out.items():
            for (d,active), nxt in block.items():
                if keep and not active:
                    continue
                q[d0+d].extend((p+r, v+t, s+w) for p,v,s in past for r,t,w in nxt)
        out = {d: list(skyline(v)) for d,v in q.items()}
    return out
def minimum(graphs, keep):
    # Global signs use the unnormalized sums because both denominators are positive.
    # For each left point, search the right frontier for the best ratio whose raw
    # score still gives a negative total. Any original row appearing in no edge can
    # be left in the sample without affecting either sign.
    blocks = sorted((subgraphs(e) for e in graphs), key=len, reverse=True)
    left = combine(blocks[::2], keep)
    right = combine(blocks[1::2], keep)
    for budget in range(max(left) + max(right) + 1):
        for cost, candidates in left.items():
            allowed = right.get(budget - cost)
            if not allowed:
                continue
            xs = [z[0] for z in allowed]
            for x,y,w in candidates:
                i = bisect_left(xs, -x) - 1
                if i >= 0 and y + allowed[i][1] < 0:
                    drop = tuple(sorted(w + allowed[i][2]))
                    _, count, a, b = score(graphs, drop)
                    assert len(set(drop)) == budget and a < 0 and b < 0
                    assert not keep or count == len(graphs)
                    return budget, ' '.join(map(str,drop))
    return 'unattainable', ''


def main():
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow('mode rows papers pairs paper_exact pair_exact paper_pp pair_pp still_negative distinct_active_masks minimum retain_minimum witness retain_witness'.split())
    modes = ['published','eitherCD','eitherDye','omitEither','omitStudy',
             'eitherCD_unique','eitherDye_unique','omitEither_unique']
    for mode in modes:
        graphs,ignored = groups(mode)
        n,g,a,b = score(graphs)
        masks = []
        for row,r in zip(reversals, prior):
            count, papers, am, bm = score(graphs, r)
            if mode == 'published':
                assert (am, bm) == (Fraction(row['paper_exact']), Fraction(row['pair_exact']))
                assert count == int(row['pairs']) and papers == int(row['papers'])
            if am < 0 and bm < 0:
                masks.append(r - ignored)
        d,w = minimum(graphs,False)
        p,c = minimum(graphs,True)
        if mode == 'published':
            assert (n,g,len(masks),d,p) == (224,6,144,7,10)
        writer.writerow([mode,64-len(ignored),g,n,a,b,f'{100*float(a):.9f}',f'{100*float(b):.9f}',
                         len(masks),len(set(masks)),d,p,w,c])


if __name__ == '__main__':
    main()

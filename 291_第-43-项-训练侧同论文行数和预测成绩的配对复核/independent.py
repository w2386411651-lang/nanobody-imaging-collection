"""Exact independent recount of unadjusted contrasts in plan.md §§2–3.
Python 3.12, standard library. No imports from the implementation under test.
Use --csv some.csv to export all per-setting and equal-setting summaries,
or --check some.csv to verify a previously exported file exactly.
For pairs, scores and differences are proportions, not percentages.
For rows the scores are absolute errors in °C. Positive differences always
favor a higher count of training rows from the same paper.
"""
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import argparse
import csv
import gzip
import io
import json

if not __debug__:
    raise RuntimeError("Assertions required")
SRC = Path(__file__).resolve().parent / 'source'
HASH = {
    'numbers.json.gz': 'e58f51bcadfa46733c1c5c7db07cfc12afc076317cd945494880bf872719ed1c',
    'strata.csv': '91a487bb7085f1172e10a2332ecafee5dbf7f24bd97f3f1eaf2228499b583d3f',
    'papers.csv': 'bbcf5668bda77969bdd69809998a595eb3a15c93eac5c07edfb146f10f03172b',
    'multiple.csv': '2d0977c030ce054b2b4af5a171108ab0e071ef23f2e1b4a84eb35a63b2363033',
    'equal.csv': 'ea3192af4db15272e7319fdc784662e5abbf131cb75473183cd2e6832a1e3f17'
}
R = range(3)
K = range(56)
SCALE = 10**15


def read_bytes(name):
    buf = (SRC / name).read_bytes()
    assert sha256(buf).hexdigest() == HASH[name]
    return buf


def records(name):
    return list(csv.DictReader(io.StringIO(read_bytes(name + '.csv').decode('utf-8-sig'))))


def fixed(x):
    # Decimal input from the archive, converted to a common integer scale.
    n = Decimal(x) * SCALE
    assert int(n) == n and Fraction(x) == Fraction(int(n), SCALE)
    return int(n)


def load():
    z = json.loads(gzip.decompress(read_bytes('numbers.json.gz')), parse_float=Decimal)
    assert len(set(z['names'][:56])) == 56
    F = z['F']
    assert len(F) == 3 and all(Counter(v) == {0: 214, 1: 213, 2: 213} for v in F)
    for i, line in enumerate(records('strata')):
        assert i + 1 == int(line['row']) and z['groups'][i] == int(line['stratum'])
        assert all(F[t][i] == int(line[q]) for t, q in enumerate('abc'))
    Y = list(map(fixed, z['Y']))
    P = [[[fixed(x) for x in v] for v in model] for model in z['P'][:56]]
    assert len(Y) == 640 and len(P) == 56
    assert all(len(m) == 3 and all(len(v) == 640 for v in m) for m in P)
    blocks = defaultdict(set)
    for line in records('papers'):
        blocks[line['doi'], line['method']].add(int(line['row']) - 1)
    core = set.union(*blocks.values())
    assert len(core) == sum(map(len, blocks.values())) == 403
    assert sum(len(v) > 1 for v in blocks.values()) == 47
    ties = {(i, j) for v in blocks.values() for i, j in combinations(sorted(v), 2)
            if Y[i] == Y[j]}
    assert ties == {(int(x['i']) - 1, int(x['j']) - 1) for x in records('equal')}
    return F, Y, P, blocks, z['names'][:56]


def measurements(F, Y, P, blocks, include_merged):
    pub = defaultdict(set)
    for (d, m), V in blocks.items():
        pub[d].update(V)
    if include_merged:
        for x in records('multiple'):
            pub[x['doi']].add(int(x['row']) - 1)
    assert len(pub) == 58 and len(set.union(*pub.values())) == (405 if include_merged else 403)
    # Each train[d][t][a] counts DOI records in the complement of test fold a.
    train = {d: [[sum(F[t][k] != a for k in V) for a in R] for t in R]
             for d, V in pub.items()}

    support = Counter()
    samples = {'pair': [], 'row': []}
    for (d, m), v in blocks.items():
        for i in sorted(v):
            E = [train[d][t][F[t][i]] for t in R]
            score = [[abs(P[k][t][i] - Y[i]) for k in K] for t in R]
            samples['row'].append((d, E, score))
        for i, j in combinations(sorted(v), 2):
            if Y[i] == Y[j]:
                continue
            tset = [t for t in R if F[t][i] == F[t][j]]
            support[len(tset)] += 1
            if not tset:
                continue
            x, y = (i, j) if Y[i] > Y[j] else (j, i)
            E = [train[d][t][F[t][x]] for t in tset]
            score = [[int(P[k][t][x] >= P[k][t][y]) + int(P[k][t][x] > P[k][t][y])
                      for k in K] for t in tset]
            samples['pair'].append((d, E, score))
    assert support == {0: 821, 1: 1079, 2: 496, 3: 83}
    assert len(samples['pair']) == 1658 and len(samples['row']) == 403
    assert sum(min(E) == 0 for _, E, _ in samples['pair']) == 9
    return samples


def reduce_items(raw, mode):
    # With three rounds at most three contrasts exist, so multiplying by six
    # gives exact integer scores after averaging over admissible contrasts.
    out = []
    for d, E, values in raw:
        l, h = min(E), max(E)
        if l == h:
            continue
        edges = [(i, j) for i in range(len(E)) for j in range(len(E))
                 if E[i] < E[j] and (mode == 'all' or E[i] == l and E[j] == h)]
        assert len(edges) in (1, 2, 3)
        s = 6 // len(edges)
        low = [sum(values[i][k] for i, j in edges) * s for k in K]
        high = [sum(values[j][k] for i, j in edges) * s for k in K]
        low.append(sum(low))
        high.append(sum(high))
        out.append((d, l, low, high))
    return out

def groupsums(target, rows, names):
    bypaper = defaultdict(list)
    for d, _, lo, hi in rows:
        bypaper[d].append((lo, hi))
    for k, model in enumerate(names + ['mean56']):
        scale = 6 * (2 if target == 'pair' else SCALE) * (56 if k == 56 else 1)
        contributions = [[sum(a[k] for a, b in v), sum(b[k] for a, b in v), len(v)]
                         for v in bypaper.values()]
        for weighting in ('paper', 'unit'):
            if not rows:
                yield [weighting, model, 0, 0, '', '', '', '']
                continue
            if weighting == 'paper':
                a, b = [sum(Fraction(v[j], v[2]) for v in contributions)
                        / len(bypaper) / scale for j in (0, 1)]
            else:
                a, b = [Fraction(sum(v[j] for v in contributions), len(rows) * scale)
                        for j in (0, 1)]
            diff = b - a if target == 'pair' else a - b
            yield [weighting, model, len(rows), len(bypaper),
                   format(float(a), '.15g'), format(float(b), '.15g'),
                   format(float(diff), '.15g'), str(diff)]


def recount():
    F, Y, P, blocks, names = load()
    for linked in (True, False):
        samples = measurements(F, Y, P, blocks, linked)
        for key in ('pair', 'row'):
            for mode in ('extreme', 'all'):
                change = reduce_items(samples[key], mode)
                for code in ('combined', 'zero', 'positive'):
                    kept = [r for r in change if code == 'combined' or
                            (r[1] == 0) == (code == 'zero')]
                    for row in groupsums(key, kept, names):
                        yield [405 if linked else 403, key, mode, code, *row]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    flags = parser.add_mutually_exclusive_group()
    flags.add_argument('--csv', type=Path, help='export canonical summary')
    flags.add_argument('--check', type=Path, help='check exported bytes exactly')
    args = parser.parse_args()
    text = io.StringIO()
    writer = csv.writer(text, lineterminator='\n')
    writer.writerow('coverage target mode subset weight model n papers low high delta exact_delta'.split())
    for row in recount():
        writer.writerow(row)
        if row[5] == 'mean56':
            print(*row[:-1])
    data = text.getvalue().encode('utf-8-sig')
    digest = sha256(data).hexdigest()
    print('Summary SHA256', digest)
    if args.csv:
        args.csv.write_bytes(data)
    if args.check:
        assert args.check.read_bytes() == data
        print('Exact check passed.')


if __name__ == '__main__':
    main()

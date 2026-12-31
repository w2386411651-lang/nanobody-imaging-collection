"""Independent check via minimum-cost unit flows and residual optimality tests.

Run python -B check_split.py. Only reads panel.csv and held.csv in source/.
Each upper or lower limit is a separate optimization over complete assignments.
"""
from collections import deque
from csv import DictReader, writer
from fractions import Fraction
from math import lcm
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError('Run with assertions enabled')

BASE = Path(__file__).resolve().parent / 'source'
TOLERANCES = ('0', '0.00001', '0.0001', '0.005', '0.05', '0.5')
COLUMNS = ('actual', 'archived')


def read(filename, index, n):
    with (BASE / filename).open(encoding='utf-8-sig', newline='') as stream:
        rows = sorted(DictReader(stream), key=lambda r: int(r[index]))
    assert [int(r[index]) for r in rows] == list(range(1, n + 1))
    return rows


def parse(panel, held):
    # Exact rational parsing, then convert every input to a common unit.
    values = [tuple(Fraction(r[k]) for k in COLUMNS) for r in panel + held]
    limits = list(map(Fraction, TOLERANCES))
    scale = lcm(*(x.denominator for row in values for x in row),
                *(x.denominator for x in limits))
    integer = [tuple(int(x * scale) for x in row) for row in values]
    return integer[:len(panel)], integer[len(panel):], [int(t * scale) for t in limits]


def targets(panel):
    def get(f):
        return {i for i, r in enumerate(panel) if f(r)}

    labels = {
        'key16': get(lambda r: r['key16'].strip() == '1'),
        'core45': get(lambda r: r['core'].strip() == '1'),
        'both51': get(lambda r: r['row83'].strip() and r['row118'].strip()),
        'trace59': get(lambda r: r['row118'].strip()),
        'panel57': get(lambda r: r['row83'].strip()),
        'agree57': get(lambda r: r['agree'].strip() == '1'),
    }
    assert [len(s) for s in labels.values()] == [16, 45, 51, 59, 57, 57]
    assert labels['key16'] <= labels['core45'] <= labels['both51']
    assert labels['both51'] == labels['trace59'] & labels['panel57']
    assert labels['agree57'] <= labels['trace59']
    for name in ('row83','row118'):
        vals = [int(r[name]) for r in panel if r[name].strip()]
        assert len(set(vals)) == len(vals)
    return labels


def shortest(graph, start=None):
    # Queue relaxation over residual arcs with costs -1, 0, +1.
    # start=None tests for negative cycles by connecting all nodes to a
    # temporary zero-cost super-source. The final distances are potentials.
    n = len(graph)
    inf = 10 * n
    distance = [0 if start is None else inf] * n
    parent = [None] * n
    q = deque(range(n) if start is None else (start,))
    in_queue = [start is None] * n
    if start is not None:
        distance[start] = 0
        in_queue[start] = True
    while q:
        u = q.popleft()
        in_queue[u] = False
        for v, cost in graph[u].items():
            d = distance[u] + cost
            if d < distance[v]:
                assert d > -n, 'negative residual cycle'
                distance[v] = d
                parent[v] = u
                if not in_queue[v]:
                    q.append(v)
                    in_queue[v] = True
    return distance, parent


def flow(neighbors, m, charged):
    # A directed graph with unit residual capacities. Reverse arcs are
    # inserted only after the associated forward arc is used.
    n = len(neighbors)
    source = n + m
    sink = source + 1
    graph = [{} for _ in range(sink + 1)]
    graph[source] = {i: 0 for i in range(n)}
    for i, js in enumerate(neighbors):
        graph[i] = {n + j: int(j in charged) for j in js}
    for j in range(m):
        graph[n + j][sink] = 0
    amount = total = 0
    while amount < n:
        dist, prev = shortest(graph, source)
        if prev[sink] is None:
            break
        v = sink
        while v != source:
            u = prev[v]
            graph[v][u] = -graph[u].pop(v)
            v = u
        amount += 1
        total += dist[sink]
    # A zero reduced-cost lower bound on every residual arc certifies
    # minimum cost for this flow value by the circulation decomposition.
    potential, _ = shortest(graph)
    assert all(c + potential[i] >= potential[j]
               for i, edges in enumerate(graph) for j,c in edges.items())
    if amount != n:
        # Min-cut certificate. Count original unit arcs leaving the reachable set.
        d, _ = shortest(graph, source)
        reach = {i for i, x in enumerate(d) if x < len(graph)}
        assert sink not in reach
        cut = sum(i not in reach for i in range(n))
        cut += sum(n + j not in reach for i, js in enumerate(neighbors) if i in reach for j in js)
        cut += sum(n + j in reach for j in range(m))
        assert cut == amount
    used = {v - n for v in graph[sink]}
    witness = [(i, j) for j in used for i in graph[n + j] if i < n]
    assert len(used) == len(witness) == len({i for i,j in witness}) == amount
    assert all(j in neighbors[i] for i,j in witness)
    assert len(used & charged) == total
    return amount, total

def calculate(panel, held, labels, dims, limit):
    m, n = len(panel), len(held)
    neighbors = tuple(tuple(j for j, b in enumerate(panel)
                            if all(abs(a[t] - b[t]) <= limit for t in range(dims)))
                      for a in held)
    cardinality, _ = flow(neighbors, m, set())
    if cardinality < n:
        return [cardinality] + [''] * (2 * len(labels))
    result = [cardinality]
    all_rows = set(range(m))
    for mark in labels.values():
        a, lo = flow(neighbors, m, mark)
        b, outside = flow(neighbors, m, all_rows - mark)
        hi = n - outside
        assert a == b == n and 0 <= lo <= hi <= min(n, len(mark))
        result.extend([lo, hi])
    return result


def main():
    src = read('panel.csv', 'id', 567)
    dst = read('held.csv', 'ordinal', 114)
    groups = targets(src)
    x,y,limits = parse(src,dst)
    out = writer(sys.stdout, lineterminator='\n')
    out.writerow(['mode','tolerance','max_match'] +
                 [k + '_' + tag for k in groups for tag in ('min', 'max')])
    for dims,mode in [(1, 'actual'), (2, 'actual_archived')]:
        prev = None
        for text,limit in zip(TOLERANCES, limits):
            current = calculate(x,y,groups,dims,limit)
            if prev is not None:
                assert current[0] >= prev[0]
                if prev[0] == len(y):
                    assert all(current[i] <= prev[i] and current[i+1] >= prev[i+1]
                               for i in range(1, len(current), 2))
            out.writerow([mode, text] + current)
            prev = current


if __name__ == '__main__':
    main()


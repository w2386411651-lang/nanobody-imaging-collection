"""Compare two total orders on a common vertical scale, using Python 3.12.

Each row maps observed labels to (top_y, bottom_y) in pixels.
Coordinates increase downwards. Orders run from low signal to high.
All positions can move separately within their given intervals, expanded
by a common nonnegative radius. The two rankings see the SAME positions.
Use exact decimal strings or Fractions when exact arithmetic matters.
"""
import itertools
from fractions import Fraction as Q


def parts(data, order, baseline):
    """Return maximal forced baseline gap, then one tuple per order constraint."""
    index = {k: i for i, k in enumerate(baseline)}
    m = Q(0)
    edges = []
    for p, row in data.items():
        before, after = {}, {}
        active = [k for k in baseline if k in row]
        for k in active:
            before[k] = min(row[x][1] for x in active if index[x] <= index[k])
            after[k] = max(row[x][0] for x in active if index[x] >= index[k])
            m = max(m, row[k][0] - before[k])
        for i, j in itertools.combinations([x for x in order if x in row], 2):
            L, U = row[i][0], row[j][1]
            C, R = before[j], after[i]
            edges.append((p, L, U, C, R, index[i] > index[j]))
    # The common budget depends on all rows, including those read last.
    records = []
    for p, L, U, C, R, exclusive in edges:
        tau = max(Q(0), (L-C)/2, (R-U)/2, (m+L-U)/4)
        records.append((tau, p, L, U, C, R, exclusive))
    return m, records


def formula(m, edges, e):
    """Maximum of twice the paired minimax loss difference, in vertical pixels."""
    if e < 0:
        raise ValueError("Radius must be nonnegative")
    t = max(Q(0), m-2*e)
    answer = -t
    for _, _, L, U, C, R, exclusive in edges:
        value = min(U-L-t, C-L, U-R) + 2*e
        answer = max(answer, value if exclusive else min(Q(0), value))
    return answer


def first_nonnegative(m, edges):
    return min([m/2] + [s[0] for s in edges])


def _prepare(rows, order, baseline):
    a, b = tuple(order), tuple(baseline)
    if not a or len(set(a)) != len(a) or set(b) != set(a) or len(b) != len(a):
        raise ValueError("Need two permutations of the same keys")
    data = {i: {k: (Q(str(lo)), Q(str(hi))) for k, (lo, hi) in row.items()}
            for i, row in enumerate(rows)}
    if not data or any(not set(row) <= set(a) or any(lo > hi for lo, hi in row.values())
                       for row in data.values()):
        raise ValueError("Unknown key, missing data set or invalid interval")
    return parts(data, a, b), parts(data, b, a)


def thresholds(rows, order, baseline):
    """First equal radius and infimum of radii admitting a strictly worse order.

    The second result is None if strict loss is impossible for every radius.
    At a zero infimum, check difference_bounds to see whether strict loss
    already occurs at zero.
    """
    ab, ba = _prepare(rows, order, baseline)
    tie = max(first_nonnegative(*ab), first_nonnegative(*ba))
    flip = min((x[0] for x in ab[1] if x[-1]), default=None)
    return tie, flip


def difference_bounds(rows, order, baseline, e=0):
    """Sharp bounds on loss(order) minus loss(baseline), in pixels."""
    ab, ba = _prepare(rows, order, baseline)
    radius = Q(str(e))
    return -formula(*ba, radius)/2, formula(*ab, radius)/2

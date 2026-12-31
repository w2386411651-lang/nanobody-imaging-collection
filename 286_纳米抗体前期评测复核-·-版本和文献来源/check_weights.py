"""Independent, standard-library numerical check of two-source score sensitivity.

Run python -B check_weights.py.  AB gives every record equal weight.
Equal_source gives each source 1/2.  For within_Pearson, center both
columns by their source means, then pool deviations with the same weights.
"""
import csv
import json
from fractions import Fraction
from math import fsum, sqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
MODELS = ('NBsTem', 'TEMPRO', 'NanoMelt', 'DeepSTABp')
METRICS = ('Pearson', 'MAE', 'RMSE', 'within_Pearson')
A = (1, *range(96, 108))
B = tuple(range(78, 87))


def read_scores():
    path = ROOT / 'source' / 'scores.csv'
    if not path.exists():
        path = ROOT.parent / 'nanobody_source_20261229' / 'source' / 'external.csv'
    rows = {}
    with path.open('r', encoding='utf-8-sig', newline='') as stream:
        for row in csv.DictReader(stream):
            i = int(row['row118'])
            if i in A or i in B:
                if i in rows:
                    raise ValueError(f'Repeated row {i}')
                rows[i] = {k: Fraction(row[k]) for k in ('actual', *MODELS)}
    if set(rows) != set(A + B):
        raise ValueError('Missing scores for one or more of the 22 rows')
    return rows


def centered(values):
    mean = fsum(values) / len(values)
    return [v - mean for v in values]


def evaluate(rows, model):
    x = [float(rows[i]['actual']) for i in A + B]
    y = [float(rows[i][model]) for i in A + B]
    dx = centered(x[:len(A)]) + centered(x[len(A):])
    dy = centered(y[:len(A)]) + centered(y[len(A):])
    err = [abs(a-b) for a, b in zip(x, y)]
    sq = [e*e for e in err]

    def score(w):
        weights = [w / len(A)] * len(A) + [(1 - w) / len(B)] * len(B)
        def average(values):
            return fsum(p*v for p, v in zip(weights, values))
        def correlation(u, v):
            xy = fsum(p*a*b for p, a, b in zip(weights, u, v))
            xx = fsum(p*a*a for p, a in zip(weights, u))
            yy = fsum(p*b*b for p, b in zip(weights, v))
            return xy / sqrt(xx*yy)
        xm, ym = average(x), average(y)
        return dict(zip(METRICS, (
            correlation([a-xm for a in x], [b-ym for b in y]),
            average(err), sqrt(average(sq)), correlation(dx, dy)
        )))
    return score

def derivative_terms(rows, model, within):
    # Pearson ties depend only on C/sqrt(V): the actual standard deviation
    # is positive and common to both models. C and V are quadratic in w.
    def quadratic(x, y):
        def moments(group):
            u = [rows[i][x] for i in group]
            v = [rows[i][y] for i in group]
            a, b = sum(u)/len(u), sum(v)/len(v)
            return a, b, sum((s-a)*(t-b) for s,t in zip(u,v)) / len(group)
        x1, y1, a = moments(A)
        x0, y0, b = moments(B)
        cross = 0 if within else (x1-x0)*(y1-y0)
        return b, a-b+cross, -cross

    cov = quadratic('actual', model)
    var = quadratic(model, model)
    # d(C/sqrt(V))/dw = (2 C' V - C V')/(2 V**1.5).
    numerator = [Fraction(0)] * 4
    for i, c in enumerate(cov):
        for j, v in enumerate(var):
            if i+j:
                numerator[i+j-1] += (2*i-j)*c*v
    return numerator, var


def derivative_bound(terms, lo, hi, lower):
    # Bound each power independently on a nonnegative interval. The map
    # z -> z*abs(z) is increasing, so these comparisons need no radicals.
    def endpoint(coeff, low):
        return sum(c*(lo if (c >= 0) == low else hi)**i
                   for i, c in enumerate(coeff))
    p, v = terms
    num = endpoint(p, lower)
    if endpoint(v, True) <= 0:
        raise ArithmeticError('Could not bound variance away from zero')
    den = endpoint(v, lower == (num < 0))
    return num*abs(num) / (4*den**3)


def check_unique(rows):
    # MAE and squared RMSE differences are affine. For the two Pearson
    # ties, verify the normalized covariance gap is strictly increasing
    # throughout [0,1] using rational bounds, independent of bisection.
    count = 128
    for within in (False, True):
        a, b = (derivative_terms(rows, m, within) for m in MODELS[:2])
        for k in range(count):
            lo, hi = Fraction(k, count), Fraction(k+1, count)
            if derivative_bound(a, lo, hi, True) <= derivative_bound(b, lo, hi, False):
                raise ArithmeticError(f'Monotonicity inconclusive at {lo}, {hi}')


def tie(models, metric):
    def gap(w):
        return models['NBsTem'](w)[metric] - models['TEMPRO'](w)[metric]

    lo, hi = 0.0, 1.0
    left, right = gap(lo), gap(hi)
    if left*right >= 0:
        raise ArithmeticError(f'No strict endpoint reversal for {metric}')
    for _ in range(48):
        w = (lo+hi)/2
        if gap(w)*left > 0:
            lo = w
        else:
            hi = w
    w = (lo+hi)/2
    if abs(gap(w)) > 1e-12:
        raise ArithmeticError(f'Unresolved tie for {metric}')
    return {'weight_A': w, 'score_at_tie': models['NBsTem'](w)[metric],
            'NBsTem_minus_TEMPRO_at_B': left, 'NBsTem_minus_TEMPRO_at_A': right}


def main():
    rows = read_scores()
    funcs = {m: evaluate(rows, m) for m in MODELS}
    weights = {'A': 1.0, 'B': 0.0, 'AB': len(A)/len(A+B), 'equal_source': 0.5}
    scores = {name: {m: f(w) for m,f in funcs.items()} for name,w in weights.items()}
    check_unique(rows)
    ties = {k: tie(funcs, k) for k in METRICS}
    print(json.dumps({'weight_A': weights, 'scores': scores, 'ties': ties},
                     indent=2, allow_nan=False))


if __name__ == '__main__':
    main()


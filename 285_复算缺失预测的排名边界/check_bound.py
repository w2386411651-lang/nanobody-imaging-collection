"""Sharp marginal bounds over unrestricted missing real scores, without imputation.

Only source/combined.csv is read. Run python -B check_bound.py for summary JSON.
All comparisons use exact rationals, with signed r**2 for Pearson and MSE
for RMSE. Bounds on correlation and on error need not hold with equality
for the same choice of missing values.
"""
import csv
import json
from fractions import Fraction
from itertools import combinations
from math import copysign, sqrt
from pathlib import Path
from statistics import correlation

SOURCE = Path(__file__).resolve().parent / 'source' / 'combined.csv'
FIXED = ('NBsTem', 'DeepSTABp', 'TEMPRO')


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def read_rows():
    rows = []
    links = []
    ids = []
    with SOURCE.open(encoding='utf-8-sig', newline='') as f:
        for raw in csv.DictReader(f):
            ids.append(int(raw['row131']))
            link = raw['row118'].strip()
            prediction = raw['NanoMelt'].strip()
            require(bool(link) == bool(prediction), 'Missing-score indicator mismatch')
            if link:
                links.append(int(link))
            row = {k: Fraction(raw[k]) for k in ('actual', *FIXED)}
            row['NanoMelt'] = Fraction(prediction) if prediction else None
            row['catalog_flag'] = int(raw['catalog_flag'])
            require(row['catalog_flag'] in (0, 1), 'Unexpected catalog flag')
            rows.append(row)
    require(sorted(ids) == list(range(1, 132)), 'Expected 131 unique records')
    require(sorted(links) == list(range(1, 119)), 'Expected 118 distinct links')
    return rows


def mean(xs):
    return sum(xs) / len(xs)


def product_sum(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def centered(xs):
    avg = mean(xs)
    return [x-avg for x in xs]


def pair_product(x, y):
    """Second path: sum of centered products via all unordered differences."""
    pairs = combinations(zip(x, y, strict=True), 2)
    return sum((a-c)*(b-d) for (a,b), (c,d) in pairs) / len(x)


def scores(rows, model):
    available = [r for r in rows if r[model] is not None]
    x = [r['actual'] for r in available]
    y = [r[model] for r in available]
    unseen = [r['actual'] for r in rows if r[model] is None]
    n, m, N = len(x), len(unseen), len(rows)
    residuals = [a-b for a,b in zip(x, y, strict=True)]
    # Missing errors can equal zero jointly for MAE and RMSE.
    mae = sum(map(abs, residuals)) / N
    mse = product_sum(residuals, residuals) / N

    a, u = centered(x), centered(y)
    C = product_sum(a, u)
    U = product_sum(u, u)
    X = pair_product(x + unseen, x + unseen)
    require(X > 0 and U > 0, 'Degenerate variance')
    if not m:
        signed_r2 = C*abs(C) / (U*X)
        r = correlation(list(map(float,x)), list(map(float,y)))
        require(abs(r*abs(r) - float(signed_r2)) < 1e-12, 'Pearson cross-check failed')
        return signed_r2, mae, mse

    # Extend a and u by zeros. The centered reference vector is a+b;
    # any centered prediction is u+v. Both b and v have sum zero and
    # are constant on observed indices, hence orthogonal to a and u.
    # B=||b||^2 includes both within-missing and between-group variation.
    miss = centered(unseen)
    B = product_sum(miss, miss) + Fraction(n*m,N)*(mean(x)-mean(unseen))**2
    require(X == pair_product(x,x) + B, 'Variance split failed')
    require(C == pair_product(x,y) and U == pair_product(y,y), 'Moments failed')
    require(C > 0, 'Positive observed covariance needed for this attainment check')

    # Apply Cauchy-Schwarz to (C/sqrt(U), b) and (sqrt(U), v).
    # Because C>0, equality is attainable. Every centered v constant
    # on observed indices permits one common shift restoring their scores.
    # Verify equality only in aggregate, never generating missing predictions.
    r2_max = (C*C/U + B) / X
    scale = U / C
    require((C+scale*B)**2 == r2_max*X*(U+scale**2*B), 'Attainment failed')
    require(0 < r2_max <= 1, 'Invalid Pearson bound')
    return r2_max, mae, mse


def display(values):
    r2, mae, mse = values
    return {'Pearson': copysign(sqrt(abs(r2)), r2),
            'MAE': float(mae), 'RMSE': sqrt(mse)}


def pearson_at_min_errors(rows):
    # At both error minima the missing rows contribute no residual moments.
    # Use only the observed residual aggregates, without filling any scores.
    x = [r['actual'] for r in rows]
    mu = mean(x)
    X = sum((a-mu)**2 for a in x)
    E = Q = A = 0
    for row in rows:
        if row['NanoMelt'] is not None:
            error = row['NanoMelt'] - row['actual']
            E += error
            Q += error**2
            A += (row['actual']-mu)*error
    return (X+A)*abs(X+A) / (X*(X+2*A+Q-E**2/len(rows)))


def summarize(rows, expected_n):
    require(len(rows) == expected_n, 'Unexpected group size')
    fixed = {k: scores(rows, k) for k in FIXED}
    best = scores(rows, 'NanoMelt')
    feasible = pearson_at_min_errors(rows)
    require(feasible <= best[0], 'Feasible correlation above maximum')
    better = {}
    for k, value in fixed.items():
        better[k] = [metric for metric,i,direction in
                     [('Pearson',0,1), ('MAE',1,-1), ('RMSE',2,-1)]
                     if direction*(value[i]-best[i]) > 0]
    return {'n': len(rows), 'missing': sum(r['NanoMelt'] is None for r in rows),
            'NanoMelt_marginal_best': display(best),
            'NanoMelt_Pearson_at_min_errors': copysign(sqrt(abs(feasible)), feasible),
            'fixed_scores': {k: display(v) for k,v in fixed.items()},
            'fixed_strictly_better_for_every_completion': better}


def main():
    base = read_rows()
    noncatalog = [r for r in base if not r['catalog_flag']]
    nonzero = [r for r in base if r['NBsTem'] != r['actual']]
    both = [r for r in nonzero if not r['catalog_flag']]
    out = {'all': summarize(base,131),
           'no_catalog': summarize(noncatalog,69),
           'nonzero_NBsTem_error': summarize(nonzero,69),
           'both_filters': summarize(both,68)}
    print(json.dumps(out, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()


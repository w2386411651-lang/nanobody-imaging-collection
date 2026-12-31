"""Exact study-weighted checks from the anonymous 83-row score archive.

Run python -B check_groups.py. The only output is summary JSON.
No tolerance is used in the two-sided sign-flip comparisons.
"""
import csv
import json
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import lcm
from pathlib import Path


SOURCE = Path(__file__).resolve().parent / 'source' / 'scores83.csv'
MODELS = ('first', 'final', 'printed', 'jan', 'july')
PAIRS = (('first','final'), ('final','jan'), ('final','printed'))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def average(items):
    values = list(items)
    return sum(values, Fraction()) / len(values)


def study_residuals():
    by_id = defaultdict(list)
    ids = []
    with SOURCE.open(encoding='utf-8-sig', newline='') as stream:
        for row in csv.DictReader(stream):
            ids.append(int(row['row']))
            study = row['group'].strip()
            if study.startswith('D'):
                # Different methods within a DOI belong to one study.
                actual = Fraction(row['actual'])
                by_id[study].append({k: Fraction(row[k])-actual for k in MODELS})
    require(len(ids) == len(set(ids)) == 83, 'Expected 83 distinct records')
    groups = [by_id[k] for k in sorted(by_id)]
    require(len(groups) == 14 and sum(map(len, groups)) == 70,
            'Expected 70 records in 14 DOI groups')
    require(sum(len(g)>1 for g in groups) == 9, 'Expected nine larger groups')
    return groups


def sign_flips(differences):
    # Gray-code traversal changes just one sign at a time. Use an exact
    # common denominator; division by the number of studies cancels.
    scale = lcm(*(d.denominator for d in differences))
    x = [int(d*scale) for d in differences]
    observed = sum(x)
    value = observed
    total = 1 << len(x)
    ties, above = 1, 0
    for index in range(1, total):
        j = (index & -index).bit_length() - 1
        value -= 2*x[j]
        x[j] = -x[j]
        ties += abs(value) == abs(observed)
        above += abs(value) > abs(observed)
    require(ties >= 2 and ties%2 == above%2 == 0, 'Broken sign symmetry')
    return {'absolute_at_least': ties+above, 'absolute_equal': ties,
            'total': total, 'two_sided_fraction': (ties+above)/total}


def compare(one, two):
    delta = [a-b for a,b in zip(one, two, strict=True)]
    loo = [average(delta[:i]+delta[i+1:]) for i in range(len(delta))]
    require(average(loo) == average(delta), 'Leave-one-out average mismatch')
    return {'group_MAE_difference': float(average(delta)),
            'sign_flip': sign_flips(delta),
            'leave_one_group_out_min': float(min(loo)),
            'leave_one_group_out_max': float(max(loo))}


def split_mse(residuals):
    n = len(residuals)
    mse = average(r*r for r in residuals)
    mean_squared = average(residuals)**2
    # Each unordered pair appears once. The n**2 factor gives variance
    # with denominator n, even for groups of different sizes.
    within = sum((a-b)**2 for a,b in combinations(residuals,2)) / (n*n)
    require(mse == mean_squared + within, 'Residual variance identity failed')
    return mse, mean_squared, within


def main():
    groups = study_residuals()
    multi = [g for g in groups if len(g)>1]
    study_mae = {}
    scores = {}
    for key in MODELS:
        study_mae[key] = [average(abs(r[key]) for r in g) for g in groups]
        row_mae = average(abs(r[key]) for g in groups for r in g)
        group_mae = average(study_mae[key])
        parts = [split_mse([r[key] for r in g]) for g in multi]
        mse, offset, variance = map(average, zip(*parts))
        require(mse == offset + variance, 'Weighted identity failed')
        scores[key] = {'row_MAE': float(row_mae), 'group_MAE': float(group_mae),
                       'multi_group_MSE': float(mse),
                       'multi_mean_squared_group_bias': float(offset),
                       'multi_mean_within_variance': float(variance)}
    comparisons = {f'{a}-{b}': compare(study_mae[a], study_mae[b])
                   for a,b in PAIRS}
    summary = {'n_groups': len(groups), 'n_rows': sum(map(len,groups)),
               'n_multi_groups': len(multi), 'n_multi_rows': sum(map(len,multi)),
               'scores': scores, 'comparisons': comparisons}
    print(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()


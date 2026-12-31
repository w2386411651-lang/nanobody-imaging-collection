"""Compare a strict RMSE tie threshold to observed squared-error subsets.

Run python -B check_scale.py. Input scores use exact hundredths of a degree.
Subset proportions are finite reference frequencies, not missing-data probabilities.
"""
import csv
import json
from fractions import Fraction
from math import comb, prod, sqrt
from pathlib import Path

SOURCE = Path(__file__).resolve().parent / 'source' / 'combined.csv'


def centi(text):
    n = Fraction(text) * 100
    if n.denominator != 1:
        raise ValueError('Score outside the 0.01-degree lattice')
    return int(n)


def read_source():
    ids = []
    links = []
    fixed_total = 0
    groups = {0: [], 1: []}
    missing = {0: 0, 1: 0}
    with SOURCE.open(encoding='utf-8-sig', newline='') as f:
        for r in csv.DictReader(f):
            ids.append(int(r['row131']))
            group = int(r['catalog_flag'])
            y = centi(r['actual'])
            fixed_total += (centi(r['NBsTem']) - y)**2
            link = r['row118'].strip()
            pred = r['NanoMelt'].strip()
            if bool(link) != bool(pred):
                raise ValueError('Unmatched score and link indicators')
            if link:
                links.append(int(link))
                groups[group].append((centi(pred)-y)**2)
            else:
                missing[group] += 1
    if sorted(ids) != list(range(1,132)) or sorted(links) != list(range(1,119)):
        raise ValueError('Unexpected row numbers')
    if missing != {0: 10, 1: 3} or [len(groups[i]) for i in (0,1)] != [59,59]:
        raise ValueError('Unexpected group sizes')
    return fixed_total, groups[1], groups[0]

def count(groups, threshold):
    """Count by cardinality and sum with truncated integer polynomials.

    Pack the sum-s coefficient at bit 64*s. Counts in any intermediate
    stratum are <= that stratum's final combination count (k <= n/2).
    Consequently no addition can carry into an adjacent coefficient.
    Above-threshold terms can be discarded since all weights are nonnegative.
    """
    total = prod(comb(len(values), k) for values,k in groups)
    radix = 1 << 64
    if total >= radix-1 or any(2*k > len(values) for values,k in groups):
        raise ValueError('Insufficient coefficient width')
    if any(x < 0 for values,k in groups for x in values):
        raise ValueError('Negative squared error')
    if threshold < 0:
        return report(total, 0, 0)
    mask = (1 << (64*(threshold+1))) - 1
    packed = 1
    for values, k in groups:
        dp = [packed] + [0]*k
        for i, x in enumerate(sorted(values), 1):
            if x > threshold:
                break
            # Descending cardinality prevents row reuse, even for x=0.
            for j in range(min(i,k), 0, -1):
                dp[j] += (dp[j-1] << (64*x)) & mask
        packed = dp[k]
    # Substitution of 1 for the radix gives the coefficient sum modulo
    # radix-1, exact because the unrestricted total is smaller.
    inclusive = packed % (radix-1)
    tied = packed >> (64*threshold)
    if not 0 <= tied <= inclusive <= total:
        raise ArithmeticError('Invalid count')
    return report(total, inclusive-tied, tied)


def report(total, below, tied):
    return {'total': total, 'strictly_below': below, 'equal': tied,
            'above': total-below-tied,
            'strict_fraction': str(Fraction(below,total)),
            'strict_proportion': below / total}


def main():
    fixed, catalog, other = read_source()
    visible = catalog + other
    known = sum(visible)
    threshold = fixed - known
    if threshold <= 0:
        raise ValueError('No positive missing SSE budget')
    # Full RMSE denominators are both 131. The tie SSE is excluded.
    out = {
        'sse_unit_C_squared': 0.0001,
        'NBsTem_full_sse': fixed,
        'NanoMelt_visible_sse': known,
        'missing_sse_exclusive_threshold': threshold,
        'missing_sse_exclusive_threshold_C_squared': threshold / 10000,
        'missing_sse_largest_integer_below': threshold - 1,
        'missing_rmse_exclusive_threshold_C': sqrt(threshold/13) / 100,
        'visible_118_choose_13': count([(visible,13)], threshold),
        'catalog_59_choose_3_other_59_choose_10':
            count([(catalog,3), (other,10)], threshold),
    }
    print(json.dumps(out, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()


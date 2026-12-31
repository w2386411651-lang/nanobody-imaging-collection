"""Exact right-tail counts for two row-level loss contrasts.

Run python -B check_counts.py. Empty row118 marks the observed omissions.
Amounts are integer hundredths; ties count in the inclusive right tail.
"""
import csv
import json
from fractions import Fraction
from math import comb, prod
from pathlib import Path
from struct import iter_unpack


def hundredths(text):
    x = 100 * Fraction(text)
    if x.denominator != 1:
        raise ValueError('Score not exactly expressible in hundredths')
    return int(x)


def read_rows():
    seen = set()
    links = set()
    rows = []
    with (Path(__file__).resolve().parent / 'source' / 'editions.csv').open(
            newline='', encoding='utf-8-sig') as stream:
        for r in csv.DictReader(stream):
            seen.add(int(r['row131']))
            link = r['row118'].strip()
            if link:
                links.add(int(link))
            y, n, t = (hundredths(r[k]) for k in ('actual', 'NBsTem', 'TEMPRO'))
            loss = abs(n-y)
            rows.append((not link, loss, loss-abs(t-y)))
    if len(rows) != 131 or seen != set(range(1,132)) or links != set(range(1,119)):
        raise ValueError('Expected each edition to have unique consecutive row numbers')
    if (sum(omit for omit, _, _ in rows), sum(x == 0 for _, x, _ in rows),
            sum(omit and x == 0 for omit, x, _ in rows)) != (13,62,3):
        raise ValueError('Unexpected counts for missing links or zero errors')
    return rows

def count_sets(groups, observed):
    """Pack coefficients of the sum distribution into unsigned 64-bit lanes.

    Each stratum has <= n/2 picks. At any step, no lane can exceed the
    final total number of subsets, so addition cannot carry across lanes.
    Repeated values remain distinct rows. Offsets remove negative powers.
    """
    total = prod(comb(len(values), k) for values, k in groups)
    if total >= 2**64 or any(2*k > len(values) for values,k in groups):
        raise ValueError('Packed counter bounds exceeded')
    packed = 1
    offset = 0
    expectation = Fraction()
    for values, k in groups:
        expectation += Fraction(k*sum(values), len(values))
        lowest = min(values)
        offset += k*lowest
        dp = [packed] + [0]*k
        for i, x in enumerate(sorted(values), 1):
            shift = (x-lowest)*64
            for j in range(min(i,k), 0, -1):
                dp[j] += dp[j-1] << shift
        packed = dp[k]

    data = packed.to_bytes(8*((packed.bit_length()+63)//64), 'little')
    histogram = [n for n, in iter_unpack('<Q', data)]
    if sum(histogram) != total:
        raise ArithmeticError('Combination counts failed')
    if sum(i*n for i,n in enumerate(histogram, offset)) != total*expectation:
        raise ArithmeticError('First moment failed')
    position = observed - offset
    if not 0 <= position < len(histogram) or histogram[position] == 0:
        raise ArithmeticError('The observed set must be represented')
    eq = histogram[position]
    gt = sum(histogram[position+1:])
    return {'total': total, 'equal': eq, 'greater': gt, 'at_least': gt+eq,
            'fraction': str(Fraction(gt+eq, total)), 'proportion': (gt+eq)/total}


def main():
    rows = read_rows()
    result = {'unit': '0.01 degree C', 'observed_n': 13}
    for index, name in [(1, 'NBsTem_abs'), (2, 'NBsTem_abs_minus_TEMPRO_abs')]:
        observed = sum(row[index] for row in rows if row[0])
        all_rows = [row[index] for row in rows]
        exact = [row[index] for row in rows if row[1] == 0]
        other = [row[index] for row in rows if row[1] != 0]
        result[name] = {
            'observed_sum': observed,
            'all_131_choose_13': count_sets([(all_rows, 13)], observed),
            'zero_62_choose_3_nonzero_69_choose_10':
                count_sets([(exact, 3), (other, 10)], observed),
        }
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()


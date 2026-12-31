"""Conditional inference from Fricke et al. (2026), Table S1, n and p columns only.

python tie_check.py /path/to/KMAB_A_2755649_SM0535.xlsx
Standard library only. No personal, sequence or molecular attributes are read.
This is an inference about pooled endpoint ranks, not a recovery of paired rows.
"""
from hashlib import sha256
from math import comb, erfc, sqrt
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import json
import sys

HASH = '0b19085e4ed1640ebaa74103c66c48b9190889f50371a081f179d0308aef8edc'
SOURCE = 'https://pmc-oa-opendata.s3.amazonaws.com/PMC13772841.1/KMAB_A_2755649_SM0535.xlsx'
# Public table row numbers, checked once against the endpoint labels.
ROWS = {
    'Tm1': (45, 47, 49, 52, 56, 60, 61, 62, 63, 64, 66, 68, 69),
    'Tsize': (46, 48, 50, 51, 53, 54, 55, 57, 58, 59, 65, 67, 70),
}
NS = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'


def table(path):
    if sha256(path.read_bytes()).hexdigest() != HASH:
        raise ValueError('Unexpected workbook. Check the version and selected rows first.')
    targets = {f'{col}{i}' for block in ROWS.values() for i in block for col in ('D', 'L', 'R')}
    # Numeric worksheet cells only. No shared string table is opened.
    with ZipFile(path) as book:
        root = ET.fromstring(book.read('xl/worksheets/sheet1.xml'))
        values = {cell.get('r'): cell.findtext(NS + 'v') for cell in root.iter(NS + 'c')
                  if cell.get('r') in targets}
    assert targets == set(values)
    return {key: [(int(values[f'L{i}']), int(values[f'R{i}']), float(values[f'D{i}']))
                  for i in block] for key, block in ROWS.items()}


def candidates(a, b, p, tol):
    """All possible C and doubled adjusted rank distances for one U comparison.

    Assume the asymptotic two-sided normal U test with tie variance.
    q = 2 |U - ab/2| after either no correction or a common 1/2
    continuity correction (in U units). Therefore q is an integer. With
    n=a+b, C=sum(t^3-t) for tie sizes t is divisible by six. Increasing C
    decreases the implied p for each q > 0. Use two binary searches,
    retaining every possible multiple of six through the open zero-variance
    endpoint. No inversion of rounded p into rounded z is required.
    """
    assert 0 < p - tol < p + tol < 1 and a > 0 and b > 0
    n = a + b
    limit = (n**3 - n) // 6
    ans = {}
    for q in range(1, a*b + 2):
        def prob(k):
            # sigma^2 = ab/12 * [(n+1) - C/(n(n-1))], C = 6k
            var8 = 4*a*b*(limit-k)/(n*(n-1))
            return erfc(q / sqrt(var8))
        if prob(0) < p-tol:
            break
        def first_below(threshold, strict):
            left, right = 0, limit
            while left < right:
                mid = (left + right) // 2
                x = prob(mid)
                if x < threshold or (not strict and x == threshold):
                    right = mid
                else:
                    left = mid + 1
            return left
        for k in range(first_below(p+tol, False), first_below(p-tol, True)):
            ans.setdefault(6*k, set()).add(q)
    return ans


def infer(rows, tol):
    sizes = {a+b for a, b, _ in rows}
    assert len(sizes) == 1
    tests = [candidates(a, b, p, tol) for a, b, p in rows]
    feasible = sorted(set.intersection(*(set(x) for x in tests)))
    parities = []
    for c in feasible:
        # If all tie groups are odd, every midrank is an integer.
        # Then the parity of q-ab must be fixed across all rows, regardless
        # of which of the two common continuity conventions is selected.
        common = {0, 1}
        for (a, b, _), test in zip(rows, tests):
            common &= {(q - a*b) % 2 for q in test[c]}
        parities.append(bool(common))
    return dict(n=sizes.pop(), rows=len(rows), possible_C=feasible,
                all_odd_tie_sizes_pass_parity=parities)


def summary(path):
    inputs = table(path)
    checks = {str(tol): {key: infer(block, tol) for key, block in inputs.items()}
              for tol in (1e-12, 1e-10, 1e-8)}
    base = checks[str(1e-12)]
    m, t = base['Tm1'], base['Tsize']
    assert m['n'] == 175 and t['n'] == 179
    assert m['possible_C'] == [24] and t['possible_C'] == [531366]
    assert m['all_odd_tie_sizes_pass_parity'] == [False]
    # C=24 allows 4 doublets or 1 triplet. The latter fails the parity test.
    # Fig. 3H: 81 in the final 95-100 bin, with a reported ceiling of 95.
    # The next calculation conditions on all 81 being tied at the ceiling.
    cap = 81
    assert 4*(2**3-2) == 24 == 3**3-3
    assert 531366-(cap**3-cap) == 2**3-2
    total = 181
    paired = []
    for n in range(m['n']+t['n']-total, min(m['n'], t['n'])+1):
        # Marginal bounds, not simultaneous extrema for the paired correlation.
        paired.append(dict(n=n,
            Tm1_tied_pairs=[max(0, 4-(m['n']-n)), 4],
            Tsize_tied_pairs=[comb(cap-(t['n']-n), 2)+1, comb(cap, 2)+1]))
    return dict(source=SOURCE, sha256=HASH, absolute_p_tolerances=checks,
                assumptions=['same pooled observations for all partitions of each endpoint',
                             'two-sided tie-corrected normal approximation for U',
                             'uniform continuity convention',
                             'last histogram bin at 95-100 consists of 81 observations at 95',
                             '181 records in the full pool'],
                pooled_tied_pairs=dict(Tm1=4, Tsize=comb(cap, 2)+1),
                conditional_paired_ranges=paired)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    filename = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name(SOURCE.split('/')[-1])
    print(json.dumps(summary(filename), indent=2))

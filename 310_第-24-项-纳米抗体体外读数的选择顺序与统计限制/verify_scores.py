"""Independent exact score check. Python >= 3.10, standard library only.

  python -B verify_scores.py --self-test
  python -B verify_scores.py --report score_audit.json

The recomputation uses integer threshold tests on homogeneous quadratic
forms. No floating point, numerical root finder, sampling or solver imports.
"""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, product
from math import lcm, prod
from pathlib import Path
import json
import re
import sys


GROUPS = ('G1', 'G2')
COUNT = 3**7


def require(test, message):
    if not test:
        raise ValueError(message)


def unique(pairs):
    result = {}
    for name, value in pairs:
        require(name not in result, f'duplicate JSON key {name!r}')
        result[name] = value
    return result


def read(path):
    return json.loads(path.read_text(encoding='utf-8-sig'), object_pairs_hook=unique,
                      parse_constant=lambda x: (_ for _ in ()).throw(ValueError(x)))


def rational(s):
    require(type(s) is str and re.fullmatch(r'(?:0|-?[1-9][0-9]*)(?:/[1-9][0-9]*)?', s),
            'expected integer or fraction string with a positive denominator')
    return Fraction(s)


def integer_rows(rows):
    require(type(rows) is list and len(rows) == 8, 'expected exactly eight rows')
    xs, labels, ys = [], [], []
    for row in rows:
        require(type(row) is list and len(row) == 3, 'malformed input row')
        x, label, cols = row
        require(type(label) is int and label not in labels, 'invalid or duplicated row ID')
        require(type(cols) is list and len(cols) == 3, 'expected three observations')
        xs.append(rational(x))
        labels.append(label)
        ys.append([rational(v) for v in cols])
    require(xs[0] == 0 and not any(ys[0]), 'first row must be all zero')
    require(all(a < b for a,b in zip(xs, xs[1:])), 'unordered or repeated abscissa')
    dx = lcm(*(x.denominator for x in xs))
    dy = lcm(*(v.denominator for row in ys for v in row))
    return ([int(x*dx) for x in xs], [[int(v*dy) for v in row] for row in ys], dy)


def forms(xs, y_scale):
    """Prepare exact signed numerators and positive common normalizers.

    For s = dx*k, the quadratic basis is (s^2, 2s, 1). Any common
    positive scale in the four weights cancels before division.
    """
    out = []
    for ids in combinations(range(len(xs)), 4):
        xx = [xs[i] for i in ids]
        ds = [prod(x-t for t in xx if x != t) for x in xx]
        d = lcm(*ds)
        r = [-d//v for v in ds]  # signed violation, i.e. minus original weight
        a = [1000*v for v in r]
        b = [v*x for v,x in zip(a,xx)]
        c = [v*x for v,x in zip(b,xx)]
        A = sum(abs(v) for v in r)*y_scale
        B = sum(abs(v)*x for v,x in zip(r,xx))*y_scale
        C = sum(abs(v)*x*x for v,x in zip(r,xx))*y_scale
        require(A > 0 and C > 0, 'degenerate homogeneous denominator')
        out.append((ids,a,b,c,A,B,C))
    return out


def reaches(a,b,c,A,B,C,m):
    """Does the supremum reach integer m, including equality at the limits?"""
    p,q,r = a-m*A, b-m*B, c-m*C
    # At infinity and zero respectively. The positive-k domain need not
    # attain its supremum, but equality still counts in the score.
    if p >= 0 or r >= 0:
        return True
    # With both diagonal terms negative, only an interior vertex can work.
    return q > 0 and q*q >= p*r


def dot(a,u,v,w,z):
    return a[0]*u + a[1]*v + a[2]*w + a[3]*z


def scores(y, scale, templates):
    """Return [T(y),T(-y)] for integral coordinates y in units 1/scale."""
    best = [0,0]
    # Normalized absolute weights sum to one. This upper bound is strict.
    stop = max(map(abs,y))*1000//scale + 1
    for (i,j,k,l),a,b,c,A,B,C in templates:
        x = y[i],y[j],y[k],y[l]
        aa,bb,cc = dot(a,*x),dot(b,*x),dot(c,*x)
        for side, sign in enumerate((1,-1)):
            f,g,h = sign*aa, sign*bb, sign*cc
            # Use exact limiting scores as initial feasible integers.
            low = max(best[side], f//A, h//C)
            high = stop
            if low+1 < high and reaches(f,g,h,A,B,C,low+1):
                low += 1
                while high-low > 1:
                    mid = (low+high)//2
                    if reaches(f,g,h,A,B,C,mid):
                        low = mid
                    else:
                        high = mid
            best[side] = low
    return best


def recompute(rows):
    xs, ys, dy = integer_rows(rows)
    scale = 3*dy
    templates = forms(xs,scale)
    require(len(templates) == 70, 'expected all 70 quadruples')
    totals = [sum(row) for row in ys]
    plus,minus = scores(totals,scale,templates)
    signed = [[s-2*v for v in row] for s,row in zip(totals[1:],ys[1:])]
    one = []
    for js in product(range(3), repeat=7):
        values = [0] + [row[j] for row,j in zip(signed,js)]
        one.append(scores(values,scale,templates))
    return dict(plus=plus,minus=minus,one=one)


def audit_group(expected, actual):
    require(type(actual) is dict and set(actual) == {'plus','minus','one'},
            'expected exactly plus, minus and one')
    require(type(actual['one']) is list and len(actual['one']) == COUNT,
            'expected 2187 score pairs')
    incorrect = 0
    examples = []
    def compare(label,got,want):
        nonlocal incorrect
        if type(got) is not int or got != want:
            incorrect += 1
            if len(examples) < 10:
                examples.append(dict(position=label,expected=want,actual=got))
    for key in ('plus','minus'):
        compare(key,actual[key],expected[key])
    for n,(js,pair,want) in enumerate(zip(product(range(3),repeat=7),
                                         actual['one'],expected['one'])):
        require(type(pair) is list and len(pair) == 2, f'malformed one[{n}]')
        for side in (0,1):
            compare(f'one[{n}][{side}] columns={js}', pair[side], want[side])
    return dict(checked=2+2*COUNT, mismatches=incorrect, examples=examples,
                plus=expected['plus'],minus=expected['minus'],
                min_by_sign=[min(pair[i] for pair in expected['one']) for i in (0,1)],
                max_by_sign=[max(pair[i] for pair in expected['one']) for i in (0,1)])


def self_test():
    xs = [0,1,2,3]
    def exact(values, scale=1):
        return scores(values, scale, forms(xs,scale))
    require(exact([0]*4) == [0,0], 'zero baseline')
    require(exact([71]*4) == [0,0], 'nonzero baseline')
    require(exact([0,1,2,3]) == [0,250], 'exact endpoint at zero')
    require(exact([0,-1,-1,-1]) == [125,0], 'exact endpoint at infinity')
    require(exact([0,5,8,8]) == [500,0], 'exact interior maximum')
    d = 10**60
    require(exact([v*(d-1) for v in (0,5,8,8)],d) == [499,0], 'just below integer')
    require(exact([v*(d+1) for v in (0,5,8,8)],d) == [500,0], 'just above integer')
    # Null curve 5 + 2*x + 12*x/(1+x) and its shifted copy.
    require(exact([5,13,17,20])[0] == 0, 'nonzero null center')
    require(exact([5,13,17,20]) == exact([0,8,12,15]), 'shift invariance')
    require(scores([0,5,8,8],1,forms([0,37,74,111],1)) == [500,0],
            'horizontal scale invariance')
    sample = [[str(i),i,[str(i)]*3] for i in range(8)]
    x,y,scale = integer_rows(sample)
    require(x == list(range(8)) and scale == 1 and y[5] == [5]*3, 'integerization')
    # At y=x, the third divided difference of x*(x+k)^2 is exactly one.
    # The reverse supremum occurs at k=0. Repeating each column makes all
    # column choices identical for the one-flip response x/3.
    expected = recompute(sample)
    require(expected['plus'] == 0 and len(expected['one']) == COUNT, 'synthetic count')
    require(len({tuple(v) for v in expected['one']}) == 1, 'ties lost')
    require(expected['one'][0][0] == 0 and
            expected['one'][0][1] == expected['minus']//3, 'flip magnitude')
    # Opposite signs must choose different quadruples in this example.
    direction = [0,1,2,3,0]
    candidates = forms(list(range(5)),1)
    all_scores = scores(direction,1,candidates)
    require(all_scores == [1444,250] and
            not any(scores(direction,1,[q]) == all_scores for q in candidates),
            'failure to reselect a direction')
    # The first and last variable rows have the same sums as before, but
    # different column identities. Test both end digits of the product index.
    sample[1][2] = ['1','2','0']
    sample[-1][2] = ['7','14','0']
    changed = recompute(sample)
    require(changed['plus']==expected['plus'] and changed['minus']==expected['minus'],
            'unchanged row sums')
    require(changed['one'][0]==expected['one'][0] and changed['one'][1][0]>0 and
            changed['one'][3**6+2]==scores([0,-1,2,3,4,5,6,21],3,forms(x,3)),
            'wrong column-selection order')
    actual = dict(expected,plus=False,one=[row[:] for row in expected['one']])
    actual['one'][-1][-1] += 1
    require(audit_group(expected,actual)['mismatches'] == 2, 'tampered entry accepted')
    def reject(name,fn):
        try:
            fn()
        except ValueError:
            return
        raise ValueError('negative control accepted: '+name)
    reject('short table',lambda:audit_group(expected,dict(expected,one=expected['one'][:-1])))
    reject('wrong row ordering',lambda:integer_rows([sample[0]]+sample[:7]))
    reject('duplicate key',lambda:unique([('G1',0),('G1',1)]))
    print('SELF-TEST PASS. Boundaries, threshold ties, signs, null centers and corruptions checked.')


def main():
    root = Path(__file__).resolve().parent
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('--self-test',action='store_true')
    cli.add_argument('--data',type=Path,default=root/'source'/'published.json')
    cli.add_argument('--score',type=Path,default=root/'score.json')
    cli.add_argument('--report',type=Path)
    args = cli.parse_args()
    if args.self_test:
        self_test()
        return 0
    source = read(args.data)
    require(type(source) is dict and set(source)==set(GROUPS),'wrong groups in data')
    expected = {key:recompute(source[key]) for key in GROUPS}
    submitted = read(args.score)
    require(type(submitted) is dict and set(submitted)==set(GROUPS),'wrong groups in scores')
    checked = {key:audit_group(expected[key],submitted[key]) for key in GROUPS}
    counts = sum(r['checked'] for r in checked.values())
    mismatches = sum(r['mismatches'] for r in checked.values())
    status = 'REJECT' if mismatches else 'PASS'
    if args.report:
        require(args.report.resolve() not in {p.resolve() for p in (args.score,args.data,Path(__file__))},
                'refusing to overwrite input')
        payload = dict(status=status,checked=counts,mismatches=mismatches,groups=checked)
        args.report.write_text(json.dumps(payload,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
    for key,r in checked.items():
        print(key,'plus={plus} minus={minus} checked={checked} mismatches={mismatches}'.format(**r))
        for example in r['examples']:
            print(example)
    print(f'{status}. {counts} integer scores checked, {mismatches} mismatches.')
    return int(bool(mismatches))


if __name__=='__main__':
    try:
        sys.exit(main())
    except (ValueError,TypeError,KeyError,ArithmeticError,OSError) as exc:
        sys.exit(f'REJECT. {exc}')

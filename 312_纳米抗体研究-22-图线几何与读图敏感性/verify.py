"""Independent audit of rectangle bound certificates. Python 3.11+, standard library only.

Inputs are decimal numbers, never binary floating-point numbers. The solver and its
numerical libraries are not imported. Run 'python -B verify.py --self-test' first.
"""
import argparse
from copy import deepcopy
from decimal import (Context, Decimal, ROUND_FLOOR, ROUND_CEILING,
                     ROUND_HALF_EVEN, Underflow)
from fractions import Fraction as F
from functools import lru_cache
import json
from pathlib import Path
import sys

class Reject(ValueError):
    pass

class Unresolved(Exception):
    """Refine an enclosure or, if still unresolved, reject the certificate."""

def check(good, message):
    if not good:
        raise Reject(message)

def no_dup(pairs):
    obj = {}
    for key, item in pairs:
        check(key not in obj, f'duplicate JSON key {key!r}')
        obj[key] = item
    return obj

def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'), parse_float=Decimal,
                      parse_constant=lambda t: (_ for _ in ()).throw(Reject(t)),
                      object_pairs_hook=no_dup)

def number(v):
    if type(v) is int:
        return F(v)
    if isinstance(v, str):
        v = Decimal(v)
    check(type(v) is Decimal and v.is_finite(), 'expected a finite decimal')
    check(abs(v.as_tuple().exponent) <= 2000, 'decimal exponent out of scope')
    return F(v)

def index(v, size):
    check(type(v) is int and 0 <= v < size, 'invalid point index')
    return v

def show(x):
    # Display only. Tests below never use this rounded representation.
    return str(Context(prec=10).divide(Decimal(x.numerator), Decimal(x.denominator)))

@lru_cache(None)
def contexts(p):
    result = [Context(prec=p, rounding=r, Emin=-5000, Emax=5000)
              for r in (ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN)]
    for c in result:
        c.traps[Underflow] = True
    return result

def unary(name, lo, hi, p):
    """Outward enclosure on rational endpoints of an increasing function.

    Decimal exp and ln are correctly rounded in nearest-even arithmetic. Expand
    by one neighboring representable number at each end. Arithmetic outside
    this routine uses exact rationals.
    """
    down, up, near = contexts(p)
    left = down.divide(Decimal(lo.numerator), Decimal(lo.denominator))
    right = up.divide(Decimal(hi.numerator), Decimal(hi.denominator))
    op = getattr(near, name)
    a = near.next_minus(op(left))
    b = near.next_plus(op(right))
    check(a.is_finite() and b.is_finite(), 'transcendental range exceeded')
    return F(a), F(b)

@lru_cache(maxsize=4096)
def logarithm(t, p):
    if t == 1:
        return F(0), F(0)
    return unary('ln', t, t, p)

def exponent(base, h, p):
    if base == 0 or base == 1 or h == 0:
        z = F(1) if h == 0 else F(base)
        return z, z
    if h.denominator == 1 and abs(h) <= 40:
        z = F(base)**int(h)
        return z, z
    a, b = logarithm(base, p)
    return unary('exp', min(a*h, b*h), max(a*h, b*h), p)

def refine(fn, description):
    for p in (36, 72, 144, 288):
        try:
            return fn(p)
        except Unresolved:
            continue
    raise Reject('insufficient directed precision, no claim: ' + description)

class Panel:
    def __init__(self, data):
        check(type(data['x']) is list and type(data['y']) is list, 'expected coordinate arrays')
        self.x = [number(x) for x in data['x']]
        self.y = [number(y) for y in data['y']]
        self.n = len(self.x)
        check(self.n > 0 and self.n == len(self.y), 'unpaired coordinates')
        self.m = max(self.x)
        self.s = number(data['decade'])
        check(self.s >= 0 and (self.s > 0 or self.m > 0), 'invalid axis')

    def end(self, i, side, e):
        check(side in ('L','U'), 'invalid side')
        i = index(i, self.n)
        delta = e if side == 'L' else -e
        x = self.x[i]+delta
        return (x if self.s else max(x, F(0)), self.y[i]-delta)

    def z(self, x, h, p):
        if self.s:
            return exponent(F(10), (x-self.m)*h/self.s, p)
        return exponent(x/self.m, h, p)

    def upper(self, mode, e, w):
        a,b,c,h = (number(w[key]) for key in ('a','b','c','h'))
        check(h > 0 and (mode == 'hill' or h == 1), 'wrong witness exponent')
        d = 1-c
        check(0 < c < 1 and b*d > a*c, 'witness is not strictly increasing')
        # Clear the positive denominator. For U take (limit - value) times
        # denominator, and for L take (value - limit) times denominator.
        worst = None
        for i in range(self.n):
            for side, sign in (('U',-1),('L',1)):
                x,y = self.end(i,side,e)
                A,B = sign*(a-d*y),sign*(b-c*y)
                def bound(p):
                    zl,zu = self.z(x,h,p)
                    r1,r2 = A+B*zl, A+B*zu
                    if max(r1,r2) < 0:
                        raise Reject(f'upper witness misses point {i} {side}')
                    if min(r1,r2) < 0:
                        raise Unresolved()
                    return min(r1,r2)/(d+c*zu)
                gap = refine(bound, f'upper point {i} {side}')
                if worst is None or gap < worst:
                    worst = gap
        return worst

    def cut(self, item, e):
        h = number(item['h'])
        ends = item['endpoints']
        check(h >= 0 and len(ends) in (3,4), 'bad cut size or exponent')
        # Check the submitted trace in order, after applying the halfwidth.
        pts = [(*self.end(i,side,e),side,i) for i,side in ends]
        check(all(a[0]<b[0] and a[1]<b[1] for a,b in zip(pts,pts[1:])),
              'cut requires strictly ordered abscissae and ordinates')
        sig = ''.join(q[2] for q in pts)
        check(sig in ('ULU','LUL','ULUL','LULU'), 'non-alternating cut')
        check(h>0 or sig=='ULUL', 'invalid limiting exponent')
        x,y = zip(*[(a,b)for a,b,_,_ in pts])
        # Cross-ratio decreases in positions 0,2 and increases in 1,3.
        # q0 and q-infinity have the same directions in their three slots.
        # ULU and ULUL need an upper bound, LUL and LULU a lower bound.
        first_zero = not self.s and x[0] == 0
        def bound(p):
            if h > 0:
                boxes = [self.z(u,h,p) for u in x]
            elif self.s:
                boxes = [(u,u)for u in x]  # log t is affine in x
            else:
                boxes = [logarithm(u,p) if u else None for u in x]
            inf_left = not h and first_zero
            if any(boxes[j][1] >= boxes[j+1][0] for j in range(int(inf_left),len(x)-1)):
                raise Unresolved()
            def delta(reverse):
                z = [None if pair is None else pair[int((i%2)^(sig[0]=='L')^reverse)]
                     for i,pair in enumerate(boxes)]
                q = F(1) if inf_left else (z[1]-z[0])/(z[2]-z[0])
                r = (y[1]-y[0])/(y[2]-y[0])
                if sig=='ULU':
                    q *= z[2]/z[1]
                elif len(z)==4:
                    q *= (z[3]-z[2])/(z[3]-z[1])
                    r *= (y[3]-y[2])/(y[3]-y[1])
                return r-q if sig[0]=='U' else q-r
            weak = len(x)==3 or h==0
            valid = (lambda a:a>=0)if weak else(lambda a:a>0)
            if valid(delta(False)):
                return
            if not valid(delta(True)):
                raise Reject(f'cut {sig} fails its directed inequality')
            raise Unresolved()
        refine(bound, f'cut {sig}')
        return sig,h,frozenset(q[3] for q in pts)

    def lower(self, mode, e, proof):
        kind = proof['type']
        if kind == 'nonnegative':
            check(e == 0, 'trivial lower bound must be zero')
            return frozenset(),frozenset(),[]
        if kind == 'pair':
            i,j = proof['indices']
            x,y = self.end(i,'L',e)
            u,v = self.end(j,'U',e)
            check(x<=u and y>=v and (x<u or y>v), 'pair is not contradictory')
            return frozenset((i,j)),frozenset((i,j)),[]
        check(kind == 'cuts' and type(proof['cuts']) is list, 'invalid proof type')
        cuts = [self.cut(item,e) for item in proof['cuts']]
        whole = frozenset().union(*(entry[2] for entry in cuts))
        # Each cut forbids a closed left or right ray within the open domain
        # (0,infinity). No grid, upper exponent cutoff or extrapolation is used.
        covers = []
        if mode == 'unit':
            for sig,h,ids in cuts:
                if (sig == 'ULUL' and h<=1) or (sig != 'ULUL' and h>=1):
                    covers.append(ids)
        else:
            for sig,h,ids in cuts:
                if sig != 'ULUL':
                    continue
                if h == 0:
                    covers.append(ids)
                for shape,k,other in cuts:
                    if shape != 'ULUL' and k>=h:
                        covers.append(ids|other)
        check(covers, 'proof leaves an exponent uncovered')
        used = min(covers, key=lambda s: (len(s),sorted(s)))
        return whole,used,[sig for sig,h,ids in cuts]

    def verify(self, mode, record, cap):
        lo,hi = number(record['lo']),number(record['hi'])
        check(0<=lo<=hi, 'invalid interval')
        check(hi-lo<=cap, 'width exceeds requested cap')
        worst = self.upper(mode,hi,record['witness'])
        proof = record['proof']
        whole,used,traces = self.lower(mode,lo,proof)
        return dict(mode=mode, n=self.n, lo=str(record['lo']), hi=str(record['hi']),
                    width_exact=str(hi-lo), width_approx=show(hi-lo),
                    upper_slack_bound_approx=show(worst),
                    proof=proof['type'], traces=traces,
                    n_support=len(whole), support=sorted(whole),
                    n_cover=len(used), cover=sorted(used))

def audit(source, bounds, cap):
    check(type(source) is dict and type(bounds) is dict and len(source)>0,
          'expected nonempty panel dictionaries')
    check(source.keys()==bounds.keys(), 'panel inventory mismatch')
    check(cap>=0, 'negative cap')
    rows = []
    for key,data in source.items():
        where = key
        try:
            panel = Panel(data)
            records = bounds[key]
            for mode in ('unit','hill'):
                where = f'{key}/{mode}'
                rows.append(dict(panel=key, **panel.verify(mode,records[mode],cap)))
            check(number(records['hill']['lo'])<=number(records['unit']['hi']),
                  'free exponent lower bound exceeds unit upper bound')
        except (Reject, LookupError, TypeError, ValueError, ArithmeticError) as exc:
            raise Reject(f'{where}: {exc}') from exc
    return rows

def trace(h,start,*indices):
    return {'h':h,'endpoints':[[i,s] for i,s in zip(indices,('ULUL' if start=='U' else 'LULU'))]}

def self_test():
    """Synthetic positives and adversarial changes of one field at a time."""
    source = {
        'linear':dict(x=[0,1,2,3,4],y=['-.0004','.2004','.332933','.428971','.4996'],decade=0),
        'decades':dict(x=[-10,0,10], y=['.5','.5002','.4998'],decade=10),
    }
    w = dict(a=0,b='.5',c='.5',h=1)
    other = dict(a='.25',b='.2501',c='.5',h=1)
    up = trace(1,'U',0,1,2,3)
    down = trace(1,'L',1,2,3,4)
    def record(witness,proof):
        return dict(lo='.0001',hi='.0009',witness=deepcopy(witness),proof=deepcopy(proof))
    bounds = {
        'linear':{mode:record(w,dict(type='cuts',cuts=([up,down] if mode=='hill' else [up])))
                  for mode in ('hill','unit')},
        'decades':{mode:record(other,dict(type='pair',indices=[1,2]))
                   for mode in ('hill','unit')},
    }
    cap = F('.001')
    baseline = audit(source,bounds,cap)
    check([r['n_cover'] for r in baseline]==[4,5,2,2], 'synthetic support counts')
    # Validate noninteger positive exponents on an exactly known interior case.
    P = Panel(dict(x=[0,1,4],y=[0,'.33333333333333333','.5'],decade=0))
    P.upper('hill',F('.00001'),dict(w,h='.5'))
    P.lower('hill',F(0),dict(type='nonnegative'))
    for x,s in (([1,2,3,4],0),([0,1,2,4],0),([-1,0,1,2],2)):
        Q = Panel(dict(x=x, y=[0,'.48','.52',1],decade=s))
        Q.lower('hill',F(0),dict(type='cuts',cuts=[trace(0,'U',0,1,2,3)]))
    for start,mid in (('U','.75'),('L','.5')):
        Q = Panel(dict(x=[1,2,3],y=[0,mid,1],decade=0))
        Q.lower('unit',F(0),dict(type='cuts',cuts=[trace(1,start,0,1,2)]))
    Q = Panel(dict(x=[0,1], y=[2,0],decade=0))
    Q.lower('hill',F('.5'),dict(type='pair',indices=[0,1]))
    # Both cuts remain valid at their respective exponents, but their union
    # leaves a genuine gap around 1. This must fail at the coverage check.
    gap = [dict(up,h='1.0001'),dict(down,h='.9999')]
    for item in gap:
        Panel(source['linear']).cut(item,F('.0001'))
    rejected = []
    def must_reject(label,fn):
        try:
            fn()
        except Reject:
            rejected.append(label)
        else:
            raise Reject('negative control accepted: '+label)
    for label,key,mode,field,value in (
        ('omitted ray','linear','hill','proof',dict(type='cuts',cuts=[up])),
        ('open gap','linear','hill','proof',dict(type='cuts',cuts=gap)),
        ('unit not covered','linear','unit','proof',dict(type='cuts',cuts=gap[:1])),
        ('repeated point','linear','unit','proof',dict(type='cuts',cuts=[trace(1,'U',0,1,1,3)])),
        ('reversed trace','linear','unit','proof',dict(type='cuts',cuts=[trace(1,'L',3,2,1,0)])),
        ('wrong direction','linear','unit','proof',dict(type='cuts',cuts=[trace(1,'L',0,1,2,3)])),
        ('out of range','linear','unit','proof',dict(type='cuts',cuts=[trace(1,'U',0,1,2,5)])),
        ('bad limit','linear','unit','proof',dict(type='cuts',cuts=[dict(down,h=0)])),
        ('reverse pair','decades','hill','proof',dict(type='pair',indices=[2,1])),
        ('trivial positive','decades','hill','proof',dict(type='nonnegative')),
        ('wrong exponent','linear','unit','witness',dict(w,h='1.000000000000000001')),
        ('zero exponent','linear','hill','witness',dict(w,h=0)),
        ('boundary c','linear','hill','witness',dict(w,c=0)),
        ('constant witness','linear','hill','witness',dict(w,b=0)),
        ('infeasible witness','linear','hill','witness',dict(w,a='.01')),
        ('inverted bounds','linear','hill','hi',0),
        ('excess width','linear','hill','hi','.001100000000000000000001'),
    ):
        modified = deepcopy(bounds)
        modified[key][mode][field]=value
        must_reject(label,lambda:audit(source,modified,cap))
    must_reject('omitted panel',lambda:audit(source,dict(linear=bounds['linear']),cap))
    altered = deepcopy(source)
    altered['decades']['y'][0]=0
    must_reject('altered point outside proof',lambda:audit(altered,bounds,cap))
    exact = Panel(dict(x=[1,2,3,4],y=[1,2,3,4],decade=0))
    must_reject('strict inequality at equality',lambda:exact.cut(up,F(0)))
    must_reject('false triple',lambda:exact.cut(trace(1,'U',0,1,2),F(0)))
    must_reject('duplicate JSON',lambda:no_dup([('x',0),('x',1)]))
    print(f'SELF-TEST PASS. Synthetic cases verified. Rejected {len(rejected)} invalid variants.')
    return rejected

def tamper_test(source, bounds):
    """Known-impossible changes to real records, in memory only, after a pass."""
    tally = dict(missed_rectangles=0, invalid_support=0, deleted_cut_rejected=0,
                 deleted_cut_redundant=0)
    def refuses(fn):
        try:
            fn()
        except Reject:
            return True
        return False
    for key,data in source.items():
        panel = Panel(data)
        for mode in ('unit','hill'):
            record = bounds[key][mode]
            lo,hi = number(record['lo']),number(record['hi'])
            # Valid positive derivative, no hit: f(0)=2a > max(y)+hi.
            a = 1 + (max(panel.y)+hi)//2
            w = dict(a=a,b=a+1,c='.5',h=1)
            check(refuses(lambda: panel.upper(mode,hi,w)), 'missed rectangles accepted')
            tally['missed_rectangles'] += 1
            proof = deepcopy(record['proof'])
            if proof['type']=='nonnegative':
                continue
            if proof['type']=='cuts':
                for k in range(len(proof['cuts'])):
                    reduced = deepcopy(proof)
                    del reduced['cuts'][k]
                    refused = refuses(lambda:panel.lower(mode,lo,reduced))
                    tally['deleted_cut_rejected' if refused else 'deleted_cut_redundant'] += 1
                proof['cuts'][0]['endpoints'][0][0] = panel.n
            else:
                proof['indices'][0] = panel.n
            check(refuses(lambda: panel.lower(mode,lo,proof)), 'invalid support accepted')
            tally['invalid_support'] += 1
    return tally

def audit_extra(source,bounds,rows,extra,reference):
    """Check deletion witnesses and every point of each finite grid at hi."""
    check(extra.keys()==source.keys(), 'extra inventory mismatch')
    checks = {}
    for row in rows:
        key,mode = row['panel'],row['mode']
        data = source[key]
        panel = Panel(data)
        result = checks.setdefault(key,dict(deletions={}))
        try:
            drops = extra[key]['drop'][mode]
            ids = row['support']
            check(set(drops)==set(map(str,ids)), 'deletion inventory mismatch')
            for i in ids:
                # A subset has its own normalizing maximum. This just rescales
                # t by a positive constant and leaves the model family intact.
                retained = {axis:[data[axis][j] for j in ids if j!=i] for axis in ('x','y')}
                part = Panel(dict(retained,decade=data['decade']))
                part.upper(mode,number(row['lo']),drops[str(i)])
            result['deletions'][mode] = len(ids)
            if mode != 'hill':
                continue
            hi = number(bounds[key]['hill']['hi'])
            even = {F(k,40) for k in range(10,140)}
            ref = reference.get(key,{'seed':1})
            seed = number(ref.get('seed','1.1'))
            seeded = even | {seed} | set(map(F,'1 1.2 1.5 .9 .8 .6 2 2.5 3 .4'.split()))
            for tag,grid in (('even',even),('seeded',seeded)):
                claim = extra[key][tag]
                check(set(claim) in ({'witness'},{'cuts'}), f'incomplete {tag} claim')
                if 'witness' in claim:
                    w = claim['witness']
                    check(number(w['h']) in grid, f'witness off {tag} grid')
                    panel.upper('hill',hi,w)
                    result[tag] = 'fit'
                else:
                    rules = [panel.cut(c,hi) for c in claim['cuts']]
                    for h in grid:
                        check(any(h>=k if sig=='ULUL' else h<=k for sig,k,_ in rules),
                              f'uncovered {tag} exponent {h}')
                    result[tag] = 'excluded'
        except (LookupError, TypeError, ValueError, ArithmeticError) as exc:
            raise Reject(f'{key}/{mode} extra: {exc}') from exc
    return checks

def main():
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=root/'source'/'all.json')
    parser.add_argument('--bounds',type=Path,default=root/'bounds.json')
    parser.add_argument('--extra',type=Path,nargs='?',const=root/'extra.json',
                        help='also check deletions and grids, defaults to extra.json')
    parser.add_argument('--reference',type=Path,default=root/'source'/'reference.json')
    parser.add_argument('--report',type=Path,help='optional successful audit report in JSON')
    parser.add_argument('--max-width',default='0.001')
    parser.add_argument('--self-test',action='store_true',help='synthetic cases only')
    parser.add_argument('--tamper-test',action='store_true',help='test modified copies of real records')
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return
    cap = number(args.max_width)
    source,bounds = read(args.source),read(args.bounds)
    rows = audit(source,bounds,cap)
    controls = tamper_test(source,bounds) if args.tamper_test else None
    checks = (audit_extra(source,bounds,rows,read(args.extra),read(args.reference))
              if args.extra else None)
    for row in rows:
        print('{panel} {mode}: [{lo}, {hi}] width={width_approx} '
              'support={n_support} cover={n_cover} {proof}'.format(**row))
    width = max(F(r['width_exact'])for r in rows)
    support = max(r['n_support'] for r in rows)
    cover = max(r['n_cover'] for r in rows)
    if args.report:
        inputs = [args.source,args.bounds,args.extra,args.reference,Path(__file__)]
        check(args.report.resolve() not in [v.resolve() for v in inputs if v],
              'refusing to overwrite an input')
        report = dict(intervals=len(rows),panels=len(rows)//2,max_width_exact=str(width),
                      width_cap_exact=str(cap),max_support=support,max_cover=cover,
                      controls=controls,extra=checks,rows=rows)
        args.report.write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
    if controls:
        print('TAMPER TEST:',json.dumps(controls))
    if checks:
        drops = sum(sum(v['deletions'].values()) for v in checks.values())
        excluded = [sum(v[k]=='excluded' for v in checks.values()) for k in ('even','seeded')]
        print(f'EXTRA. Verified {drops} single deletions, {len(checks)*2} grid decisions. '
              f'Excluded on even/seeded grids: {excluded}.')
    print(f'PASS. Verified {len(rows)} intervals on {len(rows)//2} panels. '
          f'Max width={show(width)}, max support={support}, max cover={cover}.')

if __name__ == '__main__':
    try:
        main()
    except (OSError, LookupError, TypeError, ValueError, ArithmeticError) as exc:
        sys.exit(f'REJECT. {exc}')

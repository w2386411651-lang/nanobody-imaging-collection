"""Exact shape-certificate verifier, Python standard library only.

  python -B verify.py --self-test
  python -B verify.py --report audit.json

Exit 0 for success, 1 for invalid data or proof, 2 for verified bounds that
miss the requested resolution. There is no numerical solver or grid test here.
"""
import argparse
from copy import deepcopy
from fractions import Fraction as F
from itertools import combinations
import json
from math import gcd, lcm
from pathlib import Path
import re
import sys


class Invalid(ValueError):
    pass


def require(test, msg):
    if not test:
        raise Invalid(msg)


def rational(s):
    require(type(s) is str and re.fullmatch(r'(?:0|-?[1-9][0-9]*)(?:/[1-9][0-9]*)?',s),
            'expected integer or rational string with positive denominator')
    return F(s)


def vector(a):
    require(type(a) is list, 'expected array')
    return [rational(x) for x in a]


def unique(items):
    result = {}
    for k,v in items:
        require(k not in result, f'duplicate JSON key {k!r}')
        result[k] = v
    return result


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'), object_pairs_hook=unique,
                      parse_constant=lambda x: (_ for _ in ()).throw(Invalid(x)))


# Integer polynomials with coefficients in ascending order. [] means zero.
def primitive(a):
    while a and a[-1] == 0:
        a.pop()
    if not a:
        return []
    d = gcd(*a)
    return [v//d for v in a]  # scale by a POSITIVE factor only


def derivative(a):
    return primitive([k*a[k] for k in range(1,len(a))])


def remainder(a,b):
    """Positive scalar times the rational remainder, preserving Sturm signs."""
    r = a[:]
    lead = b[-1]
    while len(r)>=len(b):
        shift = len(r)-len(b)
        k = r[-1] if lead>0 else -r[-1]
        r = [v*abs(lead) for v in r]
        for j,v in enumerate(b):
            r[j+shift] -= k*v
        r = primitive(r)
    return r


def pgcd(a,b):
    while b:
        a,b = b,remainder(a,b)
    return a if a[-1]>0 else [-v for v in a]


def quotient(a,b):
    # Exact division of primitive integer polynomials (Gauss's lemma).
    r = a[:]
    out = [0]*(1+len(a)-len(b))
    while len(r)>=len(b):
        shift = len(r)-len(b)
        q,rem = divmod(r[-1],b[-1])
        require(rem==0, 'internal nonintegral polynomial quotient')
        out[shift] = q
        for j,v in enumerate(b):
            r[j+shift] -= q*v
        while r and not r[-1]:
            r.pop()
    require(not r, 'internal inexact polynomial division')
    return primitive(out)


def positive_roots(p):
    """Sturm count on (0,+infinity), p square-free, p(0) nonzero."""
    if len(p)<2:
        return 0
    seq = [p,derivative(p)]
    while len(seq[-1])>1:
        r = remainder(seq[-2],seq[-1])
        require(r, 'unexpected repeated factor in Sturm sequence')
        seq.append([-v for v in r])
    def changes(j):
        signs = [a[j]>0 for a in seq if a[j]]
        return sum(s!=t for s,t in zip(signs,signs[1:]))
    return changes(0)-changes(-1)


def nonnegative(p):
    """Decide p(K)>=0 on the full open positive axis by exact arithmetic."""
    p = primitive(p[:])
    while p and not p[0]:
        p = p[1:]  # K^r > 0 on the tested domain
    if all(a>=0 for a in p):
        return True
    if p[0]<0 or p[-1]<0:
        return False
    # Square-free decomposition by multiplicity. Starting positive, a real
    # polynomial is negative somewhere iff a positive root has odd multiplicity.
    repeats = pgcd(p,derivative(p))
    layer = quotient(p,repeats)
    multiplicity = 1
    while len(layer)>1:
        shared = pgcd(layer,repeats)
        exact_layer = quotient(layer,shared)
        if multiplicity%2 and positive_roots(exact_layer)!=0:
            return False
        layer = shared
        repeats = quotient(repeats,shared)
        multiplicity += 1
    return True


def linear_product(poly,p,q):
    out = [0]*(len(poly)+1)
    for i,a in enumerate(poly):
        out[i] += a*p
        out[i+1] += a*q
    return out


def numerator(x,w):
    """Positive multiple of numerator of sum w_i*x_i/(x_i+K).

    At x_i=p_i/q_i>0 the summand is w_i*p_i/(p_i+q_i*K).
    x_i=0 contributes zero on K>0 and is left out of the denominator.
    """
    scale = lcm(*(v.denominator for v in w))
    num,den = [],[1]
    for xi,wi in zip(x,w):
        if not xi or not wi:
            continue
        p,q = xi.numerator,xi.denominator
        coeff = wi.numerator*(scale//wi.denominator)*p
        num = [a+coeff*b for a,b in zip(linear_product(num,p,q),den)]
        den = linear_product(den,p,q)
    return primitive(num)


class Series:
    def __init__(self,data):
        self.x,self.l,self.u = map(vector,(data['x'],data['l'],data['u']))
        self.n = len(self.x)
        require(self.n and self.n==len(self.l)==len(self.u), 'unmatched coordinate arrays')
        require(self.x[0]>=0 and all(x<y for x,y in zip(self.x,self.x[1:])),
                'x must be nonnegative and strictly increasing')
        require(all(a<=b for a,b in zip(self.l,self.u)), 'inverted observation interval')
        self.span = max(self.u)-min(self.l)
        self.mono,self.concave = self.shape_bounds()

    def shape_bounds(self):
        x,l,u = self.x,self.l,self.u
        m = F(0)
        for i,j in combinations(range(self.n),2):
            m = max(m,l[i]-u[j])
        c = m
        for i,j,k in combinations(range(self.n),3):
            chord = (l[i]*(x[k]-x[j])+l[k]*(x[j]-x[i]))/(x[k]-x[i])
            c = max(c,chord-u[j])
        return m/2,c/2

    def upper(self,model,row,hi):
        base = rational(row['base'])
        terms = row['terms']
        require(type(terms) is list, 'terms must be an array')
        single = model=='single'
        require(not single or len(terms)<=1, 'multiple single-model terms')
        prediction = [base]*self.n
        for term in terms:
            require(type(term) is list and len(term)==2, 'expected [K,A]')
            k,a = term
            a = rational(a)
            require(a>=0, 'negative coefficient')
            if k=='inf':
                require(not single, 'linear term in single model')
                prediction = [v+a*x for v,x in zip(prediction,self.x)]
            else:
                k = rational(k)
                require(k>0, 'expected positive K')
                prediction = [v+a*x/(x+k) for v,x in zip(prediction,self.x)]
        for i,(a,b,y) in enumerate(zip(self.l,self.u,prediction)):
            require(a-hi<=y<=b+hi, f'{model} witness misses coordinate {i}')

    def dual(self,lo,row):
        weights = vector(row['weights'])
        require(len(weights)==self.n or (not lo and not weights), 'wrong dual dimension')
        if not lo:
            return None
        norm = sum(map(abs,weights))
        require(norm>0, 'zero vector cannot prove a positive lower bound')
        require(sum(weights)==0, 'dual does not cancel the free baseline')
        require(sum(t*x for t,x in zip(weights,self.x))>=0, 'dual fails on a linear term')
        support = sum(t*(b if t>=0 else a) for t,a,b in zip(weights,self.l,self.u))
        require(support+norm*lo<=0, 'dual objective does not reach the lower bound')
        p = numerator(self.x,weights)
        require(nonnegative(p), 'dual is negative at a positive K')
        return len(p)-1

    def single_lower(self,e,mix_lo):
        if e==0:
            return 'nonnegative'
        if e<=mix_lo:
            return 'mixture'
        if e<=self.concave:
            return 'shape'
        # Refute a fit with error STRICTLY less than e. For a fixed K>0
        # eliminate a from L_i*(K+x_i)<a+b*x_i<U_i*(K+x_i).
        # Each pair i<j bounds b between two affine functions of K.
        x = self.x
        L,U = [v-e for v in self.l],[v+e for v in self.u]
        lower,upper = [],[]
        for i,j in combinations(range(self.n),2):
            d = x[j]-x[i]
            lower.append(((L[j]-U[i])/d, (L[j]*x[j]-U[i]*x[i])/d))
            upper.append(((U[j]-L[i])/d, (U[j]*x[j]-L[i]*x[i])/d))
        # Eliminate b. All lower bounds must be strictly below all uppers.
        left,right = F(0),None
        for m,b in lower:
            for n,c in upper:
                # (m-n)*K < c-b
                if m==n:
                    if b>=c:
                        return 'elimination'
                    continue
                cap = (c-b)/(m-n)
                if m<n:
                    left = max(left,cap)
                elif right is None or cap<right:
                    right = cap
                if right is not None and left>=right:
                    return 'elimination'
        raise Invalid('single lower bound not certified by exact elimination')

    def check(self,rows,target):
        require(rational(rows['mono']['exact'])==self.mono, 'wrong nondecreasing error')
        require(rational(rows['concave']['exact'])==self.concave, 'wrong concave error')
        result = dict(n=self.n,span=str(self.span),mono=str(self.mono),concave=str(self.concave))
        worst = F(0)
        mix_lo = F(0)
        for model in ('mix','single'):
            row = rows[model]
            lo,hi = rational(row['lo']),rational(row['hi'])
            require(0<=lo<=hi, f'{model} bounds inverted or negative')
            require(hi>=max(self.concave,mix_lo), f'{model} violates shape nesting')
            self.upper(model,row,hi)
            if model=='mix':
                mix_lo = lo
                result['dual_degree'] = self.dual(lo,row)
            else:
                result['single_proof'] = self.single_lower(lo,mix_lo)
            width = hi-lo
            worst = max(worst,width)
            result[model] = dict(lo=str(lo),hi=str(hi),width=str(width),
                                 relative=str(width/self.span) if self.span else None,
                                 meets_target=width<=target*self.span)
        result['meets_target'] = worst<=target*self.span
        result['at_threshold'] = bool(self.span and worst==target*self.span)
        return result


def audit(data,results,target):
    require(type(data) is dict and type(results) is dict and data, 'expected nonempty objects')
    require(data.keys()==results.keys(), 'data/results key mismatch')
    require(target>0, 'resolution target must be positive')
    rows,errors = {},{}
    max_ratio = F(0)
    for name,item in data.items():
        try:
            row = Series(item).check(results[name],target)
            rows[name] = row
            for model in ('mix','single'):
                q = row[model]['relative']
                if q is not None:
                    max_ratio = max(max_ratio,F(q))
        except (KeyError,TypeError,ValueError,ArithmeticError) as exc:
            errors[name] = str(exc)
    missed = [k for k,v in rows.items() if not v['meets_target']]
    equal = [k for k,v in rows.items() if v['at_threshold']]
    flat = [k for k,v in rows.items() if v['span']=='0']
    status = 'REJECT' if errors else ('WIDTH_MISSED' if missed else 'PASS')
    return dict(status=status,series=len(data),verified=len(rows),target=str(target),
                max_relative_nonflat=str(max_ratio) if len(rows)>len(flat) else None,
                width_missed=missed,at_threshold=equal,flat_span=flat,errors=errors,rows=rows)


def tamper_test(data,results,verified):
    """Negative controls on fresh copies, independent of width and shape nesting."""
    totals = dict(mix_miss=0,single_miss=0,zero_dual=0,reversed_dual=0,
                  impossible_single_lower=0)
    def rejected(label,fn):
        try:
            fn()
        except Invalid:
            totals[label] += 1
        else:
            raise Invalid('accepted invalid real-record variant '+label)
    for name in verified:
        s = Series(data[name])
        r = results[name]
        for model in ('mix','single'):
            hi = rational(r[model]['hi'])
            bad = dict(r[model],base=str(max(s.u)+hi+1))
            rejected(model+'_miss',lambda:s.upper(model,bad,hi))
        lo = rational(r['mix']['lo'])
        if lo>0:
            reverse = [str(-v) for v in vector(r['mix']['weights'])]
            rejected('zero_dual',lambda:s.dual(lo,dict(weights=['0']*s.n)))
            rejected('reversed_dual',lambda:s.dual(lo,dict(weights=reverse)))
        # The unmodified single witness is strictly feasible here. Test
        # elimination itself, without relying on a simple lo > hi guard.
        too_high = rational(r['single']['hi'])+1
        rejected('impossible_single_lower',lambda:s.single_lower(too_high,lo))
    return totals


def self_test():
    target = F(1,10**6)
    x = ['0','1','2','3']
    # At x=0,1,2,3 the numerator of this dual is 6*(K-1)^2.
    w = ['-1','12','-27','16']
    y = ['1/100','49/100','203/300','37/50']
    source = dict(x=x,l=y,u=y)
    def basic(e,base,terms):
        return dict(lo=e,hi=e,base=base,terms=terms)
    def bundle(m,s,mono='0',concave='0'):
        return dict(mix=m,single=s,mono=dict(exact=mono),concave=dict(exact=concave))
    witness = basic('1/100','0',[['1','1']])
    records = bundle(dict(witness,weights=w),witness)
    Series(source).check(records,target)
    # Exact positive gap between a two-term mixture and the best single term.
    yy = ['-1/496','249/496','989/1488','373/496']
    source2 = dict(x=x,l=yy,u=yy)
    mixture = basic('0','-1/496',[['1/2','665/1488'],['2','115/186']])
    records2 = bundle(dict(mixture,weights=[]),basic('1/496','0',[['1','1']]))
    q = Series(source2).check(records2,target)
    require(q['single_proof']=='elimination', 'missing single-model elimination test')
    # An allowed linear term and a flat response series.
    src = dict(x=['0','1'],l=['1','2'],u=['1','2'])
    m = basic('0','1',[['inf','1']])
    Series(src).check(bundle(dict(m,weights=[]),basic('0','1',[['1','2']])),target)
    flat = dict(x=['0'],l=['2'],u=['2'])
    const = basic('0','2',[])
    r = Series(flat).check(bundle(dict(const,weights=[]),const),target)
    require(r['meets_target'] and r['mix']['relative'] is None,'flat-span convention')
    # Nonzero monotone lower bound with genuinely nontrivial input intervals.
    src = dict(x=['1','2'],l=['3','0'],u=['4','1'])
    const = basic('1','2',[])
    Series(src).check(bundle(dict(const,weights=['-1','1']),const,'1','1'),target)
    # Polynomial endpoint factors, even roots, odd roots, and extremely narrow dips.
    for p,expected in [
        ([],True),([0,0,1,-2,1],True),([1,-4,6,-4,1],True),
        ([1,-2,0,2,-1],False),([1,-3,2],False),([1,-1,1],True),
        ([0,-1,1],False),([1,1,-1],False),([1,0,-4,0,4],True),
        ([10**80-1,-2*10**80,10**80],False),
        ([10**80+1,-2*10**80,10**80],True)
    ]:
        require(nonnegative(p)==expected, 'polynomial sign test failed')
    # Controlled factors, independently predicted signs, including repeated
    # roots at zero and on either side of the domain.
    from random import Random
    rng = Random(98221)
    for _ in range(1500):
        p = [1]
        expected = True
        for c in rng.sample(range(-4,5),rng.randint(0,7)):
            multiplicity = rng.randint(1,5)
            expected &= (c>=0 or multiplicity%2==0)
            for _ in range(multiplicity):
                p = linear_product(p,c,7)
        require(nonnegative(p)==expected, 'factored polynomial test failed')
    rejected = []
    def reject(label,fn):
        try:
            fn()
        except Invalid:
            rejected.append(label)
        else:
            raise Invalid('negative control passed: '+label)
    for label,model,key,val in [
        ('zero witness vector','mix','weights',['0']*4),
        ('wrong dimension','mix','weights',w[:3]),
        ('failed baseline','mix','weights',['0']+w[1:]),
        ('failed linear term','mix','weights',['1','-12','27','-16']),
        # Endpoints and support pass but a small negative interior interval exists.
        ('negative interior','mix','weights',['-999999/1000000','11999999/1000000','-27','16']),
        ('zero K','mix','terms',[['0','1']]),
        ('forbidden negative coefficient','mix','terms',[['1','-1']]),
        ('missed point','mix','base','1/100000000000'),
        ('invalid K syntax','mix','terms',[['1.0','1']]),
        ('invalid order','mix','lo','1/50'),
        ('invalid sign','mix','lo','-1'),
        ('invalid rational','mix','base','1/0'),
        ('multiple terms','single','terms',[['1','1/2'],['1','1/2']]),
        ('linear single term','single','terms',[['inf','1']]),
        ('incorrect mono','mono','exact','1'),
        ('incorrect concavity','concave','exact','1'),
    ]:
        altered = deepcopy(records)
        altered[model][key] = val
        reject(label,lambda:Series(source).check(altered,target))
    altered = deepcopy(records2)
    altered['single']['lo'] = altered['single']['hi'] = '1/495'
    reject('overstated single lower bound',lambda:Series(source2).check(altered,target))
    altered = deepcopy(records)
    altered['mix']['lo'] = altered['mix']['hi'] = '1/99'
    reject('overstated mixture lower bound',lambda:Series(source).check(altered,target))
    reject('repeated abscissa',lambda:Series(dict(source,x=['0','1','1','3'])))
    reject('negative abscissa',lambda:Series(dict(source,x=['-1','1','2','3'])))
    reject('reversed interval',lambda:Series(dict(source,l=['1']+y[1:])))
    reject('duplicate JSON key',lambda:unique([('x',0),('x',1)]))
    reject('omitted series',lambda:audit({'s':source},{},target))
    altered = deepcopy(records)
    altered['mix']['hi'] = '11/1000'
    r = audit({'s':source},{'s':altered},target)
    require(r['status']=='WIDTH_MISSED' and r['width_missed']==['s'],'missed excess width')
    altered['mix']['hi'] = str(F(1,100)+target*Series(source).span)
    r = audit({'s':source},{'s':altered},target)
    require(r['status']=='PASS' and r['at_threshold']==['s'],'threshold equality')
    require(sum(tamper_test({'s':source},{'s':records},['s']).values())==5,
            'incomplete certificate controls')
    print(f'SELF-TEST PASS. 1500 factored tests. {len(rejected)} invalid variants rejected. '
          'Excess width flagged.')


def main():
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=root/'data.json')
    parser.add_argument('--results',type=Path,default=root/'results.json')
    parser.add_argument('--report',type=Path)
    parser.add_argument('--target',default='1/1000000')
    parser.add_argument('--self-test',action='store_true')
    parser.add_argument('--tamper-test',action='store_true',
                        help='test corrupted copies of all verified certificates')
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return 0
    data,results = read(args.data),read(args.results)
    report = audit(data,results,rational(args.target))
    if args.tamper_test:
        report['controls'] = tamper_test(data,results,report['rows'])
        print('Rejected real-record variants',report['controls'])
    if args.report:
        require(args.report.resolve() not in [p.resolve() for p in (args.data,args.results,Path(__file__))],
                'refusing to overwrite inputs')
        args.report.write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    for k,msg in report['errors'].items():
        print('REJECT',k,msg)
    for k in report['width_missed']:
        row = report['rows'][k]
        print('WIDTH_MISSED',k,'mix',row['mix']['relative'],'single',row['single']['relative'])
    print('{status}. Verified {verified}/{series} records. Max relative width (nonflat) '
          '{max_relative_nonflat}. Target {target}.'.format(**report))
    return {'PASS':0,'REJECT':1,'WIDTH_MISSED':2}[report['status']]


if __name__=='__main__':
    try:
        sys.exit(main())
    except (OSError,KeyError,TypeError,ValueError,ArithmeticError) as exc:
        sys.exit(f'REJECT. {exc}')

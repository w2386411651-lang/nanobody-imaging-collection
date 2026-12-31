"""Independent audit of extra-series geometry and original-order column flips.

Run python -B verify_extra.py (only Python >= 3.10 standard library).
No solver imports. No assignment/permutation histograms are checked.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from math import prod, lcm, comb
from statistics import mean
from hashlib import sha256
import sys,json

BASE=Path(__file__).resolve().parent
INPUT=BASE/'source'/'extra.json'
REPORT=BASE/'extra_audit.json'
DIGEST='5232baa3eac4e675c62f7c3e9f60eab5d786a2cb1e1d3e13e9e0d64a2f53e8e7'

def check(test,label):
    if not test:
        raise ValueError(label)

def unique(pairs):
    d=dict(pairs)
    check(len(d)==len(pairs),'duplicated key')
    return d

def read(p):
    return json.loads(p.read_bytes(),object_pairs_hook=unique)

def compare(actual,expect,label):
    check(type(actual)==type(expect),label+' type')
    if isinstance(expect,list):
        check(len(actual)==len(expect),label+' size')
        for i,(a,b) in enumerate(zip(actual,expect)):
            compare(a,b,f'{label}[{i}]')
    else:
        check(actual==expect,label+' mismatch')

def compact(xs):
    # u=k/(1+k) in [0,1]. After multiplying weights by (1-u)^2,
    # each is a quadratic. Sample at u=0,1/2,1, without normalizing
    # their separate x coordinates or the three quadratic ordinates.
    for ids in combinations(range(len(xs)),4):
        x=[xs[i] for i in ids]
        sign=[-1/prod(t-q for q in x if q!=t) for t in x]
        rows=[]
        for u in [F(0),F(1,2),F(1)]:
            weights=[v*(u+(1-u)*t)**2 for t,v in zip(x,sign)]
            den=sum(map(abs,weights))
            check(den>0,'nonpositive normalizer')
            rows.append((weights,den))
        yield ids,sign,rows

def vertex_sign(v):
    # Exact sign of the maximum of the interpolating quadratic over [0,1].
    c,h,e=v
    a=2*(c+e-2*h)
    b=e-c-a
    if a<0 and 0<b<-2*a:
        return b*b-4*a*c    # positive multiple of the interior maximum
    return max(c,e)

def scan(forms,boxes,maximize=False):
    # For the observed range use the endpoint minimizing the signed
    # violation separately at each quadruple, not one joint solution.
    best=0
    support=None
    strict=False
    for ids,sign,samples in forms:
        y=[boxes[i][int((v<0)!=maximize)] for i,v in zip(ids,sign)]
        num=[1000*sum(t*z for t,z in zip(weights,y)) for weights,_ in samples]
        den=[d for _,d in samples]
        scale=lcm(*(z.denominator for z in num+den))
        poly=[(int(n*scale),int(d*scale)) for n,d in zip(num,den)]
        def test(m):
            return vertex_sign([a-b*m for a,b in poly])
        strict |= test(0)>0
        # A normalized signed weighted average cannot exceed max(abs(y)).
        if test(best+1)<0:
            continue
        a=best+1
        b=int(1000*max(map(abs,y)))+1
        check(a<b and test(b)<0,'score upper bound')
        while b-a>1:
            m=(a+b)//2
            if test(m)>=0:
                a=m
            else:
                b=m
        best,support=a,ids
    return best,strict,support

def rows_for_audit():
    check(sha256(INPUT.read_bytes()).hexdigest()==DIGEST,'unexpected input bytes')
    d=read(INPUT)
    check(set(d)=={'E1','E2','E3','C1','C2','C3','C4','C5'},'input inventory')
    rows={}
    for name,group in d.items():
        exp=name.startswith('E')
        check([i for x,i,r in group]==list(range(5,13) if exp else range(6,10)),name+' row IDs')
        check(all(len(r)==(4 if exp else 3) for x,i,r in group),name+' columns')
        rows[name]=[(F(x),i,tuple(map(F,r))) for x,i,r in group]
    check(rows['E1'][3][2][3]==F('18.3681934'),'F8 transcription')
    rows['E1_drop_F8_row']=[r for r in rows['E1'] if r[1]!=8]
    rows['E1_drop_F']=[(x,i,r[:3]) for x,i,r in rows['E1']]
    rows['E1_missing_F8']=[(x,i,r[:3] if i==8 else r) for x,i,r in rows['E1']]
    return rows

def audit(name,rows,record):
    xs,labels,Y=zip(*rows)
    check(xs[0]>=0 and list(xs)==sorted(set(xs)),name+' x')
    forms=list(compact(xs))
    check(len(forms)==comb(len(rows),4),'quadruple count')
    def evaluate(v):
        return scan(forms,[(a,a) for a in v])
    s,positive,ids=evaluate([mean(y) for y in Y])
    r,range_positive,_=scan(forms,[(min(y),max(y)) for y in Y])
    single=name=='E1_missing_F8'
    n=len(Y[0])
    result=dict(rows=len(Y),n=list(map(len,Y)) if single else n,
                score=s,range_score=r,strict_mean=positive,strict_range=range_positive,
                support=[] if ids is None else [labels[i] for i in ids])
    if not single:
        check(all(len(y)==n for y in Y),'nonrectangular')
        signed=[]
        buckets=[[] for _ in range(n+1)]
        for code in range(1<<n):
            # The least significant bit reverses the last column.
            ys=[sum((-z if code & (1<<j) else z) for j,z in enumerate(reversed(y)))/n for y in Y]
            buckets[code.bit_count()].append(ys)
            signed.append(evaluate(ys)[0])
        check(signed[0]==s,name+' original order')
        # Rowwise bounds at each count of negative signs. These do not
        # enumerate or assume column-to-column identities across rows.
        bounds=[]
        for bucket in buckets:
            boxes=[(min(col),max(col)) for col in zip(*bucket)]
            bounds.append([scan(forms,boxes)[0],scan(forms,boxes,True)[0]])
        limits=[sum(len(bucket) for bucket,pair in zip(buckets,bounds) if pair[j]>=s) for j in (0,1)]
        result.update(signed=signed,count=sum(a>=s for a in signed),bounds=bounds,guaranteed=limits)
    permitted=set(result)|({'all'} if name.startswith('C') else set())
    check(set(result)<=set(record)<=permitted,name+' fields')
    for k,v in result.items():
        compare(record[k],v,name+'/'+k)
    return dict(quadruples=len(forms),**result)

def self_test():
    forms=list(compact(list(map(F,[0,1,2,3]))))
    def run(y):
        return scan(forms,[(F(v),F(v)) for v in y])[:2]
    check(run([1]*4)==(0,False),'flat')
    check(run([0,-1,-2,-3])==(250,True),'limit at zero')
    check(run([0,-1,-1,-1])==(125,True),'limit at infinity')
    check(run([0,5,8,8])==(500,True),'interior equality')
    check(run([0,F(5,10**5),F(8,10**5),F(8,10**5)])==(0,True),'sub-unit positive')
    check(scan(forms,[(F(-5),F(5))]*4)[:2]==(0,False),'interval endpoints')
    check(vertex_sign([0,-1,0])==0,'both endpoints zero')
    check(vertex_sign([-1,0,-1])==0,'interior tangent')
    for bad in ([True,1],[2,1],[1]):
        try:
            compare(bad,[1,1],'tampering')
        except ValueError:
            continue
        raise ValueError('invalid test score accepted')

def main():
    self_test()
    expected=rows_for_audit()
    claimed=read(BASE/'panels.json')
    check(set(claimed)-{'G1','G2'}==set(expected),'panel inventory')
    cases={name:audit(name,rows,claimed[name]) for name,rows in expected.items()}
    nflip=sum(len(c.get('signed',[])) for c in cases.values())
    check(len(cases)==11 and nflip==112,'total inventory')
    report=dict(status='PASS',source_sha256=DIGEST,geometry_cases=len(cases),
                quadruples_per_pass=sum(c['quadruples'] for c in cases.values()),
                original_order_scans=nflip,checked_column_permutations=False,
                milliscale=1000,groups=cases)
    REPORT.write_bytes((json.dumps(report,indent=2)+'\n').encode())
    print('PASS:',len(cases),'geometric cases,',nflip,'column sign scans, no permutations.')

if __name__=='__main__':
    try:
        main()
    except (ValueError,ArithmeticError,TypeError,OSError,KeyError) as e:
        sys.exit('REJECT: '+str(e))

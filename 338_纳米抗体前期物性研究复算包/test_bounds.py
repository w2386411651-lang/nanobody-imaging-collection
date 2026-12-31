"""Independent checks on finite ranks. No raw material is needed for this file."""
from itertools import combinations,product,permutations
from collections import Counter
from decimal import Decimal as D, getcontext
from pathlib import Path
from math import sqrt, comb, isclose, pi, acos, sin
import sys,json
import bounds,cap_bounds
getcontext().prec=52

def rank2(a):
    return tuple(sum((t>q)-(t<q) for q in a) for t in a)

def small(n):
    # Sort Y once, then enumerate every ordered partition for X.
    X=[]
    for d in range(2,n+1):
        for w in product(range(d),repeat=n):
            if len(set(w))==d:X.append(rank2(w))
    Y=[q for q in X if list(q)==sorted(q)]
    ix=list(combinations(range(n),2))
    tested=0
    for y in Y:
        v=sum(t*t for t in y)
        for x in X:
            c=sum(a*b for a,b in zip(x,y))
            vx=sum(t*t for t in x)
            pairs=[(i,j) for i,j in ix if x[i]>x[j] and y[i]<y[j]]
            touched={t for p in pairs for t in p}
            h=len(touched)
            # 4W, 4D in doubled rank units
            w=2*sum(y[j]-y[i] for i,j in pairs)
            d=sum(y[j]-y[i] for i,j in ix if x[i]==x[j])
            assert w+d==v-c
            assert d*d*vx<=(n*(n*n-1)//3-vx)*(v*vx-c*c)
            assert all(all(r in touched for r in range(i+1,j) if y[i]<y[r]<y[j])
                       for i,j in pairs)
            # Upper bound via exact boundary terms.
            u=Counter(y[i] for i in touched)
            e=Counter(y[i] for i in range(n) if i not in touched)
            hi=2*h*(h*h-1)//3
            hi+=sum(2*e[t]*z*(h-z)-2*z*(z*z-1)//3 for t,z in u.items())
            assert w<=hi
            # Group the top half of possible values into a single bin.
            levels=sorted(set(y))
            a=levels[len(levels)//2:]
            top=sum(t in a for t in y)
            low=sum(y.count(t)**2//4 for t in levels if t not in a)
            crude=2*h*(h*h-1)//3+max(0,h-1)*2*low+max(
                2*(top-b)*b*(h-b)-2*b*(b*b-1)//3 for b in range(min(h,top)+1))
            assert hi<=crude
            # Use all possible splits into a high bin and singleton low
            # levels. Check the number of mixed blocks actually touched.
            levels=sorted(set(y))
            touched_blocks={t:{i for p in pairs for i in p if y[i]!=t and
                             any(y[l]==t for l in p)} for t in u if e[t]}
            for split in levels:
                top=sum(q>=split for q in y)
                bottom=max([0]+[y.count(t)**2//4 for t in levels if t<split])
                inc=sum(len(v) for t,v in touched_blocks.items() if t<split)
                for t,neighbors in touched_blocks.items():
                    if t>=split:assert inc<=2*h-u[t]-len(neighbors)
                ub=2*h*(h*h-1)//3+max(
                    2*bottom*(2*h-b-d)+2*(top-b)*b*d-2*b*(b*b-1)//3
                    for b in range(min(h,top)+1) for d in range(h-b+1))
                assert w<=ub
            assert w<=4*sum(sorted((j-i for i,j in ix),reverse=True)[:len(pairs)])
            tested+=1
    return tested

def independent(record):
    sx=lambda m:sum((2*i-m-1)**2 for i in range(1,m+1))
    X=[2,5,20,30,46,42,22,4,4]
    Y=[2,3,3,17,20,19,15,12,6,1,0,0,81]
    n=record['n']
    v=D(sx(n))/4
    x=D(sum(sx(i) for i in X))/4
    y=v-D(sum(sx(i) for i in Y))/4
    r=D(str(record['upper_rho']))
    if record['orthogonal']:
        w=y-r*((v-x)*y).sqrt()-((1-r*r)*x*y).sqrt()
    else:w=y-r*(v*y).sqrt()-(x*y).sqrt()
    assert abs(float(w)-record['weight_min'])<1.e-7
    def limit(h):
        budget=sum(max(z*(b-z) for z in range(b+1)) for b in Y[:-1])
        return max(D(sx(h)-sx(j)+(h-1)*budget+j*(81-j)*(h-j))/2
                   for j in range(min(h,81)+1))
    h=record['spread_min']
    assert all(limit(j)<w for j in range(1,h))
    assert limit(h)>=w
    def all_d(j):
        return max(D(sx(j)-sx(b)+100*(2*j-b-d)+(81-b)*b*d)/2
                   for b in range(min(81,j)+1) for d in range(j-b+1))
    hh=record['locality_min']
    assert all_d(hh-1)<w<=all_d(hh)
    d=record['discordant_pairs_min']
    # Untied rank distance i occurs n-i times, independently of data.
    vals=[i for i in range(n-1,0,-1) for _ in range(n-i)]
    assert sum(vals[:d-1])<w<=sum(vals[:d])
    totals=sorted([(i*(i-1)+(n-i)*(n-i+1))//2 for i in range(1,n+1)],reverse=True)
    l=record['at_least_to_omit']
    assert sum(totals[:l-1])<w<=sum(totals[:l])

def cross():
    for n in (173,174,175):
        for r in (.285,.29,.29335,.295):
            e=n-3
            z,t=(acos(r),pi/2) if e%2==0 else (1-r,1)
            for j in range(e%2+2,e+1,2):
                z=((j-1)*z-r*sin(acos(r))**(j-1))/j
                t=t*(j-1)/j
            assert abs(z/t-cap_bounds.p_t(n,r))<1e-13
    for n in range(2,10):
        for k in range(1,n):
            y=[2*i-n-1 for i in range(1,n+1)]
            y[n-k:]=[n-k]*k
            z=[0]*(n-k)+[2*i-k-1 for i in range(1,k+1)]
            weights=sorted(4*u+50*v for u,v in zip(y,z))
            scores=[]
            for t in product([0,1],repeat=n-1):
                a=[0]
                for step in t:a.append(a[-1]+step)
                x=rank2(a)
                loss=n*(n*n-1)//3-sum(u*u for u in x)
                scores.append(6*sum(u*v for u,v in zip(x,weights))+48*loss)
            assert max(scores)==cap_bounds.score1200(n,k)

def main(q):
    count=sum(small(n) for n in range(2,6))
    print('Exhaustive ordered partition checks:',count,flush=True)
    f=q['fricke']
    for group in ('primary','orthogonal','pair_loss','rounding','paired_sensitivity','precision_sensitivity'):
        for t in f[group]:independent(t)
    assert [row['spread_min'] for row in f['orthogonal']]==[92,93,94]
    assert [row['locality_min'] for row in f['orthogonal']]==[94,95,96]
    assert [row['discordant_pairs_min'] for row in f['orthogonal']]==[1358,1384,1410]
    assert f['inferred_ties']['minima']['spread_min']==108
    for t in f['opposite_examples']:
        assert .285<t['observed_rho']<.295 and 8.05e-5<t['p']<8.15e-5
    assert {t['uncapped_rho'] for t in f['opposite_examples']}=={1,-1}
    assert q['kunz_check']['common_offset']['residual_after_common_offset_degC_lower']>5.12
    assert [t['reversal_range_ties_allowed'] for t in q['kunz']['marker_and_whisker_bounds']]==[[5,14],[5,17],[1,20],[1,21],[0,23]]
    assert q['kunz']['no_color_attribution']['reversal_range_ties_allowed'][0]==0
    cross()
    print('PASS: independent rank, stress, t, tie, chart and count checks.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    main(json.loads(Path(sys.argv[1] if len(sys.argv)>1 else 'results.json').read_text()))

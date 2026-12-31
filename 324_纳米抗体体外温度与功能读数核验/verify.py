"""Independently check the proof tree and every integer dual inequality. Python 3.10+."""
import gzip, json, sys
from pathlib import Path
from itertools import accumulate, combinations, product
from math import comb, sqrt
from decimal import Decimal as D, getcontext, ROUND_CEILING
getcontext().prec=55
if not __debug__:raise SystemExit("Please run without -O.")
root=Path(__file__).resolve().parent
data=json.loads((root/'inputs.json').read_bytes())
x,y=map(data['survey'].get,('x','y'))
assert x==[2,5,20,30,46,42,22,4,4] and y==[2,3,3,17,20,19,15,12,6,1,0,0,81]
assert data['survey']['rho_upper_fraction']==[59,200]
def Q(n):return n*(n*n-1)//3

def check(obj):
    n,k,leaves=(obj[key] for key in ('n','k','leaves'))
    z=n-sum(y[:-1]) if k else 0
    xx=list(range(1-n,n,2))
    yy=[v if j<n-z else n-z for j,v in enumerate(xx)]
    assert sum(yy)==0 and sum(v*v for v in yy)==Q(n)-Q(z)
    scores={};excluded=0
    def walk(path=()):
        nonlocal excluded
        keys=[3,2,4,'my','mx',1,0]
        markers=dict(zip(keys,path))
        # Missing up to a chosen cut is fixed. Else take a safe outer interval.
        def limits(a,h):
            if h<0:return (0,0)
            q,M=(3,'mx') if a==x else (4,'my')
            lost=sum(a)-n
            low=markers[M] if M in markers and h>=q else 0
            high=markers[M] if M in markers and h<=q else lost
            full=sum(a[:h+1])
            return full-high,full-low
        cuts=[(g,markers[g]) for g in range(5) if g in markers]
        if any(a[1]>b[1] for a,b in zip(cuts,cuts[1:])):return
        boxes=[]
        for g,t in cuts:
            left=limits(x,g)[0];right=limits(x,g+1)[1]
            high=limits(y,t)[1];low=limits(y,t-2)[0]
            if max(left-high,low-right)>k:
                excluded+=1;return
            boxes.append((left,right,low,high))
        code='/'.join(map(str,path))
        if code in leaves:
            U,V=leaves[code]
            assert len(U)==len(V)==n and all(type(v)==int for v in U+V)
            for i,u in enumerate(U,1):
                lower=max([0]+[l for a,b,l,h in boxes if i>b])
                upper=min([n]+[h for a,b,l,h in boxes if i<=a])
                # Penalize an exception once, even when it violates several cuts.
                for j,v in enumerate(V,1):
                    assert u+v+xx[i-1]*yy[j-1]+(0 if lower<j<=upper else 50000)>=0
            score=sum(U)+sum(V)+k*50000
            assert score<0 and (200*score)**2 > 59**2*Q(n)*(Q(n)-Q(z))
            scores[code]=score
        else:
            assert len(path)<len(keys), ('unproved branch',path)
            field=keys[len(path)]
            if field in ('mx','my'):opts=range(sum(x if field=='mx' else y)-n+1)
            else:opts=[-1]+[i for i,m in enumerate(y) if m]
            for v in opts:walk((*path,v))
    walk()
    assert set(leaves)==set(scores)
    if k:
        assert k==5 and min(x[2:-2])-(sum(x)-n)>=18
        for r in range(k+1):assert (18-r+1)//2>k-r
    return dict(n=n,top_tied=bool(k),certificates=len(leaves),inequalities=len(leaves)*n*n,
                max_upper=max(scores.values()),threshold=-.295*sqrt(Q(n)*(Q(n)-Q(z))),
                disjoint_pairs_min=k+1)

def general(n):
    V=D(Q(n))/4; B=D(sum(map(Q,x)))/4; C=D(sum(map(Q,y)))/4
    r=D(59)/200
    assert B<V*(1-r*r)
    f=r*(V-B).sqrt()+((1-r*r)*B).sqrt()
    assert 2*(V-C).sqrt()>f
    W=V-C-(V-C).sqrt()*f
    m=int((2*W/n).to_integral_value(rounding=ROUND_CEILING))
    # Recheck W > n(m-1)/2 without a numerical square root.
    v,b,c=map(int,(4*V,4*B,4*C))
    a=(v-c)*59**2*(v-b);d=(v-c)*(200**2-59**2)*b
    t=(v-c-2*n*(m-1))*200
    assert t>0 and t*t>a+d and (t*t-a-d)**2>4*a*d
    return dict(n=n,weighted_lower=float(W),pairs_min=m,all_pairs=comb(n,2),percent=100*m/comb(n,2))

def crossed(n):
    # X is reordered inside each bin. Y is unchanged.
    V=D(Q(n))/4; B=D(sum(map(Q,x)))/4; C=D(sum(map(Q,y)))/4
    r=D(59)/200; t=1-2*B/V
    assert 1>=t>r
    a=r*t+((1-r*r)*(1-t*t)).sqrt()
    out=[]
    for d in (1,2):
        extra=max(sum(y[k] for k in range(i,j+1) if min(k-i,j-k)<d)-2
                  for i,j in combinations(range(len(y)),2) if y[i]*y[j]>0 and j-i>=d)
        adj=0 if d==1 else sum(l*h*(l+h)//2 for l,h in zip(y,y[1:]))
        W=V*(1-a)-2*C-adj
        b=int((2*W/(n+extra)).to_integral_value(rounding=ROUND_CEILING))
        # Compare against b-1 by squaring rationals.
        v,h,c=map(int,(4*V,4*B,4*C))
        z=200*(v-2*c-4*adj-2*(n+extra)*(b-1))-59*(v-2*h)
        assert z>0 and z*z>(200**2-59**2)*(v*v-(v-2*h)**2)
        out.append(dict(n=n,min_y_bin_gap=d,extra=extra,near=adj,weight=float(W),min_pairs=b))
    return out

def tiny():
    cases=0
    for n in range(2,6):
        pp=list(combinations(range(n),2))
        R=[]
        for k in range(1,n+1):
            for p in product(range(k),repeat=n):
                if len(set(p))!=k:continue
                r=[sum((i>j)-(i<j) for j in p) for i in p]
                R.append([r[i]-r[j] for i,j in pp])
        for a in R:
            for b in R:
                inv=[abs(j) for i,j in zip(a,b) if i*j<0]
                assert sum(inv)<=n*len(inv)
        cases+=len(R)**2
    return cases
if __name__=='__main__':
    records=json.loads(gzip.decompress((root/'certificates.json.gz').read_bytes()))
    assert len(records)==6 and {(r['n'],r['k']) for r in records}==set(product([173,174,175],[0,5]))
    results=dict(general=[general(n) for n in range(173,176)],gaps=[check(r) for r in records],
                 crossed=[crossed(n) for n in range(173,176)],tiny_cases=tiny())
    out=root/'bounds.json'
    if '--save' in sys.argv:out.write_text(json.dumps(results,indent=2)+'\n',encoding='utf8')
    else:assert results==json.loads(out.read_bytes())
    print('PASS',sum(r['certificates'] for r in results['gaps']),'certificates,',
          sum(r['inequalities'] for r in results['gaps']),'cell bounds,',results['tiny_cases'],'tiny cases')
    print(results['general'])

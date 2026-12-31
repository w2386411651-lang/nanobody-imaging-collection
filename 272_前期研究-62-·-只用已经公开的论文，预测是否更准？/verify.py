"""Independent error calculation by pairwise differences with no fitted coefficients saved."""
from common import read,MAIN,ALL,PLUS,save
from math import fsum,sqrt
import csv,hashlib
from pathlib import Path
from itertools import combinations,permutations
from functools import lru_cache

def close(x,y,eps=1.0e-8):
    assert abs(float(x)-float(y))<eps,(x,y)
@lru_cache(None)
def train(t):
    x=[float(p.x)for p in t];y=[float(p.y)for p in t]
    n=len(x);pairs=list(combinations(range(n),2))
    b=fsum((x[i]-x[j])*(y[i]-y[j])for i,j in pairs)/fsum((x[i]-x[j])**2 for i,j in pairs)
    return min(x),max(x),fsum(x)/n,fsum(y)/n,b
def errors(T,p):
    l,u,x,y,b=train(tuple(sorted(T,key=lambda q:q.first)))
    e=float(p.y)-y;h=b*(float(p.x)-x)
    return e,e-h, l<=float(p.x)<=u
def direct(z,gate=False):
    n=len(z);s=0
    for i in range(5,n):
        a,b,u=errors(z[:i],z[i])
        if not gate or u:s+=b*b-a*a
    return s/(n-5)
def test():
    assert len(MAIN)==15 and sum(p.n for p in MAIN)==88
    assert len(set(t.first for t in MAIN))==15
    for j,p in enumerate(MAIN[5:],5):
        r=read('chronology')[j-5]
        assert r['id']==p.id
        a,b,u=errors(MAIN[:j],p)
        close(a,r['error0']);close(b,r['error1']);close(b*b-a*a,r['delta'])
        assert int(u)==int(r['inside'])
        tot=[]
        for T in combinations(MAIN[:j]+MAIN[j+1:],j):
            a,b,u=errors(T,p)
            tot.append((a*a,b*b,b*b-a*a,(b*b-a*a)if u else 0))
        row=read('matched')[j-5]
        assert len(tot)==int(row['subsets'])
        for m,w in enumerate(('mse0','mse1','line','gate')):
            close(fsum(v[m]for v in tot)/len(tot),row[w])
    for r in read('orders'):
        fixed=r['pool']=='fixed';gate=r['rule']=='gate'
        for key in ['argmin','argmax','example']:
            if not r[key]:continue
            v=(MAIN[:5]if fixed else [])+[MAIN[int(i)-1]for i in r[key].split()]
            assert set(v)==set(MAIN) and len(v)==15
            close(direct(v,gate),r[dict(argmin='low',argmax='high',example='alternative')[key]])
            if key=='example':
                assert sum(a.first>b.first for a,b in combinations(v,2))==int(r['inversions'])
        close(direct(MAIN,gate),r['actual'])
    for r in read('calendar'):
        v=[MAIN[int(i)-1]for i in r['order'].split()]
        assert [p.year for p in v]==[p.year for p in MAIN]
        close(direct(v),r['line']);close(direct(v,True),r['gate'])
    for r in read('external'):
        p=ALL[r['id']]
        T=MAIN if r['test']=='fixed15' else [v for v in MAIN+PLUS if v.first<p.first]
        a,b,u=errors(T,p)
        close(a*a-b*b,-float(r['delta']));close(abs(a)-abs(b),r['gain'])
    # Fit the four boundary witnesses again from their dates, independent
    # of the Bernstein expansion. Opposite signs must survive rounding.
    from dataclasses import replace
    for r in read('phase'):
        for t,before in [('lo',True),('hi',False)]:
            v=MAIN[:5]+[MAIN[int(i)-1]for i in r['witness'].split()]
            v=[replace(p,x=447/7,y=(70+5*float(r[t]))/7) if p.id=='P10' else replace(p,y=float(r['v'])) if p.id=='P15'else p for p in v]
            score=direct(v)
            assert (score>0 if before else score<0)
    # Small all-order independent check of the DP moments and extrema.
    from paths import edges,dp
    G,_=edges(MAIN[:8],5)
    for k in (0,1):
        d=dp(G,8,5,False,k)
        a=[direct(t,k)for t in permutations(MAIN[:8])]
        m=fsum(a)/len(a)
        for u,v in zip((min(a),max(a),m,sqrt(fsum((s-m)**2 for s in a)/len(a))),('low','high','avg','sd')):
            close(u,d[v])
    # Recompute common-nine comparisons by explicit fold construction for
    # every one-paper swap and each of 10 possible exchange times.
    for r in read('swaps'):
        i=int(r['early'])-1;j=int(r['later'])-1
        for a in range(5,15):
            v=list(range(5,15));v.remove(j);v.insert(a-5,j);v=list(range(5))+v
            w=[j if k==i else i if k==j else k for k in v]
            def single(seq):
                t=[MAIN[k]for k in seq];q=[]
                for h in range(5,15):
                    b,y,_=errors(t[:h],t[h]);q.append(y*y-b*b)
                return fsum(q)/10,fsum(z for h,z in enumerate(q,5)if h!=a)/9
            _,old=single(v);newten,new=single(w)
            for name,x in [('new10',newten),('new9',new),('old9',old),('gap9',new-old)]:
                assert float(r[name+'_lo'])-1e-8<=x<=float(r[name+'_hi'])+1e-8
            if a==5:close(old,new)
    z=read('founders')
    assert all(int(v['sets'])==sum(int(v[j])for j in ['always_worse','always_better','mixed'])for v in z)
    assert all(float(r['minimum'])>0 for r in read('separate'))
    for line in Path('source/frozen.md').read_text(encoding='utf8').splitlines():
        if line.startswith('    '):
            key,name=line.strip().split('  ',1)
            assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==key,name
    print('PASS: 14913 matched sets, 48 annual orders, all 8! reference orders, 500 swap checks, 4 boundary witnesses and file hashes.')
if __name__=='__main__':test()

"""Independent check of grid.py. Run from the study's root directory.
No individual triplicates are read, printed or written by this script.
"""
from csv import DictReader
from fractions import Fraction as F
from math import isqrt, ceil, floor, prod
from bisect import bisect_left
from collections import Counter
from pathlib import Path

def read(name):
    return list(DictReader(Path(name+'.csv').read_text(encoding='utf-8-sig').splitlines()))

EPS = F(1,10**12)
def values(m,s,N,ddof):
    # Enumerate the sum and raw sum of squares, then enumerate each possible middle order statistic.
    for z in range(ceil((m-EPS)*3*N), floor((m+EPS)*3*N)+1):
        base=F(z*z,3)
        def rss(v):
            return base+(3-ddof)*N*N*v*v
        for q in range(ceil(rss(max(s-EPS,0))), floor(rss(s+EPS))+1):
            # For a <= b <= c, 3q-z^2 >= 2(3b-z)^2 since c-a >= |3b-z|.
            h=isqrt((3*q-z*z)//2)
            for b in range((z-h+2)//3,(z+h)//3+1):
                d=2*(q-b*b)-(z-b)**2
                k=isqrt(d)
                if k*k!=d or (z-b-k)%2:continue
                a=(z-b-k)//2
                c=z-a-b
                assert a<=b<=c and a*a+b*b+c*c==q
                yield (a,b,c)

def solve(g):
    edges={};fixed=sure=adj=0
    for i,high in enumerate(g):
        for j,low in enumerate(g[:i]):
            W={(u,v):sum(bisect_left(y,t) for t in x)
               for u,x in enumerate(high) for v,y in enumerate(low)}
            fixed+=len(set(W.values()))==1
            if min(W.values())>=5:
                sure+=1
                adj+=i-j==1
            elif max(W.values())>=5:
                edges[i,j]={key for key,w in W.items() if w>=5}
    # Sweep in order of increasing mean, retaining only choices needed for a later comparison.
    states=Counter({((),sure,adj):1})
    prev=[]
    for i,options in enumerate(g):
        nxt=sorted({k for j,k in edges if k<=i<j})
        new=Counter()
        for (labels,s,t),mult in states.items():
            x=dict(zip(prev,labels))
            for u in range(len(options)):
                x[i]=u
                wins=[k for k in prev if (u,x[k]) in edges.get((i,k),())]
                new[tuple(x[k] for k in nxt),s+len(wins),t+int(i-1 in wins)]+=mult
        states,prev=new,nxt
    total=prod(map(len,g))
    assert sum(states.values())==total and not prev
    support={(s,t) for _,s,t in states}
    a,b=zip(*support)
    return (total,fixed,sure,adj,min(a),min(b),max(a),max(b),int((min(a),min(b)) in support),len(support)),support

def main():
    rows=read('source/published')
    L=read('lattice'); A=read('attainable')
    for N in (1000,10000,100000):
        joint={0:{(0,0)},1:{(0,0)}}
        for p in ('DC','DE','DD','DF'):
            data=sorted((F(r['mean']),F(r['sd'])) for r in rows if r['id'].startswith(p+'_'))
            assert len(data)==len(set(m for m,s in data))==20
            for ddof in (0,1):
                g=[list(values(m,s,N,ddof)) for m,s in data]
                print(N,p,'population' if ddof==0 else 'sample',sum(map(bool,g)),'unique',sum(len(k)==1 for k in g),'max',max(map(len,g)))
                if p not in ('DC','DE') or N==1000 or ddof==0: continue
                for nonneg in (0,1):
                    def keep(r):
                        return r['panel']==p and int(r['denominator'])==N and int(r['nonnegative'])==nonneg
                    lg=[[v for v in k if v[0]>=0 or not nonneg] for k in g]
                    summary,support=solve(lg)
                    ref,=[tuple(map(int,list(r.values())[3:])) for r in L if keep(r)]
                    assert summary==ref
                    assert support=={(int(r['all']),int(r['adjacent'])) for r in A if keep(r)}
                    print(p,N,nonneg,summary)
                    joint[nonneg]={(x+u,y+v) for x,y in joint[nonneg] for u,v in support}
        if N>1000:
            for n,s in joint.items():
                border=sorted((x,y) for x,y in s if not any(a<=x and b<=y and (a,b)!=(x,y) for a,b in s))
                print('combined frontier',N,n,border)
if __name__=='__main__': main()


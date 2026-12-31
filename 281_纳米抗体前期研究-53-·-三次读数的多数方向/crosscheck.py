"""Separate high-precision cross-check using direct comparisons and variable elimination."""
from functools import lru_cache
from decimal import Decimal as D, getcontext
from itertools import product, combinations
from pathlib import Path
import csv

def read(f):
    return list(csv.DictReader(Path(f+'.csv').read_text(encoding='utf8').splitlines()))

def eliminate(tables,n):
    answer=0
    while tables:
        pool=set(k for edge,_ in tables for k in edge)
        links={k:sorted(set(j for row,_ in tables if k in row for j in row if k!=j))for k in pool}
        i=min(pool,key=lambda k:(len(links[k]),k))
        cols=links[i]
        local=[(tuple(([i]+cols).index(j)for j in e),t)for e,t in tables if i in e]
        new={}
        for y in product(range(n),repeat=len(cols)):
            best=-1
            for a in range(n):
                x=(a,)+y
                best=max(best,sum(table[tuple(x[j] for j in ind)]for ind,table in local))
            new[y]=best
        tables=[(e,t)for e,t in tables if i not in e]
        if cols:tables.append((tuple(cols),new))
        else:answer+=new[()]
    return answer

def run():
    getcontext().prec=65
    pad=D('1e-44')
    src=read('source/published')
    cert=read('joint')
    for p in ('DC','DE'):
        data=sorted((D(r['mean']),D(r['sd']))for r in src if r['id'].startswith(p))
        G=range(len(data))
        @lru_cache(None)
        def triple(i,t):
            # Half of the extreme-to-extreme span follows from sum of squared deviations.
            u,s=data[i]
            z=s*t/D(3).sqrt()
            h=(s*s-D('0.75')*z*z).sqrt()
            return u-z/2-h,u+z,u-z/2+h
        def possible(g,i,j):
            # Optimistic for ties. Bound the number of strict wins among all nine, directly.
            a,b=g[i],g[j]
            return int(sum(x[0]>y[1]+pad for x in a for y in b)<5)
        def test(i,lo,hi,j,bottom,top,depth):
            # Split only inconclusive cells. We need an upper bound, so undecided
            # cells at the depth limit remain included.
            ix=list(zip(triple(i,lo),triple(i,hi)))
            jx=list(zip(triple(j,bottom),triple(j,top)))
            if sum(min(x)>max(y)+pad for x in ix for y in jx)>=5:return 0
            if depth==0 or sum(x[0]>y[0]+pad for x in ix for y in jx)<5:return 1
            c=(lo+hi)/2;d=(bottom+top)/2
            return int(any(test(i,a,b,j,m,v,depth-1) for a,b in [(lo,c),(c,hi)]
                           for m,v in [(bottom,d),(d,top)]))
        for kind,n in [('all',12),('adjacent',12)]:
            pairs=[(i,j) for i in G for j in range(i) if kind=='all'or i==j+1]
            # Closed interval relaxation. Even edges already certified by a single-pair
            # formula are generated anew. Filter using the direct 9 comparisons.
            t=[D(2)*k/n-1 for k in range(n+1)]
            slices=[]
            for j in range(n):
                end={}
                for i in G:
                    v,w=triple(i,t[j]),triple(i,t[j+1])
                    end[i]=[(min(a,b),max(a,b))for a,b in zip(v,w)]
                slices.append(end)
            tables=[]
            for i,j in pairs:
                a={(l,h):possible({i:slices[l][i],j:slices[h][j]},i,j)
                    for l,h in product(range(n),repeat=2)}
                if not any(a.values()):continue
                a={key:test(i,t[l],t[l+1],j,t[h],t[h+1],10) if a[key] else 0
                   for key in a for l,h in [key]}
                if any(a.values()):tables.append(((i,j),a))
            budget=eliminate(tables,n)
            vals={int(r['rank'])-1:triple(int(r['rank'])-1,2*D(r['index'])/D(r['n'])-1)
                  for r in read('joint_witness')if r['panel']==p and r['scope']==kind}
            for i in G:
                x=vals[i];mean=sum(x)/3
                assert abs(mean-data[i][0])<pad and abs(sum((y-mean)**2 for y in x)/2-data[i][1]**2)<pad
                assert min(x)>0
            losses=sum(sum(x+pad<y for x in vals[i]for y in vals[j])>=5 for i,j in pairs)
            ref=next(t for t in cert if t['scope']==kind and t['panel']==p and t['eps']=='0')
            print(p,kind,'all-pair relaxed max',budget,'constructed',losses)
            assert budget==losses==int(ref['max_failed'])
if __name__=='__main__':run()

"""Exploratory compatibility of rounded moment summaries with a decimal lattice.
No individual reconstructions are exported. Integer arithmetic after interval filtering.
"""
from summarize import inp,put,Q
from math import isqrt,ceil,floor
from functools import lru_cache
from collections import Counter
EPS=Q(1,10**12)
def integers(z,w):
    return range(ceil(z),floor(w)+1)
@lru_cache(None)
def compatible(m,s,N,pop,e=EPS):
    # ii,ii+x,ii+x+y. Target is x*x+x*y+y*y.
    sums=integers(3*N*(m-e),3*N*(m+e))
    c=Q(9,2) if pop else 3
    targets=integers(c*N*N*max(0,s-e)**2,c*N*N*(s+e)**2)
    out=[]
    if not sums or not targets:return ()
    for target in targets:
        for x in range(isqrt(target)+1):
            d=4*target-3*x*x
            h=isqrt(d)
            if h*h!=d or (h-x)%2:continue
            y=(h-x)//2
            for z in sums:
                if (z-2*x-y)%3:continue
                i=(z-2*x-y)//3
                out.append((i,i+x,i+x+y))
    return tuple(sorted(set(out)))
def summaries(p):
    return sorted((Q(t['mean']),Q(t['sd']))for t in inp('source/published')if t['id'].startswith(p+'_'))
def grid(p,N,pop,nonneg=False,e=EPS):
    return [tuple(v for v in compatible(m,s,N,pop,e)if not nonneg or v[0]>=0)for m,s in summaries(p)]
def main():
    rows=[]
    for p in ('DC','DE','DD','DF'):
        for N in [1000,10000,100000]:
            for pop in [False,True]:
                g=grid(p,N,pop)
                if N==10000:
                    assert g==grid(p,N,pop,e=Q(1,10**10))
                f=[len(c)for c in g]
                v=[sum(x[0]>=0 for x in c)for c in g]
                row=[p,N,int(pop),sum(a>0 for a in f),f.count(1),max(f),sum(a>0 for a in v),v.count(1)]
                print(*row)
                rows.append(row)
    put('grid','panel denominator pop compatible unique max_possibilities nonnegative unique_nonnegative',rows)
def parity(n):
    assert n>0
    c=0
    while n%2==0:
        n//=2;c+=1
    return c%2

def lattice_checks():
    # Compute all jointly possible counts, using components of the ambiguous graph only.
    from math import prod
    from itertools import product
    results=[];points=[];check=[]
    for N in (10000,100000):
        for p in ('DC','DE','DD','DF'):
            cases=Counter()
            for m,s in summaries(p):
                ts=list(integers(Q(9,2)*N**2*(s-EPS)**2,Q(9,2)*N**2*(s+EPS)**2))
                assert len(ts)<=1 and all(parity(t)==1 for t in ts)
                cases[len(ts)]+=1
            check.append((N,p,cases[0],cases[1]))
        for p in ('DC','DE'):
            for pos in (False,True):
                g=grid(p,N,False,pos)
                assert all(g)
                if N==100000:
                    assert g==[tuple(tuple(10*x for x in u)for u in row)for row in grid(p,10000,False,pos)]
                certain=adj=fixed=0
                uncertain={}
                for i,L in enumerate(g):
                    for j,R in enumerate(g[:i]):
                        w=[[sum(a>b for a in x for b in y)for y in R]for x in L]
                        scores=set(sum(w,[]))
                        fixed+=int(len(scores)==1)
                        if min(scores)>=5:
                            certain+=1;adj+=int(i==j+1)
                        else:
                            assert max(scores)>=5
                            uncertain[i,j]=w
                parents=list(range(20))
                def find(i):
                    while parents[i]!=i:i=parents[i]
                    return i
                for i,j in uncertain:parents[find(j)]=find(i)
                joint={(certain,adj)}
                for h in set(find(v)for v in range(20)):
                    comp=[v for v in range(20)if find(v)==h]
                    if len(comp)<2:continue
                    sub=set()
                    for vals in product(*(range(len(g[v]))for v in comp)):
                        x=dict(zip(comp,vals))
                        hits=[i-j for (i,j),w in uncertain.items()if i in x and w[x[i]][x[j]]>=5]
                        sub.add((len(hits),hits.count(1)))
                    joint={(a+c,b+d)for a,b in joint for c,d in sub}
                lo=min(a for a,b in joint);lowadj=min(b for a,b in joint)
                hi=max(a for a,b in joint);hiadj=max(b for a,b in joint)
                row=(p,N,int(pos),prod(map(len,g)),fixed,certain,adj,lo,lowadj,hi,hiadj,int((lo,lowadj)in joint),len(joint))
                print(*row)
                results.append(row)
                points.extend((p,N,int(pos),*v)for v in sorted(joint))
    put('lattice','panel denominator nonnegative combinations fixed individually adjacent min_all min_adj max_all max_adj simultaneous_min attainable_points',results)
    put('attainable','panel denominator nonnegative all adjacent',points)
    put('parity','denominator panel no_integer odd_power_of_two',check)
if __name__=='__main__':main();lattice_checks()

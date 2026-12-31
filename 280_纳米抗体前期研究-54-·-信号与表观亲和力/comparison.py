"""Point comparisons, conditional inversion/descents reference, and deletion counts."""
from study import *
from itertools import permutations,groupby
from functools import lru_cache

def decimal_half(x):
    return Q(1,2*10**len(x.partition('.')[2]))
def external(assay,method):
    t=[]
    for z in get('source/signal'):
        k,l=z['standard'],z['footnote']
        if method=='standard':v=k
        elif method=='standard_only':v=k if not l else ''
        elif method=='footnote':v=l
        elif method=='merged':v=k or l
        elif method=='merged_alt':v=l or k
        elif method=='matched_primary':v=k if z['signal2']!='nd'else ''
        elif method=='matched_merged':v=(k or l)if z['signal2']!='nd'else ''
        elif method=='two_signals':v=z['signal2'] if z['signal2']!='nd'else ''
        x=z[assay]
        if not v or x=='nd':continue
        t.append((Q(x),Q(v)if method=='two_signals'else -Q(v),decimal_half(x),decimal_half(v)))
    return t
def panels():
    for ident,p,allow in [('I','I',False),('II','II',False),('II_approx','II',True)]:
        for bg in [False,True]:
            a=[(signal(r,bg),-r['kd'],Q(0),r['kd_round'])for r in quantitative(p,allow)]
            yield ident+('_sub' if bg else ''),a
    for ax in ['signal1','signal2']:
        for m in ['standard','standard_only','footnote','merged','merged_alt']+(['matched_primary','matched_merged','two_signals']if ax=='signal1'else []):
            yield ax+'_'+m,external(ax,m)

def extensions(values):
    blocks=[list(j for k,j in g) for k,g in groupby(sorted((v,i)for i,v in enumerate(values)),key=lambda z:z[0])]
    return [tuple(i for b in t for i in b) for t in product(*(permutations(z)for z in blocks))]

def disord(t):
    return sum(i>j for i,j in combinations(t,2)),sum(i>j for i,j in zip(t,t[1:]))
def possibilities(g):
    A,B=(extensions([z[i]for z in g])for i in (0,1))
    out=Counter()
    for a,b in product(A,B):
        pos={v:i for i,v in enumerate(b)}
        t=[pos[v]for v in a]
        out[disord(t)]+=1
    return out

@lru_cache(None)
def counts(n,D):
    # e_i is the number of earlier entries exceeding the i-th entry, 0 <= e_i < i.
    # Ascents in e correspond to descents of the original permutation.
    f={(0,0,0):1}
    for i in range(2,n+1):
        r=Counter()
        for (s,t,v),m in f.items():
            for j in range(min(i,D-s+1)):
                r[s+j,t+int(j>v),j]+=m
        f=r
    z=Counter()
    for (s,t,v),m in f.items():z[s,t]+=m
    return z

def edges(g,width=0):
    # Only strict, forced reversals under closed intervals, including endpoints for ties.
    e=[]
    for i,j in combinations(range(len(g)),2):
        x,y,a,b=g[i];u,v,c,d=g[j]
        if (x-u)*(y-v)<0 and abs(x-u)>width*(a+c) and abs(y-v)>width*(b+d):e.append((i,j))
    return e
def cover(E):
    @lru_cache(None)
    def search(e):
        if not e:return 0
        deg=Counter(k for t in e for k in t)
        i,j=max(e,key=lambda x:deg[x[0]]+deg[x[1]])
        return 1+min(search(tuple(x for x in e if k not in x)) for k in (i,j))
    return search(tuple(E))
def run():
    report=[];detail=[];memo={}
    for p,g in panels():
        n=len(g)
        if n<2:continue
        s=score(sign((x-u)*(y-v))for (x,y,_,__),(u,v,_,__)in combinations(g,2))
        P=possibilities(g)
        memo[n]=max(memo.get(n,0),max(x for x,y in P))
        report.append([p,n,*s,cover(edges(g)),len(edges(g,1)),cover(edges(g,1)),min(x for x,y in P),max(x for x,y in P),min(y for x,y in P),max(y for x,y in P)])
    put('signal_summary','set groups pairs agree reverse tied fraction remove opposed_round remove_round inv_min inv_max adjacent_inv_min adjacent_inv_max',report)
    for p,g in panels():
        n=len(g)
        if n<2:continue
        z=counts(n,memo[n])
        for (d,b),weight in sorted(possibilities(g).items()):
            m=sum(v for (i,j),v in z.items() if i==d)
            ge=sum(v for (i,j),v in z.items() if i==d and j>=b)
            avg=Q(sum(j*v for (i,j),v in z.items()if i==d),m)
            detail.append((p,n,d,b,weight,m,ge,avg,round(ge/m,8)))
    put('conditional','set groups inversions adjacent_inversions tie_orders total_orders orders_as_many expected tail_share',detail)
if __name__=='__main__':run()

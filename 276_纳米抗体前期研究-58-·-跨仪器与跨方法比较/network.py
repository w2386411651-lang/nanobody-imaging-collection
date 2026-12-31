"""Exact simultaneous multiplicative calibration and maximum feasible row coverage."""
from fractions import Fraction as F
from itertools import permutations,combinations
from functools import lru_cache
from math import prod
from collections import defaultdict
@lru_cache(None)
def circuits(cols):
    return tuple(tuple(zip(o,o[1:]+o[:1])) for j in range(2,len(cols)+1)for u in combinations(cols,j)for p in permutations(u[1:])for o in [(u[0],)+p])
def network(rows,mode='possible'):
    # Each directed edge bounds c_j/c_i from below by edge(i,j) / tolerance.
    # possible: choose one value in each cell interval. guaranteed: fixed calibration for every choice.
    assert mode in ('possible','guaranteed')
    m=int(mode=='guaranteed')
    return {r:{(i,j):row[i][m]/row[j][1-m] for i,j in permutations(row,2)if row[j][1-m]>0} for r,row in rows.items()
        if len(row)>1 and (not m or min(v[0]for v in row.values())>0)}
def top(net):
    w={}
    for r,row in net.items():
        for k,v in row.items():
            if k not in w or v>w[k][0]:w[k]=(v,r)
    return w
def cols(net):return tuple(sorted({a for row in net.values()for a,b in row}))
def radius(net):
    w=top(net);best=F(1);m=1;witness=[]
    for cy in circuits(cols(net)):
        if not all(t in w for t in cy):continue
        p=prod(w[t][0]for t in cy)
        if p**m>best**len(cy):
            best=p;m=len(cy);witness=[''.join(k)+'@'+w[k][1]for k in cy]
    return float(best)**(1/m),best,m,'|'.join(witness)
def scales(net,k):
    w=top(net);v={c:F(1)for c in cols(net)}
    for _ in range(len(v)-1):
        for (i,j),(t,r) in w.items():v[j]=max(v[j],v[i]*t/k)
    assert all(v[j]*k>=v[i]*t for (i,j),(t,r) in w.items())
    return {j:t/v[min(v)]for j,t in v.items()}
def fits(row,c,k):
    return all(c[i]*v<=k*c[j]for (i,j),v in row.items())
def maximum(net,k):
    # Maximal cliques of the graph of pairwise-compatible instruments.
    # Within each clique, branch only on rows attaining a violated cycle.
    names=tuple(sorted(net))
    cs=cols(net);arcs=tuple(permutations(cs,2));idx={t:i for i,t in enumerate(arcs)}
    cycs=[tuple(idx[x]for x in cy)for cy in circuits(cs)]
    den=tuple(k**d for d in range(len(cs)+1))
    values=[[net[name].get(t,F(0)) for t in arcs]for name in names]
    def bits(a):
        while a:
            b=a&-a;yield b.bit_length()-1;a-=b
    def violation(indices):
        mx=[max((values[i][e],i)for i in indices)for e in range(len(arcs))]
        for cy in cycs:
            if prod(mx[e][0]for e in cy)>den[len(cy)]:
                return sorted(set(mx[e][1]for e in cy))
        return []
    adj=[0]*len(names)
    for i,j in combinations(range(len(names)),2):
        if not violation((i,j)):
            adj[i]|=1<<j;adj[j]|=1<<i
    best=0;seen=set()
    def cut(mask):
        nonlocal best
        if mask.bit_count()<=best.bit_count()or mask in seen:return
        seen.add(mask)
        bad=violation(tuple(bits(mask)))
        if not bad:best=mask
        else:
            for j in bad:cut(mask^(1<<j))
    def expand(R,P,X):
        if (R|P).bit_count()<=best.bit_count():return
        if not P:
            if not X:cut(R)
            return
        pivot=max(bits(P|X),key=lambda i:(P&adj[i]).bit_count())
        for i in bits(P&~adj[pivot]):
            flag=1<<i
            expand(R|flag,P&adj[i],X&adj[i])
            P^=flag;X|=flag
            if (R|P).bit_count()<=best.bit_count():return
    if net:expand(0,(1<<len(names))-1,0)
    subset={names[i]:net[names[i]]for i in bits(best)}
    c=scales(subset,k)
    assert all(fits(row,c,k)for row in subset.values())
    return subset,c

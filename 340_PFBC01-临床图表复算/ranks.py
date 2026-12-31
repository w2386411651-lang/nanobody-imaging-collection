"""Finite subset comparisons of two rank scores. All records stay in memory."""
from itertools import combinations, product
from collections import Counter
from math import comb
from fractions import Fraction as Q
from statistics import correlation
from functools import lru_cache

def require(b,why):
    if not b:raise ValueError(why)

def ranks(x):
    f=Counter(x)
    v={}
    i=0
    for y,k in sorted(f.items()):
        v[y]=2*i+k+1
        i+=k
    return [v[t] for t in x]

def cor(data):
    x,y=zip(*data)
    return [round(correlation(x,y),8),round(correlation(ranks(x),ranks(y)),8)]

def score(data):
    # x = image, y = marrow. No image ties among unequal reference values.
    z=[(a-c)*(b-d) for (a,b),(c,d) in combinations(data,2) if b!=d]
    require(all(z),'Unexpected image tie')
    return sum(v>0 for v in z),len(z)

def same_count(a,b):
    """
    All possible selections with the full second sample's reference histogram.
    Leave one arbitrary pair out within each feasible same-reference stratum.
    """
    counts=Counter(x[1] for x in b)
    choices=[list(combinations([z for z in a if z[1]==v],n)) for v,n in counts.items()]
    u,t=score(b)
    def terms(z):
        return [sum((x-i)*(y-j)>0 for i,j in z) for x,y in z]
    vf=terms(b)
    opts={p:[i for i,z in enumerate(b) if z[1]==p] for p in counts}
    s=[];spearman=[];pearson=[];gap=[];gains=[]
    for groups in product(*choices):
        x=sum(groups,())
        r=terms(x)
        v=sum(r)//2
        s.append(v)
        p,q=cor(x)
        spearman.append(q);pearson.append(p)
        for i,(_,z) in enumerate(x):
            den=t-(len(b)-counts[z])
            for j in opts[z]:
                new=v-u-r[i]+vf[j]
                gap.append(new)
                gains.append(Q(new,den))
    def rg(v):return [min(v),max(v)]
    require(s,'Reference nesting')
    return dict(selections=len(s),pairs=t,PFBC01=rg(s),FDG=u,
                pearson=rg(pearson),spearman=rg(spearman),
                leave_one_count=len(gap),leave_one_gap=rg(gap),leave_one_rate=list(map(str,rg(gains))))

def extreme(data,keep,win):
    """Maximise the concordance rate (or discordance when win=False).
    To disprove an incumbent u/t, a subset of size k must retain
    more than u*C(k,2) weight, with t for a win and u for a tie in y.
    All weights are nonnegative. Search removed vertices, pruning only
    when a lower bound on incident weight proves the target impossible.
    """
    n=len(data)
    u,t=score(data)
    if not win:u=t-u
    edges=[[int((x-i)*(y-j)*(1 if win else -1)>0) for i,j in data] for x,y in data]
    ties=[[int(y==j and r!=s) for s,(_,j) in enumerate(data)]for r,(_,y) in enumerate(data)]
    def cost(b):
        return [[x*t+y*u for x,y in zip(f,g)]for f,g in zip(edges,ties)]
    # Greedy initial feasible selection.
    active=list(range(n))
    while len(active)>keep:
        W=cost(None)
        i=min(active,key=lambda i:sum(W[i][j] for j in active))
        u-=sum(edges[i][j] for j in active)
        t-=len(active)-1-sum(ties[i][j] for j in active)
        active.remove(i)
    require(t>0,'Undefined rank rate')
    total_nodes=0
    while True:
        W=cost(None)
        degrees=[sum(row) for row in W]
        ids=sorted(range(n),key=degrees.__getitem__)
        slack=sum(degrees)//2-u*comb(keep,2)
        def visit(available,d,degs,budget,path):
            nonlocal total_nodes
            total_nodes+=1
            if budget<=0:return None
            if d==0:return path
            if len(available)<d:return None
            best=sum(sorted(degs[i] for i in available)[:d])
            if max(best-comb(d,2)*t,(best+1)//2)>=budget:return None
            for r,i in enumerate(available[:len(available)-d+1]):
                if degs[i]>=budget:continue
                nxt=available[r+1:]
                left=degs.copy()
                for j in nxt:left[j]-=W[i][j]
                found=visit(nxt,d-1,left,budget-degs[i],path+[i])
                if found is not None:return found
        res=visit(ids,n-keep,degrees,slack,[])
        if res is None:break
        x,y=score([z for i,z in enumerate(data) if i not in res])
        if not win:x=y-x
        require(x*t>u*y,'Monotone proof search')
        u,t=x,y
    return [u if win else t-u,t,total_nodes]

def envelope(a,b):
    report=[]
    for n in range(len(b),30,-1):
        x=extreme(a,n,False)
        y=extreme(b,n,True)
        margin=Q(*x[:2])-Q(*y[:2])
        report.append(dict(n=n,p_min=x[:2],f_max=y[:2],gap=str(margin),search_nodes=[x[2],y[2]]))
        if margin<=0:break
    return report

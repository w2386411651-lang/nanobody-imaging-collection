"""Independent test of Figure 6E concordance bounds (JCI207391).
Usage: python -B rank_check.py path/to/pfbc.xlsx
Needs openpyxl. Aggregate results only. No row links.
"""
from collections import Counter
import openpyxl as xl
from itertools import combinations,product
from fractions import Fraction as F
from math import comb
from hashlib import sha256
from statistics import correlation
from pathlib import Path
import sys,json

def check(ok):
    if not ok:raise ValueError('Independent concordance check failed')

def source(path):
    check(sha256(Path(path).read_bytes()).hexdigest()=='6194b05736ed650c38d328629bf7e665cb302cb7e2d2429996c08844b51d48c1')
    book=xl.load_workbook(path,read_only=True,data_only=False)
    rows=list(book['Fig. 6E'].rows)
    book.close()
    check(tuple(c.value for c in rows[0])==('Overall burden','PET','BM % plasma cells'))
    check(len(rows)==86)
    check(all((x.data_type,r.data_type,y.data_type)==('n','s','n') and x.number_format==y.number_format=='General' for x,r,y in rows[1:]))
    p,f=[sorted((F(str(x.value)),F(str(y.value))) for x,r,y in rows[1:] if r.value==pet)
         for pet in ('68Ga-BCMA','18F-FDG')]
    check(len(p)==47 and len(f)==38)
    for z in [p,f]:
        check(len(set(x for x,y in z))==len(z))
        check(all(0<=y<=100 for x,y in z))
    return p,f

def midrank(seq):
    c=Counter(seq)
    return [1+sum(n for x,n in c.items() if x<t)+(c[t]-1)/2 for t in seq]

def info(z):
    x,y=zip(*z)
    c=Counter(((s-t)*(u-v)>0)-((s-t)*(u-v)<0) for (s,u),(t,v) in combinations(z,2))
    return dict(n=len(z),unique_x=len(set(x)),unique_y=len(set(y)),
                noninteger_y=sum(i.denominator>1 for i in y),concordant=c[1],discordant=c[-1],tied=c[0],
                spearman=correlation(midrank(x),midrank(y)),pearson=correlation(list(map(float,x)),list(map(float,y))))

def same38(p,f):
    c=Counter(y for x,y in p)
    d=Counter(y for x,y in f)
    check(not d-c)
    pool=[list(combinations([x for x,t in p if t==y],d[y])) for y in sorted(d)]
    def score(t):
        return sum(x<y for left,right in combinations(t,2) for x in left for y in right)
    values=[score(t) for t in product(*pool)]
    check(len(values)==2100)
    return dict(total=len(values),concordant=[min(values),max(values)],unequal=sum(a*b for a,b in combinations(d.values(),2)))

# Maximize concordance (or discordance) ratio. With a trial fraction q,
# goal edges get weight 1, ties q. Reoptimize by updating q until
# the best weighted sum equals q * C(m,2).
def get_masks(values,maximize):
    n=len(values)
    bad=[];tie=[]
    for x,y in values:
        bad.append(sum(1<<i for i,(x2,y2) in enumerate(values) if (x-x2)*(y-y2)*(1 if maximize else -1)>0))
        tie.append(sum(1<<i for i,(x2,y2) in enumerate(values) if y==y2 and x!=x2))
    return bad,tie

def optimum(values,m,maximize=False):
    n=len(values)
    goal,tie=get_masks(values,maximize)
    def evaluate(mask):
        wins=eq=0
        for i in range(n):
            if mask>>i&1:
                wins+=(goal[i]&mask).bit_count()
                eq+=(tie[i]&mask).bit_count()
        return wins//2,eq//2
    total=comb(m,2)
    allmask=(1<<n)-1
    T,H=evaluate(allmask)
    q=F(T,comb(n,2)-H)
    steps=0
    best=0
    while True:
        a,b=q.numerator,q.denominator
        loss0=T*b+H*a
        if not best:
            best=allmask
            for _ in range(n-m):
                idx=min((b*(g&best).bit_count()+a*(t&best).bit_count(),i)
                       for i,(g,t) in enumerate(zip(goal,tie)) if best>>i&1)[1]
                best^=1<<idx
        b1,b2=evaluate(best)
        budget=loss0-b1*b-b2*a
        def solve(mask,choices,k,spent):
            nonlocal steps,budget,best
            steps+=1
            if spent>=budget:return
            if not k:
                budget=spent;best=mask;return
            # At most k-1 other deleted vertices can share each
            # incident edge, counted at half weight when shared.
            bounds=[]
            for i in range(n):
                if not choices>>i&1:continue
                g,t=goal[i],tie[i]
                cost=b*(g&mask).bit_count()+a*(t&mask).bit_count()
                z=min(k-1,(g&choices).bit_count())
                y=min(k-1-z,(t&choices).bit_count())
                bounds.append((2*cost-b*z-a*y,i,cost))
            bounds.sort()
            if sum(v[0] for v in bounds[:k])>=2*(budget-spent):return
            for j,(lb,i,price) in enumerate(bounds):
                if len(bounds)-j<k:break
                if sum(v[0] for v in bounds[j:j+k])>=2*(budget-spent):break
                choices^=1<<i
                solve(mask^(1<<i),choices,k-1,spent+price)
        solve(allmask,allmask,n-m,0)
        t,h=evaluate(best)
        if q==F(t,total-h):break
        q=F(t,total-h)
    return ((t if maximize else total-h-t),total-h)

def matched(p,f,m):
    # FDG deletion masks -> best total discordance for each quota.
    n=len(f)
    cp=Counter(y for x,y in p); cf=Counter(y for x,y in f)
    grps=sorted(cp,key=lambda y: -cp[y]); gmap={y:i for i,y in enumerate(grps)}
    gp=[[j for j,(x,y) in enumerate(p) if y==i] for i in grps]
    gf=[gmap[y] for x,y in f]
    gm,_=get_masks(f,False)
    fd=sum(t.bit_count() for t in gm)//2
    base=tuple(cp[y]-cf[y] for y in grps)
    table={}
    for rem in combinations(range(n),n-m):
        mask=0; q=list(base);d=fd
        for i in rem:
            q[gf[i]]+=1
            d-=(gm[i]&~mask).bit_count()
            mask|=1<<i
        key=tuple(q)
        if d<table.get(key,100000):table[key]=d
    # Distinct screening quotas are sufficient because ties agree.
    # Minimize C(P)-C(F) = D(F)-D(P). For a given histogram use the
    # least possible FDG discordance, then maximize retained PFBC
    # discordance by minimizing deleted discordant edges.
    # Within one percentage value there are no discordant edges.
    gp_masks,_=get_masks(p,False)
    pd=sum(g.bit_count() for g in gp_masks)//2
    pool={}
    for i,part in enumerate(gp):
        for nr in range(len(part)+1):
            alternatives=[]
            for ix in combinations(part,nr):
                mask=sum(1<<j for j in ix)
                val=sum(gp_masks[j].bit_count() for j in ix)
                alternatives.append((val,mask,tuple(gp_masks[j] for j in ix)))
            pool[i,nr]=sorted(alternatives)
    best=comb(m,2)+1; witness=None
    def rec(j,mask,loss):
        nonlocal best,witness
        if j==len(var):
            if loss<best:
                best=loss
                denom=comb(m,2)-sum(comb(len(gp[i])-count,2) for i,count in enumerate(q))
                witness=(denom-fdg+loss,denom-fdg,denom)
            return
        # Remove the chosen category. For future categories, at most
        # their full allowed quota can overlap an edge to a deleted row.
        if loss>=best:return
        cost=0
        for k in range(j,len(var)):
            lower=min(sum((u&~mask).bit_count()*2-min((u&~mask&pm[j]).bit_count(),size[j]-len(ns)) for u in ns) for _,v,ns in var[k])
            cost+=lower
            if cost>=2*(best-loss):return
        for val,v,ns in var[j]:
            rec(j+1,mask|v,loss+sum((u&~mask).bit_count() for u in ns))
    for q,fdg in sorted(table.items(),key=lambda t:t[1]):
        fixed=[pool[i,c][0] for i,c in enumerate(q) if c and c==len(gp[i])]
        fixed_mask=sum(t[1] for t in fixed)
        fixd=sum((g&~fixed_mask).bit_count()+g.bit_count() for _,_,ns in fixed for g in ns)//2
        start=fdg+fixd-pd
        if start>=best:continue
        vlist=[(i,c) for i,c in enumerate(q) if 0<c<len(gp[i])]
        vlist.sort(key=lambda t:(len(pool[t]),-t[1]))
        var=[pool[t] for t in vlist]
        pm=[0]*(len(var)+1);size=[0]*(len(var)+1)
        for ix in reversed(range(len(vlist))):
            i,c=vlist[ix]
            pm[ix]=pm[ix+1]+sum(1<<k for k in gp[i])
            size[ix]=size[ix+1]+c
        rec(0,fixed_mask,start)
    return dict(histograms=len(table),net=best,one_optimum_P_F_unequal=witness)

def test():
    # Compare both searches to exhaustive small examples.
    def brute(v,m):
        result=[]
        for z in combinations(v,m):
            hist=tuple(sorted(y for x,y in z))
            d=sum(y!=t for (x,y),(s,t) in combinations(z,2))
            c=sum((x-s)*(y-t)>0 for (x,y),(s,t) in combinations(z,2))
            result.append((hist,c,F(c,d)))
        return result
    for seq,seq2 in [([1,0,1,3,4,5,2,2],[0,1,2,2,3,5]),([2,1,4,0,1,2,0,4,3],[1,3,0,2,1,4])]:
        p,f=list(enumerate(seq)),list(enumerate(seq2))
        for m in [4,5,6]:
            a,b=brute(p,m),brute(f,m)
            check(F(*optimum(p,m))==min(x[2] for x in a))
            check(F(*optimum(f,m,True))==max(x[2] for x in b))
            expected=min(c-d for h,c,_ in a for j,d,_ in b if h==j)
            check(matched(p,f,m)['net']==expected)

def main(path):
    test()
    p,f=source(path)
    result=dict(PFBC01=info(p),FDG=info(f),matched38=same38(p,f),
        any_subsets={n:dict(PFBC01_min=optimum(p,n),FDG_max=optimum(f,n,True)) for n in [38,37,36]},
        same_percentages={n:matched(p,f,n) for n in range(38,32,-1)})
    print(json.dumps(result,indent=2))

if __name__=='__main__':main(sys.argv[1])

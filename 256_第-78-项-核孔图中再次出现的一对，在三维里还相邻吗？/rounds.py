"""Exact random relabeling in fixed pools with fixed round counts."""
from volume import pairsets
from analysis import *
from math import perm,gcd,log10
from functools import lru_cache
def mul(a,b):
    if len(b)==1:return a if b[0]==1 else [x*b[0]for x in a]
    out=[0]*(len(a)+len(b)-1)
    for j,y in enumerate(b):
        if y:
            for i,x in enumerate(a):out[i+j]+=x*y
    return out
@lru_cache(None)
def pmf(c,k):
    n=sum(c);assert 2*k<=n
    poly=[1]
    for m in c:poly=mul(poly,[perm(m,2*s)//factorial(s)for s in range(m//2+1)])
    denom=perm(n,2*k);L=[0]*(k+1)
    for j,a in enumerate(poly[:k+1]):
        v=perm(k,j)*a*(denom//perm(n,2*j))
        for t in range(j+1):L[t]+=v*comb(j,t)*(-1)**(j-t)
    assert min(L)>=0 and sum(L)==denom
    if k:assert sum(i*x for i,x in enumerate(L))*n*(n-1)==k*sum(v*(v-1)for v in c)*denom
    div=gcd(*L)
    return tuple(a//div for a in L)
def check():
    for c in ((2,3,1,1),(4,2,0,0),(1,1,1,1),(3,3,2,0),(8,0,0,0)):
        v=[i for i,j in enumerate(c)for _ in range(j)]
        for k in range(len(v)//2+1):
            T=Counter(sum(z[j]==z[j+1]for j in range(0,2*k,2))for z in permutations(v))
            P=pmf(c,k)
            assert all(T[j]*sum(P)==p*factorial(len(v))for j,p in enumerate(P))
def distribution(facts,w):
    P=[1]
    for d in facts:P=mul(P,d)
    denom=sum(P);num=sum(P[:w+1])
    assert P[w]>0
    avg=sum(i*t for i,t in enumerate(P))/denom
    def qt(k):
        h=0
        for j,u in enumerate(P):
            h+=u
            if 40*h>=k*denom:return j
    return avg,qt(1),qt(39),log10(num)-log10(denom),format(num/denom,'.8g')
def main():
    check()
    X,Z,C=data();R=X[87]
    NN=pairsets(X,Z,1,30)[87];XY=pairsets(X,Z,0,20)[87]
    W=[];S=[];details=[]
    for k in ['xyz15','xyz20','xyz25','xyz30','xy_far','xy_all']:
        def eligible(g,a,b):
            if k=='xy_all':return True
            if k=='xy_far':return abs(Z[87,a]-Z[87,b])>=25
            return hypot(abs(R[g][a]-R[g][b]),Z[87,a]-Z[87,b])<int(k[3:])
        edges=[[(a,b)for a,b in sorted(Y)if eligible(g,a,b)] for g,Y in enumerate(XY if k.startswith('xy_')else NN)]
        for split in (0,1):
            facts=[];total=observed=0;expect=0;nonempty=0
            for g in groups:
                ids=sorted(R[g],key=lambda a:(Z[87,a],a));q=len(ids)//2
                for sub,H in enumerate((ids[:q],ids[q:]) if split else (ids,)):
                    counts=tuple(sum(C[i]==j for i in H)for j in range(1,5))
                    V=[(a,b)for a,b in edges[g]if a in H and b in H]
                    assert len(set(i for p in V for i in p))==2*len(V)
                    if not V:continue
                    T=len(V);w=sum(C[a]==C[b]for a,b in V)
                    u=T*sum(d*(d-1)for d in counts)/(len(H)*(len(H)-1))
                    nonempty+=1;expect+=u;total+=T;observed+=w
                    facts.append(pmf(tuple(sorted(counts)),T))
                    details.append((k,split,g,sub,*counts,T,w,u))
            if not split and k.startswith('xyz'):
                dec=next(r for r in read('rematch') if r['scale']=='1' and r['cutoff']==k[3:] and r['scheme']=='zero'and r['gate']=='10')
                assert (total,observed)==(int(dec['R']),int(dec['R_same']))
            h=distribution(facts,observed)
            assert abs(h[0]-expect)<1e-8
            W.append([k,split,nonempty,total,observed,total-observed,*h])
        for a in range(1,5):
            for b in range(a,5):
                got=0;null=0
                for g in groups:
                    d=Counter(C[i]for i in R[g]);n=len(R[g])
                    if n<2:continue
                    got+=sum(tuple(sorted((C[i],C[j])))==(a,b)for i,j in edges[g])
                    null+=len(edges[g])*((d[a]*d[b]*2 if a!=b else d[a]*(d[a]-1))/(n*(n-1)))
                S.append((k,a,b,got,null))
    write('rounds','set split pools pairs same different expected low high log10_tail lower_tail',W)
    write('pools','set split group half r1 r2 r3 r4 pairs same expected',details)
    write('channel_pair','set r1 r2 observed expected',S)
if __name__=='__main__':main()

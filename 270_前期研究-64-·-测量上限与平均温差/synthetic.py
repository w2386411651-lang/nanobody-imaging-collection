"""Existence witnesses, using only the moment envelopes, bins and rank constraints.
They are abstract numbers, not recovered measurements or the 13 real partitions.
"""
from public import *
from dual import A
def vector(B,S,Q,g=0):
    L=expand(B,0)
    n=len(L)
    u=[v+(1 if i>=92 else -1)*g+i/1000 for i,v in enumerate(L)]
    a=sum(u)/n
    b=sqrt((Q-S*S/n)/sum((v-a)**2 for v in u))
    values=[S/n+b*(v-a)for v in u]
    assert all(l<v<l+5 for l,v in zip(L,values))
    assert all(a<b for a,b in zip(values,values[1:]))
    assert abs(sum(values)-S)<1e-8 and abs(sum(v*v for v in values)-Q)<1e-6
    return values
def fitx():
    l=expand(X,0)
    n=len(l);S=11943.43213547;Q=825318.296121697
    pos=range(1,n+1)
    low=[max(v+.01,70.75 if i>=126 else 68.95 if i>=94 else 68.61 if i>=90 else 68.39 if i>=88 else 0)for i,v in enumerate(l,1)]
    high=[min(v+4.98,68.37 if i<=85 else 68.44 if i<=88 else 100)for i,v in enumerate(l,1)]
    x=[v-65+(1.3 if i>92 else -1.3) for i,v in enumerate(l,1)]
    left,right=0.,2.
    for _ in range(55):
        scale=(left+right)/2
        a,b=30.,100.
        for _ in range(55):
            center=(a+b)/2
            v=[max(bl,min(bh,center+scale*u))+i/10000 for i,bl,bh,u in zip(pos,low,high,x)]
            if sum(v)<S:a=center
            else:b=center
        if sum(t*t for t in v)<Q:left=scale
        else:right=scale
    assert abs(sum(v)-S)<1e-7 and abs(sum(t*t for t in v)-Q)<1e-6
    assert all(a<b for a,b in zip(v,v[1:]))and all(a<b<a+5 for a,b in zip(l,v))
    assert v[84]<68.385 and 68.385<v[87]<68.45 and v[89]>68.6 and v[93]>68.938 and v[125]>70.735
    return v
x=fitx()
y=vector(Y,13706.29890487-81*95,1107614.59699018-81*95**2)
def sample(n,d,hit=True):
    # Highest 175-n X rows lack Y. Low unmatched Y are removed from the bottom.
    h=n-d
    values=y[-d:]+[95]*h
    idx=list(range(n))
    r=[2*i+1-n for i in range(d)]+[d]*h
    c=sum(a*(2*i+1-n)for i,a in enumerate(r))
    q=4*sqrt(A(n)*(A(n)-A(h)))
    swaps=0
    if hit:
        for i in range(n):
            for j in range(n-1,i,-1):
                if c<=.292*q:break
                a,b=idx[j-1],idx[j]
                c-=2*(r[b]-r[a])
                idx[j],idx[j-1]=a,b
                swaps+=1
            if c<=.292*q:break
    assert c==sum(r[j]*(2*i+1-n)for i,j in enumerate(idx))
    v=[values[j]for j in idx]
    f=sum(u-w for u,w in zip(v,x))/n
    l=sum(u-w for u,w in zip(v,x)if u<95)/d
    assert f>0
    if hit:assert .285<c/q<.295 and l<0
    else:assert l>0
    return dict(case='rank_constrained'if hit else 'no_rho',n=n,d=d,adjacent_steps=swaps,
                rho=c/q,full=f,low=l)
rows=[sample(n,d)for n,d,h in cells()]
rows.append(sample(173,92,False))
print(rows[0],rows[-1])
save('feasible',rows)

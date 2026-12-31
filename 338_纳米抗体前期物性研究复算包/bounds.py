"""Aggregate-only bounds. Rank units, midranks for ties."""
from itertools import combinations, accumulate
from math import sqrt,comb
from cap_bounds import A, p_t, X_HIST, Y_LOW, TOP

def envelope(h, narrow=False):
    low=1 if narrow else sum(c*c//4 for c in Y_LOW)
    top=max((TOP-b)*b*(h-b)/2-2*A(b) for b in range(min(h,TOP)+1))
    return 2*A(h)+max(0,h-1)*low/2+top

def locality(h):
    # A record can touch at most one mixed tie block on either side.
    # For each top-bin block of b touched rows, d counts its distinct
    # neighbors. The expression is affine in d, so endpoints suffice.
    low=max(z*z//4 for z in Y_LOW)
    return 2*A(h)+max(low*(2*h-b-d)/2+(TOP-b)*b*d/2-2*A(b)
                    for b in range(min(h,TOP)+1) for d in (0,h-b))

def case(n,r=.295,narrow=False,k=0,tight=False):
    V=A(n)
    assert 0<=k<=TOP
    dx=2 if narrow else sum(map(A,X_HIST))
    dy=.5 if narrow else sum(map(A,Y_LOW))
    y=V-dy-A(k or TOP)
    c=r*sqrt(V)+sqrt(dx)
    if tight:
        assert dx < V*(1-r*r)
        c=r*sqrt(V-dx)+sqrt((1-r*r)*dx)
    assert y>0 and 2*sqrt(y)>c
    w=max(0,y-c*sqrt(y))
    h=next(i for i in range(n+1) if envelope(i,narrow)>=w)
    ranks=list(range(1,n-k+1))+[(2*n-k+1)/2]*k
    gaps=sorted((b-a for a,b in combinations(ranks,2)),reverse=True)
    inv=next(i for i,s in enumerate(accumulate(gaps),1) if s>=w) if w else 0
    incident=sorted((sum(abs(a-b) for b in ranks) for a in ranks),reverse=True)
    omit=next(i for i,s in enumerate(accumulate(incident),1) if s>=w) if w else 0
    local_h=next(i for i in range(n+1) if locality(i)>=w)
    return dict(n=n,upper_rho=r,top_tie_assumed=k,orthogonal=tight,locality_min=local_h,
                weight_min=w,spread_min=h,discordant_pairs_min=inv,
                fraction_min=inv/(comb(n,2)-comb(k,2)),at_least_to_omit=omit,
                max_weight_if_90=envelope(90,narrow))

def conditional(narrow):
    q=[case(n,.295,narrow,k) for n in range(173,176) for k in range(n-98,82)]
    return dict(cases=q,minima={key:min(t[key] for t in q) for key in
                           ('spread_min','discordant_pairs_min','fraction_min','at_least_to_omit')})

def synthetic():
    # Centered, doubled ranks. N=175, with four X ties in the capped group.
    # Four unpaired Y's can include one small tie.
    n,m=175,94
    out=[]
    for rev,b,i,j in [(False,32,84,91),(True,16,27,41)]:
        low=[u+b+(u>m-i)+(u>m-j) for u in range(1,m+1)]
        high=sorted(set(range(1,n+1))-set(low))
        if rev:low.reverse()
        X=[2*u-n-1 for u in low+high]
        for t in (m,m+2,m+4,m+7):
            assert X[t+1]-X[t]==2
            assert (X[t]+n+1)//2 not in set(accumulate(X_HIST))
            X[t]=X[t+1]=X[t]+1
        Y=[2*u-n-1 for u in range(1,m+1)]+[m]*(n-m)
        assert sum(X)==sum(Y)==0 and len(high)==81
        assert sum(u*u for u in X)==4*(A(n)-2)
        C=sum(u*v for u,v in zip(X,Y))
        rho=C/sqrt(sum(u*u for u in X)*sum(v*v for v in Y))
        p=p_t(n,rho)
        assert .285<rho<.295 and 8.05e-5<p<8.15e-5
        D=sum((X[t]-X[u])*(Y[t]-Y[u])<0 for t,u in combinations(range(m),2))
        assert D==int(rev)*comb(m,2)
        out.append(dict(n=n,uncapped=m,quadruple_cov_sum=C,observed_rho=rho,p=p,
                        uncapped_rho=-1 if rev else 1,uncapped_discordance=D))
    assert out[0]['observed_rho']==out[1]['observed_rho']
    return out

def compute():
    return dict(primary=[case(n) for n in (173,174,175)],
                orthogonal=[case(n,tight=True) for n in (173,174,175)],
                pair_loss=[case(n) for n in (165,168,170,171,172)],
                rounding=[case(173,r) for r in (.29,.295,.30,.31,.32,.35)],
                paired_sensitivity=[case(n,tight=True) for n in range(165,176)],
                precision_sensitivity=[case(173,r,tight=True) for r in (.29,.295,.30,.31,.32,.35)],
                top_tied=conditional(False),inferred_ties=conditional(True),
                opposite_examples=synthetic())

"""Integer lower certificate for the X sum among paired below-limit Y.
Ranks 1..175. Coordinates centered at 68 C. Common grid rounding is
used solely in the proof. The data need not lie on the grid.
"""
from fractions import Fraction as F
from math import isqrt
def A(n):return F(n**3-n,12)
def ceilroot(x):
    k=isqrt(x.numerator//x.denominator)
    return k+int(k*k<x)
def Cmax(n,h,rho=F(295,1000),extra=0):
    return ceilroot(rho**2*A(n)*(A(n)-A(h-extra)))+F((n-1)*extra*h,2)
def allowed(i,model):
    if model=='plain':return -1000,1000
    a,b=-1000,1000  # tenths of a degree centered at 68
    if i<=88:b=5    # row 62
    if i>=126:a=27  # row 45
    if model=='all':
        if i>=94:a=max(a,9)       # row 47
        if i>=90:a=max(a,5)       # row 49
        if i>=88:a=max(a,3)       # row 68
        if i<=85:b=min(b,4)       # row 68
    return a,b
def grid(n,d,bins,lam=590,mu=26,eta=80,model='all',pad=0):
    # z measured in tenths of a degree. Multiplier 400000.
    inf=10**14
    state=[0]+[inf]*d
    i=0
    for l,u,num in bins:
        z=list(range((l-68)*10-pad,(u-68)*10+pad+1))
        base=[4*mu*x*x-40*lam*x for x in z]
        add=[40000*x for x in z]
        cost=[state[:]for _ in z]
        for _ in range(num):
            i+=1
            K=min(d,i)
            p=[eta*(n-d-1+2*k)*(2*i-n-1) for k in range(K+1)]
            prev=None
            lb,ub=allowed(i,model)
            for j in range(len(z)):
                if z[j]<lb:
                    cost[j]=[inf]*(d+1)
                    continue
                if z[j]>ub:
                    assert prev
                    cost[j]=prev[:]
                    continue
                v=cost[j];a=add[j];b=base[j]
                for k in range(K,0,-1):
                    x=v[k]
                    y=v[k-1]+a-p[k]
                    val=b+(y if y<x else x)
                    v[k]=prev[k] if prev and prev[k]<val else val
                v[0]=v[0]+b if not prev else min(prev[0],v[0]+b)
                prev=v
        state=cost[-1]
    assert i==175
    return state[d]
def certify(dp,n,d,S=F('11943.432'),Q=F('825318.297'),lam=590,mu=26,eta=80,rho=F(295,1000),extra=0):
    sc=S-175*68
    qc=Q-136*S+175*68**2
    return 68*d+F(dp,400000)+F(lam,1000)*sc-F(mu,1000)*(qc+F(175,400))-F(eta,100000)*Cmax(n,n-d,rho,extra)

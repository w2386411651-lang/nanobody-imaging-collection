"""Exact certificates on the nonnegative orthant. Row = (a,b,c,d), value = a*c/(b*d)."""
from base import *
def val(u):
    a,b,c,d=u;return a*c/(b*d)
def quad(u,v,T,upper):
    def chain(x,y):
        a,b,_,_=x;_,_,c,d=y
        return (T*b*d-a*c)*(1 if upper else -1)
    return chain(v,v),chain(u,v)+chain(v,u),chain(u,u)
def positive(A,B,C):return A>=0 and C>=0 and (B>=0 or B*B<=4*A*C)
def cert(z,T,up):
    assert z and all(min(u)>0 for u in z)
    return all(positive(*quad(u,v,T,up))for u,v in (combinations(z,2)if len(z)>1 else [(z[0],z[0])]))
def bound(z,up):
    k=(max if up else min)(map(val,z))
    if cert(z,k,up):return k,k
    a,b=F(0),max(x/y for x,y,_,_ in z)*max(x/y for _,_,x,y in z)
    for _ in range(64):
        m=(a+b)/2
        if cert(z,m,up)==up:b=m
        else:a=m
    return a,b
def check(z):
    lo=bound(z,False);hi=bound(z,True)
    assert cert(z,lo[0],False) and cert(z,hi[1],True)
    T=[b/c for a,b,c,d in z];V=[d/c for a,b,c,d in z]
    T=max(T)/min(T);V=max(V)/min(V)
    K=((1+math.sqrt(T*V))/(math.sqrt(T)+math.sqrt(V)))**2
    assert float(lo[0])>=float(min(map(val,z)))/K-1e-10
    assert float(hi[1])<=float(max(map(val,z)))*K+1e-10
    return [min(map(val,z)),max(map(val,z)),val(list(map(avg,zip(*z)))),*lo,*hi,T,V,K]
def synthetic():
    example=[list(map(F,row))for row in [('.94',1,1,1),('4.7',10,20,10)]]
    u,v=example
    assert max(map(val,example))==F(47,50) and val(list(map(avg,zip(*example))))<1
    assert not cert(example,F(1),True)
    assert val([10*x+y for x,y in zip(u,v)])==F(423,400)
    assert cert(example,F(423,400),True)
    return example

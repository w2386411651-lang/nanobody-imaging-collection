"""Mutual strict nearest pairs in R^2, strict length cutoff, closed error disks."""
from analysis import *
from decimal import Decimal
from math import inf
steps=(0,0.25,0.5,1,2,3,4,5)
def pairs(g):
    near={};cnt=Counter()
    for a,x in g.items():
        ds=sorted((abs(x-y),b)for b,y in g.items()if b!=a)
        cnt[a]=sum(d<20 for d,b in ds)
        if cnt[a] and (len(ds)==1 or ds[0][0]<ds[1][0]):near[a]=ds[0][1]
    return sorted((a,b)for a,b in near.items()if a<b and near.get(b)==a),cnt
def tie(a,b,c):
    m=(b+c)/2; f=abs(c-b)/2
    axis=(c-b)/(2*f); v=(a-m)*axis.conjugate()
    u=-v.real;w=abs(v.imag)
    assert u>0
    H=u*u+w*w; K=f*w
    if w==0:z=sqrt(max(0,1-2*f*f/H))
    else:
        lo=0.;hi=1.
        for _ in range(55):
            z=(lo+hi)/2
            if ((H*z+3*K)*z+2*f*f-H)*z>K:hi=z
            else:lo=z
        z=(lo+hi)/2
    p=complex(f+w*z,u*z if v.imag>=0 else -u*z)
    n=axis*p/abs(p);L=u*f/abs(p)
    t=L*(1+z*z)/2
    # A moves to the bisector, B and C to opposite reflected positions.
    h=t-L;d=f*p.real/abs(p)
    dest=(a+t*n,m+(h-d)*n,m+(h+d)*n)
    return t,dest
def critical(g,i,j):
    d=abs(g[i]-g[j]);t=(20-d)/2
    n=(g[j]-g[i])/d if d else 1
    record=(t,(i,j),(g[i]-t*n,g[j]+t*n))
    bound=t;T={}
    for a,b in ((i,j),(j,i)):
        for c in g:
            if c in (a,b):continue
            gap=(abs(g[a]-g[c])-d)/4
            q,v=tie(g[a],g[b],g[c])
            assert gap-1e-10<=q<=gap*2+1e-10
            bound=min(bound,gap)
            if q<record[0]:record=(q,(a,b,c),v)
            T[a,b,c]=q
    return record,bound,t,T
def residual(g,record):
    t,ids,v=record
    x,y=v[:2]
    return max([abs(abs(x-y)-(20 if len(v)==2 else abs(x-v[2])))]+[abs(abs(g[i]-z)-t)for i,z in zip(ids,v)])
def ikeys(A,B,C):
    x=C[0]-B[0];y=C[1]-B[1]
    v=2*A[0]-B[0]-C[0];w=2*A[1]-B[1]-C[1]
    return x*x+y*y,-x*v-y*w,abs(x*w-y*v),v*v+w*w
def bracket(A,B,C,S,bits=46):
    # Numerator/denominator bounds on t^2, exact integer arithmetic.
    F,U,W,H=ikeys(A,B,C)
    assert U>0 and F>0
    if W==0:
        if H<=2*F:q=H,16*S*S
        else:q=F*(H-F),4*S*S*H
        return q,q
    l=0;m=1
    for _ in range(bits):
        m*=2;k=l*2+1
        l=k-1 if ((H*k+3*W*m)*k+(2*F-H)*m*m)*k>W*m**3 else k
    def terms(i,j):
        return U**2*(m*m+i*i)**2,16*S*S*m*m*(F*m*m+2*W*j*m+H*j*j)
    return terms(l,l+1),terms(l+1,l)
def verify(I,S,P,g):
    D=lambda a,b:sum((x-y)**2 for x,y in zip(I[a],I[b]))
    def unique(a,b):return all(D(a,b)<D(a,c) for c in I if c not in (a,b))
    assert P==sorted((a,b)for a,b in combinations(sorted(I),2)if D(a,b)<400*S*S and unique(a,b)and unique(b,a))
    tests=0;size=0;wide=0
    for a,b in P:
        (q,_,_),_,t,T=critical(g,a,b)
        E=[k for k in steps if 16*D(a,b)<(80-2*int(4*k))**2*S*S]
        assert E==[k for k in steps if t>k];tests+=len(steps)
        for ids,value in T.items():
            (n,d),(N,Dn)=bracket(*(I[i] for i in ids),S)
            wide=max(wide,sqrt(N/Dn)-sqrt(n/d))
            assert sqrt(n/d)-1e-10<=value<=sqrt(N/Dn)+1e-10
            for k in steps:
                m=int(k*4)**2
                assert 16*n>d*m or 16*N<=Dn*m,('unresolved',ids,k)
                assert (16*n>d*m)==(value>k)
                tests+=1
            E=[k for k in E if 16*n>d*int(k*4)**2]
            size+=1
        assert E==[k for k in steps if q>k]
    return tests,size,wide

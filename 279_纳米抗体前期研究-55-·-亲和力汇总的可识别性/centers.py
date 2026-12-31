"""Intermediate value certificates at exact centers, by rotating two centered
orthonormal directions. The first five moments stay fixed along the arc."""
from four import root
from core import *
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def sq(x):return dot(x,x)
def cent(x):return [z-sum(x)/len(x)for z in x]
def arc(r,n,sd,q):
    a,b,c,u,v,w=[F(r[k])for k in 'XYZuvw'];t=n if sd else 1
    p=cent(q[:n]);z=cent(q[n:]);g=[m-dot(z,p)*l/sq(p)for l,m in zip(p,z)]
    if not sq(g):return False
    j=n-1;rho=t*(b-a*c)/(j*u*w)
    assert sum(p)==sum(g)==dot(p,g)==0 and abs(rho)<1
    def point(h):
        C=(1-h*h)/(1+h*h);S=2*h/(1+h*h)
        factor=F(n*j,t)
        def term(z,d):
            x,y=root(d);return min(x*z,y*z),max(x*z,y*z)
        L=H=0
        for l,m in zip(p,g):
            X=[term(u*C*l,factor/sq(p)),term(u*S*m,factor/sq(g))]
            Z=[term(w*rho*C*l,factor/sq(p)),term(w*rho*S*m,factor/sq(g)),
               term(-w*S*l,factor*(1-rho*rho)/sq(p)),term(w*C*m,factor*(1-rho*rho)/sq(g))]
            xl,xh=[a+sum(k)for k in zip(*X)]; zl,zh=[c+sum(k)for k in zip(*Z)]
            if xl<=4*abs(h)*u*root(factor)[1]or zl<=4*abs(h)*w*root(factor)[1]:return 0
            lo,hi=absrange(xl*zl-b,xh*zh-b)
            L+=lo*lo;H+=hi*hi
        return 1 if L>factor*v*v else -1 if H<factor*v*v else 0
    for m in (1000,10000,100000,1000000,100,50,25,12):
        if point(-F(1,m))*point(F(1,m))<0:return m
    return False

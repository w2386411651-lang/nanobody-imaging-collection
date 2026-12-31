"""Exact checks of missing-publication completions and publication-level PRESS."""
from kit import *
def press(z):
    x=mean(p.x for p in z.values());y=mean(p.y for p in z.values());n=len(z)
    xx=sum((p.x-x)**2 for p in z.values())
    xy=sum((p.x-x)*(p.y-y)for p in z.values())
    A=[]
    for i,p in z.items():
        h=F(1,n)+(p.x-x)**2/xx
        e=(p.y-y)-xy*(p.x-x)/xx
        r=p.y-y
        assert h<1
        A.append([i,h,r*r,e*e,(n*r/(n-1))**2,(e/(1-h))**2])
    return A
def metrics(z):
    a=press(z);b,c=map(mean,zip(*[r[-2:]for r in a]))
    return b,c,c-b
def quad(fun):
    o=fun(F(0));l=fun(F(-1));r=fun(F(1))
    a,b,c=(l+r)/2-o,(r-l)/2,o
    assert fun(F(7))==49*a+7*b+c
    return a,b,c
def poly(q,v):return (q[0]*v+q[1])*v+q[2]
def roots(q):
    a,b,c=q;h=b*b-4*a*c
    if not a:return [-c/b]if b else []
    return sorted([(-b+s*sqrt(h))/(2*a)for s in [-1,1]])if h>=0 else []
def limits(q,l,h):
    a,b,c=q
    arg=[l,h]+([-b/(2*a)] if a and l< -b/(2*a)<h else [])
    vv=[(poly(q,t),t)for t in arg]
    return min(vv),max(vv)
def replace(p,y):return Paper(p.n,p.x,y,p.xx,p.xy,p.yy)
def partial(y):
    w=D['P10'];n,t=miss['P10'];m=w.n+n
    q=Paper(m,(w.n*w.x+t)/m,(w.n*w.y+n*y)/m,(w.n*w.xx+missxx["P10"])/m,(w.n*w.xy+t*y)/m,(w.n*w.yy+n*y*y)/m)
    return D|{'P10':q}
def contrasts():
    c={}
    for n,target in [(18,F(11)),(12,F(-17)),(1,F(6))]:
        keys=sorted([k for k,(m,w)in miss.items() if n==m and k not in D],key=lambda i:miss[i][1])
        a,b=keys[0],keys[-1]
        c[b]=target*n/(miss[b][1]-miss[a][1])
        c[a]=-c[b]
    return c
H=contrasts()
def assemble(t,restore=False,mu=F(65),simple=False):
    z=partial(mu)
    for i,(n,total)in miss.items():
        if i in D:continue
        dx=H.get(i,F(0))
        if simple:dx=F(1 if dx>0 else -1 if dx<0 else 0)
        if simple and n==12:dx=-dx
        y=mu+dx*t
        z[i]=Paper(n,total/n,y,missxx[i]/n,total*y/n,y*y)
    if restore:z.update(data['D'])
    return z
def assoc(z,weight=False):
    w=[p.n if weight else 1 for p in z.values()]
    def av(fn):return wavg([fn(p)for p in z.values()],w)
    x=av(lambda p:p.x)
    y=av(lambda p:p.y)
    a=av(lambda p:p.xx if weight else p.x**2)-x*x
    b=av(lambda p:p.xy if weight else p.x*p.y)-x*y
    c=av(lambda p:p.yy if weight else p.y*p.y)-y*y
    return x,y,a,b,c
def report(z):
    x,y,a,b,c=assoc(z)
    return x,y,b/a,float(b)/sqrt(a*c),*metrics(z)

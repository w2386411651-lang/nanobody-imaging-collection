"""Sharp MAE gain bounds under arbitrary and common reference changes."""
from panels import *
def mixrange(a,b,B,C):
    def at(L):
        return limits(a,b,[tuple((1-L)*x+L*y for x,y in zip(u,v))for u,v in zip(B,C)])
    cuts={F(0),F(1)}
    for x,y,u,v in zip(a,b,B,C):
        for t,w in zip(u,v):
            if t!=w:
                for q in [x,y]:
                    if min(t,w)<q<max(t,w):cuts.add((q-t)/(w-t))
    res=[at(u)for u in sorted(cuts)]
    return min(x for x,y in res),max(y for x,y in res)
def threshold(a,b,iv):
    cuts={F(0)}
    for x,y,(t,u) in zip(a,b,iv):
        cuts.update(v for z in [x,y]for v in (t-z,z-u) if v>0)
    start=F();lo=limits(a,b,iv)[0]
    if lo<=0:return F()
    for u in sorted(cuts):
        h=limits(a,b,[(x-u,y+u)for x,y in iv])[0]
        if h<=0:
            at=start+(u-start)*lo/(lo-h)
            assert limits(a,b,[(x-at,y+at)for x,y in iv])[0]==0
            return at
        start=u;lo=h
    raise AssertionError
def run():
    outdata=[];curve=[]
    for s in studies:
        d=visible if s not in ['ink9','wide'] else paper
        B,C=[[interval(coords[k,r['row118']],s)for r in d]for k in 'BC']
        a,b=[[F(r[k])for r in d]for k in ('early','final')]
        n=len(a)
        iv=[(min(x,z),max(y,w))for (x,y),(z,w)in zip(B,C)]
        low,hi=limits(a,b,iv)
        terms=[interval_delta(x,y,t)[0] for x,y,t in zip(a,b,iv)]
        dlo=(sum(terms)-max(terms))/(n-1)
        results=[limits(a,b,g)for g in product(*zip(B,C))]
        assert low==min(z for z,w in results) and hi==max(w for z,w in results)
        radius=threshold(a,b,iv)
        fixed=mixrange(a,b,B,C)
        pos=sum(z>0 for z,w in results);negative=sum(w<0 for z,w in results)
        outdata.append([s,n,*map(float,[low,hi,*fixed,dlo,radius]),2**n,pos,negative])
        for i in range(101):
            L=F(i,100)
            st=limits(a,b,[tuple((1-L)*x+L*y for x,y in zip(u,v))for u,v in zip(B,C)])
            curve.append([s,i,*map(float,st)])
    write('mixture','range n low high uniform_lo uniform_hi leave_low extra_radius choices positive negative',outdata)
    write('curve','range percent lower upper',curve)
if __name__=='__main__':run()

"""Free center: minimize the worst endpoint score over all intervals in [0,100]."""
from bounds import *
from direct import refit
from itertools import combinations

def setup(mode):
    cfg=config(mode,65);x,v,a,u,lam,K,Q=cfg
    A,B,C,den=corners(cfg)
    Qa=mv(Q,a);S=dot(a,Qa);T=2*dot(v,Qa)
    assert S>0
    ds=[4*b*h for b,h in zip(a,Qa) if b]
    l=lcm(den,S.denominator,T.denominator,*(h.denominator for h in ds))
    def cv(z):return z.numerator*(l//z.denominator)
    k=l//den;D=[-2*cv(S)]
    for z in ds:
        t=cv(z);D.extend([s+t for s in D])
    assert len(D)==len(B)
    if k!=1:
        B=[z*k for z in B];C=[z*k for z in C];A*=k
    return cv(S),cv(T),A,B,C,D,l

def worst(pol,r,c):
    # c is the shift from 65. Scale all coordinates to a common denominator.
    S,T,A,B,C,D,den=pol
    l=lcm(r.denominator,c.denominator)
    R=int(r*l);H=int(c*l)
    vals=[b*l+h*H+w*R for b,h,w in zip(B,D,C)]
    e=max(vals)
    return F(S*H*H+T*l*H+A*l*l+R*e,den*l*l),vals.index(e)

def reduced(pol,r,pool):
    # Exact minimum over the admissible center of the maximum over a subset.
    S,T,A,B,C,D,den=pol
    L=r-65;U=35-r
    lines=[(T+r*D[i],A+r*B[i]+r*r*C[i]) for i in pool]
    pts={L,U}
    for b,h in lines:
        t=-b/(2*S)
        if L<t<U:pts.add(t)
    for (b,h),(f,g) in combinations(lines,2):
        if f!=b:
            t=(g-h)/(b-f)
            if L<t<U:pts.add(t)
    return min(((S*t*t+max(b*t+h for b,h in lines))/den,t)for t in pts)

def width(mode):
    pol=setup(mode)
    pool={worst(pol,F(4),F(15))[1]}
    grid=10**7;lo=0;hi=50*grid
    def trial(n):
        r=F(n,grid)
        while True:
            bound,c=reduced(pol,r,pool)
            if bound>0:return False,bound,c
            # A rational feasible center suffices for the other direction.
            h=min(35-r,max(r-65,c.limit_denominator(10**8)))
            value,i=worst(pol,r,h)
            if value<=0:return True,value,h
            if i in pool:
                value,i=worst(pol,r,c)
                if value<=0:return True,value,c
                assert i not in pool
            pool.add(i)
    assert not trial(hi)[0]
    while hi-lo>1:
        n=(hi+lo)//2
        if trial(n)[0]:lo=n
        else: hi=n
    ok,upper,h=trial(lo);no,lower,h2=trial(hi)
    assert ok and not no and upper<0<lower and hi-lo==1
    r=F(lo,grid);c=65+h;U=c+r;L=c-r
    assert 0<=L<U<=100
    # independently expand the chosen interval using the centered polynomial
    cfg=config(mode,c);m,i=extreme(corners(cfg),r,False)
    assert m==upper and q(cfg[-1],point(cfg[1],cfg[2],r,i))==m
    refit(cfg[0],point(cfg[1],cfg[2],r,i),m)
    row=dict(mode=mode,width_ok=display(r*2),width_fail=display(F(2*hi,grid)),center=display(c),
        L=display(L),U=display(U),feasible_worst=f'{float(upper):.14f}',infeasible_bound=f'{float(lower):.14f}',
        center_exact=str(c),cuts=len(pool))
    print(row,flush=True)
    return row

if __name__=='__main__':
    write('width.csv',[width(m) for m in ('primary','raw','two','drop30')])

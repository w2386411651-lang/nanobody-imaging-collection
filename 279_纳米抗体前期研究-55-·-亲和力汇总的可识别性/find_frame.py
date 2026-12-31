from study import *
import random
out=[]
for i in [9,16,17,8]:
    tab='external' if i==8 else 'reported'
    r=next(d for d in inp('source/'+tab)if int(d['row'])==i)
    n=int(r['n']);sd=int(i==8);t=n if sd else 1
    B=box(r,F(1)if sd else F(1,2));z=pcheck.search(B,True)
    e=dict(zip('XYZuvw',z));a,b,c,u,v,w=map(float,z)
    P=(n*(n-1)/t)**.5*u/a;Q=(n*(n-1)/t)**.5*w/c;target=(n*(n-1)/t)**.5*v/b
    from centers import dot,sq
    rng=random.Random(655)
    for j in range(100000):
        q=[rng.randint(-15,15)for _ in range(n*2)]
        y=[z-sum(q[:n])/n for z in q[:n]];f=[z-sum(q[n:])/n for z in q[n:]]
        if sq(y)<1e-5:continue
        g=[z-x*dot(y,f)/sq(y)for z,x in zip(f,y)]
        if sq(g)<1e-5:continue
        y=[x/sq(y)**.5 for x in y];g=[x/sq(g)**.5 for x in g]
        def test(h):
            c,s=(1-h*h)/(1+h*h),2*h/(1+h*h)
            x=[1+P*(c*e+s*f)for e,f in zip(y,g)]
            z=[1+Q*(c*f-s*e)for e,f in zip(y,g)]
            if min(x)<4*abs(h)*P or min(z)<4*abs(h)*Q:return 0
            return sum((k*l-1)**2 for k,l in zip(x,z))-target**2
        if any(test(-1/m)*test(1/m)<0 for m in [100,50,25,12]):
            m=arc(e,n,sd,list(map(F,q)))
            if m:
                print(i,j,q,m,flush=True);out.append([tab,i,' '.join(map(str,q))]);break
put('frame','table row directions',out)

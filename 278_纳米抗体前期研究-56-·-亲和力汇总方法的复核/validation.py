"""Offline program checks on printed numbers and synthetic controls.
All comparisons of rounded outputs use exact rational endpoints."""
from diagnostic import *
from actual import unit
from itertools import permutations
from random import Random
def rnd(x,step):
    return (x/step+F(1,2)).__floor__()*step
def sig(x,d):
    return rnd(x,unit(x,d))
def votes(y,x):
    v=centers(x,y)
    out=[]
    for k in range(2,9):
        q=[sig(e,k)for e in v]
        assert q[2]==q[3]
        out.append(int(len(set(q))==3))
    return out
def test():
    out=[];seq=[]
    for group in ['E','H','control']:
        data=(inp('source/control')if group=='control'else [d for d in inp('source/visible')if d['panel']==group])
        keys=['all']+([]if group=='control'else sorted(set(d['stratum']for d in data)))
        for sub in keys:
            rows=[d for d in data if sub=='all'or d['stratum']==sub]
            x,y,z=[[F(d[k])for d in rows]for k in 'XYZ']
            n=len(x)
            for kind,q in [('ratio',[v/u for v,u in zip(y,x)]),('reported',z)]:
                b=[m*p for m,p in zip(x,q)]
                new,L,e=probe(x,b)
                for name,A,B,K in [('as_is',x,b,mean(q)),('sorted',sorted(x),[u*v for u,v in zip(sorted(x),sorted(q))],mean(q)),('diagnostic',x,new,L)]:
                    p,r,g,h=centers(A,B)
                    if name=='sorted':assert p>r>h
                    if name=='diagnostic':
                        assert h/K<F(1444,1000) and F(3,2)<r/K<=F(1501,1000) and p/K>F(3,2)
                    f=votes([v/K for v in B],A) if name=='diagnostic' else votes(B,A)
                    alt=votes([v/K for v in B],A)
                    out.append([group,sub,kind,n,name,dec(p/K),dec(r/K),dec(g/K),*f,*alt])
                    if name=='diagnostic':
                        for order in permutations(range(n)):
                            xx=[x[i]for i in order];bb=[b[i]for i in order]
                            nn,l,k=probe(xx,bb)
                            assert nn==[new[i]for i in order] and (l,k)==(L,e)
                        seq.append([group,sub,kind,n,dec(h/K),dec(r/K),dec(p/K),int(rnd(h/K,F(1,100))<rnd(r/K,F(1,100))<rnd(p/K,F(1,100)))])
    put('programs','panel stratum input n trial P_by_scale R_by_scale G_by_scale d2 d3 d4 d5 d6 d7 d8 norm2 norm3 norm4 norm5 norm6 norm7 norm8',out)
    put('trials','panel stratum input n G R P decimal2',seq)
    print('Test using displayed source columns',len(seq),'rounded two-decimal separations',sum(z[-1]for z in seq))
    for x in seq[::2]:print(x)
    for name in ['as_is','sorted','diagnostic']:
        subset=[r for r in out if r[0]!='control'and r[2]=='ratio'and r[4]==name]
        print(name,len(subset),[sum(r[i]for r in subset)for i in range(8,22)])
def synthetic():
    from math import comb
    rng=Random(5602);cst=0;cases=0;bound=0
    for n in range(2,9):
        for _ in range(90):
            x=[F(rng.randrange(1,21))for i in range(n)]
            y=[F(rng.randrange(1,56))for i in range(n)]
            yy,L,e=probe(x,y);p,r,g,G=centers(x,yy)
            shape0=shape(n)
            B=sum(i*j for i,j in zip(sorted(x),shape0))/sum(x)-F(3,2)
            a=mean(x);v=sum((i-a)**2 for i in x)
            assert 4*n*(n-1)*(a*B)**2>=v
            tv=sum(max(F(0),b-a)for b in x)/sum(x)
            assert 2*(tv*sum(x))**2>=v and tv>=B
            # Exhaust vertices of the equal-sum cube and all-threshold optimum
            assert B>=0 and p/L>F(3,2)+B and r/L<=F(1501,1000) and G/L<F(1444,1000)
            if _<6:
                best=max(sum(x[i]*r for i,r in enumerate(h))for h in set(permutations(shape0)))
                assert best==sum(i*j for i,j in zip(sorted(x),shape0))
                bound+=1
            if not v:cst+=1
            cases+=1
        x=[F(1)]*(n-1)+[F(2)]
        b=sum(i*j for i,j in zip(sorted(x),shape(n)))/sum(x)-F(3,2)
        assert 4*n*(n-1)*(mean(x)*b)**2==sum((z-mean(x))**2 for z in x)
    print('Synthetic',cases,'constant cases',cst,'vertex checks',bound)
    # Quadratic baseline. The fourth point can be deleted without breaking the tie.
    for n in (3,4):
        x=list(map(F,[23,23,29,25][:n]));z=list(map(F,[3,1,2,2][:n]));y=[a*b for a,b in zip(x,z)]
        s=lambda x:sum((t-mean(x))**2 for t in x)
        assert mean(x)*mean(z)==mean(y)and mean(x)**2*s(z)==s(y)+mean(z)**2*s(x)
        h=[a*b for a,b in zip(sorted(x),sorted(z))];p,r,g,G=centers(sorted(x),h)
        assert p>r>G
    # The original input need not identify G or R when all ratios are equal.
    x=[F(1),F(2)];y=[F(2),F(4)]
    assert len(set(centers(x,y)))==1
    # Nonstandard weights can spoof an arithmetic response to a single diagnostic.
    assert sum(q*z for q,z in zip([F(1,4),F(1,2),F(1,4)],shape(3)))==F(3,2)
if __name__=='__main__':test();synthetic()

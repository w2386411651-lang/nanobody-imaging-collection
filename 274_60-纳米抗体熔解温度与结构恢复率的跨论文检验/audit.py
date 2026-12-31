"""Exact sensitivity to aggregation, leverage, single-cell shifts and missing groups."""
from proof import *
from sizes import calc,summary,sizes
import random
def penalty(z):
    v=press(z);n=len(z);c=F(n,n-1)**2
    gain=c*mean(r[2]-r[3]for r in v)
    cost=mean((1/(1-r[1])**2-c)*r[3]for r in v)
    assert cost-gain==metrics(z)[-1]
    return gain,cost,cost-gain
def full():
    prop=[];par=[];drift=[];wits=[];summ=[];shifts=[];co=[]
    for m,z in variants().items():
        g,c,h=penalty(z)
        assert h==risk(z)
        prop.append([m,g,c,h])
        if m in ['main','three']:
            v=press(z);n=len(z);c=F(n,n-1)**2
            for k,t,r,e,b,s in v:
                co.append([m,k,t,r,e,b,s,(s-c*e)/n,c*(r-e)/n,(s-b)/n])
    def savequad(name,Q,lo,hi):
        roots0=roots(Q)
        l,h=limits(Q,F(lo),F(hi))
        par.append([name,*Q,'|'.join(f(r)for r in roots0),lo,hi,*l,*h])
    q=quad(lambda v:metrics(partial(v))[-1]);savequad('P10',q,0,100)
    assert limits(q,F(0),F(100))[1][0]<0
    for k in D:
        u=D[k];Q=quad(lambda t:metrics(D|{k:replace(u,u.y+t)})[-1])
        vals=[t for t in roots(Q)if 0<=u.y+t<=100]
        best=min(vals,key=abs)if vals else None
        shifts.append([k,u.n,*Q,best,best*u.n if best is not None else None])
    for restored in [False,True]:
        for simple in [False,True]:
            name=('withD'if restored else 'source')+('_simple'if simple else '_balanced')
            q=quad(lambda v:metrics(assemble(v,restored,simple=simple))[-1]);savequad(name,q,-30,30)
            for s in [-16,16]:
                z=assemble(F(s),restored,simple=simple)
                assert metrics(z)[-1]==poly(q,s)
                if not simple:
                    other=assemble(F(-s),restored)
                    assert assoc(z)==assoc(other) and assoc(z,True)==assoc(other,True)
                    assert Counter((u.n,u.y)for u in z.values())==Counter((u.n,u.y)for u in other.values())
                    assert metrics(z)[2]*s<0
                    for k,p in sorted(z.items()):
                        wits.append([name,s,k,p.n,p.x,p.y,str(p.y),H.get(k,F(0))])
                for weight in [False,True]:
                    x,y,a,b,c=assoc(z,weight)
                    summ.append([name,s,'rows'if weight else 'papers',x,y,a,b,c,b/sqrt(a*c),b/a,y-x*b/a,b*b/(a*c),*metrics(z),*penalty(z)[:2]])
    # Fixed missing-record mean; linear deviations by temperature versus constant.
    u=F(sum(v for n,v in miss.values()),sum(n for n,v in miss.values()))
    def gradient(step):
        def yy(i):
            n,t=miss[i]
            return F(65)+step*(t/n-u)
        z=partial(yy('P10'))
        for i,(n,t)in miss.items():
            if i in D:continue
            y=yy(i);z[i]=Paper(n,t/n,y,missxx[i]/n,t*y/n,y*y)
        assert sum(n*yy(i)for i,(n,t)in miss.items())==65*191
        return z
    q=quad(lambda v:metrics(gradient(v))[-1]);savequad('gradient',q,-2,2)
    for s in [-2,-1,0,1,2]:
        z=gradient(F(s));assert all(0<=p.y<=100 for p in z.values())
        drift.append([s,*report(z)])
    for h in ['main','three']:
        z=variants()[h];print(h,[f(x)for x in penalty(z)])
    print('polynomials',[(v[0],v[4])for v in par])
    print('nearest mean changes',sorted([(abs(v[5]),v[0],v[5],v[6])for v in shifts if v[5]!=None])[:4])
    print('nearest one value',sorted([(abs(v[6]),v[0],v[5],v[6])for v in shifts if v[6]!=None])[:4])
    write('press','mode gain cost deltaMSE',prop)
    write('contributions','mode id leverage base_train_sq fit_train_sq base_test_sq fit_test_sq cost gain deltaMSE',co)
    write('quadratics','scenario a b c roots from to min argmin max argmax',par)
    write('shifts','id n a b c nearest_shift one_cell_shift',shifts)
    write('scenarios','scenario t weight x y vx cov vy r slope intercept R2 paper_MSE0 paper_MSE1 deltaMSE gain cost',summ)
    write('witness','scenario t id n x y exact_y h',wits)
    write('gradient','strength avg_x avg_y slope r base_mse temp_mse delta',drift)
    a,b=sizes()
    summary0=[]
    for i in ['none']+list(D):
        R=calc(D if i=='none'else without(D,i))
        summary0.append([i,*[summary(R,k)[2]for k in ['full','mixed','actual']]])
    write('matched_delete','exclude full mixed actual',summary0)
    u=min(p.x for p in D.values());v=max(p.x for p in D.values())
    print('missing fully covered by range',sum(u<=t/n<=v for i,(n,t)in miss.items()if i not in D))
if __name__=='__main__':full()

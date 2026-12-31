from robust import *
from external import change
def changed(u,v):
    return change([replace(p,y=F(10)+F(5,7)*u)if p.id=='P10'else p for p in variant('missing')],v)
def score(u,v):
    return summary('t',roll(changed(u,v)))['delta']
def surface(fn):
    c=fn(0,0)
    b=(fn(1,0)-fn(-1,0))/2;d=(fn(0,1)-fn(0,-1))/2
    a=fn(1,0)-b-c;e=fn(0,1)-d-c
    g=fn(1,1)-a-b-c-d-e
    return a,b,c,d,e,g
def f(p,u,v):
    a,b,c,d,e,g=p
    return a*u*u+b*u+c+d*v+e*v*v+g*u*v
def maximum_minimum(p,lo,hi,left=85,right=90):
    a,b,c,d,e,g=p
    w=[(i,j)for i in (lo,hi)for j in (left,right)]
    if e:w.extend((i,-(d+g*i)/(2*e))for i in (lo,hi))
    if a:w.extend((-(b+g*j)/(2*a),j)for j in (left,right))
    det=4*a*e-g*g
    if det:w.append(((g*d-2*e*b)/det,(g*b-2*a*d)/det))
    z=[(f(p,i,j),i,j)for i,j in w if lo<=i<=hi and left<=j<=right]
    return min(z),max(z)

def audit():
    p=surface(score)
    a,b,c,d,e,g=p
    assert all(score(F(i),F(j))==f(p,F(i),F(j))for i,j in [(0,85),(75,90),(63,87),(100,90)])
    assert all(2*a*i+b+g*j<0 and d+2*e*j+g*i>0 for i in (0,100)for j in (85,90))
    ends=maximum_minimum(p,0,100)
    save('surface',[dict(a=a,b=b,c=c,d=d,e=e,g=g,lowest=ends[0][0],highest=ends[1][0])])
    z=[]
    for j in range(85,91):
        R=10**8;L=0;H=100*R
        while H>L+1:
            k=(L+H)//2
            if f(p,F(k,R),j)>0:L=k
            else:H=k
        assert f(p,F(L,R),j)>0>f(p,F(H,R),j)
        z.append(dict(P15=j,u_lower=F(L,R),u_upper=F(H,R),at0=f(p,0,j),at65=f(p,65,j),at100=f(p,100,j)))
    save('crossings',z)
    out=[]
    for key in ('raw','dedup','full'):
        for s in [True,False]:
            def terms(t):
                q=fit_path(change(variant(key),85+5*t),[5,1,0,2,3,4,6,7,8,9])
                v=[j for j in q if j.inside==s]
                return sum(j.h*j.h for j in v)/10,-sum(j.e*j.h for j in v)/5
            for r,kind in enumerate(['square','linear']):
                A=terms(0)[r];C=terms(1)[r];B=2*terms(F(1,2))[r]-(A+C)/2
                (lo,_),(hi,_)=interval((A,B,C))
                assert lo>0
                out.append(dict(test=key,inside=int(s),term=kind,coef85=A,coefmid=B,coef90=C,minimum=lo,maximum=hi))
    save('separate',out)
if __name__=='__main__':audit()

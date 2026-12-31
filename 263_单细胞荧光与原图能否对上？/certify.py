"""Exact finite certificates on the supplied decimal observations. No optimizer required."""
from analysis import *
def pivots(A):
    # Rational symmetric elimination with positive leading pivots.
    while A:
        p=A[0][0]; assert p>0,p
        yield p
        A=[[x-row[0]*b/p for b,x in zip(A[0][1:],row[1:])]for row in A[1:]]
def certify():
    result=[];signature=[];detail=[]
    W=read('source/weights')+read('source/prefix_weights')
    dec=100000
    for v in read('source/witness')+read('source/prefix'):
        key=v['case'];g=v['group'];h=v['bg'];d=int(v['div']);j=int(v['free']);pre=int(key[1:]) if key.startswith('T')else 0
        k=int(j!=0 and not pre)
        b=[F(v['b'+str(i)])for i in range(1,11-k)]
        assert min(b)>0 and (not k or not v['b10'])
        y=[(F(r['mean']),F(r['sd'])) for r in read('published') if r['group']==g]
        X=[]
        for r in [r for r in read('source/gil')if r['group']==g][:len(y)]:
            if h=='row'and not r['bg']:break
            X.append([F(r['s'+str(i)])-(F(r['bg'])if h=='row'else 0) for i in range(1,11)if i!=j or pre])
            if pre and len(X)>pre:X[-1][j-1]=F(0)
        assert len(X)==(28 if g=='S'and h=='row' else len(y)) and all(a>0 for x in X for a in x if a!=0) and sum(x.count(0)for x in X)==(len(X)-pre if pre else 0)
        lo,hi=[F(int(v[a+'_units']),dec)for a in ('low','high')]
        assert 0<=lo<hi
        def bound(t,sign,e):
            m,s=y[t];assert m>e and s>=0
            return F(1,10)+F(d,100)*(max(F(0),s+sign*e)/(m-sign*e))**2
        # Feasible side. With one variable free, the attainable interval of R
        # extends from q/(r^2+q) up to (but excluding) 1.
        for t,x in enumerate(X):
            k=int(j!=0 and t>=pre)
            z=[a*u for a,u in zip(b,x)]
            q=sum(a*a for a in z);r=sum(z)
            R=q/(r*r+k*q)
            cmin,cmax=[bound(t,sign,hi)for sign in (-1,1)]
            assert R<=cmax and (cmin<1 if k else cmin<=R),(key,t)
            detail.append([key,t+1,float(R),float(cmin),float(cmax),float(max(cmin,R)if k else R)])
        # Infeasible side.
        B=[w for w in W if w['case']==key]
        if lo>0:
            assert B
            A=[[F(0)for _ in b]for _ in b]
            for w in B:
                t=int(w['frame'])-1;sign=int(w['sign']);a=F(w['weight'])
                k=int(j!=0 and t>=pre)
                assert a>0 and 0<=t<len(X) and sign in (-1,1) and (sign==1 or not k)
                c=bound(t,sign,lo)
                x=X[t]
                for l,u in enumerate(x):
                    for i,z in enumerate(x):
                        A[l][i]+=a*sign*u*z*((1-k*c)*(i==l)-c)
            pv=list(pivots(A));assert len(pv)==len(b)
            signature.extend([key,i+1,float(p)]for i,p in enumerate(pv))
        else:assert not B
        result.append([key,g,h,d,j,len(X),float(lo),float(hi),len(B),'+'.join(w['frame']for w in B) or 'none',int(hi<P[g][0][5])])
        print(key,g,h,d,j,float(lo),float(hi))
    write('bounds','case group bg div free frames low high terms used fits_half',result)
    write('pivots','case j pivot',signature)
    write('feasible','case frame R_min cmin cmax selected',detail)
if __name__=='__main__':certify()

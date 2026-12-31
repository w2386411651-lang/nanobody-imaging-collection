"""Independent re-fit, no projection matrices or leverage formula."""
from decimal import Decimal as D,localcontext

def refit(x,y,delta):
    with localcontext() as ctx:
        ctx.prec=70
        def dec(t): return D(t.numerator)/D(t.denominator)
        xs=list(map(dec,x));ys=list(map(dec,y))
        n=len(xs)
        mse0=mse1=D(0)
        for i in range(n):
            X=xs[:i]+xs[i+1:];Y=ys[:i]+ys[i+1:]
            xb=sum(X)/(n-1);yb=sum(Y)/(n-1)
            beta=sum((a-xb)*(b-yb)for a,b in zip(X,Y))/sum((a-xb)**2 for a in X)
            err=ys[i]-yb
            mse0+=err**2
            mse1+=(err-beta*(xs[i]-xb))**2
        mse0/=n;mse1/=n
        assert abs(mse1-mse0-dec(delta))<D('1e-50')
        return (format(mse0.sqrt(),'.8f'),format(mse1.sqrt(),'.8f'))

"""Extra information from the number of cross-group concordant pairs."""
from rankmath import *
def pairs(k,n):
    a,b=divmod(k,n)
    return n*a*(a-1)//2+b*a
def Q(k,d,e):
    return k+pairs(k,d)+pairs(k,e)
def cross_need(d,e,C):
    return next((k for k in range(d*e+1) if C+Q(k,d,e)>0),None)
if __name__=='__main__':
    rows=[]
    for name,r in labels.items():
        for d in range(64,101):
            e=124-d
            for how,add in [('free',-A(e)),('nonnegative',0),('perfect',A(e))]:
                c=2*A(d)-limits(100,r)[1]+A(e)+add-A(124)
                k=cross_need(d,e,c)
                if k:
                    assert c+Q(k-1,d,e)<=0<c+Q(k,d,e)
                rows.append(dict(metric=name,d=d,e=e,added=how,total=d*e,
                     C_without_cross=c,sufficient=k,share=F(k,d*e)if k!=None else None,
                     lower_at_k=(c+Q(k,d,e))/A(124)if k!=None else None))
                if d in(64,100)and r==82:print(rows[-1])
    save('cross',rows)

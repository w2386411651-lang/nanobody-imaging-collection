"""Geometric centers with ordinary raw-scale sample errors. See methods.md."""
from base import *
from functools import lru_cache
@lru_cache(None)
def levels(n,t,a,u,k):
    d,D=root((u/a)**2*F(n*n*(n-1),t*k*(n-k)))
    def bisect(v):
        l=F(0);h=F(1)
        for _ in range(48):
            m=(l+h)/2
            if (m+v)**k*m**(n-k)>1:h=m
            else:l=m
        return l,h
    l=bisect(D)[0];h=bisect(d)[1]
    assert (l+D)**k*l**(n-k)<=1<=(h+d)**k*h**(n-k) and l>0
    return [(a*(l+d),a*(h+D))]*k+[(a*l,a*h)]*(n-k)
def var_bounds(y,n,t):
    f=F(t,n*n*(n-1));L=H=F(0)
    for (a,A),(b,B) in combinations(y,2):
        L+=max(0,a-B,b-A)**2;H+=max(abs(a-B),abs(A-b))**2
    return L*f,H*f
def options(l,h):
    return [(l+h)/2,(99*l+h)/100,(l+99*h)/100]
def check(B,n,t):
    (a,A),(b,Bb),(c,C),(u,U),(v,V),(w,W)=B
    if a*c>Bb or A*C<b:return 'no','centers',[]
    delta=root(F(2*n*(n-1),t)*U**2)[1]
    mz=C+(n-1)*W/root(F(t))[0]
    if a*w-delta*root(W**2+F(t,n-1)*mz*mz)[1]>V:
        return 'no','spread',[]
    for x in options(max(a,b/C),min(A,Bb/c)):
      for z in options(max(c,b/x),min(C,Bb/x)):
       for i,j in product(options(u,U),options(w,W)):
        assert a<=x<=A and b<=x*z<=Bb and c<=z<=C and u<=i<=U and w<=j<=W
        small=large=None
        for k,l,s in product(range(1,n),range(1,n),(0,1)):
            X=levels(n,t,x,i,k)
            Z=levels(n,t,z,j,l)
            if s:Z=Z[::-1]
            Y=[(r*h,R*H)for (r,R),(h,H)in zip(X,Z)]
            lo,hi=var_bounds(Y,n,t)
            if hi<V*V and not small:small=[k,l,s]
            if lo>v*v and not large:large=[k,l,s]
            if small and large:
                return 'yes','path',[x,z,i,j,*small,*large]
    return 'unknown','no_proof',[]
def run():
    d={};rows=[]
    for tab in ('reported','external'):
        for r in inp('source/'+tab):
            n=int(r['n']);t=n if tab=='external'else 1
            if n<3:continue
            for width in (F(1,2),F(1)):
                answer,why,p=check(box(r,width),n,t)
                d[tab,r['row'],str(width)]=answer
                rows.append([tab,r['row'],str(width),answer,why,*p,*(['']*(10-len(p)))])
    put('geo_paths','table row width G proof a c u w x_lowcase z_lowcase reverse_lowcase x_highcase z_highcase reverse_highcase',rows)
    print('G, n>=3',Counter((k[0],k[2],v)for k,v in d.items()))
    for r in rows:
        if r[4]in ('no_proof','spread'):print(r[:5])
    return d
if __name__=='__main__':run()

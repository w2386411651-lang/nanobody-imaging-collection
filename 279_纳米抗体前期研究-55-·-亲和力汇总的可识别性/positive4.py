"""Exact half-place SEM certificate for row 18, n=4. Run from study root.

Use rows s=(s1,s2,s3) of signs with s1*s2*s3=1 from the nonconstant
Hadamard columns. Every sample with the given moments can be written
    x_i=X+sqrt(3)*u*s_i.e,  z_i=Z+sqrt(3)*w*s_i.f
with unit e,f. Put rho=e.f=(Y-XZ)/(3*u*w), L=Z*u*e+X*w*f. The product
has SEM v=|L+sqrt(3)*u*w*B(e,f)|, with B(e,f)_1=e2*f3+e3*f2 and cyclic.
The identity |B(e,f)|^2=1+rho^2-2*sum(e_i*f_i)^2 <=1+rho^2/3 gives
a first test. As |rho|<=0.4 here, |sqrt(3)*B(e,f)|<1.8.

Let p,q be unit vectors along e+f and e-f, respectively. They are
orthogonal. Set h=(24*p-7*q)/25 of unit length. Then
    F=h.B(e,f)=h.((1+rho)/2*B(p,p)-(1-rho)/2*B(q,q))
is affine in rho for fixed p,q. We certify |F|<0.93 over the range
-167/500 <= rho <= -1/4. Thus v >= h.L - 0.93*sqrt(3)*u*w and
    25*h.L=24*(X*w+Z*u)*sqrt((1+rho)/2)
             +7*(X*w-Z*u)*sqrt((1-rho)/2).

Proof the integer grid covers the continuous range:
* Maximize |F| over SO(3) frames [p q p cross q] at each rho endpoint.
  F is unchanged by flipping the signs of any two coordinate axes together
  for all vectors. Thus a representing unit quaternion may have largest
  absolute component in the scalar position (left multiply by 1,i,j,k).
  Its overall sign can also be changed.
* Scale the quaternion to scalar component K=30. Rounding the remaining
  three entries to the nearest integers changes it by <=sqrt(3)/2.
  The dot product is positive and before rounding the length is >=K.
  Thus the angle beta between quaternions satisfies sin(beta)<=sqrt(3)/(2K)
  by distance to the rounded line. The relative frame rotation has angle
  alpha=2*beta, so alpha^2 <= 4*tan(beta)^2 <= 12/(4*K*K-3).
* Along the short rotation path parametrized by angle, h,e,f and their
  first two derivatives have norm <=1. The trilinear form h.B(e,f) has
  norm <=2/sqrt(3) by the first inequality above and homogeneity. Thus
  |F''|<=9*2/sqrt(3)<21/2. At either signed global maximum F'=0. The
  nearest rounded rotation loses at most (21/4)*alpha^2 in signed score.
* The grid test certifies |F|<=0.91 on all rounded frames, so the global
  bound is 0.91+63/(4*K*K-3)<0.93. No floating point tests are used.

Each box is tested by the norm bound or the sharper projection bound.
In the norm test t*(b-t) is concave in t=X*Z, where b is the low end
of Y. In the projection test both multipliers are checked nonnegative.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import isqrt
import csv


def get_box():
    with Path('source/reported.csv').open(encoding='utf-8-sig',newline='') as f:
        r,=[row for row in csv.DictReader(f) if row['row']=='18']
    assert int(r['n'])==4
    def interval(t):
        d,_,p=t.lower().partition('e')
        eps=Q(10)**(int(p or 0)-len(d.partition('.')[2]))/2
        return Q(t)-eps,Q(t)+eps
    B=[interval(r[k]) for k in 'XYZuvw']
    assert min(l for l,h in B)>0
    return B


def grid(K=30):
    # First two rotation columns (a,b,c)/d and (x,y,z)/d.
    for i in range(-K,K+1):
        for j in range(-K,K+1):
            for k in range(-K,K+1):
                d=K*K+i*i+j*j+k*k
                a,b,c=K*K+i*i-j*j-k*k,2*(i*j+K*k),2*(i*k-K*j)
                x,y,z=2*(i*j-K*k),K*K-i*i+j*j-k*k,2*(j*k+K*i)
                r,s,t=24*a-7*x,24*b-7*y,24*c-7*z
                P=b*c*r+a*c*s+a*b*t
                Qv=y*z*r+x*z*s+x*y*t
                for m,n in [(-167,500),(-1,4)]:
                    # F=((1+rho)*P-(1-rho)*Qv)/(25*d^3), rho=m/n.
                    assert 100*abs((n+m)*P-(n-m)*Qv) <= 91*25*n*d**3
    assert Q(91,100)+Q(63,4*K*K-3)<Q(93,100)
    return (2*K+1)**3


def floor_sqrt(a):
    return Q(isqrt((10**16*a.numerator)//a.denominator),10**8)


def ok(B):
    (a,A),(b,D),(c,C),(u,U),(v,V),(w,W)=B
    lo=min((b-A*C)/(3*u*w),(b-A*C)/(3*U*W))
    hi=max((D-a*c)/(3*u*w),(D-a*c)/(3*U*W))
    assert Q(-334,1000)<=lo<=hi<=Q(4,10)
    # the exact residual norm gives the fallback global upper bound
    T2=(a*w)**2+(c*u)**2+Q(2,3)*min(a*c*(b-a*c),A*C*(b-A*C))
    if T2>(V+Q(18,10)*U*W)**2:return 'norm'
    if a*w<C*U:return False
    L=(24*(a*w+c*u)*floor_sqrt((1+lo)/2)+7*(a*w-C*U)*floor_sqrt((1-hi)/2))/25
    if hi<=Q(-1,4) and L>V+Q(17321,10000)*Q(93,100)*U*W:return 'projection'
    return False


def split(B):
    stack=[(B,0)]
    from collections import Counter
    cnt=Counter()
    mass=Q(0)
    while stack:
        Z,k=stack.pop()
        method=ok(Z)
        if method:
            cnt[method]+=1
            mass+=Q(1,2**k)
            continue
        if k>55: raise ValueError('not closed')
        j=[0,2,1,5,3][k%5]
        a,b=Z[j];m=(a+b)/2
        for l,r in [(a,m),(m,b)]:stack.append((Z[:j]+[(l,r)]+Z[j+1:],k+1))
    assert mass==1
    return dict(cnt)


def verify():
    if not __debug__:
        raise RuntimeError('Run without -O for exact checks.')
    assert Q(17321,10000)**2>3 and Q(18,10)**2>3+Q(4,10)**2
    n=grid()
    counts=split(get_box())
    print('Checked rotations per endpoint:',n)
    print('Excluded all boxes:',counts,'Total:',sum(counts.values()))
    return counts


if __name__=='__main__':
    verify()

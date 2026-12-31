"""Exact projected-product bounds for n=4. All numbers below are rational or
outward-rounded with integer square roots. See methods.md for the proof."""
from core import *
def root(q):
    scale=10**24
    m=isqrt(q.numerator*scale**2//q.denominator)
    return F(m,scale),F(m+1,scale)
def rot(k):
    return (1-k*k)/(1+k*k),2*k/(1+k*k)
def cubic_test(f,l=F(-231,200),h=F(231,200),depth=12):
    # Bernstein coefficients for a cubic on [l,h], by exact interpolation
    a,b,c,d=[f(l+(h-l)*i/3)for i in range(4)]
    if min(a,d)<=0:return False
    if min(-5*a+18*b-9*c+2*d,2*a-9*b+18*c-5*d)>0:return True
    return depth>0 and cubic_test(f,l,(l+h)/2,depth-1)and cubic_test(f,(l+h)/2,h,depth-1)
def cert(rho,k,R):
    c,s=rot(k)
    A=(c*c-s*s+rho)/2;C=rho-A;m=c*c*s*s
    # Complete a square in the tangent plane. The determinant numerator
    # is affine in J and this choice of lambda makes the J term vanish.
    if m<=0 or C>=0 or R<=abs(rho)*F(231,200):return False
    def lam(K):return R+A*K-m*(R+rho*K)/(C*C+m)
    if lam(F(0))<=abs(C):return False
    def f(K):
        L=lam(K)
        return (R+A*K-L)*(L*L-C*K*L-C*C)+m*(L*K*K+4*C*K/3)
    return cubic_test(f)

def projection(B,row,verbose=False):
    (a,A),(b,D),(c,C),(u,U),(v,V),(w,W)=B
    left,g,r0,r1={18:(-333,108,872,1170),15:(-344,35,833,1005)}[row]
    l,k,R,S,h=[F(z,1000)for z in (left,g,r0,r1,350)]
    assert l<=(b-A*C)/(3*u*w)<0<(D-a*c)/(3*u*w)<=h
    assert cert(l,k,R) and cert(h,k,S)
    t,s=rot(k);rt=root(F(3))[1]
    def line(p,q):return (p*h-q*l)/(h-l),(q-p)/(h-l)
    e,d=line(root((1+l)/2)[0],root((1+h)/2)[0])
    f,g=line(root((1-l)/2)[0],root((1-h)/2)[0])
    M,T=line(R,S)
    m,r=t*e-s*root((1-l)/2)[1],t*d
    z,y=t*e+s*f,t*d+s*g
    assert min(r,y,M,T)>0
    assert r*c/W+y*a/U-rt*T>0
    # Drop rho term if positive, else substitute (b-X*Z)/(3*i*j).
    # The lower extension is separately concave in X,Z,i,j.
    def bound(X,Z,i,j):
        delta=b-X*Z
        return m*Z*i+z*X*j-V-rt*i*j*M + min(0,delta)*(r*Z/j+y*X/i-rt*T)/3
    q=min(bound(*p)for p in product((a,A),(c,C),(u,U),(w,W)))
    if verbose:print(row,'relative margin',float(q/V))
    return q>0
if __name__=='__main__':
 for i,width in [(18,F(1,2)),(15,F(1))]:
    row=next(r for r in inp('source/reported')if int(r['row'])==i)
    print('project',projection(box(row,width),i,True))

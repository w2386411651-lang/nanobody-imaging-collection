"""Exact secondary analysis of seven supplied BLI_6 point readings.
Run with Python 3.11+ in this directory. Standard library. No solver imports.
"""
from fractions import Fraction as F
from math import prod, gcd, lcm, isqrt
from pathlib import Path
from functools import total_ordering
from dataclasses import dataclass
import hashlib
import json

if not __debug__:
    raise RuntimeError("Please run without -O")
root = Path(__file__).resolve().parent
record = json.loads((root / "data.json").read_bytes())["BLI_6"]
assert record["rows"] == [10,9,8,7,6,5,4]
x = tuple(F(v)/125 for v in record["x"])
y = tuple(map(F,record["l"]))
assert x == (1,2,4,8,16,32,64) and record["u"] == record["l"]
digest = hashlib.sha256(json.dumps(record,sort_keys=True).encode()).hexdigest()

def sgn(a):
    return (a>0)-(a<0)

@total_ordering
@dataclass(frozen=True,eq=False)
class R:
    """a+b*sqrt(D) for a fixed nonsquare positive integer D in each calculation."""
    a:F
    b:F
    D:int

    def cast(self,o):
        if isinstance(o,R):
            assert o.D == self.D
            return o
        return R(F(o),F(0),self.D)
    def __neg__(self):
        return R(-self.a,-self.b,self.D)
    def __add__(self,o):
        o=self.cast(o)
        return R(self.a+o.a,self.b+o.b,self.D)
    __radd__=__add__
    def __sub__(self,o):
        return self+(-o)
    def __rsub__(self,o):
        return (-self)+o
    def __mul__(self,o):
        o=self.cast(o)
        return R(self.a*o.a+self.b*o.b*self.D,self.a*o.b+self.b*o.a,self.D)
    __rmul__=__mul__
    def inverse(self):
        norm=self.a*self.a-self.b*self.b*self.D
        assert norm != 0
        return R(self.a/norm,-self.b/norm,self.D)
    def __truediv__(self,o):
        return self*self.cast(o).inverse()
    def __rtruediv__(self,o):
        return o*self.inverse()
    def __pow__(self,n):
        assert n>=0 and type(n) is int
        out=self.cast(1)
        for _ in range(n):
            out=out*self
        return out
    def sign(self):
        a,b=self.a,self.b
        if a*b>=0:
            return sgn(a) or sgn(b)
        return sgn(a)*sgn(a*a-self.D*b*b)
    def __eq__(self,o):
        return (self-o).sign()==0
    def __lt__(self,o):
        return (self-o).sign()<0
    def __abs__(self):
        return self if self>=0 else -self

def dec(n,p):
    return ('-' if n<0 else '')+str(abs(n)//10**p)+'.'+str(abs(n)%10**p).zfill(p)

def bound(v,p=16):
    # Each bracket is obtained by exact sign comparisons only.
    m=10**p
    lo,hi=-m,m
    while v*m<lo:
        lo*=2
    while v*m>=hi:
        hi*=2
    while hi-lo>1:
        mid=(lo+hi)//2
        if v*m>=mid:
            lo=mid
        else:
            hi=mid
    assert F(lo,m)<=v<F(hi,m)
    return [dec(lo,p),dec(hi,p)]

def root_plus(coef):
    den=lcm(*(F(v).denominator for v in coef))
    p=[int(v*den) for v in coef]
    A,B,C=(v*(1 if p[0]>0 else -1)//gcd(*p)for v in p)
    D=B*B-4*A*C
    assert A>0 and C<0 and isqrt(D)**2<D
    q=R(F(-B,2*A),F(1,2*A),D)
    assert q>0 and (A*q+B)*q+C==0
    return q,[str(v)for v in (A,B,C)]

def dot(w,v):
    return sum(a*b for a,b in zip(w,v))

def check_fit(ids,fn,e):
    res=[fn(t)-z for t,z in zip(x,y)]
    assert e>0
    assert all(res[i]==(-1)**j*e for j,i in enumerate(ids))
    assert all(abs(z)<e for i,z in enumerate(res)if i not in ids)
    return {'active_zero_based':ids,'max_error':bound(e),
            'residuals_prediction_minus_observation':[bound(z)for z in res]}

def nodes(ids):
    return ([x[i]for i in ids],[y[i]for i in ids])

def vand(t):
    return [prod(u-v for v in t if u!=v)for u in t]

def dual_root(ids):
    # Maximize -w.y / ||w||_1 among normals indexed by q. Stationarity
    # proposes a q; primal and dual equality prove globality independently.
    t,z=nodes(ids)
    r=[u**(len(ids)-4)/v for u,v in zip(t,vand(t))]
    A,B,C=[-sum(v*u**j*a for u,v,a in zip(t,r,z)) for j in range(3)]
    a,b,c=[sum(abs(v)*u**j for u,v in zip(t,r)) for j in range(3)]
    q,P=root_plus((A*b-B*a,A*c-C*a,B*c-C*b))
    w=[v*(q+u)**2 for u,v in zip(t,r)]
    e=-dot(w,z)/sum(map(abs,w))
    assert all(sgn(v)==(-1)**i for i,v in enumerate(w))
    assert dot(w,t)==1
    assert e==(A*q*q+2*B*q+C)/(a*q*q+2*b*q+c)
    return q,P,w,e

def check_normal(t,w,H):
    # H(K) denotes the numerator for D(K)=product_i(K+t_i).
    # Both sides have degree <=len(t)-1, so evaluation at len(t)
    # distinct rational points proves the polynomial identity exactly.
    for K in range(len(t)):
        assert sum(v*u*prod(K+a for a in t if a!=u)for u,v in zip(t,w))==H(K)

def unconstrained_mixture():
    ids=(0,1,3,4,6)
    t,z=nodes(ids)
    q,P,w,e=dual_root(ids)
    check_normal(t,w,lambda K:K*K*(K-q)**2)
    assert sum(w)==0 and sum(v/u for u,v in zip(t,w))==0
    r,s,h=t[:3]
    p0,p1,p2=z[0]+e,z[1]-e,z[2]+e
    H1=(p1-p0)*r*s/(s-r)
    H2=(p2-p1)*s*h/(h-s)
    U1=q*r*s/(q+r)/(q+s)
    U2=q*s*h/(q+s)/(q+h)
    A=(H2-H1)/(U2-U1)
    c=H1-A*U1
    a=p0+c/r-A*r/(r+q)
    assert A>0 and c>0
    out=check_fit(ids,lambda v:a-c/v+A*v/(q+v),e)
    # Three columns 1, 1/t and t/(q+t) are independent.
    assert r<s<h and U2>U1
    for u in (F(1,10),F(1,1000),F(1,10**8)):
        assert all(abs((a-c/u)+(c/u)*v/(v+u)+A*v/(q+v)-zz)<=e+c*u
                   for v,zz in zip(x,y))
    out.update(q_polynomial=P,q=bound(q),limit_a=bound(a),limit_c=bound(c),
               amplitude=bound(A),weights=[bound(v) for v in w],attained=False)

    # A certificate of the baseline cost of near-optimal approximations.
    D=prod(t)
    T=sum(1/v for v in t)
    n0,n1,n2=[sum(abs(v)*u**(-j) for u,v in zip(t,w))*(2 if j==1 else 1)
              for j in range(3)]
    B=a-c*(2/q+T)+c*n1/n0
    G=c*c*q*q/(D*n0)
    E=D*n2/(q*q)
    assert G>0 and E>0
    for u in (F(1,3),F(3),F(5)):
        W=[v*(u+r)**2/(r*r)for r,v in zip(t,w)]
        check_normal(t,W,lambda K:(K-q)**2*(K-u)**2)
        S=sum(W)
        assert S==u*u*q*q/D and S>0
        assert sum(v/r for v,r in zip(W,t))==S*(2/u+2/q+T)
        assert sum(map(abs,W))==n0+n1*u+n2*u*u
    out['baseline_cost']={'B':bound(B),'G':bound(G),'E':bound(E),
                           'upper_by_slack':{}}
    for exp in (2,3,4,6):
        eta=F(1,10**exp)
        u=eta*D*n0/(c*q*q)
        W=[v*(u+r)**2/(r*r)for r,v in zip(t,w)]
        upper=B-G/eta+E*eta
        assert (dot(W,z)+(e+eta)*sum(map(abs,W)))/sum(W)==upper
        out['baseline_cost']['upper_by_slack'][str(eta)]=bound(upper)
    return out,e

def nonnegative():
    ids=(0,1,3)
    t,z=nodes(ids)
    q,P,w,e=dual_root(ids)
    check_normal(t,w,lambda K:(K-q)**2)
    assert sum(w)==q*q/prod(t)>0 and q*q<8
    A=(z[0]+e)*(q+t[0])/t[0]
    assert A>0
    out=check_fit(ids,lambda v:A*v/(v+q),e)
    out.update(q_polynomial=P,q=bound(q),amplitude=bound(A),
               weights=[bound(v)for v in w],base='0',attained=True)
    return out,e,q

def free_single():
    ids=(0,1,3,6)
    t,z=nodes(ids)
    h,j,m,n=t
    R0=(j-h)*(n-m)/(m-h)/(n-j)
    d=z[1]-z[0]; g=z[3]-z[2]
    # For f=a+A t/(t+q), the differences between equal-sign contacts
    # determine q as a positive root, without searching over e.
    h1=(z[2]-z[0])/(m-h)
    h2=(z[3]-z[1])/(n-j)
    q,P=root_plus((h1-h2,h1*(m+h)-h2*(n+j),h1*m*h-h2*n*j))
    A=h1*(q+m)*(q+h)/q
    a=(z[0]+z[1]-A*h/(q+h)-A*j/(q+j))/2
    e=a+A*h/(q+h)-z[0]
    assert a<0 and A>0
    assert (d-2*e)*(g-2*e)==R0*(z[2]-z[0])*(z[3]-z[1])
    out=check_fit(ids,lambda v:a+A*v/(v+q),e)
    out.update(q_polynomial=P,q=bound(q),amplitude=bound(A),
               base=bound(a),attained=True)
    return out,e,q

def solve_all():
    mixture,e_m=unconstrained_mixture()
    single,e_s,q_s=free_single()
    pos,e_p,q_p=nonnegative()
    assert e_m<F(11,1000)<e_s<F(4,100)<e_p
    assert q_s<2<q_p and q_p*q_p<8
    # Boundary between strict and zero gain proved in boundary.md.
    return dict(free_mixture=mixture,free_single=single,nonnegative_both=pos)

def run():
    global y
    full=y
    report=dict(source_key='BLI_6',source_canonical_sha256=digest,scale='t=x/125',
                intervals='[lower,upper), except indexes and polynomial coefficients',
                **solve_all())
    y=tuple(round(v,4)for v in full)
    assert max(abs(a-b)for a,b in zip(full,y))==F(2,10**17)
    report['sensitivity_rounded_four_decimals']=solve_all()
    y=full
    (root/'boundary.json').write_bytes((json.dumps(report,ensure_ascii=False,indent=2)+'\n').encode())
    for tag in ('free_mixture','free_single','nonnegative_both'):
        r=report[tag]
        print(tag,r['max_error'],r['q'],r.get('base','unattained'))
    print('EXACT CHECK PASSED')

if __name__=='__main__':
    run()

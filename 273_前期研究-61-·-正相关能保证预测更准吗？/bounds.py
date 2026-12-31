"""Publication means only. Python 3.10+, standard library. All optimization in Q."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from itertools import product
from math import lcm
import csv
from hashlib import sha256

def dot(x,y):
    return sum((a*b for a,b in zip(x,y)),F(0))
def mv(M,y):
    if not hasattr(M,'den'):return [dot(r,y) for r in M]
    d=lcm(*(s.denominator for s in y))
    z=[s.numerator*(d//s.denominator) for s in y]
    return [F(sum(a*b for a,b in zip(row,z)),M.den*d) for row in M.ints]
class Matrix(list):
    def __init__(self,rows):
        super().__init__(rows)
        d=self.den=lcm(*(s.denominator for row in self for s in row))
        self.ints=[[s.numerator*(d//s.denominator) for s in row] for row in self]
def q(M,y):
    return dot(mv(M,y),y)
def read(file):
    with Path(file).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def write(file,rows):
    with Path(file).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def display(z):
    return f'{float(z):.10f}'

def data(mode):
    X=[];B=[];A=[]
    for r in read('source/inputs.csv'):
        key=r['id']
        n,m,x,t,y=map(int,(r[c] for c in 'seen missing observed_T100 missing_T100 observed_Y100'.split()))
        if mode in ('partial','paired') and not n: continue
        if mode=='drop30' and key=='P30': continue
        if mode=='paired': m=t=0
        N=n+m
        if key=='P27' and mode in ('primary','drop30'):
            y=int(r['supplement_Y100']);m=0
        if key=='P27' and mode=='two': y=17000;m=4
        X.append(F(x+t,100*N));B.append(F(y,100*N));A.append(F(m,N))
    return X,B,A

@lru_cache(None)
def matrices(x):
    n=len(x);j=F(1,n);u=[v-sum(x)/n for v in x];S=dot(u,u)
    c=(1-j)**-2; lam=c*j/S
    w=[v*v/S for v in u]
    assert max(w)<1-j
    d=[(1-j-v)**-2-c for v in w]
    d0=sum(d);d1=dot(u,d);d2=dot(w,d)
    def entry(i,k):
        a,b=u[i],u[k];h=j+a*b/S
        return j*((i==k)*d[i]-(d[i]+d[k])*h+d0*j*j+(a+b)*j*d1/S+a*b*d2/S)
    K=[[entry(i,k) for k in range(n)]for i in range(n)]
    Q=[[v-lam*u[i]*u[k] for k,v in enumerate(row)]for i,row in enumerate(K)]
    assert all(Q[i][i]>=0 and sum(row)==0 for i,row in enumerate(Q))
    return u,lam,Matrix(K),Matrix(Q)
def config(mode,center):
    x,b,a=data(mode)
    v=[z+s*center for z,s in zip(b,a)]
    return x,v,a,*matrices(tuple(x))
def point(v,a,d,mask):
    bits=iter((mask>>i)&1 for i in range(len(a)))
    return [z+s*d*(2*next(bits)-1) if s else z for z,s in zip(v,a)]

def corners(cfg):
    x,v,a,u,lam,K,Q=cfg
    idx=[i for i,t in enumerate(a) if t]
    Qv=mv(Q,v);Qa=mv(Q,a)
    A=dot(Qv,v);B0=-2*dot(Qv,a);C0=dot(Qa,a)
    B=[4*a[i]*Qv[i] for i in idx]
    C=[4*a[i]*(a[i]*Q[i][i]-Qa[i]) for i in idx]
    D=[[8*a[i]*a[k]*Q[i][k] for k in idx[:r]] for r,i in enumerate(idx)]
    den=lcm(*(z.denominator for z in [A,B0,C0]+B+C+sum(D,[])))
    def cv(z): return z.numerator*(den//z.denominator)
    bb=[cv(B0)];cc=[cv(C0)]
    for b,c,row in zip(B,C,D):
        db=cv(b)
        bb.extend([s+db for s in bb])
        add=[cv(c)]
        for z in row:
            dz=cv(z)
            add.extend([s+dz for s in add])
        cc.extend([s+t for s,t in zip(cc,add)])
    return cv(A),bb,cc,den

def extreme(pol,d,both=True):
    A,B,C,den=pol;p=d.numerator;t=d.denominator
    val=[b*t+c*p for b,c in zip(B,C)]
    def get(fun):
        a=fun(val)
        return F(A*t*t+p*a,den*t*t),val.index(a)
    if both: return get(min),get(max)
    return get(max)

def tangent(v,a,u,lam,d,seed,g):
    # min of the tangent lower bound on each of two half-lines
    k=dot(g,seed)
    y=[z-s*d if r>0 or (not r and h>=0) else z+s*d for z,s,r,h in zip(v,a,u,g)]
    T=dot(u,y);V=2*dot(g,y)-k
    pos=[V-lam*max(0,T)**2];neg=[V-lam*min(0,T)**2]
    switches=sorted((g[i]/u[i],i)for i in range(len(a)) if a[i] and u[i])
    for _,i in switches:
        diff=(v[i]-y[i])*2
        T+=diff*u[i];V+=2*g[i]*diff
        pos.append(V-lam*max(0,T)**2);neg.append(V-lam*min(0,T)**2)
    return min(pos),min(neg)

def refine(cfg,d,seed):
    x,v,a,u,lam,K,Q=cfg
    grad=mv(Q,seed)
    inner=[i for i,t in enumerate(grad) if (seed[i]-v[i])*t>0]
    best=seed[:]
    if inner:
        assert len(inner)==1
        i=inner[0]
        best[i]-=grad[i]/Q[i][i]
        assert abs(best[i]-v[i])<a[i]*d
    return best,inner

def minimum(cfg,d,seed):
    x,v,a,u,lam,K,Q=cfg
    best,inner=refine(cfg,d,seed)
    rev=[2*e-r for e,r in zip(v,seed)]
    # Schur complement (relax one coordinate entirely if it is interior)
    if inner:
        i=inner[0]
        lam=lam*K[i][i]/Q[i][i]
        u=[t-u[i]*h/K[i][i] for t,h in zip(u,K[i])]
        a=a[:];a[i]=F(0)
    def proof(p):
        g=mv(K,p)
        if inner:g=[t-g[i]*h/K[i][i] for t,h in zip(g,K[i])]
        return tangent(v,a,u,lam,d,p,g)
    bound=min(max(r) for r in zip(proof(seed),proof(rev)))
    return best,bound,len(inner)

def certify(cfg,d,seed):
    return minimum(cfg,d,seed)[1]

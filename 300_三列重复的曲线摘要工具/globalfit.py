"""Relieve the K→0 and K→∞ singularities before interval arithmetic.
A relative angle is rounded once. All other inputs use exact source decimals.
"""
import sys
sys.path.insert(0,'../../.research-deps')
from flint import arb as A,acb,ctx
from collections import deque
from fractions import Fraction as F
from math import log2,exp
from functools import lru_cache
from reader import get,dump,write
from restore import data,dot,samplegram,add,times,mul,basis,evaluate
ctx.prec=114
def f(x):return A(x.numerator)/x.denominator if isinstance(x,F)else A(x)
def hull(x,y):return x.union(y)
def endpoints(x):return float(x.lower()),float(x.upper())
def clamp(x,l,r):return A(l).max(x.min(A(r)))
def phasors(R):
 Y=[row[1:]for row in R];Z=[]
 for a,b,c in Y:
  Z.append(acb(f(a-b)/A(2).sqrt(),f(a+b-2*c)/A(6).sqrt()))
 return Z
def powers(R):return [F(sum((v-sum(y)/3)**2 for v in y))for _,*y in R]
def code(R,bits):
 Z=phasors(R);T=powers(R)
 if not any(T):return []
 i=max(range(len(R)),key=lambda j:T[j])
 phases=[]
 for j,t in enumerate(T):
  if j==i or not t:continue
  w=Z[j]*Z[i].conjugate()
  # Exact antipodal or aligned axes are common in the source tables.
  y=R[j][1:];v=R[i][1:]
  if (y[0]-y[1])*(v[0]+v[1]-2*v[2])==(v[0]-v[1])*(y[0]+y[1]-2*y[2]):
   phases.append(0 if w.real>0 else 2**(bits-1));continue
  theta=w.arg()*2**(bits-1)/A.pi()
  k=round(float(theta.mid()))
  assert abs(theta-k)<A('0.5')
  phases.append(k%2**bits)
 return phases
def encode(R,bits):
 return dict(bits=bits,x=[row[0]for row in R],mean=[sum(y)/3 for _,*y in R],sample_var=[v/2 for v in powers(R)],codes=code(R,bits))
def decode(record,uncertain):
 bits=record['bits'];t=[2*F(v)for v in record['sample_var']]
 anchor=max(range(len(t)),key=lambda j:t[j]);it=iter(record['codes']);out=[]
 eps=A.pi()/2**bits
 for j,r in enumerate(t):
  if j==anchor or not r:out.append(acb(f(r).sqrt()));continue
  angle=2*next(it)*eps
  if uncertain:angle+=A(0,eps.upper())
  s,c=angle.sin_cos()
  out.append(acb(c,s)*f(r).sqrt())
 assert next(it,None)is None
 return out
def inner(v,w):return sum((a*b for a,b in zip(v,w)),A(0))
def mean(v):return sum(v)/len(v)
def angle_record(R,bits):return encode(R,bits)
class Profile:
 def __init__(self,R,Z=None):
  self.R=R;self.n=len(R)
  x=[v[0]for v in R];self.top=f(x[-1]);self.W=f(x[-1]/x[0]).log()
  self.al=[f(x[-1]/v).log()for v in x]
  self.be=[f(v/x[0]).log()for v in x]
  self.mean=[f(sum(y)/3)for _,*y in R]
  self.mu=[w-mean(self.mean)for w in self.mean]
  self.Z=phasors(R)if Z is None else Z
  self.Zx=[z.real for z in self.Z];self.Zy=[z.imag for z in self.Z]
  self.M=3*inner(self.mu,self.mu)
  self.T=f(sum(powers(R)))
  self.grid=lru_cache(maxsize=12000)(self._make)
 def _make(self,a,b):
  # h in [a,b]. Precompute monotone endpoint enclosures, including the limits.
  l=f(a);u=f(b)
  E=[((r*l).exp()-1,(r*u).exp()-1)for r in self.al]
  D=[hull((-r*u).exp(),(-r*l).exp())for r in self.be]
  D[0]=A(1)
  H=1-D[-1];R=[(1-v)/H for v in D]
  S=[(r*v-R[j]*self.W*D[-1])/H for j,(r,v)in enumerate(zip(self.be,D))]
  R[0]=A(0);R[-1]=A(1);S[0]=S[-1]=A(0)
  return E,R,S
 def directions(self,l,r,a,b):
  E,R,S=self.grid(a,b)
  c=hull(f(l),f(r))
  vl=f(l);vr=f(r)
  V=[hull(1/(1+vr*y),1/(1+vl*x))for x,y in E];V[-1]=A(1)
  U=[v*t for v,t in zip(V,R)]
  return V,U,c,E,R,S
 def evaluate(self,l,r,a,b,grad=True):
  V,U,c,E,R,S=self.directions(l,r,a,b)
  Ubar=mean(U);C=[v-Ubar for v in U]
  L=inner(U,self.mu);B=inner(C,C).max(A('0.5'))
  B=B.min(A(self.n)/4)
  D=inner(V,V).max(A(1))
  X=inner(V,self.Zx);Y=inner(V,self.Zy)
  N=(X*X+Y*Y)/D
  if not grad:return 3*L*L/B+N
  m0=L.mid()/B.mid()
  res=[w-m0*z for w,z in zip(self.mu,C)]
  m=m0+inner(C,res)/B
  Q=3*m*L;gain=Q+N
  # On s>0 differentiate in log(s). At the lower tail use s directly.
  if l==0:
   Vs=[-z*z*hull(*v) for z,v in zip(V,E)]
  else:Vs=[z*(z-1)for z in V]
  Vh=[-w*v*(1-(1-c)*v)for v,w in zip(V,self.al)]
  Us=[t*v for t,v in zip(R,Vs)]
  lam=A(0) if l==0 or r==1 else -c.mid().log()/((f(a)+f(b))/2)
  if l!=0 and r!=1:Vh=[v*((lam-w)*(1-v)-w*c*v)for v,w in zip(V,self.al)]
  Uh=[t*v+u*w for t,v,u,w in zip(R,Vh,S,V)]
  # envelope derivatives
  M=[6*m*(u-m*v)for u,v in zip(self.mu,C)]
  W=[2*(u*X+v*Y-z*N)/D for u,v,z in zip(self.Zx,self.Zy,V)]
  ds=inner(W,Vs)+inner(M,Us);dh=inner(W,Vh)+inner(M,Uh)
  return gain,ds,dh,lam
 def slope(self,l,r,a,b):
  V,U,c,E,R,S=self.directions(l,r,a,b)
  # normalized mean amplitude times g_n. g_1/g_n=V[0]; the mean slope uses the endpoint difference.
  C=[v-mean(U)for v in U]
  d=inner(C,C).max(A('0.5'));upper=inner(V,V).max(A(1))
  L=inner(U,self.mu)/d
  X=inner(V,self.Zx);Y=inner(V,self.Zy)
  amp=L/(1-V[0])
  return amp>(A(2)/3*(X*X+Y*Y).abs_upper()).sqrt()/upper
 def point(self,t,h):
  V,U,*_=self.directions(t,t,h,h)
  u=mean(U);C=[x-u for x in U]
  D=inner(V,V).sqrt()
  return 3*inner(U,self.mu)**2/inner(C,C),[v/D for v in V]
 def change(self,t,h,ref):
  m,v=self.point(t,h);w,q=ref
  minus=[x-y for x,y in zip(v,q)]
  plus=[x+y for x,y in zip(v,q)]
  return m-w+inner(minus,self.Zx)*inner(plus,self.Zx)+inner(minus,self.Zy)*inner(plus,self.Zy)
 def at(self,p,h):
  c=1/(1+(-f(h)*f(p)).exp())
  return self.evaluate(c,c,h,h,False)
 def k(self,c,h):
  return self.top*( (f(c)/(1-f(c))).log()/f(h)).exp()
def solve(model,seed,tol=0.00025,maxnodes=120000,margin=(1,2)):
 n=model.n
 H,J=map(F,margin)
 p0,h0=seed[:2];h0=max(float(H),min(float(J),h0));witness=model.at(p0,h0).lower()
 ref=model.point(1/(1+(-f(h0)*f(p0)).exp()),h0)
 # Split the compact s interval over a dyadic ladder, with both end faces retained.
 dep=6+int(float(model.W)*float(J)/0.69314718056)
 roots=[F(0)]+[F(1,1<<j)for j in range(dep,-1,-1)]
 todo=deque((l,r,H,J,0)for l,r in zip(roots,roots[1:]))
 accepted=[];count=0;stats=[0,0,0];bail=False
 while todo:
  l,r,a,b,d=todo.popleft();count+=1
  if count>maxnodes:
   accepted.append((l,r,a,b));accepted.extend([box[:4]for box in todo]);bail=True;break
  g,ds,dh,lam=model.evaluate(l,r,a,b)
  if g<witness:stats[0]+=1;continue
  if (ds>0 and r<1)or(ds<0 and l>0):stats[1]+=1;continue
  if (dh>0 and b<J)or(dh<0 and a>H):stats[2]+=1;continue
  if a<b and ((dh>0 and b==J)or(dh<0 and a==H)):
   h=b if dh>0 else a
   todo.append((l,r,h,h,d+1));continue
  if l:
   t=(l+r)/2;w=(a+b)/2
   center=model.change(t,w,ref)
   variation=ds.abs_upper()*(f(t)/f(l)).log()+(dh+lam*ds).abs_upper()*f((b-a)/2)
   if center+variation<0:stats[0]+=1;continue
  # tiling can stop at any depth; the final outer box covers the entire surviving union
  span=float((r-l)/r)
  edge=float(1-l)
  cwidth=span/(max(.001,edge)) if r!=1 else float(r-l)*32
  if l==0:cwidth=2.**max(-40,dep-r.denominator.bit_length())
  hwidth=float(b-a)*max(1.,float(model.W))
  if max(cwidth,hwidth)<tol or d>=75:
   accepted.append((l,r,a,b));continue
  if cwidth>hwidth:
   t=(l+r)/2;todo.extend([(l,t,a,b,d+1),(t,r,a,b,d+1)])
  else:
   t=(a+b)/2;todo.extend([(l,r,a,t,d+1),(l,r,t,b,d+1)])
 assert accepted
 lo=None;hi=None;L=J;U=H;positive=True
 for l,r,a,b in accepted:
  L=min(L,a);U=max(U,b)
  if l:
   t=model.k(l,a if l<F(1,2)else b).lower()
   if lo is None or t<lo:lo=t
  if r<1:
   t=model.k(r,b if r<F(1,2)else a).upper()
   if hi is None or t>hi:hi=t
  if positive and (not l or r==1 or not model.slope(l,r,a,b)):positive=False
 left=any(l==0 for l,_,_,_ in accepted);right=any(r==1 for l,r,_,_ in accepted)
 # additional outward margin for JSON conversion. Check with balls.
 low=0 if left else float(lo)*.999999999999
 high=None if right else float(hi)*1.000000000001
 if not left:assert A(low)<lo
 if not right:assert hi<A(high)
 # h endpoints dyadic throughout; retain conservatively
 hl=float(L)if L.denominator==1 else max(float(H),float(L)-1e-13);hu=float(U)if U.denominator==1 else min(float(J),float(U)+1e-13)
 assert A(hl)<=f(L) and A(hu)>=f(U)
 return dict(K=[low,high],h=[hl,hu],positive=positive,nodes=count,leaves=len(accepted),cap=bail,rejected=stats,tol=tol)
def make(R,bits):
 if bits=='raw':return Profile(R)
 if bits=='common':return Profile(R,[acb(0)]*len(R))
 return Profile(R,decode(encode(R,bits),True))
def trial():
 P=data();seeds=get('seeds')
 from time import perf_counter
 for k in sys.argv[1:]or ['X8','X9','U2','T32','R4D1','X7']:
  for bits in ['raw',12]:
   m=make(P[k],bits);start=perf_counter()
   w=solve(m,seeds[k]['file'],tol=.001,maxnodes=32000)
   print(k,bits,w,round(perf_counter()-start,2),flush=True)
if __name__=='__main__':trial()

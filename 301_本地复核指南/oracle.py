"""Derivative of the profiled least-squares gain. Exact coefficient matrices."""
from optimum import *
from itertools import permutations,product,combinations
from functools import cache
from math import isqrt
from pair import roots
def diff(N,D):return plus(mul(der(N),D),times(mul(N,der(D)),-1))
def scalar(u,k):return [c*k for c in u]
class Oracle:
 def __init__(self,p,h):
  R=raw(p);n=len(R);m=len(R[0])-1;self.n=n;self.m=m;self.R=R
  self.h=h;z,self.L=ints([row[0]**h for row in R])
  flat,self.d=ints(list(chain.from_iterable(row[1:]for row in R)))
  Y=[flat[m*i:m*i+m]for i in range(n)]
  self.V=V=[[m*v-sum(row)for v in row]for row in Y]
  self.var=[dot(a,a)for a in V];self.rad=[roots(F(x))for x in self.var]
  P=[times(poly(z[:i]+z[i+1:]),v)for i,v in enumerate(z)]
  ps=add_all(P);H=[plus(times(v,n),times(ps,-1))[1:]for v in P]
  A=times(squares([add_all([times(v,sum(a))for v,a in zip(H,Y)])]),m)
  B=squares(H);D=squares(P)
  self.ij=list(combinations(range(n),2))
  def part(i,j):return mul(diff(mul(P[i],P[j]),D),mul(B,B))
  base=plus(mul(diff(A,B),mul(D,D)),add_all([times(part(i,i),self.var[i])for i in range(n)]))
  self.coefs=list(zip(base,*[part(i,j)for i,j in self.ij]))
  while not any(self.coefs[-1]):self.coefs.pop()
  self.rs=[roots(F(self.var[i]*self.var[j]))for i,j in self.ij]
 def at(self,K):
  t=F(K)**self.h*self.L
  return [value(a,t)for a in zip(*self.coefs)]
 def triangle(self,c):
  r=2*sum(abs(w)*v[1]for w,v in zip(c[1:],self.rs))
  return 1 if c[0]>r else -1 if c[0]<-r else 0
 def values(self,v):
  return [2*dot(v[i],v[j])for i,j in self.ij]
 def signs(self,s):
  return [2*i*j for i,j in self.ij for i,j in [(s[i],s[j])]]
 def scalar_score(self,c,s):
  r=[2*w*s[i]*s[j] for w,(i,j)in zip(c[1:],self.ij)]
  return [c[0]+sum(a*z[int((a>0)==bool(side))]for a,z in zip(r,self.rs))for side in [0,1]]
 def ratios(self):
  for i,c in enumerate(self.coefs):
   r=2*sum(abs(w)*v[1]for w,v in zip(c[1:],self.rs))
   print(i,round(float(c[0]/r),4)if r else '*',self.triangle(c))
if __name__=='__main__':
 for h in [1,2]:
  q=Oracle(get('external')['X8'],h);print(h,len(q.coefs));q.ratios()

"""Continuous identification in the external X8 example, not a confidence interval."""
from oracle import *
import sys
sys.path.insert(0,'../../.research-deps')
def uniqueness(q):
 s=[q.triangle(c)for c in q.coefs]
 L=s.index(0);U=len(s)-1-s[::-1].index(0)
 assert s==[1]*L+[0]*(U-L+1)+[-1]*(len(s)-U-1)
 ratios=[]
 for i in range(L,U):
  a,b=q.coefs[i:i+2]
  r=next(t for t in [F(u,v)for u,v in zip(a[1:],b[1:])if u*v>0]if q.triangle([x-t*y for x,y in zip(a,b)])==1)
  ratios.append(r)
 return [L,U,ratios]
def orders(q):
 p=list(permutations(range(q.m)))
 choices=[[[a[j]for j in w]for w in p]for a in q.V]
 labels=list(product(range(len(p)),repeat=q.n-1))
 V=[q.values([choices[0][0]]+[c[i]for i,c in zip(t,choices[1:])])for t in labels]
 return labels,V
def resp(q,K):
 import numpy as np
 c=q.at(F(str(K)));r=max(abs(c[0]),max(abs(a)*b[1]for a,b in zip(c[1:],q.rs)))
 a=float(c[0]/r);W=np.zeros((q.n,q.n))
 for (i,j),z,(v,_) in zip(q.ij,c[1:],q.rs):
  W[i,j]=W[j,i]=float(z*v/r)
 return a,W
def sdp(q,K,sign):
 import numpy as np
 from scipy.optimize import minimize
 # numerical proposal only. Maximize sign*derivative.
 b,W=resp(q,K);T=sign*W;n=q.n
 def fun(theta):
  v=np.stack([np.cos(theta),np.sin(theta)],axis=1);tv=T@v
  return -np.sum(tv*v),2*(v[:,1]*tv[:,0]-v[:,0]*tv[:,1])
 rng=np.random.default_rng(117)
 base=[(s@T@s,s)for s in map(np.array,product([1,-1],repeat=n))]
 _,s=max(base,key=lambda z:z[0]);phi=np.where(s>0,0.,np.pi)
 for j in range(10):
  if j:phi=minimize(fun,rng.uniform(-np.pi,np.pi,n),jac=True,method='BFGS',options={'gtol':1e-11}).x
  c=np.cos(phi[:,None]-phi[None,:])
  d=(T*c).sum(axis=1)
  v=sign*b+sum(d)
  eig=np.linalg.eigvalsh(np.diag(d)-T)
  if min(eig)>-1e-7:return v,phi,d
 raise ArithmeticError(K)
def posdef(A):
 A=[[F(e)for e in row]for row in A]
 for j,row in enumerate(A):
  if row[j]<=0:return False
  for v in A[j+1:]:
   t=v[j]/row[j]
   for k in range(j,len(A)):v[k]-=t*row[k]
 return True
def rational_unit(theta):
 import numpy as np
 # Rational parametrization of the circle; numerical suggestions are not evidence.
 v,w=float(np.cos(theta)),float(np.sin(theta))
 t=F(round(w/(1+abs(v))*10**10),10**10)
 return [(1-t*t)/(1+t*t)*(1 if v>=0 else -1),2*t/(1+t*t)]
def sharp(q,s,lo,given=None):
 hi=lo+F(1,1000)
 u,v=(lo,hi)if s<0 else(hi,lo)
 c=q.at(u);n=q.n;B=10**15
 r=max(abs(c[0]),max(abs(a)*b[1]for a,b in zip(c[1:],q.rs)))
 M=round(F(s*c[0]*B)/r);A=[[0]*n for _ in range(n)]
 for (i,j),a,(l,h) in zip(q.ij,c[1:],q.rs):
  num=round(s*a*l*B/r)
  assert max(abs(num-s*a*x*B/r)for x in [l,h])<=1
  A[i][j]=A[j][i]=num
 if given is None:
  _,theta,dual=sdp(q,float(u),s)
  d=[round(float(t)*B)for t in dual]
  extra=(-M-sum(d)-n*n-1)//(2*n)
  assert extra>0
  d=[t+extra for t in d]
 else:d=given["dual"]
 assert M+sum(d)+n*n+1<0 and posdef([[int(i==j)*d[i]-A[i][j]for j in range(n)]for i in range(n)])
 # strict sign reversal on the inner side, witnessed in R^2
 c=q.at(v)
 if given is None:
  _,phi,_=sdp(q,float(v),s);U=[rational_unit(x)for x in phi]
 else:U=[list(map(F,row))for row in given['unit_vectors']]
 assert all(dot(x,x)==1 for x in U)
 lb=s*c[0]
 for (i,j),a,(l,h) in zip(q.ij,c[1:],q.rs):
  w=2*s*a*dot(U[i],U[j]);lb+=min(w*l,w*h)
 assert lb>0
 return dict(lo=lo,hi=hi,side=s,outer=u,dual=d,inner=v,unit_vectors=U)
def discrete_proof(q,V,labels,s,lo):
 hi=lo+F(1,1000)
 u,v=(lo,hi)if s<0 else(hi,lo)
 def score(K):
  c=q.at(K)
  return max((s*(c[0]+dot(c[1:],row)),j)for j,row in enumerate(V))
 assert score(u)[0]<0
 value,index=score(v);assert value>0
 perms=list(permutations('123'))
 return dict(lo=lo,hi=hi,order=['123']+[''.join(perms[i])for i in labels[index]])
def positive(q,left,right,depth=0):
 # All completions. Bound sum centered means via pairwise differences.
 assert depth<22
 m,n=q.m,q.n
 mu=[mean(row[1:])for row in q.R]
 g=[(1/(1+(right/row[0])**q.h),1/(1+(left/row[0])**q.h))for row in q.R]
 gg=sum(v*v for v,_ in g)
 upper=sum(v*roots(F(q.var[i]*(m-1),m)/(m*q.d)**2)[1]for i,(_,v)in enumerate(g))/gg
 low=ss=0
 for i,j in q.ij:
  a=max(F(0),g[j][0]-g[i][1]);b=g[j][1]-g[i][0]
  low+=min((mu[j]-mu[i])*a,(mu[j]-mu[i])*b);ss+=b*b
 if low>ss*upper:return 1
 mid=(left+right)/2
 return positive(q,left,mid,depth+1)+positive(q,mid,right,depth+1)
def proof(P):
 result={}
 for h,perms,summary in [(1,[10337491,28803204],[9521892,29751065]),(2,[20196432,26417697],[19924937,26639205])]:
  q=Oracle(P['X8'],h);u=uniqueness(q);labels,V=orders(q);assert len(V)==7776
  free=[sharp(q,s,F(a,1000))for s,a in zip([-1,1],summary)]
  par=[discrete_proof(q,V,labels,s,F(a,1000))for s,a in zip([-1,1],perms)]
  l=free[0]['lo'];r=free[1]['hi']
  assert q.R[0][0]<l<r<q.R[-1][0]
  parts=positive(q,l,r)
  # Direct derivative vs Gram coefficient construction.
  for target in [[],*[v['order'] for v in par]]:
   R=q.R if not target else [[row[0]]+[row[int(i)]for i in order]for order,row in zip(target,q.R)]
   A,L=derivative(R,h)
   S=q.V if not target else [[v[int(i)-1]for i in p]for v,p in zip(q.V,target)]
   G=[w[0]+dot(w[1:],q.values(S))for w in q.coefs]
   assert L==q.L and G==times(A,gcd(*G))
  result[h]=dict(unique=u,all_permutations=par,all_completions=free,positive_blocks=parts)
  print(h,parts,par,flush=True)
 dump('bounds',result)
if __name__=='__main__':proof(get('external'))

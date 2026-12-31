"""Independent rational construction. The data here are entirely synthetic."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import json,math
def fit(x,y,poles):
 # Solve for a free intercept and one amplitude per selected positive pole.
 M=[[F(1)]+[q/(q+k)for k in poles]+[r]for q,r in zip(x,y)]
 for j in range(len(M)):
  scale=M[j][j]
  assert scale
  M[j]=[z/scale for z in M[j]]
  for i in range(len(M)):
   if i!=j:M[i]=[a-M[i][j]*b for a,b in zip(M[i],M[j])]
 return [row[-1]for row in M]
def demo(n,A,B,poles,delta):
 x=list(map(F,range(1,n+1)))
 L=list(map(F,poles))
 def w(t):
  sign=(-1)**n
  return sign*math.prod((t+q)**2 for q in L)/math.prod(t-u for u in x if u!=t)
 W=[w(t)for t in x]
 assert sum(W)==0 and all(W)and sum(u*q for u,q in zip(x,W))==int(n%2==0)
 y=[B*t+sum(a*t/(t+q)for a,q in zip(A,L))-delta*(1 if w(t)>0 else -1)for t in x]
 assert all(r<s for r,s in zip(y,y[1:]))
 assert all(y[j]>y[i]+(x[j]-x[i])*(y[k]-y[i])/(x[k]-x[i])for i,j,k in combinations(range(n),3))
 assert sum(a*b for a,b in zip(W,y))==-delta*sum(map(abs,W))
 out=dict(x=list(map(str,x)),y=list(map(str,y)),w=list(map(str,W)),delta=str(delta),drop=[])
 assert n==6 and B==0
 for i in range(n):
  X=x[:i]+x[i+1:];Y=y[:i]+y[i+1:]
  for j in range(1,18):
   d=F(1,2**j)
   z=[p*(1+a*d)for p in L for a in [-1,1]]
   c=fit(X,Y,z)
   if min(c[1:])>0:break
  assert all(u>0 for u in c[1:]+z)
  assert all(c[0]+sum(a*t/(t+k)for k,a in zip(z,c[1:]))==b for t,b in zip(X,Y))
  out['drop'].append(dict(omit=i,base=str(c[0]),k=list(map(str,z)),coef=list(map(str,c[1:]))))
 return out
if __name__=='__main__':
 r=demo(6,[1,1],0,[1,5],F(1,100000000))
 print('6 points, strict concavity, all 6 exact deletion constructions passed.')
 Path('six.json').write_bytes((json.dumps(r,indent=1)+'\n').encode())

"""One extra partition. MILP only supplies a witness. Lower certificates use integer component counts."""
from common import *
def parts(edges):
 a=graph(edges);rem={i for i in a if a[i]};P=[]
 while rem:
  v={min(rem)};rem-=v
  while True:
   t=set().union(*(a[i]for i in v))-v
   if not t:break
   v.update(t);rem-=t
  P.append(sorted(v))
 return P
def cost(k,n):return sum(max(0,x-y)for x,y in zip(n,caps[k]))
def counts(k):
 w=[sum(G[i]==k for i in a)for a in parts(miss)]
 S={(0,0,0)}
 for x in [v for v in w if v]+[1]*(len(idx[k])-sum(w)):
  S={(a+x,b,c)for a,b,c in S}|{(a,b+x,c)for a,b,c in S}|{(a,b,c+x)for a,b,c in S}
 return S
def lower():
 d={k:counts(k)for k in caps}
 mi={k:min(cost(k,n)for n in v)for k,v in d.items()}
 print('low',sum(mi.values()),[(k,v)for k,v in mi.items()if v])
 # Track possible global imbalances at a fixed sum of excess costs.
 S={(0,0,0)}
 for k in caps:
  S={(a+n[0],b+n[1],c+n[2]) for a,b,c in S for n in d[k]if cost(k,n)==mi[k]}
 print((214,213,213) in S,len(S))
 return mi
def fit():
 import numpy as np
 from scipy.optimize import milp,LinearConstraint,Bounds
 from scipy.sparse import csr_matrix
 C=parts(miss);n=len(C);g=len(idx);N=(n+2*g)*3
 mat=[];low=[];hi=[]
 def add(v,a,b):
  mat.append([v.get(i,0) for i in range(N)]);low.append(a);hi.append(b)
 for i in range(n):add({3*i+c:1 for c in D},1,1)
 for c in D:add({3*i+c:1 for i in range(n,n+g)},214-int(c!=0),214-int(c!=0))
 for k,v in idx.items():
  w=[sum(G[i]==k for i in a)for a in C]
  add({3*(n+k)+c:1 for c in D},len(v),len(v))
  for c in D:
   row={3*i+c:x for i,x in enumerate(w)};row[3*(n+k)+c]=-1;add(row,-np.inf,0)
   add({3*(n+k)+c:1,3*(n+k+g)+c:-1},-np.inf,caps[k][c])
 obj=np.zeros(N);obj[3*(n+g):]=1
 ans=milp(obj,integrality=np.ones(N),bounds=Bounds(0,640),constraints=LinearConstraint(csr_matrix(mat),low,hi),options={'time_limit':45,'mip_rel_gap':0})
 print(ans.message,ans.fun,ans.mip_dual_bound,flush=True)
 a=np.rint(ans.x).astype(int).reshape(-1,3)
 x={i:int(a[j].argmax())for j,v in enumerate(C)for i in v}
 for k,v in idx.items():
  pool=[i for i in v if i not in x]
  for c in D:
   for _ in range(a[n+k,c]-sum(x.get(i)==c for i in v)):x[pool.pop()]=c
  assert not pool
 assert not any(x[i]!=x[j]for i,j in miss)
 save('one','row s1',[(i,x[i])for i in rows])
 if __debug__:
  L=lower()
  print([(k,list(a[n+k]),L[k],int(cost(k,a[n+k])))for k in caps if cost(k,a[n+k])>L[k]])
if __name__=='__main__':fit()

"""Generate witnesses for maximum fixed-quota zero/positive support. No scores are transferred."""
from ceiling import *
import numpy as np
from scipy.optimize import Bounds,milp,LinearConstraint
from scipy.sparse import coo_matrix
def schedule(n):
 # n=2 uses the three historical rounds; n=3 stands alone.
 z={k:v for k,v in goalset().items()if len(v)>2}
 allrows=sorted(i for v in z.values()for i in v);assert len(allrows)==len(set(allrows))
 V={};a=[];b=[];c=[];lower=[];upper=[]
 def push(t,lo,hi):
  for e,h in t:
   a.append(len(lower));b.append(V.setdefault(e,len(V)));c.append(h)
  lower.append(lo);upper.append(hi)
 def one(cols):push([(e,1)for e in cols],1,1)
 for r in range(n):
  for g,f in product(H,T):push([((r,i,f),1)for i in allrows if G[i]==g],0,Q[g,f])
  for k,v in z.items():
   one([(r,k,f)for f in T]);one([(r,i,'out')for i in sorted(v)])
   for i in sorted(v):
    one([(r,i,f)for f in T])
    for f in T:
     push([((r,k,f),1),((r,i,f),-1),((r,i,'out'),-1)],-2,0)
     push([((r,k,f),1),((r,i,f),1),((r,i,'out'),1)],0,2)
 for k,v in z.items():
  for i in sorted(v):push([((r,i,'out'),1)for r in range(n)],0,1)
  if n==2:
   for i,j in combinations(sorted(v),2):
    usable=all(len(roots('study',h))==1 for h in (i,j)) and rec[i]['method']==rec[j]['method']and rec[i]['equal_key']!=rec[j]['equal_key']
    prior=any(F[i][r]==F[j][r] and any(F[h][r]!=F[i][r]for h in v)for r in T)
    if usable and not prior:push([((r,h,'out'),1)for r in range(n)for h in (i,j)],0,1)
 M=coo_matrix((c,(a,b)),shape=(len(lower),len(V))).tocsr()
 res=milp(np.zeros(len(V)),integrality=1,bounds=Bounds(0,1),constraints=LinearConstraint(M,lower,upper),options={'time_limit':50})
 print(n,res.message,flush=True)
 assert res.x is not None
 return [fill({i:f for i in allrows for f in T if res.x[V[r,i,f]]>0.5})for r in range(n)]
if __name__=='__main__':
 for n in (2,3):
  X=schedule(n)
  save('positive'+str(n),'row '+' '.join('s'+str(r+1)for r in range(n)),[(i,*[x[i]for x in X])for i in U])

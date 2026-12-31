"""Find a single cross-source permutation with distinct donor components per component."""
from membership import *
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import coo_matrix
import numpy as np
def solve(mode='old'):
 v=cells(mode);D=defaultdict(list)
 for k,val in v.items():
  for i in val:D[k,src[i]].append(i)
 edges=[(k,g,h)for k,g in D for h in sorted({src[j]for j in v[k]}-{g})]
 C=defaultdict(list)
 for t,(k,g,h)in enumerate(edges):
  C['L',k,g].append(t);C['R',k,h].append(t);C['S',g,h].append(t)
 lo=[];hi=[];r=[];c=[]
 for (m,k,g),ix in C.items():
  r.extend([len(hi)]*len(ix));c.extend(ix)
  lo.append(0 if m=='S'else len(D[k,g]))
  hi.append(1 if m=='S'else len(D[k,g]))
 A=coo_matrix((np.ones(len(c)),(r,c)),shape=(len(lo),len(edges))).tocsr()
 print(len(edges),A.shape,flush=True)
 sol=milp(np.zeros(len(edges)),integrality=np.ones(len(edges)),bounds=Bounds(0,1),constraints=LinearConstraint(A,lo,hi),options={'time_limit':45})
 print(sol.message)
 if sol.x is None:return
 U={k:v[:] for k,v in D.items()};W={k:v[:]for k,v in D.items()}
 m={}
 for (k,g,h),x in zip(edges,sol.x):
  if x>.5:m[U[k,g].pop()]=W[k,h].pop()
 assert sorted(m)==sorted(m.values())==I
 assert all(F[i]==F[m[i]]and src[i]!=src[m[i]]for i in I)
 assert len({(src[i],src[m[i]])for i in I})==405
 out('mapping','row other source other_source a b c',[(i,m[i],src[i],src[m[i]],*F[i])for i in I])
if __name__=='__main__':solve()

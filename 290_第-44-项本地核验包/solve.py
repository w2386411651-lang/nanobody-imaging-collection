"""Candidate generation. Exact integer optimum checked separately."""
from groups import *
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
def solve(m):
 Z=components(m)
 q=cap(m)
 V=list(product(Z,T));W=list(product(H,T))
 N=len(V);n=N+len(W);C=[];L=[];B=[]
 def add(line,l,h):C.append(line);L.append(l);B.append(h)
 for i in Z:add([int(i==j)for j,k in V]+[0]*len(W),1,1)
 for f in T:add([len(Z[i])*(k==f)for i,k in V]+[0]*len(W),q[f],q[f])
 for g,f in W:
  line=[sum(G[a]==g for a in Z[i])*(k==f)for i,k in V]+[-int((g,f)==b)for b in W]
  add(line,-np.inf,Q[g,f])
 # Exact layer-wise lower bounds strengthen the linear relaxation.
 from lower import losses
 lb=losses(m)
 for g in H:add([0]*N+[int(a==g)for a,b in W],lb[g],np.inf)
 res=milp([0]*N+[1]*len(W),integrality=[1]*N+[0]*len(W),bounds=Bounds(0,[1]*N+[640]*len(W)),constraints=LinearConstraint(C,L,B),options={'mip_rel_gap':0,'time_limit':80})
 print(m,sum(lb),res.fun,res.mip_dual_bound,res.message,res.mip_node_count,flush=True)
 if res.x is None:return
 x={i:k for (i,k),v in zip(V,res.x)if v>0.5}
 out=[(a,i,x[i])for i in Z for a in Z[i]]
 save('split_'+m,'row component fold',sorted(out))
if __name__=='__main__':
 for m in (sys.argv[2:]or modes):solve(m)
